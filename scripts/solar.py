"""Run the Bucharest roofing irradiation experiments and resumable city export."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from numba import config as numba_config, set_num_threads
from shapely.geometry import box
import shapely

from solar_city import boundary_qa, run_base_export, run_city
from solar_energy import Radiation, incident_beam, sky_factor
from solar_experiments import run_holdout, run_pilot, run_terrain_sensitivity
from solar_geometry import Grid, horizon, raster_surface, reconstruct, sample_areas, vector_horizon
from solar_model import Model
from solar_release import publish


def self_test():
    one_hour = pd.DataFrame({
        "year": [2005], "month": [1], "elevation_deg": [45.], "azimuth_deg": [90.],
        "beam": [1000.], "diffuse": [0.], "ghi": [1000.],
    })
    sun = Radiation(one_hour, elevation_step=0.25, albedo=0.20)
    open_sky = np.zeros((1, 36))
    w, owner = np.ones(1), np.zeros(1, dtype=int)
    beam, diffuse, reflected, _, _, _ = sun.evaluate(open_sky, w, owner, 1)
    assert (beam + diffuse + reflected).sum() == sun.baseline.sum() == 1.0
    south = incident_beam(np.array([500.]), np.deg2rad([25.]), np.deg2rad([180.]), 30, 180)
    north = incident_beam(np.array([500.]), np.deg2rad([25.]), np.deg2rad([180.]), 30, 0)
    assert south[0] > 900 and north[0] == 0
    assert np.allclose(sky_factor(np.ones((1, 36)), 0, 0), 0.5)
    assert np.allclose(sky_factor(open_sky, 30, 0), (1 + np.cos(np.deg2rad(30))) / 2)

    obstacle = box(10, -2, 20, 3)
    grid = Grid.from_bounds((-2, -3, 22, 5), 1, 2)
    surface = raster_surface(grid, [obstacle], [10])
    origin = np.array([[0., 0.5], [0., 0.5], [0., 0.5]])
    origins_height = np.array([0., 0.1, -0.1])
    rays = horizon(grid, surface, origin, origins_height, 36, 24, 0)
    assert np.allclose(rays[:, 9], [1., .99, 1.01])
    assert vector_horizon([obstacle], [10.], origin[0], 0., 90, 24) == 45
    assert np.array_equal(rays, horizon(grid, surface, origin, origins_height, 36, 24, 0))
    beam_shaded, _, _, _, _, _ = sun.evaluate(rays[[0]], w, owner, 1)
    assert beam_shaded.sum() == 0
    short_range = horizon(grid, surface, origin[:1], origins_height[:1], 36, 9, 0)
    assert (short_range == 0).all()
    donut = box(0, 0, 10, 10).difference(box(2, 2, 8, 8))
    _, xy, area = sample_areas(np.asarray([donut], dtype=object), 3)
    assert np.isclose(area.sum(), donut.area) and shapely.contains(donut, shapely.points(xy)).all()
    gabled, _ = reconstruct(box(0, 0, 12, 8), 8., "gabled", np.nan, 30., 180., None, 0.)
    assert len(gabled) == 2 and set(f.aspect_deg for f in gabled) == {0., 180.}
    pyramidal, _ = reconstruct(box(0, 0, 10, 18), 8., "pyramidal", 2., np.nan, np.nan, None, 0.)
    assert len(pyramidal) == 4 and len(set(f.pitch_deg for f in pyramidal)) == 2
    assert np.isclose(sum(f.geometry.area for f in pyramidal), 180)
    elevated, _ = reconstruct(box(0, 0, 10, 18), 8., "pyramidal", 2., np.nan, np.nan, None, 0., base=7.)
    assert not elevated
    print(json.dumps({
        "constant_1000_w_m2_1h_kwh_m2": 1.0, "flat_unobstructed_closure": True,
        "south_facet_beam_w_m2": float(south[0]), "north_facet_beam_w_m2": float(north[0]),
        "blocker_east_horizon_deg": 45, "blocker_45_degree_shadow_length_m": 10,
        "polygon_area_holes_and_determinism_checked": True, "pyramidal_height_and_area_checked": True,
    }, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=["self-test", "baseline", "pilot", "holdout", "city", "boundary", "terrain", "all"])
    parser.add_argument("--config", type=Path, default=Path("config/solar_experiments.json"))
    parser.add_argument("--inventory", type=Path, default=Path("outputs/inventory"))
    parser.add_argument("--weather", type=Path, default=Path("data/processed/weather.parquet"))
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--canopy", action="append", type=Path, default=[])
    parser.add_argument("--terrain", action="append", type=Path, default=[])
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--max-tiles", type=int)
    parser.add_argument("--tile-id")
    args = parser.parse_args()
    set_num_threads(min(args.threads, numba_config.NUMBA_NUM_THREADS))
    if args.phase == "self-test":
        self_test()
        return
    source = args.inventory
    buildings, obstacles = source / "buildings.parquet", source / "obstacles.parquet"
    model = Model(buildings, obstacles, args.weather, json.loads(args.config.read_text()),
                  source / "trees.parquet", args.canopy, args.terrain)
    evidence = args.output / "experiments"
    evidence.mkdir(parents=True, exist_ok=True)
    if args.phase in ("baseline", "all"):
        run_base_export(model, args.output)
    if args.phase in ("pilot", "all"):
        run_pilot(model, evidence)
    if args.phase in ("holdout", "all"):
        run_holdout(model, evidence)
    if args.phase in ("city", "all"):
        complete = run_city(model, args.output, [buildings, obstacles, args.weather, *args.canopy, *args.terrain],
                            args.max_tiles, args.tile_id)
        if complete:
            print(json.dumps({"event": "city_published", **publish(args.output, source)}), flush=True)
    if args.phase in ("boundary", "all"):
        boundary_qa(model, args.output, source / "admin.parquet")
    if args.phase == "terrain":
        run_terrain_sensitivity(model, evidence)


if __name__ == "__main__":
    main()
