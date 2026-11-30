"""Trace pilot point outliers across raster resolutions without moving the samples."""

import argparse
from dataclasses import replace
import json
from pathlib import Path

import numpy as np
import pandas as pd

from solar_geometry import Grid, horizon, raster_surface
from solar_energy import PERIODS
from solar_model import Model, Settings, numeric


def compare_resolutions(model, evidence):
    angles = pd.read_parquet(evidence / "independent_ray_angles.parquet")
    energy = pd.read_csv(evidence / "independent_ray_energy.csv")
    energy["initial_abs_difference_kwh_m2"] = (
        energy["vector_annual_kwh_m2"] - energy["raster_annual_kwh_m2"]
    ).abs()
    selected = energy.nlargest(8, "initial_abs_difference_kwh_m2")
    production = Settings(**json.loads((evidence / "production_settings.json").read_text())["selected"])
    result, roofs = [], []
    for row in selected.itertuples(index=False):
        test = angles[(angles["zone"] == row.zone) & (angles["building_id"] == row.building_id)]
        first = test.iloc[0]
        xy = np.array([[first["sample_x"], first["sample_y"]]])
        z = np.array([first["sample_z_m"]])
        x, y = xy[0]
        for cell_m in (3., 1.5, 1., 0.75):
            grid = Grid.from_bounds((x, y, x, y), cell_m, model.settings.buffer_m + 2 * cell_m)
            obstacles = model.local_obstacles(grid)
            surface = raster_surface(grid, obstacles.geometry.to_numpy(), numeric(obstacles, "height_m"))
            rays = horizon(grid, surface, xy, z, model.settings.azimuth_bins, model.settings.buffer_m, model.north)
            profile = np.rad2deg(np.arctan(rays[0]))
            error = profile - test["vector_horizon_deg"].to_numpy()
            index = np.unravel_index(np.argmax(np.abs(error)), error.shape)[0]
            test_ray = test.iloc[index]
            bins = np.floor(model.weather.azimuth * len(profile) / (2 * np.pi) + 0.5).astype(int) % len(profile)
            visible = np.rad2deg(model.weather.elevation) > profile[bins]
            annual = (model.weather.beam[visible].sum() / 1000
                      + model.weather.diffuse_month.sum() * np.mean(np.cos(np.deg2rad(profile)) ** 2)
                      ) / model.weather.n_years
            result.append({
                "zone": row.zone, "building_id": row.building_id, "cell_m": cell_m,
                "raster_annual_kwh_m2": annual, "vector_annual_kwh_m2": row.vector_annual_kwh_m2,
                "delta_annual_kwh_m2": annual - row.vector_annual_kwh_m2,
                "largest_angle_error_deg": error[index],
                "largest_angle_error_azimuth_true_deg": test_ray["azimuth_true_deg"],
                "vector_caster_obstacle_id": test_ray["vector_caster_obstacle_id"],
                "vector_caster_distance_m": test_ray["vector_caster_distance_m"],
            })
        i = model.building_index_by_id[row.building_id]
        building = model.buildings.iloc[i]
        standard = model.block([i], building.geometry.bounds, production).frame.iloc[0]
        finer = model.block([i], building.geometry.bounds, replace(production, cell_m=0.75)).frame.iloc[0]
        roofs.append({
            "zone": row.zone, "building_id": row.building_id, "roof_area_m2": building["roof_area_m2"],
            "production_higher_start_cell_sample_fraction": standard["higher_start_cell_sample_fraction"],
            **{f"finer_minus_production_{p}_kwh_m2": finer[f"block_{p}_kwh_m2"] - standard[f"block_{p}_kwh_m2"]
               for p in PERIODS},
        })
    frame = pd.DataFrame(result)
    frame.to_csv(evidence / "independent_ray_outlier_resolution.csv", index=False)
    pd.DataFrame(roofs).to_csv(evidence / "independent_ray_roof_outlier_resolution.csv", index=False)
    return frame


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--inventory", type=Path, default=Path("outputs/inventory"))
    parser.add_argument("--config", type=Path, default=Path("config/solar_experiments.json"))
    parser.add_argument("--weather", type=Path, default=Path("data/processed/weather.parquet"))
    args = parser.parse_args()
    model = Model(args.inventory / "buildings.parquet", args.inventory / "obstacles.parquet", args.weather,
                  json.loads(args.config.read_text()))
    results = compare_resolutions(model, args.output / "experiments")
    print(results.groupby("cell_m")["delta_annual_kwh_m2"].apply(lambda rows: rows.abs().median()).to_string())
