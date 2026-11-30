"""Flag city roofs within 20 m of observed canopy outside mapped footprints."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import time

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from rasterio.windows import Window, from_bounds
import shapely


MIN_HEIGHT_M = 2
MAX_HEIGHT_M = 45
PROXIMITY_M = 20
WORK_TILE_M = 1200
BUILDING_MARGIN_M = 3


def locate_pixels(mask, transform):
    rows, cols = np.nonzero(mask)
    x = transform.c + (cols + 0.5) * transform.a
    y = transform.f + (rows + 0.5) * transform.e
    return shapely.points(x, y)


def nearest_cells(visible, transform, roofs):
    distance = np.full(len(roofs), np.nan)
    if visible.any():
        canopy = shapely.STRtree(locate_pixels(visible, transform))
        indices, distances = canopy.query_nearest(
            roofs, max_distance=PROXIMITY_M, all_matches=False, return_distance=True,
        )
        distance[indices[0]] = distances
    return distance


def compare_window(source, receivers, casters):
    pixel_margin = math.hypot(*source.res) / 2
    pad = PROXIMITY_M + pixel_margin
    west, south, east, north = receivers.total_bounds
    fetch_pad = pad + BUILDING_MARGIN_M
    win = from_bounds(west - fetch_pad, south - fetch_pad, east + fetch_pad, north + fetch_pad,
                      transform=source.transform)
    x0, y0 = math.floor(win.col_off), math.floor(win.row_off)
    x1, y1 = math.ceil(win.col_off + win.width), math.ceil(win.row_off + win.height)
    window = Window(x0, y0, x1 - x0, y1 - y0)
    height = source.read(1, window=window, boundless=True, masked=True)
    transform = source.window_transform(window)
    missing = np.ma.getmaskarray(height) | ~np.isfinite(height.data)
    visible = ~missing & (height.data >= MIN_HEIGHT_M) & (height.data <= MAX_HEIGHT_M)
    strict = visible.copy()
    if visible.any():
        geometry = shapely.box(*rasterio.windows.bounds(window, source.transform)).buffer(BUILDING_MARGIN_M)
        local = casters.iloc[casters.sindex.query(geometry, predicate="intersects")]
        if len(local):
            raster_args = dict(
                out_shape=height.shape, transform=transform, fill=0, default_value=1, all_touched=True, dtype="uint8",
            )
            visible &= rasterize(local.geometry, **raster_args) == 0
            padded = shapely.buffer(local.geometry.to_numpy(), BUILDING_MARGIN_M, quad_segs=2)
            strict = visible & (rasterize(padded, **raster_args) == 0)
    roofs = receivers.geometry.to_numpy()
    distance = nearest_cells(visible, transform, roofs)
    strict_distance = nearest_cells(strict, transform, roofs)
    coverage = np.full(len(receivers), not missing.all())
    if missing.any() and not missing.all():
        voids = shapely.STRtree(locate_pixels(missing, transform))
        indices = voids.query(roofs, predicate="dwithin", distance=pad)
        coverage[indices[0]] = False
    return distance, strict_distance, coverage


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def run(inventory, canopy, output, evidence):
    start = time.perf_counter()
    buildings_file = inventory / "buildings.parquet"
    obstacles_file = inventory / "obstacles.parquet"
    buildings = gpd.read_parquet(buildings_file, columns=["building_id", "sector", "roof_area_m2", "geometry"])
    casters = gpd.read_parquet(obstacles_file, columns=["geometry"])
    points = buildings.representative_point()
    locations = pd.DataFrame({
        "east": np.floor(points.x / WORK_TILE_M).astype(int), "north": np.floor(points.y / WORK_TILE_M).astype(int),
    }).groupby(["east", "north"]).indices
    distance = np.full(len(buildings), np.nan)
    strict_distance = np.full(len(buildings), np.nan)
    coverage = np.zeros(len(buildings), dtype=bool)
    with rasterio.open(canopy) as source:
        if (
            source.crs.to_epsg() != 3844 or buildings.crs.to_epsg() != 3844 or casters.crs.to_epsg() != 3844
            or source.transform.b != 0 or source.transform.d != 0
        ):
            raise ValueError("Canopy raster, inventory and obstacles must share a north-up EPSG:3844 grid")
        if source.nodata is None:
            raise ValueError("Canopy raster must distinguish zero heights from nodata")
        source_tags = source.tags()
        source_res = source.res
        for indices in locations.values():
            distance[indices], strict_distance[indices], coverage[indices] = compare_window(
                source, buildings.iloc[indices], casters,
            )
    detected = np.isfinite(distance)
    strict_detected = np.isfinite(strict_distance)
    if ((distance[detected] > PROXIMITY_M).any() or (distance[detected] <= 0).any()
            or (strict_detected & ~detected).any() or (strict_distance[strict_detected] > PROXIMITY_M).any()
            or (strict_distance[strict_detected] < distance[strict_detected] - 1e-8).any()):
        raise ValueError("Invalid distance to off-building canopy")
    has_canopy = pd.array(detected, dtype="boolean")
    has_canopy[~(detected | coverage)] = pd.NA
    has_strict = pd.array(strict_detected, dtype="boolean")
    has_strict[~(strict_detected | coverage)] = pd.NA
    result = pd.DataFrame({
        "building_id": buildings.building_id, "sector": buildings.sector,
        "canopy_20m_flag": has_canopy, "canopy_20m_full_raster_support": coverage,
        "nearest_canopy_cell_center_m_within_20m": distance,
        "canopy_20m_flag_after_3m_building_margin": has_strict,
        "nearest_canopy_cell_center_m_within_20m_after_3m_building_margin": strict_distance,
    })
    if result.building_id.isna().any() or not result.building_id.is_unique:
        raise ValueError("Canopy proximity must carry one row per canonical building")
    output.parent.mkdir(parents=True, exist_ok=True)
    evidence.mkdir(parents=True, exist_ok=True)
    pending = output.with_suffix(".parquet.part")
    result.to_parquet(pending, index=False)
    pending.replace(output)
    totals = result.assign(roof_area_m2=buildings.roof_area_m2).groupby(
        ["sector", "canopy_20m_flag", "canopy_20m_flag_after_3m_building_margin",
         "canopy_20m_full_raster_support"], dropna=False, observed=True,
    ).agg(buildings=("building_id", "size"), roof_area_m2=("roof_area_m2", "sum")).reset_index()
    totals.to_csv(evidence / "city_canopy_proximity_coverage.csv", index=False)
    summary = {
        "building_count": len(result), "work_tiles": len(locations),
        "canopy_flag_counts": {"true": int(detected.sum()), "false": int((~detected & coverage).sum()),
                               "unknown": int((~detected & ~coverage).sum())},
        "canopy_flag_counts_after_3m_building_margin": {
            "true": int(strict_detected.sum()), "false": int((~strict_detected & coverage).sum()),
            "unknown": int((~strict_detected & ~coverage).sum()),
        },
        "buildings_with_full_canopy_raster_support_within_20m": int(coverage.sum()),
        "detected_canopy_median_distance_m": float(np.nanmedian(distance)) if detected.any() else None,
        "detected_canopy_median_distance_m_after_3m_building_margin": float(
            np.nanmedian(strict_distance)
        ) if strict_detected.any() else None,
        "detected_canopy_projected_roof_area_m2": buildings.loc[detected, "roof_area_m2"].sum(),
        "detected_canopy_projected_roof_area_m2_after_3m_building_margin": buildings.loc[
            strict_detected, "roof_area_m2"
        ].sum(),
        "minimum_canopy_height_m": MIN_HEIGHT_M, "maximum_canopy_height_m": MAX_HEIGHT_M,
        "maximum_distance_m": PROXIMITY_M, "raster_resolution_m": source_res,
        "nearest_distance_definition": "Planar distance from roof footprint to an observed canopy cell centre",
        "building_mask": "Exclude canopy cells touching any mapped outline or building-part obstacle",
        "building_margin_sensitivity_m": BUILDING_MARGIN_M,
        "unknown_definition": "No positive detection, plus at least one nodata cell within the query radius and half a cell diagonal",
        "source_imagery_dates": source_tags.get("SOURCE_IMAGERY_DATES"), "elapsed_seconds": round(time.perf_counter() - start, 3),
        "outputs_and_inputs": {str(item): sha256(item) for item in (output, buildings_file, obstacles_file, canopy)},
    }
    text = json.dumps(summary, indent=2, default=lambda number: number.item()) + "\n"
    (evidence / "canopy_proximity_checks.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, default=Path("outputs/inventory"))
    parser.add_argument("--canopy", type=Path, default=Path("data/processed/canopy/canopy_height_3m.tif"))
    parser.add_argument("--output", type=Path, default=Path("outputs/solar_canopy_proximity.parquet"))
    parser.add_argument("--evidence", type=Path, default=Path("outputs/verification"))
    cli = parser.parse_args()
    run(cli.inventory, cli.canopy, cli.output, cli.evidence)
