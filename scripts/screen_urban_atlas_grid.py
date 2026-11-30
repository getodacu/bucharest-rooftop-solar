"""Screen the released Bucharest footprints against the native Urban Atlas height grid."""

import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely


ROOT = Path(__file__).resolve().parents[1]


def cell_support(footprints, shape, transform):
    """Count whole cells per footprint and check for any cell with at least 80% overlap.

    >>> roof = shapely.box(100, 200, 120, 220)
    >>> courtyard = roof.difference(shapely.box(104, 214, 106, 216))
    >>> partial = shapely.box(100, 200, 108, 220)
    >>> narrow = shapely.box(103, 200, 109, 220)
    >>> outside = shapely.box(120, 200, 130, 220)
    >>> counts, at_least_80 = cell_support([roof, courtyard, partial, narrow, outside],
    ...                                    (2, 2), (10, 0, 100, 0, -10, 220))
    >>> counts.tolist(), at_least_80.tolist()
    ([4, 3, 0, 0, 0], [True, True, True, False, False])
    """
    rows, columns = shape
    dx, x_rotation, west, y_rotation, dy, north = transform
    if x_rotation != 0 or y_rotation != 0 or dx <= 0 or dy >= 0:
        raise ValueError("The grid must have north-up, axis-aligned cells")
    footprints = np.asarray(footprints)
    tree = shapely.STRtree(footprints)
    counts = np.zeros(len(footprints), dtype=np.int64)
    at_least_80 = np.zeros(len(footprints), dtype=bool)
    cell_area = dx * abs(dy)
    x = west + dx * np.arange(columns)
    for start in range(0, rows, 32):
        y = north + dy * np.arange(start, min(start + 32, rows))[:, None]
        cells = shapely.box(x, y + dy, x + dx, y).ravel()
        cell_indices, roof_indices = tree.query(cells, predicate="intersects")
        matched_cells, matched_roofs = cells[cell_indices], footprints[roof_indices]
        whole = shapely.covered_by(matched_cells, matched_roofs)
        np.add.at(counts, roof_indices[whole], 1)
        clipped = shapely.intersection(matched_cells[~whole], matched_roofs[~whole])
        enough_area = shapely.area(clipped) >= 0.8 * cell_area
        at_least_80[roof_indices[~whole][enough_area]] = True
    return counts, at_least_80 | (counts > 0)


def main():
    grid = json.loads((ROOT / "data-manifest/urban_atlas_height_grid.json").read_text())
    roofs = gpd.read_parquet(
        ROOT / "outputs/solar_buildings.parquet",
        columns=["building_id", "sector", "geometry", "roof_area_m2", "estimate_model",
                 "fallback_reason", "height_span_annual_percent"],
    )
    if roofs.building_id.isna().any() or not roofs.building_id.is_unique:
        raise ValueError("Expected one record per mapped building")
    pixels, at_least_80 = cell_support(
        roofs.geometry.to_crs(grid["proj:code"]).to_numpy(), grid["proj:shape"], grid["proj:transform"],
    )
    fallback = roofs.estimate_model.eq("horizontal")
    sensitive = roofs.fallback_reason.eq("height_scenario_span_exceeds_limit")
    candidate = sensitive & (pixels >= 1)
    by_sector = pd.DataFrame({
        "sector": roofs.sector,
        "buildings": 1,
        "projected_area_m2": roofs.roof_area_m2,
        "fallback_buildings": fallback,
        "fallback_area_m2": roofs.roof_area_m2.where(fallback, 0),
        "height_sensitive_buildings": sensitive,
        "height_sensitive_annual_pass": sensitive & roofs.height_span_annual_percent.le(10),
        "buildings_with_full_cell": pixels >= 1,
        "height_sensitive_with_full_cell": candidate,
        "height_sensitive_area_with_full_cell_m2": roofs.roof_area_m2.where(candidate, 0),
        "height_sensitive_with_three_or_more_cells": sensitive & (pixels >= 3),
        "height_sensitive_with_80pct_cell": sensitive & at_least_80,
    }).groupby("sector").sum()
    by_sector.to_csv(ROOT / "outputs/experiments/urban_atlas_grid_screen.csv", float_format="%.3f")


if __name__ == "__main__":
    main()
