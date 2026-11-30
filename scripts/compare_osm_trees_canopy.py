"""Compare isolated OSM tree points with supported CHMv2 canopy cells."""

import argparse
import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio

from inventory_attributes import length


NEAR_M = 5.0
CANOPY_MIN_M = 2.0


def summarize(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return {"n": 0}
    return {
        "n": int(len(values)), "median": float(np.median(values)),
        "p10": float(np.quantile(values, 0.10)), "p90": float(np.quantile(values, 0.90)),
        "mean": float(np.mean(values)),
    }


def run(osm_path, obstacles_path, canopy_path, output_dir):
    trees = gpd.read_parquet(osm_path)
    trees = trees[trees.feature_kind.eq("tree")].reset_index(drop=True)
    obstacles = gpd.read_parquet(obstacles_path, columns=["geometry"])
    if trees.crs is None or obstacles.crs is None or obstacles.crs.to_epsg() != 3844:
        raise ValueError("OSM trees need a CRS and building footprints must use EPSG:3844")
    if trees.crs.to_epsg() != 3844:
        trees = trees.to_crs(3844)

    points = trees.geometry.to_numpy()
    covered = obstacles.sindex.query(points, predicate="covered_by")
    in_building = np.zeros(len(trees), dtype=bool)
    if covered.size:
        in_building[np.unique(covered[0])] = True
    keep = ~in_building

    with rasterio.open(canopy_path) as source:
        if source.crs.to_epsg() != 3844:
            raise ValueError(f"Canopy raster must use EPSG:3844, got {source.crs}")
        height = source.read(1)
        valid = (source.read_masks(1) > 0) & np.isfinite(height)
        xy = np.asarray([(point.x, point.y) for point in points])
        col = np.floor((xy[:, 0] - source.transform.c) / source.transform.a).astype(np.int64)
        row = np.floor((xy[:, 1] - source.transform.f) / source.transform.e).astype(np.int64)
        inside = (row >= 0) & (row < source.height) & (col >= 0) & (col < source.width)
        row_safe = np.clip(row, 0, source.height - 1)
        col_safe = np.clip(col, 0, source.width - 1)
        point_valid = inside & valid[row_safe, col_safe]
        point_height = np.full(len(trees), np.nan, dtype="float32")
        point_height[point_valid] = height[row_safe[point_valid], col_safe[point_valid]]

        offsets = np.asarray([(dr, dc) for dr in range(-2, 3) for dc in range(-2, 3)], dtype=np.int64)
        rr = row[:, None] + offsets[None, :, 0]
        cc = col[:, None] + offsets[None, :, 1]
        cx = source.transform.c + (cc + 0.5) * source.transform.a
        cy = source.transform.f + (rr + 0.5) * source.transform.e
        near = np.hypot(cx - xy[:, 0, None], cy - xy[:, 1, None]) <= NEAR_M + 1e-9
        in_grid = (rr >= 0) & (rr < source.height) & (cc >= 0) & (cc < source.width)
        rr_safe = np.clip(rr, 0, source.height - 1)
        cc_safe = np.clip(cc, 0, source.width - 1)
        local_valid = near & in_grid & valid[rr_safe, cc_safe]
        support_count = local_valid.sum(axis=1)
        local_supported = support_count > 0
        local_max = np.full(len(trees), np.nan, dtype="float32")
        local_values = np.where(local_valid, height[rr_safe, cc_safe], -np.inf)
        found = local_supported
        local_max[found] = local_values.max(axis=1)[found]

    tags = trees.tags.map(json.loads)
    tag_height = np.asarray([length(value.get("height"), 0, 250) if value.get("height") else np.nan
                             for value in tags], dtype=float)
    rows = pd.DataFrame({
        "osm_id": trees.osm_id,
        "inside_building_or_part": in_building,
        "canopy_valid_at_point": point_valid,
        "canopy_height_at_point_m": point_height,
        "valid_canopy_cells_within_5m": support_count,
        "maximum_canopy_height_within_5m_m": local_max,
        "canopy_at_least_2m_at_point": point_valid & (point_height >= CANOPY_MIN_M),
        "canopy_at_least_2m_within_5m": local_supported & (local_max >= CANOPY_MIN_M),
        "osm_height_tag_m": tag_height,
    })
    assessed = rows.loc[keep].reset_index(drop=True)
    tagged = assessed.dropna(subset=["osm_height_tag_m", "maximum_canopy_height_within_5m_m"])
    signed_error = tagged["maximum_canopy_height_within_5m_m"] - tagged["osm_height_tag_m"]
    abs_error = signed_error.abs()

    results = {
        "inputs": {
            "osm_features": str(osm_path), "building_and_part_footprints": str(obstacles_path),
            "canopy_raster": str(canopy_path),
        },
        "method": {
            "tree_selection": "OSM feature_kind=tree (natural=tree point records from the cached Romania PBF)",
            "building_exclusion": "Exclude a point covered by any accepted model obstacle outline or building part; boundary points count as covered.",
            "validity": "Use the model-ready CHMv2 raster mask; nodata is not a canopy zero.",
            "local_match": f"Maximum valid CHMv2 cell-centre height in a {NEAR_M:g} m Euclidean radius; detection threshold {CANOPY_MIN_M:g} m.",
            "height_agreement": "For valid OSM height tags, compare parsed height with local valid canopy maximum within 5 m; canopy minus OSM is the signed error.",
            "interpretation": "An isolated source agreement check, not an independent measurement of tree or roof height.",
        },
        "counts": {
            "osm_tree_points": int(len(rows)), "excluded_inside_building_or_part": int(in_building.sum()),
            "isolated_tree_points": int(keep.sum()),
            "valid_canopy_at_point": int((assessed["canopy_valid_at_point"]).sum()),
            "valid_canopy_within_5m": int(assessed["valid_canopy_cells_within_5m"].gt(0).sum()),
            "canopy_ge_2m_at_point": int(assessed["canopy_at_least_2m_at_point"].sum()),
            "canopy_ge_2m_within_5m": int(assessed["canopy_at_least_2m_within_5m"].sum()),
            "tagged_height_points": int(assessed["osm_height_tag_m"].notna().sum()),
            "tagged_heights_with_valid_canopy_within_5m": int(len(tagged)),
        },
        "fractions": {
            "valid_canopy_at_point_of_isolated_trees": float(assessed["canopy_valid_at_point"].mean()),
            "valid_canopy_within_5m_of_isolated_trees": float(assessed["valid_canopy_cells_within_5m"].gt(0).mean()),
            "canopy_ge_2m_at_point_of_valid_points": float(
                assessed.loc[assessed.canopy_valid_at_point, "canopy_at_least_2m_at_point"].mean()
            ),
            "canopy_ge_2m_within_5m_of_supported_trees": float(
                assessed.loc[assessed.valid_canopy_cells_within_5m.gt(0), "canopy_at_least_2m_within_5m"].mean()
            ),
        },
        "canopy_height_at_point_m": summarize(assessed.loc[assessed.canopy_valid_at_point, "canopy_height_at_point_m"]),
        "local_canopy_max_within_5m_m": summarize(assessed.loc[assessed.valid_canopy_cells_within_5m.gt(0), "maximum_canopy_height_within_5m_m"]),
        "local_canopy_minus_tag_height_error_m": summarize(signed_error),
        "tag_height_vs_local_canopy_absolute_error_m": summarize(abs_error),
    }
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows_path = output_dir / "canopy_osm_tree_agreement.parquet"
    rows.to_parquet(rows_path, index=False)
    report_path = output_dir / "canopy_osm_tree_agreement.json"
    report_path.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(json.dumps(results, indent=2, allow_nan=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--osm", type=Path, default=Path("data/processed/inventory/osm_features.parquet"))
    parser.add_argument("--obstacles", type=Path, default=Path("outputs/inventory/obstacles.parquet"))
    parser.add_argument("--canopy", type=Path, default=Path("data/processed/canopy/canopy_height_3m.tif"))
    parser.add_argument("--output", type=Path, default=Path("outputs/verification"))
    args = parser.parse_args()
    run(args.osm, args.obstacles, args.canopy, args.output)


if __name__ == "__main__":
    main()
