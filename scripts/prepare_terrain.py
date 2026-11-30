"""Prepare a smoothed DSM-derived terrain sensitivity raster for Bucharest."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject
from scipy.ndimage import distance_transform_edt, gaussian_filter
from shapely.geometry import box


CRS = "EPSG:3844"
CELL_M = 30.0
NODATA = -9999.0
BUILDING_BUFFER_M = 15.0
CANOPY_THRESHOLD_M = 2.0
SMOOTH_SIGMA_CELLS = 2.0


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def grid_for(bounds):
    left = math.floor(bounds.left / CELL_M) * CELL_M
    bottom = math.floor(bounds.bottom / CELL_M) * CELL_M
    right = math.ceil(bounds.right / CELL_M) * CELL_M
    top = math.ceil(bounds.top / CELL_M) * CELL_M
    width, height = int((right - left) / CELL_M), int((top - bottom) / CELL_M)
    return from_origin(left, top, CELL_M, CELL_M), (height, width), (left, bottom, right, top)


def prepare(dem_paths, obstacles_path, canopy_path, output_path):
    with rasterio.open(canopy_path) as canopy:
        if canopy.crs != CRS:
            raise ValueError(f"Canopy must use {CRS}, got {canopy.crs}")
        transform, shape, bounds = grid_for(canopy.bounds)
        canopy_max = np.full(shape, NODATA, dtype="float32")
        reproject(
            source=rasterio.band(canopy, 1), destination=canopy_max,
            src_transform=canopy.transform, src_crs=canopy.crs, src_nodata=canopy.nodata,
            dst_transform=transform, dst_crs=CRS, dst_nodata=NODATA,
            resampling=Resampling.max,
        )

    dsm = np.full(shape, NODATA, dtype="float32")
    for path in dem_paths:
        with rasterio.open(path) as source:
            reproject(
                source=rasterio.band(source, 1), destination=dsm,
                src_transform=source.transform, src_crs=source.crs, src_nodata=source.nodata,
                dst_transform=transform, dst_crs=CRS, dst_nodata=NODATA,
                resampling=Resampling.bilinear, init_dest_nodata=False,
            )

    left, bottom, right, top = bounds
    roi = box(left - BUILDING_BUFFER_M, bottom - BUILDING_BUFFER_M,
              right + BUILDING_BUFFER_M, top + BUILDING_BUFFER_M)
    obstacles = gpd.read_parquet(obstacles_path, columns=["geometry"])
    if obstacles.crs is None or obstacles.crs.to_epsg() != 3844:
        raise ValueError(f"Building and part footprints must use {CRS}, got {obstacles.crs}")
    hit = obstacles.sindex.query(roi, predicate="intersects")
    geometries = obstacles.geometry.iloc[hit]
    shapes = ((geometry.buffer(BUILDING_BUFFER_M), 1)
              for geometry in geometries if geometry is not None and not geometry.is_empty)
    building_mask = rasterize(
        shapes, out_shape=shape, transform=transform, fill=0, all_touched=True,
        dtype="uint8",
    ).astype(bool)
    canopy_mask = canopy_max >= CANOPY_THRESHOLD_M
    source_valid = np.isfinite(dsm) & (dsm != NODATA)
    usable = source_valid & ~building_mask & ~canopy_mask
    if not usable.any():
        raise ValueError("No unmasked Copernicus DSM cells remain for interpolation")

    nearest = distance_transform_edt(~usable, return_distances=False, return_indices=True)
    filled = dsm.copy()
    filled[~usable] = dsm[tuple(nearest[:, ~usable])]
    surface = gaussian_filter(filled, sigma=SMOOTH_SIGMA_CELLS, mode="nearest").astype("float32")
    if not np.isfinite(surface).all():
        raise ValueError("Terrain sensitivity surface is not completely finite")

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    profile = {
        "driver": "GTiff", "height": shape[0], "width": shape[1], "count": 1,
        "dtype": "float32", "crs": CRS, "transform": transform, "nodata": None,
        "compress": "deflate", "predictor": 3, "zlevel": 6, "tiled": True,
        "blockxsize": 256, "blockysize": 256,
    }
    with rasterio.open(output_path, "w", **profile) as output:
        output.write(surface, 1)
        output.update_tags(
            title="Bucharest smoothed DSM terrain sensitivity surface",
            description=("Approximate terrain sensitivity surface, not bare-earth truth. "
                         "Copernicus GLO-30 DSM, with mapped building/part footprints and "
                         "CHMv2 canopy cells masked, nearest-filled and Gaussian-smoothed."),
            source_product="Copernicus DEM GLO-30 DSM",
            processing_crs=CRS,
            source_resolution_m="30",
            footprint_buffer_m=str(BUILDING_BUFFER_M),
            canopy_mask_threshold_m=str(CANOPY_THRESHOLD_M),
            gaussian_sigma_cells=str(SMOOTH_SIGMA_CELLS),
            gaussian_sigma_m=str(CELL_M * SMOOTH_SIGMA_CELLS),
        )

    metadata = {
        "output": str(output_path), "crs": CRS, "resolution_m": CELL_M,
        "bounds": list(bounds), "shape_rows_cols": list(shape),
        "surface_label": "smoothed DSM-derived terrain sensitivity surface; not bare-earth truth",
        "method": {
            "dem_resampling": "bilinear",
            "building_and_part_mask": f"model obstacle polygons buffered {BUILDING_BUFFER_M:g} m; all touched cells",
            "canopy_mask": f"maximum CHMv2 height per 30 m cell >= {CANOPY_THRESHOLD_M:g} m",
            "gap_fill": "nearest unmasked DSM cell",
            "smoothing": f"Gaussian sigma {SMOOTH_SIGMA_CELLS:g} cells ({CELL_M * SMOOTH_SIGMA_CELLS:g} m)",
            "model_adjustment": "solar model subtracts each buffered ROI median at runtime",
        },
        "counts": {
            "total_cells": int(surface.size),
            "source_valid_dsm_cells": int(source_valid.sum()),
            "building_or_part_mask_cells": int(building_mask.sum()),
            "canopy_mask_cells": int(canopy_mask.sum()),
            "building_and_canopy_overlap_cells": int((building_mask & canopy_mask).sum()),
            "unique_masked_cells": int((building_mask | canopy_mask).sum()),
            "usable_dsm_cells_before_fill": int(usable.sum()),
            "filled_cells": int((~usable).sum()),
        },
        "elevation_range_m": [float(surface.min()), float(surface.max())],
        "output_sha256": sha256(output_path),
        "inputs": {
            "copernicus_dsm_tiles": [
                {"path": str(Path(path)), "sha256": sha256(path)} for path in dem_paths
            ],
            "obstacles": {"path": str(Path(obstacles_path)), "sha256": sha256(obstacles_path)},
            "canopy": {"path": str(Path(canopy_path)), "sha256": sha256(canopy_path)},
        },
    }
    metadata_path = output_path.with_suffix(".json")
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dem", action="append", type=Path, required=True,
                        help="Copernicus GLO-30 DSM tile; repeat for adjoining tiles")
    parser.add_argument("--obstacles", type=Path, default=Path("outputs/inventory/obstacles.parquet"))
    parser.add_argument("--canopy", type=Path, default=Path("data/processed/canopy/canopy_height_3m.tif"))
    parser.add_argument("--output", type=Path,
                        default=Path("data/processed/terrain/terrain_sensitivity_30m.tif"))
    args = parser.parse_args()
    prepare(args.dem, args.obstacles, args.canopy, args.output)


if __name__ == "__main__":
    main()
