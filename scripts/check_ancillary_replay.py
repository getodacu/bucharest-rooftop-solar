"""Verify that replayed ancillary inputs match the completed study caches."""

import argparse
import json
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import rasterio

from fetch_ancillary_inputs import checksum


GLOBFP = Path("inventory/globfp.parquet")
CANOPY = Path("canopy/canopy_height_3m.tif")
TERRAIN = Path("terrain/terrain_sensitivity_30m.tif")


def identity(reference, replay):
    initial, repeated = checksum(reference), checksum(replay)
    return {
        "reference_file": str(reference), "replayed_file": str(replay),
        "reference_sha256": initial, "replayed_sha256": repeated,
        "byte_identical": initial == repeated,
    }


def compare_grid(reference, replay):
    result = identity(reference, replay)
    with rasterio.open(reference) as old, rasterio.open(replay) as new:
        same_grid = (old.crs, old.shape, old.transform, old.nodata, old.dtypes) == (
            new.crs, new.shape, new.transform, new.nodata, new.dtypes,
        )
        if not same_grid or old.tags() != new.tags():
            raise ValueError(f"Raster georeferencing or metadata differ for {reference}")
        cells = valid_count = 0
        for _, window in old.block_windows(1):
            a, b = old.read(1, window=window), new.read(1, window=window)
            if not np.array_equal(a, b, equal_nan=True):
                raise ValueError(f"Raster values differ for {reference} at {window}")
            if not np.array_equal(old.read_masks(1, window=window), new.read_masks(1, window=window)):
                raise ValueError(f"Raster validity masks differ for {reference} at {window}")
            cells += a.size
            valid_count += int(np.count_nonzero(old.read_masks(1, window=window)))
    return {**result, "tested_cells": cells, "valid_cells": valid_count, "different_cells": 0,
            "same_grid_mask_values_and_metadata": True}


def run(reference, replay, output):
    height = identity(reference / GLOBFP, replay / GLOBFP.name)
    if not height["byte_identical"]:
        raise ValueError("Replayed GloBFP GeoParquet differs from the canonical processed file")
    height["records"] = pq.ParquetFile(reference / GLOBFP).metadata.num_rows
    report = {
        "globfp": height, "canopy": compare_grid(reference / CANOPY, replay / CANOPY.name),
        "terrain": compare_grid(reference / TERRAIN, replay / TERRAIN.name),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(report, indent=2) + "\n"
    output.write_text(payload)
    print(payload, end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("--reference", type=Path, default=Path("data/processed"))
    parser.add_argument("--output", type=Path, default=Path("outputs/verification/ancillary_preparation_checks.json"))
    args = parser.parse_args()
    run(args.reference, args.replay, args.output)
