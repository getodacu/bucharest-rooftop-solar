"""Prepare the CHMv2 3 m mosaic used by the pilot and proximity audit."""

import argparse
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
import shapely

from prepare_globfp import municipality


TILE_IDS = ("1203221021", "1203221023", "1203221030", "1203221032")
CRS = "EPSG:3844"
RESOLUTION_M = 3
BORDER_M = 2000
NODATA = -9999


def prepare(raw, osm, output):
    lo_x, lo_y, hi_x, hi_y = municipality(osm).total_bounds
    west, south = np.floor((np.array([lo_x, lo_y]) - BORDER_M) / RESOLUTION_M) * RESOLUTION_M
    east, north = np.ceil((np.array([hi_x, hi_y]) + BORDER_M) / RESOLUTION_M) * RESOLUTION_M
    rows, columns = int((north - south) / RESOLUTION_M), int((east - west) / RESOLUTION_M)
    transform = from_origin(west, north, RESOLUTION_M, RESOLUTION_M)
    footprint = shapely.box(west, south, east, north)
    canopy = np.full((rows, columns), NODATA, dtype=np.int16)
    dates = set()
    for tile_id in TILE_IDS:
        with rasterio.open(raw / f"{tile_id}.tif") as source:
            if source.count != 1 or source.crs.to_epsg() != 3857:
                raise ValueError(f"Unexpected raster schema for CHMv2 tile {tile_id}")
            with WarpedVRT(source, crs=CRS, transform=transform, width=columns, height=rows,
                           resampling=Resampling.max, add_alpha=True) as projected:
                height, alpha = projected.read([1, 2])
                valid = alpha > 0
                np.maximum(canopy, height, out=canopy, where=valid)
        metadata = gpd.read_file(raw / f"{tile_id}.geojson", columns=["acq_date"]).to_crs(CRS)
        dates.update(metadata[metadata.intersects(footprint)].acq_date.dropna().astype(str))
    if not dates or not (canopy != NODATA).any():
        raise ValueError("Expected CHMv2 imagery dates and valid canopy cells in the study extent")
    output.parent.mkdir(parents=True, exist_ok=True)
    pending = output.with_suffix(".tif.part")
    with rasterio.open(
        pending, "w", driver="GTiff", width=columns, height=rows, count=1, crs=CRS, transform=transform,
        dtype="int16", nodata=NODATA, tiled=True, blockxsize=512, blockysize=512, compress="deflate", predictor=2,
    ) as raster:
        raster.write(canopy, 1)
        raster.update_tags(
            AREA_OF_INTEREST="Bucharest municipal envelope plus 2,000 m",
            GRID_ORIGIN=f"x={west:g} m, y={north:g} m; multiples of 3 m",
            RESAMPLING="maximum",
            RESOLUTION_METRES=str(RESOLUTION_M),
            SOURCE_IMAGERY_DATES="; ".join(sorted(dates)),
            SOURCE_MASK="CHMv2 internal mask via alpha; valid zero heights retained; invalid cells are -9999",
            SOURCE_TILES=", ".join(TILE_IDS),
            TARGET_CRS=CRS,
        )
    pending.replace(output)
    print(f"{int((canopy != NODATA).sum()):,} valid cells across {rows:,} × {columns:,} in {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=Path("data/raw/canopy"))
    parser.add_argument("--osm", type=Path, default=Path("data/processed/inventory/osm_features.parquet"))
    parser.add_argument("--output", type=Path, default=Path("data/processed/canopy/canopy_height_3m.tif"))
    args = parser.parse_args()
    prepare(args.raw, args.osm, args.output)
