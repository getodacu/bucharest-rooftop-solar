"""Prepare the pinned 3D-GloBFP tile without clipping individual footprints."""

import argparse
import hashlib
from pathlib import Path

import geopandas as gpd


OSM = Path("data/processed/inventory/osm_features.parquet")
ARCHIVE = Path("data/raw/3dglobfp/1202_25.0_43.75_26.25_45.0_BU_RO.zip")
DESTINATION = Path("data/processed/inventory/globfp.parquet")


def municipality(osm):
    features = gpd.read_parquet(osm, columns=["osm_id", "feature_kind", "geometry"])
    city = features[features.osm_id.eq("r377733") & features.feature_kind.eq("admin")].to_crs(3844)
    if len(city) != 1 or not city.is_valid.all():
        raise ValueError("Expected the single valid municipality polygon from the pinned OSM extract")
    return city.geometry


def prepare(osm, archive, output):
    expanded = municipality(osm).buffer(1000)
    bounds = expanded.to_crs(4326).total_bounds
    if not (25 <= bounds[0] <= bounds[2] <= 26.25 and 43.75 <= bounds[1] <= bounds[3] <= 45):
        raise ValueError("The municipal study area plus 1 km extends beyond GloBFP tile 1202")
    member = f"{archive.stem}.shp"
    tile = gpd.read_file(
        f"zip://{archive.resolve()}!{member}", bbox=tuple(bounds), columns=["FID", "Height"], engine="pyogrio",
    )
    if tile.crs.to_epsg() != 4326:
        raise ValueError("Expected EPSG:4326 for the pinned 3D-GloBFP tile")
    inside = tile.to_crs(3844).geometry.intersects(expanded.iloc[0])
    tile = tile[inside & tile.geometry.notna() & tile.Height.notna() & tile.Height.gt(0)].copy()
    tile["globfp_id"] = [
        f"3dglobfp-v2-1202-{fid}-{hashlib.sha256(geometry.wkb).hexdigest()[:12]}-{height:.6f}"
        for fid, height, geometry in zip(tile.FID, tile.Height, tile.geometry)
    ]
    tile["tile_id"] = "1202"
    tile["source_version"] = "3D-GloBFP-2025-v2"
    tile = tile.rename(columns={"FID": "globfp_fid", "Height": "height_m"})
    tile = tile[["globfp_id", "tile_id", "globfp_fid", "height_m", "source_version", "geometry"]]
    tile = tile.drop_duplicates("globfp_id").reset_index(drop=True)
    if tile.empty or not tile.is_valid.all():
        raise ValueError("GloBFP extraction is empty or includes invalid footprints")
    output.parent.mkdir(parents=True, exist_ok=True)
    pending = output.with_suffix(".parquet.part")
    tile.to_parquet(pending, index=False)
    pending.replace(output)
    print(f"{len(tile):,} 3D-GloBFP footprints in {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--osm", type=Path, default=OSM)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--output", type=Path, default=DESTINATION)
    args = parser.parse_args()
    prepare(args.osm, args.archive, args.output)
