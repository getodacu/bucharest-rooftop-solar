"""Extract Bucharest features and their untouched tags from a pinned Romania PBF."""

import argparse
import json
from pathlib import Path

import geopandas as gpd
import osmium
import shapely
from shapely.geometry import Point


BBOX = (25.90, 44.30, 26.29, 44.58)
PBF = "data/raw/geofabrik/romania-261101.osm.pbf"
CACHE = "data/processed/inventory/osm_features.parquet"


def inside(location):
    return location.valid() and BBOX[0] <= location.lon <= BBOX[2] and BBOX[1] <= location.lat <= BBOX[3]


def area_in_bbox(area):
    for ring in area.outer_rings():
        x0, y0, x1, y1 = 180.0, 90.0, -180.0, -90.0
        for node in ring:
            if not node.location.valid():
                continue
            lon, lat = node.lon, node.lat
            if BBOX[0] <= lon <= BBOX[2] and BBOX[1] <= lat <= BBOX[3]:
                return True
            x0, y0 = min(x0, lon), min(y0, lat)
            x1, y1 = max(x1, lon), max(y1, lat)
        if x0 <= BBOX[2] and x1 >= BBOX[0] and y0 <= BBOX[3] and y1 >= BBOX[1]:
            return True
    return False


def kinds(tags):
    result = []
    if tags.get("building") not in (None, "no", "entrance"):
        result.append("outline")
    if tags.get("building:part") not in (None, "no"):
        result.append("part")
    if tags.get("boundary") == "administrative":
        result.append("admin")
    if tags.get("natural") == "wood" or tags.get("landuse") == "forest" or tags.get("leisure") in (
        "park",
        "garden",
        "nature_reserve",
    ):
        result.append("vegetation")
    return result


def extract(source, output):
    area_keys = osmium.filter.KeyFilter("building", "building:part", "boundary", "natural", "landuse", "leisure")
    reader = osmium.FileProcessor(str(source)).with_locations("flex_mem").with_areas(area_keys)
    reader = reader.with_filter(osmium.filter.KeyFilter(
        "building", "building:part", "boundary", "natural", "landuse", "leisure",
    ))
    factory = osmium.geom.WKBFactory()
    records = []
    building_ways = {}

    def emit(ident, kind, tags, geometry):
        records.append({
            "osm_id": ident,
            "feature_kind": kind,
            "tags": json.dumps(dict(tags), sort_keys=True, ensure_ascii=False),
            "geometry": geometry,
        })

    for obj in reader:
        tags = obj.tags
        if obj.is_node():
            if inside(obj.location):
                geometry = Point(obj.lon, obj.lat)
                if tags.get("natural") == "tree":
                    emit(f"n{obj.id}", "tree", tags, geometry)
                if tags.get("building") not in (None, "no", "entrance"):
                    emit(f"n{obj.id}", "building_node", tags, geometry)
        elif obj.is_way():
            if tags.get("building") not in (None, "no", "entrance") or tags.get("building:part") not in (None, "no"):
                for node in obj.nodes:
                    if inside(node.location):
                        building_ways[obj.id] = (dict(tags), Point(node.lon, node.lat))
                        break
        elif obj.is_area():
            feature_kinds = kinds(tags)
            if not feature_kinds or not area_in_bbox(obj):
                continue
            ident = f"{'w' if obj.from_way() else 'r'}{obj.orig_id()}"
            try:
                geometry = shapely.from_wkb(bytes.fromhex(factory.create_multipolygon(obj)))
            except (osmium.InvalidLocationError, RuntimeError):
                emit(ident, "invalid_area", tags, None)
                continue
            for kind in feature_kinds:
                emit(ident, kind, tags, geometry)
            if obj.from_way():
                building_ways.pop(obj.orig_id(), None)

    assembled_ways = {rec["osm_id"] for rec in records if rec["feature_kind"] in ("outline", "part")}
    for way_id, (tags, anchor) in building_ways.items():
        if f"w{way_id}" not in assembled_ways:
            emit(f"w{way_id}", "unassembled_way", tags, anchor)

    extracted = gpd.GeoDataFrame(records, geometry="geometry", crs="EPSG:4326")
    assert not extracted.duplicated(["osm_id", "feature_kind"]).any()
    extracted = extracted.sort_values(["feature_kind", "osm_id"], ignore_index=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    extracted.to_parquet(output)
    with osmium.io.Reader(str(source)) as source_reader:
        timestamp = source_reader.header().get("osmosis_replication_timestamp")
    print(json.dumps({
        "acquisition_bbox": BBOX,
        "pbf_timestamp": timestamp,
        "features": extracted.feature_kind.value_counts().to_dict(),
        "output": str(output),
    }, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path(PBF))
    parser.add_argument("--output", type=Path, default=Path(CACHE))
    args = parser.parse_args()
    extract(args.source, args.output)
