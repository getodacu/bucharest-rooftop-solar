#!/bin/sh
set -eu

osm=data/raw/geofabrik
pbf=romania-261101.osm.pbf
osm_url=https://download.geofabrik.de/europe/romania
release=2026-11-18.0
stac=https://stac.overturemaps.org/$release
overture=data/raw/overture/$release
python=${PYTHON:-.venv/bin/python}
mkdir -p "$osm" "$overture"

if [ ! -f "$osm/$pbf" ]; then
    curl -fsSL --retry 3 --connect-timeout 15 --max-time 60 "$osm_url/$pbf.md5" -o "$osm/$pbf.md5"
    curl -fSL --retry 3 --connect-timeout 20 --max-time 600 --continue-at - "$osm_url/$pbf" -o "$osm/$pbf.part"
    md5_expected=$(cut -d ' ' -f 1 "$osm/$pbf.md5")
    md5_actual=$("$python" -c 'import hashlib,sys; print(hashlib.file_digest(open(sys.argv[1], "rb"), "md5").hexdigest())' "$osm/$pbf.part")
    [ "$md5_expected" = "$md5_actual" ]
    mv "$osm/$pbf.part" "$osm/$pbf"
fi
printf '%s  %s\n' "846aca2193396961fa415c72f77945c9f36ca8be7fd5ee8a5c3cddb769269b47" "$osm/$pbf" | shasum -a 256 --check

if [ ! -f "$overture/extract.json" ] || [ ! -f "$overture/building.parquet" ] || [ ! -f "$overture/building_part.parquet" ]; then
    curl -fsSL --retry 3 --connect-timeout 15 --max-time 90 "$stac/catalog.json" -o "$overture/catalog.json"
    curl -fsSL --retry 3 --connect-timeout 15 --max-time 120 "$stac/collections.parquet" -o "$overture/collections.parquet"
    for kind in building building_part; do
        curl -fsSL --retry 3 --connect-timeout 15 --max-time 90 "$stac/buildings/$kind/collection.json" \
            -o "$overture/$kind-collection.json"
    done
    "$python" scripts/fetch_overture.py --cache "$overture"
fi
