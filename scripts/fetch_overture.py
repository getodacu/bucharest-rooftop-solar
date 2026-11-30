"""Cache a bounded Overture GeoParquet extract, retaining the complete row schema."""

import argparse
import json
from pathlib import Path
from urllib.parse import urlsplit

import pyarrow as pa
import pyarrow.dataset as ds
import pyarrow.fs as fs
import pyarrow.parquet as pq

from extract_osm import BBOX


RELEASE = "2026-11-18.0"
CACHE = Path("data/raw/overture") / RELEASE
KINDS = ("building", "building_part")


def overlaps(bbox):
    xmin, ymin, xmax, ymax = BBOX
    return (bbox["xmin"] <= xmax and bbox["xmax"] >= xmin
            and bbox["ymin"] <= ymax and bbox["ymax"] >= ymin)


def fetch(cache, ca_file):
    index = pq.read_table(cache / "collections.parquet", columns=["collection", "bbox", "assets"])
    selected = {kind: [] for kind in KINDS}
    for item in index.to_pylist():
        if item["collection"] in selected and overlaps(item["bbox"]):
            selected[item["collection"]].append(item["assets"]["aws"]["href"])

    xmin, ymin, xmax, ymax = BBOX
    spatial_filter = (
        (ds.field("bbox", "xmin") <= xmax)
        & (ds.field("bbox", "xmax") >= xmin)
        & (ds.field("bbox", "ymin") <= ymax)
        & (ds.field("bbox", "ymax") >= ymin)
    )
    s3 = fs.S3FileSystem(
        anonymous=True, region="us-west-2", request_timeout=30, connect_timeout=15,
        tls_ca_file_path=ca_file,
    )
    record = {"release": RELEASE, "acquisition_bbox": BBOX, "objects": {}}
    for kind, assets in selected.items():
        assert assets, f"Release index has no {kind} assets intersecting {BBOX}"
        blocks = []
        for url in sorted(assets):
            parsed = urlsplit(url)
            if parsed.hostname != "overturemaps-us-west-2.s3.us-west-2.amazonaws.com":
                raise ValueError(f"Unexpected Overture object host: {url}")
            key = "overturemaps-us-west-2" + parsed.path
            dataset = ds.dataset(key, filesystem=s3, format="parquet")
            table = dataset.to_table(filter=spatial_filter)
            print(f"{kind} {parsed.path.rsplit('/', 1)[-1]} {table.num_rows}", flush=True)
            blocks.append(table.append_column("source_asset", pa.array([url] * table.num_rows, type=pa.string())))
        output = pa.concat_tables(blocks)
        metadata = output.schema.metadata.copy()
        geo = json.loads(metadata[b"geo"])
        geo["columns"]["geometry"].pop("bbox", None)
        metadata[b"geo"] = json.dumps(geo).encode()
        target = cache / f"{kind}.parquet"
        pending = target.with_suffix(".parquet.part")
        pq.write_table(output.replace_schema_metadata(metadata), pending, compression="zstd")
        pending.replace(target)
        record["objects"][kind] = {
            "asset_urls": sorted(assets), "features": output.num_rows, "columns": output.column_names,
        }
    (cache / "extract.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--ca-file", default="/etc/ssl/cert.pem" if Path("/etc/ssl/cert.pem").is_file() else None)
    args = parser.parse_args()
    fetch(args.cache, args.ca_file)
