"""Build the offline, layered map of the iteration 2 release."""

import base64
import gzip
import html
import json
import re
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyogrio
import shapely
from extract_osm import PBF
from scipy.spatial import cKDTree
from solar_energy import PERIODS

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = Path(__file__).with_name("solar_atlas")
OUTPUT = ROOT / "outputs"
DEST = OUTPUT / "iteration2/bucharest-solar-atlas.html"
PERIOD = list(PERIODS)
CELL_WIDTH = 400  # metres between opposite sides of a regular hexagon in Stereo 70


def compact(obj):
    return json.dumps(obj, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def geojson(frame):
    frame = frame.to_crs(4326).copy()
    frame.geometry = shapely.transform(frame.geometry.array, lambda xy: np.round(xy, 7))
    return frame.to_json(drop_id=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def packed(text):
    return base64.b64encode(gzip.compress(text.encode(), compresslevel=6, mtime=0)).decode()


def period_columns(prefix, suffix=""):
    return [f"{prefix}{p}{suffix}" for p in PERIOD]


def load_buildings():
    energy = period_columns("screened_shaded_", "_kwh_m2")
    models = period_columns("screened_shaded_model_")
    ranks = period_columns("stable_sunniest_fifth_")
    reasons = period_columns("building_only_screen_status_")
    cols = [
        "building_id",
        "tile_id",
        "geometry",
        "sector",
        "roof_area_m2",
        *energy,
        *models,
        *ranks,
        *reasons,
    ]
    data = gpd.read_parquet(OUTPUT / "iteration2/solar_buildings.parquet", columns=cols)
    if not data.building_id.is_unique or data.geometry.is_empty.any() or data.geometry.isna().any():
        raise ValueError("Missing footprints or duplicate building IDs")
    census = pd.read_csv(OUTPUT / "experiments/iteration2_release_sector_period.csv").set_index(
        ["sector", "period"]
    )
    ranked = pd.read_csv(OUTPUT / "experiments/iteration2_release_rank_opportunity.csv").set_index(
        ["sector", "period"]
    )
    for sector, rows in data.groupby("sector"):
        for p, e, m, r in zip(PERIOD, energy, models, ranks):
            c, k = census.loc[sector, p], ranked.loc[sector, p]
            assert len(rows) == c.inventory_buildings
            assert rows[e].count() == c.v2_supported_buildings
            assert rows[e].notna().equals(rows[m].ne("unavailable").astype(bool))
            assert (
                rows[r].count() == k.eligible_flat_ranked_buildings
                and rows[r].sum() == k.stable_sunniest_fifth_buildings
            )
    return data, energy, models, ranks, reasons


def cell_summary(data, energy, ranks):
    # Assign exactly one interior point per footprint, irrespective of footprint area.
    x0, y0, x1, y1 = data.total_bounds
    radius = CELL_WIDTH / np.sqrt(3)
    xs = np.arange(x0 - CELL_WIDTH, x1 + CELL_WIDTH, CELL_WIDTH)
    ys = np.arange(y0 - CELL_WIDTH, y1 + CELL_WIDTH, radius * 1.5)
    centers = np.vstack(
        [np.column_stack((xs + (i % 2) * CELL_WIDTH / 2, np.full_like(xs, y))) for i, y in enumerate(ys)]
    )
    points = data.geometry.representative_point()
    _, index = cKDTree(centers).query(np.column_stack((points.x, points.y)))
    groups = data.groupby(index, sort=True)
    counts = groups.size()
    angles = np.radians(np.arange(30, 390, 60))
    vertices = centers[counts.index, None, :] + radius * np.column_stack((np.cos(angles), np.sin(angles)))
    cells = gpd.GeoDataFrame({"count": counts.values}, geometry=shapely.polygons(vertices), crs=data.crs)
    medians = groups[energy].median()
    cells["energy"] = nullable_rows(medians.round(1))
    cells["supported"] = groups[energy].count().values.tolist()
    cells["ranked"] = groups[ranks].count().values.tolist()
    cells["sunny"] = groups[ranks].sum().astype(int).values.tolist()
    assert counts.sum() == len(data)
    for key, totals in [
        ("supported", data[energy].count()),
        ("ranked", data[ranks].count()),
        ("sunny", data[ranks].sum()),
    ]:
        np.testing.assert_array_equal(np.array(cells[key].tolist()).sum(axis=0), totals)
    return cells, medians


def nullable_rows(frame):
    return frame.astype(object).where(frame.notna(), None).values.tolist()


def roof_chunks(data, energy, models, ranks, reasons):
    roofs = data[["building_id", "tile_id", "sector", "geometry"]].copy().to_crs(4326)
    roofs["area"] = data.roof_area_m2.round(1)
    roofs["energy"] = nullable_rows(data[energy].round(1))
    roofs["rank"] = nullable_rows(data[ranks])
    roofs["model"] = data[models].values.tolist()
    roofs["reason"] = data[reasons].values.tolist()
    chunks, tags = [], []
    for tile, rows in roofs.groupby("tile_id", sort=True):
        key = f"roofs-{tile}"
        chunks.append({"key": key, "bounds": rows.total_bounds.tolist()})
        tags.append(
            f'<script type="application/octet-stream" id="{html.escape(key, quote=True)}">{packed(geojson(rows.drop(columns="tile_id")))}</script>'
        )
    return chunks, "\n".join(tags)


def basemap():
    admin = gpd.read_parquet(OUTPUT / "inventory/admin.parquet")
    city = admin.loc[admin.admin_kind.eq("municipality")].geometry.iloc[0]
    # Surrounding streets and towns give orientation at the municipal edge.
    extent = gpd.GeoSeries([city.envelope.buffer(5000).envelope], crs=admin.crs)
    bbox = tuple(extent.to_crs(4326).total_bounds)

    def osm(layer, where, columns):
        return pyogrio.read_dataframe(
            ROOT / PBF, layer=layer, where=where, columns=columns, bbox=bbox
        ).to_crs(admin.crs)

    water = osm("multipolygons", "natural = 'water' OR landuse = 'reservoir'", [])
    rivers = osm("lines", "waterway IN ('river','canal')", [])
    parks = gpd.read_parquet(OUTPUT / "inventory/vegetation.parquet", columns=["geometry"])
    roads = osm(
        "lines",
        "highway IN ('motorway','trunk','primary','secondary','tertiary','residential','unclassified','living_street')",
        ["highway", "name"],
    )
    places = osm(
        "points",
        "name IS NOT NULL AND place IN ('town','village','suburb','quarter','neighbourhood')",
        ["name", "place"],
    )
    places["city"] = places.within(city)
    places = places.to_crs(4326).sort_values(["place", "name"])
    labels = [
        [row.name, row.place, round(row.geometry.y, 6), round(row.geometry.x, 6), bool(row.city)]
        for row in places.itertuples(index=False)
    ]

    # Group short road segments into local paths so Leaflet can cull them cheaply.
    roads["kind"] = np.select(
        [roads.highway.isin(["motorway", "trunk", "primary"]), roads.highway.isin(["secondary", "tertiary"])],
        ["arterial", "street"],
        default="local",
    )
    anchor = roads.geometry.centroid
    roads["gx"], roads["gy"] = anchor.x // 1200, anchor.y // 1200
    paths = []
    for (kind, _, _), group in roads.groupby(["kind", "gx", "gy"]):
        segments = shapely.get_parts(group.geometry.simplify(1.5).array)
        paths.append({"kind": kind, "geometry": shapely.multilinestrings(segments)})
    for kind, group in [("water", water), ("river", rivers), ("park", parks)]:
        for geom in group.clip(extent).geometry:
            if not geom.is_empty:
                paths.append({"kind": kind, "geometry": geom.simplify(2)})
    background = gpd.GeoDataFrame(paths, crs=admin.crs)
    # Street labels are drawn only at roof scale, with collision checks in the viewer.
    named = roads.dropna(subset=["name"]).copy()
    named["length"] = named.length
    named = named.sort_values("length", ascending=False).drop_duplicates(["name", "gx", "gy"])
    named.geometry = named.geometry.interpolate(0.5, normalized=True)
    named = named.to_crs(4326)
    street_labels = [[r.name, round(r.geometry.y, 6), round(r.geometry.x, 6)] for r in named.itertuples()]
    sectors = admin[admin.admin_kind.eq("sector")][["sector", "geometry"]].copy()
    sectors.geometry = sectors.geometry.simplify(2)
    return {
        "sectors": json.loads(geojson(sectors)),
        "paths": json.loads(geojson(background)),
        "places": labels,
        "streets": street_labels,
    }


def attribution():
    # Keep the full redistribution notice in the transferable HTML file.
    notice = html.escape((ROOT / "data-manifest/ATTRIBUTION.md").read_text())
    return re.sub(
        r"\[([^\]]+)\]\(([^)]+)\)",
        lambda m: (
            f'<a href="{m[2]}" target="_blank" rel="noopener">{m[1]}</a>'
            if m[2].startswith("https://")
            else m[1]
        ),
        notice,
    )


def main():
    data, energy, models, ranks, reasons = load_buildings()
    cells, medians = cell_summary(data, energy, ranks)
    chunks, tags = roof_chunks(data, energy, models, ranks, reasons)
    summary = {
        "total": len(data),
        "supported": data[energy].count().tolist(),
        "ranked": data[ranks].count().tolist(),
        "sunny": data[ranks].sum().astype(int).tolist(),
    }
    # Released values are displayed to one decimal. Breaks are citywide quintiles
    # at each scale, calculated before rounding and shared by every viewport.
    breaks = {
        name: frame.quantile([0.2, 0.4, 0.6, 0.8]).round(1).T.values.tolist()
        for name, frame in [("cells", medians), ("roofs", data[energy])]
    }
    meta = compact({"summary": summary, "chunks": chunks, "breaks": breaks})
    leaflet = TEMPLATE / "leaflet"
    content = (TEMPLATE / "index.html").read_text()
    for token, value in {
        "LEAFLET_CSS": (leaflet / "leaflet.css").read_text(),
        "CSS": (TEMPLATE / "atlas.css").read_text(),
        "LEAFLET_JS": (leaflet / "leaflet.js").read_text().split("//# sourceMappingURL=")[0],
        "LICENSE": html.escape((leaflet / "LICENSE").read_text()),
        "NOTICE": attribution(),
        "JS": (TEMPLATE / "atlas.js").read_text(),
        "META": meta,
        "CONTEXT": packed(compact(basemap())),
        "CELLS": packed(geojson(cells)),
        "CHUNKS": tags,
    }.items():
        content = content.replace(f"<!--{token}-->", value)
    temp = DEST.with_suffix(".html.tmp")
    temp.write_text(content)
    temp.replace(DEST)
    print(
        f"{DEST} · {len(data):,} roofs · {len(cells):,} populated cells · {DEST.stat().st_size / 1e6:.1f} MB"
    )


if __name__ == "__main__":
    main()
