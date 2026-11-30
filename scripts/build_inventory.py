"""Reconcile the pinned outlines and parts and audit the municipal inventory."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import re
import time

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from fetch_overture import CACHE as OVERTURE_CACHE
from inventory_attributes import (
    building_class, estimated_top, facet_support, floor_top, height_inputs, length,
    minimum_height, roof_attributes, tag_complete,
)
from extract_osm import CACHE as OSM_CACHE


CRS = "EPSG:3844"
CITY_ID = "r377733"
SECTOR_IDS = ("r7960954", "r7960953", "r7960937", "r7960957", "r7960956", "r7960955")
OUTPUT = Path("outputs/inventory")
OV_FIELDS = (
    "id", "building_id", "class", "subtype", "height", "min_height", "is_underground",
    "num_floors", "min_floor", "roof_shape", "roof_direction", "roof_orientation",
    "roof_height", "sources", "has_parts",
)


def polygonal(geometry):
    if geometry is None or geometry.is_empty:
        return None
    geometry = shapely.make_valid(geometry)
    if geometry.geom_type == "GeometryCollection":
        geometry = shapely.union_all([polygonal(part) for part in geometry.geoms])
    if geometry.geom_type == "MultiPolygon" and len(geometry.geoms) == 1:
        geometry = geometry.geoms[0]
    return geometry if geometry.geom_type in ("Polygon", "MultiPolygon") and geometry.area > 0.05 else None


def checked_geometry(frame):
    frame = frame.copy()
    frame["geometry_status"] = np.where(frame.is_valid, "valid", "repaired")
    invalid = frame[~frame.is_valid | frame.geom_type.eq("MultiPolygon")].index
    frame.loc[invalid, "geometry"] = frame.loc[invalid].geometry.map(polygonal)
    bad = frame[frame.geometry.isna() | (frame.area <= 0.05)].copy()
    frame = frame.drop(index=bad.index)
    return frame, bad


def boundaries(osm):
    ids = [CITY_ID, *SECTOR_IDS]
    picked = osm[osm.feature_kind.eq("admin")].set_index("osm_id").reindex(ids).reset_index()
    picked, bad = checked_geometry(picked)
    if len(picked) != 7 or len(bad):
        raise ValueError("The pinned municipality and six sectors must have valid polygon boundaries")
    picked["name"] = picked.tags.map(lambda tags: json.loads(tags)["name"])
    picked["admin_kind"] = ["municipality"] + ["sector"] * 6
    picked["sector"] = pd.array([pd.NA, *range(1, 7)], dtype="Int8")
    city = picked.geometry.iloc[0]
    sectors = picked.geometry.iloc[1:].to_numpy()
    sector_union = shapely.union_all(sectors)
    shared = np.triu(
        shapely.area(shapely.intersection(sectors[:, None], sectors[None, :])), 1,
    )
    boundary_check = {
        "municipality_osm_id": CITY_ID,
        "municipality_area_km2": city.area / 1e6,
        "sector_union_area_km2": sector_union.area / 1e6,
        "municipality_minus_sector_union_m2": city.difference(sector_union).area,
        "sector_union_minus_municipality_m2": sector_union.difference(city).area,
        "sum_pairwise_sector_overlap_m2": shared.sum(),
        "sectors_valid": len(sectors),
    }
    assert city.difference(sector_union).area < 0.01 * city.area, boundary_check
    return picked, boundary_check


def pairs_between(left, right, minimum_area=0.05):
    i, j = shapely.STRtree(right).query(left, predicate="intersects")
    area = shapely.area(shapely.intersection(left[i], right[j]))
    positive = area > minimum_area
    i, j, area = i[positive], j[positive], area[positive]
    a, b = shapely.area(left)[i], shapely.area(right)[j]
    return pd.DataFrame({
        "left_i": i, "right_i": j, "intersection_m2": area,
        "cover_left": area / a, "cover_right": area / b, "iou": area / (a + b - area),
    })


def assign_sectors(frame, admin):
    geom = frame.geometry.to_numpy()
    city = admin.geometry.iloc[0]
    parts = admin.geometry.iloc[1:].to_numpy()
    index = shapely.STRtree(geom)
    sector_i, building_i = index.query(parts, predicate="covers")
    sector_number = np.full(len(geom), 7, dtype=np.int8)
    np.minimum.at(sector_number, building_i, sector_i + 1)
    count = np.bincount(building_i, minlength=len(geom))
    partly_covered = np.flatnonzero(sector_number == 7)
    hit = pairs_between(geom[partly_covered], parts)
    winners = hit.sort_values(
        ["left_i", "intersection_m2", "right_i"], ascending=[True, False, True],
    ).drop_duplicates("left_i")
    sector_number[partly_covered[winners.left_i]] = (winners.right_i + 1).to_numpy()
    partial_counts = hit[hit.cover_left.ge(0.01)].groupby("left_i").size()
    count[partly_covered[partial_counts.index]] = partial_counts.to_numpy()
    anchors = shapely.point_on_surface(geom)
    city_fraction = np.zeros(len(geom))
    shapely.prepare(city)
    touching = shapely.intersects(city, geom)
    contained = shapely.covers(city, geom)
    city_fraction[contained] = 1.0
    crossing = touching & ~contained
    city_fraction[crossing] = (
        shapely.area(shapely.intersection(city, geom[crossing])) / shapely.area(geom[crossing])
    )
    inside = (shapely.covers(city, anchors) | (city_fraction >= 0.5)) & (sector_number <= 6)
    assigned = pd.array(sector_number, dtype="Int8")
    assigned[~inside] = pd.NA
    frame = frame.reset_index(drop=True).copy()
    frame["sector"] = assigned
    frame["inside_city"] = inside
    frame["city_fraction"] = city_fraction
    frame["sector_overlap_count"] = count
    return frame


def original_osm_id(sources):
    for source in (() if sources is None else sources):
        if source["dataset"] != "OpenStreetMap" or source["property"] not in (None, "", "/geometry", "geometry"):
            continue
        match = re.fullmatch(r"([nwr][0-9]+)(?:@[0-9]+)?", source["record_id"] or "")
        if match:
            return match.group(1)
    return None


def prepare(frame, kind, buffer, admin):
    frame, invalid = checked_geometry(frame)
    frame = frame[frame.geometry.intersects(buffer)].copy()
    frame = assign_sectors(frame, admin)
    frame["feature_id"] = frame["osm_id"] if kind == "osm" else frame["id"]
    if kind == "osm":
        frame["declared_osm_id"] = frame["osm_id"]
        frame["tag_count"] = frame.tags.str.count('":')
        frame["relation_origin"] = frame.osm_id.str.startswith("r")
        frame = frame.sort_values(
            ["relation_origin", "tag_count", "feature_id"], ascending=[False, False, True],
        )
    else:
        frame["declared_osm_id"] = frame.sources.map(original_osm_id)
        frame = frame.sort_values("feature_id")
    return frame.reset_index(drop=True), invalid


def remove_duplicates(frame, is_part=False):
    frame = frame.copy()
    frame["shape_key"] = shapely.to_wkb(shapely.normalize(frame.geometry.to_numpy()))
    group_keys = ["shape_key"]
    if is_part:
        if "tags" in frame:
            tags = frame.tags.map(json.loads)
            frame["stack_key"] = tags.map(lambda data: (data.get("height"), data.get("min_height")))
        else:
            frame["stack_key"] = list(zip(frame.height.fillna(-1), frame.min_height.fillna(-1)))
        group_keys.append("stack_key")
    frame["retained_feature_id"] = frame.groupby(group_keys, sort=False).feature_id.transform("first")
    duplicates = frame.loc[frame.feature_id.ne(frame.retained_feature_id)].copy()
    unique = frame.loc[frame.feature_id.eq(frame.retained_feature_id)].copy()
    columns = ["shape_key", "retained_feature_id"] + (["stack_key"] if is_part else [])
    return unique.drop(columns=columns).reset_index(drop=True), duplicates.drop(columns=["shape_key", *columns[2:]])


def source_match(osm, overture, parts=False):
    pairs = pairs_between(osm.geometry.to_numpy(), overture.geometry.to_numpy())
    a_ids = osm["feature_id"].to_numpy()
    b_ids = overture["feature_id"].to_numpy()
    ov_source_ids = overture["declared_osm_id"].fillna("").to_numpy()
    pairs["osm_id"] = a_ids[pairs.left_i]
    pairs["overture_id"] = b_ids[pairs.right_i]
    pairs["shared_source_id"] = pairs["osm_id"].eq(ov_source_ids[pairs.right_i])
    eligible = pairs[pairs.shared_source_id & pairs.cover_left.ge(0.25) | pairs.iou.ge(0.995 if parts else 0.50)]
    if parts:
        eligible = eligible[
            eligible.shared_source_id | (ov_source_ids[eligible.right_i] == "")
        ]
    eligible = eligible.sort_values(
        ["shared_source_id", "iou", "osm_id", "overture_id"],
        ascending=[False, False, True, True],
    )
    used_osm, used_ov, chosen = set(), set(), []
    for candidate in eligible.itertuples():
        if candidate.left_i not in used_osm and candidate.right_i not in used_ov:
            used_osm.add(candidate.left_i)
            used_ov.add(candidate.right_i)
            chosen.append(candidate.Index)
    matches = pairs.loc[chosen].copy()
    pairs["chosen"] = pairs.index.isin(chosen)
    overlap = pairs.groupby("left_i").cover_left.sum().clip(upper=1)
    osm_status = osm[["feature_id", "sector", "geometry"]].rename(columns={"feature_id": "osm_id"}).copy()
    osm_status["overlap_share_upper"] = overlap.reindex(osm_status.index, fill_value=0.0)
    osm_status["match_status"] = "osm_supplement"
    if not parts:
        osm_status.loc[osm_status.overlap_share_upper.gt(0.10), "match_status"] = "unresolved_overlap"
    known_source = osm_status.osm_id.isin(ov_source_ids)
    osm_status.loc[known_source, "match_status"] = "source_id_spatial_conflict"
    osm_status.loc[list(used_osm), "match_status"] = "matched"
    return matches, pairs, osm_status


def paired_inputs(osm, overture, matches, osm_status):
    matched = matches.set_index("right_i").to_dict("index")
    osm_rows = osm.to_dict("records")
    ov_rows = overture.to_dict("records")
    for index, ov in enumerate(ov_rows):
        match = matched.get(index)
        osm_row = osm_rows[match["left_i"]] if match else None
        yield ov, osm_row, match, "overture"
    for index in osm_status.index[osm_status.match_status.eq("osm_supplement")]:
        yield osm_rows[index], osm_rows[index], None, "osm"


def basic_row(row, osm, match, native, prefix=""):
    tags = json.loads(osm["tags"]) if osm else {}
    ov = row if native == "overture" else {}
    group = building_class(tags, ov)
    geometry = row["geometry"]
    height = height_inputs(tags, ov)
    roof = roof_attributes(tags, ov)
    sources = ov.get("sources")
    return {
        "building_id": f"{native}:{row['feature_id']}" if not prefix else None,
        "feature_id": f"{prefix}{native}:{row['feature_id']}",
        "osm_id": osm["osm_id"] if osm else row.get("declared_osm_id"),
        "overture_id": ov.get("id"),
        "native_parent_id": ov.get("building_id"),
        "native_dataset": (
            "OpenStreetMap" if native == "osm" else
            sources[0]["dataset"] if sources is not None and len(sources) else "Overture Maps Foundation"
        ),
        "overture_sources": json.dumps(list(sources), ensure_ascii=False, sort_keys=True) if sources is not None else None,
        "geometry_source": native,
        "geometry_status": row["geometry_status"],
        "geometry": geometry,
        "roof_area_m2": geometry.area,
        "inside_city": row["inside_city"],
        "sector": row["sector"],
        "sector_overlap_count": row["sector_overlap_count"],
        "city_fraction": row["city_fraction"],
        "osm_building_tag": tags.get("building"),
        "osm_part_tag": tags.get("building:part"),
        "overture_class": ov.get("class"),
        "overture_subtype": ov.get("subtype"),
        "building_class": group,
        "osm_source_height": tags.get("source:height"),
        "osm_height_tag": tags.get("height"),
        "osm_levels_tag": tags.get("building:levels"),
        "osm_tags": osm["tags"] if osm else None,
        "match_iou": match["iou"] if match else None,
        "match_shared_source_id": match["shared_source_id"] if match else None,
        "is_underground": ov.get("is_underground") is True or tags.get("location") == "underground"
        or tags.get("building") == "underground",
        "base_height_m": minimum_height(tags, ov, group),
        "roof_tags_complete": tag_complete(roof),
        **height,
        **roof,
    }


def read_globfp(path, height_field, buildings):
    target = gpd.read_parquet(path) if path.suffix == ".parquet" else gpd.read_file(path)
    selected = gpd.GeoDataFrame({
        "height_m": target[height_field].map(lambda value: length(value, 1, 220)),
        "globfp_id": target["globfp_id"] if "globfp_id" in target else target.index.astype(str),
        "geometry": target.geometry,
    }, geometry="geometry", crs=target.crs).to_crs(CRS)
    selected, _ = checked_geometry(selected[selected.height_m.notna()].reset_index(drop=True))
    selected = selected.reset_index(drop=True)
    intersection = pairs_between(buildings.geometry.to_numpy(), selected.geometry.to_numpy())
    chosen = intersection[intersection.iou.ge(0.60)].sort_values(
        ["iou", "left_i", "right_i"], ascending=[False, True, True],
    )
    left_ids, right_ids, retained = set(), set(), []
    for pair in chosen.itertuples():
        if pair.left_i not in left_ids and pair.right_i not in right_ids:
            left_ids.add(pair.left_i)
            right_ids.add(pair.right_i)
            retained.append(pair.Index)
    chosen = chosen.loc[retained]
    return {
        row.left_i: (selected.height_m.iloc[row.right_i], selected.globfp_id.iloc[row.right_i], row.iou)
        for row in chosen.itertuples()
    }


def compare_height_methods(buildings, globfp, output):
    records = []
    for index, building in enumerate(buildings):
        if not building["inside_city"]:
            continue
        reference = building["osm_height_m"] or building["overture_height_m"]
        if reference is None:
            continue
        floor = floor_top(building, building["building_class"], building)
        model = globfp.get(index)
        if floor is None and model is None:
            continue
        records.append({
            "building_id": building["building_id"],
            "sector": building["sector"],
            "building_class": building["building_class"],
            "roof_area_m2": building["roof_area_m2"],
            "reported_m": reference,
            "reported_source": "osm_reported" if building["osm_height_m"] else "overture_reported",
            "reported_osm_source_tag": building["osm_source_height"],
            "floor_m": floor[0] if floor else None,
            "floor_source": floor[3] if floor else None,
            "globfp_m": model[0] if model else None,
            "globfp_iou": model[2] if model else None,
        })
    frame = pd.DataFrame(records)
    frame.to_parquet(output / "height_validation_pairs.parquet", index=False)
    if frame.empty:
        return {}
    metrics = []
    precedences = {}
    apartments = frame.building_class.eq("apartments")
    for group, data in (("all", frame), ("apartments", frame[apartments]), ("other", frame[~apartments])):
        for cohort, subset in (
            ("available_for_method", data), ("both_available", data.dropna(subset=["floor_m", "globfp_m"])),
        ):
            method_mae = {}
            for col in ("floor_m", "globfp_m"):
                observed = subset.dropna(subset=[col])
                residual = observed[col] - observed.reported_m
                if observed.empty:
                    continue
                method_mae[col] = residual.abs().mean()
                metrics.append({
                    "group": group, "cohort": cohort, "candidate_method": col,
                    "n_buildings": len(observed), "roof_area_m2": observed.roof_area_m2.sum(),
                    "mean_signed_difference_m": residual.mean(), "median_signed_difference_m": residual.median(),
                    "mean_absolute_difference_m": method_mae[col],
                    "p90_absolute_difference_m": residual.abs().quantile(0.9),
                    "rmse_m": np.sqrt((residual ** 2).mean()),
                })
            if group != "all" and cohort == "both_available":
                precedences[group] = (
                    "floors_before_globfp" if len(subset) >= 30 and method_mae["floor_m"] < method_mae["globfp_m"]
                    else "globfp_before_floors"
                )
    pd.DataFrame(metrics).to_csv(output / "height_validation_metrics.csv", index=False)
    return precedences


def derive_building_heights(buildings, globfp, precedences):
    for index, row in enumerate(buildings):
        h_globfp, id_globfp, iou_globfp = globfp.get(index, (None, None, None))
        group = row["building_class"]
        comparison_group = "apartments" if group == "apartments" else "other"
        prefer_floors = precedences.get(comparison_group) == "floors_before_globfp"
        height, low, high, source = estimated_top(row, group, row["roof_area_m2"], row, h_globfp, prefer_floors)
        if row["height_conflict"]:
            low = min(low, row["overture_height_m"])
            high = max(high, row["overture_height_m"])
        row.update(
            height_m=height, height_low_m=low, height_high_m=high, height_source=source,
            globfp_height_m=h_globfp, globfp_id=id_globfp, globfp_iou=iou_globfp,
        )


def join_parts(parts, buildings, duplicate_aliases):
    building_geoms = np.array([row["geometry"] for row in buildings])
    part_geoms = np.array([row["geometry"] for row in parts])
    hits = pairs_between(part_geoms, building_geoms)
    hits["parent_area"] = shapely.area(building_geoms)[hits.right_i]
    best = hits[hits.cover_left.ge(0.75)].sort_values(
        ["left_i", "cover_left", "parent_area", "right_i"], ascending=[True, False, True, True],
    ).drop_duplicates("left_i").set_index("left_i")
    by_ov = {row["overture_id"]: i for i, row in enumerate(buildings) if row["overture_id"]}
    for duplicate, chosen in duplicate_aliases.items():
        if chosen in by_ov:
            by_ov[duplicate] = by_ov[chosen]
    grouped = defaultdict(list)
    for index, part in enumerate(parts):
        ov_parent = by_ov.get(part["native_parent_id"])
        parent_index = None
        coverage = 0.0
        join = "orphan"
        if ov_parent is not None:
            coverage = part_geoms[index].intersection(building_geoms[ov_parent]).area / part["roof_area_m2"]
            if coverage >= 0.20:
                parent_index, join = ov_parent, "overture_parent_id"
        if parent_index is None and index in best.index:
            hit = best.loc[index]
            parent_index, coverage, join = int(hit.right_i), hit.cover_left, "spatial_containment"
        parent = buildings[parent_index] if parent_index is not None else None
        base = part["base_height_m"]
        group = parent["building_class"] if parent else "unknown"
        height, low, high, source = estimated_top(part, group, part["roof_area_m2"], part)
        height_semantics = "ok"
        if source in ("osm_reported", "overture_reported") and height <= base + 0.25:
            height_semantics = "reported_top_at_or_below_base"
        if source == "imputed" or height <= base + 0.25:
            if parent and parent["height_m"] > base + 0.25:
                height = parent["height_m"]
                low = parent["height_low_m"]
                high = parent["height_high_m"]
                source = "parent_" + parent["height_source"]
            else:
                height, low, high, source = base + 3.0, base + 0.5, base + 6.0, "imputed_part"
        facet = facet_support(part["geometry"], part, height, base)
        if part["roof_tags_complete"]:
            if source not in ("osm_reported", "overture_reported") or height_semantics != "ok":
                facet = "part_top_unresolved"
            elif (part["roof_height_m"] or 0) > height - base + 0.25:
                facet = "inconsistent_top_base_rise"
            elif part["osm_part_tag"] in ("steps", "stairway", "ramp"):
                facet = "mapped_nonroof_part"
        part.update(
            building_id=parent["building_id"] if parent else part["feature_id"],
            inside_city=parent["inside_city"] if parent else part["inside_city"],
            sector=parent["sector"] if parent else part["sector"], building_class=group,
            part_parent_status=join, part_inside_parent_fraction=coverage,
            part_parent_area_fraction=(part["roof_area_m2"] * coverage / parent["roof_area_m2"]) if parent else None,
            height_m=height, height_low_m=max(base + 0.25, min(low, height)), height_high_m=max(high, height),
            height_source=source, part_height_status=height_semantics, facet_support=facet,
            facet_eligible=facet == "candidate",
        )
        if parent is not None:
            grouped[parent_index].append(part)
    return grouped


def obstacles_for(buildings, parts, grouped):
    obstacles = []
    for index, building in enumerate(buildings):
        components = grouped.get(index, [])
        geometry = building["geometry"]
        roof = polygonal(geometry.difference(shapely.union_all([part["geometry"] for part in components]))) if components else geometry
        part_share = 1 - ((roof.area if roof is not None else 0) / geometry.area)
        evidence = [part for part in components if part["height_source"] in ("osm_reported", "overture_reported")]
        if part_share >= 0.2 and evidence and building["height_source"] == "imputed":
            peak = max(evidence, key=lambda part: part["height_m"])
            building.update(
                height_m=peak["height_m"], height_low_m=peak["height_low_m"],
                height_high_m=peak["height_high_m"], height_source="linked_parts",
            )
        facet = facet_support(geometry, building, building["height_m"])
        building.update(
            linked_part_count=len(components),
            linked_part_coverage=part_share,
            eligible_part_count=sum(p["facet_eligible"] for p in components),
            facet_eligible=facet == "candidate", facet_support=facet,
        )
        if roof is not None:
            obstacles.append({
                **building, "obstacle_id": building["building_id"], "geometry": roof,
                "obstacle_type": "outline", "base_height_m": 0.0, "roof_area_m2": roof.area,
            })
    for part in parts:
        obstacles.append({
            **part, "obstacle_id": part["feature_id"],
            "obstacle_type": "part" if part["part_parent_status"] != "orphan" else "orphan_part",
        })
    return obstacles


def geoframe(records):
    return gpd.GeoDataFrame(records, geometry="geometry", crs=CRS)


def tree_and_park(osm, buffer, admin):
    trees = osm[osm.feature_kind.eq("tree") & osm.intersects(buffer)].copy()
    props = trees.tags.map(json.loads)
    trees["height_m"] = props.map(lambda tags: length(tags.get("height"), 0.5, 65))
    trees["crown_diameter_m"] = props.map(lambda tags: length(
        tags.get("diameter_crown") or tags.get("crown:diameter"), 0.25, 50,
    ))
    trees["leaf_type"] = props.map(lambda tags: tags.get("leaf_type"))
    trees["leaf_cycle"] = props.map(lambda tags: tags.get("leaf_cycle"))
    trees["tree_id"] = "osm:" + trees.osm_id
    trees["source"] = "osm"
    # Tree points do not intersect sector polygons with positive area.
    points = trees.geometry.to_numpy()
    i, j = shapely.STRtree(admin.geometry.iloc[1:].to_numpy()).query(points, predicate="covered_by")
    sector = pd.array([pd.NA] * len(points), dtype="Int8")
    sector[i] = j + 1
    trees["sector"] = sector
    park = osm[osm.feature_kind.eq("vegetation") & osm.intersects(buffer)].copy()
    park, _ = checked_geometry(park)
    return trees, park


def canonical_overlap_ledger(buildings, output):
    geometry = buildings.geometry.to_numpy()
    overlaps = pairs_between(geometry, geometry)
    overlaps = overlaps[overlaps.left_i.lt(overlaps.right_i)].sort_values(["left_i", "right_i"]).copy()
    for side in ("left", "right"):
        indices = overlaps[f"{side}_i"]
        overlaps[f"{side}_building_id"] = buildings.building_id.to_numpy()[indices]
        overlaps[f"{side}_sector"] = buildings.sector.to_numpy()[indices]
    participant_indices = np.concatenate((overlaps.left_i, overlaps.right_i))
    participant_iou = np.tile(overlaps.iou.to_numpy(), 2)
    maximum_iou = np.zeros(len(buildings))
    np.maximum.at(maximum_iou, participant_indices, participant_iou)
    buildings["outline_overlap_count"] = np.bincount(participant_indices, minlength=len(buildings))
    buildings["outline_overlap_max_iou"] = maximum_iou
    overlaps["disposition"] = "distinct_mapped_ids_retained"
    overlaps.drop(columns=["left_i", "right_i"]).to_parquet(
        output / "canonical_overlap_pairs.parquet", index=False,
    )
    return {
        "canonical_footprint_overlap_pairs": len(overlaps),
        "canonical_footprint_overlap_pairs_iou_gt_0_5": overlaps.iou.gt(0.5).sum(),
        "canonical_footprint_overlap_pairs_iou_gt_0_9": overlaps.iou.gt(0.9).sum(),
        "canonical_pairwise_intersection_m2": overlaps.intersection_m2.sum(),
    }


def emit_audits(output, buildings, osm, overture, matches, osm_status, duplicates, parts, trees):
    sector_counts = []
    for sector in range(1, 7):
        city = buildings[buildings.sector.eq(sector)]
        os = osm[osm.sector.eq(sector)]
        ov = overture[overture.sector.eq(sector)]
        status = osm_status[osm_status.sector.eq(sector)]
        matched = matches[matches.left_i.isin(os.index)]
        part = parts[parts.sector.eq(sector)]
        row = {
            "sector": sector, "canonical_buildings": len(city), "roof_area_m2": city.roof_area_m2.sum(),
            "osm_outlines": len(os), "osm_outline_area_m2": os.area.sum(),
            "overture_outlines": len(ov), "overture_outline_area_m2": ov.area.sum(),
            "matched_outlines": len(matched), "matched_iou_median": matched.iou.median(),
            "matched_iou_p10": matched.iou.quantile(0.1), "same_osm_lineage_matches": matched.shared_source_id.sum(),
            "osm_supplement_outlines": status.match_status.eq("osm_supplement").sum(),
            "osm_unresolved_overlap": status.match_status.eq("unresolved_overlap").sum(),
            "osm_source_id_conflict": status.match_status.eq("source_id_spatial_conflict").sum(),
            "overture_unmatched": (~ov.index.isin(matches.right_i)).sum(),
            "source_exact_duplicates": duplicates.sector.eq(sector).sum(),
            "height_reported": city.height_source.isin(["osm_reported", "overture_reported"]).sum(),
            "height_globfp": city.height_source.eq("globfp_2020").sum(),
            "height_floor_derived": city.height_source.isin(["osm_floors", "overture_floors"]).sum(),
            "height_linked_parts": city.height_source.eq("linked_parts").sum(),
            "height_imputed": city.height_source.eq("imputed").sum(),
            "height_conflicts": city.height_conflict.sum(),
            "roof_shape": city.roof_shape.notna().sum(), "flat_tag": city.roof_shape.eq("flat").sum(),
            "roof_pitch": city.roof_pitch_deg.notna().sum(), "roof_height": city.roof_height_m.notna().sum(),
            "roof_direction": city.roof_direction_deg.notna().sum(),
            "roof_orientation": city.roof_orientation.notna().sum(),
            "roof_tags_complete": city.roof_tags_complete.sum(), "facet_eligible_outlines": city.facet_eligible.sum(),
            "linked_parts": part.part_parent_status.ne("orphan").sum(),
            "orphan_parts": part.part_parent_status.eq("orphan").sum(),
            "eligible_part_facets": part.facet_eligible.sum(),
            "buildings_with_eligible_part": city.eligible_part_count.gt(0).sum(),
            "cross_sector_buildings": city.sector_overlap_count.gt(1).sum(),
            "cross_municipal_buildings": city.city_fraction.lt(1 - 1e-8).sum(),
            "buildings_with_outline_overlap": city.outline_overlap_count.gt(0).sum(),
            "buildings_with_outline_overlap_iou_gt_0_5": city.outline_overlap_max_iou.gt(0.5).sum(),
            "repaired_canonical_geometries": city.geometry_status.eq("repaired").sum(),
            "mapped_tree_nodes": trees.sector.eq(sector).sum(),
        }
        for col in ("height_reported", "height_globfp", "height_floor_derived", "height_linked_parts",
                    "height_imputed", "roof_shape", "roof_tags_complete", "facet_eligible_outlines"):
            row[f"{col}_fraction"] = row[col] / len(city)
        sector_counts.append(row)
    pd.DataFrame(sector_counts).to_csv(output / "coverage_by_sector.csv", index=False)
    grouped = buildings.groupby(["sector", "building_class"], observed=True)
    grouped.agg(
        buildings=("building_id", "size"), roof_area_m2=("roof_area_m2", "sum"),
        roof_shape_tagged=("roof_shape", "count"), facet_eligible=("facet_eligible", "sum"),
    ).to_csv(output / "coverage_by_sector_class.csv")
    buildings.groupby(["sector", "building_class", "height_source"], observed=True).agg(
        buildings=("building_id", "size"), roof_area_m2=("roof_area_m2", "sum"),
        height_p50_m=("height_m", "median"),
    ).to_csv(output / "heights_by_sector_class.csv")
    buildings.groupby(["sector", "native_dataset"], observed=True).agg(
        buildings=("building_id", "size"), roof_area_m2=("roof_area_m2", "sum"),
    ).to_csv(output / "footprint_sources_by_sector.csv")
    buildings.assign(roof_shape=buildings.roof_shape.fillna("unmapped")).groupby(
        ["sector", "roof_shape"], observed=True,
    ).agg(
        buildings=("building_id", "size"), roof_area_m2=("roof_area_m2", "sum"),
        slope_tag=("roof_height_m", "count"), direction_tag=("roof_direction_deg", "count"),
        tags_complete=("roof_tags_complete", "sum"), facet_eligible=("facet_eligible", "sum"),
    ).to_csv(output / "roofs_by_sector_shape.csv")


def run(osm_path, overture_dir, output, buffer_m, globfp_path, globfp_height):
    started = time.perf_counter()
    output.mkdir(parents=True, exist_ok=True)
    osm_all = gpd.read_parquet(osm_path).to_crs(CRS)
    admin, boundary_check = boundaries(osm_all)
    buffer = admin.geometry.iloc[0].buffer(buffer_m)
    geometry_layers = []
    duplicates_layers = []
    records_by_type = {}
    frames_by_type = {}
    duplicate_aliases = {}
    for kind, filename in (("outline", "building"), ("part", "building_part")):
        osm, bad_osm = prepare(osm_all[osm_all.feature_kind.eq(kind)], "osm", buffer, admin)
        if overture_dir is None:
            overture = geoframe({"geometry": [], "feature_id": [], "declared_osm_id": [], "sector": []})
            bad_ov = overture.copy()
        else:
            omit = ("class", "subtype", "has_parts") if kind == "part" else ("building_id",)
            selected = ["geometry", *[field for field in OV_FIELDS if field not in omit]]
            raw = gpd.read_parquet(overture_dir / f"{filename}.parquet", columns=selected).to_crs(CRS)
            overture, bad_ov = prepare(raw, "overture", buffer, admin)
        osm, duplicate_osm = remove_duplicates(osm, is_part=kind == "part")
        if len(overture):
            overture, duplicate_ov = remove_duplicates(overture, is_part=kind == "part")
        else:
            duplicate_ov = overture.assign(retained_feature_id=None)
        for source, duplicates in (("osm", duplicate_osm), ("overture", duplicate_ov)):
            duplicates_layers.append(duplicates[["feature_id", "retained_feature_id", "sector", "geometry"]].assign(
                source=source, feature_kind=kind,
            ))
        for source, invalid in (("osm", bad_osm), ("overture", bad_ov)):
            if len(invalid):
                id_field = "osm_id" if source == "osm" else "id"
                geometry_layers.append(invalid[[id_field, "geometry"]].rename(columns={id_field: "feature_id"}).assign(
                    source=source, exclusion="invalid_polygon", feature_kind=kind,
                ))
        if kind == "outline":
            duplicate_aliases = dict(zip(duplicate_ov.feature_id, duplicate_ov.retained_feature_id))
        matches, pairs, status = source_match(osm, overture, parts=kind == "part")
        records = [
            basic_row(row, osm_row, match, native, prefix="" if kind == "outline" else "part:")
            for row, osm_row, match, native in paired_inputs(osm, overture, matches, status)
        ]
        records_by_type[kind] = [record for record in records if not record["is_underground"]]
        excluded = [record for record in records if record["is_underground"]]
        if excluded:
            geometry_layers.append(geoframe(excluded)[["feature_id", "geometry"]].assign(
                source="reconciled", exclusion="explicit_underground", feature_kind=kind,
            ))
        status.to_parquet(output / f"osm_{kind}_disposition.parquet", index=False)
        pairs.to_parquet(output / f"{kind}_overlaps.parquet", index=False)
        frames_by_type[kind] = osm, overture, matches, status
        print(f"{kind}: {len(osm):,} OSM, {len(overture):,} Overture, {len(matches):,} matched", flush=True)

    buildings, parts = records_by_type["outline"], records_by_type["part"]
    globfp = read_globfp(globfp_path, globfp_height, geoframe(buildings)) if globfp_path else {}
    precedences = compare_height_methods(buildings, globfp, output)
    derive_building_heights(buildings, globfp, precedences)
    grouped = join_parts(parts, buildings, duplicate_aliases)
    obstacles = geoframe(obstacles_for(buildings, parts, grouped))
    buildings = geoframe(buildings)
    buildings = buildings[buildings.inside_city].sort_values("building_id").reset_index(drop=True)
    buildings["sector"] = buildings["sector"].astype("int8")
    points = buildings.representative_point().to_crs("EPSG:4326")
    buildings["longitude"], buildings["latitude"] = points.x, points.y
    overlap_check = canonical_overlap_ledger(buildings, output)
    trees, vegetation = tree_and_park(osm_all, buffer, admin)
    parts = geoframe(parts)
    duplicates = pd.concat(duplicates_layers, ignore_index=True)
    unresolved = osm_all[osm_all.feature_kind.isin(("building_node", "unassembled_way", "invalid_area"))].copy()
    unresolved = unresolved[unresolved.intersects(buffer) | unresolved.geometry.isna()]
    if len(unresolved):
        geometry_layers.append(unresolved[["osm_id", "geometry", "feature_kind"]].rename(
            columns={"osm_id": "feature_id"},
        ).assign(source="osm", exclusion="no_polygon_geometry"))
    excluded = pd.concat(geometry_layers, ignore_index=True) if geometry_layers else geoframe({
        "feature_id": [], "geometry": [], "source": [], "exclusion": [], "feature_kind": [],
    })

    assert buildings.building_id.is_unique and obstacles.obstacle_id.is_unique
    assert buildings.geometry.is_valid.all() and obstacles.geometry.is_valid.all()
    assert buildings.roof_area_m2.gt(0).all() and set(buildings.sector) == set(range(1, 7))
    assert obstacles.height_m.gt(obstacles.base_height_m).all()
    assert obstacles.height_low_m.le(obstacles.height_m).all() and obstacles.height_high_m.ge(obstacles.height_m).all()
    assert set(parts[parts.part_parent_status.ne("orphan") & parts.inside_city].building_id) <= set(buildings.building_id)
    for name, frame in (
        ("admin", admin), ("buildings", buildings), ("parts", parts), ("obstacles", obstacles),
        ("trees", trees), ("vegetation", vegetation), ("exact_duplicates", duplicates),
        ("geometry_exclusions", excluded),
    ):
        target = output / f"{name}.parquet"
        pending = target.with_suffix(".parquet.part")
        frame.to_parquet(pending, index=False, compression="zstd")
        pending.replace(target)
    emit_audits(output, buildings, *frames_by_type["outline"], duplicates[duplicates.feature_kind.eq("outline")], parts, trees)
    metadata = {
        **boundary_check, **overlap_check, "crs": CRS, "obstacle_buffer_m": buffer_m,
        "inventory_buildings": len(buildings), "roof_area_m2": buildings.roof_area_m2.sum(),
        "buffered_obstacles": len(obstacles), "exterior_outline_obstacles": int(
            (~obstacles.inside_city & obstacles.obstacle_type.eq("outline")).sum()
        ),
        "canonical_height_sources": buildings.height_source.value_counts().to_dict(),
        "roof_tag_and_geometry_screen": buildings.facet_support.value_counts().to_dict(),
        "part_roof_tag_and_geometry_screen": parts[parts.inside_city].facet_support.value_counts().to_dict(),
        "mapped_trees": len(trees), "tree_height_m_present": trees.height_m.notna().sum(),
        "tree_crown_diameter_m_present": trees.crown_diameter_m.notna().sum(),
        "invalid_or_excluded_features": excluded.exclusion.value_counts().to_dict(),
        "globfp_path": str(globfp_path) if globfp_path else None,
        "globfp_matching_height_field": globfp_height if globfp_path else None,
        "globfp_buffer_extent_matches": len(globfp), "nonreport_height_precedence": precedences,
        "run_seconds": round(time.perf_counter() - started, 3),
    }
    payload = json.dumps(metadata, indent=2, default=lambda value: value.item()) + "\n"
    (output / "inventory_run.json").write_text(payload)
    print(payload, end="")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--osm", type=Path, default=Path(OSM_CACHE))
    cli.add_argument("--overture", type=Path, default=OVERTURE_CACHE)
    cli.add_argument("--osm-only", action="store_true")
    cli.add_argument("--globfp", type=Path)
    cli.add_argument("--globfp-height-field", default="height_m")
    cli.add_argument("--obstacle-buffer-m", type=float, default=1_000)
    cli.add_argument("--output", type=Path, default=OUTPUT)
    args = cli.parse_args()
    run(args.osm, None if args.osm_only else args.overture, args.output,
        args.obstacle_buffer_m, args.globfp, args.globfp_height_field)
