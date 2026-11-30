"""Independently verify the exported GeoParquet and summarize city coverage."""

import argparse
import hashlib
import json
from pathlib import Path
import re

import geopandas as gpd
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import shapely

from assess_solar_experiments import PERIODS, paired


MONTH_SLOTS = {"djf": (12, 1, 2), "mam": (3, 4, 5), "jja": (6, 7, 8), "son": (9, 10, 11)}
ABS_TOL = 1e-6
STATUS = {"horizontal", "block", "facet", "unavailable"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(left, right, message):
    a, b = np.asarray(left, dtype=float), np.asarray(right, dtype=float)
    require(np.allclose(a, b, rtol=1e-10, atol=ABS_TOL, equal_nan=True), message)
    measured = np.abs(a - b)
    return float(np.nanmax(measured, initial=0))


def receipt(path):
    with path.open("rb") as raw:
        sha256 = hashlib.file_digest(raw, "sha256").hexdigest()
    parquet = pq.ParquetFile(path)
    meta = parquet.schema_arrow.metadata or {}
    geo = json.loads(meta[b"geo"]) if b"geo" in meta else None
    return {
        "path": str(path), "bytes": path.stat().st_size, "sha256": sha256,
        "record_count": parquet.metadata.num_rows, "column_count": parquet.metadata.num_columns,
        "geoparquet_version": geo["version"] if geo else None,
    }


def valid_geometry(frame, title):
    require(frame.crs.to_epsg() == 3844, f"{title} must use EPSG:3844")
    require(frame.geometry.notna().all() and frame.geometry.is_valid.all(), f"{title} contains invalid geometry")
    require(frame.geometry.geom_type.isin(("Polygon", "MultiPolygon")).all() and frame.geometry.area.gt(0).all(),
            f"{title} contains nonpolygon or zero-area geometry")


def match_inventory(inventory, export, title):
    valid_geometry(export, title)
    require(export.building_id.notna().all() and export.building_id.is_unique, f"{title} has missing or duplicate IDs")
    keyed = export.set_index("building_id").sort_index()
    require(keyed.index.equals(inventory.index), f"{title} building ID set differs from the adopted inventory")
    require(keyed.sector.equals(inventory.sector.astype(keyed.sector.dtype)), f"{title} changed sector assignment")
    require(shapely.equals_exact(inventory.geometry.to_numpy(), keyed.geometry.to_numpy(), tolerance=0).all(),
            f"{title} changes canonical footprint geometries")
    close(keyed.roof_area_m2, inventory.roof_area_m2, f"{title} changed the canonical projected area")
    close(keyed.roof_area_m2, keyed.geometry.area, f"{title} polygon and reported projected areas disagree")
    return keyed


def energy_closure(frame, field):
    months = [f"{field}_m{number:02d}_kwh_m2" for number in range(1, 13)]
    periods = [f"{field}_{name}_kwh_m2" for name in PERIODS]
    data = frame[[*periods, *months]]
    array = data.to_numpy()
    require(not np.isinf(array).any() and not (array < -ABS_TOL).any(), f"{field} has invalid irradiation")
    number_valid = data.notna().sum(axis=1)
    require(number_valid.isin((0, len(data.columns))).all(), f"{field} partially missing monthly or annual/seasonal records")
    maximum = close(data[periods[0]], data[months].sum(axis=1, min_count=12), f"{field} failed annual/monthly closure")
    maximum = max(maximum, close(
        data[periods[0]], data[periods[1:]].sum(axis=1, min_count=4), f"{field} failed annual/seasonal closure",
    ))
    for season, slots in MONTH_SLOTS.items():
        constituent = [months[number - 1] for number in slots]
        maximum = max(maximum, close(data[f"{field}_{season}_kwh_m2"], data[constituent].sum(axis=1, min_count=3),
                                     f"{field} failed {season}/monthly closure"))
    return {"records_with_values": int(number_valid.gt(0).sum()), "max_closure_error_kwh_m2": maximum}


def verify_baseline(inventory, baseline_path):
    baseline = match_inventory(inventory, gpd.read_parquet(baseline_path), "Baseline")
    check = energy_closure(baseline, "baseline")
    usable = baseline.baseline_annual_kwh_m2.notna()
    require(baseline.loc[usable, "model"].eq("horizontal").all(), "Baseline model is mislabeled")
    require(baseline.loc[~usable, "model"].eq("unavailable").all()
            and baseline.loc[~usable, "missing_reason"].notna().all(), "Missing baseline status lacks a reason")
    require(baseline.loc[usable, "missing_reason"].isna().all(), "Usable baseline unexpectedly marked missing")
    return baseline, check


def verify_selected(inventory, baseline, city_path, output):
    city = match_inventory(inventory, gpd.read_parquet(city_path), "City results")
    for col in ("height_source", "geometry_status", "building_class", "osm_id", "overture_id"):
        require(city[col].fillna("").eq(inventory[col].fillna("")).all(), f"City results change canonical {col}")
    for col in ("height_m", "height_low_m", "height_high_m"):
        close(city[col], inventory[col], f"City changes canonical {col}")
    require(city.height_source.notna().all() and city.geometry_confidence.notna().all()
            and city.weather_coverage.notna().all(), "City lacks source or confidence provenance")
    require(city.estimate_model.isin(STATUS).all(), "City has unsupported model/missing status")
    used = city.estimate_model.ne("unavailable")
    fallback = city.estimate_model.isin(("horizontal", "unavailable"))
    horizontal = city.estimate_model.eq("horizontal")
    block = city.estimate_model.eq("block")
    facet = city.estimate_model.eq("facet")
    require(city.loc[fallback, "fallback_reason"].notna().all(), "Fallbacks lack model limitation reason")
    release_summary = {}
    if "pre_geometric_release_model" in city:
        pre_release = city.pre_geometric_release_model
        changed = pre_release.ne(city.estimate_model)
        require(pre_release.isin(STATUS).all() and city.geometric_release_qc_status.notna().all(),
                "Invalid publication QC provenance")
        require((~changed | (pre_release.isin(("block", "facet")) & horizontal)).all(),
                "Publication QC changes a model in an unsupported direction")
        require(city.loc[changed, "fallback_reason"].eq("roof_geometry_unresolved_higher_start_cells").all(),
                "Publication QC downgrade lacks its geometry limitation reason")
        release_summary = {
            "geometric_release_status_counts": city.geometric_release_qc_status.value_counts().to_dict(),
            "geometric_release_model_downgrades": int(changed.sum()),
        }
    require(city.loc[used, "estimated_roof_area_m2"].gt(0).all(), "Missing modeled area for usable estimate")
    close(city.loc[used & ~facet, "estimated_roof_area_m2"], city.loc[used & ~facet, "roof_area_m2"],
          "Horizontal/block estimate used the wrong incident area")
    close(city.loc[facet, "estimated_roof_area_m2"], city.loc[facet, "facet_area_m2"],
          "Facet estimate used the wrong incident area")
    require(city.loc[facet, "facet_scope"].eq("whole_roof").all(), "Partial facets replaced a full roof estimate")
    require(city.irradiation_annual_kwh_m2.notna().eq(used).all(), "Energy missing flags disagree with estimate model")
    checks = {name: energy_closure(city, name) for name in ("baseline", "block", "irradiation")}
    for name in [*PERIODS, *[f"m{i:02d}" for i in range(1, 13)]]:
        norm = f"baseline_{name}_kwh_m2"
        estimate = f"irradiation_{name}_kwh_m2"
        reference = f"block_{name}_kwh_m2"
        close(city[norm], baseline[norm], f"City {name} baseline differs from published baseline")
        require((city[reference].isna() | (city[reference] <= city[norm] + ABS_TOL)).all(),
                f"City {name} block exceeds unshaded horizontal")
        close(city.loc[horizontal, estimate], city.loc[horizontal, norm], f"City {name} horizontal fallback is altered")
        close(city.loc[block, estimate], city.loc[block, reference], f"City {name} accepted block estimate is altered")

    incident_errors = []
    for name in PERIODS:
        estimate = city[f"irradiation_{name}_kwh_m2"]
        incident_errors.append(close(
            city[f"incident_{name}_kwh"], estimate * city.estimated_roof_area_m2,
            f"City {name} incident energy and area product disagree",
        ))
        unshaded = city[f"unshaded_same_geometry_{name}_kwh_m2"]
        expected_loss = ((unshaded - estimate) / unshaded).where(unshaded.ge(1) & ~fallback)
        shade = city[f"shade_loss_{name}_frac"]
        close(shade, expected_loss, f"City {name} shade loss uses an incorrect reference or missing flag")
        require(not shade.dropna().lt(-ABS_TOL).any() and not shade.dropna().gt(1 + ABS_TOL).any(),
                f"City {name} has an implausible shade-loss fraction")
    incident_columns = [f"incident_{season}_kwh" for season in MONTH_SLOTS]
    incident_errors.append(close(city["incident_annual_kwh"], city[incident_columns].sum(axis=1, min_count=4),
                                 "City incident energy annual/seasonal closure failed"))
    groups = ["sector", "estimate_model", "height_source", "geometry_confidence", "fallback_reason"]
    tally = city.groupby(groups, dropna=False, observed=True).agg(
        buildings=("sector", "size"), projected_area_m2=("roof_area_m2", "sum"),
    ).reset_index()
    tally.to_csv(output / "city_model_coverage_verified.csv", index=False)
    require(tally.buildings.sum() == len(inventory), "Independent coverage tally does not close")
    ranks = city_height_ranks(city, output)
    tile_csv = city_path.parent / "experiments" / "city_tile_runs.csv"
    tile_ledger = pd.read_csv(tile_csv)
    count_by_tile = city.groupby("tile_id").size().sort_index()
    require(tile_ledger.tile.is_unique and count_by_tile.equals(
        tile_ledger.set_index("tile").building_count.sort_index()
    ), "City output IDs and completed-tile counts disagree")
    return city, {
        **checks, "maximum_incident_multiplication_or_closure_error_kwh": max(incident_errors),
        "model_status_counts": city.estimate_model.value_counts().to_dict(),
        "fallback_reason_counts": city.fallback_reason.dropna().value_counts().to_dict(),
        "records_with_outline_overlap": int(city.outline_overlap_count.gt(0).sum()),
        "tile_count": len(tile_ledger), "height_rank_comparisons": ranks, **release_summary,
    }


def city_height_ranks(city, output):
    variants = [
        re.fullmatch(r"(height_.+)_annual_kwh_m2", column).group(1)
        for column in city
        if re.fullmatch(r"height_(?!span_).+_annual_kwh_m2", column)
    ]
    columns = ["roof_area_m2", "sector", "height_source", "estimate_model"]
    columns += [f"{variant}_{period}_kwh_m2" for variant in ["block", *variants] for period in PERIODS]
    city = city[columns].reset_index()
    cohorts = [("all", "all", city)]
    for field in ("sector", "height_source", "estimate_model"):
        cohorts.extend((field, value, frame) for value, frame in city.groupby(field, observed=True))
    records = []
    for variant in variants:
        for group, label, table in cohorts:
            for period in PERIODS:
                records.append({
                    "scenario": variant, "group": group, "value": label, "period": period,
                    **paired(table, f"block_{period}_kwh_m2", f"{variant}_{period}_kwh_m2"),
                })
    pd.DataFrame(records).to_csv(output / "city_height_scenario_rank_stability.csv", index=False)
    return len(records)


def verify_facets(inventory, city, obstacles_path, facets_path):
    facets = gpd.read_parquet(facets_path)
    valid_geometry(facets, "Facet layer")
    if facets.empty:
        require(not city.estimate_model.eq("facet").any(), "City selects facets from an empty export")
        return {"facets": 0}
    require(facets.facet_id.notna().all() and facets.facet_id.is_unique, "Missing or duplicate facet IDs")
    require(facets.building_id.isin(inventory.index).all(), "Facet layer references noncanonical parents")
    require(facets.scope.isin(("whole_outline", "linked_part")).all(), "Unknown facet scope")
    whole = facets.scope.eq("whole_outline")
    require(facets.obstacle_id.isna().eq(whole).all(), "Facet scope does not match obstacle linkage")
    parts = gpd.read_parquet(obstacles_path, columns=["obstacle_id", "building_id", "geometry"])
    part_parents = parts.set_index("obstacle_id").building_id
    require(facets.loc[~whole, "obstacle_id"].map(part_parents).eq(facets.loc[~whole, "building_id"]).all(),
            "Facet has a foreign part reference")
    require(facets.roof_pitch_deg.between(0, 89, inclusive="left").all()
            and facets.aspect_true_deg.between(0, 360, inclusive="left").all(),
            "Facet azimuth or pitch is invalid")
    close(facets.projected_area_m2, facets.geometry.area, "Facet polygon and projected area disagree")
    close(facets.facet_area_m2, facets.projected_area_m2 / np.cos(np.deg2rad(facets.roof_pitch_deg)),
          "Facet slope area disagrees with its projected area and pitch")
    require((facets.facet_annual_kwh_m2 <= facets.unshaded_facet_annual_kwh_m2 + ABS_TOL).all(),
            "Shaded facet exceeds unshaded same-geometry irradiation")
    statuses = facets.scope.value_counts().to_dict()
    modeled_whole = city[city.estimate_model.eq("facet")]
    require(modeled_whole.index.isin(facets[whole].building_id).all(), "City selects missing full roof facet results")
    return {
        "facets": len(facets), "parents": facets.building_id.nunique(), "facets_by_scope": statuses,
        "projected_area_m2": facets.projected_area_m2.sum(),
        "facets_area_m2": facets.facet_area_m2.sum(),
        **{name: energy_closure(facets, name) for name in ("facet", "matched_flat", "unshaded_facet")},
    }


def verify_cohorts(root, inventory, title):
    sources = root / "experiments"
    path = sources / f"{title}_by_building.parquet"
    cohort = pd.read_parquet(path)
    zones_path = sources / f"{title}_zones.parquet"
    zones = gpd.read_parquet(zones_path)
    valid_geometry(zones, title)
    require(cohort["building_id"].is_unique, f"{title} has duplicated receivers")
    require(cohort["building_id"].isin(inventory.index).all(), f"{title} has foreign receiver IDs")
    close(cohort.roof_area_m2, cohort.building_id.map(inventory.roof_area_m2), f"{title} changes projected roof area")
    require(zones.set_index("zone").receiver_count.sort_index().equals(cohort.groupby("zone").size().sort_index()),
            f"{title} declared and actual cohort sizes disagree")
    points = cohort.building_id.map(inventory.geometry.representative_point())
    polygons = cohort.zone.map(zones.set_index("zone").geometry)
    require(shapely.covers(polygons.to_numpy(), points.to_numpy()).all(), f"{title} receivers outside declared zones")
    return cohort, [receipt(path), receipt(zones_path)]


def verify_canopy(city, canopy_path, output):
    canopy = pd.read_parquet(canopy_path).set_index("building_id").sort_index()
    require(canopy.index.is_unique and canopy.index.equals(city.index), "Canopy sidecar IDs differ from city result IDs")
    require(canopy.sector.equals(city.sector.astype(canopy.sector.dtype)), "Canopy sidecar alters city sector assignment")
    for suffix in ("", "_after_3m_building_margin"):
        near = canopy[f"canopy_20m_flag{suffix}"]
        distance = canopy[f"nearest_canopy_cell_center_m_within_20m{suffix}"]
        require(near.fillna(False).eq(distance.notna()).all(), "Canopy flags and nearest distances disagree")
        require(distance.dropna().gt(0).all() and distance.dropna().le(20).all(), "Invalid canopy detection distance")
        require(near.isna().eq(~near.fillna(False) & ~canopy["canopy_20m_full_raster_support"]).all(),
                "Canopy zero-vs-unknown support flags disagree")
    canopy["estimate_model"] = city.estimate_model
    canopy["roof_area_m2"] = city.roof_area_m2
    canopy.groupby(
        ["sector", "estimate_model", "canopy_20m_flag", "canopy_20m_flag_after_3m_building_margin"],
        dropna=False, observed=True,
    ).agg(
        buildings=("sector", "size"), projected_area_m2=("roof_area_m2", "sum"),
    ).reset_index().to_csv(output / "city_model_by_canopy_proximity.csv", index=False)
    flags = canopy["canopy_20m_flag_after_3m_building_margin"]
    return {"record_count": len(canopy), "strict_positive": int(flags.sum()), "strict_unknown": int(flags.isna().sum())}


def run(root, inventory_dir, output, baseline_only):
    output.mkdir(parents=True, exist_ok=True)
    inv_path = inventory_dir / "buildings.parquet"
    scene_path = inventory_dir / "obstacles.parquet"
    inv = gpd.read_parquet(inv_path, columns=[
        "building_id", "sector", "roof_area_m2", "geometry_status", "building_class",
        "height_m", "height_low_m", "height_high_m", "height_source", "osm_id", "overture_id", "geometry",
    ]).set_index("building_id").sort_index()
    valid_geometry(inv, "Canonical inventory")
    require(inv.index.is_unique and set(inv.sector) == set(range(1, 7)), "Canonical IDs or six-sector support invalid")
    baseline_path = root / "solar_baseline.parquet"
    baseline, baseline_report = verify_baseline(inv, baseline_path)
    result = {
        "check_state": "baseline_verified" if baseline_only else "final_outputs_verified",
        "inventory_count": len(inv), "roof_projected_area_m2": inv.roof_area_m2.sum(),
        "baseline": baseline_report, "files": [receipt(inv_path), receipt(baseline_path)],
    }
    if not baseline_only:
        city_path, facet_path = root / "solar_buildings.parquet", root / "solar_facets.parquet"
        city, result["city"] = verify_selected(inv, baseline, city_path, output)
        result["tag_facets"] = verify_facets(inv, city, scene_path, facet_path)
        pilot, pilot_files = verify_cohorts(root, inv, "pilot")
        holdout, holdout_files = verify_cohorts(root, inv, "holdout")
        require(not pilot.building_id.isin(holdout.building_id).any(), "Pilot and holdout receivers overlap")
        result["pilot_count"], result["holdout_count"] = len(pilot), len(holdout)
        result["files"] += [receipt(item) for item in (city_path, facet_path, scene_path)] + pilot_files + holdout_files
        canopy_path = root / "solar_canopy_proximity.parquet"
        if canopy_path.exists():
            result["canopy_sidecar"] = verify_canopy(city, canopy_path, output)
            result["files"].append(receipt(canopy_path))
    report = json.dumps(result, default=lambda value: value.item(), indent=2) + "\n"
    destination = "baseline_checks.json" if baseline_only else "final_export_checks.json"
    (output / destination).write_text(report)
    print(report, end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("outputs"))
    parser.add_argument("--inventory", type=Path, default=Path("outputs/inventory"))
    parser.add_argument("--output", type=Path, default=Path("outputs/verification"))
    parser.add_argument("--baseline-only", action="store_true")
    args = parser.parse_args()
    run(args.root, args.inventory, args.output, args.baseline_only)
