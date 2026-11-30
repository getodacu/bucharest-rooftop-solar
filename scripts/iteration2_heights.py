"""Calibrate masked building heights and separate receiver and caster effects."""

import argparse
import json
from pathlib import Path
import time
import xml.etree.ElementTree as ET

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from numba import config as numba_config, set_num_threads
from scipy.spatial import cKDTree
import shapely

from canopy_proximity import sha256
from inventory_attributes import HEIGHT_PRIORS, STORY_METRES
from solar_city import atomic_parquet
from solar_energy import PERIODS
from solar_experiments import paired_metrics
from solar_geometry import Grid, cast_horizons, raster_surface, ray_directions, receiver_surfaces, sample_areas
from solar_model import Model, Settings, numeric, period_columns
from solar_release import MATERIAL_FRACTION


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "outputs"
INVENTORY = OUTPUT / "inventory"
EXPERIMENTS = OUTPUT / "experiments"
DETAIL = OUTPUT / "iteration2"
PREFIX = "iteration2_height"
DEVELOPMENT = ("486_268", "489_273")
PAD_M = 850
NEIGHBORS = 24
SEARCH_M = 3000
COVERAGE = 0.90
SIZE_EDGES = [0, 100, 250, 600, np.inf]
SIZE_NAMES = ["<100", "100–249", "250–599", "600+"]
BBH_METHODS = ("bbh_full", "bbh_80")


def cohort(model):
    holdout = gpd.read_parquet(DETAIL / "holdout_buildings.parquet")
    windows = gpd.read_parquet(DETAIL / "holdout_windows.parquet")
    assert holdout.crs.to_epsg() == windows.crs.to_epsg() == 3844
    assert holdout.building_id.is_unique and windows.window_id.is_unique
    assert holdout.sector.nunique() == 6 and (windows.groupby("sector").size() >= 2).all()
    assert set(holdout.window_id) == set(windows.window_id)
    by_id = holdout.groupby("window_id", sort=True)
    selected = [
        ("holdout", key, (row.xmin, row.ymin, row.xmax, row.ymax),
         model.building_index_by_id.loc[by_id.get_group(key).building_id].to_numpy())
        for key, row in windows.set_index("window_id").iterrows()
    ]
    develop = [("development", key, bounds, indices) for key, bounds, indices in model.queue()
               if key in DEVELOPMENT]
    assert len(develop) == len(DEVELOPMENT)
    for _, _, bounds, _ in selected:
        for _, _, dev_bounds, _ in develop:
            assert shapely.disjoint(pad_box(bounds), pad_box(dev_bounds)), (bounds, dev_bounds)
    return develop + selected, holdout.set_index("building_id")["design_weight"]


def pad_box(bounds, pad=PAD_M):
    west, south, east, north = bounds
    return shapely.box(west - pad, south - pad, east + pad, north + pad)


def height_fields(frame):
    result = frame[["building_id", "sector", "building_class", "roof_area_m2", "height_source"]].copy()
    result["roof_size_m2"] = pd.cut(
        result.roof_area_m2, SIZE_EDGES, labels=SIZE_NAMES, right=False,
    ).astype("string")
    group = result.building_class
    result[["prior_m", "prior_low_m", "prior_high_m"]] = np.array(group.map(HEIGHT_PRIORS).tolist())
    unknown = group.eq("unknown").to_numpy(dtype=bool)
    result.loc[unknown & result.roof_area_m2.lt(25), ["prior_m", "prior_low_m", "prior_high_m"]] = [3.5, 2, 6]
    result.loc[unknown & result.roof_area_m2.gt(600), ["prior_m", "prior_low_m", "prior_high_m"]] = [9, 4, 19]
    osm = numeric(frame, "osm_floors")
    overture = numeric(frame, "overture_floors")
    floors = np.where(np.isfinite(osm), osm, overture)
    roof = numeric(frame, "roof_height_m")
    result["floor_source"] = np.select(
        [np.isfinite(osm), np.isfinite(overture)], ["osm", "overture"], default="unavailable",
    )
    result["floor_m"] = floors * group.map(STORY_METRES) + np.where(np.isfinite(roof), roof, 0.5)
    floor_width = np.maximum(2, 0.25 * result.floor_m)
    result["floor_low_m"] = np.maximum(1, result.floor_m - floor_width)
    result["floor_high_m"] = result.floor_m + floor_width
    result["globfp_m"] = numeric(frame, "globfp_height_m")
    globfp_width = np.maximum(3, 0.35 * result.globfp_m)
    result["globfp_low_m"] = np.maximum(1, result.globfp_m - globfp_width)
    result["globfp_high_m"] = result.globfp_m + globfp_width
    for suffix in ("m", "low_m", "high_m"):
        result[f"masked_current_{suffix}"] = result[f"floor_{suffix}"].combine_first(
            result[f"globfp_{suffix}"]
        ).combine_first(result[f"prior_{suffix}"])
    return result


def shared_id_ledgers():
    same_outline = pd.read_parquet(INVENTORY / "canonical_overlap_pairs.parquet")
    same_outline = same_outline[same_outline.iou >= 0.50]
    matched = pd.read_parquet(INVENTORY / "outline_overlaps.parquet")
    matched = matched[matched.shared_source_id | matched.iou.ge(0.50)]
    exact = pd.read_parquet(INVENTORY / "exact_duplicates.parquet")
    exact = exact[exact.feature_kind == "outline"]
    return same_outline, matched, exact


def aliases_withheld(buildings, withheld, ledgers):
    same_outline, matched, exact = ledgers
    withheld = set(withheld)
    osm_ids, ov_ids = set(), set()
    while True:
        count = len(withheld) + len(osm_ids) + len(ov_ids)
        linked = same_outline[
            same_outline.left_building_id.isin(withheld) | same_outline.right_building_id.isin(withheld)
        ]
        withheld.update(linked.left_building_id)
        withheld.update(linked.right_building_id)
        rows = buildings.loc[buildings.building_id.isin(withheld)]
        osm_ids.update(rows.osm_id.dropna())
        ov_ids.update(rows.overture_id.dropna())
        for namespace, aliases in (("osm", osm_ids), ("overture", ov_ids)):
            duplicates = exact[
                exact.source.eq(namespace) & (exact.feature_id.isin(aliases) | exact.retained_feature_id.isin(aliases))
            ]
            aliases.update(duplicates.feature_id)
            aliases.update(duplicates.retained_feature_id)
        matches = matched[matched.osm_id.isin(osm_ids) | matched.overture_id.isin(ov_ids)]
        osm_ids.update(matches.osm_id.dropna())
        ov_ids.update(matches.overture_id.dropna())
        withheld.update(buildings.loc[buildings.osm_id.isin(osm_ids) | buildings.overture_id.isin(ov_ids),
                                      "building_id"])
        if count == len(withheld) + len(osm_ids) + len(ov_ids):
            break
    return withheld


def ids_in_scene(buildings, obstacles, scene):
    spatial_ids = set(buildings.iloc[buildings.sindex.query(scene, predicate="intersects")].building_id)
    spatial_ids.update(obstacles.iloc[obstacles.sindex.query(scene, predicate="intersects")].building_id)
    return spatial_ids


def fit_mask(buildings, obstacles, scenes, ledgers):
    # Bound each selected footprint as well as its core so the production scene extension stays masked.
    pads = []
    for _, _, bounds, indices in scenes:
        west, south, east, north = bounds
        bw, bs, be, bn = buildings.geometry.iloc[indices].total_bounds
        pads.append(pad_box((min(west, bw), min(south, bs), max(east, be), max(north, bn)), PAD_M + 5))
    spatial_ids = ids_in_scene(buildings, obstacles, shapely.union_all(pads))
    withheld = aliases_withheld(buildings, spatial_ids, ledgers)
    withheld_mask = buildings.building_id.isin(withheld)
    assert all(withheld_mask.iloc[indices].all() for _, _, _, indices in scenes)
    return withheld_mask, spatial_ids, withheld


def local_estimates(training, tests):
    strata = ["roof_size_m2", "density_band"]
    reference = {key: rows for key, rows in training.groupby(strata, observed=True)}
    result = pd.DataFrame(index=tests.index, columns=["local_low_m", "local_m", "local_high_m"], dtype=float)
    result["local_radius_m"] = np.nan
    for key, rows in tests.groupby(strata, observed=True):
        pool = reference.get(key)
        if pool is None or len(pool) < NEIGHBORS:
            continue
        coords = ["x", "y"]
        pool = pool.sort_values("building_id")
        distance, index = cKDTree(pool[coords]).query(rows[coords], NEIGHBORS, distance_upper_bound=SEARCH_M)
        enough = np.isfinite(distance[:, -1])
        h = pool.reported_m.to_numpy()[index[enough]]
        result.loc[rows.index[enough], ["local_low_m", "local_m", "local_high_m"]] = np.percentile(
            h, [5, 50, 95], axis=1,
        ).T
        result.loc[rows.index[enough], "local_radius_m"] = distance[enough, -1]
    return result


def bbh_matches(buildings, path):
    metadata = json.loads((ROOT / "data-manifest/urban_atlas_height_grid.json").read_text())
    with rasterio.open(path) as raster:
        assert raster.crs.to_string() == metadata["proj:code"] and (raster.height, raster.width) == tuple(metadata["proj:shape"])
        transform = tuple(raster.transform)[:6]
        assert np.allclose(transform, metadata["proj:transform"], rtol=0, atol=1e-6)
        values = raster.read(1, masked=True).astype(float).filled(np.nan)
        values = values * raster.scales[0] + raster.offsets[0]
        raster_info = {"path": str(path), "sha256": sha256(path), "nodata": raster.nodata, "scale": raster.scales[0],
                       "offset": raster.offsets[0], "tags": raster.tags()}
    raster_info["grid_invalid_cells"] = int((~np.isfinite(values) | (values < 3) | (values > 220)).sum())
    raster_info["grid_valid_cells"] = int(values.size - raster_info["grid_invalid_cells"])
    values[(values < 3) | (values > 220)] = np.nan
    dx, _, left, _, dy, top = transform
    geometry = buildings.to_crs(metadata["proj:code"]).to_numpy()
    tree = shapely.STRtree(geometry)
    matches = []
    x = left + dx * np.arange(values.shape[1])
    for start in range(0, values.shape[0], 32):
        stop = min(start + 32, values.shape[0])
        y = top + dy * np.arange(start, stop)[:, None]
        cells = shapely.box(x, y + dy, x + dx, y).ravel()
        cell_i, roof_i = tree.query(cells, predicate="intersects")
        whole = shapely.covered_by(cells[cell_i], geometry[roof_i])
        area = shapely.area(shapely.intersection(cells[cell_i], geometry[roof_i]))
        kept = whole | (area >= 0.8 * dx * abs(dy))
        matches.append(pd.DataFrame({"roof": roof_i[kept], "whole": whole[kept],
                                     "pixel": values[start:stop].ravel()[cell_i[kept]]}))
    matches = pd.concat(matches, ignore_index=True)
    estimates = pd.DataFrame(index=pd.RangeIndex(len(buildings)))
    for method, selection in (("bbh_full", matches[matches.whole]), ("bbh_80", matches)):
        group = selection.groupby("roof").pixel
        estimates[f"{method}_matched_pixels"] = group.size().reindex(estimates.index, fill_value=0)
        estimates[f"{method}_valid_pixels"] = group.count().reindex(estimates.index, fill_value=0)
        estimates[f"{method}_m"] = group.median()
        estimates[f"{method}_within_roof_span_m"] = (group.max() - group.min()).where(group.count() >= 2)
    estimates.index = buildings.index
    detection = path.with_suffix(".xml")
    if detection.exists():
        metadata = ET.parse(detection)
        for field, tag in (("metadata_acquisition_start", "beginPosition"),
                           ("metadata_acquisition_end", "endPosition")):
            dates = sorted({item.text for item in metadata.findall(f".//{{*}}{tag}") if item.text})
            raster_info[field] = dates
    raster_info.update({
        "design_vintage": "2021 product reference year",
        "vintage_uncertainty": "Regional acquisition span; pixel date and change status of 2026 outlines are unknown.",
        "height_semantics": "Satellite DSM minus derived terrain, clipped to Urban Atlas building blocks.",
        "validity_filter_m": [3, 220], "whole_cell_courtyards_retained": True,
        "single_cell_span_not_reported": True, "clms_attribution": "Generated using European Union's Copernicus Land Monitoring Service information, with funding by the European Union.",
        "validation_report": "https://land.copernicus.eu/en/technical-library/validation-report-building-block-height-2021/@@download/file",
        "validation_scope": "CLMS reports insufficient verification data for the Black Sea biogeographical region. Source lineages in the European verification partly overlap production inputs.",
    })
    return estimates, raster_info


def bbh_ranges(training, tests):
    fitted = []
    for method in BBH_METHODS:
        tests[f"{method}_low_m"] = np.nan
        tests[f"{method}_high_m"] = np.nan
        for size in SIZE_NAMES:
            subset = training[training.roof_size_m2.eq(size)].dropna(subset=[f"{method}_m"])
            if len(subset) < NEIGHBORS:
                continue
            residual = subset.reported_m - subset[f"{method}_m"]
            low, high = residual.quantile([0.05, 0.95])
            matched = tests.roof_size_m2.eq(size) & tests[f"{method}_m"].notna()
            central = tests.loc[matched, f"{method}_m"]
            tests.loc[matched, f"{method}_low_m"] = (central + min(-0.5, low)).clip(lower=1)
            tests.loc[matched, f"{method}_high_m"] = central + max(0.5, high)
            fitted.append({"method": method, "roof_size_m2": size, "calibration_labels": len(subset),
                           "offset_low_m": float(low), "offset_high_m": float(high)})
    return fitted


def bbh_city_evidence(inventory, release, path):
    heights, info = bbh_matches(inventory.geometry, path)
    city = inventory[["building_id", "sector", "roof_area_m2", "height_source"]].join(heights)
    city["height_sensitive"] = (
        release.loc[city.building_id, "fallback_reason"].eq("height_scenario_span_exceeds_limit")
        .fillna(False).to_numpy(dtype=bool)
    )
    city["annual_height_pass"] = release.loc[city.building_id, "height_span_annual_percent"].le(10).to_numpy(dtype=bool)
    eligible_source = city.height_source.isin(["imputed", "globfp_2020"])
    rows = []
    for phase, selection in (("all", city), ("height_sensitive", city[city.height_sensitive]),
                             ("height_sensitive_annual_height_fail", city[city.height_sensitive & ~city.annual_height_pass]),
                             ("height_sensitive_imputed_or_globfp", city[city.height_sensitive & eligible_source])):
        for label, subset in [("all", selection), *selection.groupby("sector", observed=True)]:
            for method in BBH_METHODS:
                has_geometry = subset[f"{method}_matched_pixels"].gt(0)
                valid = subset[f"{method}_valid_pixels"].gt(0)
                multi = subset[f"{method}_valid_pixels"].ge(2)
                span = subset[f"{method}_within_roof_span_m"]
                difference = subset[f"{method}_m"] - inventory.loc[subset.index, "height_m"]
                rows.append({
                    "sector": label, "population": phase, "cell_rule": method,
                    "inventory_roofs": len(subset), "inventory_projected_area_m2": subset.roof_area_m2.sum(),
                    "geometric_matches": has_geometry.sum(), "valid_matched_roofs": valid.sum(),
                    "geometric_but_all_pixels_invalid": (has_geometry & ~valid).sum(),
                    "valid_matched_projected_area_m2": subset.loc[valid, "roof_area_m2"].sum(),
                    "multiple_valid_cells": multi.sum(), "median_within_roof_span_m": span.median(),
                    "p90_within_roof_span_m": span.quantile(0.9),
                    "median_bbh_minus_current_m": difference.median(),
                    "p90_absolute_bbh_minus_current_m": difference.abs().quantile(0.9),
                })
    pd.DataFrame(rows).to_csv(EXPERIMENTS / f"{PREFIX}_bbh_city_matches.csv", index=False, float_format="%.6g")
    match_path = DETAIL / "height_bbh_city_matches.parquet"
    atomic_parquet(city, match_path)
    info["matches_sha256"] = sha256(match_path)
    info["inventory_sha256"] = sha256(INVENTORY / "buildings.parquet")
    return heights, info


def metric_rows(controls):
    methods = ["masked_current", "local", "floor", "globfp"]
    methods += [source for source in ("bbh_full", "bbh_80") if f"{source}_m" in controls]
    comparators = [(method, "prior") for method in methods]
    comparators += [("local", "masked_current"), ("floor", "globfp")]
    comparators += [(method, "masked_current") for method in methods if method.startswith("bbh")]
    if all(method in methods for method in BBH_METHODS):
        comparators.append(("bbh_80", "bbh_full"))
    groups = [
        ("cohort", ["cohort"]), ("sector", ["cohort", "sector"]),
        ("roof_size", ["cohort", "roof_size_m2"]), ("sector_roof_size", ["cohort", "sector", "roof_size_m2"]),
        ("building_class", ["cohort", "building_class"]), ("window", ["cohort", "window_id"]),
    ]
    metrics = []
    for scope, fields in groups:
        for key, rows in controls.groupby(fields, observed=True):
            context = dict(zip(fields, key if isinstance(key, tuple) else (key,)))
            for alternative, baseline in comparators:
                pairs = rows.dropna(subset=[f"{alternative}_m", f"{baseline}_m"])
                if pairs.empty:
                    continue
                intervals = [f"{method}_{bound}_m" for method in (baseline, alternative) for bound in ("low", "high")]
                both_intervals = pairs[intervals].notna().all(axis=1) if set(intervals).issubset(pairs.columns) else None
                for method in (baseline, alternative):
                    error = pairs[f"{method}_m"] - pairs.reported_m
                    row = {
                        "group": scope, **context, "comparison": f"{alternative}_vs_{baseline}", "method": method,
                        "controls_in_group": len(rows), "pairs": len(pairs), "windows": pairs.window_id.nunique(),
                        "projected_area_m2": pairs.roof_area_m2.sum(),
                        "mean_signed_error_m": error.mean(), "mean_abs_error_m": error.abs().mean(),
                        "p90_abs_error_m": error.abs().quantile(0.9),
                        "pairs_with_shared_osm_alias": pairs.same_osm_lineage.sum(),
                        "pairs_with_osm_floors": pairs.floor_source.eq("osm").sum(),
                    }
                    if f"{method}_low_m" in pairs:
                        low, high = pairs[f"{method}_low_m"], pairs[f"{method}_high_m"]
                        range_available = (low.notna() & high.notna()) if both_intervals is None else both_intervals
                        row["range_pairs"] = range_available.sum()
                        row["range_coverage_fraction"] = pairs.reported_m.between(low, high)[range_available].mean()
                        row["mean_range_width_m"] = (high - low)[range_available].mean()
                    metrics.append(row)
    return pd.DataFrame(metrics)


def independent_tiles(adequate, tile_m):
    bounds = []
    for key in adequate.sort_values("size", ascending=False, kind="stable").index:
        col, row = map(int, key.split("_"))
        tile = pad_box((col * tile_m, row * tile_m, (col + 1) * tile_m, (row + 1) * tile_m))
        if all(shapely.disjoint(tile, accepted) for accepted in bounds):
            bounds.append(tile)
    return len(bounds)


def bbh_decisions(eligible, tile_m=None):
    rows = []
    for (sector, size), group in eligible.groupby(["sector", "roof_size_m2"], observed=True):
        for mask_rule, potential in (
            ("imputed", group[group.floor_m.isna() & group.globfp_m.isna()]),
            ("globfp_2020", group[group.floor_m.isna() & group.globfp_m.notna()]),
        ):
            proxy = potential[potential.reported_m.notna() & potential.linked_part_count.eq(0)]
            for method in BBH_METHODS:
                pairs = proxy.dropna(subset=[f"{method}_m", f"{method}_low_m", f"{method}_high_m"])
                old = (pairs.masked_current_m - pairs.reported_m).abs()
                change = (pairs[f"{method}_m"] - pairs.reported_m).abs()
                windows = pairs.assign(improvement=old - change).groupby("window_id").improvement.agg(["size", "mean"])
                adequate = windows[windows["size"].ge(5)]
                separated = len(adequate) if tile_m is None else independent_tiles(adequate, tile_m)
                coverage = pairs.reported_m.between(pairs[f"{method}_low_m"], pairs[f"{method}_high_m"]).mean()
                old_width = (pairs.masked_current_high_m - pairs.masked_current_low_m).mean()
                new_width = (pairs[f"{method}_high_m"] - pairs[f"{method}_low_m"]).mean()
                if len(pairs) < 30 or separated < 2:
                    decision = "retain_existing:insufficient_matched_controls"
                elif change.mean() >= old.mean() or not adequate["mean"].gt(0).all():
                    decision = "retain_existing:mae_improvement_did_not_transfer"
                elif coverage < COVERAGE:
                    decision = "retain_existing:range_below_target_coverage"
                elif new_width >= old_width:
                    decision = "retain_existing:range_not_narrower"
                else:
                    decision = "bbh_candidate:passes_mapped_control_screen"
                rows.append({
                    "sector": sector, "roof_size_m2": size, "masked_source": mask_rule, "method": method,
                    "proxy_controls": len(proxy), "matched_controls": len(pairs), "separated_padded_clusters": separated,
                    "masked_current_mae_m": old.mean(), "bbh_mae_m": change.mean(),
                    "target_range_coverage": COVERAGE, "observed_bbh_range_coverage": coverage,
                    "masked_current_mean_range_width_m": old_width, "bbh_mean_range_width_m": new_width,
                    "decision": decision,
                })
    return pd.DataFrame(rows)


def decisions(eligible, tile_m=None):
    rows = []
    for sector in range(1, 7):
        for size in SIZE_NAMES:
            same = eligible[eligible.sector.eq(sector) & eligible.roof_size_m2.eq(size)]
            proxy = same[
                same.reported_m.notna() & same.floor_m.isna() & same.globfp_m.isna() & same.linked_part_count.eq(0)
            ]
            pairs = proxy.dropna(subset=["local_m"])
            prior = (pairs.prior_m - pairs.reported_m).abs()
            local = (pairs.local_m - pairs.reported_m).abs()
            windows = pairs.assign(improvement=prior - local).groupby("window_id").improvement.agg(["size", "mean"])
            adequate = windows[windows["size"].ge(5)]
            clusters = len(adequate) if tile_m is None else independent_tiles(adequate, tile_m)
            coverage = pairs.reported_m.between(pairs.local_low_m, pairs.local_high_m).mean()
            prior_width = (pairs.prior_high_m - pairs.prior_low_m).mean()
            local_width = (pairs.local_high_m - pairs.local_low_m).mean()
            if len(pairs) < 30 or clusters < 2:
                decision = "retain_existing:insufficient_matched_controls"
            elif local.mean() >= prior.mean() or not adequate["mean"].gt(0).all():
                decision = "retain_existing:mae_improvement_did_not_transfer"
            elif coverage < COVERAGE:
                decision = "retain_existing:range_below_target_coverage"
            elif local_width >= prior_width:
                decision = "retain_existing:range_not_narrower"
            else:
                decision = "local_candidate:passes_mapped_control_screen"
            rows.append({
                "sector": sector, "roof_size_m2": size, "sampled_inventory": len(same),
                "sampled_current_imputed": same.height_source.eq("imputed").sum(),
                "masked_imputed_proxy_controls": len(proxy), "matched_local_controls": len(pairs),
                "windows_with_five_matched_controls": len(adequate), "prior_mean_abs_error_m": prior.mean(),
                "separated_padded_clusters": clusters,
                "local_mean_abs_error_m": local.mean(), "local_range_coverage_fraction": coverage,
                "target_coverage_fraction": COVERAGE, "prior_range_mean_width_m": prior_width,
                "local_range_mean_width_m": local_width, "decision": decision,
            })
    return pd.DataFrame(rows)


def sector_crossfit(model, inventory, obstacles, features, permanently_excluded, ledgers, has_bbh):
    admin = gpd.read_parquet(INVENTORY / "admin.parquet", columns=["admin_kind", "sector", "geometry"])
    sectors = admin.loc[admin.admin_kind.eq("sector")].set_index("sector").geometry
    labels = features[features.reported_m.notna()].copy()
    tile_m = model.config["core_tile_m"]
    x_tile = np.floor(labels.x / tile_m).astype(int).astype(str)
    y_tile = np.floor(labels.y / tile_m).astype(int).astype(str)
    labels["window_id"] = x_tile + "_" + y_tile
    labels["cohort"] = "leave_one_sector_out"
    held = []
    receipts = []
    for sector, geometry in sectors.sort_index().items():
        test = labels[labels.sector.eq(sector)]
        purged = ids_in_scene(inventory, obstacles, geometry.buffer(PAD_M + 5))
        purged = aliases_withheld(inventory, purged | permanently_excluded | set(test.building_id), ledgers)
        train = labels[labels.sector.ne(sector) & ~labels.building_id.isin(purged)]
        assert not train.sector.eq(sector).any() and set(test.building_id).isdisjoint(train.building_id)
        predictions = test.join(local_estimates(train, test))
        interval_fit = bbh_ranges(train, predictions) if has_bbh else []
        held.append(predictions)
        receipts.append({
            "sector": int(sector), "fit_labels": len(train), "test_labels": len(test),
            "withheld_parent_ids": len(purged), "test_tiles": test.window_id.nunique(),
            "tested_tiles_with_local_matches": predictions.loc[predictions.local_m.notna(), "window_id"].nunique(),
            "bbh_fitted_ranges": interval_fit,
        })
    held = pd.concat(held).sort_index()
    assert len(held) == len(labels) and held.building_id.is_unique
    if has_bbh:
        bbh_decisions(held, tile_m).to_csv(
            EXPERIMENTS / f"{PREFIX}_bbh_sector_crossfit_decisions.csv", index=False, float_format="%.6g",
        )
    atomic_parquet(held, DETAIL / "height_sector_crossfit_by_building.parquet")
    metric_rows(held).to_csv(EXPERIMENTS / f"{PREFIX}_sector_crossfit.csv", index=False, float_format="%.6g")
    decisions(held, tile_m).to_csv(
        EXPERIMENTS / f"{PREFIX}_sector_crossfit_decisions.csv", index=False, float_format="%.6g",
    )
    report = {
        "scope": "Supplementary mapped-label transfer test. Original two-per-sector holdouts retained separately.",
        "fit_exclusion": "Entire test sector plus 850 m halo and 5 m raster margin, original development and holdout scene buffers, and source/parent aliases remain excluded from training in each fold.",
        "clusters": "1.2 km production tiles; separated count greedily selects at least five-control tiles with pairwise disjoint 850 m padded bounds, ordered by control count.",
        "decision_scope": "Additional mapped agreement evidence. The main frozen spatial holdout remains the release decision case.",
        "folds": receipts,
        "result_sha256": sha256(DETAIL / "height_sector_crossfit_by_building.parquet"),
    }
    (EXPERIMENTS / f"{PREFIX}_sector_crossfit_run.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"event": "height_sector_crossfit_complete", **report}), flush=True)


def calibrate(model, inventory, obstacles, release, scenes, weights, bbh):
    features = height_fields(inventory)
    features["reported_m"] = inventory.osm_height_m.combine_first(inventory.overture_height_m)
    features["reported_source"] = np.select(
        [inventory.osm_height_m.notna(), inventory.overture_height_m.notna()],
        ["osm_reported", "overture_reported"], default="unavailable",
    )
    features["same_osm_lineage"] = inventory.match_shared_source_id.fillna(False)
    features["osm_height_copy_m"] = inventory.osm_height_m
    features["overture_height_copy_m"] = inventory.overture_height_m
    features["linked_part_count"] = inventory.linked_part_count
    features["height_conflict"] = inventory.height_conflict
    features["x"], features["y"] = model.x, model.y
    features["density_band"] = pd.cut(
        release.loc[features.building_id, "density_150m"].to_numpy(), [-np.inf, 0.20, 0.45, np.inf],
        labels=["lower", "medium", "high"],
    ).astype("string")
    features["design_weight"] = features.building_id.map(weights)
    bbh_info = None
    if bbh is not None:
        heights, bbh_info = bbh_city_evidence(inventory, release, bbh)
        features = features.join(heights)
    ledgers = shared_id_ledgers()
    withheld, spatial_ids, withheld_ids = fit_mask(inventory, obstacles, scenes, ledgers)
    training = features[~withheld & features.reported_m.notna()]
    tests = pd.concat([
        features.iloc[indices].assign(cohort=phase, window_id=key) for phase, key, _, indices in scenes
    ])
    assert tests.index.is_unique and set(tests.building_id).isdisjoint(training.building_id)
    tests = tests.join(local_estimates(training, tests))
    # The raw reference columns are used only for scoring. The masked baseline reads floors, GloBFP and geometry.
    info = {
        "reported_height_evidence": "Pinned November 2026 mapped tags; survey date and method generally unknown.",
        "floor_evidence": "Published story converter with masked height tags. OSM floor tags may share the reference mapper.",
        "globfp_evidence": "Model-derived 2020 height. Footprint and vintage agreements are not surveyed reference heights.",
        "prior": "Existing class and area prior; masked current follows released floor-before-GloBFP precedence.",
        "holdout_buffer_m": PAD_M, "extra_grid_margin_m": 5, "excluded_scene_building_ids": len(spatial_ids),
        "excluded_scene_and_alias_building_ids": len(withheld_ids), "fit_label_count": len(training),
        "fit_labels_by_sector": {str(k): int(v) for k, v in training.sector.value_counts().sort_index().items()},
        "fit": "Median and 5th–95th percentiles of the nearest 24 same-size and same-density labels within 3 km.",
        "intended_local_interval_coverage": COVERAGE,
        "screen": "Lower paired MAE, at least 30 matched controls and at least five each in two windows; improvement in each adequately sampled window; at least 90% observed coverage and a narrower mean range.",
    }
    if bbh_info is not None:
        info["bbh"] = {
            **bbh_info,
            "range_target_coverage": COVERAGE,
            "range_fit": "5th–95th percentile of signed withheld-free training residuals per roof size and overlap rule. At least 24 controls and a ±0.5 m floor.",
            "range_fits": bbh_ranges(training, tests),
        }
        bbh_decisions(tests[tests.cohort.eq("holdout")]).to_csv(
            EXPERIMENTS / f"{PREFIX}_bbh_decisions.csv", index=False, float_format="%.6g",
        )
        summaries = []
        for metric in ("full", "80"):
            base = f"bbh_{metric}"
            grouped = tests.assign(
                geometry_match=tests[f"{base}_matched_pixels"].gt(0),
                valid_match=tests[f"{base}_valid_pixels"].gt(0),
                span=tests[f"{base}_within_roof_span_m"],
            ).groupby(["cohort", "sector", "roof_size_m2"], observed=True)
            summaries.append(grouped.agg(
                roofs=("building_id", "size"), geometric_matches=("geometry_match", "sum"),
                valid_matches=("valid_match", "sum"), multiple_valid_cells=("span", "count"),
                median_within_roof_span_m=("span", "median"), max_within_roof_span_m=("span", "max"),
            ).reset_index().assign(rule=metric))
        pd.concat(summaries).to_csv(EXPERIMENTS / f"{PREFIX}_bbh_pixel_matches.csv", index=False, float_format="%.6g")
    else:
        info["bbh"] = {"status": "pixel_values_unavailable", "grid_screen": "urban_atlas_grid_screen.csv"}
    controls = tests[tests.reported_m.notna()]
    info["development_label_count"] = int(controls.cohort.eq("development").sum())
    info["holdout_label_count"] = int(controls.cohort.eq("holdout").sum())
    info["holdout_explicit_osm_reference_count"] = int(
        (controls.cohort.eq("holdout") & controls.reported_source.eq("osm_reported")).sum()
    )
    info["holdout_pairs_both_explicit_height_columns"] = int(
        (controls.cohort.eq("holdout") & controls.osm_height_copy_m.notna() & controls.overture_height_copy_m.notna()).sum()
    )
    atomic_parquet(tests, DETAIL / "height_calibration_by_building.parquet")
    metric_rows(controls).to_csv(EXPERIMENTS / f"{PREFIX}_calibration.csv", index=False, float_format="%.6g")
    decisions(tests[tests.cohort.eq("holdout")]).to_csv(
        EXPERIMENTS / f"{PREFIX}_decisions.csv", index=False, float_format="%.6g",
    )
    info["result_sha256"] = sha256(DETAIL / "height_calibration_by_building.parquet")
    info["comparison_table_sha256"] = sha256(EXPERIMENTS / f"{PREFIX}_calibration.csv")
    info["spatial_selection_sha256"] = {
        name: sha256(DETAIL / name) for name in ("holdout_buildings.parquet", "holdout_windows.parquet")
    }
    (EXPERIMENTS / f"{PREFIX}_fit.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps({"event": "height_calibration_complete", **info}), flush=True)
    sector_crossfit(model, inventory, obstacles, features, withheld_ids, ledgers, bbh_info is not None)


def inherited_heights(obstacles, tops, parent_change):
    inherited = obstacles.height_source.str.startswith("parent_", na=False).to_numpy(dtype=bool)
    delta = obstacles.building_id.map(parent_change).fillna(0).to_numpy()
    linked = inherited & (delta != 0)
    values = tops.copy()
    values[linked] = np.maximum(numeric(obstacles, "base_height_m")[linked] + 0.25, tops[linked] + delta[linked])
    return values


def interventions(inventory, obstacles, bbh):
    parent = numeric(inventory, "height_m")
    caster = numeric(obstacles, "height_m")
    uncertain = {"imputed", "globfp_2020", "osm_floors", "overture_floors"}
    parent_low = np.where(inventory.height_source.isin(uncertain), numeric(inventory, "height_low_m"), parent)
    low_by_id = pd.Series(parent_low - parent, index=inventory.building_id)
    low_caster = np.where(obstacles.height_source.isin(uncertain | {"imputed_part"}),
                          numeric(obstacles, "height_low_m"), caster)
    low_caster = inherited_heights(obstacles, low_caster, low_by_id)
    reported = inventory.height_source.isin({"osm_reported", "overture_reported"})
    mask_parent = np.where(reported, height_fields(inventory).masked_current_m, parent)
    mask_delta = pd.Series(mask_parent - parent, index=inventory.building_id)
    mask_caster = inherited_heights(obstacles, caster, mask_delta)
    outline = obstacles.obstacle_type.eq("outline").to_numpy(dtype=bool)
    mask_caster[outline] += obstacles.loc[outline, "building_id"].map(mask_delta).fillna(0).to_numpy()
    assert np.isfinite(mask_caster).all() and np.isfinite(low_caster).all()
    assert (low_caster <= caster + 1e-8).all() and (parent_low <= parent + 1e-8).all()
    states = {
        "lower_uncertain": ((parent, caster), (parent_low, low_caster)),
        "restore_mapped_heights": ((mask_parent, mask_caster), (parent, caster)),
    }
    if bbh is not None:
        eligible = inventory.height_source.isin(["imputed", "globfp_2020"])
        for method in BBH_METHODS:
            value = bbh[f"{method}_m"]
            updated_parent = np.where(eligible & value.notna(), value, parent)
            delta = pd.Series(updated_parent - parent, index=inventory.building_id)
            updated_casters = inherited_heights(obstacles, caster, delta)
            updated_casters[outline] += obstacles.loc[outline, "building_id"].map(delta).fillna(0).to_numpy()
            states[method] = ((parent, caster), (updated_parent, updated_casters))
    return states


def receiver_samples(buildings, obstacles, building_tops, caster_tops, settings, grid):
    owner, roofs, tops = receiver_surfaces(buildings, obstacles, building_tops, caster_tops)
    sample_roof, xy, area = sample_areas(roofs, settings.spacing_m)
    return owner[sample_roof], grid.pixels(xy), tops[sample_roof], area


def replace_patch(grid, surface, geometry, tree, members, caster_tops, own_tops):
    bounds = shapely.total_bounds(geometry[members])
    patch = Grid.from_bounds(bounds, grid.cell, grid.cell)
    row, col = round((grid.top - patch.top) / grid.cell), round((patch.left - grid.left) / grid.cell)
    row_stop, col_stop = min(grid.shape[0], row + patch.shape[0]), min(grid.shape[1], col + patch.shape[1])
    row, col = max(0, row), max(0, col)
    patch = Grid(grid.cell, grid.left + col * grid.cell, grid.top - row * grid.cell,
                 (row_stop - row, col_stop - col))
    adjacent = np.sort(tree.query(shapely.box(*patch.bounds), predicate="intersects"))
    heights = caster_tops[adjacent].copy()
    own = np.isin(adjacent, members)
    heights[own] = own_tops[adjacent[own]]
    region = surface[row:row_stop, col:col_stop]
    previous = region.copy()
    region[...] = raster_surface(patch, geometry[adjacent], heights)
    return region, previous


def check_patch():
    geometry = np.asarray([shapely.box(1, 1, 4, 6), shapely.box(2, 2, 3, 5), shapely.box(3, 3, 7, 8)])
    grid = Grid.from_bounds((0, 0, 10, 10), 1, 1)
    before, after = np.array([8, 13, 9]), np.array([5, 10, 7])
    base = raster_surface(grid, geometry, before)
    surface = base.copy()
    region, previous = replace_patch(grid, surface, geometry, shapely.STRtree(geometry), [0, 1], before, after)
    assert np.array_equal(surface, raster_surface(grid, geometry, [5, 10, 9]))
    region[...] = previous
    assert np.array_equal(surface, base)


def ray_samples(model, grid, geometry, tree, surface, samples, settings, caster_tops,
                own_tops, changed_owners):
    owner, pixels, z, _ = samples
    dx, dy = ray_directions(settings.azimuth_bins, model.north)
    peak = float(np.float32(max(caster_tops.max(), own_tops.max())))
    rays = np.empty((len(owner), settings.azimuth_bins), dtype=np.float32)
    higher = np.empty(len(owner), dtype=bool)
    cell = pixels.astype(np.int64)

    def cast(indices):
        rays[indices] = cast_horizons(surface, pixels[indices], z[indices], dx, dy, grid.cell, settings.buffer_m, peak)
        higher[indices] = surface[cell[indices, 1], cell[indices, 0]] > z[indices] + 0.05

    unchanged = ~np.isin(owner, list(changed_owners))
    cast(unchanged)
    for receiver, members in changed_owners.items():
        selected = owner == receiver
        if not selected.any():
            continue
        region, previous = replace_patch(grid, surface, geometry, tree, members, caster_tops, own_tops)
        try:
            cast(selected)
        finally:
            region[...] = previous
    return rays, higher


def integrate(model, buildings, samples, rays, higher, name):
    owner, _, _, area = samples
    size = len(buildings)
    beam, diffuse, reflected, calc_area, _, _ = model.weather.evaluate(rays, area, owner, size)
    with np.errstate(invalid="ignore", divide="ignore"):
        energy = (beam + diffuse + reflected) / calc_area[:, None]
        fraction = calc_area / numeric(buildings, "roof_area_m2")
        above = np.bincount(owner, weights=higher * area, minlength=size) / calc_area
    assert np.nanmax(energy - model.weather.baseline) <= 1e-7
    return pd.DataFrame({
        **period_columns(energy, name, months=False), f"{name}_area_fraction": fraction,
        f"{name}_higher_start_fraction": above,
    })


def priority_casters(model, scene, buildings, grid, obstacles, initial, lowered, samples, baseline, settings):
    geometry = obstacles.geometry.to_numpy()
    tree = shapely.STRtree(geometry)
    fallback = buildings.fallback_reason.eq("height_scenario_span_exceeds_limit").to_numpy(dtype=bool, na_value=False)
    roof_centres = buildings.geometry.representative_point().to_numpy()
    receiver_tree = shapely.STRtree(roof_centres[fallback])
    by_id = obstacles.groupby("building_id", sort=False).indices
    priority = []
    for key, members in by_id.items():
        if initial[members].max() < 12 or (initial[members] - lowered[members]).max() < 2:
            continue
        footprint = shapely.union_all(geometry[members])
        if footprint.area < 600:
            continue
        near = receiver_tree.query(footprint, predicate="dwithin", distance=150)
        candidates = np.flatnonzero(fallback)[near]
        candidates = candidates[buildings.building_id.iloc[candidates].ne(key).to_numpy(dtype=bool)]
        if len(candidates) < 2:
            continue
        priority.append((len(candidates) * float((initial[members] - lowered[members]).max()), key,
                         footprint.area, members, candidates))
    center = raster_surface(grid, geometry, initial)
    rows = []
    for _, key, area, members, candidates in sorted(priority, key=lambda row: (-row[0], row[1]))[:5]:
        selected = np.isin(samples[0], candidates)
        subset = tuple(values[selected] for values in samples)
        region, previous = replace_patch(grid, center, geometry, tree, members, initial, lowered)
        try:
            rays, higher = ray_samples(model, grid, geometry, tree, center, subset, settings, initial, lowered, {})
        finally:
            region[...] = previous
        out = integrate(model, buildings, subset, rays, higher, "single_caster")
        supported = (out.single_caster_higher_start_fraction.lt(MATERIAL_FRACTION - 1e-12)
                     & baseline.reference_higher_start_fraction.lt(MATERIAL_FRACTION - 1e-12)
                     & out.single_caster_area_fraction.ge(model.config["receiver_fallbacks"]["roof_sample_coverage_fraction"]))
        candidate_mask = np.isin(np.arange(len(buildings)), candidates) & supported.to_numpy(dtype=bool)
        delta = out.loc[candidate_mask, "single_caster_annual_kwh_m2"] - baseline.loc[
            candidate_mask, "reference_annual_kwh_m2"
        ]
        rows.append({
            "window_id": scene, "caster_building_id": key, "caster_projected_area_m2": area,
            "central_tallest_component_m": initial[members].max(), "lowered_tallest_component_m": lowered[members].max(),
            "nearby_height_sensitive_receivers_150m": len(candidates),
            "nearby_receivers_with_comparable_geometry": len(delta),
            "receivers_annual_change_at_least_1_kwh_m2": delta.ge(1).sum(),
            "receivers_annual_change_at_least_5_kwh_m2": delta.ge(5).sum(),
            "p90_annual_gain_kwh_m2": delta.quantile(0.9), "max_annual_gain_kwh_m2": delta.max(),
        })
    return rows


def shadow_scene(model, inventory, release, phase, key, bounds, indices, weights, settings, state):
    buildings = inventory.iloc[indices].reset_index(drop=True)
    buildings = buildings.join(release.loc[buildings.building_id].reset_index(drop=True))
    merged_bounds = np.concatenate([np.asarray(bounds), buildings.total_bounds]).reshape(2, 4)
    limits = (*merged_bounds[:, :2].min(axis=0), *merged_bounds[:, 2:].max(axis=0))
    grid = Grid.from_bounds(limits, settings.cell_m, settings.buffer_m + 2 * settings.cell_m)
    scene_positions = np.sort(model.obstacle_index.query(shapely.box(*grid.bounds), predicate="intersects"))
    obstacles = model.obstacles.iloc[scene_positions].reset_index(drop=True)
    geometry = obstacles.geometry.to_numpy()
    tree = shapely.STRtree(geometry)
    own = obstacles.groupby("building_id", sort=False).indices
    outputs, priority = [], []
    for case, ((old_buildings, old_casters), (new_buildings, new_casters)) in state.items():
        initial, updated = old_casters[scene_positions], new_casters[scene_positions]
        first, last = old_buildings[indices], new_buildings[indices]
        surface0, surface1 = (raster_surface(grid, geometry, tops) for tops in (initial, updated))
        old = receiver_samples(buildings, obstacles, first, initial, settings, grid)
        new = receiver_samples(buildings, obstacles, last, updated, settings, grid)
        owners = {}
        for receiver, building_id in enumerate(buildings.building_id):
            members = own.get(building_id)
            if members is not None and np.any(initial[members] != updated[members]):
                owners[receiver] = members
        metadata = buildings[["building_id", "sector", "building_class", "roof_area_m2", "height_source",
                              "estimate_model", "fallback_reason", "geometric_release_qc_status"]].copy()
        metadata["cohort"], metadata["window_id"], metadata["intervention"] = phase, key, case
        metadata["design_weight"] = metadata.building_id.map(weights)
        metadata["reference_roof_height_m"], metadata["updated_roof_height_m"] = first, last
        metadata["own_obstacle_changed"] = np.isin(np.arange(len(buildings)), list(owners))
        metadata["buffered_scene_changed_obstacles"] = np.count_nonzero(initial != updated)
        scenarios = [
            ("reference", surface0, old, initial, initial, {}),
            ("receiver_only", surface0, new, initial, updated, owners),
            ("caster_only", surface1, old, updated, initial, owners),
            ("joint", surface1, new, updated, updated, {}),
        ]
        variants = []
        for label, surface, samples, caster_tops, own_tops, changes in scenarios:
            rays, higher = ray_samples(model, grid, geometry, tree, surface, samples,
                                       settings, caster_tops, own_tops, changes)
            variants.append(integrate(model, buildings, samples, rays, higher, label))
        if case == "lower_uncertain":
            assert np.allclose(variants[0].reference_annual_kwh_m2, buildings.block_annual_kwh_m2,
                               atol=1e-6, rtol=0, equal_nan=True), key
            if phase == "development":
                priority.extend(priority_casters(
                    model, key, buildings, grid, obstacles, initial, updated, old, variants[0], settings
                ))
        frame = pd.concat([metadata, *variants], axis=1)
        area_fields = [f"{name}_area_fraction" for name, *_ in scenarios]
        overlap_fields = [f"{name}_higher_start_fraction" for name, *_ in scenarios]
        frame["geometry_comparable"] = (
            frame[area_fields].ge(model.config["receiver_fallbacks"]["roof_sample_coverage_fraction"]).all(axis=1)
            & frame[overlap_fields].lt(MATERIAL_FRACTION - 1e-12).all(axis=1)
        )
        for period in PERIODS:
            fields = [f"{name}_{period}_kwh_m2" for name, *_ in scenarios]
            origin, receiver, caster, joint = (frame[field] for field in fields)
            frame[f"interaction_{period}_kwh_m2"] = joint - receiver - caster + origin
        outputs.append(frame)
    return pd.concat(outputs, ignore_index=True), priority


def shadows(model, inventory, release, scenes, weights, bbh):
    check_patch()
    settings = Settings(**json.loads((EXPERIMENTS / "production_settings.json").read_text())["selected"])
    state = interventions(inventory, model.obstacles, bbh)
    all_outputs, priority = [], []
    for phase, key, bounds, indices in scenes:
        started = time.perf_counter()
        rows, ranked = shadow_scene(model, inventory, release, phase, key, bounds, indices, weights, settings, state)
        all_outputs.append(rows)
        priority.extend(ranked)
        print(json.dumps({"event": "height_shadow_window_complete", "cohort": phase, "window_id": key,
                          "roofs": len(indices), "seconds": round(time.perf_counter() - started, 2)}), flush=True)
    result = pd.concat(all_outputs, ignore_index=True)
    assert result[["intervention", "building_id"]].duplicated().sum() == 0
    atomic_parquet(result, DETAIL / "height_shadow_ablation_by_building.parquet")
    pd.DataFrame(priority).to_csv(EXPERIMENTS / f"{PREFIX}_priority_casters.csv", index=False, float_format="%.6g")
    analyzed = result[result.geometry_comparable].copy()
    analyzed["height_sensitive_reference"] = analyzed.fallback_reason.eq(
        "height_scenario_span_exceeds_limit"
    ).fillna(False)
    analyzed["own_changed"] = analyzed.own_obstacle_changed | analyzed.reference_roof_height_m.ne(
        analyzed.updated_roof_height_m
    )
    groupings = {
        "cohort": ("cohort", "intervention"), "window": ("cohort", "intervention", "window_id"),
        "sector": ("cohort", "intervention", "sector"), "released_fallback": (
            "cohort", "intervention", "height_sensitive_reference",
        ), "receiver_height_affected": ("cohort", "intervention", "own_changed"),
    }
    pairs = []
    interactions = []
    for scope, groups in groupings.items():
        for name in ("receiver_only", "caster_only", "joint"):
            summary = paired_metrics(analyzed, "reference", name, groups=groups)
            pairs.append(summary.assign(group=scope))
        for key, rows in analyzed.groupby(list(groups), dropna=False, observed=True):
            for period in PERIODS:
                effect = rows[f"interaction_{period}_kwh_m2"]
                interactions.append({
                    "group": scope, **dict(zip(groups, key)), "period": period, "roofs": effect.count(),
                    "mean_kwh_m2": effect.mean(), "p90_absolute_kwh_m2": effect.abs().quantile(0.9),
                })
    pd.concat(pairs, ignore_index=True).to_csv(EXPERIMENTS / f"{PREFIX}_ablation.csv", index=False, float_format="%.6g")
    pd.DataFrame(interactions).to_csv(EXPERIMENTS / f"{PREFIX}_interaction.csv", index=False, float_format="%.6g")
    report = {
        "geometry_comparable_roofs_by_case": {
            name: int(n) for name, n in analyzed.groupby("intervention").size().items()
        },
        "same_weather": "PVGIS SARAH3 2005–2023",
        "settings": vars(settings),
        "receiver_only": "Change the receiver and its own volumes. Every other parent remains in the reference state.",
        "caster_only": "Change every other parent as specified by the intervention. Each receiver retains its own volumes.",
        "joint": "Apply the intervention to the receiver and every other parent.",
        "lower_uncertain": "Move uncertain outlines and eligible linked heights to the existing lower bound; retain independently reported heights. Diagnostic one-direction stress.",
        "restore_mapped_heights": "Restore mapped canonical heights after masking both copies and dependent parts. Exterior and independently mapped part heights remain in both scenes. The resulting shifts compare mapped agreement scenarios.",
        "comparable_geometry": "All four scenes meet the published roof area sampling and material higher-start-cell checks.",
        "deployment": "Sensitivity and shared mapping agreement only. No published height changes.",
        "result_sha256": sha256(DETAIL / "height_shadow_ablation_by_building.parquet"),
        "comparison_table_sha256": sha256(EXPERIMENTS / f"{PREFIX}_ablation.csv"),
    }
    if bbh is not None:
        report["bbh"] = (
            "Use the satellite-derived pixel median for canonical imputed or GloBFP heights. "
            "Apply matching updates to receiver tops, residual outlines and parts inheriting the parent height. "
            "Measured/floor heights, exterior casters and independently mapped part heights retained. "
            "Input-vintage and calibration limits remain; effects are diagnostic central substitutions."
        )
        report["bbh_input_matches_sha256"] = sha256(DETAIL / "height_bbh_city_matches.parquet")
    (EXPERIMENTS / f"{PREFIX}_ablation_run.json").write_text(json.dumps(report, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=("all", "calibration", "shadows"), default="all")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--bbh", type=Path, help="verified Bucharest Urban Atlas Building Block Height GeoTIFF")
    args = parser.parse_args()
    set_num_threads(min(args.threads, numba_config.NUMBA_NUM_THREADS))
    config = json.loads((ROOT / "config/solar_experiments.json").read_text())
    model = Model(INVENTORY / "buildings.parquet", INVENTORY / "obstacles.parquet",
                  ROOT / "data/processed/weather.parquet", config)
    attrs = ["osm_height_m", "overture_height_m", "osm_floors", "overture_floors", "globfp_height_m",
             "match_shared_source_id", "height_conflict", "linked_part_count"]
    sources = pd.read_parquet(INVENTORY / "buildings.parquet", columns=["building_id", *attrs])
    assert sources.building_id.equals(model.buildings.building_id)
    inventory = model.buildings.join(sources[attrs])
    release_fields = [
        "building_id", "density_150m", "estimate_model", "fallback_reason", "geometric_release_qc_status",
        "block_annual_kwh_m2", "height_span_annual_percent",
    ]
    release = pd.read_parquet(OUTPUT / "solar_buildings.parquet", columns=release_fields).set_index("building_id")
    scenes, weights = cohort(model)
    if args.phase in ("all", "calibration"):
        calibrate(model, inventory, model.obstacles, release, scenes, weights, args.bbh)
    if args.phase in ("all", "shadows"):
        bbh = None
        if args.bbh is not None:
            bbh_path = DETAIL / "height_bbh_city_matches.parquet"
            fit_path = EXPERIMENTS / f"{PREFIX}_fit.json"
            if not bbh_path.is_file() or not fit_path.is_file():
                raise ValueError("Run the BBH calibration before replaying the BBH shadow interventions")
            receipt = json.loads(fit_path.read_text())["bbh"]
            expected = sha256(args.bbh), sha256(bbh_path), sha256(INVENTORY / "buildings.parquet")
            registered = tuple(receipt.get(field) for field in ("sha256", "matches_sha256", "inventory_sha256"))
            if expected != registered:
                raise ValueError("BBH raster, match table or inventory differs from its calibration receipt")
            bbh = pd.read_parquet(bbh_path, columns=["building_id", *[f"{method}_m" for method in BBH_METHODS]])
            if not bbh.building_id.equals(inventory.building_id):
                raise ValueError("BBH match table failed fixed inventory ID reconciliation")
        shadows(model, inventory, release, scenes, weights, bbh)


if __name__ == "__main__":
    main()
