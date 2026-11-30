"""Assemble the period-screened rooftop solar release from the city scenario runs."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import geopandas as gpd
import numpy as np
import pandas as pd

from canopy_proximity import sha256
from solar_city import atomic_parquet
from solar_energy import PERIODS
from solar_experiments import assess_gates, paired_metrics
from solar_model import period_columns
from solar_release import MATERIAL_FRACTION


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "outputs"
DETAIL = OUTPUT / "iteration2"
EVIDENCE = OUTPUT / "experiments"
CONFIG = ROOT / "config" / "solar_experiments.json"
V1 = OUTPUT / "solar_buildings.parquet"
MONTHS = [f"m{i:02d}" for i in range(1, 13)]
ALL_PERIODS = [*PERIODS, *MONTHS]
LEAVES = ("bare", "seasonal", "opaque")
KEYS = ["building_id", "sector", "tile_id"]
M2_KWH = "kwh_m2"
ENERGY_ATOL = 1e-7


def energies(prefix, periods=ALL_PERIODS):
    return [f"{prefix}_{period}_{M2_KWH}" for period in periods]


def same_inventory(old, other):
    if not other.building_id.is_unique or not old[KEYS].reset_index(drop=True).equals(other[KEYS].reset_index(drop=True)):
        raise ValueError("Scenario and release inventory IDs, sectors, or tiles differ")


def geometry_usable(area_fraction, start_fraction, config):
    limit = config["receiver_fallbacks"]["roof_sample_coverage_fraction"]
    return np.isfinite(area_fraction) & (area_fraction >= limit) & np.isfinite(start_fraction) & (
        start_fraction < MATERIAL_FRACTION - 1e-12
    )


def matched_geometry(old, scene, config, heights):
    geometry = geometry_usable(old.roof_sample_area_fraction, old.higher_start_cell_sample_fraction, config)
    geometry &= geometry_usable(scene.reference_roof_sample_area_fraction,
                                scene.reference_higher_start_cell_sample_fraction, config)
    # The one complete facet stays a sloping-surface estimate; it does not enter a flat transfer comparison.
    geometry &= old.estimate_model.ne("facet")
    if f"canopy_central_opaque_higher_start_cell_sample_fraction" not in scene:
        return geometry, None, None
    canopy = geometry & scene.canopy_receiver_full_support & scene.canopy_reference_receiver_full_support
    canopy &= geometry_usable(old.roof_sample_area_fraction,
                              scene.canopy_central_opaque_higher_start_cell_sample_fraction, config)
    canopy &= geometry_usable(scene.reference_roof_sample_area_fraction,
                              scene.canopy_reference_opaque_higher_start_cell_sample_fraction, config)
    comparable_all = canopy.copy()
    for height in heights:
        comparable_all &= geometry_usable(
            old.roof_sample_area_fraction, scene[f"canopy_{height}_opaque_higher_start_cell_sample_fraction"], config,
        )
    return geometry, canopy, comparable_all


def holdout_gates(path, default_leaf=None):
    gates = pd.read_csv(path, usecols=lambda name: name in {
        "sector", "period", "leaf_case", "gate_pass", "pair_count", "paired_windows",
        "minimum_pair_count_met", "two_window_support",
    })
    if default_leaf is not None:
        gates["leaf_case"] = default_leaf
    if not gates.gate_pass.isin([True, False]).all():
        raise ValueError(f"Expected a pass/fail result in {path}")
    if (gates.gate_pass & (~gates.minimum_pair_count_met | ~gates.two_window_support)).any():
        raise ValueError(f"Holdout gate passed without sufficient matched roofs in {path}")
    indexed = gates.set_index(["sector", "leaf_case", "period"])
    if not indexed.index.is_unique:
        raise ValueError(f"Repeated sector/leaf/period gate in {path}")
    return indexed


def census_gates(old, scene, geometry, canopy, config):
    combinations = (LEAVES if canopy is not None else ("bare",))
    metrics = []
    for leaf in combinations:
        mask = geometry if leaf == "bare" else canopy
        names = dict(zip(energies("canopy_reference_" + leaf, PERIODS), energies("finer", PERIODS)))
        frame = old.loc[mask, ["building_id", "sector", "roof_area_m2", *energies("block", PERIODS)]].copy()
        frame = pd.concat([frame, scene.loc[mask, list(names)].rename(columns=names)], axis=1)
        production_columns = energies(f"canopy_central_{leaf}", PERIODS)
        if leaf == "bare":
            frame = frame.rename(columns=dict(zip(energies("block", PERIODS), energies("production", PERIODS))))
        else:
            frame[energies("production", PERIODS)] = scene.loc[mask, production_columns].to_numpy()
        frame = frame.drop(columns=energies("block", PERIODS), errors="ignore")
        measured = assess_gates(paired_metrics(frame, "finer", "production", groups=("sector",)), config)
        measured["gate_pass"] &= measured.pair_count.ge(config["minimum_holdout_subgroup_buildings"])
        measured["leaf_case"] = leaf
        metrics.append(measured)
    indexed = pd.concat(metrics, ignore_index=True).set_index(["sector", "leaf_case", "period"])
    if not indexed.index.is_unique:
        raise ValueError("Repeated sector/leaf/period census results")
    return indexed


def period_gate(table, old, leaf, period):
    values = table.gate_pass.xs((leaf, period), level=("leaf_case", "period"))
    return old.sector.map(values).fillna(False).to_numpy(dtype=bool)


def tie_safe_quintile(scores):
    # Rounding groups interpolation round-off at a scale far below model precision.
    scores = np.round(np.asarray(scores), 7)
    if not np.isfinite(scores).all():
        raise ValueError("Ranked energy must be finite")
    count = len(scores) // 5
    if count == 0:
        return np.zeros(len(scores), dtype=bool)
    cut = np.partition(scores, len(scores) - count)[len(scores) - count]
    within = scores >= cut
    return within if within.sum() <= count else scores > cut


def rank_fields(city, scenario_values, eligible, v1_supported, period):
    stable = pd.Series(pd.NA, index=city.index, dtype="boolean")
    bare_sunny = stable.copy()
    v1_sunny = stable.copy()
    for _, roofs in city.loc[eligible].groupby("sector", observed=True):
        idx = roofs.index
        scores = scenario_values[idx]
        bare_sunny.loc[idx] = tie_safe_quintile(scores[:, 0])
        stable.loc[idx] = np.logical_and.reduce([tie_safe_quintile(values) for values in scores.T])
        v1_idx = idx[v1_supported[idx]]
        v1_sunny.loc[v1_idx] = tie_safe_quintile(city.loc[v1_idx, f"block_{period}_{M2_KWH}"])
    return stable, bare_sunny, v1_sunny


def facet_evidence(old, path):
    roofs = old[old.estimate_model.eq("facet")]
    if len(roofs) != 1 or not roofs.facet_scope.eq("whole_roof").all():
        raise ValueError("Expected the one previously released continuous facet")
    roof = roofs.iloc[0]
    results = pd.read_csv(path).set_index("period").loc[list(PERIODS)]
    if not results.index.is_unique or not results.building_id.eq(roof.building_id).all():
        raise ValueError("Whole-roof facet evidence refers to a different surface")
    if not results[["numeric_single_surface_pass", "facet_height_span_pass"]].all().all():
        raise ValueError("Whole-roof facet failed its numerical or height scenario check")
    if not np.allclose(roof[energies("irradiation", PERIODS)].to_numpy(dtype=float), results.production_kwh_m2,
                       atol=ENERGY_ATOL, rtol=0) or not np.allclose(
        results.sloped_area_m2, roof.estimated_roof_area_m2, atol=ENERGY_ATOL, rtol=0,
    ):
        raise ValueError("Verified facet energy or sloping area no longer matches the release input")
    return results


def publish_period(old, scene, flags, geometry, canopy_geometry, all_geometry, holdout, census,
                   config, period, heights, facet_check):
    estimate = old.estimate_model
    inherited_facet = estimate.eq("facet").to_numpy(dtype=bool)
    tolerance = config["holdout_gates"]["p90_absolute_annual_kwh_m2" if period == "annual" else "p90_absolute_season_kwh_m2"]
    height_limit = config["receiver_fallbacks"]["height_span_annual_percent"
                                                if period == "annual" else "height_span_season_percent"]
    bare = old[f"block_{period}_{M2_KWH}"].to_numpy()
    finer = scene[f"canopy_reference_bare_{period}_{M2_KWH}"].to_numpy()
    height_spread = old[f"height_span_{period}_percent"].to_numpy()
    all_names = [f"canopy_{height}_{leaf}_{period}_{M2_KWH}" for height in heights for leaf in LEAVES]
    values = scene[all_names].to_numpy(dtype=float)
    fully_finite = np.isfinite(values).all(axis=1)
    if not np.allclose(bare, values[:, 0], atol=ENERGY_ATOL, rtol=0, equal_nan=True):
        raise ValueError(f"Production bare energy changed in {period}")
    bare_values = values[:, ::len(LEAVES)]
    check_span = np.where(bare >= 1, (bare_values.max(axis=1) - bare_values.min(axis=1)) / np.maximum(bare, 1) * 100,
                          np.nan)
    if not np.allclose(height_spread, check_span, atol=ENERGY_ATOL, rtol=0, equal_nan=True):
        raise ValueError(f"Scenario values no longer reproduce the v1 height range in {period}")
    holdout_bare = period_gate(holdout, old, "bare", period)
    census_bare = period_gate(census, old, "bare", period)
    bare_error = np.abs(bare - finer)
    bare_height_ok = np.isfinite(height_spread) & (height_spread <= height_limit)
    bare_numeric = geometry & holdout_bare & census_bare & np.isfinite(bare_error) & (bare_error <= tolerance)
    bare_supported = bare_numeric & bare_height_ok
    bare_reason = np.select(
        [~geometry, ~holdout_bare, ~census_bare, ~(bare_error <= tolerance), ~bare_height_ok],
        ["roof_geometry_inadequate", "heldout_numerical_transfer_unresolved", "city_numerical_transfer_unresolved",
         "individual_finer_reference_limit_exceeded", "height_scenario_span_exceeds_limit"],
        default="eligible",
    )
    seasonal, opaque = values[:, 1], values[:, 2]
    seasonal_reference = scene[f"canopy_reference_seasonal_{period}_{M2_KWH}"].to_numpy()
    opaque_reference = scene[f"canopy_reference_opaque_{period}_{M2_KWH}"].to_numpy()
    seasonal_error, opaque_error = np.abs(seasonal - seasonal_reference), np.abs(opaque - opaque_reference)
    holdout_leaf = period_gate(holdout, old, "seasonal", period) & period_gate(holdout, old, "opaque", period)
    census_leaf = period_gate(census, old, "seasonal", period) & period_gate(census, old, "opaque", period)
    leaf_error_ok = (seasonal_error <= tolerance) & (opaque_error <= tolerance)
    seasonal_values = values[:, 1::len(LEAVES)]
    seasonal_spread = np.where(
        seasonal >= 1, (seasonal_values.max(axis=1) - seasonal_values.min(axis=1)) / np.maximum(seasonal, 1) * 100, np.nan,
    )
    seasonal_height_ok = (seasonal_spread <= height_limit) & bare_height_ok
    all_ok = all_geometry & fully_finite
    leaf_numeric = bare_numeric & canopy_geometry & holdout_leaf & census_leaf & leaf_error_ok
    leaf_supported = leaf_numeric & seasonal_height_ok & all_ok
    leaf_reason = np.select(
        [~scene.canopy_receiver_full_support | ~scene.canopy_reference_receiver_full_support, ~canopy_geometry,
         ~holdout_leaf, ~census_leaf, ~leaf_error_ok, ~bare_numeric, ~all_ok, ~seasonal_height_ok],
        ["canopy_raster_coverage_incomplete", "roof_geometry_inadequate", "heldout_numerical_transfer_unresolved",
         "city_numerical_transfer_unresolved", "individual_finer_reference_limit_exceeded",
         "building_only_screen_failed", "incomplete_comparable_scenario_set", "height_scenario_span_exceeds_limit"],
        default="eligible",
    )
    v1_flat = estimate.eq("block").to_numpy(dtype=bool)
    ranked, bare_ranked, v1_ranked = rank_fields(old, values, leaf_supported, v1_flat, period)
    screened = np.select(
        [inherited_facet, leaf_supported, bare_supported],
        [old[f"irradiation_{period}_{M2_KWH}"], seasonal, bare], default=np.nan,
    )
    screened_model = np.select(
        [inherited_facet, leaf_supported, bare_supported], ["facet", "seasonal_canopy", "block"], default="unavailable",
    )
    flags.update({
        f"building_only_numerical_eligible_{period}": bare_numeric,
        f"canopy_numerical_eligible_{period}": leaf_numeric,
        f"building_only_eligible_{period}": bare_supported,
        f"canopy_eligible_{period}": leaf_supported,
        f"screened_shaded_eligible_{period}": np.isfinite(screened),
        f"screened_shaded_{period}_{M2_KWH}": screened,
        f"screened_shaded_model_{period}": screened_model,
        f"building_only_screen_status_{period}": np.where(inherited_facet, "whole_roof_facet", bare_reason),
        f"canopy_screen_status_{period}": np.where(inherited_facet, "facet_canopy_series_unavailable", leaf_reason),
        f"building_only_abs_reference_delta_{period}_{M2_KWH}": bare_error,
        f"facet_reference_{period}_{M2_KWH}": np.where(inherited_facet, facet_check.reference_kwh_m2, np.nan),
        f"facet_height_span_{period}_percent": np.where(inherited_facet, facet_check.height_span_percent, np.nan),
        f"seasonal_canopy_abs_reference_delta_{period}_{M2_KWH}": seasonal_error,
        f"opaque_canopy_abs_reference_delta_{period}_{M2_KWH}": opaque_error,
        f"seasonal_canopy_height_span_{period}_percent": seasonal_spread,
        f"height_canopy_min_{period}_{M2_KWH}": np.where(all_ok, values.min(axis=1), np.nan),
        f"height_canopy_max_{period}_{M2_KWH}": np.where(all_ok, values.max(axis=1), np.nan),
        f"stable_sunniest_fifth_{period}": ranked,
        f"bare_sunniest_fifth_matched_{period}": bare_ranked,
        f"v1_sunniest_fifth_matched_{period}": v1_ranked,
    })


def coherent_series(old, scene, flags):
    leaf = np.logical_and.reduce([flags[f"canopy_eligible_{period}"] for period in PERIODS])
    bare = np.logical_and.reduce([flags[f"building_only_eligible_{period}"] for period in PERIODS])
    facet = old.estimate_model.eq("facet").to_numpy(dtype=bool)
    model = np.select([facet, leaf, bare], ["facet", "seasonal_canopy", "block"], default="horizontal")
    month = np.select(
        [facet[:, None], leaf[:, None], bare[:, None]],
        [old[energies("irradiation", MONTHS)], scene[energies("canopy_central_seasonal", MONTHS)],
         old[energies("block", MONTHS)]], default=old[energies("baseline", MONTHS)],
    )
    area = np.where(facet, old.estimated_roof_area_m2, old.roof_area_m2)
    columns = period_columns(month, "irradiation")
    for period in PERIODS:
        energy = columns[f"irradiation_{period}_{M2_KWH}"]
        horizontal = old[f"baseline_{period}_{M2_KWH}"].to_numpy()
        unshaded = np.where(facet, old[f"unshaded_same_geometry_{period}_{M2_KWH}"], horizontal)
        if not np.isfinite(energy).all() or np.any(energy < -ENERGY_ATOL) or np.any(energy > unshaded + ENERGY_ATOL):
            raise ValueError(f"Coherent series cannot reconcile to its unshaded reference in {period}")
        columns[f"unshaded_same_geometry_{period}_{M2_KWH}"] = unshaded
        columns[f"incident_{period}_kwh"] = energy * area
    columns["estimate_model"] = model
    columns["estimated_roof_area_m2"] = area
    columns["surface_basis"] = np.where(facet, "mapped_whole_roof_sloping_area", "horizontal_projected_roof_area")
    return columns


def sector_outputs(city):
    annual_promotion = city.v1_fallback_reason.eq("height_scenario_span_exceeds_limit").fillna(False)
    annual_promotion &= city.height_span_annual_percent.le(10)
    v1 = city.v1_estimate_model.isin(["block", "facet"])
    coherent = city.estimate_model.ne("horizontal")
    sector_table, ranking_table, reason_table = [], [], []
    for sector, roofs in city.groupby("sector", observed=True):
        before = v1.loc[roofs.index]
        promoted = annual_promotion.loc[roofs.index]
        for period in PERIODS:
            now = roofs[f"screened_shaded_eligible_{period}"]
            chosen = roofs[f"screened_shaded_model_{period}"]
            stable = roofs[f"stable_sunniest_fifth_{period}"]
            sunny = roofs[f"bare_sunniest_fifth_matched_{period}"]
            v1_sunny = roofs[f"v1_sunniest_fifth_matched_{period}"]
            record = {"sector": sector, "period": period}
            for key, mask in {
                "inventory": np.ones(len(roofs), dtype=bool), "v1_supported": before,
                "v2_supported": now, "retained": before & now, "gained": ~before & now,
                "lost": before & ~now, "unresolved": ~now,
                "screened_with_seasonal_canopy": chosen.eq("seasonal_canopy"),
                "annual_height_only_candidates": promoted, "annual_height_only_qualified": promoted & now,
                "v2_coherent_shaded_series": coherent.loc[roofs.index],
            }.items():
                record[f"{key}_buildings"] = int(mask.sum())
                record[f"{key}_projected_area_m2"] = roofs.loc[mask, "roof_area_m2"].sum()
            record["net_supported_buildings"] = record["gained_buildings"] - record["lost_buildings"]
            record["net_supported_projected_area_m2"] = (
                record["gained_projected_area_m2"] - record["lost_projected_area_m2"]
            )
            sector_table.append(record)
            ranks = {"sector": sector, "period": period}
            for key, mask in {
                "eligible_flat_ranked": stable.notna(), "stable_sunniest_fifth": stable.fillna(False),
                "same_cohort_bare_sunniest_fifth": sunny.fillna(False),
                "v1_shaded_in_ranked_cohort": v1_sunny.notna(),
                "v1_matched_sunniest_fifth": v1_sunny.fillna(False),
                "stable_within_previous_shaded": stable.fillna(False) & v1_sunny.notna(),
                "stable_newly_shaded": stable.fillna(False) & ~before,
            }.items():
                ranks[f"{key}_buildings"] = int(mask.sum())
                ranks[f"{key}_projected_area_m2"] = roofs.loc[mask, "roof_area_m2"].sum()
            ranking_table.append(ranks)
            for model in ("building_only", "canopy"):
                column = f"{model}_screen_status_{period}"
                for status, group in roofs.groupby(column, observed=True):
                    reason_table.append({
                        "sector": sector, "period": period, "model": model, "status": status,
                        "buildings": len(group), "projected_area_m2": group.roof_area_m2.sum(),
                    })
    return tuple(pd.DataFrame(rows) for rows in (sector_table, ranking_table, reason_table))


def sector_map(annual, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sectors = gpd.read_parquet(OUTPUT / "inventory/admin.parquet", columns=["admin_kind", "sector", "geometry"])
    sectors = sectors[sectors.admin_kind.eq("sector")].merge(annual, on="sector", validate="one_to_one")
    fig, panels = plt.subplots(2, 3, figsize=(12, 8.4))
    fig.patch.set_facecolor("#f8fafc")
    palettes = {"gained": "Greens", "lost": "OrRd", "unresolved": "Purples"}
    for col, (change, palette) in enumerate(palettes.items()):
        for row, unit in enumerate(("buildings", "projected_area_m2")):
            axis = panels[row, col]
            field = f"{change}_{unit}"
            display = sectors[field] if unit == "buildings" else sectors[field] / 1e4
            sectors.assign(value=display).plot(
                column="value", cmap=palette, vmin=0, vmax=max(display.max() * 1.15, 1e-8),
                edgecolor="#64748B", linewidth=0.8, ax=axis,
            )
            for record, value in zip(sectors.itertuples(index=False), display):
                point = record.geometry.representative_point()
                if unit == "buildings":
                    val = f"{int(value):,}"
                else:
                    val = "<0.1 ha" if 0 < value < 0.05 else f"{value:,.1f} ha"
                axis.annotate(f"S{int(record.sector)}\n{val}", (point.x, point.y), ha="center", va="center",
                              fontsize=8.4, color="#0f172a",
                              bbox={"facecolor": "#ffffff", "edgecolor": "none", "alpha": 0.82, "pad": 1.2})
            measure = "roofs" if row == 0 else "roof area"
            axis.set_title(f"{change.capitalize()} {measure}", loc="left",
                           fontsize=12, fontweight="bold", color="#0f172a")
            axis.set_axis_off()
    fig.text(0.055, 0.955, "Annual shaded estimate coverage", fontsize=20, weight="bold", color="#0f172a")
    fig.text(0.055, 0.92, "Bucharest sectors · Iteration 2 annual screen compared with the first release",
             fontsize=11, color="#334155")
    fig.text(0.055, 0.055, "Darker shading indicates a higher value within each map. Roof areas are projected.",
             fontsize=9, color="#334155")
    fig.text(0.055, 0.03, "Sector boundaries © OpenStreetMap contributors.", fontsize=9, color="#334155")
    fig.subplots_adjust(top=0.87, bottom=0.1, left=0.04, right=0.98, wspace=0.08, hspace=0.27)
    fig.savefig(output, dpi=160, facecolor=fig.get_facecolor())
    plt.close(fig)


def validate_written(path, old, sector_table, expected_tiles):
    screen_fields = [
        field for period in PERIODS for field in (
            f"screened_shaded_eligible_{period}", f"screened_shaded_{period}_{M2_KWH}",
            f"stable_sunniest_fifth_{period}", f"bare_sunniest_fifth_matched_{period}",
        )
    ]
    names = [*KEYS, "geometry", "estimated_roof_area_m2", "surface_basis", "estimate_model",
             *energies("irradiation"), *[f"incident_{period}_kwh" for period in PERIODS], *screen_fields]
    city = gpd.read_parquet(path, columns=names)
    same_inventory(old, city)
    if city.tile_id.nunique() != expected_tiles or city.crs != old.crs or not city.geometry.geom_equals_exact(
        old.geometry, tolerance=0,
    ).all():
        raise ValueError("Output geometries, projection or production tile membership changed")
    monthly = city[energies("irradiation", MONTHS)].to_numpy()
    if not np.isfinite(monthly).all():
        raise ValueError("Missing month in the coherent released series")
    closure = {}
    for period, slots in PERIODS.items():
        annual = city[f"irradiation_{period}_{M2_KWH}"]
        energy_error = float(np.abs(annual - monthly[:, slots].sum(axis=1)).max())
        kwh_error = float(np.abs(annual * city.estimated_roof_area_m2 - city[f"incident_{period}_kwh"]).max())
        if max(energy_error, kwh_error) > ENERGY_ATOL:
            raise ValueError(f"Export closure failed for {period}")
        closure[period] = {"kwh_m2": energy_error, "incident_kwh": kwh_error}
        eligible = city[f"screened_shaded_eligible_{period}"]
        screened = city[f"screened_shaded_{period}_{M2_KWH}"]
        if not np.array_equal(np.isfinite(screened), eligible):
            raise ValueError(f"Screened value and eligibility disagree for {period}")
        stable = city[f"stable_sunniest_fifth_{period}"].fillna(False)
        bare = city[f"bare_sunniest_fifth_matched_{period}"].fillna(False)
        if (stable & ~bare).any() or (stable & city.estimate_model.eq("facet")).any():
            raise ValueError(f"Stable rank includes an ineligible roof for {period}")
    if not city.loc[city.estimate_model.eq("facet"), "surface_basis"].eq("mapped_whole_roof_sloping_area").all():
        raise ValueError("The retained whole-roof facet requires sloping area")
    for period in PERIODS:
        supports = sector_table[sector_table.period.eq(period)]
        if supports.inventory_buildings.sum() != len(city) or not (
            supports.v2_supported_buildings + supports.unresolved_buildings == supports.inventory_buildings
        ).all():
            raise ValueError(f"Sector building counts do not close for {period}")
        if not np.allclose(supports.v2_supported_projected_area_m2 + supports.unresolved_projected_area_m2,
                           supports.inventory_projected_area_m2, rtol=0, atol=1e-7):
            raise ValueError(f"Sector roof areas do not close for {period}")
    return closure


def class_coverage(city):
    common = city[["sector", "building_class", "roof_area_m2"]]
    rows = []
    v1 = city.v1_estimate_model.isin(["block", "facet"])
    for period in PERIODS:
        v2 = city[f"screened_shaded_eligible_{period}"]
        grouped = common.assign(
            v1_supported=v1, v1_area=city.roof_area_m2.where(v1, 0),
            v2_supported=v2, v2_area=city.roof_area_m2.where(v2, 0),
            gained=v2 & ~v1, gained_area=city.roof_area_m2.where(v2 & ~v1, 0),
            lost=v1 & ~v2, lost_area=city.roof_area_m2.where(v1 & ~v2, 0),
        ).groupby(["sector", "building_class"], observed=True)
        rows.append(grouped.agg(
            inventory_buildings=("roof_area_m2", "size"), inventory_projected_area_m2=("roof_area_m2", "sum"),
            v1_supported_buildings=("v1_supported", "sum"), v1_supported_projected_area_m2=("v1_area", "sum"),
            v2_supported_buildings=("v2_supported", "sum"), v2_supported_projected_area_m2=("v2_area", "sum"),
            gained_buildings=("gained", "sum"), gained_projected_area_m2=("gained_area", "sum"),
            lost_buildings=("lost", "sum"), lost_projected_area_m2=("lost_area", "sum"),
        ).reset_index().assign(period=period))
    return pd.concat(rows, ignore_index=True)


def checked_scenario_manifest(path):
    receipt_path = path.with_suffix(".json")
    receipt = json.loads(receipt_path.read_text())
    if receipt["result_sha256"] != sha256(path) or receipt["tiles"] != 206:
        raise ValueError(f"Scenario output failed the producer receipt at {receipt_path}")
    return receipt_path, receipt


def release(config, bare_gates_only):
    selector = json.loads((EVIDENCE / "production_settings.json").read_text())
    heights = ["central", "low", "high", *selector["city_height_stress_scenarios"]]
    fixed = ["building_id", "sector", "tile_id", "geometry", "building_class", "geometry_status", "roof_area_m2",
             "height_m", "height_low_m", "height_high_m", "height_source", "estimate_model", "fallback_reason",
             "roof_sample_area_fraction", "higher_start_cell_sample_fraction", "outline_overlap_count",
             "geometric_release_qc_status", "facet_scope", "facet_area_m2", "estimated_roof_area_m2"]
    variables = [*energies("block"), *energies("baseline"), *energies("irradiation"),
                 *energies("unshaded_same_geometry", PERIODS), *[f"height_span_{period}_percent" for period in PERIODS]]
    old = gpd.read_parquet(V1, columns=fixed + variables)
    if not old.building_id.is_unique or old.crs.to_epsg() != 3844:
        raise ValueError("Expected one EPSG:3844 record per original building")
    scenario_path = DETAIL / ("city_canopy_reference.parquet" if bare_gates_only else "city_canopy_scenarios.parquet")
    manifest_path, manifest = checked_scenario_manifest(scenario_path)
    scene = pd.read_parquet(scenario_path)
    same_inventory(old, scene)
    if manifest.get("buildings", manifest.get("building_count")) != len(scene):
        raise ValueError("Scenario receipt has a different inventory count")
    geometry, canopy_geometry, all_geometry = matched_geometry(old, scene, config, heights)
    census = census_gates(old, scene, geometry, canopy_geometry, config)
    if bare_gates_only:
        print(census.gate_pass.groupby(level="leaf_case").agg(["count", "sum"]).to_string())
        return
    census.to_csv(EVIDENCE / "iteration2_release_census_numeric_gates.csv", float_format="%.8g")
    bare_path = EVIDENCE / "iteration2_geometry_sector_period.csv"
    leaf_path = EVIDENCE / "iteration2_canopy_sector_period.csv"
    facet_path = EVIDENCE / "iteration2_complete_facet_period.csv"
    facet = facet_evidence(old, facet_path)
    heldout = pd.concat([holdout_gates(bare_path, "bare"), holdout_gates(leaf_path)], verify_integrity=True)
    flags = {}
    for period in PERIODS:
        publish_period(old, scene, flags, geometry, canopy_geometry, all_geometry, heldout, census,
                       config, period, heights, facet.loc[period])
    coherent = coherent_series(old, scene, flags)
    pass_full = coherent["estimate_model"] != "horizontal"
    old_fields = fixed + [f"height_span_{period}_percent" for period in PERIODS]
    kept = old[old_fields].rename(columns={
        "estimate_model": "v1_estimate_model", "fallback_reason": "v1_fallback_reason",
        "estimated_roof_area_m2": "v1_estimated_roof_area_m2",
    })
    initial = {
        "release_version": "iteration_2",
        "canopy_source_imagery_year": 2019,
        "height_data_provenance": "November 2026 inventory; published height inputs retained",
        "weather_coverage": "PVGIS_SARAH3_2005_2023_166536_hours",
        "independent_rooftop_irradiance_verified": False,
        "canopy_eligible_geometry": canopy_geometry,
        "all_height_canopy_geometry_comparable": all_geometry,
        "fallback_reason": pd.Series(np.select(
            [pass_full, np.logical_or.reduce([flags[f"screened_shaded_eligible_{period}"] for period in PERIODS])],
            ["", "shaded_estimate_available_for_selected_periods"], default="all_shaded_periods_screened_out",
        ), dtype="string").replace("", pd.NA),
    }
    diagnostic = [*energies("block", PERIODS), *energies("baseline", PERIODS)]
    reference = [column for leaf in LEAVES for column in energies(f"canopy_reference_{leaf}", PERIODS)]
    central = [column for leaf in LEAVES[1:] for column in energies(f"canopy_central_{leaf}", PERIODS)]
    qc = [
        "reference_roof_sample_area_fraction", "reference_higher_start_cell_sample_fraction",
        "canopy_receiver_full_support", "canopy_reference_receiver_full_support",
        "canopy_reference_opaque_higher_start_cell_sample_fraction",
        *[f"canopy_{height}_opaque_higher_start_cell_sample_fraction" for height in heights],
    ]
    city = gpd.GeoDataFrame(pd.concat([
        kept, old[diagnostic], scene[reference + central + qc], pd.DataFrame({**initial, **flags, **coherent}),
    ], axis=1), geometry="geometry", crs=old.crs)
    if not city.columns.is_unique:
        raise ValueError("Output columns must be unique")
    sectors, ranking, reasons = sector_outputs(city)
    for name, table in (("sector_period", sectors), ("rank_opportunity", ranking), ("period_screen_status", reasons)):
        table.to_csv(EVIDENCE / f"iteration2_release_{name}.csv", index=False, float_format="%.8g")
    class_coverage(city).to_csv(EVIDENCE / "iteration2_release_sector_period_by_class.csv", index=False,
                                float_format="%.8g")
    map_path = OUTPUT / "figures/iteration2_sector_annual_support.png"
    sector_map(sectors[sectors.period.eq("annual")], map_path)
    destination = DETAIL / "solar_buildings.parquet"
    with TemporaryDirectory(prefix=".release-", dir=DETAIL) as staging:
        staged = Path(staging) / destination.name
        atomic_parquet(city, staged)
        closure = validate_written(staged, old, sectors, expected_tiles=206)
        staged.replace(destination)
    annual = sectors[sectors.period.eq("annual")]
    report = {
        "release_path": str(destination.relative_to(ROOT)),
        "release_sha256": sha256(destination),
        "source_sha256": {
            str(scenario_path.relative_to(ROOT)): manifest["result_sha256"],
            **{str(path.relative_to(ROOT)): sha256(path) for path in [V1, manifest_path, bare_path, leaf_path,
                                                                   facet_path, CONFIG]},
        },
        "original_buildings": len(city),
        "tiles": city.tile_id.nunique(),
        "crs": "EPSG:3844",
        "monthly_and_incident_closure_absolute_error": closure,
        "coherent_model_counts": {name: int(count) for name, count in city.estimate_model.value_counts().items()},
        "annual_totals": {column: float(annual[column].sum()) for column in annual.columns
                          if column.endswith(("_buildings", "_area_m2"))},
        "scenarios": {"height_states": heights, "canopy_cases": LEAVES},
        "height_policy": "Retained the released height estimates and ranges because the masked tests supported no replacement.",
        "canopy_vintage": ["2019-02-19", "2019-05-03"],
        "assumed_monthly_opaque_fractions": config["tree_extremes"]["seasonal_assumed_opaque_fractions"],
        "thresholds": config["holdout_gates"],
        "individual_candidate_gate": "Absolute production–fine difference ≤12 kWh/m² annually or ≤8 kWh/m² each season.",
        "sector_gates": "Held-out sector and city census cohort must pass published median/P90 absolute and rank thresholds on matched same-plane numerical results. Canopy needs both seasonal and opaque passes.",
        "geometry": "At least 99.5% sampled area and less than 50% higher start-cell area in required scenes. Canopy additionally requires complete native raster through both 500 m production and 850 m fine shadow range.",
        "period_selection": "Nullable screened estimates choose eligible seasonal canopy or building-only. The separate coherent model selects a single source for every month and period, with the horizontal reference as the fallback.",
        "facet": "The one complete mapped facet passed its separate finer-reference and height-spread checks and retains its sloping-area building-only series. No facet canopy series is available.",
        "quintile": "Per-sector, matched eligible flat surfaces with all 18 finite and geometrically comparable scenarios; strict top floor(n/5) with ambiguous cutoff ties excluded. Null means outside the matched rank cohort.",
        "evidence": "Numerical agreement, geometry checks and scenario sensitivity. Independent same-plane rooftop irradiance verification remains unavailable.",
        "map_path": str(map_path.relative_to(ROOT)),
    }
    (EVIDENCE / "iteration2_release_checks.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bare-gates-only", action="store_true")
    args = parser.parse_args()
    assert tie_safe_quintile([3, 2, 1, 0, -1]).tolist() == [True, False, False, False, False]
    assert not tie_safe_quintile([3, 3 + 1e-10, 1, 0, -1]).any()
    assert tie_safe_quintile([4, 4, 3, 3, 3, 3, 2, 2, 1, 0]).sum() == 2
    release(json.loads(CONFIG.read_text()), args.bare_gates_only)


if __name__ == "__main__":
    main()
