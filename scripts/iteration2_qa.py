"""Verify the complete pyramid and city canopy rays at seams and the municipal edge."""

import argparse
from dataclasses import replace
from itertools import product
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from numba import config as numba_config, set_num_threads

import iteration2_city_canopy as city
from iteration2_city_canopy import BLOCK_MONTHLY, CANOPY, CONFIG, INVENTORY, RELEASE, SELECTION, WEATHER
from iteration2_experiments import settings, write_json
from canopy_proximity import sha256
from solar_energy import PERIODS
from solar_experiments import combine_facets, sunny
from solar_model import Model


def check_city_assembly(output, evidence):
    saved = output / "city_canopy_scenarios.parquet"
    receipt = json.loads(saved.with_suffix(".json").read_text())
    if sha256(saved) != receipt["result_sha256"]:
        raise ValueError("Assembled canopy scenario file failed its receipt hash")
    published = pd.read_parquet(saved)
    canonical = pd.read_parquet(RELEASE, columns=city.KEYS).sort_values("building_id").reset_index(drop=True)
    assert published.building_id.is_unique and published[city.KEYS].equals(canonical)
    assert len(published) == receipt["building_count"] and published.tile_id.nunique() == receipt["tiles"]
    assert (published.canopy_reference_receiver_full_support <= published.canopy_receiver_full_support).all()
    max_closure = 0.0
    selection = json.loads(SELECTION.read_text())
    heights = ["central", "low", "high", *selection["city_height_stress_scenarios"], "reference"]
    leaf_cases = ("opaque", "seasonal", "bare")
    for height, leaf in product(heights, leaf_cases):
        columns = [f"canopy_{height}_{leaf}_{period}_kwh_m2" for period in PERIODS]
        energy = published[columns]
        seasonal_sum = energy[columns[1:]].sum(axis=1, min_count=4)
        assert np.allclose(energy[columns[0]], seasonal_sum, atol=1e-7, rtol=0, equal_nan=True)
        max_closure = max(max_closure, (energy[columns[0]] - seasonal_sum).abs().max())
        if leaf != "bare":
            mask = (published.canopy_reference_receiver_full_support if height == "reference"
                    else published.canopy_receiver_full_support)
            assert np.array_equal(energy.notna().all(axis=1), mask)
    for height, period in product(heights, PERIODS):
        columns = [f"canopy_{height}_{leaf}_{period}_kwh_m2" for leaf in leaf_cases]
        energy = published[columns].dropna().to_numpy()
        assert (np.diff(energy, axis=1) >= -1e-7).all()
    write_json(evidence / "iteration2_city_canopy_assembly_check.json", {
        **receipt, "maximum_closure_kwh_m2": max_closure, "leaf_scenario_order_checked": True,
        "canopy_masks_checked": True, "canonical_keys_checked": True,
    })


def verify_complete_facets(model, evidence):
    columns = ["building_id", "estimate_model", *(f"irradiation_{period}_kwh_m2" for period in PERIODS)]
    release = pd.read_parquet(RELEASE, columns=columns).query("estimate_model == 'facet'")
    if len(release) != 1:
        raise ValueError("Expected a single complete facet building in the pinned release")
    old = release.iloc[0]
    building = model.buildings.iloc[model.building_index_by_id[old.building_id]]
    selection = json.loads(SELECTION.read_text())
    height_cases = ["central", "low", "high", *selection["city_height_stress_scenarios"]]
    production, reference = settings(model.config)
    local_obstacles = model.local_obstacles
    results = []
    for case in height_cases:
        combined = {}
        for label, settings_base in (("production", production), ("reference", reference)):
            scene = replace(settings_base, height_scenario=case)
            receiver = building.copy()
            receiver["height_m"] = model.heights(building.to_frame().T, scene)[0]

            def scenario_obstacles(grid):
                frame = local_obstacles(grid)
                return frame.assign(height_m=model.heights(frame, scene))

            with patch.object(model, "local_obstacles", side_effect=scenario_obstacles):
                faces, status = model.model_facets(receiver, scene)
            if len(faces) != 4:
                raise ValueError(f"Complete pyramid became unresolved in {label}/{case}: {status}")
            values = combine_facets(faces)
            if not np.isclose(values["facet_projected_area_m2"], building.roof_area_m2, atol=1e-5):
                raise ValueError("Complete pyramid face area failed to reconcile")
            combined[label] = values
        for period in PERIODS:
            key = f"facet_{period}_kwh_m2"
            results.append({
                "building_id": building.building_id, "sector": int(building.sector), "height_case": case,
                "period": period, "sloped_area_m2": combined["production"]["facet_area_m2"],
                "projected_area_m2": combined["production"]["facet_projected_area_m2"],
                "roof_peak_height_m": float(receiver.height_m), "facet_count": 4,
                "production_kwh_m2": combined["production"][key], "reference_kwh_m2": combined["reference"][key],
                "production_minus_reference_kwh_m2": combined["production"][key] - combined["reference"][key],
            })
    frame = pd.DataFrame(results)
    central = frame[frame.height_case.eq("central")].set_index("period")
    for period in PERIODS:
        assert np.isclose(central.loc[period, "production_kwh_m2"], old[f"irradiation_{period}_kwh_m2"], atol=1e-7,
                          rtol=0)
    frame.to_csv(evidence / "iteration2_complete_facet_geometry.csv", index=False)
    limits = model.config["receiver_fallbacks"]
    gates = model.config["holdout_gates"]
    decisions = []
    for period, rows in frame.groupby("period", sort=False):
        annual = period == "annual"
        height_threshold = limits["height_span_annual_percent" if annual else "height_span_season_percent"]
        numeric_threshold = gates[
            "median_absolute_annual_kwh_m2" if annual else "median_absolute_season_kwh_m2"
        ]
        spread = rows.production_kwh_m2.max() - rows.production_kwh_m2.min()
        central_energy = central.loc[period, "production_kwh_m2"]
        local_error = abs(central.loc[period, "production_minus_reference_kwh_m2"])
        decisions.append({
            "building_id": building.building_id, "sector": int(building.sector), "period": period,
            "production_kwh_m2": central_energy,
            "reference_kwh_m2": central.loc[period, "reference_kwh_m2"],
            "central_absolute_delta_kwh_m2": local_error,
            "projected_area_m2": central.loc[period, "projected_area_m2"],
            "sloped_area_m2": central.loc[period, "sloped_area_m2"],
            "height_span_kwh_m2": spread, "height_span_percent": spread / central_energy * 100,
            "numeric_single_surface_pass": bool(local_error <= numeric_threshold),
            "facet_height_span_pass": bool(central_energy >= 1 and spread / central_energy * 100 <= height_threshold),
        })
    return pd.DataFrame(decisions)


def city_seams(model, output, evidence):
    periods = [f"canopy_central_opaque_{period}_kwh_m2" for period in PERIODS]
    fields = ["building_id", "sector", "tile_id", "canopy_receiver_full_support",
              "canopy_central_bare_annual_kwh_m2", *periods]
    canopy = pd.read_parquet(output / "city_canopy_canopy.parquet", columns=fields)
    indices = model.building_index_by_id.loc[canopy.building_id].to_numpy()
    size = model.config["core_tile_m"]
    x, y = model.x[indices], model.y[indices]
    edge_distance = np.minimum.reduce([x % size, (-x) % size, y % size, (-y) % size])
    canopy["position"] = indices
    canopy["nearest_tile_edge_m"] = edge_distance
    canopy["near_south_boundary"] = (y % size) <= 10
    canopy["annual_canopy_loss"] = canopy.canopy_central_bare_annual_kwh_m2 - canopy[periods[0]]
    candidates = canopy[canopy.canopy_receiver_full_support & (edge_distance <= 10)].sort_values(
        ["near_south_boundary", "annual_canopy_loss", "building_id"], ascending=[False, False, True],
    )
    chosen = candidates.groupby("sector", sort=True).head(2)
    production, _ = settings(model.config)
    queue = {tile: bounds for tile, bounds, _ in model.queue()}
    vegetation = model.vegetation
    rows = []
    for roof in chosen.itertuples(index=False):
        position = roof.position
        bounds = queue[roof.tile_id]
        xmin, ymin, xmax, ymax = bounds
        x, y = model.x[position], model.y[position]
        shifted = (x - size / 2, y - size / 2, x + size / 2, y + size / 2)

        def limited_canopy(grid, source):
            tree_height = vegetation(grid, source)
            east = grid.left + (np.arange(grid.shape[1]) + .5) * grid.cell
            north = grid.top - (np.arange(grid.shape[0]) + .5) * grid.cell
            core_cells = ((east >= xmin) & (east < xmax))[None, :] & ((north >= ymin) & (north < ymax))[:, None]
            return np.where(core_cells, tree_height, 0)

        current = model.block([position], bounds, production, tree_mode="observed").frame
        alternative = model.block([position], shifted, production, tree_mode="observed").frame
        with patch.object(model, "vegetation", side_effect=limited_canopy):
            clipped = model.block([position], bounds, production, tree_mode="observed").frame
        assert np.allclose(current[BLOCK_MONTHLY], alternative[BLOCK_MONTHLY], rtol=0, atol=1e-7)
        for period in PERIODS:
            column = f"block_{period}_kwh_m2"
            canonical = current[column].iloc[0]
            assert np.isclose(canonical, getattr(roof, f"canopy_central_opaque_{period}_kwh_m2"), rtol=0, atol=1e-7)
            rows.append({
                "building_id": roof.building_id, "sector": roof.sector, "original_tile_id": roof.tile_id,
                "nearest_tile_edge_m": roof.nearest_tile_edge_m, "period": period,
                "full_halo_kwh_m2": canonical, "shifted_core_kwh_m2": alternative[column].iloc[0],
                "core_only_trees_kwh_m2": clipped[column].iloc[0],
                "shift_delta_kwh_m2": alternative[column].iloc[0] - canonical,
                "omitting_beyond_tile_canopy_delta_kwh_m2": clipped[column].iloc[0] - canonical,
            })
    report = pd.DataFrame(rows)
    assert report.omitting_beyond_tile_canopy_delta_kwh_m2.ge(-1e-7).all()
    assert report.query("period == 'annual'").omitting_beyond_tile_canopy_delta_kwh_m2.gt(0.1).any()
    report.to_csv(evidence / "iteration2_city_canopy_tile_seams.csv", index=False)
    return report


def exterior_casters(model, evidence):
    source = Path("outputs/experiments/boundary_external_casters_by_building.csv")
    targets = pd.read_csv(source, usecols=["building_id", "external_obstacle_id", "external_rise_m",
                                         "external_distance_m"])
    production, _ = settings(model.config)
    omit = set(model.obstacles.loc[~model.obstacles.inside_city.fillna(False), "obstacle_id"])
    rows = []
    for target in targets.itertuples(index=False):
        position = model.building_index_by_id[target.building_id]
        bounds = model.buildings.geometry.iloc[position].bounds
        included = model.block([position], bounds, production, tree_mode="observed").frame.iloc[0]
        clipped = model.block([position], bounds, production, tree_mode="observed", exterior_mask=omit).frame.iloc[0]
        for period in PERIODS:
            column = f"block_{period}_kwh_m2"
            rows.append({
                **target._asdict(), "period": period, "full_city_and_outer_casters_kwh_m2": included[column],
                "municipal_casters_only_kwh_m2": clipped[column],
                "omitting_exterior_buildings_delta_kwh_m2": clipped[column] - included[column],
            })
    report = pd.DataFrame(rows)
    assert report.query("period == 'annual'").omitting_exterior_buildings_delta_kwh_m2.gt(0.1).any()
    report.to_csv(evidence / "iteration2_city_canopy_exterior_casters.csv", index=False)
    return report


def city_canopy_impact(output, evidence):
    keys = ["building_id", "sector", "tile_id"]
    bare = [f"canopy_central_bare_{period}_kwh_m2" for period in PERIODS]
    seasonal = [f"canopy_central_seasonal_{period}_kwh_m2" for period in PERIODS]
    canopy = pd.read_parquet(output / "city_canopy_canopy.parquet", columns=[
        *keys, "canopy_receiver_full_support", "canopy_central_opaque_higher_start_cell_sample_fraction",
        *bare, *seasonal,
    ])
    release = pd.read_parquet(RELEASE, columns=[
        *keys, "roof_area_m2", "roof_sample_area_fraction", "higher_start_cell_sample_fraction",
        *(f"block_{period}_kwh_m2" for period in PERIODS),
    ])
    all_roofs = release.merge(canopy, on=keys, validate="one_to_one")
    assert len(all_roofs) == len(release) == len(canopy)
    block = all_roofs[[f"block_{period}_kwh_m2" for period in PERIODS]].to_numpy()
    assert np.allclose(all_roofs[bare].to_numpy(), block, atol=1e-7, rtol=0, equal_nan=True)
    minimum_area = json.loads(CONFIG.read_text())["receiver_fallbacks"]["roof_sample_coverage_fraction"]
    valid_geometry = (all_roofs.canopy_receiver_full_support & all_roofs.roof_sample_area_fraction.ge(minimum_area)
                      & all_roofs.higher_start_cell_sample_fraction.lt(0.5)
                      & all_roofs.canopy_central_opaque_higher_start_cell_sample_fraction.lt(0.5))
    finite_series = np.isfinite(all_roofs[bare + seasonal]).all(axis=1)
    rows = []
    for sector, roofs in [("city", all_roofs), *all_roofs.groupby("sector", observed=True)]:
        common = roofs[(valid_geometry & finite_series).loc[roofs.index]]
        for period, left, right in zip(PERIODS, bare, seasonal):
            loss = common[left] - common[right]
            assert loss.ge(-1e-7).all()
            ranked = common[["building_id", left, right]].round({left: 6, right: 6})
            top_left, top_right = sunny(ranked, left), sunny(ranked, right)
            matched = top_left & top_right
            assert len(top_left) == len(top_right)
            bare_threshold = ranked.loc[ranked.building_id.isin(top_left), left].min()
            seasonal_threshold = ranked.loc[ranked.building_id.isin(top_right), right].min()
            rows.append({
                "sector": sector, "period": period, "mapped_roofs": len(roofs),
                "mapped_projected_area_m2": roofs.roof_area_m2.sum(),
                "matched_roofs": len(common), "matched_projected_area_m2": common.roof_area_m2.sum(),
                "median_loss_kwh_m2": loss.median(), "p90_loss_kwh_m2": loss.quantile(0.9),
                "sunny_fifth_roofs": len(top_left), "retained_sunny_fifth_roofs": len(matched),
                "sunny_top_quintile_retention": len(matched) / len(top_left),
                "bare_boundary_tie_roofs": int(ranked[left].eq(bare_threshold).sum()),
                "seasonal_boundary_tie_roofs": int(ranked[right].eq(seasonal_threshold).sum()),
            })
    path = evidence / "iteration2_city_canopy_impact.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    write_json(evidence / "iteration2_city_canopy_impact_check.json", {
        "cohort": (
            "Census of matched production building-only and seasonal-canopy estimates, using finite series, "
            "99.5% sampled roof area, less than 50% above-start conflict in both scenes and full canopy "
            "support through the 500 m production cast range of the whole roof."
        ),
        "geometry": "Comparable horizontal roof samples using central building heights on the same weather.",
        "loss": "Central bare minus central seasonal irradiation in kWh/m² on the same projected roof.",
        "rank_tie_rule": (
            "Round irradiation to six decimals for ranking, sort higher first and break ties by building ID "
            "ascending. Use ceil(N/5) within each city or sector cohort and divide shared membership by that size."
        ),
        "canopy_imagery_year": 2019, "model_has_height_eligibility_filter": False,
        "canopy_stage_result_sha256": sha256(output / "city_canopy_canopy.parquet"),
        "result_sha256": sha256(path),
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--output", type=Path, default=Path("outputs/iteration2"))
    parser.add_argument("--evidence", type=Path, default=Path("outputs/experiments"))
    parser.add_argument("--verify-city-assembly", action="store_true")
    parser.add_argument("--city-canopy-impact", action="store_true")
    args = parser.parse_args()
    if args.verify_city_assembly:
        check_city_assembly(args.output, args.evidence)
        return
    if args.city_canopy_impact:
        city_canopy_impact(args.output, args.evidence)
        return
    set_num_threads(min(args.threads, numba_config.NUMBA_NUM_THREADS))
    model = Model(INVENTORY / "buildings.parquet", INVENTORY / "obstacles.parquet", WEATHER,
                  json.loads(CONFIG.read_text()), canopy=[CANOPY])
    facets = verify_complete_facets(model, args.evidence)
    facets.to_csv(args.evidence / "iteration2_complete_facet_period.csv", index=False)
    seams = city_seams(model, args.output, args.evidence)
    exterior = exterior_casters(model, args.evidence)
    city_canopy_impact(args.output, args.evidence)
    annual = seams[seams.period.eq("annual")]
    write_json(args.evidence / "iteration2_city_canopy_spatial_check.json", {
        "seam_roofs": seams.building_id.nunique(),
        "seam_selection": "Up to two roofs per sector near tile edges and with strong canopy attenuation.",
        "seam_maximum_absolute_shift_kwh_m2": seams.shift_delta_kwh_m2.abs().max(),
        "seam_roofs_affected_by_beyond_tile_canopy": int(annual.omitting_beyond_tile_canopy_delta_kwh_m2.gt(1e-7).sum()),
        "maximum_annual_delta_omitting_beyond_tile_canopy_kwh_m2": annual.omitting_beyond_tile_canopy_delta_kwh_m2.max(),
        "external_constituent": "Matched canopy scenes with and without mapped obstructions beyond the municipality.",
        "external_caster_roofs": exterior.building_id.nunique(),
        "maximum_annual_delta_omitting_exterior_buildings_kwh_m2": exterior.loc[
            exterior.period.eq("annual"), "omitting_exterior_buildings_delta_kwh_m2"
        ].max(),
    })


if __name__ == "__main__":
    main()
