"""Freeze, run, and evaluate the six-sector spatial transfer experiment."""

import argparse
from dataclasses import replace
import hashlib
from itertools import product
import json
import math
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import from_bounds
from rasterio.warp import Resampling
from numba import config as numba_config, set_num_threads
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
import shapely
from shapely.geometry import box

from canopy_proximity import sha256
from iteration2_city_canopy import BLOCK_MONTHLY, WEATHER, SELECTION, canopy_coverage, case_columns
from solar_city import atomic_parquet
from solar_energy import PERIODS
from solar_experiments import assess_gates, combine_facets, paired_metrics
from solar_geometry import Grid, raster_surface
from solar_model import Model, Settings, read_gridded, zone_bounds


SEED = 20261130
WINDOW_M = 600
SHADOW_HALO_M = 850
HALO_CLEARANCE_M = 2 * SHADOW_HALO_M + 10
DEVELOPMENT_TILES = ("486_268", "489_273")
CANOPY_SCREEN_RANGE_M = 50
INVENTORY = Path("outputs/inventory")
RELEASE = Path("outputs/solar_buildings.parquet")
PROXIMITY = Path("outputs/solar_canopy_proximity.parquet")
CANOPY = Path("data/processed/canopy/canopy_height_3m.tif")
CONFIG = Path("config/solar_experiments.json")
DESIGN_FILE = "iteration2_sampling_design.json"
BUILDING_FILE = "holdout_buildings.parquet"
WINDOW_FILE = "holdout_windows.parquet"
STRATA = (
    "roof_size", "density_band", "height_source", "building_class", "morphology",
    "courtyard", "municipal_edge", "canopy_20m_flag_after_3m_building_margin",
)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def grid_bounds(i, j, width):
    return (i * width, j * width, (i + 1) * width, (j + 1) * width)


def effective_bounds(core, roofs):
    if roofs.empty:
        return core
    extent = roofs.total_bounds
    return tuple(np.r_[np.minimum(core[:2], extent[:2]), np.maximum(core[2:], extent[2:])])


def design_population(config):
    fields = [
        "building_id", "sector", "geometry", "building_class", "roof_area_m2", "height_m",
        "height_source", "roof_shape", "facet_eligible", "density_150m", "estimate_model",
    ]
    population = gpd.read_parquet(RELEASE, columns=fields).sort_values("building_id").reset_index(drop=True)
    proximity = pd.read_parquet(PROXIMITY, columns=[
        "building_id", "canopy_20m_full_raster_support", "canopy_20m_flag_after_3m_building_margin",
    ])
    population = population.merge(proximity, on="building_id", validate="one_to_one")
    assert len(population) == len(proximity) and population.crs.to_epsg() == 3844
    population["roof_size"] = pd.cut(
        population["roof_area_m2"], [0, 150, 500, np.inf],
        labels=["small_lt150", "medium_150_to_500", "large_ge500"], right=False,
    )
    population["density_band"] = pd.cut(
        population["density_150m"], [-np.inf, *config["density_bands_footprint_fraction"], np.inf],
        labels=["lower", "medium", "higher"],
    )
    parts, owners = shapely.get_parts(population.geometry.to_numpy(), return_index=True)
    population["courtyard"] = np.bincount(
        owners, weights=shapely.get_num_interior_rings(parts), minlength=len(population),
    ) > 0
    municipal = gpd.read_parquet(INVENTORY / "admin.parquet").query("admin_kind == 'municipality'")
    population["municipal_edge"] = population.geometry.distance(municipal.geometry.iloc[0].boundary) <= 100
    population["morphology"] = np.select(
        [population["courtyard"], population["height_m"] >= config["tower_height_m"],
         population["roof_area_m2"] >= 500,
         (population["roof_area_m2"] < 150) & (population["height_m"] <= 12)],
        ["courtyard", "tower", "large_footprint", "small_low_rise"], default="other",
    )
    return population


def sampling_coverage(population, evidence):
    rows = []
    for sector, buildings in [("city", population), *population.groupby("sector", observed=True)]:
        for field in ("all", *STRATA):
            groups = [("all", buildings)] if field == "all" else buildings.groupby(
                field, observed=True, dropna=False,
            )
            for value, group in groups:
                frame = group[group["inclusion_probability"] > 0]
                selected = frame[frame["selected"]]
                rows.append({
                    "sector": sector, "group_kind": field, "group": str(value),
                    "population_buildings": len(group), "population_area_m2": group.roof_area_m2.sum(),
                    "frame_buildings": len(frame), "frame_area_m2": frame.roof_area_m2.sum(),
                    "sample_buildings": len(selected), "sample_area_m2": selected.roof_area_m2.sum(),
                    "sample_windows": selected.window_id.nunique(),
                    "sample_spatial_clusters": selected.spatial_cluster.nunique(),
                    "design_estimated_frame_buildings": (1 / selected.inclusion_probability).sum(),
                    "design_estimated_frame_area_m2": (selected.roof_area_m2 / selected.inclusion_probability).sum(),
                })
    pd.DataFrame(rows).to_csv(evidence / "iteration2_sampling_coverage.csv", index=False)


def freeze_design(config, output, evidence):
    population = design_population(config)
    points = population.representative_point()
    x, y = points.x.to_numpy(), points.y.to_numpy()
    exclusions = {
        name: zone_bounds(center, config["zone_size_m"])
        for field in ("pilot_centers_lon_lat", "vegetated_candidates_lon_lat",
                      "holdout_centers_lon_lat", "reserve_holdout_centers_lon_lat")
        for name, center in config[field].items()
    }
    for tile in DEVELOPMENT_TILES:
        i, j = map(int, tile.split("_"))
        exclusions[tile] = grid_bounds(i, j, config["core_tile_m"])
    exclusion_shapes = {}
    for name, bounds in exclusions.items():
        x0, y0, x1, y1 = bounds
        in_core = (x >= x0) & (x < x1) & (y >= y0) & (y < y1)
        exclusion_shapes[name] = box(*effective_bounds(bounds, population[in_core]))
    exclusion = shapely.union_all(list(exclusion_shapes.values()))

    cells = pd.DataFrame({"i": (x // WINDOW_M).astype(int), "j": (y // WINDOW_M).astype(int)})
    population["window_id"] = pd.Series(pd.NA, index=population.index, dtype="string")
    records = []
    with rasterio.open(CANOPY) as source:
        for (i, j), positions in cells.groupby(["i", "j"]).indices.items():
            parcel = population.iloc[positions]
            sector = int(parcel.sector.value_counts().sort_index().idxmax())
            roofs = parcel[parcel.sector == sector]
            core = grid_bounds(i, j, WINDOW_M)
            effective = box(*effective_bounds(core, roofs))
            nearest_exclusion = min(exclusion_shapes, key=lambda name: effective.distance(exclusion_shapes[name]))
            clearance = effective.distance(exclusion)
            window_id = f"S{sector}_{i}_{j}"
            population.loc[roofs.index, "window_id"] = window_id
            raster_window = from_bounds(*core, transform=source.transform).round_offsets().round_lengths()
            canopy = source.read(1, window=raster_window, masked=True, boundless=True)
            valid_canopy = canopy.compressed()
            records.append({
                "window_id": window_id, "sector": sector, "xmin": core[0], "ymin": core[1],
                "xmax": core[2], "ymax": core[3], "roof_count": len(roofs),
                "roof_area_m2": roofs.roof_area_m2.sum(), "other_sector_roof_count": len(parcel) - len(roofs),
                "distance_to_prior_or_development_core_m": clearance, "nearest_excluded_zone": nearest_exclusion,
                "small_low_rise_fraction": roofs.morphology.eq("small_low_rise").mean(),
                "density_median": roofs.density_150m.median(),
                "imputed_fraction": roofs.height_source.eq("imputed").mean(),
                "canopy_fraction": float(np.mean((valid_canopy >= 2) & (valid_canopy <= 45)))
                if len(valid_canopy) else np.nan,
                "municipal_edge_fraction": roofs.municipal_edge.mean(),
                "inclusion_probability": 0.0, "draw_stratum": "", "selected": False,
                "frame_status": "eligible" if clearance > HALO_CLEARANCE_M and len(roofs) >= 30
                else ("shadow_halo_conflict" if clearance <= HALO_CLEARANCE_M else "fewer_than_30_owner_roofs"),
                "effective_geometry": effective,
            })
    frame = pd.DataFrame(records).set_index("window_id").sort_index()
    draws = []
    rng = np.random.default_rng(SEED)
    features = [
        "small_low_rise_fraction", "density_median", "imputed_fraction", "canopy_fraction",
        "municipal_edge_fraction",
    ]
    for sector, candidates in frame[frame.frame_status == "eligible"].groupby("sector", sort=True):
        score = candidates[features].rank(pct=True).fillna(0.5).mean(axis=1)
        ordered = score.sort_values(kind="stable").index.to_numpy()
        lower, upper = np.array_split(ordered, 2)
        frame.loc[lower, "draw_stratum"] = "lower_composite"
        frame.loc[upper, "draw_stratum"] = "upper_composite"
        gaps = shapely.distance(
            frame.loc[lower, "effective_geometry"].to_numpy()[:, None],
            frame.loc[upper, "effective_geometry"].to_numpy()[None, :],
        )
        couples = np.argwhere(gaps > HALO_CLEARANCE_M)
        if not len(couples):
            raise ValueError(f"Sector {sector} has no separated cross-stratum pair")
        frame.loc[lower, "inclusion_probability"] = np.bincount(couples[:, 0], minlength=len(lower)) / len(couples)
        frame.loc[upper, "inclusion_probability"] = np.bincount(couples[:, 1], minlength=len(upper)) / len(couples)
        assert np.isclose(frame.loc[ordered, "inclusion_probability"].sum(), 2)
        draw = int(rng.integers(len(couples)))
        i, j = couples[draw]
        selected_ids = [lower[i], upper[j]]
        frame.loc[selected_ids, "selected"] = True
        draws.append({
            "sector": int(sector), "admissible_pair_count": len(couples), "draw_zero_based": draw,
            "window_ids": selected_ids, "effective_core_gap_m": float(gaps[i, j]),
        })
    frame.loc[(frame.frame_status == "eligible") & (frame.inclusion_probability == 0),
              "frame_status"] = "no_separated_cross_stratum_partner"
    selected = frame[frame.selected].copy()
    assert selected.groupby("sector").size().to_dict() == {sector: 2 for sector in range(1, 7)}
    effective = selected.effective_geometry.to_numpy()
    _, clusters = connected_components(shapely.distance(effective[:, None], effective[None, :])
                                        <= HALO_CLEARANCE_M, directed=False)
    selected["spatial_cluster"] = [f"cluster_{index + 1:02d}" for index in clusters]
    guarantees = shapely.buffer(effective, SHADOW_HALO_M)
    assert shapely.disjoint(guarantees, shapely.buffer(exclusion, SHADOW_HALO_M)).all()
    windows = gpd.GeoDataFrame(
        selected.drop(columns="effective_geometry").reset_index(),
        geometry=shapely.box(*selected[["xmin", "ymin", "xmax", "ymax"]].to_numpy().T), crs=3844,
    )
    population["inclusion_probability"] = population.window_id.map(frame.inclusion_probability).fillna(0)
    population["selected"] = population.window_id.isin(selected.index)
    population["spatial_cluster"] = population.window_id.map(selected.spatial_cluster)
    sample = population[population.selected].drop(columns="selected").copy()
    sample["design_weight"] = 1 / sample.inclusion_probability
    sample["draw_stratum"] = sample.window_id.map(selected.draw_stratum)
    assert sample.building_id.is_unique and len(sample) == selected.roof_count.sum()
    assert windows.geometry.notna().all() and (windows.geometry.area == WINDOW_M ** 2).all()
    atomic_parquet(windows, output / WINDOW_FILE)
    atomic_parquet(sample, output / BUILDING_FILE)
    in_frame = population[population.inclusion_probability > 0]
    atomic_parquet(pd.DataFrame(in_frame[["building_id", "sector", "window_id", "inclusion_probability"]]),
                   output / "positive_probability_frame_buildings.parquet")
    frame.drop(columns="effective_geometry").to_csv(evidence / "iteration2_sampling_frame.csv")
    windows.drop(columns="geometry").to_csv(evidence / "iteration2_holdout_windows.csv", index=False)
    sampling_coverage(population, evidence)
    manifest = {
        "inventory": "b451702 November 2026 canonical roofs and obstruction inventory",
        "seed": SEED, "generator": "numpy PCG64", "window_width_m": WINDOW_M,
        "minimum_roofs_in_owner_sector": 30, "shadow_halo_m": SHADOW_HALO_M,
        "minimum_required_effective_core_gap_m": HALO_CLEARANCE_M,
        "legacy_and_development_areas": {name: list(g.bounds) for name, g in exclusion_shapes.items()},
        "eligible_frame": (
            "Non-overlapping 600 m EPSG:3844 grid cores with half-open edges. "
            "A building belongs by footprint representative point and canonical sector. "
            "Only the sector with the largest roof count in each core is eligible (ties go to lower sector). "
            "Only windows with positive probability have population support. "
            "The numerical bounds also encompass all selected roof footprints."
        ),
        "stratification": (
            "Within sector average the fractional ranks of five window covariates, "
            "sort by score then window ID and split at the median. Draw uniformly "
            "from all lower-by-upper pairs with clear effective core separation."
        ),
        "covariates": features,
        "weights": "Inverse marginal probability of the selected window across its sector's admissible pairs.",
        "geographic_inference": (
            "Groups with zero inclusion probability, including legacy and development halos, "
            "sparse cores and minority-sector roofs, have no design-based estimate. "
            "Across sectors the shadow halos may touch. Intersecting halo groups form spatial clusters."
        ),
        "population_roofs": len(population), "population_projected_area_m2": population.roof_area_m2.sum(),
        "positive_probability_roofs": int(population.inclusion_probability.gt(0).sum()),
        "positive_probability_projected_area_m2": population.loc[
            population.inclusion_probability.gt(0), "roof_area_m2"
        ].sum(),
        "sample_roofs": len(sample), "sample_projected_area_m2": sample.roof_area_m2.sum(),
        "spatial_clusters": int(len(np.unique(clusters))),
        "sector_pair_draws": draws,
        "inputs_sha256": {str(path): sha256(path) for path in (RELEASE, PROXIMITY, CANOPY, CONFIG,
                                                              INVENTORY / "admin.parquet")},
        "holdout_sha256": {name: sha256(output / name) for name in (WINDOW_FILE, BUILDING_FILE)},
    }
    write_json(evidence / DESIGN_FILE, manifest)
    print(json.dumps(manifest, indent=2), flush=True)


def read_sample(output, evidence):
    receipt = json.loads((evidence / DESIGN_FILE).read_text())
    for name, expected in receipt["holdout_sha256"].items():
        if sha256(output / name) != expected:
            raise ValueError(f"The frozen draw receipt does not match {name}")
    return gpd.read_parquet(output / BUILDING_FILE), gpd.read_parquet(output / WINDOW_FILE), receipt


def core_bounds(window):
    return (window.xmin, window.ymin, window.xmax, window.ymax)


def supplementary_sample(config, sample, windows, evidence):
    population = design_population(config)
    points = population.representative_point()
    population["window_id"] = (
        "S" + population.sector.astype(str) + "_" + (points.x // WINDOW_M).astype(int).astype(str)
        + "_" + (points.y // WINDOW_M).astype(int).astype(str)
    )
    frame = pd.read_csv(evidence / "iteration2_sampling_frame.csv").query("frame_status == 'eligible' and not selected")
    population = population[population.window_id.isin(frame.window_id)]
    groups = population.groupby("window_id")
    restricted = shapely.union_all([
        box(*effective_bounds(core_bounds(row), sample[sample.window_id == row.window_id]))
        for row in windows.itertuples(index=False)
    ])
    selected, cohorts = [], {}
    for label, mask in (("courtyard", population.courtyard), ("higher_density", population.density_band.eq("higher"))):
        counts = population[mask].window_id.value_counts().sort_index().sort_values(ascending=False, kind="stable")
        layout = frame.set_index("window_id")
        for window_id, count in counts.items():
            row = layout.loc[window_id]
            cohort = groups.get_group(window_id)
            bounds = core_bounds(row)
            effective = box(*effective_bounds(bounds, cohort))
            distance = effective.distance(restricted)
            if distance <= HALO_CLEARANCE_M:
                continue
            restricted = restricted.union(effective)
            target_rows = cohort.loc[mask.loc[cohort.index]].copy()
            target_rows["spatial_cluster"] = window_id
            cohorts[window_id] = target_rows
            selected.append({
                "window_id": window_id, "target": label, "target_roofs": count, "sector": row.sector,
                "minimum_effective_gap_to_prior_sample_or_supplements_m": distance,
                **dict(zip(("xmin", "ymin", "xmax", "ymax"), bounds)),
            })
            if sum(item["target"] == label for item in selected) == 2:
                break
    result = pd.DataFrame(selected)
    result.to_csv(evidence / "iteration2_targeted_windows.csv", index=False)
    return result, cohorts


def settings(config):
    previous = json.loads(SELECTION.read_text())
    production = Settings(**previous["selected"])
    return production, replace(production, **config["holdout_reference"])


def compute_geometry(model, roofs, window, production, finer):
    frame = pd.DataFrame(roofs.drop(columns="geometry")).reset_index(drop=True)
    positions = model.building_index_by_id.loc[roofs.building_id].to_numpy()
    bounds = core_bounds(window)
    timing = []
    usable = pd.Series(True, index=frame.index)
    for variant, setup in (("production", production), ("finer_reference", finer)):
        run = model.block(positions, bounds, setup)
        assert frame.building_id.equals(run.frame.building_id)
        model_area = run.frame.roof_sample_area_m2 / frame.roof_area_m2
        start_conflict = run.frame.higher_start_cell_sample_fraction
        frame[f"{variant}_roof_sample_area_fraction"] = model_area
        frame[f"{variant}_higher_start_cell_sample_fraction"] = start_conflict
        usable &= ((model_area >= model.config["receiver_fallbacks"]["roof_sample_coverage_fraction"])
                   & (start_conflict < 0.5))
        for period in PERIODS:
            frame[f"{variant}_{period}_kwh_m2"] = run.frame[f"block_{period}_kwh_m2"]
        timing.append({"window_id": window.window_id, "variant": variant, **run.timing})
    frame["geometry_pair_usable"] = usable
    return frame, timing


def weighted_quantile(values, weights, probability):
    order = np.argsort(values, kind="stable")
    accumulated = np.cumsum(weights[order])
    return values[order[np.searchsorted(accumulated, accumulated[-1] * probability)]]


def comparison_with_scope(rows, usable, reference, candidate, config=None):
    pair = paired_metrics(usable, reference, candidate)
    pair["cohort_roofs"] = len(rows)
    pair["cohort_projected_area_m2"] = rows.roof_area_m2.sum()
    pair["paired_windows"] = usable.window_id.nunique()
    pair["paired_spatial_clusters"] = usable.spatial_cluster.nunique()
    if "design_weight" in usable:
        for name in PERIODS:
            period_rows = usable.dropna(subset=[f"{reference}_{name}_kwh_m2", f"{candidate}_{name}_kwh_m2"])
            if period_rows.empty:
                continue
            deltas = (period_rows[f"{candidate}_{name}_kwh_m2"] - period_rows[f"{reference}_{name}_kwh_m2"]).to_numpy()
            weights = period_rows.design_weight.to_numpy(dtype=float)
            projected_area = period_rows.roof_area_m2.to_numpy() * weights
            pair.loc[pair.period == name, [
                "design_estimated_frame_pair_count", "design_estimated_frame_pair_area_m2",
                "design_mean_delta_kwh_m2", "design_projected_area_mean_delta_kwh_m2",
                "design_median_delta_kwh_m2", "design_median_abs_delta_kwh_m2", "design_p90_abs_delta_kwh_m2",
            ]] = [
                weights.sum(), projected_area.sum(), np.average(deltas, weights=weights),
                np.average(deltas, weights=projected_area), weighted_quantile(deltas, weights, .5),
                weighted_quantile(abs(deltas), weights, .5), weighted_quantile(abs(deltas), weights, .9),
            ]
    if config is not None:
        pair = assess_gates(pair, config)
        pair = pair.rename(columns={"gate_pass": "thresholds_pass"})
        pair["minimum_pair_count_met"] = pair.pair_count >= config["minimum_holdout_subgroup_buildings"]
        pair["two_window_support"] = pair.paired_windows >= 2
        pair["gate_pass"] = pair.thresholds_pass & pair.minimum_pair_count_met & pair.two_window_support
    return pair


def geometry_metrics(frame, config, reference="finer_reference", candidate="production"):
    outputs = []
    for field in ("all", "sector", "window_id", *STRATA):
        groups = [("all", frame)] if field == "all" else frame.groupby(field, dropna=False, observed=True)
        for group, rows in groups:
            usable = rows[rows.geometry_pair_usable]
            pair = comparison_with_scope(rows, usable, reference, candidate, config)
            if field == "window_id":
                pair["gate_pass"] = pair.thresholds_pass & pair.minimum_pair_count_met
            if field in ("all", "sector", "building_class", "morphology"):
                cluster_field = "window_id" if field == "sector" else "spatial_cluster"
                subsets = usable[cluster_field].dropna().unique()
                if len(subsets) > 1:
                    sensitivity = pd.concat([
                        paired_metrics(usable[usable[cluster_field] != cluster], reference, candidate)
                        for cluster in subsets
                    ])
                    columns = ["median_abs_delta_kwh_m2", "p90_abs_delta_kwh_m2", "spearman",
                               "sunny_top_quintile_overlap"]
                    spans = sensitivity.groupby("period")[columns].agg(["min", "max"])
                    spans.columns = [f"omit_one_spatial_group_{name}_{stat}" for name, stat in spans.columns]
                    pair = pair.join(spans, on="period")
            outputs.append(pair.assign(group_kind=field, group=str(group)))
    return pd.concat(outputs, ignore_index=True)


def run_geometry(model, output, evidence):
    sample, windows, receipt = read_sample(output, evidence)
    supplements, cohorts = supplementary_sample(model.config, sample, windows, evidence)
    production, finer = settings(model.config)
    records, timings = [], []
    for window in windows.itertuples(index=False):
        roofs = sample[sample.window_id == window.window_id]
        frame, timing = compute_geometry(model, roofs, window, production, finer)
        records.append(frame)
        timings.extend(timing)
        print(json.dumps({"geometry_window": window.window_id, "pairs": int(frame.geometry_pair_usable.sum()),
                          "roofs": len(roofs), "reference_seconds": timing[-1]["seconds"]}), flush=True)
    combined = pd.concat(records, ignore_index=True)
    atomic_parquet(combined, output / "holdout_geometry.parquet")
    metrics = geometry_metrics(combined, model.config)
    metrics.assign(inference="probability_sample_frame_only").to_csv(
        evidence / "iteration2_geometry_metrics.csv", index=False,
    )
    coverage = pd.read_csv(evidence / "iteration2_sampling_coverage.csv").query("group_kind == 'all'").copy()
    coverage["sector"] = coverage.sector.astype(str)
    sector_metrics = metrics[metrics.group_kind == "sector"].merge(
        coverage.drop(columns=["group_kind", "group"]), left_on="group", right_on="sector", validate="many_to_one",
    )
    sector_metrics.assign(inference="positive_probability_window_frame_only").to_csv(
        evidence / "iteration2_geometry_sector_period.csv", index=False,
    )
    targeted = []
    for window in supplements.itertuples(index=False):
        frame, timing = compute_geometry(model, cohorts[window.window_id], window, production, finer)
        targeted.append(frame.assign(target=window.target))
        timings.extend(timing)
    if targeted:
        targeted_frame = pd.concat(targeted, ignore_index=True)
        atomic_parquet(targeted_frame, output / "targeted_geometry.parquet")
        targeted_metrics = []
        for label, rows in targeted_frame.groupby("target"):
            pair = comparison_with_scope(rows, rows[rows.geometry_pair_usable], "finer_reference", "production",
                                         model.config)
            targeted_metrics.append(pair.assign(target=label, inference="purposive_diagnostics_only"))
        pd.concat(targeted_metrics).to_csv(evidence / "iteration2_targeted_geometry_metrics.csv", index=False)
    pd.DataFrame(timings).to_csv(output / "holdout_geometry_timings.csv", index=False)
    write_json(evidence / "iteration2_geometry_check.json", {
        "comparison": "production minus finer reference for the same building-only scene and weather",
        "window_support": "Sector and building-group gates require at least 30 pairs from two windows.",
        "spatial_uncertainty": "Omit each window for sectors and each connected halo cluster for pooled groups.",
        "rank_metrics": "Unweighted matched cohort using the original Spearman and ID-tiebroken sunny quintile.",
        "weight_scope": "Weighted paired deltas are Hájek estimates for the positive-probability frame only.",
        "geometry_quality": "Both surfaces resolve at least 99.5% of area and have less than 50% above-start-cell area.",
        "production": vars(production), "finer_reference": vars(finer),
        "sample_receipt": receipt["holdout_sha256"], "roofs": len(combined),
        "paired_roofs": int(combined.geometry_pair_usable.sum()),
        "paired_area_m2": combined.loc[combined.geometry_pair_usable, "roof_area_m2"].sum(),
        "result_sha256": sha256(output / "holdout_geometry.parquet"),
    })


def canopy_screen(model, roofs, positions, bounds):
    """Summarize local canopy taller than the central roof near winter solar azimuths."""
    grid = Grid.from_bounds(effective_bounds(bounds, roofs), 3, CANOPY_SCREEN_RANGE_M + 6)
    heights = read_gridded(model.canopy, grid, Resampling.nearest, "first")
    casters = model.local_obstacles(grid)
    building_margin = shapely.buffer(casters.geometry.to_numpy(), 3, quad_segs=2)
    mask = raster_surface(grid, building_margin, np.ones(len(casters))) > 0
    minimum = model.config["tree_extremes"]["minimum_gridded_canopy_m"]
    row, col = np.nonzero(~mask & (heights >= minimum) & (heights <= 45))
    crown_xy = np.column_stack((grid.left + (col + .5) * grid.cell, grid.top - (row + .5) * grid.cell))
    crown_points = shapely.points(crown_xy)
    crown_heights = heights[row, col]
    roof_xy = np.column_stack((model.x[positions], model.y[positions]))
    roof_bounds = roofs.bounds.to_numpy()
    roof_extent = np.hypot(*np.maximum(roof_xy - roof_bounds[:, :2], roof_bounds[:, 2:] - roof_xy).T)
    nearby = cKDTree(crown_xy).query_ball_point(roof_xy, CANOPY_SCREEN_RANGE_M + roof_extent)
    coverage, _ = canopy_coverage(model, positions, bounds, CANOPY_SCREEN_RANGE_M)
    details = []
    for geometry, roof_height, origin, candidates, complete in zip(
        roofs.geometry, roofs.height_m, roof_xy, nearby, coverage,
    ):
        group = "low_shade_control" if complete else "incomplete_local_raster"
        metric = dict(canopy_screen_distance_m=np.nan, canopy_screen_crown_above_roof_m=np.nan,
                      canopy_screen_true_azimuth_deg=np.nan, canopy_screen_elevation_proxy_deg=np.nan)
        if pd.isna(roof_height):
            group = "unknown_receiver_height"
        elif candidates and complete:
            selected = np.asarray(candidates)
            distance = shapely.distance(geometry, crown_points[selected])
            height_diff = crown_heights[selected] - roof_height
            dx, dy = (crown_xy[selected] - origin).T
            azimuth = (np.degrees(np.arctan2(dx, dy)) - model.north) % 360
            elevation = np.degrees(np.arctan2(height_diff, np.maximum(distance, 1.5)))
            tall = (distance <= CANOPY_SCREEN_RANGE_M) & (height_diff >= 1)
            sunward = tall & (azimuth >= 110) & (azimuth <= 250)
            close = sunward & (distance <= 20)
            options = (("taller_sunward_20m", close), ("taller_sunward_20_to_50m", sunward),
                       ("taller_off_winter_course", tall))
            for label, possible in options:
                if possible.any():
                    best = np.argmax(np.where(possible, elevation, -np.inf))
                    group = label
                    metric = dict(canopy_screen_distance_m=distance[best],
                                  canopy_screen_crown_above_roof_m=height_diff[best],
                                  canopy_screen_true_azimuth_deg=azimuth[best],
                                  canopy_screen_elevation_proxy_deg=elevation[best])
                    break
        details.append({"canopy_risk": group, **metric})
    return pd.DataFrame(details)


def run_canopy_window(model, sample, window, production, height_cases):
    bounds = core_bounds(window)
    roofs = sample[sample.window_id == window.window_id].reset_index(drop=True)
    positions = model.building_index_by_id.loc[roofs.building_id].to_numpy()
    screen = canopy_screen(model, roofs, positions, bounds)
    support, valid_fraction = canopy_coverage(model, positions, bounds, production.buffer_m)
    columns = {"canopy_receiver_full_support": support}
    timing = []
    for name in height_cases:
        setup = replace(production, height_scenario=name)
        bare = model.block(positions, bounds, setup)
        opaque = model.block(positions, bounds, setup, tree_mode="observed")
        assert bare.frame.building_id.equals(roofs.building_id) and opaque.frame.building_id.equals(roofs.building_id)
        coverage_threshold = model.config["receiver_fallbacks"]["roof_sample_coverage_fraction"]
        for label, run in (("bare", bare), ("opaque", opaque)):
            columns[f"{name}_{label}_usable_geometry"] = (
                (run.frame.roof_sample_area_m2 / roofs.roof_area_m2 >= coverage_threshold)
                & (run.frame.higher_start_cell_sample_fraction < 0.5)
            )
        columns.update(case_columns(bare.frame[BLOCK_MONTHLY].to_numpy(), opaque.frame[BLOCK_MONTHLY].to_numpy(),
                                    support, model.config, name, months=True))
        timing.append({
            "window_id": window.window_id, "height_case": name, "bare_seconds": bare.timing["seconds"],
            "opaque_seconds": opaque.timing["seconds"], "canopy_native_grid_valid_fraction": valid_fraction,
            "canopy_full_support_roofs": int(support.sum()),
        })
    return pd.concat([pd.DataFrame(roofs.drop(columns="geometry")), screen, pd.DataFrame(columns)], axis=1), timing


def canopy_metrics(frame, height_cases):
    comparisons = [("central_bare", "central_seasonal"), ("central_bare", "central_opaque")]
    for case in height_cases[1:]:
        comparisons.extend((reference, f"{case}_{tree}") for reference, tree in (
            ("central_bare", "bare"), ("central_bare", "seasonal"), ("central_bare", "opaque"),
            ("central_seasonal", "seasonal"),
        ))
    outputs, interactions = [], []
    for field in ("all", "canopy_risk", "sector", "window_id", "roof_size", "height_source", "estimate_model"):
        groups = [("all", frame)] if field == "all" else frame.groupby(field, observed=True)
        for group, rows in groups:
            for reference, candidate in comparisons:
                # Fix the eligible cohort across the two leaf and building-only comparisons for each height case.
                case = candidate.rsplit("_", 1)[0]
                mask = rows.canopy_receiver_full_support & rows.central_bare_usable_geometry
                mask &= (rows.central_opaque_usable_geometry & rows[f"{case}_bare_usable_geometry"]
                         & rows[f"{case}_opaque_usable_geometry"])
                common = rows[mask]
                metric = comparison_with_scope(rows, common, reference, candidate)
                outputs.append(metric.assign(group_kind=field, group=str(group)))
                if field in ("all", "canopy_risk", "sector") and reference == "central_seasonal":
                    for period in PERIODS:
                        suffix = f"_{period}_kwh_m2"
                        delta = ((common[candidate + suffix] - common[f"{case}_bare" + suffix])
                                 - (common["central_seasonal" + suffix] - common["central_bare" + suffix]))
                        interactions.append({
                            "group_kind": field, "group": str(group), "period": period, "height_case": case,
                            "pair_count": len(common), "projected_area_m2": common.roof_area_m2.sum(),
                            "measured_windows": common.window_id.nunique(),
                            "median_interaction_kwh_m2": delta.median(),
                            "p10_interaction_kwh_m2": delta.quantile(.10),
                            "p90_interaction_kwh_m2": delta.quantile(.90),
                            "p90_absolute_interaction_kwh_m2": delta.abs().quantile(.90),
                        })
    return pd.concat(outputs, ignore_index=True), pd.DataFrame(interactions)


def canopy_robustness(frame, height_cases, config):
    quality_columns = [f"{case}_{leaf}_usable_geometry" for case, leaf in product(height_cases, ("bare", "opaque"))]
    match = (frame[quality_columns].all(axis=1) & frame.canopy_receiver_full_support & frame.estimate_model.eq("block"))
    outcomes = []
    for period in PERIODS:
        columns = [f"{case}_{leaf}_{period}_kwh_m2" for case, leaf in product(
            height_cases, ("bare", "seasonal", "opaque"),
        )]
        frame[f"scenario_min_{period}_kwh_m2"] = frame[columns].min(axis=1, skipna=False)
        frame[f"scenario_max_{period}_kwh_m2"] = frame[columns].max(axis=1, skipna=False)
        flag = f"sunny_quintile_robust_within_sector_{period}"
        frame[flag] = pd.Series(pd.NA, index=frame.index, dtype="boolean")
        for sector, rows in [("all", frame), *frame.groupby("sector", observed=True)]:
            comparable = rows[match.loc[rows.index]]
            rankable = (len(comparable) >= config["minimum_holdout_subgroup_buildings"]
                        and comparable.window_id.nunique() >= 2
                        and comparable[columns].round(6).nunique().min() > 1)
            robust = comparable.iloc[0:0]
            if rankable:
                ranks = comparable[columns].round(6).rank(ascending=False, method="max")
                robust = comparable[ranks.le(math.ceil(len(comparable) / 5)).all(axis=1)]
                if sector != "all":
                    frame.loc[comparable.index, flag] = False
                    frame.loc[robust.index, flag] = True
            outcomes.append({
                "sector": sector, "period": period, "cohort_roofs_with_v1_supported_block": rows.estimate_model.eq("block").sum(),
                "matched_cohort_roofs_with_all_scenarios": len(comparable), "rank_eligible": rankable,
                "matched_eligible_windows": comparable.window_id.nunique(),
                "matched_eligible_projected_area_m2": comparable.roof_area_m2.sum(),
                "robust_sunny_quintile_roofs": len(robust) if rankable else np.nan,
                "robust_sunny_quintile_projected_area_m2": robust.roof_area_m2.sum() if rankable else np.nan,
            })
    return pd.DataFrame(outcomes)


def run_canopy(model, output, evidence):
    sample, windows, receipt = read_sample(output, evidence)
    production, _ = settings(model.config)
    selection = json.loads(SELECTION.read_text())
    height_cases = ["central", "low", "high", *selection["city_height_stress_scenarios"]]
    records, timings = [], []
    for window in windows.itertuples(index=False):
        frame, timing = run_canopy_window(model, sample, window, production, height_cases)
        records.append(frame)
        timings.extend(timing)
        print(json.dumps({"canopy_window": window.window_id, "roofs": len(frame),
                          "canopy_support": int(frame.canopy_receiver_full_support.sum())}), flush=True)
    frame = pd.concat(records, ignore_index=True)
    robust = canopy_robustness(frame, height_cases, model.config)
    atomic_parquet(frame, output / "holdout_canopy.parquet")
    metrics, interactions = canopy_metrics(frame, height_cases)
    metrics.to_csv(evidence / "iteration2_holdout_canopy_metrics.csv", index=False)
    interactions.to_csv(evidence / "iteration2_holdout_canopy_height_interaction.csv", index=False)
    robust.to_csv(evidence / "iteration2_holdout_canopy_robust_sunny.csv", index=False)
    pd.DataFrame(timings).to_csv(output / "holdout_canopy_timings.csv", index=False)
    with rasterio.open(CANOPY) as source:
        imagery_dates = source.tags()["SOURCE_IMAGERY_DATES"].split("; ")
    write_json(evidence / "iteration2_holdout_canopy_check.json", {
        "data_year": 2019, "imagery_dates": imagery_dates, "source": str(CANOPY),
        "opaque_fractions_by_calendar_month": model.config["tree_extremes"]["seasonal_assumed_opaque_fractions"],
        "height_cases": height_cases, "production_settings": vars(production),
        "tree_risk_screen": (
            "Observed canopy centres at least 1 m above the central roof and 3 m beyond mapped building outlines. "
            "Distance measured to footprint, direction measured from roof representative point. "
            "Southward classes use 110–250 degrees true and 20 or 50 m. Controls lack taller local cells within 50 m."
        ),
        "canopy_support": "Requires raster validity through the 500 m production ray range of the whole roof.",
        "robust_quintile": (
            "Existing block-supported roofs with geometric and raster support in all 18 scenes. "
            "Energetic rank must be in the top fifth in every scene after ties receive worst tied rank."
        ),
        "interaction_definition": "(stress seasonal minus stress bare) minus (central seasonal minus central bare)",
        "matched_pair_weight_scope": "Inverse-probability weighted estimates apply to the sampled window frame.",
        "sample_receipt": receipt["holdout_sha256"], "roof_count": len(frame),
        "canopy_full_support_roofs": int(frame.canopy_receiver_full_support.sum()),
        "canopy_full_support_projected_area_m2": frame.loc[frame.canopy_receiver_full_support, "roof_area_m2"].sum(),
        "result_sha256": sha256(output / "holdout_canopy.parquet"),
    })


def run_canopy_transfer(model, output, evidence):
    sample, windows, receipt = read_sample(output, evidence)
    canopy = pd.read_parquet(output / "holdout_canopy.parquet").set_index("building_id", drop=False)
    geometry = pd.read_parquet(output / "holdout_geometry.parquet").set_index("building_id")
    production, finer = settings(model.config)
    frames = []
    comparison_leaf_cases = ("opaque", "seasonal")
    for window in windows.itertuples(index=False):
        roofs = sample[sample.window_id.eq(window.window_id)].reset_index(drop=True)
        positions = model.building_index_by_id.loc[roofs.building_id].to_numpy()
        bounds = core_bounds(window)
        supported, valid_fraction = canopy_coverage(model, positions, bounds, finer.buffer_m)
        bare = model.block(positions, bounds, finer)
        opaque = model.block(positions, bounds, finer, tree_mode="observed")
        assert bare.frame.building_id.equals(roofs.building_id) and opaque.frame.building_id.equals(roofs.building_id)
        columns = case_columns(bare.frame[BLOCK_MONTHLY].to_numpy(), opaque.frame[BLOCK_MONTHLY].to_numpy(),
                               supported, model.config, "finer", months=False)
        comparison_geometry = geometry.loc[roofs.building_id]
        for period in PERIODS:
            assert np.allclose(columns[f"finer_bare_{period}_kwh_m2"],
                               comparison_geometry[f"finer_reference_{period}_kwh_m2"], rtol=0, atol=1e-7)
        frame = canopy.loc[roofs.building_id, [
            *roofs.columns.drop("geometry"), "canopy_receiver_full_support", "central_bare_usable_geometry",
            "central_opaque_usable_geometry",
            *(f"central_{leaf}_{period}_kwh_m2" for leaf, period in product(comparison_leaf_cases, PERIODS)),
        ]].reset_index(drop=True)
        frame["reference_canopy_full_support"] = supported
        frame["reference_canopy_native_grid_valid_fraction"] = valid_fraction
        frame["reference_opaque_roof_sample_area_fraction"] = opaque.frame.roof_sample_area_m2 / roofs.roof_area_m2
        frame["reference_opaque_above_start_cell_fraction"] = opaque.frame.higher_start_cell_sample_fraction
        frame["geometry_pair_usable"] = (
            frame.canopy_receiver_full_support & supported & frame.central_bare_usable_geometry
            & frame.central_opaque_usable_geometry & comparison_geometry.geometry_pair_usable.to_numpy()
            & frame.reference_opaque_roof_sample_area_fraction.ge(
                model.config["receiver_fallbacks"]["roof_sample_coverage_fraction"]
            ) & frame.reference_opaque_above_start_cell_fraction.lt(0.5)
        )
        frames.append(pd.concat([frame, pd.DataFrame(columns)], axis=1))
        print(json.dumps({"canopy_transfer_window": window.window_id, "geometrically_usable_roofs":
                          int(frame.geometry_pair_usable.sum()), "reference_canopy_support": int(supported.sum())}),
              flush=True)
    combined = pd.concat(frames, ignore_index=True)
    path = output / "holdout_canopy_transfer.parquet"
    atomic_parquet(combined, path)
    metrics = pd.concat([
        geometry_metrics(combined, model.config, f"finer_{leaf}", f"central_{leaf}").assign(leaf_case=leaf)
        for leaf in comparison_leaf_cases
    ], ignore_index=True)
    metrics.assign(inference="positive_probability_window_frame_only").to_csv(
        evidence / "iteration2_canopy_geometry_metrics.csv", index=False,
    )
    coverage = pd.read_csv(evidence / "iteration2_sampling_coverage.csv").query("group_kind == 'all'").copy()
    coverage["sector"] = coverage.sector.astype(str)
    metrics[metrics.group_kind == "sector"].merge(
        coverage.drop(columns=["group_kind", "group"]), left_on="group", right_on="sector", validate="many_to_one",
    ).assign(inference="positive_probability_window_frame_only").to_csv(
        evidence / "iteration2_canopy_sector_period.csv", index=False,
    )
    write_json(evidence / "iteration2_canopy_geometry_check.json", {
        "comparison": "Production minus finer reference with full native canopy support in both cast radii.",
        "matching": "Same weather, fixed inventory and central building heights. Seasonal blends corresponding months.",
        "eligible": "99.5% geometric area, less than 50% above-start-cell area in both scenes and leaf cases.",
        "production": vars(production), "finer_reference": vars(finer), "sample_receipt": receipt["holdout_sha256"],
        "paired_roofs": int(combined.geometry_pair_usable.sum()),
        "paired_projected_area_m2": combined.loc[combined.geometry_pair_usable, "roof_area_m2"].sum(),
        "result_sha256": sha256(path),
    })


def pitched_sample(model, roofs, production):
    options = model.config["ambiguous_roof_scenarios"]
    variants = list(product(options["ridge_orientations"], options["pitches_deg"]))
    eligible = np.select(
        [roofs.roof_shape.eq("gabled").fillna(False) & ~roofs.facet_eligible,
         roofs.building_class.eq("residential_lowrise") & roofs.roof_shape.isna(),
         roofs.building_class.eq("unknown") & roofs.morphology.eq("small_low_rise") & roofs.roof_shape.isna()],
        ["incomplete_mapped_gable", "mapped_lowrise_unmapped_shape", "unknown_use_small_lowrise"], default="",
    )
    candidates = pd.DataFrame(roofs.drop(columns="geometry")).assign(roof_input_group=eligible)
    candidates = candidates[candidates.roof_input_group.ne("")].copy()
    candidates["height_band"] = np.select(
        [candidates.height_m.le(12), candidates.height_m.ge(model.config["tower_height_m"])],
        ["low_rise", "tower"], default="mid_rise",
    )
    candidates["sample_order"] = candidates.building_id.map(lambda value: hashlib.sha256(value.encode()).hexdigest())
    tested, strata = [], []
    fields = ["window_id", "roof_input_group", "height_band", "density_band"]
    limit = options["per_density_height_zone_stratum"]
    for key, cohort in candidates.groupby(fields, observed=True):
        accepted, attempted, reasons = 0, 0, {}
        for target in cohort.sort_values("sample_order").itertuples(index=False):
            building = model.buildings.iloc[model.building_index_by_id[target.building_id]]
            attempted += 1
            results = []
            for orientation, pitch in variants:
                faces, status = model.model_facets(building, production, variant=(orientation, pitch))
                if not faces:
                    reasons[status] = reasons.get(status, 0) + 1
                    break
                combined = combine_facets(faces)
                fraction = combined["facet_projected_area_m2"] / target.roof_area_m2
                if fraction < model.config["receiver_fallbacks"]["roof_sample_coverage_fraction"]:
                    reason = "insufficient_resolved_roof_area"
                    reasons[reason] = reasons.get(reason, 0) + 1
                    break
                results.append({
                    **{field: getattr(target, field) for field in fields},
                    "sector": target.sector, "building_id": target.building_id, "roof_size": target.roof_size,
                    "height_source": target.height_source, "roof_area_m2": target.roof_area_m2,
                    "peak_height_m": target.height_m, "ridge_orientation": orientation, "pitch_deg": pitch,
                    "facet_coverage_fraction": fraction, **combined,
                })
            if len(results) == len(variants):
                tested.extend(results)
                accepted += 1
            if accepted == limit:
                break
        strata.append({
            **dict(zip(fields, key)), "sector": cohort.sector.iloc[0], "candidate_roofs": len(cohort),
            "candidate_projected_area_m2": cohort.roof_area_m2.sum(), "attempted_roofs": attempted,
            "all_four_scenarios_fit_roofs": accepted, "rejected_reason_counts": json.dumps(reasons, sort_keys=True),
        })
    return pd.DataFrame(tested), pd.DataFrame(strata)


def run_pitched(model, output, evidence):
    sample, _, receipt = read_sample(output, evidence)
    production, _ = settings(model.config)
    scenarios, strata = pitched_sample(model, sample, production)
    if scenarios.empty:
        raise ValueError("No dimensionally compatible pitched sensitivity surfaces")
    atomic_parquet(scenarios, output / "holdout_pitched_scenarios.parquet")
    strata.to_csv(evidence / "iteration2_pitched_sampling.csv", index=False)
    metrics = [
        paired_metrics(scenarios, "matched_flat", "facet", groups=("ridge_orientation", "pitch_deg")).assign(
            group_kind="all", group="all"
        ),
    ]
    for field in ("sector", "roof_input_group", "roof_size", "height_band", "density_band"):
        for group, rows in scenarios.groupby(field, observed=True):
            metrics.append(paired_metrics(rows, "matched_flat", "facet", groups=("ridge_orientation", "pitch_deg"))
                           .assign(group_kind=field, group=str(group)))
    pd.concat(metrics, ignore_index=True).to_csv(evidence / "iteration2_pitched_pair_metrics.csv", index=False)
    bounds = []
    for period in PERIODS:
        slope = scenarios[f"facet_{period}_kwh_m2"]
        flat = scenarios[f"matched_flat_{period}_kwh_m2"]
        incident = slope * scenarios.facet_area_m2 - flat * scenarios.facet_projected_area_m2
        values = scenarios.assign(candidate=slope, signed_delta=slope - flat, incident_delta=incident)
        ranges = values.groupby(["building_id", "window_id", "sector", "roof_input_group"]).agg(
            roof_area_m2=("roof_area_m2", "first"), minimum_coverage_fraction=("facet_coverage_fraction", "min"),
            slope_min_kwh_m2=("candidate", "min"), slope_max_kwh_m2=("candidate", "max"),
            delta_min_kwh_m2=("signed_delta", "min"), delta_max_kwh_m2=("signed_delta", "max"),
            incident_delta_min_kwh=("incident_delta", "min"), incident_delta_max_kwh=("incident_delta", "max"),
        ).reset_index()
        bounds.append(ranges.assign(period=period))
    by_roof = pd.concat(bounds, ignore_index=True)
    by_roof.to_csv(evidence / "iteration2_pitched_bounds.csv", index=False)
    annual = by_roof[by_roof.period == "annual"]
    write_json(evidence / "iteration2_pitched_check.json", {
        "scope": (
            "Stratified plausibility experiment, sorted by hashed building ID within window, geometry group, height "
            "and density. Keep only roofs fitting every height-constrained pitch and both ridge directions."
        ),
        "scope_for_unknown_use": "Less than 150 m² and at most 12 m central height, with unmapped shape.",
        "surfaces": "Incidence normalized by sloped area and flat area respectively. Incident totals use each own area.",
        "confidence": "Scenario bounds for dimensionally compatible buildings using assumed shapes.",
        "geometric_coverage_threshold": model.config["receiver_fallbacks"]["roof_sample_coverage_fraction"],
        "roof_count": len(annual), "projected_area_m2": annual.roof_area_m2.sum(),
        "windows": annual.window_id.nunique(), "minimum_resolved_parent_coverage": annual.minimum_coverage_fraction.min(),
        "windows_capacity_per_run": model.config["ambiguous_roof_scenarios"]["per_density_height_zone_stratum"],
        "sample_receipt": receipt["holdout_sha256"], "result_sha256": sha256(output / "holdout_pitched_scenarios.parquet"),
    })
    print(json.dumps({"pitched_roofs": len(annual), "projected_area_m2": annual.roof_area_m2.sum(),
                      "windows": annual.window_id.nunique()}), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=["sample", "geometry", "canopy", "canopy-transfer", "pitched", "experiments"])
    parser.add_argument("--output", type=Path, default=Path("outputs/iteration2"))
    parser.add_argument("--evidence", type=Path, default=Path("outputs/experiments"))
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    args.evidence.mkdir(parents=True, exist_ok=True)
    config = json.loads(CONFIG.read_text())
    if args.phase == "sample":
        freeze_design(config, args.output, args.evidence)
    else:
        set_num_threads(min(args.threads, numba_config.NUMBA_NUM_THREADS))
        model = Model(INVENTORY / "buildings.parquet", INVENTORY / "obstacles.parquet", WEATHER, config,
                      canopy=[CANOPY])
        for label, run in (("geometry", run_geometry), ("canopy", run_canopy),
                           ("canopy-transfer", run_canopy_transfer), ("pitched", run_pitched)):
            if args.phase in (label, "experiments"):
                run(model, args.output, args.evidence)


if __name__ == "__main__":
    main()
