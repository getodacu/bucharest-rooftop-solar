"""Controlled same-building comparisons and model acceptance evidence."""

from dataclasses import asdict, replace
import hashlib
import json
import math

import geopandas as gpd
import numpy as np
import pandas as pd
from rasterio.warp import Resampling
from scipy.ndimage import distance_transform_edt
import shapely
from shapely.geometry import box

from solar_energy import PERIODS
from solar_geometry import Grid, raster_surface, vector_horizon
from solar_model import numeric, period_columns, read_gridded, zone_bounds


def decorated(model, indices, result):
    buildings = model.buildings.iloc[indices].reset_index(drop=True)
    columns = ["sector", "building_class", "roof_shape", "facet_eligible", "height_m", "height_source",
               "roof_area_m2"]
    frame = pd.concat([buildings[columns], result], axis=1)
    frame["density_band"] = pd.cut(
        frame["density_150m"],
        [-np.inf, *model.config["density_bands_footprint_fraction"], np.inf],
        labels=["lower", "medium", "higher"],
    )
    frame["height_band"] = np.where(
        frame["height_m"] >= model.config["tower_height_m"], "tower",
        np.where(frame["height_m"] <= 12, "low-rise", "mid-rise"),
    )
    frame["large_commercial_or_industrial"] = (
        frame["building_class"].isin(["commercial", "industrial"])
        & (frame["roof_area_m2"] >= model.config["large_commercial_industrial_m2"])
    )
    parts, parents = shapely.get_parts(buildings.geometry.to_numpy(), return_index=True)
    frame["courtyard"] = np.bincount(
        parents, weights=shapely.get_num_interior_rings(parts), minlength=len(buildings)
    ) > 0
    frame["roof_shape_band"] = frame["roof_shape"].fillna("unmapped")
    return frame


def sunny(frame, column):
    count = math.ceil(len(frame) / 5)
    return set(frame.sort_values([column, "building_id"], ascending=[False, True]).head(count)["building_id"])


def paired_metrics(data, reference, candidate, area="roof_area_m2", groups=()):
    outcomes = []
    data = data.copy()
    labels = (
        data.groupby(list(groups), dropna=False, observed=True) if groups else [((), data)]
    )
    for group, rows in labels:
        if len(groups) == 1 and not isinstance(group, tuple):
            group = (group,)
        for name in PERIODS:
            left, right = f"{reference}_{name}_kwh_m2", f"{candidate}_{name}_kwh_m2"
            usable = rows.dropna(subset=[left, right])
            n = len(usable)
            delta = usable[right] - usable[left]
            pct = delta[usable[left] >= 1] / usable.loc[usable[left] >= 1, left] * 100
            varied = n > 2 and min(usable[left].nunique(), usable[right].nunique()) > 1
            rank = usable[[left, right]].rank().corr().iloc[0, 1] if varied else np.nan
            top = (len(sunny(usable, left) & sunny(usable, right)) / math.ceil(n / 5)
                   if varied else np.nan)
            outcomes.append({
                **dict(zip(groups, group)), "reference": reference, "candidate": candidate,
                "period": name, "pair_count": n, "paired_projected_area_m2": usable[area].sum(),
                "reference_mean_kwh_m2": usable[left].mean(), "candidate_mean_kwh_m2": usable[right].mean(),
                "mean_delta_kwh_m2": delta.mean(), "median_delta_kwh_m2": delta.median(),
                "p10_delta_kwh_m2": delta.quantile(0.10), "p90_delta_kwh_m2": delta.quantile(0.90),
                "median_abs_delta_kwh_m2": delta.abs().median(), "p90_abs_delta_kwh_m2": delta.abs().quantile(0.90),
                "median_delta_percent": pct.median(), "p90_abs_delta_percent": pct.abs().quantile(0.90),
                "spearman": rank, "sunny_top_quintile_overlap": top,
            })
    return pd.DataFrame(outcomes)


def same_cohort(reference, new, name):
    if not reference["building_id"].equals(new["building_id"]):
        raise ValueError("Controlled comparisons require identical cohorts in the same order")
    values = {
        key.replace("block_", f"{name}_", 1): new[key].to_numpy()
        for key in new if key.startswith("block_")
    }
    return pd.concat([reference, pd.DataFrame(values, index=reference.index)], axis=1)


def assess_gates(frame, config):
    gates = config["holdout_gates"]
    annual = frame["period"] == "annual"
    reasons = pd.DataFrame({
        "median": frame["median_abs_delta_kwh_m2"] > np.where(
            annual, gates["median_absolute_annual_kwh_m2"], gates["median_absolute_season_kwh_m2"]),
        "p90": frame["p90_abs_delta_kwh_m2"] > np.where(
            annual, gates["p90_absolute_annual_kwh_m2"], gates["p90_absolute_season_kwh_m2"]),
        "spearman": frame["spearman"] < gates["minimum_spearman"],
        "top_quintile": frame["sunny_top_quintile_overlap"] < gates["minimum_sunny_top_quintile_overlap"],
        "rank_unassessable": frame["spearman"].isna() | frame["sunny_top_quintile_overlap"].isna(),
        "insufficient_pairs": frame["pair_count"] < 3,
    })
    return frame.assign(
        gate_pass=~reasons.any(axis=1),
        failed_gates=reasons.apply(lambda row: ",".join(reasons.columns[row.to_numpy()]), axis=1),
    )


def vegetation_adjacency(model, bounds, indices, kind):
    reach = model.config["vegetated_selection"]["adjacency_distance_m"]
    grid = Grid.from_bounds(bounds, 3, reach + 9)
    if kind == "observed":
        measurement = read_gridded(model.canopy, grid, Resampling.max, "max")
        if measurement is None:
            return np.full(len(indices), np.inf), 0.0, 0.0
        support = np.isfinite(measurement)
        veg = support & (measurement >= model.config["tree_extremes"]["minimum_gridded_canopy_m"]) & (measurement <= 45)
    else:
        veg = model.vegetation(grid, "mapped") > 0
        support = np.zeros(grid.shape, dtype=bool)
    local = model.local_obstacles(grid)
    footprint = raster_surface(grid, local.geometry.to_numpy(), np.ones(len(local))) > 0
    veg &= ~footprint
    distance = (distance_transform_edt(~veg) * grid.cell if veg.any()
                else np.full(grid.shape, np.inf))
    p = grid.pixels(np.column_stack((model.x[indices], model.y[indices]))).astype(int)
    # Use roof-edge proximity, not centroid distance, for large and narrow roofs.
    geoms = model.buildings.iloc[indices].geometry.to_numpy()
    roof_green = np.asarray(shapely.buffer(geoms, reach))
    row, col = np.where(veg)
    from shapely import STRtree
    canopy_points = shapely.points(grid.left + (col + 0.5) * grid.cell, grid.top - (row + 0.5) * grid.cell)
    distances = distance[p[:, 1], p[:, 0]]
    if len(canopy_points):
        nearby = STRtree(canopy_points).query(roof_green, predicate="intersects")
        distances[np.unique(nearby[0])] = np.minimum(distances[np.unique(nearby[0])], reach)
    margin = int((reach + 9) / grid.cell)
    core = np.s_[margin:-margin, margin:-margin]
    return distances, float(support[core].mean()), float(veg[core].mean())


def select_vegetated_zone(model):
    config, rows, distances = model.config["vegetated_selection"], [], {}
    kind = "observed" if model.canopy else "mapped"
    for name, center in model.config["vegetated_candidates_lon_lat"].items():
        bounds = zone_bounds(center, model.config["zone_size_m"])
        positions = model.indices(bounds)
        buildings = model.buildings.iloc[positions]
        proximity, support, green = vegetation_adjacency(model, bounds, positions, kind)
        distances[name] = proximity
        heights = numeric(buildings, "height_m")
        low = heights <= config["height_cutoff_m"]
        close = low & (proximity <= config["adjacency_distance_m"])
        rows.append({
            "zone": name, "canopy_selection_source": kind, "building_count": len(buildings),
            "median_height_m": np.nanmedian(heights), "lowrise_fraction": low.mean(),
            "lowrise_roofs_canopy_adjacent": int(close.sum()),
            "fraction_lowrise_canopy_adjacent": close.sum() / max(low.sum(), 1),
            "valid_observed_canopy_fraction": support, "ground_canopy_fraction": green,
            "footprint_coverage_fraction": (shapely.union_all(
                shapely.intersection(buildings.geometry.to_numpy(), box(*bounds))).area / box(*bounds).area),
        })
    candidates = pd.DataFrame(rows)
    eligible = candidates[(candidates["building_count"] >= config["minimum_roof_count"])
                          & (candidates["lowrise_fraction"] >= config["minimum_lowrise_fraction"])]
    if kind == "observed":
        eligible = eligible[eligible["valid_observed_canopy_fraction"] >= 0.90]
        if eligible.empty:
            original = model.canopy
            model.canopy = ()
            try:
                return select_vegetated_zone(model)
            finally:
                model.canopy = original
    if eligible.empty:
        raise ValueError("No candidate meets the predeclared low-rise pilot criteria")
    winner = eligible.sort_values(
        ["fraction_lowrise_canopy_adjacent", "lowrise_roofs_canopy_adjacent", "median_height_m"],
        ascending=[False, False, True],
    ).iloc[0]["zone"]
    candidates["selected"] = candidates["zone"] == winner
    return winner, candidates, distances[winner]


def choose_reference_points(run, inventory):
    table = inventory.set_index("building_id")
    result = []
    for height_group in ("low-rise", "mid-rise", "tower"):
        candidates = table[table["height_band"] == height_group].sort_index()
        candidates = candidates.iloc[np.linspace(0, max(len(candidates) - 1, 0), min(8, len(candidates))).astype(int)]
        ids = set(candidates.index)
        for idx, building_id in enumerate(run.frame["building_id"]):
            if building_id in ids:
                j = np.flatnonzero(run.sample_owner == idx)
                if len(j):
                    result.append(j[len(j) // 2])
    return result


def independent_rays(model, run, table, zone, settings):
    obstacles = run.obstacles
    polygons = obstacles.geometry.to_numpy()
    heights = numeric(obstacles, settings.height_field)
    index = shapely.STRtree(polygons)
    directions = np.arange(settings.azimuth_bins) * 360 / settings.azimuth_bins
    angles, by_roof, climate = [], [], []
    for sample_index in choose_reference_points(run, table):
        i = run.sample_owner[sample_index]
        building_id = run.frame["building_id"].iloc[i]
        xy, z = run.sample_xy[sample_index], run.sample_z[sample_index]
        point = shapely.Point(xy)
        containing = index.query(point, predicate="within")
        taller_containing = [int(j) for j in containing if np.isfinite(heights[j]) and heights[j] > z + 0.005]
        raster = np.rad2deg(np.arctan(run.sample_rays[sample_index]))
        reference = [
            vector_horizon(polygons, heights, xy, z, a + model.north, settings.buffer_m, index, details=True)
            for a in directions
        ]
        vector = np.array([row[0] for row in reference])
        for az, a, (b, caster, crossing) in zip(directions, raster, reference):
            angles.append({"zone": zone, "building_id": building_id, "sample_x": xy[0], "sample_y": xy[1],
                           "sample_z_m": z, "azimuth_true_deg": az, "raster_horizon_deg": a,
                           "vector_horizon_deg": b, "raster_minus_vector_deg": a - b,
                           "vector_caster_obstacle_id": obstacles["obstacle_id"].iloc[caster] if caster >= 0 else None,
                           "vector_caster_rise_m": heights[caster] - z if caster >= 0 else np.nan,
                           "vector_caster_distance_m": crossing,
                           "sample_in_taller_footprint_count": len(taller_containing),
                           "taller_covering_obstacle_ids": ",".join(
                               obstacles["obstacle_id"].iloc[taller_containing].astype(str)
                           )})
        bins = np.floor(model.weather.azimuth * len(directions) / (2 * np.pi) + 0.5).astype(int) % len(directions)
        for name, profile in (("raster", raster), ("vector", vector)):
            mask = np.rad2deg(model.weather.elevation) > profile[bins]
            # Reference uses explicit comparisons for every recorded daylight beam observation.
            month = np.bincount(model.weather.month, weights=mask * model.weather.beam / 1000 /
                                model.weather.n_years, minlength=12)
            month += model.weather.diffuse_month.reshape(-1, 12).mean(axis=0) * np.mean(
                np.cos(np.deg2rad(profile)) ** 2
            )
            if name == "raster":
                comparison = {"zone": zone, "building_id": building_id}
            comparison.update({f"{name}_{period}_kwh_m2": month[list(months)].sum()
                               for period, months in PERIODS.items()})
        by_roof.append(comparison)
        if not climate:
            n = model.weather.n_years
            beam, diffuse, reflection, _, _, _ = model.weather.evaluate(
                run.sample_rays[[sample_index]], np.ones(1), np.zeros(1, dtype=int), 1, separate_years=True
            )
            monthly = (beam + diffuse + reflection).reshape(n, 12)
            for y, month in enumerate(monthly):
                climate.append({
                    "zone": zone, "building_id": building_id, "year": model.weather.year_start + y,
                    **{f"m{m + 1:02d}_kwh_m2": value for m, value in enumerate(month)},
                    **{f"{name}_kwh_m2": month[list(slots)].sum()
                       for name, slots in PERIODS.items() if name != "djf"},
                    "djf_kwh_m2": (monthly[y - 1, 11] + month[:2].sum()) if y else np.nan,
                })
    return angles, by_roof, climate


def flatten_facets(rows):
    if not rows:
        return gpd.GeoDataFrame({"building_id": pd.Series(dtype=str), "geometry": []},
                                geometry="geometry", crs=3844)
    frame = gpd.GeoDataFrame(rows, geometry="geometry", crs=3844)
    values = {}
    for key in ("facet", "matched_flat", "unshaded_facet"):
        monthly = np.stack(frame.pop(f"{key}_monthly"))
        values.update(period_columns(monthly, key))
    return frame.assign(**values)


def combine_facets(rows, prefix="facet"):
    out = {}
    flat_area = sum(row["projected_area_m2"] for row in rows)
    slope_area = sum(row["facet_area_m2"] for row in rows)
    out["facet_projected_area_m2"] = flat_area
    out["facet_area_m2"] = slope_area
    for key, area_field, area in (("facet", "facet_area_m2", slope_area),
                                 ("matched_flat", "projected_area_m2", flat_area),
                                 ("unshaded_facet", "facet_area_m2", slope_area)):
        month = sum(row[f"{key}_monthly"] * row[area_field] for row in rows) / area
        out.update({column: value[0] for column, value in period_columns(month[None, :], key).items()})
    return out


def roof_scenarios(model, inventory, bounds, zone, settings):
    options = model.config["ambiguous_roof_scenarios"]
    class_eligible = (inventory["building_class"].eq("residential_lowrise") & inventory["roof_shape"].isna())
    mapped_ambiguous = inventory["roof_shape"].eq("gabled").fillna(False) & ~inventory["facet_eligible"]
    start = inventory[class_eligible | mapped_ambiguous].dropna(subset=["height_m", "density_band"]).copy()
    start["sample_order"] = start["building_id"].map(lambda value: hashlib.sha256(value.encode()).hexdigest())
    evaluated = []
    for _, cohort in start.sort_values("sample_order").groupby(
        ["height_band", "density_band"], observed=True
    ):
        selected = 0
        for building_id in cohort["building_id"]:
            building = model.buildings.iloc[model.building_index_by_id[building_id]]
            results = []
            for orientation in options["ridge_orientations"]:
                for pitch in options["pitches_deg"]:
                    rows, status = model.model_facets(building, settings, variant=(orientation, pitch))
                    if rows:
                        results.append({
                            "zone": zone, "building_id": building_id, "ridge_orientation": orientation,
                            "pitch_deg": pitch, "status": status, "roof_area_m2": building["roof_area_m2"],
                            "building_class": building["building_class"],
                            "height_source": building["height_source"],
                            **combine_facets(rows),
                        })
            if len(results) == len(options["ridge_orientations"]) * len(options["pitches_deg"]):
                evaluated.extend(results)
                selected += 1
            if selected >= options["per_density_height_zone_stratum"]:
                break
    return evaluated


def write_settings(path, settings, **extra):
    path.write_text(json.dumps({"selected": asdict(settings), **extra}, indent=2) + "\n")


def stratified_metrics(frame, reference, candidate, zone):
    subsets = [(("all", "all"), frame)]
    for field in ("building_class", "roof_shape_band", "density_band", "height_source", "height_band",
                  "large_commercial_or_industrial", "courtyard"):
        subsets.extend(((field, str(value)), rows) for value, rows in frame.groupby(field, observed=True))
    if len(frame) >= 5:
        rank_frame = frame.dropna(subset=["block_annual_kwh_m2"])
        bright = sunny(rank_frame, "block_annual_kwh_m2")
        rank_band = rank_frame["building_id"].isin(bright)
        subsets.extend([(("annual_block_rank_band", "sunny_top_quintile"), rank_frame[rank_band]),
                        (("annual_block_rank_band", "remaining"), rank_frame[~rank_band])])
    return [paired_metrics(rows, reference, candidate).assign(zone=zone, group_kind=kind, group=name)
            for (kind, name), rows in subsets]


def run_pilot(model, output):
    output.mkdir(parents=True, exist_ok=True)
    selected_zone, candidates, _ = select_vegetated_zone(model)
    candidates.to_csv(output / "vegetation_candidates.csv", index=False)
    centers = {**model.config["pilot_centers_lon_lat"],
               selected_zone: model.config["vegetated_candidates_lon_lat"][selected_zone]}
    variants = model.config["sensitivity"]
    overrides, per_building, pairs, timings, scenarios = {}, [], [], [], []
    ray_rows, ray_energy, climate, zones = [], [], [], []
    for name, center in centers.items():
        bounds = zone_bounds(center, model.config["zone_size_m"])
        positions = model.indices(bounds)
        zones.append({"zone": name, "role": "pilot", "receiver_count": len(positions), "geometry": box(*bounds)})
        reference = model.block(positions, bounds, keep_rays=True)
        timings.append({"zone": name, "variant": "block", **reference.timing})
        frame = decorated(model, positions, reference.frame)
        angles, energy, years = independent_rays(model, reference, frame, name, model.settings)
        ray_rows.extend(angles)
        ray_energy.extend(energy)
        climate.extend(years)
        pairs.extend(stratified_metrics(frame, "baseline", "block", name))
        for variant, settings in variants.items():
            candidate = model.block(positions, bounds, settings=model.with_settings(settings))
            frame = same_cohort(frame, candidate.frame, variant)
            timings.append({"zone": name, "variant": variant, **candidate.timing})
            variants_metrics = stratified_metrics(frame, "block", variant, name)
            pairs.extend(variants_metrics)
            if variant in ("spacing_fine", "azimuth_fine", "raster_fine", "buffer_long"):
                if not assess_gates(variants_metrics[0], model.config)["gate_pass"].all():
                    overrides.update(settings)
        if model.terrain:
            try:
                terrain = model.block(positions, bounds, use_terrain=True)
            except ValueError as exc:
                timings.append({"zone": name, "variant": "terrain", "failure": str(exc)})
            else:
                frame = same_cohort(frame, terrain.frame, "terrain")
                timings.append({"zone": name, "variant": "terrain", **terrain.timing})
                pairs.extend(stratified_metrics(frame, "block", "terrain", name))
        if name == selected_zone:
            canopy_source = candidates.loc[candidates["selected"], "canopy_selection_source"].iloc[0]
            dist, valid, green = vegetation_adjacency(model, bounds, positions, canopy_source)
            frame["canopy_distance_proxy_m"] = np.where(np.isfinite(dist), dist, np.nan)
            adjacent = frame[dist <= model.config["vegetated_selection"]["adjacency_distance_m"]]
            limit = model.config["ambiguous_roof_scenarios"]["dedicated_tree_sample_limit"]
            tested = adjacent.sort_values("building_id").assign(
                order=adjacent["building_id"].map(lambda value: hashlib.sha256(value.encode()).hexdigest())
            ).sort_values("order").head(limit)
            frame["tree_comparison"] = frame["building_id"].isin(tested["building_id"])
            if frame["tree_comparison"].any():
                tree = model.block(positions, bounds, tree_mode=canopy_source)
                frame = same_cohort(frame, tree.frame, "opaque_canopy")
                timings.append({"zone": name, "variant": "opaque_canopy", "canopy_source": canopy_source,
                                "canopy_grid_coverage_fraction": valid, "ground_canopy_fraction": green,
                                **tree.timing})
                frame["canopy_scenario_source"] = canopy_source
                fractions = np.asarray(model.config["tree_extremes"]["seasonal_assumed_opaque_fractions"])
                months = [f"m{i + 1:02d}" for i in range(12)]
                bare = frame[[f"block_{month}_kwh_m2" for month in months]].to_numpy()
                opaque = frame[[f"opaque_canopy_{month}_kwh_m2" for month in months]].to_numpy()
                additions = period_columns(bare + (opaque - bare) * fractions, "seasonal_canopy")
                frame = pd.concat([frame, pd.DataFrame(additions, index=frame.index)], axis=1)
                tree_records = frame[frame["tree_comparison"]]
                pairs.extend(stratified_metrics(tree_records, "block", "opaque_canopy", name))
                pairs.extend(stratified_metrics(tree_records, "block", "seasonal_canopy", name))
        scenarios.extend(roof_scenarios(model, frame, bounds, name, model.settings))
        per_building.append(frame.assign(zone=name))
        print(json.dumps({"event": "pilot_zone_complete", "zone": name, **reference.timing}), flush=True)
    selection = model.with_settings(overrides)
    merged = pd.concat(per_building, ignore_index=True)
    merged.to_parquet(output / "pilot_by_building.parquet", index=False)
    pairs = pd.concat(pairs, ignore_index=True)
    pairs.to_csv(output / "pilot_pair_metrics.csv", index=False)
    stress_variants = []
    material = model.config["receiver_fallbacks"]["p90_pilot_height_screen_imputed_annual_percent"]
    for variant, scenario in (("imputed_heterogeneous_a", "imputed_a"), ("imputed_heterogeneous_b", "imputed_b"),
                              ("globfp_bias_stress", "globfp_stress")):
        group = pairs[(pairs["candidate"] == variant) & (pairs["group_kind"] == "all")]
        if (group.loc[group["period"] == "annual", "p90_abs_delta_percent"].gt(material).any()
                or group["spearman"].lt(model.config["holdout_gates"]["minimum_spearman"]).any()):
            stress_variants.append(scenario)
    pd.DataFrame(timings).to_csv(output / "pilot_run_metrics.csv", index=False)
    pd.DataFrame(ray_rows).to_parquet(output / "independent_ray_angles.parquet", index=False)
    pd.DataFrame(ray_energy).to_csv(output / "independent_ray_energy.csv", index=False)
    pd.DataFrame(climate).to_csv(output / "pilot_reference_point_interannual.csv", index=False)
    frame = pd.DataFrame(scenarios)
    frame.to_parquet(output / "ambiguous_roof_scenarios.parquet", index=False)
    if len(frame):
        summary = paired_metrics(
            frame, "matched_flat", "facet", groups=("zone", "ridge_orientation", "pitch_deg")
        )
        summary.to_csv(output / "ambiguous_roof_pair_metrics.csv", index=False)
        bounds = frame.groupby(["zone", "building_id"])[[f"facet_{period}_kwh_m2" for period in PERIODS]].agg(
            ["min", "max"])
        bounds.columns = ["_".join(name) for name in bounds.columns]
        bounds.reset_index().to_csv(output / "ambiguous_roof_bounds.csv", index=False)
    gpd.GeoDataFrame(zones, geometry="geometry", crs=3844).to_parquet(output / "pilot_zones.parquet", index=False)
    write_settings(output / "production_settings.json", selection, selected_vegetated_zone=selected_zone,
                   numeric_refinements_triggered=overrides, holdout_tested=False,
                   grid_north_rotation_deg=model.north, city_height_stress_scenarios=stress_variants)
    print(json.dumps({"event": "pilot_complete", "selection": asdict(selection)}), flush=True)


def run_holdout(model, output):
    from solar_model import Settings
    selection = json.loads((output / "production_settings.json").read_text())
    settings = Settings(**selection["selected"])
    reference_settings = model.with_settings(model.config["holdout_reference"])
    assessments, records, timings, angles, energies, zones, height_records = [], [], [], [], [], [], []
    for zone, center in model.config["holdout_centers_lon_lat"].items():
        bounds = zone_bounds(center, model.config["zone_size_m"])
        positions = model.indices(bounds)
        primary = model.block(positions, bounds, settings, keep_rays=True)
        refined = model.block(positions, bounds, reference_settings)
        low = model.block(positions, bounds, replace(settings, height_scenario="low"))
        high = model.block(positions, bounds, replace(settings, height_scenario="high"))
        frame = decorated(model, positions, primary.frame)
        frame = same_cohort(frame, refined.frame, "refined")
        frame = same_cohort(frame, low.frame, "height_low")
        frame = same_cohort(frame, high.frame, "height_high")
        for variant, run in (("selected", primary), ("refined", refined), ("height_low", low), ("height_high", high)):
            timings.append({"zone": zone, "variant": variant, **run.timing})
        checks = list(stratified_metrics(frame, "refined", "block", zone))
        for variant, overrides in model.config["holdout_resolution_checks"].items():
            sensitivity = model.block(positions, bounds, replace(settings, **overrides))
            frame = same_cohort(frame, sensitivity.frame, variant)
            timings.append({"zone": zone, "variant": variant, **sensitivity.timing})
            checks.extend(stratified_metrics(frame, variant, "block", zone))
        assessments.append(assess_gates(pd.concat(checks, ignore_index=True), model.config))
        for variant in ("height_low", "height_high"):
            height_records.extend(stratified_metrics(frame, "block", variant, zone))
        by_ray, by_roof, _ = independent_rays(model, primary, frame, zone, settings)
        angles.extend(by_ray)
        energies.extend(by_roof)
        records.append(frame.assign(zone=zone))
        zones.append({"zone": zone, "role": "holdout", "receiver_count": len(positions), "geometry": box(*bounds)})
    frames = pd.concat(records, ignore_index=True)
    metric = pd.concat(assessments, ignore_index=True)
    frames.to_parquet(output / "holdout_by_building.parquet", index=False)
    metric.to_csv(output / "holdout_pair_metrics.csv", index=False)
    pd.concat(height_records, ignore_index=True).to_csv(output / "holdout_height_metrics.csv", index=False)
    pd.DataFrame(timings).to_csv(output / "holdout_run_metrics.csv", index=False)
    pd.DataFrame(angles).to_parquet(output / "holdout_independent_ray_angles.parquet", index=False)
    pd.DataFrame(energies).to_csv(output / "holdout_independent_ray_energy.csv", index=False)
    gpd.GeoDataFrame(zones, geometry="geometry", crs=3844).to_parquet(output / "holdout_zones.parquet", index=False)
    aggregate = metric[metric["group_kind"] == "all"]
    supported = []
    for (kind, name), rows in metric[metric["group_kind"].isin(
        ["density_band", "height_band", "building_class"]
    )].groupby(["group_kind", "group"]):
        if (rows["gate_pass"].all()
                and rows["pair_count"].min() >= model.config["minimum_holdout_subgroup_buildings"]):
            supported.append({"field": kind, "value": str(name), "minimum_holdout_pairs": int(
                rows["pair_count"].min()
            )})
    selection.update(
        holdout_tested=True, holdout_aggregate_pass=bool(aggregate["gate_pass"].all()),
        holdout_failures=aggregate.loc[~aggregate["gate_pass"],
                                       ["zone", "reference", "period", "failed_gates"]].to_dict("records"),
        holdout_supported_strata=supported,
        holdout_reference=asdict(reference_settings),
    )
    (output / "production_settings.json").write_text(json.dumps(selection, indent=2) + "\n")
    print(json.dumps({"event": "holdout_complete", **selection}), flush=True)


def run_terrain_sensitivity(model, output):
    if not model.terrain:
        raise ValueError("Supply a prepared ground raster with --terrain")
    pilots = gpd.read_parquet(output / "pilot_zones.parquet")
    base = pd.read_parquet(output / "pilot_by_building.parquet")
    results, comparisons, timings = [], [], []
    for _, pilot in pilots.iterrows():
        bounds = pilot.geometry.bounds
        indices = model.indices(bounds)
        flat = base[base["zone"] == pilot["zone"]].reset_index(drop=True)
        terrain = model.block(indices, bounds, use_terrain=True)
        combined = same_cohort(flat, terrain.frame, "terrain")
        timings.append({"zone": pilot["zone"], **terrain.timing})
        results.append(combined)
        comparisons.extend(stratified_metrics(combined, "block", "terrain", pilot["zone"]))
    pd.concat(results, ignore_index=True).to_parquet(output / "terrain_by_building.parquet", index=False)
    pd.concat(comparisons, ignore_index=True).to_csv(output / "terrain_pair_metrics.csv", index=False)
    pd.DataFrame(timings).to_csv(output / "terrain_run_metrics.csv", index=False)
