"""Resume city tiles, assemble the canonical output, and check real tile seams."""

from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import time

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from solar_energy import PERIODS
from solar_experiments import combine_facets, flatten_facets, paired_metrics, same_cohort
from solar_model import Settings, numeric, rss_gib
from solar_release import STAGED_NAME


def tag_support(frame):
    general = (frame["roof_shape"].isin(["gabled", "hipped", "skillion"])
               & (frame["roof_pitch_deg"].notna() | frame["roof_height_m"].notna())
               & (frame["roof_direction_deg"].notna()
                  | (frame["roof_shape"].isin(["gabled", "hipped"])
                     & frame["roof_orientation"].isin(["along", "across"]))))
    pyramidal = (frame["roof_shape"] == "pyramidal") & frame["roof_height_m"].notna()
    return (general | pyramidal).fillna(False)


def tag_facets(model, settings, output):
    full = model.buildings[tag_support(model.buildings)]
    supporting = model.obstacles[
        model.obstacles["obstacle_type"].eq("part") & tag_support(model.obstacles)
    ]
    parent_ids = set(model.buildings["building_id"])
    supporting = supporting[supporting["building_id"].isin(parent_ids)]
    by_id = model.buildings.set_index("building_id", drop=False)
    roofs, rows = {}, []
    statuses = []
    for _, building in full.iterrows():
        if building["facet_eligible"]:
            faces, status = model.model_facets(building, settings)
        else:
            faces, status = [], building["facet_support"]
        if faces:
            roofs.setdefault(building["building_id"], []).extend(faces)
        statuses.append({"building_id": building["building_id"], "scope": "whole_outline",
                         "obstacle_id": None, "status": status, "roof_shape": building["roof_shape"]})
    for _, part in supporting.iterrows():
        building_id = part["building_id"]
        if building_id in roofs and roofs[building_id][0]["obstacle_id"] is None:
            continue
        if part["facet_eligible"]:
            faces, status = model.model_facets(by_id.loc[building_id], settings, part=part)
        else:
            faces, status = [], part["facet_support"]
        if faces:
            roofs.setdefault(building_id, []).extend(faces)
        statuses.append({"building_id": building_id, "scope": "linked_part",
                         "obstacle_id": part["obstacle_id"], "status": status, "roof_shape": part["roof_shape"]})
    combined = []
    for building_id, faces in roofs.items():
        r = by_id.loc[building_id]
        face_union = shapely.union_all([row["geometry"] for row in faces])
        face_area = sum(row["projected_area_m2"] for row in faces)
        partition = abs(face_union.area - face_area) <= max(1e-4, 1e-7 * face_area)
        for row in faces:
            row["facet_id"] = f'{building_id}/{row["obstacle_id"] or "outline"}/{row["facet_index"]}'
            row["scope"] = "whole_outline" if row["obstacle_id"] is None else "linked_part"
            row["part_tag_comparison_only"] = row["scope"] == "linked_part"
        rows.extend(faces)
        if partition:
            combined.append({
                "building_id": building_id, "sector": r["sector"], "height_source": r["height_source"],
                "building_class": r["building_class"], "roof_shape": r["roof_shape"],
                "coverage_fraction": float(face_union.area / r["roof_area_m2"]),
                "has_continuous_whole_roof": faces[0]["obstacle_id"] is None,
                **combine_facets(faces),
            })
    faces = flatten_facets(rows)
    faces.to_parquet(output / "solar_facets.parquet", index=False)
    status_fields = ["building_id", "scope", "obstacle_id", "status", "roof_shape"]
    pd.DataFrame(statuses, columns=status_fields).to_csv(
        output / "experiments" / "tag_facet_candidate_checks.csv", index=False
    )
    building_columns = ["building_id", "sector", "height_source", "building_class", "roof_shape",
                        "coverage_fraction", "has_continuous_whole_roof", "facet_projected_area_m2",
                        "facet_area_m2"]
    estimates = pd.DataFrame(combined).sort_values("building_id") if combined else pd.DataFrame(columns=building_columns)
    estimates.to_parquet(output / "experiments" / "tag_facets_by_building.parquet", index=False)
    if not estimates.empty:
        summaries = []
        for grouping in ((), ("has_continuous_whole_roof",), ("sector",), ("building_class",)):
            summaries.append(paired_metrics(estimates, "matched_flat", "facet", "facet_projected_area_m2",
                                            groups=grouping))
        pd.concat(summaries, ignore_index=True).to_csv(
            output / "experiments" / "tag_facet_pair_metrics.csv", index=False
        )
    return estimates


def selected_buildings(model, indices, primary, height_scenarios, tag_roofs, tile, selection):
    inventory = model.buildings.iloc[indices].reset_index(drop=True)
    fields = [
        "building_id", "sector", "building_class", "geometry_status", "roof_area_m2", "height_m", "height_low_m",
        "height_high_m", "height_source", "roof_shape", "roof_height_m", "roof_pitch_deg",
        "roof_direction_deg", "roof_orientation", "facet_eligible", "osm_id", "overture_id", "geometry",
        "outline_overlap_count", "outline_overlap_max_iou",
    ]
    inventory = inventory[[column for column in fields if column in inventory]]
    block = primary.frame
    settings = model.config["receiver_fallbacks"]
    periods = [f"block_{p}_kwh_m2" for p in PERIODS]
    sensitivity = {}
    for variant, run in height_scenarios.items():
        if not run.frame["building_id"].equals(block["building_id"]):
            raise ValueError("Height-scenario cohort changed")
        for period, name in zip(PERIODS, periods):
            sensitivity[f"height_{variant}_{period}_kwh_m2"] = run.frame[name].to_numpy()
    result = pd.concat([
        inventory, block.drop(columns="building_id"), pd.DataFrame(sensitivity, index=inventory.index)
    ], axis=1)
    threshold = np.array([settings["height_span_annual_percent"], *[settings["height_span_season_percent"]] * 4])
    scene = np.stack([block[periods].to_numpy(), *[run.frame[periods].to_numpy()
                                                 for run in height_scenarios.values()]])
    envelope = np.max(scene, axis=0) - np.min(scene, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        percentage = np.where(scene[0] >= 1, envelope / scene[0] * 100, np.nan)
        frac = result["roof_sample_area_m2"] / result["roof_area_m2"]
    for i, period in enumerate(PERIODS):
        result[f"height_span_{period}_kwh_m2"] = envelope[:, i]
        result[f"height_span_{period}_percent"] = percentage[:, i]
    unstable = np.any(percentage > threshold, axis=1)
    block_usable = result["block_annual_kwh_m2"].notna() & (frac >= settings["roof_sample_coverage_fraction"])
    baseline_usable = result["baseline_annual_kwh_m2"].notna()
    passed = np.full(len(result), selection["holdout_aggregate_pass"], dtype=bool)
    if not passed.all():
        density = pd.cut(result["density_150m"],
                         [-np.inf, *model.config["density_bands_footprint_fraction"], np.inf],
                         labels=["lower", "medium", "higher"])
        height = np.where(result["height_m"] >= model.config["tower_height_m"], "tower",
                          np.where(result["height_m"] <= 12, "low-rise", "mid-rise"))
        classes = {"density_band": density.astype("string").fillna("").to_numpy(), "height_band": height,
                   "building_class": result["building_class"].fillna("").to_numpy()}
        for group in selection["holdout_supported_strata"]:
            passed |= classes[group["field"]] == group["value"]
    selected = np.select(
        [~baseline_usable, ~block_usable, unstable | ~passed], ["unavailable", "horizontal", "horizontal"],
        default="block",
    )
    reason = np.select(
        [~baseline_usable, ~block_usable, unstable, ~passed],
        ["no_usable_geometry", "shadow_geometry_or_height_inadequate", "height_scenario_span_exceeds_limit",
         "holdout_numeric_transfer_unresolved"],
        default="",
    )
    result["estimate_model"] = selected
    result["fallback_reason"] = pd.Series(reason, dtype="string").replace("", pd.NA)
    result["uncertainty_height"] = np.select(
        [unstable, result["height_source"].eq("imputed").fillna(False)],
        ["high_height_scenario_sensitivity", "imputed_receiver_height"],
        default="source_or_conversion_uncertainty",
    )
    confidence = pd.Series(np.where(passed, result["uncertainty_height"], "holdout_numeric_transfer_unresolved"),
                           dtype="string")
    overlap = result["outline_overlap_count"].fillna(0) > 0
    confidence.loc[overlap] += ";mapped_outline_overlap"
    result["geometry_confidence"] = confidence
    result["holdout_numeric_gate_met"] = passed
    result["vegetation_model"] = "building_only_canopy_omitted"
    result["terrain_model"] = "locally_level_ground"
    result["tile_id"] = tile
    result["weather_coverage"] = "PVGIS_SARAH3_2005_2023_166536_hours"
    result["roof_sample_area_fraction"] = frac
    result["facet_area_m2"] = np.nan
    result["tagged_facet_coverage_fraction"] = np.nan
    result["facet_scope"] = "no_reconstructable_tag_geometry"
    incident_area = np.where(baseline_usable, result["roof_area_m2"], np.nan)
    use_facet = np.zeros(len(result), dtype=bool)
    if not tag_roofs.empty:
        relevant = tag_roofs.set_index("building_id").reindex(result["building_id"])
        full = relevant["has_continuous_whole_roof"].fillna(False).to_numpy(dtype=bool)
        use_facet = (full & (relevant["coverage_fraction"].to_numpy() >= settings["roof_sample_coverage_fraction"])
                     & result["estimate_model"].eq("block").to_numpy())
        result["tagged_facet_coverage_fraction"] = relevant["coverage_fraction"].to_numpy()
        result["facet_scope"] = np.select(
            [full, relevant["coverage_fraction"].notna()], ["whole_roof", "linked_partial_facets"],
            default="no_reconstructable_tag_geometry",
        )
        result["facet_area_m2"] = relevant["facet_area_m2"].to_numpy()
        result.loc[use_facet, "estimate_model"] = "facet"
        incident_area[use_facet] = relevant["facet_area_m2"].to_numpy()[use_facet]
    result["estimated_roof_area_m2"] = incident_area
    result["numerical_resolution_class"] = "pilot_selected_block"
    calculated = {}
    all_periods = list(PERIODS) + [f"m{i:02d}" for i in range(1, 13)]
    for period in all_periods:
        horizontal = result[f"baseline_{period}_kwh_m2"].to_numpy()
        estimate = np.where(selected == "block", result[f"block_{period}_kwh_m2"], horizontal)
        unshaded = horizontal.copy()
        if use_facet.any():
            estimate[use_facet] = relevant[f"facet_{period}_kwh_m2"].to_numpy()[use_facet]
            unshaded[use_facet] = relevant[f"unshaded_facet_{period}_kwh_m2"].to_numpy()[use_facet]
        calculated[f"irradiation_{period}_kwh_m2"] = estimate
        if period in PERIODS:
            calculated[f"incident_{period}_kwh"] = estimate * incident_area
            calculated[f"unshaded_same_geometry_{period}_kwh_m2"] = unshaded
            calculated[f"shade_loss_{period}_frac"] = np.where(
                (unshaded >= 1) & np.isin(result["estimate_model"], ["block", "facet"]),
                (unshaded - estimate) / np.maximum(1, unshaded), np.nan,
            )
    return gpd.GeoDataFrame(result.assign(**calculated), geometry="geometry", crs=model.buildings.crs)


def input_fingerprint(paths, config, selection):
    digest = hashlib.sha256(json.dumps([config, selection], sort_keys=True).encode())
    for path in paths:
        with Path(path).open("rb") as stream:
            while chunk := stream.read(1024**2):
                digest.update(chunk)
    return digest.hexdigest()


def atomic_parquet(frame, destination):
    temporary = destination.with_name(f".{destination.name}.part")
    frame.to_parquet(temporary, index=False)
    temporary.replace(destination)


def run_city(model, output, sources, limit=None, only_tile=None):
    experiment = output / "experiments"
    selection = json.loads((experiment / "production_settings.json").read_text())
    if not selection["holdout_tested"]:
        raise ValueError("Run the holdout on the pilot-selected settings before scaling")
    settings = Settings(**selection["selected"])
    sources = [*sources, *(Path(__file__).parent / name for name in (
        "solar.py", "solar_geometry.py", "solar_energy.py", "solar_model.py", "solar_city.py",
        "solar_experiments.py",
    ))]
    signature = input_fingerprint(sources, model.config, selection)
    cache = output / "tiles" / signature[:16]
    cache.mkdir(parents=True, exist_ok=True)
    tags = tag_facets(model, settings, output)
    variants = ["low", "high", *selection["city_height_stress_scenarios"]]
    run_times = []
    queue = list(model.queue())
    requested = queue if only_tile is None else [tile for tile in queue if tile[0] == only_tile]
    if not requested:
        raise ValueError(f"No canonical receivers are assigned to tile {only_tile}")
    started = time.perf_counter()
    for i, (name, bounds, indices) in enumerate(requested):
        if limit is not None and i >= limit:
            break
        tile = cache / f"{name}.parquet"
        metadata = cache / f"{name}.json"
        if tile.exists() and metadata.exists():
            run_times.append({**json.loads(metadata.read_text()), "resumed": True})
            continue
        primary = model.block(indices, bounds, settings)
        # Geometry scenarios use the same parameters; only receiver/obstacle heights change.
        sensitivity = {variant: model.block(indices, bounds, replace(settings, height_scenario=variant))
                       for variant in variants}
        result = selected_buildings(model, indices, primary, sensitivity, tags, name, selection)
        atomic_parquet(result, tile)
        metrics = {
            "tile": name, "bounds_epsg3844": bounds, "building_count": len(indices), "samples": primary.timing["samples"],
            "block_seconds": primary.timing["seconds"],
            **{f"height_{variant}_seconds": run.timing["seconds"] for variant, run in sensitivity.items()},
            "peak_rss_gib": rss_gib(), "summary": result["estimate_model"].value_counts().to_dict(),
        }
        staging = metadata.with_suffix(".json.part")
        staging.write_text(json.dumps(metrics, indent=2) + "\n")
        staging.replace(metadata)
        run_times.append({**metrics, "resumed": False})
        print(json.dumps({"event": "tile_complete", **metrics}), flush=True)
    pd.DataFrame(run_times).to_csv(experiment / "city_tile_runs.csv", index=False)
    if len(run_times) < len(queue):
        print(json.dumps({"event": "partial_city", "complete": len(run_times), "queued": len(queue)}), flush=True)
        return False
    result = gpd.GeoDataFrame(pd.concat(
        [gpd.read_parquet(cache / f"{name}.parquet") for name, _, _ in queue], ignore_index=True
    ), geometry="geometry", crs=model.buildings.crs).sort_values("building_id").reset_index(drop=True)
    if result["building_id"].duplicated().any() or set(result["building_id"]) != set(model.buildings["building_id"]):
        raise AssertionError("City export does not reconcile exactly to the canonical inventory")
    for field in ("baseline", "irradiation"):
        annual = result[f"{field}_annual_kwh_m2"]
        seasonal = result[[f"{field}_{period}_kwh_m2" for period in PERIODS if period != "annual"]].sum(
            axis=1, min_count=4
        )
        if not np.allclose(annual, seasonal, equal_nan=True, atol=1e-7):
            raise AssertionError(f"Failed {field} annual/seasonal energy closure")
    invalid = result["block_annual_kwh_m2"] > result["baseline_annual_kwh_m2"] + 1e-7
    if invalid.any():
        raise AssertionError("Block estimate exceeded the unshaded same-geometry reference")
    atomic_parquet(result, experiment / STAGED_NAME)
    groups = ["sector", "estimate_model", "height_source", "facet_scope", "fallback_reason"]
    (result.groupby(groups, dropna=False, observed=True).agg(
        buildings=("building_id", "size"), projected_area_m2=("roof_area_m2", "sum"),
    ).reset_index().to_csv(experiment / "city_estimate_coverage.csv", index=False))
    elapsed = time.perf_counter() - started
    casting = sum(r["block_seconds"] + sum(r[f"height_{variant}_seconds"] for variant in variants)
                  for r in run_times)
    memory = rss_gib()
    summary = {
        "building_count": len(result), "tiles_complete": len(queue),
        "settings_fingerprint_sha256": signature, "wall_seconds_this_run": elapsed,
        "wall_seconds_casting_all_completed_tiles": casting,
        "casting_time_budget_pass": casting / 60 <= model.config["holdout_gates"]["city_wall_time_budget_minutes"],
        "peak_rss_gib": memory, "memory_budget_pass": memory <= model.config["holdout_gates"]["city_peak_rss_budget_gib"],
        "status_counts": result["estimate_model"].value_counts().to_dict(),
        "holdout_aggregate_pass": selection["holdout_aggregate_pass"],
        "unique_ids_verified": True, "annual_seasonal_energy_closure_verified": True,
    }
    (experiment / "city_run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({"event": "city_complete", **summary}), flush=True)
    return True


def run_base_export(model, output):
    frame = model.buildings[["building_id", "sector", "roof_area_m2", "geometry"]].reset_index(drop=True)
    values = model.baseline(np.arange(len(frame))).drop(columns="building_id")
    frame = pd.concat([frame, values], axis=1)
    frame["model"] = np.where(frame["baseline_annual_kwh_m2"].notna(), "horizontal", "unavailable")
    frame["missing_reason"] = pd.Series(np.where(
        frame["baseline_annual_kwh_m2"].notna(), None, "no_usable_geometry"
    ), dtype="string")
    atomic_parquet(frame, output / "solar_baseline.parquet")


def boundary_qa(model, output, admin):
    experiment = output / "experiments"
    selection = json.loads((experiment / "production_settings.json").read_text())
    settings = Settings(**selection["selected"])
    municipality = gpd.read_parquet(admin).to_crs(3844)
    edge = municipality.loc[municipality["admin_kind"] == "municipality"].geometry.iloc[0].boundary
    perimeter = model.buildings.sindex.query(edge, predicate="dwithin", distance=75)
    external = model.obstacles[~model.obstacles["inside_city"].fillna(False)].reset_index(drop=True)
    near_pair = external.sindex.query(model.points.iloc[perimeter], predicate="dwithin", distance=90)
    receivers, casters = perimeter[near_pair[0]], near_pair[1]
    rise = (numeric(external.iloc[casters], "height_m") - numeric(model.buildings.iloc[receivers], "height_m"))
    distance = shapely.distance(model.points.iloc[receivers].to_numpy(), external.geometry.iloc[casters].to_numpy())
    priority = np.argsort(-rise / np.maximum(distance, 1), kind="stable")
    chosen = pd.DataFrame({"position": receivers[priority], "caster": casters[priority],
                           "rise_m": rise[priority], "distance_m": distance[priority]})
    chosen = chosen[chosen["rise_m"] > 0].drop_duplicates("position").head(16)
    rows, seams = [], []
    omit = set(external["obstacle_id"])
    for row in chosen.itertuples(index=False):
        indices = [row.position]
        bounds = model.buildings.geometry.iloc[row.position].bounds
        included = model.block(indices, bounds, settings)
        excluded = model.block(indices, bounds, settings, exterior_mask=omit)
        pair = same_cohort(included.frame, excluded.frame, "omit_exterior")
        pair["external_obstacle_id"] = external["obstacle_id"].iloc[row.caster]
        pair["external_rise_m"] = row.rise_m
        pair["external_distance_m"] = row.distance_m
        pair["roof_area_m2"] = model.buildings["roof_area_m2"].iloc[row.position]
        rows.append(pair)
    if rows:
        compared = pd.concat(rows, ignore_index=True)
        compared.to_csv(experiment / "boundary_external_casters_by_building.csv", index=False)
        paired_metrics(compared, "block", "omit_exterior").to_csv(
            experiment / "boundary_external_casters_pair_metrics.csv", index=False
        )
    size = model.config["core_tile_m"]
    candidates = np.flatnonzero(np.isfinite(model.x) & (np.minimum(model.x % size, (-model.x) % size) < 4))
    indices = candidates[np.linspace(0, len(candidates) - 1, min(12, len(candidates))).astype(int)]
    for i in indices:
        west, south = np.floor(np.array([model.x[i], model.y[i]]) / size) * size
        core = (west, south, west + size, south + size)
        shifted = (west - size / 2, south - size / 2, west + size / 2, south + size / 2)
        if model.x[i] >= shifted[2]:
            shifted = (shifted[0] + size, shifted[1], shifted[2] + size, shifted[3])
        if model.y[i] >= shifted[3]:
            shifted = (shifted[0], shifted[1] + size, shifted[2], shifted[3] + size)
        a = model.block([i], core, settings)
        b = model.block([i], shifted, settings)
        pair = same_cohort(a.frame, b.frame, "shifted")
        pair["maximum_absolute_period_delta_kwh_m2"] = max(
            abs(pair[f"block_{period}_kwh_m2"].iloc[0] - pair[f"shifted_{period}_kwh_m2"].iloc[0])
            for period in PERIODS
        )
        seams.append(pair)
    if seams:
        verified = pd.concat(seams, ignore_index=True)
        verified.to_csv(experiment / "tile_seam_buildings.csv", index=False)
        if verified["maximum_absolute_period_delta_kwh_m2"].max() > 1e-7:
            raise AssertionError("A shifted tile run changed a receiver's result")
