"""Summarize the paired roof, density and geometry experiment cohorts."""

import argparse
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


PERIODS = ("annual", "djf", "mam", "jja", "son")


def paired(records, left, right, area="roof_area_m2"):
    use = records.dropna(subset=[left, right])
    n = len(use)
    delta = use[right] - use[left]
    area_total = use[area].sum()
    comparable = use[left].ge(1)
    pct = delta[comparable] / use.loc[comparable, left] * 100
    rank = top_overlap = np.nan
    if n >= 3 and use[left].nunique() > 1 and use[right].nunique() > 1:
        rank = use[left].rank().corr(use[right].rank())
        top = math.ceil(n / 5)
        left_top, right_top = (
            set(use.sort_values([col, "building_id"], ascending=[False, True]).head(top).building_id)
            for col in (left, right)
        )
        top_overlap = len(left_top & right_top) / top
    return {
        "paired_buildings": n, "paired_projected_area_m2": area_total,
        "median_signed_delta_kwh_m2": delta.median(),
        "mean_signed_delta_kwh_m2": delta.mean(),
        "area_weighted_mean_signed_delta_kwh_m2": (delta * use[area]).sum() / area_total if area_total > 0 else np.nan,
        "p10_signed_delta_kwh_m2": delta.quantile(0.1),
        "p90_signed_delta_kwh_m2": delta.quantile(0.9),
        "median_abs_delta_kwh_m2": delta.abs().median(),
        "p90_abs_delta_kwh_m2": delta.abs().quantile(0.9),
        "median_signed_delta_percent": pct.median(),
        "p90_abs_delta_percent": pct.abs().quantile(0.9),
        "spearman": rank, "sunny_top_quintile_overlap": top_overlap,
    }


def shade_strata(experiments, output):
    metrics = []
    for phase in ("pilot", "holdout"):
        frame = pd.read_parquet(experiments / f"{phase}_by_building.parquet")
        if frame.duplicated(["zone", "building_id"]).any():
            raise ValueError(f"Duplicate receivers in {phase} comparison")
        frame["roof_shape"] = frame["roof_shape"].fillna("unknown")
        for zone, zone_data in [("all", frame), *frame.groupby("zone", observed=True)]:
            strata = [("all", "all", zone_data)]
            for group in ("roof_shape", "density_band", "building_class"):
                strata.extend((group, value, data) for value, data in zone_data.groupby(group, observed=True))
            for group, value, data in strata:
                for period in PERIODS:
                    metrics.append({
                        "phase": phase, "zone": zone, "group": group, "value": value, "period": period,
                        **paired(data, f"baseline_{period}_kwh_m2", f"block_{period}_kwh_m2"),
                    })
    pd.DataFrame(metrics).to_csv(output / "shade_by_roof_shape_and_density.csv", index=False)


def roof_scenario_tables(experiments, config, output):
    source = pd.read_parquet(experiments / "ambiguous_roof_scenarios.parquet")
    settings = config["ambiguous_roof_scenarios"]
    options = [(ridge, pitch) for ridge in settings["ridge_orientations"] for pitch in settings["pitches_deg"]]
    if source.empty:
        return {"roof_scenario_buildings": 0, "roof_scenario_records": 0}
    keys = ["zone", "building_id"]
    choice_names = {option: f"ridge_{option[0]}_{option[1]}deg" for option in options}
    if source.duplicated([*keys, "ridge_orientation", "pitch_deg"]).any():
        raise ValueError("Each building/scenario must have one result")
    source["choice"] = [choice_names[option] for option in zip(source.ridge_orientation, source.pitch_deg)]
    if not source.groupby(keys).choice.nunique().eq(len(options)).all():
        raise ValueError("Pitch/ridge comparisons require all scenarios on identical receivers")
    cohort = source.drop_duplicates(keys).set_index(keys)
    if cohort.index.get_level_values("building_id").duplicated().any():
        raise ValueError("Pitch/ridge cohort unexpectedly spans overlapping zones")
    baseline = pd.read_parquet(experiments / "pilot_by_building.parquet").set_index(keys)
    area_consistent = source.merge(cohort[["roof_area_m2"]], on=keys, suffixes=("", "_same"))
    if not np.allclose(area_consistent.roof_area_m2, area_consistent.roof_area_m2_same):
        raise ValueError("Pitch/ridge scenarios use inconsistent projected roof areas")
    matrices, by_building, spreads = [], [], []
    names = list(choice_names.values())
    for period in PERIODS:
        pivot = source.pivot(index=keys, columns="choice", values=f"facet_{period}_kwh_m2")[names]
        if not np.isfinite(pivot.to_numpy()).all():
            raise ValueError(f"Incomplete {period} four-way pitch/ridge comparison")
        smallest, largest = pivot.min(axis=1), pivot.max(axis=1)
        spread = largest - smallest
        reference = baseline.loc[pivot.index, f"baseline_{period}_kwh_m2"]
        frame = pivot.assign(
            roof_area_m2=cohort.loc[pivot.index, "roof_area_m2"], period=period,
            scenario_min_kwh_m2=smallest, scenario_max_kwh_m2=largest,
            scenario_spread_kwh_m2=spread,
            spread_percent_of_horizontal_baseline=spread / reference.where(reference.ge(1)) * 100,
        ).reset_index()
        by_building.append(frame)
        for zone, rows in [("all", frame), *frame.groupby("zone", observed=True)]:
            spread_values = rows.scenario_spread_kwh_m2
            spreads.append({
                "zone": zone, "period": period, "paired_buildings": len(rows),
                "paired_projected_area_m2": rows.roof_area_m2.sum(),
                "median_spread_kwh_m2": spread_values.median(), "p90_spread_kwh_m2": spread_values.quantile(0.9),
                "maximum_spread_kwh_m2": spread_values.max(),
                "p90_spread_percent_of_horizontal_baseline": rows.spread_percent_of_horizontal_baseline.quantile(0.9),
            })
            for old, new in combinations(options, 2):
                compare = "pitch" if old[0] == new[0] else "ridge" if old[1] == new[1] else "pitch_and_ridge"
                matrices.append({
                    "zone": zone, "period": period, "change": compare,
                    "reference": choice_names[old], "candidate": choice_names[new],
                    **paired(rows, choice_names[old], choice_names[new]),
                })
    pd.concat(by_building, ignore_index=True).to_csv(output / "roof_scenario_ranges_by_building.csv", index=False)
    pd.DataFrame(spreads).to_csv(output / "roof_scenario_spread_by_season.csv", index=False)
    pd.DataFrame(matrices).to_csv(output / "roof_scenario_pair_ranks.csv", index=False)
    return {
        "roof_scenario_buildings": len(cohort), "roof_scenario_records": len(source),
        "roof_scenario_projected_area_m2": cohort.roof_area_m2.sum(),
        "roof_scenario_comparison_count": len(matrices),
    }


def facet_representation(inventory_file, experiment_root, output):
    all_roofs = pd.read_parquet(
        inventory_file, columns=["building_id", "roof_area_m2", "sector", "building_class", "roof_shape", "height_source"],
    )
    tagged = pd.read_parquet(experiment_root / "tag_facets_by_building.parquet")
    if tagged.building_id.duplicated().any():
        raise ValueError("Tag-derived building facet results must have unique parents")
    by_building = all_roofs.merge(tagged[[
        "building_id", "facet_projected_area_m2", "facet_area_m2", "has_continuous_whole_roof",
    ]], on="building_id", how="inner", validate="1:1")
    if len(tagged) != len(by_building):
        raise ValueError("Facet cohort refers to noncanonical building ID")
    has_whole = by_building["has_continuous_whole_roof"].fillna(False)
    strata = [
        ("inventory", all_roofs), ("tag_cohort_all", by_building),
        ("whole_roof", by_building[has_whole]), ("linked_partial", by_building[~has_whole]),
    ]
    audit = []
    for name, cohort in strata:
        cohort = cohort.copy()
        cohort["roof_shape"] = cohort["roof_shape"].fillna("unknown")
        groups = [("all", "all", cohort)]
        for field in ("sector", "building_class", "height_source", "roof_shape"):
            groups.extend((field, value, data) for value, data in cohort.groupby(field, dropna=False, observed=True))
        for group, value, data in groups:
            denominator = (
                len(all_roofs) if group == "all" else all_roofs[group].fillna("unknown").eq(value).sum()
            )
            audit.append({
                "cohort": name, "group": group, "value": value, "building_count": len(data),
                "share_of_inventory_stratum": len(data) / denominator if denominator else np.nan,
                "parent_roof_projected_area_m2": data.roof_area_m2.sum(),
                "facet_projected_area_m2": data.facet_projected_area_m2.sum() if name != "inventory" else np.nan,
                "facet_area_m2": data.facet_area_m2.sum() if name != "inventory" else np.nan,
            })
    pd.DataFrame(audit).to_csv(output / "tag_facet_cohort_representativeness.csv", index=False)
    return {
        "tag_facet_cohort_buildings": len(by_building),
        "whole_roof_facet_cohort_buildings": int(has_whole.sum()),
        "linked_partial_facet_cohort_buildings": int((~has_whole).sum()),
    }


def run(experiments, inventory, config, output, phase):
    output.mkdir(parents=True, exist_ok=True)
    metrics = {}
    if phase in ("pilot", "all"):
        shade_strata(experiments, output)
        metrics.update(roof_scenario_tables(experiments, config, output))
    if phase in ("facets", "all"):
        metrics.update(facet_representation(inventory / "buildings.parquet", experiments, output))
    print(json.dumps(metrics, default=lambda value: value.item(), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("pilot", "facets", "all"))
    parser.add_argument("--experiments", type=Path, default=Path("outputs/experiments"))
    parser.add_argument("--inventory", type=Path, default=Path("outputs/inventory"))
    parser.add_argument("--config", type=Path, default=Path("config/solar_experiments.json"))
    parser.add_argument("--output", type=Path, default=Path("outputs/verification"))
    cli = parser.parse_args()
    run(cli.experiments, cli.inventory, json.loads(cli.config.read_text()), cli.output, cli.phase)
