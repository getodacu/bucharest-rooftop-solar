"""Check material higher-start-cell conflicts before publishing city estimates."""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import geopandas as gpd
import numpy as np
import pandas as pd

from solar_energy import PERIODS


MATERIAL_FRACTION = 0.5
FALLBACK_REASON = "roof_geometry_unresolved_higher_start_cells"
STAGED_NAME = ".city_buildings_staged.parquet"


def exact_cover_evidence(rows, obstacle_path):
    obstacles = gpd.read_parquet(
        obstacle_path, columns=["obstacle_id", "building_id", "height_m", "geometry"]
    )
    result = []
    for row in rows.itertuples(index=False):
        overlaps = obstacles.iloc[obstacles.sindex.query(row.geometry, predicate="intersects")]
        overlaps = overlaps[(overlaps["height_m"] > row.height_m + 0.05)
                            & (overlaps["building_id"] != row.building_id)]
        pieces = overlaps.geometry.intersection(row.geometry)
        cover = float(pieces.union_all().area / row.geometry.area)
        positive = pieces.area > 0
        result.append({
            "building_id": row.building_id, "sector": row.sector, "roof_area_m2": row.roof_area_m2,
            "height_m": row.height_m, "pre_geometric_release_model": row.pre_geometric_release_model,
            "published_model": row.estimate_model,
            "higher_start_cell_sample_fraction": row.higher_start_cell_sample_fraction,
            "exact_higher_other_parent_outline_cover_fraction": min(1., cover),
            "higher_intersecting_obstacle_ids": ",".join(sorted(overlaps.loc[positive, "obstacle_id"])),
        })
    return pd.DataFrame(result)


def publish(output, inventory):
    target = output / "solar_buildings.parquet"
    evidence = output / "experiments"
    staged_input = evidence / STAGED_NAME
    buildings = gpd.read_parquet(staged_input if staged_input.exists() else target)
    if "pre_geometric_release_model" not in buildings:
        buildings["pre_geometric_release_model"] = buildings["estimate_model"]
        buildings["pre_geometric_release_fallback_reason"] = buildings["fallback_reason"]
    before = buildings["pre_geometric_release_model"]
    frac = buildings["higher_start_cell_sample_fraction"]
    material = frac >= MATERIAL_FRACTION - 1e-12
    minor = (frac > 0) & ~material
    changed = material & before.isin(["block", "facet"])
    remained = ~changed
    if not buildings.loc[changed, "baseline_annual_kwh_m2"].notna().all():
        raise ValueError("Geometric fallback requires a valid horizontal reference")
    buildings["geometric_release_qc_status"] = np.select(
        [material, minor, frac.isna()],
        ["material_higher_start_cell_conflict", "localized_higher_start_cell_conflict", "no_block_candidate"],
        default="clear_at_raster_precision",
    )
    buildings["estimate_model"] = before.mask(changed, "horizontal")
    buildings["fallback_reason"] = buildings["pre_geometric_release_fallback_reason"].mask(changed, FALLBACK_REASON)
    confidence = buildings["geometry_confidence"].astype("string").str.replace(
        ";higher_start_cell_conflict", "", regex=False)
    confidence.loc[minor | material] += ";higher_start_cell_conflict"
    buildings["geometry_confidence"] = confidence
    shade_roundoff = {}
    for period in [*PERIODS, *(f"m{i:02}" for i in range(1, 13))]:
        baseline = buildings.loc[changed, f"baseline_{period}_kwh_m2"]
        buildings.loc[changed, f"irradiation_{period}_kwh_m2"] = baseline
        if period in PERIODS:
            buildings.loc[changed, f"incident_{period}_kwh"] = baseline * buildings.loc[changed, "roof_area_m2"]
            buildings.loc[changed, f"unshaded_same_geometry_{period}_kwh_m2"] = baseline
            unshaded = buildings[f"unshaded_same_geometry_{period}_kwh_m2"]
            usable = buildings["estimate_model"].isin(["block", "facet"]) & (unshaded >= 1)
            loss = ((unshaded - buildings[f"irradiation_{period}_kwh_m2"]) / unshaded.clip(lower=1)).where(usable)
            if ((loss < -1e-10) | (loss > 1 + 1e-10)).any():
                raise ValueError("Published shade fractions exceed physical bounds")
            shade_roundoff[period] = int(((loss < 0) | (loss > 1)).sum())
            buildings[f"shade_loss_{period}_frac"] = loss.clip(0., 1.)
    buildings.loc[changed, "estimated_roof_area_m2"] = buildings.loc[changed, "roof_area_m2"]

    statuses = buildings["estimate_model"].value_counts().to_dict()
    if not buildings["building_id"].is_unique or not buildings.loc[remained, "estimate_model"].equals(before[remained]):
        raise AssertionError("Geometric release changed the canonical cohort or unrelated statuses")
    seasonal = buildings[[f"irradiation_{period}_kwh_m2" for period in PERIODS if period != "annual"]]
    if not np.allclose(seasonal.sum(axis=1, min_count=4), buildings["irradiation_annual_kwh_m2"], equal_nan=True):
        raise AssertionError("Published energy fails annual/seasonal closure")
    traced = exact_cover_evidence(buildings.loc[material], inventory / "obstacles.parquet")
    traced.to_csv(evidence / "city_geometry_release_qc_receivers.csv", index=False)
    selected_fields = [
        "building_id", "estimate_model", "fallback_reason", "geometric_release_qc_status",
        *[f"irradiation_{period}_kwh_m2" for period in PERIODS],
    ]
    selection_hash = hashlib.sha256(pd.util.hash_pandas_object(
        buildings[selected_fields], index=False
    ).to_numpy().tobytes()).hexdigest()
    summary = {
        "procedure": "post_experiment_geometric_quality_control",
        "material_higher_start_cell_minimum_projected_area_fraction": MATERIAL_FRACTION,
        "rationale": "The shadow ray does not resolve the receiver inside the starting raster cell. "
                     "When at least half of the area-weighted samples are below a higher cell, "
                     "the block estimate is geometrically unresolved at production resolution.",
        "buildings": len(buildings),
        "localized_conflict_buildings": int(minor.sum()),
        "material_conflict_buildings": int(material.sum()),
        "newly_routed_to_horizontal": int(changed.sum()),
        "newly_routed_projected_area_m2": float(buildings.loc[changed, "roof_area_m2"].sum()),
        "pre_geometric_release_status_counts": before.value_counts().to_dict(),
        "published_status_counts": statuses,
        "shade_fractions_clipped_for_roundoff_by_period": shade_roundoff,
        "published_selection_sha256": selection_hash,
    }
    with tempfile.NamedTemporaryFile(dir=target.parent, suffix=".parquet", delete=False) as staged:
        temporary = Path(staged.name)
    try:
        buildings.to_parquet(temporary, index=False)
        temporary.replace(target)
    finally:
        temporary.unlink(missing_ok=True)
    groups = ["sector", "estimate_model", "height_source", "facet_scope", "fallback_reason"]
    (buildings.groupby(groups, dropna=False, observed=True).agg(
        buildings=("building_id", "size"), projected_area_m2=("roof_area_m2", "sum"),
    ).reset_index().to_csv(evidence / "city_estimate_coverage.csv", index=False))
    summary_path = evidence / "city_run_summary.json"
    upstream = json.loads(summary_path.read_text())
    upstream.update(status_counts=statuses, geometric_release_qc=summary)
    summary_path.write_text(json.dumps(upstream, indent=2) + "\n")
    (evidence / "city_geometry_release_qc.json").write_text(json.dumps(summary, indent=2) + "\n")
    staged_input.unlink(missing_ok=True)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    parser.add_argument("--inventory", type=Path, default=Path("outputs/inventory"))
    args = parser.parse_args()
    print(json.dumps(publish(args.output, args.inventory), indent=2))
