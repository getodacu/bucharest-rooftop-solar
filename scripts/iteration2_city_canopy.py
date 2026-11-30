"""Run resumable finer-reference and canopy scenes on the frozen city inventory."""

import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd
from numba import config as numba_config, set_num_threads
from rasterio.warp import Resampling
from scipy.ndimage import distance_transform_edt

from canopy_proximity import sha256
from iteration2_phase_state import numerical_identity, verified_phase
from solar_city import atomic_parquet, input_fingerprint
from solar_energy import PERIODS
from solar_geometry import Grid
from solar_model import Model, Settings, period_columns, read_gridded


CONFIG = Path("config/solar_experiments.json")
SELECTION = Path("outputs/experiments/production_settings.json")
INVENTORY = Path("outputs/inventory")
WEATHER = Path("data/processed/weather.parquet")
CANOPY = Path("data/processed/canopy/canopy_height_3m.tif")
RELEASE = Path("outputs/solar_buildings.parquet")
MONTHS = [f"m{i:02d}" for i in range(1, 13)]
BLOCK_MONTHLY = [f"block_{month}_kwh_m2" for month in MONTHS]
REFERENCE_MONTHLY = [f"canopy_reference_bare_{month}_kwh_m2" for month in MONTHS]
PHASES = ("reference", "canopy", "stress", "reference-canopy")
KEYS = ["building_id", "sector", "tile_id"]


def run_identity(config, selection):
    script = Path(__file__)
    data = [RELEASE, WEATHER, INVENTORY / "buildings.parquet", INVENTORY / "obstacles.parquet"]
    physics = [script.with_name(name) for name in ("solar_model.py", "solar_geometry.py",
                                                    "solar_energy.py", "solar_city.py")]
    identity = numerical_identity(
        [*data, *physics, CANOPY], config, selection,
        (seasonal_monthly, canopy_coverage, case_columns, compare_retained, tile_scenarios),
        [BLOCK_MONTHLY, REFERENCE_MONTHLY, KEYS],
    )
    return [*data, script, *physics], identity


def seasonal_monthly(bare, opaque, config):
    fractions = np.asarray(config["tree_extremes"]["seasonal_assumed_opaque_fractions"])
    if fractions.shape != (12,) or np.any((fractions < 0) | (fractions > 1)):
        raise ValueError("Expected 12 canopy opaque fractions in [0, 1]")
    if not np.array_equal(np.isfinite(bare), np.isfinite(opaque)):
        raise ValueError("Bare and opaque canopy scenes have different numerical support")
    if np.any(opaque > bare + 1e-7):
        raise ValueError("Opaque canopy increased irradiation for a matched horizontal receiver")
    return bare + (opaque - bare) * fractions


def canopy_coverage(model, indices, bounds, buffer_m, native_extent_m=None):
    """Conservatively require valid cells through the full shadow range of each footprint."""
    roofs = model.buildings.geometry.iloc[indices].bounds.to_numpy()
    xy = np.column_stack((model.x[indices], model.y[indices]))
    extents = np.r_[np.minimum(bounds[:2], np.min(roofs[:, :2], axis=0)),
                    np.maximum(bounds[2:], np.max(roofs[:, 2:], axis=0))]
    radius = buffer_m if native_extent_m is None else native_extent_m
    grid = Grid.from_bounds(extents, 3, radius + 9)
    native = read_gridded(model.canopy, grid, Resampling.nearest, "first")
    valid = np.isfinite(native)
    if valid.all():
        return np.ones(len(roofs), dtype=bool), 1.0
    distance = distance_transform_edt(valid, sampling=grid.cell)
    pixels = grid.pixels(xy).astype(int)
    radius_from_point = np.hypot(*np.maximum(xy - roofs[:, :2], roofs[:, 2:] - xy).T)
    nearest_void = distance[pixels[:, 1], pixels[:, 0]]
    # Include the maximum offset from the representative point's cell and the void cell's centre.
    full_support = nearest_void > buffer_m + radius_from_point + np.sqrt(2) * grid.cell
    return full_support, float(valid.mean())


def case_columns(bare, opaque, support, config, prefix, months):
    seasonal = seasonal_monthly(bare, opaque, config)
    return {
        **period_columns(bare, f"{prefix}_bare", months=months),
        **period_columns(np.where(support[:, None], opaque, np.nan), f"{prefix}_opaque", months=months),
        **period_columns(np.where(support[:, None], seasonal, np.nan), f"{prefix}_seasonal", months=months),
    }


def compare_retained(bare, previous, name):
    for period, slots in PERIODS.items():
        actual = bare[:, slots].sum(axis=1)
        if not np.allclose(actual, previous[f"{name}_{period}_kwh_m2"], atol=1e-7, rtol=0, equal_nan=True):
            raise ValueError(f"Iteration 1 bare {name} differs for {period} after rerun")


def tile_scenarios(model, phase, bounds, indices, old, production, finer, scenarios):
    columns = {}
    timing = {}
    if phase == "reference":
        run = model.block(indices, bounds, finer)
        bare = run.frame[BLOCK_MONTHLY].to_numpy()
        columns.update(period_columns(bare, "canopy_reference_bare"))
        columns["reference_roof_sample_area_fraction"] = (
            run.frame.roof_sample_area_m2.to_numpy() / old.roof_area_m2.to_numpy()
        )
        columns["reference_higher_start_cell_sample_fraction"] = run.frame.higher_start_cell_sample_fraction
        timing["reference_seconds"] = run.timing["seconds"]
    else:
        settings = finer if phase == "reference-canopy" else production
        support, valid_fraction = canopy_coverage(model, indices, bounds, settings.buffer_m)
        scope = "reference_" if phase == "reference-canopy" else ""
        columns[f"canopy_{scope}receiver_full_support"] = support
        timing["canopy_native_grid_valid_fraction"] = valid_fraction
        timing["canopy_receiver_full_support_count"] = int(support.sum())
        height_cases = scenarios if phase == "stress" else ["central"]
        for name in height_cases:
            candidate = replace(settings, height_scenario=name)
            if name == "central" and phase == "canopy":
                bare = old[BLOCK_MONTHLY].to_numpy()
            elif phase == "reference-canopy" and REFERENCE_MONTHLY[0] in old:
                bare = old[REFERENCE_MONTHLY].to_numpy()
            else:
                bare_run = model.block(indices, bounds, candidate)
                bare = bare_run.frame[BLOCK_MONTHLY].to_numpy()
                if phase == "stress":
                    compare_retained(bare, old, f"height_{name}")
                timing[f"{name}_bare_seconds"] = bare_run.timing["seconds"]
            opaque_run = model.block(indices, bounds, candidate, tree_mode="observed")
            opaque = opaque_run.frame[BLOCK_MONTHLY].to_numpy()
            prefix = "canopy_reference" if phase == "reference-canopy" else f"canopy_{name}"
            columns.update(case_columns(bare, opaque, support, model.config, prefix, name == "central"))
            columns[f"{prefix}_opaque_higher_start_cell_sample_fraction"] = (
                opaque_run.frame.higher_start_cell_sample_fraction
            )
            timing[f"{name}_opaque_seconds"] = opaque_run.timing["seconds"]
    return pd.concat([old[KEYS], pd.DataFrame(columns)], axis=1), timing


def run_phase(model, phase, output, selection, queue, only_tile, limit, sources, identity):
    production = Settings(**selection["selected"])
    finer = replace(production, **model.config["holdout_reference"])
    scenarios = ["low", "high", *selection["city_height_stress_scenarios"]]
    product = output / f"city_canopy_{phase}.parquet"
    if only_tile is None and limit is None and product.is_file():
        try:
            _, receipt = verified_phase(output, phase, identity, len(queue))
        except (OSError, ValueError, KeyError) as error:
            print(json.dumps({"phase": phase, "recomputing_completed_phase": str(error)}), flush=True)
        else:
            print(json.dumps({"verified_and_reused": True, **receipt}), flush=True)
            return
    if phase != "reference":
        sources = [*sources, CANOPY]
    signature = input_fingerprint(sources, model.config, [selection, phase])
    cache = output / "canopy_tiles" / f"{phase}_{signature[:16]}"
    cache.mkdir(parents=True, exist_ok=True)
    fields = [*KEYS, "roof_area_m2", *BLOCK_MONTHLY]
    if phase == "stress":
        fields.extend(f"height_{name}_{period}_kwh_m2" for name in scenarios for period in PERIODS)
    old = pd.read_parquet(RELEASE, columns=fields).set_index("building_id", drop=False)
    reference_file = output / "city_canopy_reference.parquet"
    if phase == "reference-canopy" and reference_file.is_file():
        try:
            reference_file, _ = verified_phase(output, "reference", identity, len(queue))
        except (OSError, ValueError, KeyError) as error:
            print(json.dumps({"phase": phase, "recomputing_reference_bare": str(error)}), flush=True)
        else:
            reference = pd.read_parquet(reference_file, columns=["building_id", *REFERENCE_MONTHLY])
            old = old.join(reference.set_index("building_id"), validate="one_to_one")
    requested = [item for item in queue if only_tile is None or item[0] == only_tile]
    if not requested:
        raise ValueError(f"No city tile named {only_tile}")
    receipts = []
    for tile, bounds, indices in requested[:limit]:
        building_ids = model.buildings.iloc[indices].building_id
        previous = old.loc[building_ids].reset_index(drop=True)
        if not previous.tile_id.eq(tile).all() or bounds is None:
            raise ValueError(f"City tile {tile} failed v1 membership and bounds reconciliation")
        target = cache / f"{tile}.parquet"
        record = cache / f"{tile}.json"
        if target.exists() and record.exists():
            try:
                prior = json.loads(record.read_text())
                if prior["tile"] == tile and prior["tile_sha256"] == sha256(target):
                    receipts.append({**prior, "resumed": True})
                    continue
            except (OSError, ValueError, KeyError):
                pass
            print(json.dumps({"phase": phase, "recomputing_invalid_cached_tile": tile}), flush=True)
        start = time.perf_counter()
        frame, timing = tile_scenarios(model, phase, bounds, indices, previous, production, finer, scenarios)
        assert frame.building_id.equals(previous.building_id)
        atomic_parquet(frame, target)
        receipt = {"tile": tile, "building_count": len(frame), "tile_sha256": sha256(target),
                   "elapsed_seconds": time.perf_counter() - start, **timing}
        pending = record.with_suffix(".json.part")
        pending.write_text(json.dumps(receipt, indent=2) + "\n")
        pending.replace(record)
        receipts.append({**receipt, "resumed": False})
        print(json.dumps({"phase": phase, "finished_tiles_this_run": len(receipts), **receipt}), flush=True)
    pd.DataFrame(receipts).to_csv(cache / "run.csv", index=False)
    if len(receipts) == len(queue):
        result = pd.concat(
            (pd.read_parquet(cache / f"{tile}.parquet") for tile, _, _ in queue), ignore_index=True,
        ).sort_values("building_id").reset_index(drop=True)
        if not result.building_id.is_unique or set(result.building_id) != set(old.index):
            raise ValueError("City scenario phase failed fixed-inventory ID reconciliation")
        published = product
        atomic_parquet(result, published)
        receipt = {
            "phase": phase, "buildings": len(result), "tiles": len(queue), "signature_sha256": signature,
            "production": asdict(production), "reference": asdict(finer),
            "canopy_imagery_dates": ["2019-02-19", "2019-05-03"] if phase != "reference" else [],
            "seasonal_assumed_opaque_fractions": model.config["tree_extremes"]["seasonal_assumed_opaque_fractions"],
            "result_sha256": sha256(published), **identity,
        }
        receipt_file = published.with_suffix(".json")
        pending = receipt_file.with_suffix(".json.part")
        pending.write_text(json.dumps(receipt, indent=2) + "\n")
        pending.replace(receipt_file)
        print(json.dumps(receipt), flush=True)


def assemble(output, identity):
    census = pd.read_parquet(RELEASE, columns=KEYS).sort_values("building_id").reset_index(drop=True)
    checked = [verified_phase(output, phase, identity, census.tile_id.nunique()) for phase in PHASES]
    files, receipts = zip(*checked)
    result = pd.read_parquet(files[0])
    if not result[KEYS].equals(census):
        raise ValueError("Reference phase differs from canonical city identifiers and tile assignments")
    for path in files[1:]:
        frame = pd.read_parquet(path)
        if not frame[KEYS].equals(result[KEYS]):
            raise ValueError(f"{path} does not match the city scenario cohort")
        shared = result.columns.intersection(frame.columns)
        for name in shared.difference(KEYS):
            if not np.allclose(result[name], frame[name], atol=1e-7, rtol=0, equal_nan=True):
                raise ValueError(f"Independently cached city scene field {name} does not reconcile")
        result = pd.concat([result, frame.drop(columns=shared)], axis=1)
    published = output / "city_canopy_scenarios.parquet"
    atomic_parquet(result, published)
    manifest = {
        **identity, "building_count": len(result), "tiles": int(census.tile_id.nunique()),
        "phase_result_sha256": {receipt["phase"]: receipt["result_sha256"] for receipt in receipts},
        "phase_signed_computation_sha256": {receipt["phase"]: receipt["signature_sha256"] for receipt in receipts},
        "shared_reference_bare_fields_reconciled": True, "result_sha256": sha256(published),
    }
    pending = published.with_suffix(".json.part")
    pending.write_text(json.dumps(manifest, indent=2) + "\n")
    pending.replace(published.with_suffix(".json"))
    print(json.dumps(manifest), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=[*PHASES, "all", "assemble"])
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--tile-id")
    parser.add_argument("--max-tiles", type=int)
    parser.add_argument("--output", type=Path, default=Path("outputs/iteration2"))
    args = parser.parse_args()
    config = json.loads(CONFIG.read_text())
    selection = json.loads(SELECTION.read_text())
    sources, identity = run_identity(config, selection)
    if args.phase == "assemble":
        assemble(args.output, identity)
        return
    set_num_threads(min(args.threads, numba_config.NUMBA_NUM_THREADS))
    model = Model(INVENTORY / "buildings.parquet", INVENTORY / "obstacles.parquet", WEATHER, config,
                  canopy=[CANOPY])
    queue = list(model.queue())
    for phase in PHASES if args.phase == "all" else [args.phase]:
        run_phase(model, phase, args.output, selection, queue, args.tile_id, args.max_tiles, sources, identity)
    if args.phase == "all" and args.tile_id is None and args.max_tiles is None:
        assemble(args.output, identity)


if __name__ == "__main__":
    main()
