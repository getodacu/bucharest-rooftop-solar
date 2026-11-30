"""Identify numerical inputs and validate complete city phase products."""

import hashlib
import inspect
import json

from canopy_proximity import sha256
from solar_city import input_fingerprint


def numerical_identity(paths, config, selection, operations, columns):
    recipe = json.dumps([columns, *(inspect.getsource(operation) for operation in operations)])
    return {
        "shared_inputs_sha256": input_fingerprint(paths, config, selection),
        "numerical_recipe_sha256": hashlib.sha256(recipe.encode()).hexdigest(),
    }


def verified_phase(output, phase, identity, expected_tiles):
    data = output / f"city_canopy_{phase}.parquet"
    receipt = json.loads(data.with_suffix(".json").read_text())
    if (
        receipt["phase"] != phase or receipt["tiles"] != expected_tiles
        or any(receipt.get(field) != expected for field, expected in identity.items())
        or receipt["result_sha256"] != sha256(data)
    ):
        raise ValueError(f"City canopy phase {phase} is corrupt, incomplete, or from different numerical inputs")
    return data, receipt
