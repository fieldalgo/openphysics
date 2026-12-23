# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a document gives is used, kept or refused: never dropped without a word, and never an error after the solve.

Each case was seen to fail before its fix (2026-12-23).
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def refusal(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(copy.deepcopy(data)).validate()
    exc = err.value
    found = [(d.code, d.path, d.message) for d in exc.diagnostics if d.code.startswith("E-")]
    return found[0] if found else (exc.code, exc.path, exc.message)


# ----------------------------------------------------------------------------- material values that the solve does not read

#: the thermoelectric examples with the fewest unknowns, and the three piezoelectric types
UNREAD = ("piezoelectric_bimorph", "piezo_thickness_admittance", "piezo_thickness_resonator",
          "thermoelectric_generator_leg", "thermoelectric_pulse_cooling")


@pytest.mark.parametrize("name", UNREAD)
def test_material_values_that_are_not_read_are_kept_in_the_summary(name, tmp_path):
    data = example(name)
    given = {"relative_permeability": 1.5, "refractive_index": 2.0, "source": "a handbook"}
    if name.startswith("thermoelectric"):
        given["relative_permittivity"] = 3.0
    plain = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    for record in data["materials"].values():
        record.update(given)
    result = run(Document.from_dict(data), verbose=False)
    before, after = plain.arrays(), result.arrays()
    assert before.keys() == after.keys() and all(np.array_equal(before[k], after[k], equal_nan=before[k].dtype.kind in "fc") for k in before)
    out = Path(result.save(tmp_path / "out"))
    saved = json.loads((out / "summary.json").read_text(encoding="utf-8"))["materials"]
    for m, record in plain.summary()["materials"].items():
        assert {k: saved[m][k] for k in record} == json.loads(json.dumps(record))          # the values read stay as they were
        assert (saved[m]["relative_permeability"]["re"], saved[m]["refractive_index"]["re"]) == (1.5, 2.0)
        assert saved[m]["source"] == "a handbook"
        if name.startswith("thermoelectric"):
            assert saved[m]["relative_permittivity"]["re"] == 3.0
