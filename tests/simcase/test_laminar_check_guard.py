# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The laminar check of a finished flow never costs the flow: an error inside it leaves the solved arrays as they are,
the Reynolds number out, and one ``W-CHECK-FAILED`` at the physics entry. A document written wrongly is still refused
before the solve; only the check after it is guarded."""

import copy
import json
import warnings
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def _solve(data):
    doc = Document.from_dict(copy.deepcopy(data))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = run(doc, verbose=False)
    return getattr(result, "doc", doc), result


def _fields(result):
    """The solved arrays of a flow result: its saved ``arrays()`` where it has them, else the fluid's and the heat's."""
    if callable(getattr(result, "arrays", None)):
        return [np.asarray(v) for _k, v in sorted(result.arrays().items())]
    out = []
    for owner in (result, getattr(result, "solved", None), getattr(result, "flow", None), getattr(result, "heat", None)):
        for name in ("velocity", "pressure", "temperature", "displacement"):
            value = getattr(owner, name, None) if owner is not None else None
            if value is not None and not callable(value):
                out.append(np.asarray(value))
    return out


def _broken(*_args, **_kwargs):
    raise MemoryError()


# example, the module and the function the check uses after the solve
SLOW = pytest.mark.slow
CASES = [pytest.param("flow_pipe_pressure_loss", "simcase.flow2d", "duct_of", marks=SLOW, id="flow_pipe_pressure_loss"),
         pytest.param("conjugate_chip_channel", "simcase.flow2d", "duct_of", id="conjugate_chip_channel"),
         pytest.param("transient_channel_startup", "simcase.flow2d", "duct_of", id="transient_channel_startup"),
         pytest.param("flow_duct_navier_stokes3d", "simcase.flow3d", "solved_duct_flow", marks=SLOW,
                      id="flow_duct_navier_stokes3d"),
         pytest.param("conjugate_block_duct3d", "simcase.straight_duct3d", "find", marks=SLOW, id="conjugate_block_duct3d"),
         pytest.param("fsi_flap_steady", "simcase.fsi2d", "channel_openings", id="fsi_flap_steady")]


@pytest.mark.parametrize("example, module, name", CASES)
def test_a_failing_laminar_check_keeps_the_flow_and_says_so(monkeypatch, example, module, name):
    import importlib
    data = json.loads((EXAMPLES / f"{example}.json").read_text())
    plain_doc, plain = _solve(data)
    expected = _fields(plain)
    assert expected
    assert not [d for d in plain_doc.diagnostics if d.code == "W-CHECK-FAILED"]
    monkeypatch.setattr(importlib.import_module(module), name, _broken)
    doc, result = _solve(data)
    failed = [d for d in doc.diagnostics if d.code == "W-CHECK-FAILED"]
    assert len(failed) == 1 and "The laminar limit of this flow was not checked" in failed[0].message
    assert "MemoryError" in failed[0].message and failed[0].path == f"physics.{next(iter(data['physics']))}"
    got = _fields(result)
    assert len(got) == len(expected) and all(np.array_equal(a, b) for a, b in zip(got, expected))


def test_a_document_written_wrongly_is_still_refused_before_the_solve():
    """The guard is on the check after the solve only: a flow document that the reader refuses is refused as before."""
    from simcase.diagnostics import DocumentError
    data = json.loads((EXAMPLES / "flow_pipe_pressure_loss.json").read_text())
    (entry,) = data["physics"].values()
    entry["prescribed_velocity"]["no_such_boundary"] = ["0 m/s", "0 m/s"]
    with pytest.raises(DocumentError):
        _solve(data)
