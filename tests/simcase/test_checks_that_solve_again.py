# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A check that solves again after the run must never lose the run's own result: ``W-CHECK-FAILED``."""
import importlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import test_static_mesh2d as fields
from simcase import run
from simcase.diagnostics import SOLVE_FAILED, not_checked
from simcase.schema import Document

CODE = "W-CHECK-FAILED"
REFUSALS = [ValueError("singular or\n ill-conditioned system"), RuntimeError("Factor is exactly singular"), MemoryError(),
            np.linalg.LinAlgError("no convergence"), FloatingPointError("overflow")]


def refused(exc):
    def solve(*_args, **_kwargs):
        raise exc
    return solve


def told(doc):
    return [d for d in doc.diagnostics if d.code == CODE]


@pytest.mark.parametrize("exc", REFUSALS, ids=lambda e: type(e).__name__)
@pytest.mark.parametrize("document, name, values", [(fields.bar, "electrostatic", "charge"), (fields.coils, "magnetostatic", "flux_linkage")])
def test_a_refused_second_field_keeps_the_first(monkeypatch, document, name, values, exc):
    plain = run(Document.from_dict(document(1.6)), verbose=False)
    module = importlib.import_module("simcase.static_mesh2d")
    monkeypatch.setattr(module, name, refused(exc))
    result = run(Document.from_dict(document(1.6)), verbose=False)
    assert getattr(result, values) == getattr(plain, values)
    (one,) = told(result.doc)
    assert one.path == "mesh.element_size" and type(exc).__name__ in one.message and "The result stands" in one.message
    assert "\n" not in one.message
    assert result.summary()["estimated_mesh_error_of"].startswith("not estimated: ")


def test_an_accepted_failure_is_acknowledged():
    data = fields.bar(1.6)
    data["physics"]["p"]["accept"] = {CODE: "compared with a finer mesh by hand"}
    doc = Document.from_dict(data)
    doc.validate()
    not_checked(doc, "mesh.element_size", "the error", ValueError("no"))
    assert told(doc)[0].acknowledged


CHECKS = [("joule_runaway", "check", lambda m, doc: m.flag(doc, None, {}, [300.0], None, None, None, None)),
          ("torque_resolution", "compare", lambda m, doc: m.flag(doc, (), {}, None)),
          ("_frame_checks", "_large_displacement", lambda m, doc: m.after_solve(doc, None, None, "solve_frame_3d", {})),
          ("_frame_checks", "_subdivision", lambda m, doc: m.after_solve(doc, None, None, "solve_frame_modes_3d", {}))]


@pytest.mark.parametrize("module, inner, call", CHECKS, ids=[f"{m}.{i}" for m, i, _ in CHECKS])
def test_every_other_check_returns_when_its_solve_is_refused(monkeypatch, module, inner, call):
    module = importlib.import_module(f"simcase.{module}")
    if hasattr(module, "too_large"):
        monkeypatch.setattr(module, "too_large", lambda _meshes: False)
    for exc in REFUSALS:
        assert isinstance(exc, SOLVE_FAILED)
        monkeypatch.setattr(module, inner, refused(exc))
        doc = Document.from_dict(fields.bar(1.6))
        call(module, doc)
        assert len(told(doc)) == 1


def test_a_refused_check_of_large_deflection_returns(monkeypatch):
    from galerkin import large_deflection
    from simcase import _small_strain
    monkeypatch.setattr(large_deflection, "estimate_large_deflection", refused(REFUSALS[0]))
    doc = Document.from_dict(fields.bar(1.6))
    spent = _small_strain.note_stretching(doc, SimpleNamespace(), np.zeros((3, 2)), {
        "youngs_modulus": 1.0, "poisson_ratio": 0.3, "prescribed_displacement": {}}, plane="stress")
    assert len(told(doc)) == 1 and "small-strain" in told(doc)[0].message and set(spent) == {"large_deflection_check"}
    # the bug of the checks themselves is not a refused solve, and is not hidden
    monkeypatch.setattr(large_deflection, "estimate_large_deflection", refused(TypeError("a wrong argument")))
    with pytest.raises(TypeError):
        _small_strain.note_stretching(doc, SimpleNamespace(), np.zeros((3, 2)), {
            "youngs_modulus": 1.0, "poisson_ratio": 0.3, "prescribed_displacement": {}}, plane="stress")


@pytest.mark.parametrize("example, module, inner, values", [
    ("em_lossy_bead_axisymmetric", "em_electroquasistatic2d", "missing_reactance", "current"),
    ("plate_mindlin_square", "_plate_mesh_check", "_errors", "deflection")])
def test_shipped_documents_keep_their_answer_when_the_check_is_refused(monkeypatch, example, module, inner, values):
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / f"{example}.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    plain = run(Document.from_dict(data), verbose=False)
    monkeypatch.setattr(importlib.import_module(f"simcase.{module}"), inner, refused(REFUSALS[0]))
    result = run(Document.from_dict(data), verbose=False)

    def value(r):
        return np.asarray(getattr(r, values) if hasattr(r, values) else getattr(r.solved, values))
    assert np.array_equal(value(plain), value(result))
    assert not told(plain.doc) and len(told(result.doc)) == 1
