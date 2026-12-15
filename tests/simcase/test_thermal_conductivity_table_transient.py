# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A ``temperature_table`` thermal_conductivity (k(T)) in ``thermal.transient2d`` region documents and
``thermal.transient3d`` documents (the steady kinds: ``test_thermal_conductivity_table.py``).

Checks registered before the implementation (never loosened):

- K1: the transient region example with tables and a 3D slab with a table, run through ``run``, give the
  temperature history, bit for bit (SHA-256), of a direct engine call on the same mesh with the same other
  arguments and a model this test builds itself (linear interpolation, the interval slope as dk/dT).
- K2: a two-point table with one k on both points against the constant-k document: relative maximum
  difference of the temperature history <= 1e-10 (Newton against the linear step).
- K4: the kinds that still take a constant k refuse a table by name (``test_thermal_conductivity_table.py``
  holds those; the transient kinds now read it).
- K5: a temperature outside a table -> E-DOMAIN at materials.<m>.thermal_conductivity; a Newton
  non-convergence (stand-in engine) -> the nonlinear heat refusal at physics.<n>, E-DOMAIN, the code the
  steady kinds keep (registered E-CONTRACT: registered, not met for the code, as in the steady kinds).

K3 (the closed-form slab) is registered for the steady kinds only.
"""

import copy
import hashlib

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.transient_heat  # noqa: E402
import galerkin.transient_heat3d  # noqa: E402
from galerkin.thermal import HeatNewtonError, ThermalConductivityModel  # noqa: E402

from simcase import Document, DocumentError, examples, run  # noqa: E402

WIDE = {"steel": [[250, 900], [45, 30]], "insulation": [[250, 900], [0.5, 0.7]]}


def table(temperatures, values):
    return {"model": "temperature_table", "temperature": {"unit": "K", "values": list(temperatures)},
            "values": {"unit": "W/(m K)", "values": list(values)}}


def regions(tables=WIDE):
    """The transient region example (steel plate in insulation, heated, 300 K on two sides)."""
    doc = copy.deepcopy(examples.EXAMPLES["transient_thermal_regions"])
    for m, (t, k) in tables.items():
        doc["materials"][m]["thermal_conductivity"] = table(t, k)
    doc["results"]["save_fields"] = False
    return doc


def slab(k, flux="1e6 W/m^2"):
    """A 10 mm x 2 mm x 2 mm slab, 300 K at x0 and at the start, an inward flux at x1."""
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2},
            "background": {"material": None},
            "features": [{"name": "slab", "type": "layers", "z0": 0,
                          "layers": [{"name": "slab", "thickness": 2, "material": "slab"}]}]}
    return {"openphysics": "0.3", "name": "k(T) slab", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"slab": {"thermal_conductivity": copy.deepcopy(k),
                                   "volumetric_heat_capacity": "3.5e6 J/(m^3 K)"}},
            "physics": {"h": {"type": "thermal.transient3d", "initial_temperature": "300 K",
                              "prescribed_temperature": {"left": "300 K"}, "inward_heat_flux": {"right": flux}}},
            "mesh": {"element_size": "1 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.5, 1, 2, 4]}},
            "results": {"save_fields": False, "plots": False}}


SLAB_TABLE = [[250, 2000], [10, 30]]


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes()).hexdigest()


def own_model(temperatures, values):
    """This test's k(T): linear interpolation; dk/dT the interval slope (right interval at a point)."""
    t, k = np.asarray(temperatures, float), np.asarray(values, float)
    slope = np.diff(k) / np.diff(t)
    return ThermalConductivityModel(
        lambda T: np.interp(T, t, k),
        temperature_range=(float(t[0]), float(t[-1])),
        derivative=lambda T: slope[np.clip(np.searchsorted(t, T, side="right") - 1, 0, len(slope) - 1)])


def capture(monkeypatch, module, name):
    calls = []
    original = getattr(module, name)

    def spy(mesh, *args, **kwargs):
        calls.append((mesh, args, kwargs))
        return original(mesh, *args, **kwargs)
    monkeypatch.setattr(module, name, spy)
    return calls, original


def _material_of(doc, region):
    comp = next(iter(doc["geometry"]["components"].values())) if "components" in doc["geometry"] else doc["geometry"]
    for shape in comp.get("features", comp.get("shapes", [])):
        if shape["name"] == region:
            return shape["material"]
    return comp["background"]["material"]


def test_k1_2d_transient_bit_equal_to_a_direct_call_with_the_test_s_model(monkeypatch):
    calls, original = capture(monkeypatch, galerkin.transient_heat, "solve_transient_heat")
    doc = regions()
    result = run(Document.from_dict(doc), verbose=False)
    (mesh, args, kwargs), = calls
    given = kwargs["thermal_conductivity"]
    models = {}
    for r, value in given.items():
        assert isinstance(value, ThermalConductivityModel), r
        models[r] = own_model(*WIDE[_material_of(doc, r)])
    direct = original(mesh, *args, **{**kwargs, "thermal_conductivity": models})
    assert sha(result.temperature) == sha(direct.temperature)
    steps = result.summary()["newton_residuals"]
    print("2D transient Newton records", len(steps), "longest", max(len(s) for s in steps),
          "last residuals", [s[-1] for s in steps])


def test_k1_3d_transient_bit_equal_to_a_direct_call_with_the_test_s_model(monkeypatch):
    calls, original = capture(monkeypatch, galerkin.transient_heat3d, "solve_transient_heat_3d")
    result = run(Document.from_dict(slab(table(*SLAB_TABLE))), verbose=False)
    (mesh, args, kwargs), = calls
    given = kwargs["thermal_conductivity"]
    assert all(isinstance(v, ThermalConductivityModel) for v in given.values())
    direct = original(mesh, *args, **{**kwargs, "thermal_conductivity": {r: own_model(*SLAB_TABLE) for r in given}})
    assert sha(result.temperature) == sha(direct.temperature)
    summary = result.summary()
    steps = summary["newton_residuals"]
    assert len(steps) == len(summary["time"]["values"]) - 1
    assert summary["thermal_conductivity_model"]["slab"]["temperature_range"]["values"] == [250.0, 2000.0]
    print("3D transient Newton records", len(steps), "longest", max(len(s) for s in steps),
          "last residuals", [s[-1] for s in steps])


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_k2_an_equal_k_table_matches_the_constant_document(dim):
    if dim == "2d":
        constant = regions({})
        tabled = regions({"steel": [[250, 900], [45, 45]], "insulation": [[250, 900], [0.5, 0.5]]})
    else:
        constant, tabled = slab("14 W/(m K)"), slab(table([250, 2000], [14, 14]))
    a = np.asarray(run(Document.from_dict(constant), verbose=False).temperature)
    b = np.asarray(run(Document.from_dict(tabled), verbose=False).temperature)
    assert a.shape == b.shape
    assert np.max(np.abs(b - a)) / np.max(np.abs(a)) <= 1e-10


def test_k2_a_constant_document_has_no_table_summary_keys():
    summary = run(Document.from_dict(slab("14 W/(m K)")), verbose=False).summary()
    assert "thermal_conductivity_model" not in summary and "newton_residuals" not in summary


def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


def _refusal(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    return err.value


def test_k5_3d_a_newton_step_that_leaves_the_table_is_e_domain_at_the_material():
    """The flux heats the x1 end past 500 K; galerkin's Newton cannot keep the step inside the table and does
    not name the model, so the table material is named (the only one here)."""
    exc = _refusal(slab(table([300, 500], [10, 18])))
    assert ("E-DOMAIN", "materials.slab.thermal_conductivity") in _codes(exc)
    words = str(exc)
    assert "the temperature table covers 300 to 500 K and is not extrapolated; a Newton step leaves it" in words


def test_k5_2d_a_temperature_outside_the_table_is_e_domain_at_the_material():
    """The insulation (the background) reaches 304 K with constant k; its table stops at 302 K. galerkin wraps
    the step's error in its own step error, whose cause chain is read."""
    exc = _refusal(regions({"steel": [[250, 900], [45, 30]], "insulation": [[299, 302], [0.5, 0.7]]}))
    assert ("E-DOMAIN", "materials.insulation.thermal_conductivity") in _codes(exc), _codes(exc)
    assert "the temperature table covers 299 to 302 K and is not extrapolated" in str(exc)


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_k5_a_newton_non_convergence_is_the_nonlinear_heat_refusal(dim, monkeypatch):
    """A stand-in engine raises galerkin's HeatNewtonError with no material cause; a real
    non-convergence of a table document is not produced here."""
    def stand_in(mesh, *args, **kwargs):
        raise HeatNewtonError("stand-in: residual did not fall", [1.0, 0.5, 0.4], temperature=np.zeros(3))
    if dim == "2d":
        monkeypatch.setattr(galerkin.transient_heat, "solve_transient_heat", stand_in)
        doc, where = regions(), "physics.heat1"
    else:
        monkeypatch.setattr(galerkin.transient_heat3d, "solve_transient_heat_3d", stand_in)
        doc, where = slab(table(*SLAB_TABLE)), "physics.h"
    exc = _refusal(doc)
    assert ("E-DOMAIN", where) in _codes(exc)
    words = str(exc)
    assert "does not converge" in words and "2 Newton iterations" in words
    assert "check the thermal_conductivity tables" in words


def test_k5_2d_a_newton_failure_inside_the_engine_s_step_error_is_the_nonlinear_heat_refusal(monkeypatch):
    """galerkin's 2D transient solve raises its step error with the Newton failure as the cause (stand-in)."""
    def stand_in(mesh, *args, **kwargs):
        newton = HeatNewtonError("stand-in: residual did not fall", [1.0, 0.5, 0.4], temperature=np.zeros(3))
        raise RuntimeError("transient heat failed at time index 2, time=30.0") from newton
    monkeypatch.setattr(galerkin.transient_heat, "solve_transient_heat", stand_in)
    exc = _refusal(regions())
    assert ("E-DOMAIN", "physics.heat1") in _codes(exc)
    assert "2 Newton iterations" in str(exc) and "check the thermal_conductivity tables" in str(exc)
