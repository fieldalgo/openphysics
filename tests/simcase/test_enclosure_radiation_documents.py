# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``enclosure_radiation`` (radiation exchange between surfaces) in ``thermal.steady2d`` planar region
documents and ``thermal.steady3d`` documents. The physics of the exchange is validated in galerkin
(``tests/galerkin/test_enclosure_radiation*.py``); these are checks of the document route.

Registered before the implementation (never loosened):

- E1: a 2D planar document (two strips facing across a gap) and a 3D document (a box with a cavity)
  run through ``run`` give the temperature, bit for bit (SHA-256), of a direct engine call on the same
  mesh with the same other arguments and the ``enclosure_radiation={tag: (emissivity, ambient)}`` this
  test builds itself.
- E2: every emissivity 0 gives the temperature, bit for bit, of the document without the key.
- E4: refused, before the solve: an axisymmetric component; the transient kinds; the same boundary in
  ``radiation`` and ``enclosure_radiation``; an emissivity outside [0, 1]; an ambient temperature at or
  below 0 K; more listed 3D faces than the limit (the limit lowered in the test); an unknown boundary
  name. Also refused: a rectangle document. (Thermal contact: simcase's 3D documents have no such key.)

Recorded, not asserted (the expectation written before the run): R1, the crossed-strings view factor.
Two black strips of width w facing across a gap d (d/w = 0.1), the surroundings at 1 K:
F21 = (T2^4 - q2 / (w sigma)) / T1^4 against Hottel's sqrt(1 + (d/w)^2) - d/w = 0.904988; expected within
1 %. Measured at 2 mm: 0.904988, 2.2e-9 relative.
"""

import copy
import hashlib
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.thermal  # noqa: E402
import galerkin.thermal3d  # noqa: E402

from simcase import Document, DocumentError, run  # noqa: E402
from simcase import thermal3d  # noqa: E402

SIGMA = 5.670374419e-8


def strips(emissivity=1.0, ambient="1 K", key="enclosure_radiation", size="2 mm"):
    """Two 2 mm strips, 100 mm wide, facing across a 10 mm gap (a void feature), 1000 K and 500 K on their
    outer faces; the void's boundary ``outer`` is both facing faces."""
    return {"openphysics": "0.3", "name": "strips",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 14}, "background": {"material": "m"},
                "features": [{"name": "gap", "type": "rect", "x": 0, "y": 2, "w": 100, "h": 10, "material": None}]}}},
            "materials": {"m": {"thermal_conductivity": "1e5 W/(m K)"}},
            "physics": {"h": {"type": "thermal.steady2d",
                              "prescribed_temperature": {"bottom": "1000 K", "top": "500 K"},
                              key: {"outer": {"emissivity": emissivity, "ambient_temperature": ambient}}}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def cavity(emissivity=0.8, ambient="300 K", key="enclosure_radiation", size="2 mm"):
    """A 10 mm cube with a 4 mm cubic cavity, heated, 300 K on z0; the cavity's faces exchange."""
    return {"openphysics": "0.3", "name": "cavity",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
                "background": {"material": "m"},
                "features": [{"name": "cav", "type": "box", "xmin": 3, "xmax": 7, "ymin": 3, "ymax": 7, "zmin": 3,
                              "zmax": 7, "material": None}],
                "selections": {"cavity": {"boundary": {"feature": "cav"}}}}}},
            "materials": {"m": {"thermal_conductivity": "0.5 W/(m K)"}},
            "physics": {"h": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
                              "heat_source_density": "1e7 W/m^3",
                              key: {"cavity": {"emissivity": emissivity, "ambient_temperature": ambient}}}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes()).hexdigest()


def capture(monkeypatch, module, name):
    calls = []
    original = getattr(module, name)

    def spy(mesh, *args, **kwargs):
        calls.append((mesh, args, kwargs))
        return original(mesh, *args, **kwargs)
    monkeypatch.setattr(module, name, spy)
    return calls, original


def _no_engine(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(galerkin.thermal, "solve_steady_heat", refuse)
    monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", refuse)


def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


def _refusal(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    return err.value


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_e1_bit_equal_to_a_direct_call(dim, monkeypatch):
    if dim == "2d":
        calls, original = capture(monkeypatch, galerkin.thermal, "solve_steady_heat")
        doc, own = strips(), {"outer": (1.0, 1.0)}
    else:
        calls, original = capture(monkeypatch, galerkin.thermal3d, "solve_steady_heat_3d")
        doc, own = cavity(), {"cavity": (0.8, 300.0)}
    result = run(Document.from_dict(doc), verbose=False)
    (mesh, args, kwargs), = calls
    assert set(kwargs["enclosure_radiation"]) == set(own)
    direct = original(mesh, *args, **{**kwargs, "enclosure_radiation": own})
    assert sha(result.temperature) == sha(direct.temperature)


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_e2_every_emissivity_zero_is_the_document_without_the_key(dim):
    doc = strips(0.0) if dim == "2d" else cavity(0.0)
    without = copy.deepcopy(doc)
    del without["physics"]["h"]["enclosure_radiation"]
    a = run(Document.from_dict(doc), verbose=False).temperature
    b = run(Document.from_dict(without), verbose=False).temperature
    assert sha(a) == sha(b)


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_summary_reports_the_inputs_and_the_total_rate_post_hoc(dim):
    """Post hoc (not a registered check): the summary carries the inputs and the total outward exchange,
    and the heat balance counts it."""
    s = run(Document.from_dict(strips() if dim == "2d" else cavity()), verbose=False).summary()
    field = "outward_enclosure_radiative_heat_rate" + ("_per_depth" if dim == "2d" else "")
    assert field in s and "enclosure_radiation" in s
    assert s["relative_conservation_residual"]["value"] <= 1e-12


def test_r1_crossed_strings_view_factor_is_recorded(record_property):
    r = run(Document.from_dict(strips()), verbose=False)
    x, T = np.asarray(r.node_coordinates), np.asarray(r.temperature)
    q = np.asarray(r.solution.outward_enclosure_radiative_heat_rate_per_depth)
    upper, lower = np.isclose(x[:, 1], 0.012), np.isclose(x[:, 1], 0.002)
    f21 = (T[upper].mean() ** 4 - q[upper].sum() / (0.1 * SIGMA)) / T[lower].mean() ** 4
    hottel = math.sqrt(1 + 0.1 ** 2) - 0.1
    record_property("R1_F21", float(f21))
    record_property("R1_relative", float(f21 / hottel - 1))
    print(f"R1: F21 {f21:.6f}, Hottel {hottel:.6f}, relative {f21 / hottel - 1:.2e}")


def axisymmetric():
    doc = strips()
    comp = doc["geometry"]["components"]["c"]
    comp["dimension"] = "axisymmetric"
    del comp["depth"]
    comp["domain"] = {"xmin": 1, "xmax": 101, "ymin": 0, "ymax": 14}
    doc["geometry"]["components"]["c"]["features"][0]["x"] = 1
    return doc


def transient2d():
    doc = strips()
    p = doc["physics"]["h"]
    p["type"] = "thermal.transient2d"
    p["initial_temperature"] = "500 K"
    p["prescribed_temperature"] = {"bottom": "500 K", "top": "500 K"}
    doc["materials"]["m"]["volumetric_heat_capacity"] = "3e6 J/(m^3 K)"
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    return doc


def transient3d():
    doc = cavity()
    p = doc["physics"]["h"]
    p["type"] = "thermal.transient3d"
    p["initial_temperature"] = "300 K"
    doc["materials"]["m"]["volumetric_heat_capacity"] = "3e6 J/(m^3 K)"
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    return doc


def rectangle():
    return {"openphysics": "0.3", "name": "rectangle",
            "geometry": {"length_unit": "mm", "depth": "1 m", "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}},
            "physics": {"h": {"type": "thermal.steady2d", "thermal_conductivity": "2 W/(m K)",
                              "prescribed_temperature": {"left": "300 K"},
                              "enclosure_radiation": {"top": {"emissivity": 0.5, "ambient_temperature": "300 K"}}}},
            "mesh": {"subdivision_count": [4, 2]}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def both(doc_fn, key):
    doc = doc_fn()
    p = doc["physics"]["h"]
    p["radiation"] = {key: {"emissivity": 0.5, "ambient_temperature": "300 K"}}
    return doc


def with_entry(doc_fn, key, **entry):
    doc = doc_fn()
    p = doc["physics"]["h"]
    p["enclosure_radiation"][key].update(entry)
    return doc


def unknown(doc_fn, key):
    doc = doc_fn()
    p = doc["physics"]["h"]
    p["enclosure_radiation"] = {"nowhere": p["enclosure_radiation"].pop(key)}
    return doc


REFUSALS = {
    "axisymmetric": (axisymmetric, "E-CONTRACT", "physics.h.enclosure_radiation"),
    "transient2d region": (transient2d, "E-CONTRACT", "physics.h.enclosure_radiation"),
    "transient3d": (transient3d, "E-CONTRACT", "physics.h.enclosure_radiation"),
    "rectangle": (rectangle, "E-CONTRACT", "physics.h.enclosure_radiation"),
    "2d radiation and enclosure": (lambda: both(strips, "outer"), "E-CONTRACT", "physics.h.enclosure_radiation.outer"),
    "3d radiation and enclosure": (lambda: both(cavity, "cavity"), "E-CONTRACT",
                                   "physics.h.enclosure_radiation.cavity"),
    "2d emissivity above 1": (lambda: with_entry(strips, "outer", emissivity=1.5), "E-DOMAIN",
                              "physics.h.enclosure_radiation.outer.emissivity"),
    "3d emissivity below 0": (lambda: with_entry(cavity, "cavity", emissivity=-0.1), "E-DOMAIN",
                              "physics.h.enclosure_radiation.cavity.emissivity"),
    "2d ambient 0 K": (lambda: with_entry(strips, "outer", ambient_temperature="0 K"), "E-DOMAIN",
                       "physics.h.enclosure_radiation.outer.ambient_temperature"),
    "3d ambient below 0 K": (lambda: with_entry(cavity, "cavity", ambient_temperature="-5 K"), "E-DOMAIN",
                             "physics.h.enclosure_radiation.cavity.ambient_temperature"),
    "2d unknown boundary": (lambda: unknown(strips, "outer"), "E-SELECTION-UNKNOWN",
                            "physics.h.enclosure_radiation.nowhere"),
    "3d unknown boundary": (lambda: unknown(cavity, "cavity"), "E-SELECTION-UNKNOWN",
                            "physics.h.enclosure_radiation.nowhere"),
}


@pytest.mark.parametrize("case", list(REFUSALS))
def test_e4_refused_before_the_solve(case, monkeypatch):
    _no_engine(monkeypatch)
    doc_fn, code, path = REFUSALS[case]
    codes = _codes(_refusal(doc_fn()))
    assert any(p is not None and p.startswith(path) and (code is None or c == code) for c, p in codes), codes


def test_e4_the_3d_face_limit_is_refused_before_the_solve(monkeypatch):
    _no_engine(monkeypatch)
    monkeypatch.setattr(thermal3d, "MAXIMUM_ENCLOSURE_FACES", 10)
    exc = _refusal(cavity())
    assert ("E-DOMAIN", "physics.h.enclosure_radiation") in _codes(exc)
    assert "radiation exchange takes at most 10" in str(exc)


def test_an_empty_object_is_an_absent_key():
    doc = strips()
    doc["physics"]["h"]["enclosure_radiation"] = {}
    without = strips()
    del without["physics"]["h"]["enclosure_radiation"]
    a = run(Document.from_dict(doc), verbose=False)
    b = run(Document.from_dict(without), verbose=False)
    assert sha(a.temperature) == sha(b.temperature)
    assert "outward_enclosure_radiative_heat_rate_per_depth" not in a.summary()


def test_the_balance_note_is_that_of_the_last_run(monkeypatch):
    """galerkin's EnclosureBalanceWarning is the W-ENCLOSURE-BALANCE of the result, at the key, and not also a Python
    warning. The leak is made: 1 % of every view factor of an exact cavity is taken away.

    A run solves a copy, the result's own document. Running that document again keeps one note while it leaks and
    none after a silent run, also when the key is gone; the first result keeps its note, and every document its other
    diagnostics in an append-only list."""
    import warnings

    import galerkin._enclosure_radiation3d as engine
    from simcase.diagnostics import DiagnosticList
    original = engine.view_factor_areas
    leak = [0.99]
    monkeypatch.setattr(engine, "view_factor_areas", lambda *args, **kwargs: leak[0]*original(*args, **kwargs))

    def notes(result):
        assert type(result.doc.diagnostics) is DiagnosticList
        codes = [d["code"] for d in result.summary()["diagnostics"]]
        assert "I-MESH-ESTIMATE" in codes
        return codes.count("W-ENCLOSURE-BALANCE")
    with warnings.catch_warnings():
        warnings.simplefilter("error", galerkin.thermal3d.EnclosureBalanceWarning)
        first = run(Document.from_dict(cavity(size="4 mm")), verbose=False)
    note = [d for d in first.doc.diagnostics if d.code == "W-ENCLOSURE-BALANCE"][0]
    assert note.path == "physics.h.enclosure_radiation" and note.severity == "warning"
    assert "enclose a cavity without an opening" in note.message
    second = run(first.doc, verbose=False)
    assert (notes(first), notes(second)) == (1, 1)
    leak[0] = 1.0
    assert notes(run(second.doc, verbose=False)) == 0
    assert (notes(first), notes(second)) == (1, 1)
    del second.doc.data["physics"]["h"]["enclosure_radiation"]          # read again by the next run
    assert notes(run(second.doc, verbose=False)) == 0
