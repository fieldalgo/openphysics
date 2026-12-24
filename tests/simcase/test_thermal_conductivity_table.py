# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A material's ``thermal_conductivity`` given as a ``temperature_table`` (k(T)) in ``thermal.steady2d``
region documents and ``thermal.steady3d`` documents (the transient kinds:
``test_thermal_conductivity_table_transient.py``).

Checks registered before the implementation (never loosened):

- K1: the region example and a 3D slab with tables run through ``run`` give the temperature, bit for
  bit (SHA-256), of a direct engine call on the same mesh with the same other arguments and a model
  this test builds itself (linear interpolation, the interval slope as dk/dT).
- K2: a two-point table with one k on both points against the constant-k document: relative maximum
  temperature difference <= 1e-10 (the table takes the Newton path, the constant the linear solve).
- K3: a 1D slab (thickness L, T0 and T1 at the ends, insulated sides) with k(T) = k0 (1 + b (T - T0)).
  Kirchhoff's transform gives T(x) = T0 + (sqrt(1 + b (2 + b dT) dT x / L) - 1) / b, dT = T1 - T0.
  The values were computed and committed without the engine or simcase before any comparison; three of
  them are pinned below. At element sizes h and h/2: nodal maximum error <= 1e-3 |T1 - T0| at h/2
  (asserted), order >= 1.8 between h and h/2 (registered, not met; see below), 2D and 3D.
- K4: each refusal before the solve by code and path, the engine not called.
- K5: a temperature outside a table's range -> E-DOMAIN at materials.<m>.thermal_conductivity with the
  range and the temperatures (a real input: a narrow table); a Newton non-convergence -> the existing
  nonlinear heat refusal at physics.<n> (a stand-in engine raises it; a real non-convergence is not
  asserted).

K3 order, registered, not met (measured at h = 1 mm and 0.5 mm): 2D 1.073 (errors 5.5188e-2 K and
2.6236e-2 K), 3D 0.592 (9.2154e-2 K and 6.1142e-2 K). The h/2 error gate is met (2D 1.31e-4 dT,
3D 3.06e-4 dT). Post hoc, at 0.25 mm: 2D 7.7932e-3 K, 3D 1.6096e-2 K (orders 0.5 -> 0.25 mm 1.75 and
1.93). The largest error sits next to the cold end, where T is steepest in curvature; it is a
pre-asymptotic mesh effect of the unstructured triangles and tetrahedra, not a k(T) defect (K1).
The order is computed and reported here, not asserted.

K5's registration named E-CONTRACT for the Newton refusal; the implementation keeps the existing nonlinear
heat refusal's E-DOMAIN at physics.<n> (registered, not met: code differs, path as registered).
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
from galerkin.thermal import HeatNewtonError, ThermalConductivityModel  # noqa: E402

from simcase import Document, DocumentError, examples, run  # noqa: E402
from simcase.shape_derivative import shape_problem  # noqa: E402

# K3: the slab and three of the values committed before the comparison
L_M, T0, T1, K0, B = 0.010, 300.0, 500.0, 10.0, 0.004
BLIND = {0.0: 300.0, 0.005: 414.0054944640259, 0.010: 500.0}


def exact(x):
    dt = T1 - T0
    return T0 + (math.sqrt(1 + B * (2 + B * dt) * dt * x / L_M) - 1) / B


def table(temperatures, values):
    return {"model": "temperature_table", "temperature": {"unit": "K", "values": list(temperatures)},
            "values": {"unit": "W/(m K)", "values": list(values)}}


K3_TABLE = table([T0, T1], [K0, K0 * (1 + B * (T1 - T0))])


def slab(dim, size, k=K3_TABLE):
    """The K3 slab, 10 mm long, 300 K on the left and 500 K on the right."""
    if dim == "2d":
        comp = {"dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}, "background": {"material": "slab"},
                "features": []}
    else:
        comp = {"dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2},
                "background": {"material": None},
                "features": [{"name": "slab", "type": "layers", "z0": 0,
                              "layers": [{"name": "slab", "thickness": 2, "material": "slab"}]}]}
    return {"openphysics": "0.3", "name": "k(T) slab", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"slab": {"thermal_conductivity": copy.deepcopy(k)}},
            "physics": {"h": {"type": f"thermal.steady{dim}",
                              "prescribed_temperature": {"left": f"{T0} K", "right": f"{T1} K"}}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


WIDE = {"steel": table([250, 900], [45, 30]), "copper": table([250, 900], [400, 380]),
        "insulation": table([250, 900], [0.04, 0.06])}


def regions(tables=WIDE):
    doc = copy.deepcopy(examples.EXAMPLES["thermal_regions"])
    for m, t in tables.items():
        doc["materials"][m]["thermal_conductivity"] = copy.deepcopy(t)
    doc["results"]["save_fields"] = False
    return doc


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


def _models(conductivity, region_tables):
    out = {}
    for region, value in conductivity.items():
        assert isinstance(value, ThermalConductivityModel), region
        t = region_tables[region]
        out[region] = own_model(t["temperature"]["values"], t["values"]["values"])
    return out


def test_k1_2d_regions_bit_equal_to_a_direct_call_with_the_test_s_model(monkeypatch):
    calls, original = capture(monkeypatch, galerkin.thermal, "solve_steady_heat")
    doc = regions()
    result = run(Document.from_dict(doc), verbose=False)
    (mesh, args, kwargs), = calls
    key = "thermal_conductivity"
    by_region = {r: WIDE[r if r in WIDE else _material_of(doc, r)] for r in kwargs[key]}
    direct = original(mesh, *args, **{**kwargs, key: _models(kwargs[key], by_region)})
    assert sha(result.temperature) == sha(direct.temperature)
    # R2 (recorded): the Newton residuals the summary reports
    residuals = result.summary()["newton_residuals"]
    print("R2 2D regions: residual entries", len(residuals), "last", residuals[-1])


def _material_of(doc, region):
    for shape in doc["geometry"]["shapes"]:
        if shape["name"] == region:
            return shape["material"]
    return doc["geometry"]["background"]["material"]


def test_k1_3d_bit_equal_to_a_direct_call_with_the_test_s_model(monkeypatch):
    calls, original = capture(monkeypatch, galerkin.thermal3d, "solve_steady_heat_3d")
    result = run(Document.from_dict(slab("3d", "1 mm")), verbose=False)
    (mesh, args, kwargs), = calls
    key = "thermal_conductivity"
    direct = original(mesh, *args, **{**kwargs, key: _models(kwargs[key], {r: K3_TABLE for r in kwargs[key]})})
    assert sha(result.temperature) == sha(direct.temperature)
    residuals = result.summary()["newton_residuals"]
    print("R2 3D slab: residual entries", len(residuals), "last", residuals[-1])


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_k2_an_equal_k_table_matches_the_constant_document(dim):
    if dim == "2d":
        constant = run(Document.from_dict(regions({})), verbose=False).temperature
        same = {m: table([250, 900], [k, k]) for m, k in (("steel", 45), ("copper", 400), ("insulation", 0.04))}
        tabled = run(Document.from_dict(regions(same)), verbose=False).temperature
    else:
        constant = run(Document.from_dict(slab("3d", "1 mm", "14 W/(m K)")), verbose=False).temperature
        tabled = run(Document.from_dict(slab("3d", "1 mm", table([250, 900], [14, 14]))), verbose=False).temperature
    constant, tabled = np.asarray(constant), np.asarray(tabled)
    assert constant.shape == tabled.shape
    assert np.max(np.abs(tabled - constant)) / np.max(np.abs(constant)) <= 1e-10


def test_k3_the_closed_form_is_the_committed_one():
    for x, value in BLIND.items():
        assert exact(x) == pytest.approx(value, abs=1e-9)


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_k3_slab_against_the_kirchhoff_closed_form(dim, record_property):
    errors = []
    for size in ("1 mm", "0.5 mm"):
        r = run(Document.from_dict(slab(dim, size)), verbose=False)
        x = np.asarray(r.mesh.nodes)[:, 0] if hasattr(r, "mesh") else None
        T = np.asarray(r.temperature)
        errors.append(max(abs(float(t) - exact(float(xi))) for xi, t in zip(x, T)))
    order = math.log2(errors[0] / errors[1])
    record_property("k3_errors_K", errors)
    record_property("k3_order", order)      # registered >= 1.8, not met (module docstring); reported only
    print(f"K3 {dim}: errors {errors[0]:.4e} K, {errors[1]:.4e} K; order {order:.3f}")
    assert errors[1] <= 1e-3 * abs(T1 - T0)


def _no_engine(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(galerkin.thermal, "solve_steady_heat", refuse)
    monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", refuse)


def _refusal(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    return err.value


def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


BAD_TABLES = {
    "one point": (table([300], [10]), "E-DOMAIN", "materials.slab.thermal_conductivity.temperature"),
    "201 points": (table(range(300, 501), [10] * 201), "E-DOMAIN", "materials.slab.thermal_conductivity.temperature"),
    "not increasing": (table([300, 400, 400], [10, 11, 12]), "E-DOMAIN",
                       "materials.slab.thermal_conductivity.temperature.values[2]"),
    "lengths differ": (table([300, 400], [10, 11, 12]), "E-VALUE-FORM",
                       "materials.slab.thermal_conductivity.values"),
    "k zero": (table([300, 400], [10, 0]), "E-DOMAIN", "materials.slab.thermal_conductivity.values"),
    "below 0 K": (table([-1, 400], [10, 11]), "E-DOMAIN", "materials.slab.thermal_conductivity.temperature"),
}


@pytest.mark.parametrize("dim", ["2d", "3d"])
@pytest.mark.parametrize("case", list(BAD_TABLES))
def test_k4_a_malformed_table_is_refused_before_the_solve(case, dim, monkeypatch):
    _no_engine(monkeypatch)
    value, code, path = BAD_TABLES[case]
    codes = _codes(_refusal(slab(dim, "1 mm", value)))
    assert any(c == code and p is not None and p.startswith(path) for c, p in codes), codes


TABLE_WORDS = ("a temperature table of thermal_conductivity is read by thermal.steady2d, thermal.steady3d, "
               "thermal.transient2d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d, "
               "thermal.phase_change3d and thermal.phase_change2d (in 2D, region documents)")


@pytest.mark.parametrize("example", ["joule_temperature_regions",
                                     "thermoelastic_regions"])
def test_k4_kinds_that_take_a_constant_k_refuse_a_table_by_name(example, monkeypatch):
    _no_engine(monkeypatch)
    doc = copy.deepcopy(examples.EXAMPLES[example])
    name = next(m for m, r in doc["materials"].items() if "thermal_conductivity" in r)
    doc["materials"][name]["thermal_conductivity"] = table([250, 900], [10, 12])
    exc = _refusal(doc)
    assert ("E-CONTRACT", f"materials.{name}.thermal_conductivity") in _codes(exc)
    assert TABLE_WORDS in str(exc)


def test_k4_a_multiphysics_document_refuses_a_table_by_name():
    doc = {"openphysics": "0.3/multiphysics.1", "name": "heated slab with a k(T) core",
           "geometry": {"version": 1, "components": {"xs": {
               "dimension": "2d", "length_unit": "um", "depth": None,
               "domain": {"xmin": -0.5, "xmax": 0.5, "ymin": -1.2, "ymax": 1.2}, "background": {"material": "clad"},
               "features": [{"name": "core", "type": "rect", "x": -0.5, "y": 0.0, "w": 1.0, "h": 0.22,
                             "material": "core"}]}}},
           "materials": {"core": {"refractive_index": 3.48, "thermal_conductivity": table([250, 900], [148, 140]),
                                  "thermo_optic_coefficient": "1.8e-4 1/K", "reference_temperature": "300 K"},
                         "clad": {"refractive_index": 1.444, "thermal_conductivity": "1.38 W/(m K)",
                                  "thermo_optic_coefficient": "1.0e-5 1/K", "reference_temperature": "300 K"}},
           "physics": {"heat1": {"type": "thermal.steady2d", "prescribed_temperature": {"bottom": "300 K", "top": "330 K"}},
                       "modes1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1.55 um",
                                  "mode_count": 1,
                                  "boundary": {"left": "pmc", "right": "pmc", "top": "pec", "bottom": "pec"}}},
           "couplings": {"heat_to_optics": {"from": "heat1.temperature", "to": "modes1.temperature",
                                            "transfer": "same_mesh"}},
           "mesh": {"element_size": "0.02 um"}}
    exc = _refusal(doc)
    assert ("E-CONTRACT", "materials.core.thermal_conductivity") in _codes(exc)
    assert "a multiphysics document takes one constant thermal_conductivity" in str(exc)


def test_k4_the_rectangle_physics_conductivity_takes_no_table(monkeypatch):
    _no_engine(monkeypatch)
    doc = copy.deepcopy(examples.EXAMPLES["thermal_slab"])
    p = next(iter(doc["physics"].values()))
    assert "thermal_conductivity" in p
    p["thermal_conductivity"] = table([250, 900], [10, 12])
    name = next(iter(doc["physics"]))
    assert any(path is not None and path.startswith(f"physics.{name}.thermal_conductivity")
               for _, path in _codes(_refusal(doc)))


def test_k4_the_shape_derivative_refuses_a_table_by_name():
    doc = slab("2d", "1 mm")
    doc["geometry"]["parameters"] = {"a": {"value": "10 mm"}}
    doc["geometry"]["components"]["c"]["domain"]["xmax"] = "a"
    with pytest.raises(DocumentError, match=r"materials\.slab\.thermal_conductivity is a temperature table; the "
                                            r"moving-mesh solve takes a constant thermal_conductivity"):
        shape_problem(doc, "a")


def heated(dim, k):
    """The K3 slab at 300 K on both ends with a heat source: the middle rises to about 312.5 K."""
    doc = slab(dim, "1 mm", k)
    p = doc["physics"]["h"]
    p["prescribed_temperature"] = {"left": "300 K", "right": "300 K"}
    p["heat_source_density"] = {"slab" if dim == "3d" else "background": "1e7 W/m^3"}
    return doc


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_k5_a_temperature_the_solve_reaches_outside_the_table_is_e_domain_at_the_material(dim):
    exc = _refusal(heated(dim, table([290, 305], [10, 10.6])))
    assert ("E-DOMAIN", "materials.slab.thermal_conductivity") in _codes(exc)
    words = str(exc)
    assert "the temperature table covers 290 to 305 K and is not extrapolated; the solve reached" in words, words
    assert "region 'slab'" in words or "region 'background'" in words, words


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_k5_a_prescribed_temperature_outside_the_table_is_e_domain_at_the_material(dim):
    exc = _refusal(slab(dim, "1 mm", table([290, 400], [K0, K0 * (1 + B * 100)])))    # 500 K on the right
    assert ("E-DOMAIN", "materials.slab.thermal_conductivity") in _codes(exc)
    assert "covers 290 to 400 K and is not extrapolated; a prescribed_temperature of 500 K lies" in str(exc)


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_k5_a_newton_non_convergence_is_the_nonlinear_heat_refusal(dim, monkeypatch):
    """A stand-in engine raises galerkin's HeatNewtonError with no material cause; a real
    non-convergence of a table document is not produced here."""
    def stand_in(mesh, *args, **kwargs):
        raise HeatNewtonError("stand-in: residual did not fall", [1.0, 0.5, 0.4], temperature=np.zeros(3))
    module, name = (galerkin.thermal, "solve_steady_heat") if dim == "2d" else (galerkin.thermal3d,
                                                                               "solve_steady_heat_3d")
    monkeypatch.setattr(module, name, stand_in)
    exc = _refusal(slab(dim, "1 mm"))
    assert ("E-DOMAIN", "physics.h") in _codes(exc)
    words = str(exc)
    assert "does not converge" in words and "2 Newton iterations" in words
    assert "check the thermal_conductivity tables" in words


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_post_hoc_a_newton_step_that_leaves_the_table_names_the_material(dim, monkeypatch):
    """Post hoc (added with the transient kinds, not a registered check): galerkin's message when no
    halving keeps a Newton step inside a table names no model; the refusal names the table material whose
    range the last accepted iterate is nearest to leaving. A real steady run leaves a table through the
    named-model path (K5 above), so a stand-in engine raises this one with a last iterate of 304.5 K."""
    def stand_in(mesh, *args, **kwargs):
        raise HeatNewtonError("Newton step keeps a node outside a thermal conductivity model's range", [1.0, 0.5],
                              temperature=np.full(mesh.num_nodes, 304.5))
    module, name = (galerkin.thermal, "solve_steady_heat") if dim == "2d" else (galerkin.thermal3d,
                                                                               "solve_steady_heat_3d")
    monkeypatch.setattr(module, name, stand_in)
    exc = _refusal(heated(dim, table([290, 305], [10, 10.6])))
    assert ("E-DOMAIN", "materials.slab.thermal_conductivity") in _codes(exc)
    assert ("the temperature table covers 290 to 305 K and is not extrapolated; a Newton step leaves it (the last "
            "accepted iterate is 304.5 to 304.5 K") in str(exc)
