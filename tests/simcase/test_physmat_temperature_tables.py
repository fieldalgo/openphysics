# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady heat documents that name physmat's temperature tables (``physmat:<name>_vs_temperature``).

Checks registered before the implementation (never loosened):

- S1: a thermal.steady2d region document and a thermal.steady3d slab with "physmat:copper_vs_temperature"
  give the temperatures of the same documents with a local temperature_table of the same SI points:
  relative maximum difference <= 1e-12 (bit identity is recorded on Linux in the study, not asserted).
- S2: a 1D slab, L = 10 mm, insulated sides, 300 K and 600 K at the ends, k(T) = physmat's aluminum table
  (piecewise linear; its slope changes sign near 223 K and 400 K). Kirchhoff's transform gives the exact
  temperature: U(T) = int_300^T k dT is piecewise quadratic and U(T(x)) = (x / L) U(600 K). Three values
  were computed from the data file alone (rationals, no engine, no simcase) and pinned below before the
  first comparison; scipy's solve_bvp on k T' = q with the same table, stored below, agrees with them to
  relative 1e-6 (measured: <= 8e-16). Gate: nodal maximum error <= 1e-3 |T1 - T0| at h = 0.5 mm, 2D and 3D.
  The errors at h = 1 mm and 0.5 mm and the observed order are reported, not gated.
- S3: a prescribed temperature outside a physmat table's range is refused with E-DOMAIN, naming
  "physmat:<name>", the range and the temperature; a kind that takes only a constant thermal_conductivity
  refuses "physmat:<name>_vs_temperature" by name and never falls back to a constant.
  Registered, not met in one respect: the registration said "engine not called"; the refusal is galerkin's
  own check of the prescribed temperatures against each model's range, which runs inside the engine call
  before any assembly or solve (as for a local table), and simcase turns it into this E-DOMAIN.
- S4: the constant records still give the results they gave before this change (values computed on
  eb7b721, relative <= 1e-12); byte identity of the result arrays is recorded on Linux in the study.

Amendment: the registration named physmat's silicon table for S2; silicon's k(T) is not entered (a
single source, kept under not_entered), so S2 uses the aluminum table over 300-600 K. The change was made
before any S2 error was seen: the exact values were computed for the aluminum table and pinned first.

Follow-up (added after the structural-alloy stage 2 was accepted, not a registered check): the Inconel 718 record's
three properties enter one galerkin transient heat run together: k(T) as a ThermalConductivityModel over the
record's entered range 300-500 K (the compared part of the equation's 298-800 K), and rho c_p as a constant volumetric
heat capacity (the density is the 293 K value and c_p is taken at one chosen temperature, as the transient solve
takes a constant capacity). A run above 500 K is refused by physmat naming the record when the inputs are built from
it; an initial or prescribed temperature outside 300-500 K is refused by galerkin's ValueError, and c_p outside it by
physmat's OutOfRange. simcase's transient heat kinds read no library material, so the run goes through galerkin
directly.

S2 errors, measured: h = 1 mm and 0.5 mm, 2D 6.19e-3 and 3.31e-3 K (order 0.90), 3D 7.82e-3 and 7.26e-3 K
(order 0.11). Post hoc, at 0.25 mm: 2D 8.43e-4 K, 3D 1.73e-3 K (orders 0.5 -> 0.25 mm 1.97 and 2.07); a
constant k on the same meshes is exact to about 1e-12 K, so there is no assembly or quadrature floor. The
largest error sits near the cold end (304-318 K), where the table's slope changes at 298.2, 300 and 323.2 K:
a pre-asymptotic maximum-norm effect of the unstructured meshes around the table's kinks.
"""
import copy
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.thermal  # noqa: E402
import galerkin.thermal3d  # noqa: E402

import physmat  # noqa: E402
from physmat.dispersion import OutOfRange  # noqa: E402
from simcase import Document, DocumentError, examples, run  # noqa: E402

CU, AL = "physmat:copper_vs_temperature", "physmat:aluminum_vs_temperature"

# S2: the slab, its exact values (pinned before any comparison) and scipy's solve_bvp values (stored)
L_M, T0, T1 = 0.010, 300.0, 600.0
EXACT = {0.0: 300.0, 0.0025: 374.33208333333334, 0.005: 448.61680961209515, 0.0075: 523.7910961600877,
         0.010: 600.0}
SCIPY_SOLVE_BVP = {0.0025: 374.3320833333335, 0.005: 448.6168096120955, 0.0075: 523.7910961600876}   # 1.18.1

# S4: values computed on eb7b721 (before this change) from the same documents: the node at (10 mm, 2.5 mm)
BEFORE = {("physmat:silicon", "physmat:fr4_through_thickness"): (399.799120553966, 2973.015801302645),
          ("physmat:aluminum", "physmat:silicon"): (376.20578778134995, 563922.8295819951)}


def table_record(name):
    """The local temperature_table record of physmat's table ``name`` (its SI points)."""
    t = physmat.material(name).properties["thermal_conductivity"].value
    return {"model": "temperature_table", "temperature": {"unit": "K", "values": list(t.temperature)},
            "values": {"unit": "W/(m K)", "values": list(t.values)}}


def wall(copper, fr4, materials=None, left=400.0, right=300.0):
    """Two layers in 2D regions: 10 mm of ``copper`` on 20 mm of ``fr4``, temperatures at both ends."""
    return {"openphysics": "0.3", "name": "copper on FR-4",
            "geometry": {"length_unit": "mm", "depth": None,
                         "domain": {"xmin": 0.0, "xmax": 30.0, "ymin": 0.0, "ymax": 5.0},
                         "background": {"material": fr4},
                         "shapes": [{"name": "copper_layer", "type": "rect", "x": 0.0, "y": 0.0, "w": 10.0,
                                     "h": 5.0, "material": copper}]},
            "materials": materials or {},
            "physics": {"heat": {"type": "thermal.steady2d", "heat_source_density": "0 W/m^3",
                                 "prescribed_temperature": {"left": f"{left!r} K", "right": f"{right!r} K"}}},
            "mesh": {"element_size": "1 mm"}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


def slab(dim, size, material, materials=None, left=T0, right=T1):
    """A 10 mm slab with insulated sides and temperatures on its ends, in 2D regions or a 3D layer."""
    if dim == "2d":
        comp = {"dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}, "background": {"material": material},
                "features": []}
    else:
        comp = {"dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2},
                "background": {"material": None},
                "features": [{"name": "slab", "type": "layers", "z0": 0,
                              "layers": [{"name": "slab", "thickness": 2, "material": material}]}]}
    return {"openphysics": "0.3", "name": "k(T) slab", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": materials or {},
            "physics": {"h": {"type": f"thermal.steady{dim}",
                              "prescribed_temperature": {"left": f"{left} K", "right": f"{right} K"}}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def _relative(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    assert a.shape == b.shape
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


def test_s1_2d_regions_library_table_equals_the_local_table():
    library = run(Document.from_dict(wall(CU, "physmat:fr4_through_thickness")), verbose=False)
    local = run(Document.from_dict(wall("cu", "physmat:fr4_through_thickness",
                                        {"cu": {"thermal_conductivity": table_record(CU[8:])}})), verbose=False)
    np.testing.assert_array_equal(library.mesh.nodes, local.mesh.nodes)
    assert _relative(library.temperature, local.temperature) <= 1e-12
    assert _relative(library.heat_flux, local.heat_flux) <= 1e-12


def test_s1_3d_slab_library_table_equals_the_local_table():
    library = run(Document.from_dict(slab("3d", "1 mm", CU, left=400.0, right=300.0)), verbose=False)
    local = run(Document.from_dict(slab("3d", "1 mm", "cu", {"cu": {"thermal_conductivity": table_record(CU[8:])}},
                                        left=400.0, right=300.0)), verbose=False)
    assert _relative(library.temperature, local.temperature) <= 1e-12


def test_s1_the_summary_names_the_physmat_table():
    words = Document.from_dict(wall(CU, "physmat:fr4_through_thickness")).summary()
    assert "temperature table, 31 points, 150 to 1357.6 K, linear, not extrapolated" in words
    assert "Ho, C.Y., Powell, R.W. & Liley, P.E." in words


def exact(x):
    """The Kirchhoff solution of the aluminum slab at x (m), from the data file (float arithmetic)."""
    t = np.asarray(physmat.material(AL[8:]).properties["thermal_conductivity"].value.temperature)
    k = np.asarray(physmat.material(AL[8:]).properties["thermal_conductivity"].value.values)
    nodes = np.concatenate(([T0], t[(t > T0) & (t < T1)], [T1]))
    kn = np.interp(nodes, t, k)
    U = np.concatenate(([0.0], np.cumsum((kn[1:] + kn[:-1]) / 2 * np.diff(nodes))))
    target = x / L_M * U[-1]
    i = min(int(np.searchsorted(U, target, side="right")) - 1, len(nodes) - 2)
    a, ka = nodes[i], kn[i]
    slope = (kn[i + 1] - kn[i]) / (nodes[i + 1] - nodes[i])
    rhs = target - U[i]
    if slope == 0:
        return a + rhs / ka
    return a + 2 * rhs / (ka + math.sqrt(ka * ka + 2 * slope * rhs))


def test_s2_the_closed_form_is_the_pinned_one_and_scipy_agrees():
    for x, value in EXACT.items():
        assert exact(x) == pytest.approx(value, rel=1e-12)
    for x, value in SCIPY_SOLVE_BVP.items():
        assert value == pytest.approx(EXACT[x], rel=1e-6)


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_s2_aluminum_slab_against_the_kirchhoff_closed_form(dim, record_property):
    errors = []
    for size in ("1 mm", "0.5 mm"):
        r = run(Document.from_dict(slab(dim, size, AL)), verbose=False)
        x = np.asarray(r.mesh.nodes)[:, 0]
        T = np.asarray(r.temperature)
        errors.append(max(abs(float(t) - exact(float(xi))) for xi, t in zip(x, T)))
    order = math.log2(errors[0] / errors[1]) if errors[1] > 0 else float("inf")
    record_property("s2_errors_K", errors)
    record_property("s2_order", order)                     # reported, not gated (module docstring)
    print(f"S2 {dim}: errors {errors[0]:.4e} K, {errors[1]:.4e} K; order {order:.3f}")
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


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_s3_a_prescribed_temperature_outside_the_physmat_table_is_e_domain(dim):
    exc = _refusal(slab(dim, "1 mm", CU, left=300.0, right=1400.0))             # the table ends at 1357.6 K
    where = f"materials.{CU}.thermal_conductivity"
    assert ("E-DOMAIN", where) in _codes(exc), _codes(exc)
    words = str(exc)
    assert "covers 150 to 1357.6 K and is not extrapolated; a prescribed_temperature of 1400 K lies" in words, words
    assert f'"{CU}" is physmat\'s sourced table and is not extended' in words, words


def test_s3_a_prescribed_temperature_below_the_physmat_table_is_e_domain():
    exc = _refusal(wall(AL, "physmat:fr4_through_thickness", left=100.0, right=300.0))     # 100 K on the Al side
    assert ("E-DOMAIN", f"materials.{AL}.thermal_conductivity") in _codes(exc), _codes(exc)
    assert "covers 150 to 933.52 K" in str(exc)


CONSTANT_ONLY = ["joule_temperature_regions", "thermoelastic_regions"]


@pytest.mark.parametrize("example", CONSTANT_ONLY)
def test_s3_kinds_that_take_a_constant_k_refuse_a_physmat_table_by_name(example, monkeypatch):
    _no_engine(monkeypatch)
    doc = copy.deepcopy(examples.EXAMPLES[example])
    component = next(iter(doc["geometry"]["components"].values()))
    component["background"]["material"] = CU
    exc = _refusal(doc)
    assert CU in str(exc), str(exc)
    assert any(code in ("E-CONTRACT", "E-PROPERTY-MISSING", "E-MATERIAL-UNKNOWN") for code, _ in _codes(exc))


def test_s3_transient_heat_refuses_a_physmat_table_by_name():
    doc = slab("2d", "1 mm", CU, left=400.0, right=300.0)
    doc["physics"]["h"].update(type="thermal.transient2d")
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    assert ("E-CONTRACT", "geometry.components.c.background.material") in _codes(err.value), _codes(err.value)
    assert f'"{CU}": library properties for this physics are not supported' in str(err.value)


@pytest.mark.parametrize("pair", list(BEFORE))
def test_s4_constant_records_give_the_results_they_gave_before(pair):
    r = run(Document.from_dict(wall(*pair)), verbose=False)
    x = r.mesh.nodes
    i = int(np.argmin(np.hypot(x[:, 0] - 0.010, x[:, 1] - 0.0025)))
    temperature, mean_flux = BEFORE[pair]
    assert float(r.temperature[i]) == pytest.approx(temperature, rel=1e-12)
    assert float(np.mean(r.heat_flux[:, 0])) == pytest.approx(mean_flux, rel=1e-12)


# ---- Inconel 718 in a transient heat run (follow-up, not registered) -----------------------------------------

def _inconel_transient(initial, hot, capacity_at=400.0, check=True):
    """A small galerkin transient run with the record's k(T), rho and c_p. With ``check`` the record is first evaluated
    at the run's temperatures, as an input builder should, so a temperature outside the entered range is refused by
    physmat naming the record; without it galerkin's own range check refuses the run."""
    from galerkin.mesh3d import box_mesh
    from galerkin.thermal import ThermalConductivityModel
    from galerkin.transient_heat3d import solve_transient_heat_3d
    record = physmat.material("inconel_718_vs_temperature").properties
    k, cp, rho = record["thermal_conductivity"].value, record["specific_heat"].value, record["density"]
    if check:
        k([initial, hot]), cp([initial, hot])
    model = ThermalConductivityModel(lambda t: k(t), k.range_k, derivative=lambda t: k.printed(t)[1])
    capacity = rho(temperature=capacity_at) * float(cp(capacity_at))  # a constant: rho at 293 K, c_p at one T
    mesh = box_mesh(0.02, 0.01, 0.01, 4, 2, 2)
    hot_nodes = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    start = np.full(mesh.num_nodes, initial)
    start[hot_nodes] = hot
    return solve_transient_heat_3d(mesh, thermal_conductivity=model, volumetric_heat_capacity=capacity,
                                   time=np.linspace(0.0, 20.0, 5), initial_temperature=start,
                                   prescribed_temperature={int(n): hot for n in hot_nodes}), k.range_k


def test_inconel_718_record_runs_in_a_transient_heat_solve():
    result, range_k = _inconel_transient(350.0, 480.0)
    assert range_k == (300.0, 500.0)
    temperature = np.asarray(result.temperature)
    assert np.all(np.isfinite(temperature))
    assert temperature.min() >= 350.0 - 1e-9 and temperature.max() <= 480.0 + 1e-9
    assert temperature[-1].mean() > temperature[0].mean()                   # heat flows in from the hot face


def test_inconel_718_run_above_the_entered_range_is_refused_with_the_record_name():
    with pytest.raises(OutOfRange, match=r"inconel_718_vs_temperature\.thermal_conductivity: temperature 550 K outside "
                                         r"the entered range \[300, 500\] K"):
        _inconel_transient(350.0, 550.0)


@pytest.mark.parametrize("initial, hot, capacity_at, message", [
    (290.0, 400.0, 400.0, r"initial_temperature: thermal conductivity model 'all': temperature \[.*290\.0.*\] K "
                   r"outside \[300\.0, 500\.0\] K"),
    (400.0, 550.0, 400.0, r"prescribed_temperature 550\.0 K at node \d+ lies outside the range \[300\.0, 500\.0\] K "
                   r"of thermal conductivity model 'all'"),
    (400.0, 480.0, 290.0, r"inconel_718_vs_temperature\.specific_heat: temperature 290 K outside the entered range "
                          r"\[300, 500\] K"),                                       # physmat's own refusal
])
def test_inconel_718_record_outside_300_500_k_is_refused(initial, hot, capacity_at, message):
    with pytest.raises(ValueError, match=message):
        _inconel_transient(initial, hot, capacity_at, check=False)
