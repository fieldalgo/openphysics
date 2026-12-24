# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A local material's property written as ``"physmat:<record>"`` (a physmat temperature table) in heat documents.

``"thermal_conductivity": "physmat:aluminum_vs_temperature"`` in a local record reads the record's own table (its
printed points, linear between them, not extrapolated), where the physics reads a table of thermal_conductivity:
thermal.steady2d (region documents), thermal.steady3d, thermal.transient2d (region documents) and
thermal.transient3d. The record states its other properties itself (a transient record its constant
volumetric_heat_capacity, which no physmat table gives as one number).

Checks registered before the implementation (never loosened; registration, amendment 1 and amendment 2):

- T1: thermal.transient2d and thermal.transient3d slabs, written once in mm and degC, with the reference give the
  temperatures of the same documents with an inline local temperature_table of the same SI points: relative
  maximum difference <= 1e-12 at every saved time.
- T2: the S2 slab of test_physmat_temperature_tables.py (L = 10 mm, aluminum k(T)), starting at 300 K and run to
  20 s (5 L^2 c / k_min = 5.77 s, c = 2.4e6 J/(m^3 K)). Its steady state is S2's Kirchhoff profile, whose pinned
  values are the exact reference. Gate: nodal maximum error of the last saved field <= 1e-3 |T1 - T0| = 0.3 K at
  h = 0.5 mm, in 2D and 3D. The error at h = 1 mm and the last step's largest change are reported, not gated.
  - 3D (amendment 2): 300 K at x = 0 and the inward flux q = U(600 K) / L at x = L, U(T) the table's integral
    from 300 K; U(600 K) = 71119.6 W/m and q = 7111960 W/m^2 were computed from the data alone and pinned before
    any run.
  - 2D (amendment 3, post hoc, after the 2D region kind refused a flux before any solve): 300 K at x = 0, and at
    x = L 300 K at t = 0 and 600 K at every later time.
- R1 refusals by name, never a constant in place of the table:
  - an initial, prescribed or ambient temperature outside the table's entered range is refused before the solve
    (the engine is not called): E-DOMAIN at materials.<m>.thermal_conductivity naming the record, the range and
    the temperature;
  - a temperature that leaves the range during a transient step names the step's times, the record, the range
    and the reached temperatures (amendment 1, A5);
  - a reference to a record that gives the property as a constant ("physmat:copper"), as an equation (the
    Inconel 718 record) or not at all is refused with the reason; an equation is never sampled into a table
    (A1);
  - an unknown record gives E-LIBRARY-UNKNOWN with the hints; the reference on a property that takes none, or in
    a kind that reads no table, is refused by name; a whole-record reference in transient heat stays refused.
- R2: the summary names the record, its points, range, uncertainty and source.
- A6: thermal.steady2d/3d with the reference equal the whole-record documents: relative <= 1e-12.
- A7: the string form survives save and load, and Studio's headless validation takes it.
- C1: constant records give the results they gave before (S4 of test_physmat_temperature_tables.py, and every
  existing test unchanged).

Registered, not met in one respect (R1): the registration said a whole-record reference in transient heat would
become E-PROPERTY-MISSING. It stays the existing E-CONTRACT refusal ("library properties for this physics are not
supported"), now with a hint naming the property-level form. Changing the code would have changed an existing
test, which C1 forbids.
"""
import copy
import math
import re
from fractions import Fraction

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.thermal  # noqa: E402
import galerkin.thermal3d  # noqa: E402
import galerkin.transient_heat  # noqa: E402
import galerkin.transient_heat3d  # noqa: E402

import physmat  # noqa: E402
from simcase import Document, DocumentError, examples, run  # noqa: E402

AL, CU = "physmat:aluminum_vs_temperature", "physmat:copper_vs_temperature"
L_M, T0, T1 = 0.010, 300.0, 600.0
# S2's exact values (test_physmat_temperature_tables.py), pinned there before any comparison
EXACT = {0.0: 300.0, 0.0025: 374.33208333333334, 0.005: 448.61680961209515, 0.0075: 523.7910961600877,
         0.010: 600.0}
# amendment 2: U(600 K) and q = U(600 K) / L from the data alone, pinned before any run
U600, Q = 71119.6, 7111960.0
CAPACITY = "2.4e6 J/(m^3 K)"
T2_TIMES = [0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20]


def table_record(name, unit="W/(m K)"):
    """The inline local temperature_table of physmat's table ``name`` (its SI points)."""
    t = physmat.material(name[8:]).properties["thermal_conductivity"].value
    return {"model": "temperature_table", "temperature": {"unit": "K", "values": list(t.temperature)},
            "values": {"unit": unit, "values": list(t.values)}}


def component(dim, material="al"):
    if dim == "2d":
        return {"dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}, "background": {"material": material},
                "features": []}
    return {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2},
            "background": {"material": None},
            "features": [{"name": "slab", "type": "layers", "z0": 0,
                          "layers": [{"name": "slab", "thickness": 2, "material": material}]}]}


def transient(dim, k, size="1 mm", times=(0, 0.5, 1, 2, 4), initial="300 K", left="300 K", right=None,
              flux="1e6 W/m^2"):
    """A 10 mm slab of local material ``al``: ``initial`` everywhere, ``left`` held at x = 0; in 3D an inward
    ``flux`` at x = L, in 2D (no flux on regions) ``right`` held at x = L when given."""
    physics = {"type": f"thermal.transient{dim}", "initial_temperature": initial, "prescribed_temperature":
               {"left": left}}
    if dim == "3d" and flux is not None:
        physics["inward_heat_flux"] = {"right": flux}
    if right is not None:
        physics["prescribed_temperature"]["right"] = right
    return {"openphysics": "0.3", "name": "k(T) slab",
            "geometry": {"version": 1, "components": {"c": component(dim)}},
            "materials": {"al": {"thermal_conductivity": copy.deepcopy(k), "volumetric_heat_capacity": CAPACITY}},
            "physics": {"h": physics}, "mesh": {"element_size": size},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}},
            "results": {"save_fields": False, "plots": False}}


def steady(dim, material, materials=None, size="1 mm"):
    return {"openphysics": "0.3", "name": "k(T) slab",
            "geometry": {"version": 1, "components": {"c": component(dim, material)}},
            "materials": materials or {},
            "physics": {"h": {"type": f"thermal.steady{dim}",
                              "prescribed_temperature": {"left": f"{T0} K", "right": f"{T1} K"}}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def nodes(result):
    """Node coordinates (m) of a run result: ``node_coordinates`` where the result names them so, else its mesh's."""
    try:
        return np.asarray(result.node_coordinates)
    except AttributeError:
        return np.asarray(result.mesh.nodes)


def _relative(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    assert a.shape == b.shape
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


def _refusal(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    return err.value


def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


def _no_engine(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the engine was called")
    for module, name in ((galerkin.thermal, "solve_steady_heat"), (galerkin.thermal3d, "solve_steady_heat_3d"),
                         (galerkin.transient_heat, "solve_transient_heat"),
                         (galerkin.transient_heat3d, "solve_transient_heat_3d")):
        monkeypatch.setattr(module, name, refuse)


def exact(x):
    """S2's Kirchhoff solution at x (m), from the data file (float arithmetic, as in S2)."""
    value = physmat.material(AL[8:]).properties["thermal_conductivity"].value
    t, k = np.asarray(value.temperature), np.asarray(value.values)
    points = np.concatenate(([T0], t[(t > T0) & (t < T1)], [T1]))
    kn = np.interp(points, t, k)
    U = np.concatenate(([0.0], np.cumsum((kn[1:] + kn[:-1]) / 2 * np.diff(points))))
    target = x / L_M * U[-1]
    i = min(int(np.searchsorted(U, target, side="right")) - 1, len(points) - 2)
    a, ka = points[i], kn[i]
    slope = (kn[i + 1] - kn[i]) / (points[i + 1] - points[i])
    rhs = target - U[i]
    if slope == 0:
        return a + rhs / ka
    return a + 2 * rhs / (ka + math.sqrt(ka * ka + 2 * slope * rhs))


# -- T1 ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_t1_transient_reference_equals_the_inline_table_in_mm_and_degc(dim):
    # written once in mm and degC (A4): both documents share the units, so the reference does not depend on them
    kw = dict(initial="26.85 degC", left="26.85 degC")
    if dim == "2d":
        kw["right"] = {"unit": "degC", "values": [26.85, 126.85, 226.85, 226.85, 226.85]}
    named = run(Document.from_dict(transient(dim, AL, **kw)), verbose=False)
    inline = run(Document.from_dict(transient(dim, table_record(AL), **kw)), verbose=False)
    np.testing.assert_array_equal(nodes(named), nodes(inline))
    T, R = np.asarray(named.temperature), np.asarray(inline.temperature)
    assert T.shape == R.shape and T.shape[0] == 5
    for i in range(T.shape[0]):                                   # every saved time
        assert _relative(T[i], R[i]) <= 1e-12
    assert float(T.max()) > 310.0                                 # the table's k was used away from 300 K


# -- T2 ------------------------------------------------------------------------------------------------------

def test_t2_the_pinned_flux_is_the_table_s_integral():
    value = physmat.material(AL[8:]).properties["thermal_conductivity"].value
    t, k = [Fraction(v) for v in value.temperature], [Fraction(v) for v in value.values]
    total = Fraction(0)
    for (a, b), (ka, kb) in zip(zip(t, t[1:]), zip(k, k[1:])):
        lo, hi = max(a, Fraction(300)), min(b, Fraction(600))
        if hi > lo:
            total += (ka + (kb - ka) * (lo - a) / (b - a) + ka + (kb - ka) * (hi - a) / (b - a)) * (hi - lo) / 2
    assert float(total) == U600 and float(total / Fraction(1, 100)) == Q


def _t2(dim, size):
    if dim == "3d":
        doc = transient(dim, AL, size=size, times=T2_TIMES, flux=f"{Q:.0f} W/m^2")
    else:
        doc = transient(dim, AL, size=size, times=T2_TIMES,
                        right={"unit": "K", "values": [T0] + [T1] * (len(T2_TIMES) - 1)})
    return run(Document.from_dict(doc), verbose=False)


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_t2_transient_slab_reaches_the_kirchhoff_profile(dim, record_property):
    errors, changes = [], []
    for size in ("1 mm", "0.5 mm"):
        r = _t2(dim, size)
        T = np.asarray(r.temperature)
        x = nodes(r)[:, 0]
        errors.append(max(abs(float(v) - exact(float(xi))) for xi, v in zip(x, T[-1])))
        changes.append(float(np.max(np.abs(T[-1] - T[-2]))))
        assert float(T.max()) <= 933.52 and float(T.min()) >= 150.0
    record_property("t2_errors_K", errors)
    record_property("t2_last_step_change_K", changes)              # reported, not gated
    print(f"T2 {dim}: errors {errors[0]:.4e} K (1 mm), {errors[1]:.4e} K (0.5 mm); "
          f"last step change {changes[1]:.3e} K")
    assert errors[1] <= 1e-3 * abs(T1 - T0)


def test_t2_exact_reference_is_s2_s():
    for x, value in EXACT.items():
        assert exact(x) == pytest.approx(value, rel=1e-12)


# -- R1 ------------------------------------------------------------------------------------------------------

def _named_range(words, record=AL, low="150", high="933.52"):
    assert f"the temperature table ({record}, as entered) covers {low} to {high} K and is not extrapolated" in words, \
        words
    assert f'"{record}" is physmat\'s sourced table and is not extended' in words, words


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_r1_an_initial_temperature_outside_the_table_is_refused_before_the_solve(dim, monkeypatch):
    _no_engine(monkeypatch)
    doc = transient(dim, AL, initial="100 K", left="100 K")
    exc = _refusal(doc)
    assert ("E-DOMAIN", "materials.al.thermal_conductivity") in _codes(exc), _codes(exc)
    words = str(exc)
    _named_range(words)
    assert "the initial_temperature in region" in words and "is 100 K" in words, words


def test_r1_a_prescribed_temperature_outside_the_table_is_refused_before_the_solve(monkeypatch):
    _no_engine(monkeypatch)
    doc = transient("2d", AL, right={"unit": "K", "values": [300, 950, 950, 950, 950]})
    exc = _refusal(doc)
    assert ("E-DOMAIN", "materials.al.thermal_conductivity") in _codes(exc), _codes(exc)
    words = str(exc)
    _named_range(words)
    assert "a prescribed_temperature of 950 K is fixed at a node of region" in words, words


def test_r1_an_ambient_temperature_outside_the_table_is_refused_before_the_solve(monkeypatch):
    _no_engine(monkeypatch)
    doc = transient("3d", AL, flux=None)
    doc["physics"]["h"]["convection"] = {"right": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                   "ambient_temperature": "1200 K"}}
    exc = _refusal(doc)
    assert ("E-DOMAIN", "materials.al.thermal_conductivity") in _codes(exc), _codes(exc)
    words = str(exc)
    _named_range(words)
    assert "the ambient_temperature of convection on 'right' is 1200 K" in words, words


def test_r1_steady_reference_out_of_range_is_refused_by_name(monkeypatch):
    _no_engine(monkeypatch)
    doc = steady("3d", "al", {"al": {"thermal_conductivity": AL}})
    doc["physics"]["h"]["prescribed_temperature"]["right"] = "1000 K"
    exc = _refusal(doc)
    assert ("E-DOMAIN", "materials.al.thermal_conductivity") in _codes(exc), _codes(exc)
    _named_range(str(exc))


@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_r1_a_temperature_leaving_the_table_in_a_step_names_the_step(dim):
    if dim == "3d":
        doc = transient(dim, AL, flux="3e8 W/m^2")
        step = "during the time step from 0 s to 0.5 s"
    else:
        doc = transient(dim, AL, times=(0, 1, 2, 4))
        doc["physics"]["h"]["heat_source_density"] = "5e10 W/m^3"
        step = "during the time step from 0 s to 1 s"
    exc = _refusal(doc)
    assert ("E-DOMAIN", "materials.al.thermal_conductivity") in _codes(exc), _codes(exc)
    words = str(exc)
    _named_range(words)
    assert "a Newton step leaves it (the last accepted iterate is 300 to 933.52 K in region" in words, words
    assert step in words, words


@pytest.mark.parametrize("ref,why", [
    ("physmat:copper", "gives thermal_conductivity as one constant (396.9 W/(m K) at 293.15 K), not a temperature "
                       "table"),
    ("physmat:inconel_718_vs_temperature", "gives thermal_conductivity as its source's printed equation (300 to "
                                           "500 K), not as printed points; an equation is not sampled into a table"),
    ("physmat:silicon_vs_temperature", "gives no thermal_conductivity"),
])
@pytest.mark.parametrize("kind", ["transient3d", "steady3d"])
def test_r1_a_reference_to_a_constant_or_an_equation_is_refused_with_the_reason(ref, why, kind, monkeypatch):
    _no_engine(monkeypatch)
    doc = transient("3d", ref) if kind == "transient3d" else steady("3d", "al", {"al": {"thermal_conductivity": ref}})
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    assert ("E-CONTRACT", "materials.al.thermal_conductivity") in _codes(err.value), _codes(err.value)
    words = str(err.value)
    assert f'"{ref}" {why}' in words, words
    assert f'names a temperature table of printed points ("{CU}", "{AL}", "physmat:tungsten_vs_temperature")' \
        in words, words


def test_r1_an_unknown_record_is_e_library_unknown_with_hints():
    with pytest.raises(DocumentError) as err:
        Document.from_dict(transient("3d", "physmat:aluminium_vs_temperature"))
    assert ("E-LIBRARY-UNKNOWN", "materials.al.thermal_conductivity") in _codes(err.value), _codes(err.value)
    assert f'Did you mean "{AL}"' in str(err.value)


def test_r1_a_property_that_takes_no_reference_refuses_it_by_name():
    doc = transient("3d", AL)
    doc["materials"]["al"]["volumetric_heat_capacity"] = "physmat:copper"
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    assert ("E-CONTRACT", "materials.al.volumetric_heat_capacity") in _codes(err.value), _codes(err.value)
    assert ('"physmat:copper": a physmat reference is taken by thermal_conductivity, electrical_conductivity, '
            "mass_density, dynamic_viscosity and specific_heat_capacity only (a temperature table); volumetric_heat_capacity takes a value") in str(err.value)


@pytest.mark.parametrize("example", ["joule_temperature_regions", "thermoelastic_regions"])
def test_r1_a_kind_that_reads_no_table_refuses_the_reference_by_name(example):
    doc = copy.deepcopy(examples.EXAMPLES[example])
    name = next(iter(m for m, r in doc["materials"].items() if "thermal_conductivity" in r))
    doc["materials"][name]["thermal_conductivity"] = AL
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    where = f"materials.{name}.thermal_conductivity"
    assert ("E-CONTRACT", where) in _codes(err.value), _codes(err.value)
    assert f'"{AL}" names a temperature table; a temperature table of thermal_conductivity is read by' \
        in str(err.value)


def test_r1_a_whole_record_reference_in_transient_heat_stays_refused_with_the_hint():
    doc = transient("3d", AL)
    doc["geometry"]["components"]["c"]["features"][0]["layers"][0]["material"] = AL
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    words = str(err.value)
    assert f'"{AL}": library properties for this physics are not supported' in words, words
    assert f'a local record may name its table for one property it reads as a table, such as ' \
           f'"thermal_conductivity": "{AL}"' in words, words


# -- R2 ------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_r2_the_summary_names_the_record_its_range_and_source(dim):
    kw = {"right": {"unit": "K", "values": [300, 310, 320, 330, 340]}} if dim == "2d" else {}
    r = run(Document.from_dict(transient(dim, AL, **kw)), verbose=False)
    entry = r.summary()["thermal_conductivity_model"]["al"]
    prop = physmat.material(AL[8:]).properties["thermal_conductivity"]
    assert entry["record"] == AL and entry["points"] == len(prop.value.temperature)
    assert entry["temperature_range"] == {"unit": "K", "values": [150.0, 933.52]}
    assert entry["relative_uncertainty"] == prop.relative_uncertainty and entry["source"] == prop.source


def test_r2_the_2d_text_summary_names_the_table_and_its_source():
    words = Document.from_dict(steady("2d", "al", {"al": {"thermal_conductivity": AL}})).summary()
    assert (f"material al: thermal_conductivity {AL} (thermal_conductivity temperature table, 23 points, 150 to "
            "933.52 K, linear, not extrapolated (physmat, relative uncertainty 5.0%; Ho, C.Y.") in words, words


# -- A6, A7 --------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("dim", ["2d", "3d"])
def test_a6_steady_reference_equals_the_whole_record_document(dim):
    whole = run(Document.from_dict(steady(dim, AL)), verbose=False)
    named = run(Document.from_dict(steady(dim, "al", {"al": {"thermal_conductivity": AL}})), verbose=False)
    np.testing.assert_array_equal(nodes(whole), nodes(named))
    assert _relative(named.temperature, whole.temperature) <= 1e-12


def test_a7_the_reference_survives_save_and_load(tmp_path):
    doc = Document.from_dict(transient("3d", AL))
    path = tmp_path / "doc.json"
    doc.save(path)
    back = Document.load(path)
    assert back.to_dict()["materials"]["al"]["thermal_conductivity"] == AL
    assert back.canonical_json() == doc.canonical_json()
    assert back.si["materials"]["al"]["thermal_conductivity"] == doc.si["materials"]["al"]["thermal_conductivity"]
    assert back.si["materials"]["al"]["thermal_conductivity"]["record"] == AL


def test_a7_studio_headless_validation_takes_the_reference():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    client = TestClient(server.app, raise_server_exceptions=False)
    good = client.post("/api/validate", json={"doc": transient("3d", AL)}).json()
    assert good["ok"] is True, good
    bad = client.post("/api/validate", json={"doc": transient("3d", "physmat:copper")}).json()
    assert bad["ok"] is False
    assert any(d["code"] == "E-CONTRACT" and d["path"] == "materials.al.thermal_conductivity"
               for d in bad["diagnostics"]), bad


def test_every_library_record_is_read_or_refused_in_words():
    """``physmat:standard_air`` as a density ended in a TypeError: its density is a function, and the refusal printed it as
    one constant. The same held for the conductivity of ``Cu`` and ``Al``."""
    from simcase.materials import _LIBRARY_PROPERTY, library_names, property_reference
    refused = 0
    for name in library_names():
        for key in _LIBRARY_PROPERTY:
            table, found = property_reference(f"physmat:{name}", key, "materials.m." + key)
            assert (table is None) == bool(found)
            refused += bool(found)
    assert refused > 100
    (air,), (copper,) = (property_reference(f"physmat:{n}", k, "p")[1] for n, k in (("standard_air", "mass_density"),
                                                                                  ("Cu", "thermal_conductivity")))
    for refusal in (air, copper):                 # a law of temperature: called an equation where it states its range
        assert refusal.code == "E-CONTRACT" and re.search("printed equation|a form this reference does not read", refusal.message)
