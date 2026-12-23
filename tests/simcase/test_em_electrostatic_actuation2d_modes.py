# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies in ``em.electrostatic_actuation2d`` documents (``mode_count``): the registered gates M1 to M10.

The criteria were registered before the code; M2's threshold was chosen knowing a probe. The engine's own gates are in
tests/galerkin/test_electrostatic_actuation_modes.py.
"""
import copy
import dataclasses
import json
import warnings

import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.optimize import brentq, minimize_scalar

import simcase
from physmat import units
from simcase.diagnostics import DocumentError
from simcase.examples import EXAMPLES
from simcase.schema import Document

E, NU, RHO = 1e6, 0.3, 1200.0
M = E*(1 - NU)/((1 + NU)*(1 - 2*NU))
#: (f/f0)^2 of the clamped beam equation with stretching, gap over thickness 1/3, at these fractions of pull-in
BEAM = {0.25: 0.981766, 0.5: 0.919848, 0.75: 0.778061, 0.9: 0.583778, 0.99: 0.232238}


def run(document):
    with warnings.catch_warnings():
        warnings.simplefilter("error")                      # the engine's own warnings must not leak
        return simcase.run(Document.from_dict(document), verbose=False)


def law(x, r):
    """eps V^2/(2 M g^2) of the column at travel x, r = g/H."""
    return (1 - x)**2*(1 + r*x)*((1 + r*x)**2 - 1)/2


def column(volts=None, unit="um", scale=1.0, count=2, height=4, travel=0.6):
    """An elastic column on rollers, height 4 over a gap of 1 (times ``scale`` units), four and more element layers in each."""
    def u(v):
        return f"{v*scale:.12g} {unit}"
    p = {"type": "em.electrostatic_actuation2d", "solid_regions": ["solid"], "ground": ["bottom"],
         "sliding_boundary": ["left", "right"], "mode_count": count, "maximum_travel": travel,
         "prescribed_displacement": {"top": {"x": u(0), "y": u(0)}, "left": {"x": u(0)}, "right": {"x": u(0)}}}
    if volts is not None:
        p["prescribed_electric_potential"] = {"unit": "V", "values": [float(v) for v in volts]}
    return {"openphysics": "0.3", "name": "column", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": unit, "depth": u(2),
        "domain": {"xmin": 0, "xmax": scale, "ymin": 0, "ymax": (1 + height)*scale}, "background": {"material": "physmat:vacuum"},
        "features": [{"name": "solid", "type": "rect", "x": 0, "y": scale, "w": scale, "h": height*scale, "material": "m"}]}}},
        "materials": {"m": {"youngs_modulus": "1 MPa", "poisson_ratio": NU, "mass_density": "1.2 g/cm^3"}},
        "physics": {"a": p}, "mesh": {"element_size": u(0.25)}}


def pull_in(r=0.25, g=1e-6):
    x = minimize_scalar(lambda x: -law(x, r), bounds=(0.05, 0.95), method="bounded", options={"xatol": 1e-12}).x
    return x, np.sqrt(2*M*g*g*law(x, r)/epsilon_0)


def column_frequency(volts, r=0.25, g=1e-6):
    """A k cot(k H) = 2 p/d: the first mode of the column with its mass spread out, Hz."""
    x = brentq(lambda x: 2*M*g*g*law(x, r)/epsilon_0 - volts**2, 0, pull_in(r, g)[0], xtol=1e-16) if volts else 0.0
    s, H = 1 + r*x, g/r
    A, p = M*(3*s*s - 1)/2, M*s*(s*s - 1)/2
    q = brentq(lambda q: q*np.cos(q) - 2*p*H/(g*(1 - x))/A*np.sin(q), 1e-9, np.pi/2 + 1e-9, xtol=1e-15)
    return q/H*np.sqrt(A/RHO)/(2*np.pi)


@pytest.fixture(scope="module")
def solved():
    top = pull_in()[1]
    return run(column([0.3*top, 0.5*top, 0.9*top, 1.2*top], travel=0.45)), top


def test_m1_the_frequencies_are_those_of_the_engine_call(solved):
    from galerkin.electrostatic_actuation import solve_electrostatic_actuation_modes_2d
    r, top = solved
    out = r.summary()
    s = solve_electrostatic_actuation_modes_2d(r.model_mesh, mass_density=1200.0, electric_potential=[0.3*top, 0.5*top, 0.9*top],
                                               mode_count=2, **r.solver_arguments)
    assert r.solver_arguments["youngs_modulus"] == 1e6 and r.solver_arguments["poisson_ratio"] == NU
    for k, row in enumerate(out["voltages"][:3]):
        assert row["frequency_status"] == "computed"
        assert [f["value"] for f in row["natural_frequencies"]] == s.frequency[k].tolist()
        assert {f["unit"] for f in row["natural_frequencies"]} == {"Hz"}
        assert row["frequency_over_unbiased"] == s.frequency[k, 0]/s.unbiased_frequency[0]
        assert row["unresolved_fraction"] == s.unresolved_fraction[k].tolist()
    block = out["vibration"]
    assert [f["value"] for f in block["unbiased_natural_frequencies"]] == s.unbiased_frequency.tolist()
    assert block["mode_count"] == 2 and block["electrical_condition"] == "fixed_voltage" and "dynamic pull-in" in block["note"]
    assert any(line.startswith("natural frequencies at 0 V: ") for line in r.log)


def test_m3_column_against_its_equation(solved):
    r, top = solved
    assert r.gap_element_layers >= 4 and r.solid_element_layers >= 4
    out = r.summary()
    zero = (out["vibration"]["unbiased_natural_frequencies"][0]["value"]/column_frequency(0.0))**2 - 1
    assert abs(zero) <= 1e-4
    for v, row in zip((0.3*top, 0.5*top, 0.9*top), out["voltages"]):
        error = (row["natural_frequencies"][0]["value"]/column_frequency(v))**2 - 1
        print("M3", v/top, error, zero)
        assert abs(error) <= 1e-4
        assert row["frequency_over_unbiased"] == pytest.approx(column_frequency(v)/column_frequency(0.0), rel=1e-4)


@pytest.mark.slow
def test_m2_clamped_beam_on_a_region_mesh():
    d = copy.deepcopy(EXAMPLES["em_actuated_beam"])
    c, p = d["geometry"]["components"]["switch"], d["physics"]["actuator"]
    c["domain"].update(xmax=96, ymax=6.4)
    c["features"][0].update(w=96, y=1.6, h=4.8)
    d["materials"]["silicon"] = {"youngs_modulus": "1 MPa", "poisson_ratio": NU, "mass_density": "2330 kg/m^3"}
    d["mesh"]["element_size"] = "2.4 um"
    del p["prescribed_electric_potential"]
    top = run(d).usable_limit                                                  # pull-in on this mesh
    p["prescribed_electric_potential"] = {"unit": "V", "values": [f*top for f in BEAM]}
    p["mode_count"] = 1
    errors = [row["frequency_over_unbiased"]**2/BEAM[f] - 1 for f, row in zip(BEAM, run(d).summary()["voltages"])]
    print("M2", errors)
    assert np.max(np.abs(errors)) <= 1e-3


def mesh_modes(result):
    return [d for d in result.summary()["diagnostics"] if d["code"] == "W-ACTUATION-MESH-MODES"]


def test_m5_statuses_of_the_requested_voltages(solved):
    r, top = solved
    rows = r.summary()["voltages"]
    assert [row["frequency_status"] for row in rows] == ["computed"]*3 + ["no_stable_equilibrium"]
    assert rows[3]["natural_frequencies"] is None and rows[3]["frequency_over_unbiased"] is None
    assert rows[3]["unresolved_fraction"] is None and mesh_modes(r) == []
    # a mesh whose single elements give way below the third voltage: stable, but without a frequency
    path = "physics.a.prescribed_electric_potential.values"
    rough = dataclasses.replace(r, curve=dataclasses.replace(r.curve, mesh_stability_limit_electric_potential=0.8*top),
                                mode_index={v: k for v, k in r.mode_index.items() if v < 0.8*top},
                                doc=Document.from_dict(column([0.3*top, 0.5*top, 0.9*top, 1.2*top])))
    rough.doc.validate()
    rough.flag()
    rows = rough.summary()["voltages"]
    assert [row["frequency_status"] for row in rows] == ["computed", "computed", "mesh_unstable", "no_stable_equilibrium"]
    assert rows[2]["natural_frequencies"] is None and rows[2]["status"] == "stable"
    assert [d["path"] for d in mesh_modes(rough)] == [path + "[2]"]


@pytest.fixture(scope="module")
def short():
    """A curve that ends before the only requested voltage: no mode is computed but those at zero voltage."""
    return run(column([0.95*pull_in()[1]], count=1, travel=0.05))


def test_m5_a_voltage_beyond_the_end_of_the_curve(short):
    row, = short.summary()["voltages"]
    assert row["frequency_status"] == "beyond_the_end_of_the_curve" and row["natural_frequencies"] is None


@pytest.mark.slow
def test_m5_a_voltage_at_which_only_the_mesh_is_unstable():
    """A layer as thick as its gap: single elements give way at 0.853 of the voltage maximum, the solid at 0.871."""
    d = copy.deepcopy(EXAMPLES["em_rippling_layer"])
    cell, p = d["geometry"]["components"]["cell"], d["physics"]["actuator"]
    cell["domain"]["xmax"] = cell["features"][0]["w"] = 40
    d["materials"]["elastomer"]["mass_density"] = "1200 kg/m^3"
    top = 10*float(np.sqrt(2*0.24278589510897564*M*1e-12/epsilon_0))
    p["prescribed_electric_potential"]["values"] = [0.5*top, 0.8525*top, 0.862*top, 0.95*top]
    p["mode_count"] = 2
    r = run(d)
    rows = r.summary()["voltages"]
    print("M5", [row["frequency_status"] for row in rows], rows[1]["unresolved_fraction"])
    assert [row["status"] for row in rows] == ["stable"]*3 + ["no_stable_equilibrium"]
    assert [row["frequency_status"] for row in rows] == ["computed", "computed", "mesh_unstable", "no_stable_equilibrium"]
    assert rows[2]["natural_frequencies"] is None and rows[2]["maximum_displacement"]["value"] > 0
    found = {d["path"].rsplit(".", 1)[1]: d["message"] for d in mesh_modes(r)}
    assert set(found) == {"values[1]", "values[2]"}
    assert "moves single elements" in found["values[1]"] and "the solid is stable" in found["values[2]"]


@pytest.mark.parametrize("change, code, where", [
    (lambda d: d["materials"]["m"].pop("mass_density"), "E-PROPERTY-MISSING", "materials.m.mass_density"),
    (lambda d: d["physics"]["a"].update(mode_count=0), "E-DOMAIN", "physics.a.mode_count"),
    (lambda d: d["physics"]["a"].update(mode_count=21), "E-DOMAIN", "physics.a.mode_count"),
    (lambda d: d["physics"]["a"].update(mode_count=1.5), None, "physics.a.mode_count"),
])
def test_m6_refusals_before_the_engine(change, code, where, monkeypatch):
    import galerkin.electrostatic_actuation as engine
    monkeypatch.setattr(engine, "electrostatic_actuation_path_2d", lambda *a, **k: pytest.fail("the engine was called"))
    d = column([10])
    change(d)
    with pytest.raises(DocumentError) as caught:
        simcase.run(Document.from_dict(d), verbose=False)
    found = [(d.code, d.path) for d in caught.value.diagnostics] or [(caught.value.code, caught.value.path)]
    print("M6", found)
    assert any(at == where and (code is None or c == code) for c, at in found)


def test_m6_more_modes_than_motions(monkeypatch):
    import galerkin.electrostatic_actuation as engine
    solve = engine.solve_electrostatic_actuation_modes_2d
    monkeypatch.setattr(engine, "solve_electrostatic_actuation_modes_2d",
                        lambda *a, **k: solve(*a, **{**k, "mode_count": 10**6}))
    with pytest.raises(DocumentError) as caught:
        run(column(count=20, travel=0.05))
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", "physics.a.mode_count")


@pytest.mark.parametrize("unit, scale", [("m", 1e-6), pytest.param("nm", 1e3, marks=pytest.mark.slow),
                                         pytest.param("mm", 1e-3, marks=pytest.mark.slow)])
def test_m7_units_do_not_matter(solved, unit, scale):
    r, top = solved
    expected = r.summary()["voltages"][1]
    s = run(column([0.5*top], unit=unit, scale=scale, travel=0.1)).summary()["voltages"][0]
    assert [f["value"] for f in s["natural_frequencies"]] == pytest.approx(
        [f["value"] for f in expected["natural_frequencies"]], rel=1e-9)


def test_m8_saved_and_read_back(solved, tmp_path):
    r, _top = solved
    out = r.save(tmp_path/"run")
    stored, summary = np.load(out/"fields.npz"), json.loads((out/"summary.json").read_text(encoding="utf-8"))
    k, m, n = 3, 2, len(r.mesh.nodes)
    assert stored["modal_frequency"].shape == (k, m) and stored["mode_shape"].shape == (k, m, n, 2)
    assert np.array_equal(stored["modal_electric_potential"], [row["electric_potential"]["value"] for row in summary["voltages"][:3]])
    assert stored["modal_frequency"].tolist() == [[f["value"] for f in row["natural_frequencies"]]
                                                    for row in summary["voltages"][:3]]
    assert np.array_equal(stored["mode_shape"], np.asarray(r.modes.mode_shapes)[:, :, :n])
    assert stored["unbiased_frequency"].tolist() == [f["value"] for f in
                                                             summary["vibration"]["unbiased_natural_frequencies"]]
    assert set(r.arrays()) == set(r.field_specs())
    for name, spec in r.field_specs().items():
        assert list(np.shape(r.arrays()[name])) == spec["shape"], name
    # every array is a quantity of the register in its unit, or one of the five without a unit of their own
    assert set(r.arrays()) - set(summary["field_units"]) == {"triangles", "triangle_regions", "curve_stable", "curve_unstable_modes",
                                                             "mode_shape"}
    for name, unit in summary["field_units"].items():
        assert units.quantity(name).unit == unit and "result" in units.quantity(name).places, name


def test_without_a_stable_voltage_the_frequencies_at_zero_are_given_and_without_mode_count_nothing(short):
    assert len(short.summary()["vibration"]["unbiased_natural_frequencies"]) == 1
    assert "modal_frequency" not in short.arrays() and "unbiased_frequency" in short.arrays()
    assert set(short.arrays()) == set(short.field_specs())
    d = column([10], travel=0.05)
    del d["physics"]["a"]["mode_count"], d["materials"]["m"]["mass_density"]
    plain = run(d)
    assert "vibration" not in plain.summary() and "frequency_status" not in plain.summary()["voltages"][0]
    assert not [k for k in plain.arrays() if "frequency" in k or "mode" in k and k != "curve_unstable_modes"]
