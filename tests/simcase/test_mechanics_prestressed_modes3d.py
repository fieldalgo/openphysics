# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.prestressed_modes3d``: natural frequencies of a 3D component under static load, from a document.

The engine's physics is checked by tests/galerkin/test_prestressed_modes3d.py; these are checks of the document route.
Registered before the implementation (2026-12-23), thresholds never loosened:

- PM1: a run equals the direct engine call of this file bit for bit: mechanical, thermal with mechanical, separate
  static supports, two materials, element orders 1 and 2; also on a mesh read back and in the saved file.
- PM2, PM3: a bar pulled or pressed and then held at both ends against a clamped-clamped Timoshenko beam under an axial
  force, written here: w^2 within 1 % of the unloaded w^2; the error falls with the mesh.
- PM4: a bar held axially and warmed equals the same axial stress given as a traction, w^2 within 1e-6.
- PM5: the lowest w^2 vanishes at the load factor of ``mechanics.buckling3d`` (<= 2e-6 of the unloaded one just below,
  refused just above).
- PM6: a zero body force at element order 1 gives the frequencies of ``mechanics.modes3d``, 1e-9.
- PM8: mm and GPa, or m and Pa: 1e-9.
- the refusals, by code and path.

PM7 is in test_crosscheck_skfem_prestressed_modes3d_documents.py.
"""
import copy
import functools
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.optimize import brentq

from galerkin import QuadraticMesh3D
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.thermal3d import solve_steady_heat_3d
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_prestressed_modes3d, mesh3d_from_arrays,
                     mesh3d_to_arrays, run, solve_prestressed_modes3d)
from simcase.cli import main

KIND = "mechanics.prestressed_modes3d"
EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "prestressed_modes_tension_bar.json"
E, RHO, B, ALPHA = 200e9, 7850.0, 0.01, 12e-6
AREA, INERTIA = B * B, B ** 4 / 12
P0 = "physics.bar"


def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def omega2(result):
    return (2 * np.pi * np.asarray(result.frequency)) ** 2


def bar(stress=None, size="5 mm", order=2, count=4, poisson=0, length=200, supports=None, static=None, **entry):
    """A 10 mm square steel bar along z; ``stress`` is an axial traction on z1, in Pa."""
    data = example()
    component = data["geometry"]["components"]["bar"]
    component["domain"]["zmax"] = length
    component["features"][0]["layers"][0]["thickness"] = length
    data["materials"]["steel"]["poisson_ratio"] = poisson
    data["physics"]["bar"] = {"type": KIND, "supports": supports or {"z0": "fixed", "z1": "fixed"}, "mode_count": count,
                              "element_order": order, **({} if static is None else {"prestress_supports": static}),
                              **({} if stress is None else {"traction": {"z1": ["0 Pa", "0 Pa", f"{stress!r} Pa"]}}),
                              **entry}
    data["mesh"]["element_size"] = size
    return data


def pulled(stress, **more):
    return bar(stress, static={"z0": "fixed"}, **more)


# ----------------------------------------------------------------------------- the reference beam

def beam_block(w2, force, length):
    """The 2 x 2 block of the transfer matrix that vanishes for a clamped-clamped Timoshenko beam (nu = 0, kappa = 5/6)
    under the axial force ``force``: y = [w, (S + P) w' - S t, t, D t'], S = kappa G A, D = E I (1 + P / (E A))."""
    shear, bend = 5 / 6 * E / 2 * AREA, E * INERTIA * (1 + force / (E * AREA))
    s = shear + force
    m = np.array([[0, 1 / s, shear / s, 0],
                  [-RHO * AREA * w2, 0, 0, 0],
                  [0, 0, 0, 1 / bend],
                  [0, -shear / s, shear - shear ** 2 / s - RHO * INERTIA * w2, 0]])
    scale = np.array([1, E * INERTIA / length ** 3, 1 / length, E * INERTIA / length ** 2]) * length
    t = expm(m * length) / scale[:, None] * scale[None, :]
    return np.linalg.det(t[np.ix_([0, 2], [1, 3])])


@functools.lru_cache(maxsize=None)                       # the meshes of a load share the beam
def beam_omega2(force, length, count):
    """The lowest ``count`` roots w^2 (rad/s)^2 of the reference beam."""
    unit = E * INERTIA / (RHO * AREA * length ** 4)
    grid = np.linspace(1e-6, 9000, 3000) * unit
    values = [beam_block(x, force, length) for x in grid]
    roots = [brentq(beam_block, a, b, args=(force, length), rtol=1e-13)
             for a, b, fa, fb in zip(grid, grid[1:], values, values[1:]) if fa * fb < 0]
    return np.array(roots[:count])


def critical_force(length):
    """The lowest compressive force at which the reference beam has a root w = 0."""
    euler = 4 * np.pi ** 2 * E * INERTIA / length ** 2
    return brentq(lambda p: beam_block(0.0, -p, length), 0.7 * euler, 1.1 * euler, rtol=1e-13)


def test_the_reference_beam_has_its_textbook_limits():
    assert beam_omega2(0.0, 2.0, 1)[0] / (E * INERTIA / (RHO * AREA * 2.0 ** 4)) == pytest.approx(22.3733 ** 2, rel=2e-3)
    assert critical_force(2.0) == pytest.approx(4 * np.pi ** 2 * E * INERTIA / 4.0, rel=2e-3)


def beam_error(ratio, size):
    length = 0.2
    force = ratio * critical_force(length)
    want, unloaded = beam_omega2(force, length, 2), beam_omega2(0.0, length, 2)
    got = omega2(solved(pulled(force / AREA, size=size)))
    return (got - np.repeat(want, 2)) / np.repeat(unloaded, 2)


@pytest.mark.parametrize("ratio", [2.0, -0.5, -0.9])
def test_pm2_a_loaded_bar_held_at_both_ends_follows_the_beam(ratio):
    error = beam_error(ratio, "5 mm")
    print(f"PM2 {ratio}: {error}")
    assert np.abs(error).max() <= 1e-2


@pytest.mark.slow
@pytest.mark.parametrize("ratio", [2.0, -0.5, -0.9])
def test_pm3_the_frequencies_settle_with_the_mesh(ratio):
    errors = np.array([beam_error(ratio, size) for size in ("10 mm", "5 mm", "2.5 mm")])
    print(f"PM3 {ratio}: {errors}")
    steps = np.abs(np.diff(errors, axis=0))
    assert np.all((np.diff(np.abs(errors), axis=0) < 0).all(axis=0) | (steps[1] < steps[0]))
    assert np.abs(errors[-1]).max() <= 1e-2


# ----------------------------------------------------------------------------- PM1: the engine, bit for bit

def held(nodes, at, comps):
    """{(node, component): 0.0} of the nodes with ``at`` true, in the order of the document route."""
    return {(int(n), c): 0.0 for n in np.flatnonzero(at) for c in comps}


def assert_same(result, direct):
    arrays = result.arrays()
    for name in ("frequency", "mass_normalized_displacement", "relative_residual", "static_displacement",
                 "static_stress"):
        want = getattr(direct, name)
        assert arrays[name].dtype == want.dtype and np.array_equal(arrays[name], want), name


@pytest.mark.parametrize("order", [1, 2])
def test_pm1_the_example_is_the_direct_engine_call(order, tmp_path):
    data = example()
    data["physics"]["bar"]["element_order"] = order
    result = solved(data)
    mesh = result.mesh if order == 1 else QuadraticMesh3D(result.mesh)
    z = mesh.nodes[:, 2]
    low, high = held(z, np.abs(z) < 1e-9, range(3)), held(z, np.abs(z - 0.2) < 1e-9, range(3))
    direct = solve_prestressed_modes_3d(
        mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0,
        prescribed_displacement=dict(sorted({**low, **high}.items())), prestress_displacement=low,
        traction={"z1": [0.0, 0.0, 100e6]}, mode_count=4)
    assert_same(result, direct)
    built = build_thermal3d_mesh(data)
    for again in (built, mesh3d_from_arrays(mesh3d_to_arrays(built, data), data)):
        check_prestressed_modes3d(data, again)
        assert_same(solve_prestressed_modes3d(data, again, verbose=False), direct)
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert str(f["result_format"]) == KIND + "-result-v1"
        assert str(f["field_layout"]) == f"prestressed-modes3d-p{order}-node-regions-v1"
        for name, value in result.arrays().items():
            assert np.array_equal(f[name], value), name
    arrays = result.arrays()
    pairs = [list(zip(arrays[f"{k}prescribed_node_ids"].tolist(), arrays[f"{k}prescribed_components"].tolist()))
             for k in ("", "prestress_")]
    assert pairs == [sorted({**low, **high}), sorted(low)]
    if order == 2:                                          # the two bending directions of a square bar
        assert result.summary()["close_pairs"] == [[1, 2], [3, 4]]


def two_materials(order):
    """Two layers (a region is named by its material), a steady heat with a source, an oblique traction, a pressure, a body force and other static supports."""
    data = bar(order=order, poisson=0.3, length=40, count=6, supports={"z0": "fixed"},
               static={"z0": "roller", "left": "roller", "bottom": "roller"},
               traction={"z1": ["20 MPa", "-10 MPa", "50 MPa"]}, gauge_pressure={"right": "8 MPa"},
               body_force_density=["0 N/m^3", "2e8 N/m^3", "-1e8 N/m^3"], stress_free_temperature="290 K",
               prescribed_temperature={"z0": "300 K"}, inward_heat_flux={"z1": "5e4 W/m^2"},
               convection={"top": {"heat_transfer_coefficient": "200 W/(m^2 K)", "ambient_temperature": "310 K"}},
               heat_source_density={"brass": "1e7 W/m^3"})
    data["geometry"]["components"]["bar"]["features"][0]["layers"] = [
        {"name": "lower", "thickness": 15, "material": "steel"}, {"name": "upper", "thickness": 25, "material": "brass"}]
    data["materials"] = {
        "steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3",
                  "thermal_conductivity": "50 W/(m K)", "linear_expansion_coefficient": "12e-6 1/K"},
        "brass": {"youngs_modulus": "100 GPa", "poisson_ratio": 0.35, "mass_density": "8500 kg/m^3",
                  "thermal_conductivity": "110 W/(m K)", "linear_expansion_coefficient": "19e-6 1/K"}}
    return data


@pytest.mark.parametrize("order", [1, 2])
def test_pm1_heat_and_every_load_together_are_the_direct_engine_calls(order):
    result = solved(two_materials(order))
    mesh = result.mesh if order == 1 else QuadraticMesh3D(result.mesh)
    x, y, z = mesh.nodes.T
    base, side, under = np.abs(z) < 1e-9, np.abs(x) < 1e-9, np.abs(y) < 1e-9
    heat = solve_steady_heat_3d(
        result.mesh, element_order=order, thermal_conductivity={"steel": 50.0, "brass": 110.0},
        prescribed_temperature={int(n): 300.0 for n in np.flatnonzero(base)}, inward_heat_flux={"z1": 5e4},
        convection={"top": (200.0, 310.0)}, heat_source_density={"steel": 0.0, "brass": 1e7})
    temperature = heat.temperature if order == 1 else heat.full_temperature
    static = dict(sorted({**held(z, base, (2,)), **held(z, side, (0,)), **held(z, under, (1,))}.items()))
    assert_same(result, solve_prestressed_modes_3d(
        mesh, youngs_modulus={"steel": 200e9, "brass": 100e9}, poisson_ratio={"steel": 0.3, "brass": 0.35},
        mass_density={"steel": 7850.0, "brass": 8500.0}, prescribed_displacement=held(z, base, range(3)),
        prestress_displacement=static, traction={"right": [-8e6, 0.0, 0.0], "z1": [20e6, -10e6, 50e6]},
        body_force_density=[0.0, 2e8, -1e8], temperature=temperature, stress_free_temperature=290.0,
        linear_expansion_coefficient={"steel": 12e-6, "brass": 19e-6}, mode_count=6))
    assert np.array_equal(result.arrays()["temperature"], temperature)


def test_the_summary_says_what_was_solved():
    """Every echo of the summary, since a wrong label breaks no comparison of arrays."""
    result = solved(two_materials(2))
    s = json.loads(json.dumps(result.summary(), default=float))
    assert s["physics_type"] == KIND and s["element_order"] == 2 and s["mode_count"] == 6
    assert s["supports"] == {"z0": "fixed"}
    assert s["prestress_supports"] == {"z0": "roller", "left": "roller", "bottom": "roller"}
    assert s["traction"] == {"z1": [20e6, -10e6, 50e6]} and s["gauge_pressure"] == {"right": 8e6}
    assert s["body_force_density"] == [0, 2e8, -1e8]
    assert s["stress_free_temperature"] == {"value": 290.0, "unit": "K"}
    assert s["minimum_temperature"]["value"] == result.temperature.min()
    assert s["maximum_temperature"]["value"] == result.temperature.max()
    assert {r: v["material"] for r, v in s["regions"].items()} == {"steel": "steel", "brass": "brass"}
    assert [m["index"] for m in s["modes"]] == [1, 2, 3, 4, 5, 6]
    assert [m["frequency"] for m in s["modes"]] == [{"value": f, "unit": "Hz"} for f in result.frequency]
    assert [m["relative_residual"] for m in s["modes"]] == result.relative_residual.tolist()
    assert s["unstable_static_modes"] == result.response.unstable_static_modes == 0
    assert s["maximum_relative_residual"] == result.relative_residual.max() <= 1e-6
    assert s["mesh"]["quadratic_nodes"] == len(result.arrays()["node_coordinates"]) > s["mesh"]["nodes"]
    assert s["field_units"]["frequency"] == "Hz" and s["field_units"]["temperature"] == "K"
    assert s["field_components"]["mass_normalized_displacement"] == ["x", "y", "z"]
    plain = solved(bar(order=1, body_force_density=["1e6 N/m^3", "0 N/m^3", "0 N/m^3"])).summary()
    assert plain["prestress_supports"] == plain["supports"] == {"z0": "fixed", "z1": "fixed"}


# ----------------------------------------------------------------------------- PM4 to PM8

def test_pm4_a_warm_bar_held_axially_has_the_stress_of_the_same_traction():
    rise = 40.0
    rollers = {"z0": "roller", "z1": "roller", "left": "roller", "bottom": "roller"}
    data = bar(static=rollers, stress_free_temperature="300 K",
               prescribed_temperature={"z0": f"{300 + rise} K", "z1": f"{300 + rise} K"})
    data["materials"]["steel"].update(thermal_conductivity="50 W/(m K)", linear_expansion_coefficient="12e-6 1/K")
    warm, pressed = omega2(solved(data)), omega2(solved(pulled(-E * ALPHA * rise)))
    error = np.abs(warm / pressed - 1).max()
    print(f"PM4: {error:.2e}")
    assert error <= 1e-6 and abs(pressed[0] / omega2(solved(pulled(1.0)))[0] - 1) > 0.05    # the load matters


@pytest.mark.parametrize("order", [1, 2])
def test_pm5_the_frequency_vanishes_at_the_load_of_a_buckling_document(order):
    clamped = {"z0": "fixed"}
    buckling = bar(-1e8, order=order, supports=clamped, count=1)
    buckling["physics"]["bar"]["type"] = "mechanics.buckling3d"
    critical = 1e8 * float(solved(buckling).load_factor[0])
    unloaded = omega2(solved(bar(supports=clamped, order=order, body_force_density=["0 N/m^3"] * 3)))[0]
    ratio = omega2(solved(bar(-critical * (1 - 1e-6), order=order, supports=clamped)))[0] / unloaded
    print(f"PM5 order {order}: {ratio:.3e}")
    assert 0 < ratio <= 2e-6
    with pytest.raises(DocumentError) as err:
        solved(bar(-critical * (1 + 1e-6), order=order, supports=clamped))
    assert (err.value.code, err.value.path) == ("E-DOMAIN", P0)
    assert "at or above the buckling load" in str(err.value) and "mechanics.buckling3d" in str(err.value)


def test_pm6_no_stress_gives_the_frequencies_of_modes3d():
    data = bar(order=1, poisson=0.3, body_force_density=["0 N/m^3"] * 3)
    plain = copy.deepcopy(data)
    plain["physics"]["bar"] = {k: data["physics"]["bar"][k] for k in ("supports", "mode_count")}
    plain["physics"]["bar"]["type"] = "mechanics.modes3d"
    result = solved(data)
    error = np.abs(np.asarray(result.frequency) / solved(plain).modes.frequency - 1).max()
    print(f"PM6: {error:.2e}")
    assert error <= 1e-9
    assert "body_force_density [0, 0, 0]" in result.summary()["unloaded_frequencies"]
    assert "mechanics.modes3d" in result.summary()["unloaded_frequencies"]        # linear tetrahedra, as modes3d
    assert "mechanics.modes3d" not in solved(example()).summary()["unloaded_frequencies"]


def test_pm8_the_units_of_the_document_do_not_change_the_result():
    data = example()
    component = data["geometry"]["components"]["bar"]
    component["length_unit"] = "m"
    component["domain"] = {k: v / 1000 for k, v in component["domain"].items()}
    component["features"][0]["layers"][0]["thickness"] = 0.2
    data["mesh"]["element_size"] = "0.005 m"
    data["materials"]["steel"].update(youngs_modulus="200000 MPa", mass_density="7.85 g/cm^3")
    data["physics"]["bar"]["traction"]["z1"] = ["0 MPa", "0 GPa", "1e8 Pa"]
    error = np.abs(np.asarray(solved(data).frequency) / solved(example()).frequency - 1).max()
    print(f"PM8: {error:.2e}")
    assert error <= 1e-9


# ----------------------------------------------------------------------------- the static state (after the review)

def warnings(document):
    return [(d.code, d.path, d.acknowledged) for d in document.diagnostics if d.code.startswith("W-PRESTRESS")]


@pytest.mark.parametrize("order", [1, 2])
def test_ps1_a_static_state_that_has_buckled_is_reported(order, tmp_path, capsys):
    """1 % below and above the load at which the bar buckles as the cantilever that the static solve holds."""
    buckling = bar(-1e8, order=order, supports={"z0": "fixed"}, count=1)
    buckling["physics"]["bar"]["type"] = "mechanics.buckling3d"
    critical = 1e8 * float(solved(buckling).load_factor[0])
    below, above = (solved(pulled(-critical * f, order=order)) for f in (0.99, 1.01))
    assert warnings(below.doc) == [] and below.summary()["unstable_static_modes"] == 0
    assert warnings(above.doc) == [("W-PRESTRESS-UNSTABLE", P0 + ".prestress_supports", None)]
    assert above.summary()["unstable_static_modes"] == above.response.unstable_static_modes >= 1
    said = next(d.message for d in above.doc.diagnostics if d.code == "W-PRESTRESS-UNSTABLE")
    assert "prestress_supports alone" in said and "mechanics.buckling3d" in said
    if order == 1:
        data = pulled(-critical * 1.01, order=1)
        model = tmp_path / "m.json"
        for reason, status in ((None, 3), ("a jig holds the bar while it is pressed", 0)):
            if reason:
                data["physics"]["bar"]["accept"] = {
                    "W-PRESTRESS-UNSTABLE": reason, "W-P1-LOCKING": "the linear mesh is what this case checks"}
            model.write_text(json.dumps(data), encoding="utf-8")
            assert main(["run", str(model), "-q", "--strict", "-o", str(tmp_path / f"o{status}")]) == status
        assert "W-PRESTRESS-UNSTABLE" in capsys.readouterr().err


def test_ps6_a_support_that_only_the_static_solve_has_is_reported():
    """The review's case: a bar warmed between two walls and then let go at one of them."""
    data = bar(supports={"z0": "fixed"}, static={"z0": "fixed", "z1": "fixed"}, stress_free_temperature="300 K",
               prescribed_temperature={"z0": "340 K", "z1": "340 K"})
    data["materials"]["steel"].update(thermal_conductivity="50 W/(m K)", linear_expansion_coefficient="12e-6 1/K")
    document = Document.from_dict(data)
    document.validate()
    where = P0 + ".prestress_supports"
    assert warnings(document) == [("W-PRESTRESS-SUPPORT-RELEASED", where, None)]
    said = next(d.message for d in document.diagnostics if d.code == "W-PRESTRESS-SUPPORT-RELEASED")
    assert "holds z1: x, y, z and supports does not" in said and "z0" not in said and "constant load" in said
    free = {d.path for d in document.diagnostics if d.code == "I-DEFAULT-BOUNDARY"}
    assert P0 + ".supports.z1" in free and P0 + ".supports.z0" not in free
    data["physics"]["bar"]["accept"] = {"W-PRESTRESS-SUPPORT-RELEASED": "the wall's push stays on"}
    assert warnings(Document.from_dict(data)) == [("W-PRESTRESS-SUPPORT-RELEASED", where, "the wall's push stays on")]


@pytest.mark.parametrize("supports, static, said", [
    ({"z0": "fixed"}, None, None), ({"z0": "fixed"}, {"z0": "fixed"}, None),
    ({"z0": "fixed", "z1": "fixed"}, {"z0": "fixed"}, None), ({"z0": "fixed", "z1": "fixed"}, {"z0": "fixed", "z1": "roller"}, None),
    ({"z0": "fixed", "z1": "roller"}, {"z0": "fixed", "z1": "fixed"}, "z1: tangential"),
    ({"z0": "fixed"}, {"z0": "fixed", "left": "roller", "top": "fixed"}, "left: normal; top: x, y, z")])
def test_ps6_only_released_components_are_named(supports, static, said):
    document = Document.from_dict(bar(supports=supports, static=static, body_force_density=["1 N/m^3", "0 N/m^3", "0 N/m^3"]))
    found = [d.message for d in document.diagnostics if d.code == "W-PRESTRESS-SUPPORT-RELEASED"]
    assert len(found) == (said is not None) and (said is None or f"holds {said} and" in found[0])


# ----------------------------------------------------------------------------- SP2: the static solution

@pytest.mark.parametrize("order, thermal", [(1, False), (1, True), (2, True)])
def test_sp2_the_static_solution_is_that_of_the_static_document(order, thermal):
    """Registered 2026-12-23 (1e-12 of the largest value): the loads on the static supports, solved by the static type."""
    data = two_materials(order)
    entry = data["physics"]["bar"]
    if not thermal:
        for key in ("stress_free_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
                    "heat_source_density"):
            del entry[key]
        for material in data["materials"].values():
            del material["thermal_conductivity"], material["linear_expansion_coefficient"]
    result = solved(data)
    alone = copy.deepcopy(data)
    p = alone["physics"]["bar"]
    p["supports"] = p.pop("prestress_supports")
    del p["mode_count"]
    p["type"] = "mechanics.thermoelastic3d" if thermal else "mechanics.elasticity3d"
    if not thermal:                                      # that type has linear tetrahedra only
        del p["element_order"]
    if thermal:                                          # that type takes no mechanical load: compare the heat alone
        for d in (entry, p):
            for key in ("traction", "gauge_pressure", "body_force_density"):
                d.pop(key)
        result = solved(data)
    static = solved(alone)
    for ours, theirs in ((result.response.static_displacement, static.displacement),
                         (result.response.static_stress, static.stress),
                         (result.static_von_mises_stress, static.von_mises_stress)):
        ours, theirs = np.asarray(ours), np.asarray(theirs)
        assert ours.shape == theirs.shape and np.abs(ours - theirs).max() <= 1e-12 * np.abs(theirs).max()
    state, stress = result.summary()["static_state"], result.static_von_mises_stress
    assert state["maximum_von_mises_stress"] == {"value": stress.max(), "unit": "Pa"}
    assert state["tetrahedron"] == stress.argmax() and state["region"] in ("steel", "brass")
    size = np.linalg.norm(result.response.static_displacement, axis=1)
    assert state["maximum_displacement"] == {"value": size.max(), "unit": "m"} and state["node"] == size.argmax()


def test_sp2_the_stress_of_ten_node_tetrahedra_is_the_volume_mean():
    """Every load at element order 2 (1e-10): the mean of a straight element's strain is its gradient at the centroid."""
    result = solved(two_materials(2))
    mesh = QuadraticMesh3D(result.mesh)
    x, tets = np.asarray(result.mesh.nodes), np.asarray(mesh.tets)
    grad = np.linalg.inv(x[tets[:, 1:4]] - x[tets[:, :1]]).transpose(0, 2, 1)
    grad = np.concatenate([-grad.sum(axis=1, keepdims=True), grad], axis=1)              # of the vertex functions
    at = {tuple(p): i for i, p in enumerate(np.round(np.asarray(mesh.nodes) * 1e9).astype(int).tolist())}
    u, t = np.asarray(result.response.static_displacement), np.asarray(result.temperature)
    slope, warm = np.zeros((len(tets), 3, 3)), np.zeros(len(tets))
    for a in range(4):                                   # at the centroid a vertex function L (2 L - 1) has the slope 0
        warm += -t[tets[:, a]] / 20
        for b in range(a):
            edge = [at[tuple(p)] for p in np.round((x[tets[:, a]] + x[tets[:, b]]) / 2 * 1e9).astype(int).tolist()]
            slope += np.einsum("ti,tj->tij", u[edge], grad[:, a] + grad[:, b])           # 4 La Lb
            warm += t[edge] / 5
    brass = np.asarray(result.mesh.regions) == list(result.mesh.region_names).index("brass")
    e, nu, alpha = (np.where(brass, b, s) for s, b in ((200e9, 100e9), (0.3, 0.35), (12e-6, 19e-6)))
    strain = (slope + slope.transpose(0, 2, 1)) / 2 - (alpha * (warm - 290.0))[:, None, None] * np.eye(3)
    lam, mu = e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))
    want = 2 * mu[:, None, None] * strain + (lam * np.trace(strain, axis1=1, axis2=2))[:, None, None] * np.eye(3)
    # nodes are matched through rounded positions, the edge midpoints included
    assert np.abs(result.response.static_stress - want).max() <= 1e-10 * np.abs(want).max()


def test_sp2_a_zero_load_has_a_zero_static_solution():
    result = solved(bar(order=1, body_force_density=["0 N/m^3"] * 3))
    assert not result.response.static_displacement.any() and not result.response.static_stress.any()


# ----------------------------------------------------------------------------- refusals

@pytest.fixture
def no_solve(monkeypatch):
    import galerkin.prestressed_modes3d
    import galerkin.thermal3d

    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.prestressed_modes3d, "solve_prestressed_modes_3d", boom)
    monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", boom)


def edit(**changes):
    def apply(data):
        entry = data["physics"]["bar"]
        for key, value in changes.items():
            if value is None:
                entry.pop(key)
            else:
                entry[key] = value
    return apply


def drop_density(data):
    del data["materials"]["steel"]["mass_density"]


HEAT = dict(stress_free_temperature="300 K", prescribed_temperature={"z0": "310 K"})
REFUSALS = {
    "no load": (edit(traction=None), "E-KEY-MISSING", P0),
    "no supports": (edit(supports={}), "E-KEY-MISSING", P0 + ".supports"),
    "empty static supports": (edit(prestress_supports={}), "E-KEY-MISSING", P0 + ".prestress_supports"),
    "loose static supports": (edit(prestress_supports={"z0": "roller"}), "E-CONTRACT", P0 + ".prestress_supports"),
    "loose supports": (edit(supports={"z0": "roller"}), "E-CONTRACT", P0 + ".supports"),
    "unknown support": (edit(supports={"lid": "fixed"}), "E-SELECTION-UNKNOWN", P0 + ".supports.lid"),
    "unknown static support": (edit(prestress_supports={"lid": "fixed"}), "E-SELECTION-UNKNOWN",
                               P0 + ".prestress_supports.lid"),
    "unknown load": (edit(traction={"lid": ["0 Pa", "0 Pa", "1 Pa"]}), "E-SELECTION-UNKNOWN", P0 + ".traction.lid"),
    "a load the static supports hold": (edit(prestress_supports=None), "E-CONTRACT", P0 + ".traction.z1"),
    "two loads on a face": (edit(gauge_pressure={"z1": "1 Pa"}), "E-CONTRACT", P0 + ".gauge_pressure.z1"),
    "a traction of two entries": (edit(traction={"z1": ["1 Pa", "0 Pa"]}), "E-VALUE-FORM", P0 + ".traction.z1"),
    "no element order": (edit(element_order=None), "E-KEY-MISSING", P0 + ".element_order"),
    "element order 3": (edit(element_order=3), "E-VALUE-FORM", P0 + ".element_order"),
    "no mode count": (edit(mode_count=None), "E-KEY-MISSING", P0 + ".mode_count"),
    "no modes": (edit(mode_count=0), "E-DOMAIN", P0 + ".mode_count"),
    "too many modes": (edit(mode_count=101), "E-DOMAIN", P0 + ".mode_count"),
    "no density": (drop_density, "E-PROPERTY-MISSING", "materials.steel.mass_density"),
    "half a heat": (edit(stress_free_temperature="300 K"), "E-CONTRACT", P0 + ".stress_free_temperature"),
    "the other half": (edit(prescribed_temperature={"z0": "300 K"}), "E-KEY-MISSING", P0 + ".prescribed_temperature"),
    "heat without conductivity": (edit(**HEAT), "E-PROPERTY-MISSING", "materials.steel.thermal_conductivity"),
    **{f"{key} on the entry": (edit(**{key: value}), "E-CONTRACT", f"{P0}.{key}") for key, value in (
        ("youngs_modulus", "1 GPa"), ("mass_density", "1 kg/m^3"), ("linear_expansion_coefficient", "1e-6 1/K"),
        ("force", ["1 N", "0 N", "0 N"]),
        ("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"]), ("plane", "strain"),
        ("excitation_direction", [0, 0, 1]), ("rotation", {}), ("angular_velocity", "1 rad/s"))},
    "an absolute pressure": (edit(absolute_pressure={"z1": "1 Pa"}), "E-ABSOLUTE-AS-LOAD", P0 + ".absolute_pressure"),
    "a transient study": (lambda d: d.update(study={"type": "transient", "time": {"unit": "s", "values": [0, 1]}}), None,
                          "study"),
    "plots": (lambda d: d["results"].update(plots=True), "E-CONTRACT", "results.plots"),
    "a 2d component": (lambda d: d["geometry"]["components"]["bar"].update(dimension="2d"), "E-CONTRACT",
                       "geometry.components.bar.dimension"),
    "a mesh too fine": (lambda d: d["mesh"].update(element_size="1 mm"), "E-MESH-COUNT", "mesh.element_size"),
}


@pytest.mark.parametrize("name", REFUSALS)
def test_refusals_come_before_any_solve(name, no_solve):
    change, code, path = REFUSALS[name]
    data = example()
    change(data)
    with pytest.raises(DocumentError) as err:
        solved(data)
    found = [(d.code, d.path) for d in err.value.diagnostics if d.code.startswith("E-")] or [(err.value.code, err.value.path)]
    assert any(c == (code or c) and (p or "").startswith(path) if code is None else (c, p) == (code, path)
               for c, p in found), found


def test_a_singular_stiffness_is_not_called_a_buckling_load_alone(monkeypatch):
    """The engine counts negative eigenvalues when it can; without the count both causes are named."""
    import galerkin.prestressed_modes3d as engine

    def singular(*args, **kwargs):
        raise ValueError("the solid under these loads has no positive definite stiffness: the loads are at or above the "
                         "buckling load (solve_linear_buckling_3d gives it) (a diagonal pivot vanished)")
    monkeypatch.setattr(engine, "solve_prestressed_modes_3d", singular)
    with pytest.raises(DocumentError) as err:
        solved(example())
    assert (err.value.code, err.value.path) == ("E-DOMAIN", P0)
    assert "at the buckling load, or the stiffness is numerically singular" in str(err.value)


def test_the_command_line_runs_the_example(tmp_path, capsys):
    assert main(["run", str(EXAMPLE), "-o", str(tmp_path / "out")]) == 0
    printed = capsys.readouterr().out
    assert "prestress_supports {'z0': 'fixed'}" in printed and "frequencies under load" in printed
    assert "body_force_density [0, 0, 0]" in printed
    assert {p.name for p in (tmp_path / "out").iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
