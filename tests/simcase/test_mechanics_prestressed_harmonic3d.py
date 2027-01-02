# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.prestressed_harmonic3d`` documents: the harmonic response of a body under static load (registered 2026-12-23).

PH1 the document is the direct engine call, bit for bit; PH2 and PH3 a bar clamped at both ends under an axial force
follows a Timoshenko beam written here; PH4 no static load gives ``mechanics.harmonic3d``; PH5 at 0 Hz the response is the
static deflection of the loaded stiffness; PH6 the load's work is what damping takes; PH8 an undamped run at a frequency of
``mechanics.prestressed_modes3d``; PH9 the document's units; PH10 the two prestress warnings; PH12 the resonance stands at
the loaded frequency. PH7 is ``test_crosscheck_skfem_prestressed_harmonic3d_documents.py``. PH4 to PH6 are consistency
checks. Lengths in mm in the documents, SI here.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse.linalg import splu

import test_mechanics_prestressed_modes3d as P
from galerkin import QuadraticMesh3D, _pencil3d, buckling3d
from galerkin.prestressed_harmonic3d import solve_prestressed_harmonic_3d
from galerkin.thermal3d import solve_steady_heat_3d
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_prestressed_harmonic3d, mesh3d_from_arrays,
                     mesh3d_to_arrays, solve_prestressed_harmonic3d)
from simcase.cli import main

KIND = "mechanics.prestressed_harmonic3d"
EXAMPLE = P.EXAMPLE.with_name("prestressed_harmonic_tension_bar.json")
P0, solved = P.P0, P.solved
STATIC_KEYS = ("traction", "gauge_pressure", "body_force_density", "stress_free_temperature", "prescribed_temperature",
               "inward_heat_flux", "convection", "heat_source_density")
SIDE = {"body_force_density": ["1e6 N/m^3", "0 N/m^3", "0 N/m^3"]}


def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def shaken(modes, frequency, harmonic=None, **entry):
    """The document of the modes under static load ``modes``, shaken instead of searched for modes."""
    data = copy.deepcopy(modes)
    p = data["physics"]["bar"]
    static = {key: p.pop(key) for key in STATIC_KEYS if key in p}
    del p["mode_count"]
    data["physics"]["bar"] = {**p, "type": KIND, "static_load": static, "harmonic_load": harmonic or copy.deepcopy(SIDE),
                              "frequency": {"unit": "Hz", "values": [float(f) for f in np.atleast_1d(frequency)]}, **entry}
    return data


def size(result):
    """The largest |u| at each frequency."""
    return np.linalg.norm(result.displacement, axis=2).max(axis=1)


# ----------------------------------------------------------------------------- PH2, PH3: the reference beam

def beam_middle(omega, force, length, load, alpha):
    """The deflection (exp(-i omega t)) at the middle of a clamped-clamped Timoshenko beam (nu = 0, kappa = 5/6) under the
    axial force ``force`` and the even line load ``load``: y = [w, (S + P) w' - S t, t, D t'] as in ``beam_block``."""
    shear, bend = 5 / 6 * P.E / 2 * P.AREA, P.E * P.INERTIA * (1 + force / (P.E * P.AREA))
    s, inertia = shear + force, P.RHO * (omega ** 2 + 1j * omega * alpha)
    m = np.zeros((5, 5), dtype=complex)                        # the fifth entry stays 1 and carries the load
    m[0, 1:3] = 1 / s, shear / s
    m[1, [0, 4]] = -P.AREA * inertia, -load
    m[2, 3] = 1 / bend
    m[3, 1:3] = -shear / s, shear - shear ** 2 / s - P.INERTIA * inertia
    scale = np.array([length, P.E * P.INERTIA / length ** 2, 1, P.E * P.INERTIA / length, 1])
    m = m / scale[:, None] * scale[None, :]
    whole, half = expm(m * length), expm(m * length / 2)
    start = np.zeros(5, dtype=complex)
    start[4] = 1
    start[[1, 3]] = np.linalg.solve(whole[np.ix_([0, 2], [1, 3])], -whole[[0, 2], 4])
    return (half @ start)[0] * length


def test_the_reference_beam_has_its_textbook_deflection():
    """Slender, at rest: q L^4 / (384 E I); and its response grows without bound at the root of ``beam_block``."""
    slender = 2.0
    assert beam_middle(0, 0, slender, 1.0, 0) == pytest.approx(slender ** 4 / 384 / P.E / P.INERTIA, rel=2e-3)
    force = 0.5 * P.critical_force(0.2)
    first = np.sqrt(P.beam_omega2(-force, 0.2, 1)[0])
    assert abs(beam_middle(first * (1 + 1e-7), -force, 0.2, 1.0, 0)) > 1e5 * abs(beam_middle(0, -force, 0.2, 1.0, 0))


def beam_error(ratio, mesh_size):
    """(amplitude ratio - 1, phase in degrees) of the middle at 0, 0.5, 0.9, 1.1 and 2 times the first frequency."""
    force, alpha = ratio * P.critical_force(0.2), 200.0
    omega = np.sqrt(P.beam_omega2(force, 0.2, 1)[0]) * np.array([0, 0.5, 0.9, 1.1, 2.0])
    data = shaken(P.pulled(force / P.AREA, size=mesh_size), omega / (2 * np.pi),
                  mass_proportional_damping_coefficient=f"{alpha} 1/s")
    result = solved(data)
    away = np.linalg.norm(result.arrays()["node_coordinates"] - [0.005, 0.005, 0.1], axis=1)
    assert away.min() < 1e-9
    want = np.array([beam_middle(w, force, 0.2, 1e6 * P.AREA, alpha) for w in omega])
    got = result.displacement[:, away.argmin(), 0] / want
    print(f"beam {ratio} {mesh_size}: {np.abs(got) - 1} {np.degrees(np.angle(got))}")
    return np.abs(got) - 1, np.degrees(np.angle(got))


@pytest.mark.parametrize("ratio", [2.0, -0.5, -0.9])
def test_ph2_a_loaded_bar_held_at_both_ends_answers_as_the_beam(ratio):
    amplitude, phase = beam_error(ratio, "5 mm")
    assert np.abs(amplitude).max() <= 0.02 and np.abs(phase).max() <= 2


@pytest.mark.slow
@pytest.mark.parametrize("ratio", [2.0, -0.5, -0.9])
def test_ph3_the_response_settles_with_the_mesh(ratio):
    errors = [np.abs(beam_error(ratio, mesh_size)[0]).max() for mesh_size in ("10 mm", "5 mm", "2.5 mm")]
    assert errors[2] < errors[1] < errors[0] and errors[2] <= 0.02


# ----------------------------------------------------------------------------- PH1: the engine, bit for bit

def assert_same(result, direct):
    arrays = result.arrays()
    for name in ("frequency", "displacement", "stress", "reaction_force", "relative_residual", "static_displacement",
                 "static_stress"):
        want = getattr(direct, name)
        want = want.reshape(len(want), -1, 9) if name == "stress" else want
        assert arrays[name].dtype == want.dtype and np.array_equal(arrays[name], want), name
    assert result.summary()["unstable_static_modes"] == direct.unstable_static_modes


@pytest.mark.parametrize("order", [1, 2])
def test_ph1_the_example_is_the_direct_engine_call(order, tmp_path):
    data = example()
    data["physics"]["bar"]["element_order"] = order
    result = solved(data)
    mesh = result.mesh if order == 1 else QuadraticMesh3D(result.mesh)
    z = mesh.nodes[:, 2]
    low, high = P.held(z, np.abs(z) < 1e-9, range(3)), P.held(z, np.abs(z - 0.2) < 1e-9, range(3))
    direct = solve_prestressed_harmonic_3d(
        mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0,
        prescribed_displacement=dict(sorted({**low, **high}.items())), prestress_displacement=low,
        frequency=[0, 600, 1200, 1250, 1400, 1500], static_load={"traction": {"z1": [0.0, 0.0, 100e6]}},
        body_force_density=[1e6, 0.0, 0.0], mass_proportional_damping_coefficient=80.0)
    assert_same(result, direct)
    built = build_thermal3d_mesh(data)
    for again in (built, mesh3d_from_arrays(mesh3d_to_arrays(built, data), data)):
        check_prestressed_harmonic3d(data, again)
        assert_same(solve_prestressed_harmonic3d(data, again, verbose=False), direct)
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert str(f["result_format"]) == KIND + "-result-v1"
        assert str(f["field_layout"]) == f"prestressed-harmonic3d-p{order}-node-tet-regions-v1"
        for name, value in result.arrays().items():
            assert np.array_equal(f[name], value), name
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["static_load"] == {"traction": {"z1": [0, 0, 1e8]}}
    assert summary["harmonic_load"] == {"body_force_density": [1e6, 0, 0]}
    assert summary["time_convention"] == "exp(-i omega t)" and "not added" in summary["amplitude_note"]
    rows = summary["frequencies"]
    assert [row["frequency"]["value"] for row in rows] == [0, 600, 1200, 1250, 1400, 1500]
    assert [row["maximum_displacement_amplitude"]["value"] for row in rows] == size(result).tolist()
    for j, row in enumerate(rows):
        for key, nodes in (("z0", low), ("z1", high)):
            total = [sum(direct.reaction_force[j, n, c] for n, k in nodes if k == c) for c in range(3)]
            got = row["reaction_force_by_support"][key]
            np.testing.assert_allclose(np.array(got["re"]) + 1j * np.array(got["im"]), total, rtol=1e-9, atol=1e-9)


#: with two_materials: loads that shake on faces of their own, and on one that a static load also acts on
SHAKING = {"traction": {"z1": ["1 MPa", "2 MPa", "0 Pa"]}, "gauge_pressure": {"top": "0.5 MPa"},
           "body_force_density": ["0 N/m^3", "0 N/m^3", "3e6 N/m^3"]}


@pytest.mark.parametrize("order", [1, 2])
def test_ph1_heat_and_every_load_together_are_the_direct_engine_calls(order):
    data = shaken(P.two_materials(order), [100, 9000], copy.deepcopy(SHAKING),
                  mass_proportional_damping_coefficient="50 1/s", stiffness_proportional_damping_coefficient="1e-7 s")
    result = solved(data)
    mesh = result.mesh if order == 1 else QuadraticMesh3D(result.mesh)
    x, y, z = mesh.nodes.T
    base, side, under = np.abs(z) < 1e-9, np.abs(x) < 1e-9, np.abs(y) < 1e-9
    heat = solve_steady_heat_3d(
        result.mesh, element_order=order, thermal_conductivity={"steel": 50.0, "brass": 110.0},
        prescribed_temperature={int(n): 300.0 for n in np.flatnonzero(base)}, inward_heat_flux={"z1": 5e4},
        convection={"top": (200.0, 310.0)}, heat_source_density={"steel": 0.0, "brass": 1e7})
    temperature = heat.temperature if order == 1 else heat.full_temperature
    assert_same(result, solve_prestressed_harmonic_3d(
        mesh, youngs_modulus={"steel": 200e9, "brass": 100e9}, poisson_ratio={"steel": 0.3, "brass": 0.35},
        mass_density={"steel": 7850.0, "brass": 8500.0}, prescribed_displacement=P.held(z, base, range(3)),
        prestress_displacement=dict(sorted({**P.held(z, base, (2,)), **P.held(z, side, (0,)), **P.held(z, under, (1,))}.items())),
        frequency=[100.0, 9000.0],
        static_load=dict(traction={"right": [-8e6, 0.0, 0.0], "z1": [20e6, -10e6, 50e6]}, body_force_density=[0.0, 2e8, -1e8],
                         temperature=temperature, stress_free_temperature=290.0,
                         linear_expansion_coefficient={"steel": 12e-6, "brass": 19e-6}),
        traction={"top": [0.0, -0.5e6, 0.0], "z1": [1e6, 2e6, 0.0]}, body_force_density=[0.0, 0.0, 3e6],
        mass_proportional_damping_coefficient=50.0, stiffness_proportional_damping_coefficient=1e-7))
    assert np.array_equal(result.arrays()["temperature"], temperature)
    s = result.summary()
    assert set(s["static_load"]) >= {"traction", "gauge_pressure", "body_force_density", "stress_free_temperature",
                                     "maximum_temperature"} and set(s["harmonic_load"]) == set(SHAKING)
    assert "elastic stiffness" in s["damping_note"]


@pytest.mark.parametrize("wide", ["static_load", "harmonic_load"])
def test_the_two_loads_may_act_on_overlapping_selections(wide):
    """One load on the end alone and the other on a selection made of that end and one side: every face carries what each
    load gives it, as when the same loads are written face by face."""
    whole = shaken(P.bar(order=1, length=40, supports={"z0": "fixed"}), [500])
    entry = whole["physics"]["bar"]
    entry["static_load"] = {"traction": {"z1": ["0 Pa", "2 MPa", "100 MPa"]}}
    entry["harmonic_load"] = {"traction": {"z1": ["1 MPa", "0 Pa", "0 Pa"]}}
    whole["geometry"]["components"]["bar"]["features"].append(                    # selections need the general mesher
        {"name": "core", "type": "box", "xmin": 3, "xmax": 7, "ymin": 3, "ymax": 7, "zmin": 10, "zmax": 30,
         "material": "steel"})
    apart = copy.deepcopy(whole)
    whole["geometry"]["components"]["bar"]["selections"] = {"corner": {"boundary": {"any": ["z1", "x1"]}}}
    load = entry[wide]["traction"].pop("z1")
    entry[wide]["traction"]["corner"] = load
    apart["physics"]["bar"][wide]["traction"]["x1"] = load
    a, b = solved(whole), solved(apart)
    for name in ("displacement", "static_displacement"):
        got, want = np.asarray(getattr(a, name)), np.asarray(getattr(b, name))
        assert np.abs(got - want).max() <= 1e-10 * np.abs(want).max(), name


# ----------------------------------------------------------------------------- PH4, PH5, PH6, PH8, PH9, PH12

def test_ph4_no_static_load_is_the_harmonic_document():
    data = shaken(P.bar(order=1, poisson=0.3, length=60, body_force_density=["0 N/m^3"] * 3), [0, 5e3, 3e4],
                  {"traction": {"right": ["2 MPa", "0 Pa", "1 MPa"]}, **SIDE},
                  mass_proportional_damping_coefficient="100 1/s", stiffness_proportional_damping_coefficient="1e-8 s")
    plain = copy.deepcopy(data)
    entry = plain["physics"]["bar"]
    plain["physics"]["bar"] = {"type": "mechanics.harmonic3d", **entry["harmonic_load"], **{key: entry[key] for key in (
        "supports", "frequency", "mass_proportional_damping_coefficient", "stiffness_proportional_damping_coefficient")}}
    got, want = solved(data), solved(plain)
    for name in ("displacement", "stress", "reaction_force"):
        a, b = got.arrays()[name], want.arrays()[name]
        error = np.abs(a - b).max() / np.abs(b).max()
        print(f"PH4 {name}: {error:.2e}")
        assert a.shape == b.shape and error <= 1e-10, name


def extended_solve(matrix, load):
    """The solution of a sparse system refined with residuals in extended precision."""
    rows, factor = matrix.tocsr(), splu(matrix.tocsc())
    data, x = rows.data.astype(np.longdouble), np.zeros(len(load), dtype=np.longdouble)
    for _ in range(6):
        x = x + factor.solve((load - np.add.reduceat(data * x[rows.indices], rows.indptr[:-1])).astype(float))
    return x.astype(float)


def test_ph5_at_rest_the_response_is_the_static_deflection_of_the_loaded_stiffness():
    """Post hoc: a cantilever of 100 mm at 0.9 of its buckling load. The registered comparison ran on 200 mm and does not
    hold with every BLAS kernel (5.4e-10 to 1.7e-9): plain double precision solves are off by as much there. The threshold
    was not changed."""
    clamped = {"z0": "fixed"}
    buckling = P.bar(-1e8, order=2, supports=clamped, count=1, length=100)
    buckling["physics"]["bar"]["type"] = "mechanics.buckling3d"
    pressed = -0.9e8 * float(solved(buckling).load_factor[0])
    result = solved(shaken(P.bar(pressed, order=2, supports=clamped, length=100), [0]))
    mesh = result.quadratic
    held = np.zeros(3 * mesh.num_nodes, dtype=bool)
    held[[3 * n + c for n, c in P.held(mesh.nodes, np.abs(mesh.nodes[:, 2]) < 1e-9, range(3))]] = True
    sigma, _ = buckling3d.prestress_state(
        mesh, youngs_modulus=P.E, poisson_ratio=0.0, prestress_displacement={(n, c): 0.0 for n in np.flatnonzero(held[::3]) for c in range(3)},
        traction={"z1": [0, 0, pressed]}, body_force_density=None, temperature=None, stress_free_temperature=None,
        linear_expansion_coefficient=None)
    loaded = (buckling3d.elastic_stiffness(mesh, P.E, 0.0) + buckling3d.geometric_stiffness(mesh, sigma)).tocsr()
    mass = _pencil3d.scalar_mass(mesh, 1.0)
    force = np.zeros((mesh.num_nodes, 3))
    force[:, 0] = 1e6 * np.asarray(mass.sum(axis=1)).ravel()                      # int N dV
    free = ~held
    want = np.zeros(3 * mesh.num_nodes)
    want[free] = extended_solve(loaded[free][:, free], force.ravel()[free])
    error = np.abs(result.displacement[0].ravel() - want).max() / np.abs(want).max()
    unloaded = size(solved(shaken(P.bar(order=2, supports=clamped, length=100, body_force_density=["0 N/m^3"] * 3), [0])))[0]
    print(f"PH5: {error:.2e}, {size(result)[0] / unloaded:.2f} times the unloaded deflection")
    assert error <= 1e-9 and 8 < size(result)[0] / unloaded < 12                  # 1 / (1 - 0.9)


@pytest.mark.parametrize("order", [1, 2])
def test_ph6_the_work_of_the_load_is_what_damping_takes(order):
    alpha, beta, hz = 300.0, 2e-7, np.array([2e3, 8e3])
    result = solved(shaken(P.two_materials(order), hz, {"body_force_density": ["1e6 N/m^3", "2e6 N/m^3", "0 N/m^3"]},
                           mass_proportional_damping_coefficient=f"{alpha} 1/s",
                           stiffness_proportional_damping_coefficient=f"{beta} s"))
    mesh = result.mesh if order == 1 else result.quadratic
    stiffness = buckling3d.elastic_stiffness(mesh, {"steel": 200e9, "brass": 100e9}, {"steel": 0.3, "brass": 0.35})
    mass = _pencil3d.vector_mass(_pencil3d.scalar_mass(mesh, {"steel": 7850.0, "brass": 8500.0}))
    volume = np.asarray(_pencil3d.scalar_mass(mesh, 1.0).sum(axis=1)).ravel()
    force = (volume[:, None] * [1e6, 2e6, 0]).ravel()
    for j, omega in enumerate(2 * np.pi * hz):
        u = result.displacement[j].ravel()
        given = np.real(np.vdot(force, -1j * omega * u))
        taken = omega ** 2 * np.real(alpha * np.vdot(u, mass @ u) + beta * np.vdot(u, stiffness @ u))
        print(f"PH6 order {order}: {given / taken - 1:.2e}")
        assert taken > 0 and abs(given / taken - 1) <= 1e-9


def test_ph8_an_undamped_run_at_a_loaded_frequency_is_refused_or_very_large():
    modes = P.bar(1e8, length=60, order=1, static={"z0": "fixed"})
    first = float(solved(modes).frequency[0])
    beside = size(solved(shaken(modes, [first * 0.999, first * 1.001]))).max()
    try:
        top = size(solved(shaken(modes, [first])))[0]
        print(f"PH8: {top / beside:.3g} times")
        assert top >= 100 * beside
    except DocumentError as exc:
        print(f"PH8: refused, {exc}")
        assert (exc.code, exc.path) == ("E-DOMAIN", P0 + ".frequency") and "mechanics.prestressed_modes3d" in str(exc)


def test_ph9_the_units_of_the_document_do_not_change_the_result():
    data = example()
    component = data["geometry"]["components"]["bar"]
    component["length_unit"] = "m"
    component["domain"] = {k: v / 1000 for k, v in component["domain"].items()}
    component["features"][0]["layers"][0]["thickness"] = 0.2
    data["mesh"]["element_size"] = "0.005 m"
    data["materials"]["steel"].update(youngs_modulus="200000 MPa", mass_density="7.85 g/cm^3")
    entry = data["physics"]["bar"]
    entry["static_load"]["traction"]["z1"] = ["0 MPa", "0 GPa", "1e8 Pa"]
    entry["harmonic_load"]["body_force_density"] = ["1e-3 N/mm^3", "0 N/m^3", "0 kN/m^3"]
    entry["frequency"] = {"unit": "kHz", "values": [0, 0.6, 1.2, 1.25, 1.4, 1.5]}
    got, want = (np.asarray(solved(d).displacement) for d in (data, example()))
    error = np.abs(got - want).max() / np.abs(want).max()
    print(f"PH9: {error:.2e}")
    assert error <= 1e-9


@pytest.mark.parametrize("ratio", [2.0, 0.0, -0.5])
def test_ph12_the_resonance_stands_at_the_loaded_frequency(ratio):
    """Damping ratio 0.5 % of the first mode, a sweep of 3 % to each side in steps of 0.1 %."""
    modes = P.pulled(ratio * P.critical_force(0.1) / P.AREA, count=1, length=100)
    first = float(solved(modes).frequency[0])
    unloaded = float(solved(P.pulled(0.0, count=1, length=100)).frequency[0])
    sweep = first * (1 + np.arange(-30, 31) / 1000)
    result = solved(shaken(modes, [*sweep, unloaded] if ratio else sweep,
                           mass_proportional_damping_coefficient=f"{2 * 0.005 * 2 * np.pi * first!r} 1/s"))
    amplitude = size(result)
    found, top = amplitude[:61], int(amplitude[:61].argmax())
    print(f"PH12 {ratio}: peak at {sweep[top] / first - 1:+.4f}, {found[top] / found[0]:.1f} times the edge")
    assert abs(sweep[top] / first - 1) <= 1e-3 + 1e-12
    assert np.all(np.diff(found[:top + 1]) > 0) and np.all(np.diff(found[top:]) < 0)          # one peak
    if ratio:
        assert abs(unloaded / first - 1) > 0.05 and amplitude[-1] < found[top] / 5            # and none without the load


# ----------------------------------------------------------------------------- PH10: the static state

def test_ph10_a_static_state_that_has_buckled_is_reported(tmp_path, capsys):
    buckling = P.bar(-1e8, order=1, supports={"z0": "fixed"}, count=1)
    buckling["physics"]["bar"]["type"] = "mechanics.buckling3d"
    critical = 1e8 * float(solved(buckling).load_factor[0])
    below, above = (shaken(P.pulled(-critical * f, order=1), [100]) for f in (0.99, 1.01))
    assert P.warnings(solved(below).doc) == []
    result = solved(above)
    assert P.warnings(result.doc) == [("W-PRESTRESS-UNSTABLE", P0 + ".prestress_supports", None)]
    assert result.summary()["unstable_static_modes"] >= 1
    model = tmp_path / "m.json"
    for reason, status in ((None, 3), ("a jig holds the bar while it is pressed", 0)):
        if reason:
            above["physics"]["bar"]["accept"] = {"W-PRESTRESS-UNSTABLE": reason, "W-P1-LOCKING": "this test's coarse mesh"}
        model.write_text(json.dumps(above), encoding="utf-8")
        assert main(["run", str(model), "-q", "--strict", "-o", str(tmp_path / f"o{status}")]) == status
    assert "W-PRESTRESS-UNSTABLE" in capsys.readouterr().err


def test_ph10_a_support_that_only_the_static_solve_has_is_reported():
    data = shaken(P.bar(1e6, supports={"z0": "fixed"}, static={"z0": "fixed", "left": "roller"}), [100])
    document = Document.from_dict(data)
    document.validate()
    assert P.warnings(document) == [("W-PRESTRESS-SUPPORT-RELEASED", P0 + ".prestress_supports", None)]


def test_notes_and_warnings_name_the_group_once():
    data = shaken(P.two_materials(1), [100])
    document = Document.from_dict(data)
    document.validate()
    document.validate()
    paths = [(d.code, d.path) for d in document.diagnostics]
    heat = [p for _c, p in paths if ".inward_heat_flux." in p]
    assert heat and all(p.startswith(P0 + ".static_load.") for p in heat) and len(set(paths)) == len(paths)


# ----------------------------------------------------------------------------- supports by component

def test_supports_by_component_equal_the_words_they_spell_out():
    """Added after the registration, when the modes documents took them: both solves, bit for bit, and the summary's echo."""
    zero = lambda axes: {c: "0 mm" for c in axes}
    words = shaken(P.bar(2e7, order=1, length=40, supports={"z0": "fixed", "z1": "roller"},
                         static={"z0": "fixed", "left": "roller"}, poisson=0.3), [500])
    comps = copy.deepcopy(words)
    p = comps["physics"]["bar"]
    del p["supports"], p["prestress_supports"]
    p["prescribed_displacement"] = {"z0": zero("xyz"), "z1": zero("z")}
    p["prestress_displacement"] = {"z0": zero("xyz"), "left": zero("x")}
    a, b = solved(words), solved(comps)
    left, right = a.arrays(), b.arrays()
    assert left.keys() == right.keys() and all(np.array_equal(left[k], right[k]) for k in left)
    s = b.summary()
    assert s["supports"] == {} and set(s["prescribed_displacement"]) == {"z0", "z1"} and set(s["prestress_displacement"]) == {"z0", "left"}
    assert set(s["frequencies"][0]["reaction_force_by_support"]) == {"z0", "z1"} and "prestress_displacement" not in a.summary()
    found = P.warnings(b.doc)
    assert [(c, w) for c, w, _r in found] == [("W-PRESTRESS-SUPPORT-RELEASED", P0 + ".prestress_displacement")]


def test_a_roller_against_a_component_is_compared_on_the_mesh():
    data = shaken(P.bar(2e7, order=1, length=40, supports={"z0": "fixed"}, static={"z0": "fixed", "left": "roller"}), [500])
    data["physics"]["bar"]["prescribed_displacement"] = {"left": {"y": "0 mm"}}
    document = Document.from_dict(copy.deepcopy(data))
    document.validate()
    assert P.warnings(document) == []
    (found,) = P.warnings(solved(data).doc)
    assert found[:2] == ("W-PRESTRESS-SUPPORT-RELEASED", P0 + ".prestress_supports")


# ----------------------------------------------------------------------------- refusals

@pytest.fixture
def no_solve(monkeypatch):
    import galerkin.prestressed_harmonic3d
    import galerkin.thermal3d

    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.prestressed_harmonic3d, "solve_prestressed_harmonic_3d", boom)
    monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", boom)


def edit(group=None, **changes):
    def apply(data):
        entry = data["physics"]["bar"]
        entry = entry if group is None else entry[group]
        for key, value in changes.items():
            if value is None:
                entry.pop(key)
            else:
                entry[key] = value
    return apply


S, H = P0 + ".static_load", P0 + ".harmonic_load"
ZERO_HEAT = dict(stress_free_temperature="300 K", prescribed_temperature={"z0": "310 K"})
REFUSALS = {
    "no static load": (edit(static_load=None), "E-KEY-MISSING", S),
    "an empty static load": (edit(static_load={}), "E-KEY-MISSING", S),
    "no harmonic load": (edit(harmonic_load=None), "E-KEY-MISSING", H),
    "an empty harmonic load": (edit(harmonic_load={}), "E-KEY-MISSING", H),
    **{f"{key} on the entry": (edit(**{key: value}), "E-CONTRACT", f"{P0}.{key}") for key, value in (
        ("traction", {"z1": ["0 Pa", "0 Pa", "1 Pa"]}), ("gauge_pressure", {"z1": "1 Pa"}),
        ("body_force_density", ["0 N/m^3"] * 3), ("stress_free_temperature", "300 K"), ("mode_count", 3),
        ("modal_damping_ratio", 0.01), ("excitation_direction", [0, 0, 1]), ("angular_velocity", "1 rad/s"),
        ("youngs_modulus", "1 GPa"))},
    "a face held by a word and by component": (edit(prescribed_displacement={"z0": {"x": "0 mm"}}), "E-CONTRACT",
                                               P0 + ".prescribed_displacement.z0"),
    "a support that moves": (edit(supports={"z0": "fixed"}, prescribed_displacement={"z1": {"x": "1 mm"}}), "E-DOMAIN",
                             P0 + ".prescribed_displacement.z1.x"),
    "empty static components": (edit(prestress_displacement={}), "E-KEY-MISSING", P0 + ".prestress_displacement"),
    "a shaft that slides": (edit(supports=None, prescribed_displacement={z: {"x": "0 mm", "y": "0 mm"} for z in ("z0", "z1")}),
                            "E-CONTRACT", P0 + ".prescribed_displacement"),
    "a temperature that shakes": (edit(H[len(P0) + 1:], prescribed_temperature={"z0": "300 K"}), "E-CONTRACT",
                                  H + ".prescribed_temperature"),
    "an absolute static pressure": (edit("static_load", absolute_pressure={"z1": "1 Pa"}), "E-ABSOLUTE-AS-LOAD",
                                    S + ".absolute_pressure"),
    "an absolute harmonic pressure": (edit("harmonic_load", absolute_pressure={"z1": "1 Pa"}), "E-ABSOLUTE-AS-LOAD",
                                      H + ".absolute_pressure"),
    "a static load on a held face": (edit(prestress_supports=None), "E-CONTRACT", S + ".traction.z1"),
    "a harmonic load on a held face": (edit("harmonic_load", traction={"z1": ["1 Pa", "0 Pa", "0 Pa"]}), "E-CONTRACT",
                                       H + ".traction.z1"),
    "an unknown static face": (edit("static_load", traction={"lid": ["0 Pa", "0 Pa", "1 Pa"]}), "E-SELECTION-UNKNOWN",
                               S + ".traction.lid"),
    "an unknown harmonic face": (edit("harmonic_load", gauge_pressure={"lid": "1 Pa"}), "E-SELECTION-UNKNOWN",
                                 H + ".gauge_pressure.lid"),
    "two static loads on a face": (edit("static_load", gauge_pressure={"z1": "1 Pa"}), "E-CONTRACT", S + ".gauge_pressure.z1"),
    "a harmonic traction of two entries": (edit("harmonic_load", traction={"left": ["1 Pa", "0 Pa"]}), "E-VALUE-FORM",
                                           H + ".traction.left"),
    "half a heat": (edit("static_load", stress_free_temperature="300 K"), "E-CONTRACT", S + ".stress_free_temperature"),
    "the other half": (edit("static_load", prescribed_temperature={"z0": "300 K"}), "E-KEY-MISSING",
                       S + ".prescribed_temperature"),
    "heat without conductivity": (edit("static_load", **ZERO_HEAT), "E-PROPERTY-MISSING", "materials.steel.thermal_conductivity"),
    "no frequency": (edit(frequency=None), "E-KEY-MISSING", P0 + ".frequency"),
    "a negative frequency": (edit(frequency="-1 Hz"), "E-DOMAIN", P0 + ".frequency"),
    "a repeated frequency": (edit(frequency={"unit": "Hz", "values": [1, 1]}), "E-DOMAIN", P0 + ".frequency"),
    "negative damping": (edit(mass_proportional_damping_coefficient="-1 1/s"), "E-DOMAIN",
                         P0 + ".mass_proportional_damping_coefficient"),
    "no supports": (edit(supports={}), "E-KEY-MISSING", P0 + ".supports"),
    "empty static supports": (edit(prestress_supports={}), "E-KEY-MISSING", P0 + ".prestress_supports"),
    "loose static supports": (edit(prestress_supports={"z0": "roller"}), "E-CONTRACT", P0 + ".prestress_supports"),
    "no element order": (edit(element_order=None), "E-KEY-MISSING", P0 + ".element_order"),
    "no density": (P.drop_density, "E-PROPERTY-MISSING", "materials.steel.mass_density"),
    "plots": (lambda d: d["results"].update(plots=True), "E-CONTRACT", "results.plots"),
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
    assert (code, path) in found, found
    text = str(err.value)
    if ".static_load" in path or ".harmonic_load" in path:                     # no message names a key where it is not
        assert "physics.bar.traction" not in text and "physics.bar.gauge_pressure" not in text


def test_static_loads_past_the_buckling_load_are_refused():
    with pytest.raises(DocumentError) as err:
        solved(shaken(P.pulled(-8e9, order=1), [100]))
    assert (err.value.code, err.value.path) == ("E-DOMAIN", S) and "at or above the buckling load" in str(err.value)


def test_the_top_level_loads_say_where_they_belong():
    data = example()
    data["physics"]["bar"]["traction"] = {"z1": ["0 Pa", "0 Pa", "1 Pa"]}
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    assert "static_load" in str(err.value) and "harmonic_load" in str(err.value)


def test_the_command_line_runs_the_example(tmp_path, capsys):
    assert main(["validate", str(EXAMPLE)]) == 0
    assert main(["run", str(EXAMPLE), "-o", str(tmp_path / "out")]) == 0
    said = capsys.readouterr().out
    assert "static loads: traction" in said and "harmonic loads: body_force_density" in said and "1250 Hz: max |u|" in said
    assert (tmp_path / "out" / "fields.npz").exists()


# ----------------------------------------------------------------------------- too few elements in bending

def locking(result):
    return [(d.code, d.path, d.acknowledged) for d in result.doc.diagnostics if d.code in ("W-P1-LOCKING", "W-P2-THIN-PLATE")]


def test_a_slender_body_on_linear_tetrahedra_is_reported(tmp_path, monkeypatch):
    """Until 2026-12-23 the example at element_order 1 gave a twentieth of the response at 1300 Hz without a word."""
    from simcase import mesh3d_locking
    data = example()
    data["physics"]["bar"]["frequency"]["values"] = [0, 600, 1200, 1300, 1350, 1500]          # those of the example until 2027-01-02
    fine = solved(data)
    data["physics"]["bar"]["element_order"] = 1
    coarse = solved(data)
    at = list(coarse.arrays()["frequency"]).index(1300.0)
    assert coarse.maximum_displacement_amplitude[at] < 0.1 * fine.maximum_displacement_amplitude[at]
    assert locking(coarse) == [("W-P1-LOCKING", "mesh.element_size", None)] and locking(fine) == []
    (said,) = [d.message for d in coarse.doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert "use element_order 2" in said and "reaches 100 mm from its supports" in said
    path = tmp_path / "bar.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(path), "--out", str(tmp_path / "out"), "--strict"]) == 3
    data["physics"]["bar"]["accept"] = {"W-P1-LOCKING": "a comparison of the orders"}
    assert locking(solved(data))[0][2] == "a comparison of the orders"
    monkeypatch.setattr(mesh3d_locking, "warn", lambda *args, **more: None)
    plain = solved(data).arrays()
    assert all(np.array_equal(v, plain[k], equal_nan=v.dtype.kind in "fc") for k, v in coarse.arrays().items())


def test_a_thin_plate_on_long_ten_node_tetrahedra_is_reported():
    data = example()
    (comp,) = data["geometry"]["components"].values()
    comp["domain"] = {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100, "zmin": 0, "zmax": 1}
    comp["features"] = [{"name": "plate", "type": "layers", "z0": 0,
                         "layers": [{"name": "sheet", "thickness": 1, "material": next(iter(data["materials"]))}]}]
    assert comp["length_unit"] == "mm"
    data["mesh"]["element_size"] = "20 mm"
    data["physics"]["bar"] = {"type": "mechanics.prestressed_harmonic3d", "supports": {"left": "fixed", "right": "fixed", "top": "fixed", "bottom": "fixed"},
                              "static_load": {"body_force_density": ["0 N/m^3", "0 N/m^3", "-1 N/m^3"]},
                              "harmonic_load": {"body_force_density": ["0 N/m^3", "0 N/m^3", "1 N/m^3"]},
                              "frequency": {"unit": "Hz", "values": [0]}, "element_order": 2}
    assert locking(solved(data)) == [("W-P2-THIN-PLATE", "mesh.element_size", None)]
