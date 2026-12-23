# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.rotating_modes3d``: Campbell diagrams, whirl and critical speeds of a spinning component, from a document.

The engine's physics is checked by tests/galerkin/test_rotating_modes3d*.py; these are checks of the document route.
Registered before the implementation (2026-12-23), thresholds never loosened:

- RM1: a run equals the direct engine calls of this file bit for bit, also on a mesh read back and in the saved file.
- RM2 to RM6: a shaft held at one end that spins about its own axis, against the geometrically exact beam of
  tests/_support/exact_beam.py: frequencies and critical speeds 1 %, the stationary frame's frequencies 1 % and every
  direction, the stationary frame rebuilt from the saved mode shape 1e-9, growth rates 5 %.
- RM7: a blade bent by its spin, "large" within 1 % of the beam; "small" warns and names the speed.
- RM9: at rest the frequencies of the prestressed solve, 1e-9. RM10: units, 1e-9.
- RM12 to RM17 (registered 2026-12-23, before the check was written): a static state that has buckled on its own supports,
  and a support that is let go, are reported; a shaft above its critical speed is not.
- the refusals, by code and path.

RM8 is in test_crosscheck_skfem_rotating_modes3d_documents.py.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from exact_beam import CLAMP, ExactBeam
from galerkin import QuadraticMesh3D
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.rotating_modes3d import campbell_diagram_3d, critical_speeds_3d, solve_rotating_modes_3d
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_rotating_modes3d, mesh3d_from_arrays,
                     mesh3d_to_arrays, run, solve_rotating_modes3d)
from simcase.cli import main

KIND = "mechanics.rotating_modes3d"
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
ROTOR, BLADE = EXAMPLES / "rotating_overhung_rotor.json", EXAMPLES / "rotating_blade_oblique.json"
E, RHO, B, LENGTH = 200e9, 7850.0, 0.01, 0.1
STEEL = dict(young=E, density=RHO)
P0 = "physics.rotor"
WARNING = "W-LARGE-STATIC-DEFORMATION"
SWEEP = ("angular_velocity", "frequency", "growth_rate", "whirl")
SHAPES = ("mass_normalized_displacement", "displacement", "relative_residual")


def example(path=ROTOR):
    return json.loads(path.read_text(encoding="utf-8"))


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def speeds(*values):
    return {"unit": "rad/s", "values": [float(v) for v in values]}


def rotor(size="5 mm", poisson=0, section=(10, 10), **entry):
    """The example's shaft without its critical speeds and shapes; ``None`` drops a key."""
    data = example()
    data["materials"]["steel"]["poisson_ratio"] = poisson
    data["geometry"]["components"]["rotor"]["domain"].update(xmax=section[0], ymax=section[1])
    p = data["physics"]["rotor"]
    del p["critical_speed_count"], p["mode_shape_speed"]
    p["position"] = [f"{section[0] / 2} mm", f"{section[1] / 2} mm", "0 mm"]
    p.update(entry)
    data["physics"]["rotor"] = {k: v for k, v in p.items() if v is not None}
    data["mesh"]["element_size"] = size
    return data


def warned(result):
    return [d for d in result.doc.diagnostics if d.code == WARNING]


# ----------------------------------------------------------------------------- RM1: the engine, bit for bit

def held(nodes, at, comps=range(3)):
    """{(node, component): 0.0} of the nodes with ``at`` true, in the order of the document route."""
    return {(int(n), c): 0.0 for n in np.flatnonzero(at) for c in comps}


def same(arrays, direct, names, source=None):
    for name in names:
        want = getattr(direct, (source or {}).get(name, name))
        assert arrays[name].dtype == want.dtype and np.array_equal(arrays[name], want), name


def direct_calls(result, given, at, count, form="small", critical=0):
    """The arrays of ``result`` are those of the engine on its mesh with the SI values ``given``."""
    omega, shown = at
    given = {**given, "mode_count": count}
    same(result.arrays(), campbell_diagram_3d(angular_velocity=omega, static_deformation=form, **given), SWEEP)
    same(result.arrays(), solve_rotating_modes_3d(angular_velocity=shown, static_deformation=form, **given), SHAPES)
    if critical:
        same(result.arrays(), critical_speeds_3d(**{**given, "mode_count": critical}),
             ("critical_angular_velocity", "critical_displacement"), {"critical_angular_velocity": "angular_velocity"})


@pytest.mark.parametrize("order", [1, 2])
def test_rm1_the_rotor_example_is_the_direct_engine_calls(order, tmp_path):
    data = example()
    data["physics"]["rotor"]["element_order"] = order
    result = solved(data)
    mesh = result.mesh if order == 1 else QuadraticMesh3D(result.mesh)
    given = dict(mesh=mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0,
                 prescribed_displacement=held(mesh.nodes, np.abs(mesh.nodes[:, 2]) < 1e-9), rotation_axis=(0, 0, 1),
                 position=(0.005, 0.005, 0.0))
    turn = np.pi / 30                                       # rad/s of 1 rpm
    omega = [0.0, 15000 * turn, 30000 * turn, 45000 * turn, 60000 * turn]
    np.testing.assert_allclose(result.angular_velocity, omega, rtol=1e-15)
    omega = result.angular_velocity.tolist()
    direct_calls(result, given, (omega, omega[2]), 4, critical=2)
    if order == 1:                                          # an existing mesh, and one read back
        built = build_thermal3d_mesh(data)
        for again in (built, mesh3d_from_arrays(mesh3d_to_arrays(built, data), data)):
            check_rotating_modes3d(data, again)
            other = solve_rotating_modes3d(data, again, verbose=False).arrays()
            assert all(np.array_equal(other[k], v) for k, v in result.arrays().items())
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert str(f["result_format"]) == KIND + "-result-v1"
        assert str(f["field_layout"]) == f"rotating-modes3d-p{order}-node-regions-v1"
        for name, value in result.arrays().items():
            assert np.array_equal(f[name], value), name


def two_materials(order, form="small", length=30):
    """Two layers, an oblique axis off the body, an oblique traction and other static supports."""
    data = rotor(section=(10, 10), poisson=0.3, element_order=order, mode_count=6, axisymmetric_rotor=None,
                 static_deformation=form, rotation_axis=[1, 2, 2], position=["3 mm", "-4 mm", "-20 mm"],
                 angular_velocity=speeds(4000, 0), mode_shape_speed="4000 rad/s",
                 prestress_supports={"z0": "roller", "left": "roller", "bottom": "roller"},
                 traction={"z1": ["20 MPa", "-10 MPa", "50 MPa"]})
    component = data["geometry"]["components"]["rotor"]
    component["domain"]["zmax"] = length
    component["features"][0]["layers"] = [{"name": "lower", "thickness": length / 2, "material": "steel"},
                                          {"name": "upper", "thickness": length / 2, "material": "brass"}]
    data["materials"]["brass"] = {"youngs_modulus": "100 GPa", "poisson_ratio": 0.35, "mass_density": "8500 kg/m^3"}
    return data


@pytest.mark.parametrize("form", ["small", "large"])
@pytest.mark.parametrize("order", [1, 2])
def test_rm1_two_materials_a_traction_and_static_supports_are_the_direct_engine_calls(order, form):
    result = solved(two_materials(order, form))
    mesh = result.mesh if order == 1 else QuadraticMesh3D(result.mesh)
    base, side, under = (np.abs(mesh.nodes[:, a]) < 1e-9 for a in (2, 0, 1))
    static = dict(sorted({**held(mesh.nodes, base, (2,)), **held(mesh.nodes, side, (0,)),
                          **held(mesh.nodes, under, (1,))}.items()))
    direct_calls(result, dict(
        mesh=mesh, youngs_modulus={"steel": 200e9, "brass": 100e9}, poisson_ratio={"steel": 0.3, "brass": 0.35},
        mass_density={"steel": 7850.0, "brass": 8500.0}, prescribed_displacement=held(mesh.nodes, base),
        prestress_displacement=static, traction={"z1": [20e6, -10e6, 50e6]}, rotation_axis=(1, 2, 2),
        position=(0.003, -0.004, -0.02)), ([4000.0, 0.0], 4000.0), 6, form)


def test_rm1_the_blade_example_is_the_direct_engine_calls():
    result = solved(example(BLADE))
    mesh = QuadraticMesh3D(result.mesh)
    omega = result.angular_velocity.tolist()
    direct_calls(result, dict(
        mesh=mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0,
        prescribed_displacement=held(mesh.nodes, np.abs(mesh.nodes[:, 2]) < 1e-9), rotation_axis=(0, 1, 1),
        position=(0.0075, 0.005, 0.0)), (omega, omega[2]), 4, "large")


# ----------------------------------------------------------------------------- RM2 to RM5: the overhung shaft

def shaft(width=B, depth=B, elements=4):
    return ExactBeam(length=LENGTH, width=width, depth=depth, poisson=0.0, elements=elements, **STEEL)


def beam_omega(speed, count=4, **section):
    """omega (rad/s) in the rotating frame of the reference beam, which spins about its own axis."""
    beam = shaft(**section)
    beam.settle(CLAMP, spin=(speed, 0, 0), steps=1)
    return beam.omega(CLAMP, count, spin=(speed, 0, 0))


@pytest.fixture(scope="module")
def overhung():
    """(the beam's two critical speeds, the run at rest and at 0.5 and 1.5 times the first one)."""
    critical = shaft().critical_speeds(CLAMP, (1, 0, 0), 2, highest=8e3)
    spin = [0.0, 0.5 * float(critical[0]), 1.5 * float(critical[0])]
    data = rotor(angular_velocity=speeds(*spin), critical_speed_count=2, mode_shape_speed=f"{spin[2]!r} rad/s")
    return critical, solved(data)


def test_rm2_the_frequencies_of_an_overhung_shaft_follow_the_exact_beam(overhung):
    _critical, result = overhung
    want = np.array([beam_omega(speed).real for speed in result.angular_velocity]) / (2 * np.pi)
    error = np.abs(result.frequency - want) / want[0]
    print(f"RM2: {error.max(axis=1)}")
    assert error.max() <= 1e-2
    assert np.abs(want[1] / want[0] - 1).min() > 0.04       # the spin matters far above the gate


@pytest.mark.slow
def test_rm2_the_frequencies_settle_with_the_mesh(overhung):
    critical, _result = overhung
    spin = [0.0, 1.5 * float(critical[0])]
    want = np.array([beam_omega(speed).real for speed in spin]) / (2 * np.pi)
    errors = [np.abs(solved(rotor(size=size, angular_velocity=speeds(*spin))).frequency - want) / want[0]
              for size in ("10 mm", "5 mm", "2.5 mm")]
    print(f"RM2 at b, b/2, b/4: {[float(e.max()) for e in errors]}")
    assert errors[0].max() > errors[1].max() and errors[-1].max() <= 1e-2


def test_rm3_its_critical_speeds(overhung):
    critical, result = overhung
    error = np.abs(result.critical_angular_velocity / critical - 1)
    print(f"RM3: {error}")
    assert error.max() <= 1e-2
    listed = result.summary()["critical_speeds"]
    assert [c["critical_angular_velocity"]["value"] for c in listed] == result.critical_angular_velocity.tolist()


def stationary_beam(speed):
    """Signed angular frequencies (forward positive) in the stationary frame. A lateral whirl of the beam at omega in the
    rotating frame turns at speed + omega or speed - omega; the weak gyroscopic effect keeps it near a frequency at
    rest, which only one of the two is."""
    rest = beam_omega(0.0).real
    out = []
    for omega in beam_omega(speed).real:
        out.append(min((speed + omega, speed - omega), key=lambda w: np.abs(np.abs(w) / rest - 1).min()))
    return np.array(out)


def test_rm4_the_stationary_frame(overhung):
    _critical, result = overhung
    rows = result.summary()["speeds"]
    assert all(m["stationary_frame"] is None and "at rest" in m["stationary_frame_absent"] for m in rows[0]["modes"])
    flipped, worst = 0, 0.0
    for row in rows[1:]:
        for mode, want in zip(row["modes"], stationary_beam(row["angular_velocity"]["value"])):
            seen = mode["stationary_frame"]
            assert seen["direction"] == ("forward" if want > 0 else "backward")
            worst = max(worst, abs(seen["frequency"]["value"] * 2 * np.pi / abs(want) - 1))
            flipped += (mode["whirl_in_rotating_frame"]["value"] > 0) != (want > 0)
    print(f"RM4: {worst:.2e}, {flipped} modes with another direction in the rotating frame")
    assert worst <= 1e-2 and flipped >= 1


def test_rm5_the_stationary_frame_rebuilt_from_the_saved_shapes(overhung):
    """The tip's path x(t) = R(Omega t) Re(phi exp(-i omega t)) holds two circular motions; the larger one, found from
    samples alone (Prony), is the one that the summary names."""
    _critical, result = overhung
    row = result.summary()["speeds"][2]
    spin = row["angular_velocity"]["value"]
    tip = np.abs(result.arrays()["node_coordinates"][:, 2] - LENGTH) < 1e-9
    worst = 0.0
    for mode, shape in zip(row["modes"], result.mass_normalized_displacement):
        x, y = shape[tip, 0].mean(), shape[tip, 1].mean()
        omega, seen = 2 * np.pi * mode["frequency"]["value"], mode["stationary_frame"]
        step = 0.7 / (spin + omega)
        t = step * np.arange(200)
        turn = np.exp(-1j * omega * t)
        path = np.exp(1j * spin * t) * ((x * turn).real + 1j * (y * turn).real)
        recurrence = np.linalg.lstsq(np.column_stack([path[1:-1], path[:-2]]), path[2:], rcond=None)[0]
        roots = np.roots([1, *-recurrence])
        size = np.abs(np.linalg.lstsq(np.vander(roots, 200, increasing=True).T, path, rcond=None)[0])
        turning = np.angle(roots[np.argmax(size)]) / step
        worst = max(worst, abs(abs(turning) / (2 * np.pi * seen["frequency"]["value"]) - 1))
        assert seen["direction"] == ("forward" if turning > 0 else "backward")
    print(f"RM5: {worst:.2e}")
    assert worst <= 1e-9


def test_rm6_unequal_stiffness_is_unstable_between_the_critical_speeds():
    section = dict(width=B, depth=1.2 * B)
    low, high = shaft(**section).critical_speeds(CLAMP, (1, 0, 0), 2, highest=9e3)
    middle = (low + high) / 2
    result = solved(rotor(section=(10, 12), axisymmetric_rotor=None, mode_count=2,
                         angular_velocity=speeds(0.5 * low, middle)))
    want = beam_omega(middle, **section).imag.max()
    s = result.summary()
    unstable = [m for m in s["speeds"][1]["modes"] if not m["stable"]]
    error = abs(unstable[0]["growth_rate"]["value"] / want - 1)
    print(f"RM6: growth {want:.6g} 1/s, {error:.2e}")
    assert len(unstable) == 1 and want > 0 and error <= 5e-2
    assert [row["stable"] for row in s["speeds"]] == [True, False]
    assert s["unstable_speeds"]["angular_velocity"]["values"] == [result.angular_velocity[1]]
    assert any("unstable, growth" in line for line in result.report())


# ----------------------------------------------------------------------------- RM7: the bent blade

SPIN = 810.0                                                # rad/s: the tip moves by a fifth of the length


def blade(form, *values, size="5 mm"):
    data = example(BLADE)
    data["physics"]["blade"].update(static_deformation=form, angular_velocity=speeds(*values))
    del data["physics"]["blade"]["mode_shape_speed"]
    data["mesh"]["element_size"] = size
    return data


def test_rm7_the_large_form_follows_the_exact_beam():
    beam = ExactBeam(length=0.2, width=0.015, depth=0.01, poisson=0.3, **STEEL)
    axis = np.array([1.0, 0.0, 1.0]) / np.sqrt(2)           # the beam lies along its x; the document's along z
    beam.settle(CLAMP, spin=SPIN * axis)
    want = beam.omega(CLAMP, 4, spin=SPIN * axis).real / (2 * np.pi)
    error = np.abs(solved(blade("large", SPIN)).frequency[0] / want - 1)
    print(f"RM7: {error}")
    assert error.max() <= 1e-2


def test_rm7_the_small_form_says_where_it_ends():
    data = blade("small", 600, 0, SPIN, 50, size="10 mm")
    result = solved(data)
    found, = warned(result)
    assert found.severity == "warning" and found.path == "physics.blade.angular_velocity"
    assert found.message.startswith("at 600 rad/s") and '"static_deformation": "large"' in found.message
    assert "2 of the 4 speeds" in found.message
    s = result.summary()
    assert [row["static_deformation_in_range"] for row in s["speeds"]] == [False, True, False, True]
    assert s["static_deformation"]["form"] == "small"
    assert s["static_deformation"]["first_speed_outside_range"] == {"value": 600.0, "unit": "rad/s"}
    data["physics"]["blade"]["accept"] = {WARNING: "a first look"}
    assert warned(solved(data))[0].acknowledged == "a first look"


def test_rm7_a_shaft_that_stays_straight_has_no_warning(overhung):
    _critical, result = overhung
    s = result.summary()
    assert not warned(result) and all(row["static_deformation_in_range"] for row in s["speeds"])
    assert s["static_deformation"]["first_speed_outside_range"] is None


# ----------------------------------------------------------------------------- RM9, RM10

@pytest.mark.parametrize("order", [1, 2])
def test_rm9_at_rest_the_prestressed_frequencies(order):
    result = solved(two_materials(order))
    mesh = result.mesh if order == 1 else QuadraticMesh3D(result.mesh)
    base, side, under = (np.abs(mesh.nodes[:, a]) < 1e-9 for a in (2, 0, 1))
    want = solve_prestressed_modes_3d(
        mesh, youngs_modulus={"steel": 200e9, "brass": 100e9}, poisson_ratio={"steel": 0.3, "brass": 0.35},
        mass_density={"steel": 7850.0, "brass": 8500.0}, prescribed_displacement=held(mesh.nodes, base),
        prestress_displacement={**held(mesh.nodes, base, (2,)), **held(mesh.nodes, side, (0,)),
                                **held(mesh.nodes, under, (1,))},
        traction={"z1": [20e6, -10e6, 50e6]}, mode_count=6)
    error = np.abs(result.frequency[1] / want.frequency - 1).max()
    print(f"RM9 order {order}: {error:.2e}")
    assert error <= 1e-9 and np.abs(result.frequency[0] / want.frequency - 1).min() > 1e-4


def test_rm10_the_units_of_the_document_do_not_change_the_result():
    data = example()
    data["physics"]["rotor"]["element_order"] = 1
    given = solved(data)
    component = data["geometry"]["components"]["rotor"]
    component["length_unit"] = "m"
    component["domain"] = {k: v / 1000 for k, v in component["domain"].items()}
    component["features"][0]["layers"][0]["thickness"] = 0.1
    data["mesh"]["element_size"] = "0.005 m"
    data["materials"]["steel"].update(youngs_modulus="2e11 Pa", mass_density="7.85 g/cm^3")
    p = data["physics"]["rotor"]
    p["position"] = ["0.005 m", "5000 um", "0 m"]
    p["angular_velocity"] = {"unit": "deg/s", "values": [0, 90000, 180000, 270000, 360000]}
    p["mode_shape_speed"] = "180000 deg/s"
    ours = solved(data)
    error = max(np.abs(ours.frequency / given.frequency - 1).max(),
                np.abs(ours.critical_angular_velocity / given.critical_angular_velocity - 1).max())
    print(f"RM10: {error:.2e}")
    assert error <= 1e-9


# ----------------------------------------------------------------------------- RM12 to RM17: the static state itself

UNSTABLE, RELEASED = "W-PRESTRESS-UNSTABLE", "W-PRESTRESS-SUPPORT-RELEASED"
AREA, INERTIA = B * B, B ** 4 / 12


def codes(result):
    return [d.code for d in result.doc.diagnostics if d.severity == "warning"]


def pressed(stress, order=2, form="small", omega=(0.0, 100.0 / 3 * np.pi), **entry):
    """The 200 mm bar pressed (negative ``stress``, Pa) as a cantilever, then held at both ends and spun about its axis."""
    data = rotor(poisson=0.3, element_order=order, axisymmetric_rotor=None, static_deformation=form,
                 supports={"z0": "fixed", "z1": "fixed"}, prestress_supports={"z0": "fixed"},
                 traction={"z1": ["0 Pa", "0 Pa", f"{float(stress)!r} Pa"]}, angular_velocity=speeds(*omega), mode_count=2, **entry)
    component = data["geometry"]["components"]["rotor"]
    component["domain"]["zmax"] = 200
    component["features"][0]["layers"][0]["thickness"] = 200
    return data


def test_rm12_a_bar_that_buckled_before_it_was_held_is_reported():
    """Euler: the cantilever buckles at (2 n - 1)^2 pi^2 E I / (4 L^2), 103 and 925 MPa, once in each bending plane."""
    euler = np.pi ** 2 * E * INERTIA / (4 * 0.2 ** 2) / AREA
    assert euler < 600e6 < 9 * euler
    result = solved(pressed(-600e6))
    found, = [d for d in result.doc.diagnostics if d.code == UNSTABLE]
    assert found.path == P0 + ".prestress_supports" and "2 unstable modes" in found.message
    assert [row["unstable_static_modes"] for row in result.summary()["speeds"]] == [2, 2]


def test_rm13_the_count_starts_at_the_load_of_a_buckling_document():
    buckling = pressed(-1e8, order=1)
    p = buckling["physics"]["rotor"]
    buckling["physics"]["rotor"] = {"type": "mechanics.buckling3d", "supports": p["prestress_supports"],
                                    "traction": p["traction"], "mode_count": 1, "element_order": 1}
    critical = 1e8 * float(solved(buckling).load_factor[0])
    below, above = (solved(pressed(-critical * (1 + d), order=1, omega=(0.0,))) for d in (-1e-6, 1e-6))
    assert below.response.unstable_static_modes.tolist() == [0] and UNSTABLE not in codes(below)
    assert above.response.unstable_static_modes[0] >= 1 and UNSTABLE in codes(above)
    accepted = solved(pressed(-critical * (1 + 1e-6), order=1, omega=(0.0,), accept={UNSTABLE: "looked at"}))
    assert [d.acknowledged for d in accepted.doc.diagnostics if d.code == UNSTABLE] == ["looked at"]


def test_rm14_a_shaft_above_its_critical_speed_has_not_buckled(overhung):
    """K + K_sigma - K_c has negative eigenvalues there, K + K_sigma has none."""
    _critical, result = overhung
    same = solved(rotor(angular_velocity=speeds(*result.angular_velocity), critical_speed_count=2,
                        prestress_supports={"z0": "fixed"}))
    assert same.response.unstable_static_modes.tolist() == [0, 0, 0] == result.response.unstable_static_modes.tolist()
    assert same.critical.unstable_static_modes.tolist() == [0, 0] and not codes(same)
    np.testing.assert_allclose(same.frequency, result.frequency, rtol=1e-12)
    np.testing.assert_allclose(same.critical_angular_velocity, result.critical_angular_velocity, rtol=1e-12)


@pytest.mark.parametrize("stress", [-150e6, -600e6])
def test_rm15_the_large_form_does_not_keep_a_buckled_bar_silently(stress):
    """Newton can stay on the straight bar, an equilibrium that it cannot keep. (Linear tetrahedra lock: theirs buckles at
    179 MPa, not 103.)"""
    try:
        result = solved(pressed(stress, form="large", omega=(0.0,)))
    except DocumentError as exc:
        print(f"RM15 {stress:.0f}: refused")
        assert exc.code == "E-DOMAIN" and "static equilibrium" in str(exc)
    else:
        print(f"RM15 {stress:.0f}: {result.response.unstable_static_modes} unstable")
        assert UNSTABLE in codes(result)


def test_rm17_a_support_of_the_static_solve_that_is_let_go():
    data = rotor(size="10 mm", element_order=1, angular_velocity="3000 rpm", prestress_supports={"z0": "fixed", "z1": "fixed"})
    result = solved(data)
    found, = [d for d in result.doc.diagnostics if d.code == RELEASED]
    assert found.path == P0 + ".prestress_supports" and "z1: x, y, z" in found.message
    assert P0 + ".supports.z1" in [d.path for d in result.doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY"]


# ----------------------------------------------------------------------------- the summary

def test_the_summary_says_what_was_solved_and_in_which_frame():
    result = solved(two_materials(1))
    s = json.loads(json.dumps(result.summary(), default=float))
    assert s["physics_type"] == KIND and s["element_order"] == 1 and s["mode_count"] == 6
    assert s["supports"] == {"z0": "fixed"} and s["traction"] == {"z1": [20e6, -10e6, 50e6]}
    assert s["prestress_supports"] == {"z0": "roller", "left": "roller", "bottom": "roller"}
    assert s["rotation_axis"]["values"] == [1, 2, 2] and s["position"] == {"unit": "m", "values": [0.003, -0.004, -0.02]}
    assert s["frame"] == "rotating" and s["axisymmetric_rotor"] is False
    text = " ".join(s["notes"])
    for words in ("turns with the body", "need not be the same mode", "stationary bearing"):
        assert words in text
    assert [row["angular_velocity"]["value"] for row in s["speeds"]] == [4000, 0]       # the document's order
    for k, row in enumerate(s["speeds"]):
        assert [m["index"] for m in row["modes"]] == [1, 2, 3, 4, 5, 6]
        for key, name in (("frequency", "frequency"), ("growth_rate", "growth_rate"), ("whirl_in_rotating_frame", "whirl")):
            assert [m[key]["value"] for m in row["modes"]] == getattr(result, name)[k].tolist()
        assert all(m["stationary_frame"] is None and "does not declare" in m["stationary_frame_absent"]
                   for m in row["modes"])
    assert s["mode_shape_speed"] == {"value": 4000.0, "unit": "rad/s"}
    assert "critical_speeds" not in s and s["critical_speed_count"] == 0
    assert s["maximum_relative_residual"] == result.relative_residual.max()
    assert s["field_units"]["whirl"] == "1" and s["field_units"]["growth_rate"] == "1/s"


def test_the_axis_turns_the_whirl_with_it():
    """The other axis direction is the other spin: the same frequencies, and the senses keep their meaning about the
    axis. A mode's motion in space, seen from +z, reverses."""
    p = dict(angular_velocity=speeds(3000), mode_shape_speed="3000 rad/s", mode_count=2)
    up, down = solved(rotor(size="10 mm", **p)), solved(rotor(size="10 mm", rotation_axis=[0, 0, -2], **p))
    np.testing.assert_allclose(up.frequency, down.frequency, rtol=1e-9)
    np.testing.assert_allclose(up.whirl, down.whirl, atol=1e-6)
    assert up.whirl[0, 0] > 0.99 > -0.99 > up.whirl[0, 1]

    def seen_from_z(result):
        x, y = result.mass_normalized_displacement[..., 0], result.mass_normalized_displacement[..., 1]
        return np.sign((x.real * y.imag - x.imag * y.real).sum(axis=1))
    assert seen_from_z(up).tolist() == [1, -1] and seen_from_z(down).tolist() == [-1, 1]


def test_shapes_and_critical_speeds_are_optional():
    result = solved(rotor(size="10 mm", element_order=1, angular_velocity="3000 rpm"))
    arrays = result.arrays()
    assert arrays["frequency"].shape == (1, 4) and arrays["angular_velocity"].tolist() == [100 * np.pi]
    assert not {"mass_normalized_displacement", "displacement", "critical_angular_velocity"} & set(arrays)
    s = result.summary()
    assert s["mode_shape_speed"] is None and "maximum_relative_residual" not in s
    with pytest.raises(AttributeError):
        result.critical_displacement


# ----------------------------------------------------------------------------- refusals

@pytest.fixture
def no_solve(monkeypatch):
    import galerkin.rotating_modes3d as engine

    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    for name in ("solve_rotating_modes_3d", "campbell_diagram_3d", "critical_speeds_3d"):
        monkeypatch.setattr(engine, name, boom)


def edit(**changes):
    def apply(data):
        entry = data["physics"]["rotor"]
        for key, value in changes.items():
            if value is None:
                entry.pop(key)
            else:
                entry[key] = value
    return apply


REFUSALS = {
    "no axis": (edit(rotation_axis=None), "E-KEY-MISSING", P0 + ".rotation_axis"),
    "an axis of two entries": (edit(rotation_axis=[0, 1]), "E-VALUE-FORM", P0 + ".rotation_axis"),
    "a zero axis": (edit(rotation_axis=[0, 0, 0]), "E-DOMAIN", P0 + ".rotation_axis"),
    "no point": (edit(position=None), "E-KEY-MISSING", P0 + ".position"),
    "a point of two entries": (edit(position=["0 m", "0 m"]), "E-VALUE-FORM", P0 + ".position"),
    "no speed": (edit(angular_velocity=None), "E-KEY-MISSING", P0 + ".angular_velocity"),
    "a negative speed": (edit(angular_velocity="-3000 rpm"), "E-DOMAIN", P0 + ".angular_velocity"),
    "a speed twice": (edit(angular_velocity=speeds(1, 2, 1)), "E-DOMAIN", P0 + ".angular_velocity"),
    "101 speeds": (edit(angular_velocity=speeds(*range(101))), "E-DOMAIN", P0 + ".angular_velocity"),
    "a speed in Hz": (edit(angular_velocity="50 Hz"), "E-UNIT-NOT-ACCEPTED", P0 + ".angular_velocity"),
    "shapes at another speed": (edit(mode_shape_speed="1 rpm"), "E-DOMAIN", P0 + ".mode_shape_speed"),
    "21 critical speeds": (edit(critical_speed_count=21), "E-DOMAIN", P0 + ".critical_speed_count"),
    "critical speeds of the large form": (edit(static_deformation="large"), "E-CONTRACT", P0 + ".critical_speed_count"),
    "another form": (edit(static_deformation="medium"), "E-VALUE-FORM", P0 + ".static_deformation"),
    "an axis beside the body": (edit(position=["0 mm", "5 mm", "0 mm"]), "E-CONTRACT", P0 + ".axisymmetric_rotor"),
    "no element order": (edit(element_order=None), "E-KEY-MISSING", P0 + ".element_order"),
    "no supports": (edit(supports={}), "E-KEY-MISSING", P0 + ".supports"),
    "loose supports": (edit(supports={"z0": "roller"}), "E-CONTRACT", P0 + ".supports"),
    "loose static supports": (edit(prestress_supports={"z0": "roller"}), "E-CONTRACT", P0 + ".prestress_supports"),
    "unknown support": (edit(supports={"lid": "fixed"}), "E-SELECTION-UNKNOWN", P0 + ".supports.lid"),
    "a load the supports hold": (edit(traction={"z0": ["0 Pa", "0 Pa", "1 Pa"]}), "E-CONTRACT", P0 + ".traction.z0"),
    "no modes": (edit(mode_count=0), "E-DOMAIN", P0 + ".mode_count"),
    "no density": (lambda d: d["materials"]["steel"].pop("mass_density"), "E-PROPERTY-MISSING",
                   "materials.steel.mass_density"),
    "a mesh too fine": (lambda d: d["mesh"].update(element_size="1 mm"), "E-MESH-COUNT", "mesh.element_size"),
    "plots": (lambda d: d["results"].update(plots=True), "E-CONTRACT", "results.plots"),
    **{f"{key} on the entry": (edit(**{key: value}), "E-CONTRACT", f"{P0}.{key}") for key, value in (
        ("stress_free_temperature", "300 K"), ("prescribed_temperature", {"z0": "300 K"}),
        ("heat_source_density", "1 W/m^3"), ("rotation", {}), ("frequency", "50 Hz"), ("mass_density", "1 kg/m^3"),
        ("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"]), ("plane", "strain"))},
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


def test_a_rotor_is_declared_and_checked(no_solve):
    """10 x 12 mm: the moments across the axis are 44 % apart. 10 x 10.04 mm: 0.8 %, inside the tolerance."""
    with pytest.raises(DocumentError) as err:
        solved(rotor(section=(10, 12)))
    assert err.value.path == P0 + ".axisymmetric_rotor" and "not axisymmetric" in str(err.value)
    data = rotor(section=(10, 10.04))
    check_rotating_modes3d(data, build_thermal3d_mesh(data))


@pytest.mark.parametrize("name, changes, words", [
    ("too few critical speeds", dict(rotation_axis=[0, 1, 0], position=["5 mm", "5 mm", "0 mm"], axisymmetric_rotor=None,
                                     critical_speed_count=20), "critical speed"),
    ("no static equilibrium", dict(static_deformation="large", rotation_axis=[0, 1, 0], position=["5 mm", "5 mm", "20 cm"],
                                   axisymmetric_rotor=None, angular_velocity="1e5 rad/s"), "equilibrium"),
])
def test_what_only_the_solve_knows_is_refused_with_the_engines_words(name, changes, words):
    with pytest.raises(DocumentError) as err:
        solved(rotor(size="10 mm", element_order=1, **changes))
    assert (err.value.code, err.value.path) == ("E-DOMAIN", P0) and words in str(err.value)


def test_a_speed_at_a_critical_speed_is_refused(monkeypatch):
    import galerkin.rotating_modes3d as engine

    def singular(*args, **kwargs):
        raise ValueError("a frequency is zero: the speed is a critical speed (a diagonal pivot vanished)")
    monkeypatch.setattr(engine, "campbell_diagram_3d", singular)
    with pytest.raises(DocumentError) as err:
        solved(example())
    assert (err.value.code, err.value.path) == ("E-DOMAIN", P0) and "is a critical speed" in str(err.value)


def test_the_command_line(tmp_path, capsys):
    data = example()
    data["physics"]["rotor"]["element_order"] = 1
    path = tmp_path / "rotor.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(path), "-o", str(tmp_path / "out")]) == 0
    printed = capsys.readouterr().out
    assert "frequencies in the rotating frame" in printed and "(30000 rpm)" in printed and "critical speeds:" in printed
    assert {p.name for p in (tmp_path / "out").iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
    data = blade("small", SPIN, size="10 mm")
    data["physics"]["blade"]["element_order"] = 1
    path = tmp_path / "blade.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(path), "-o", str(tmp_path / "loose")]) == 0
    assert main(["run", str(path), "-o", str(tmp_path / "strict"), "--strict"]) == 3
    assert WARNING in capsys.readouterr().err
