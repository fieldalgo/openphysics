# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""load_cases of the three small-strain plasticity solvers: every load on a path of its own.

The criteria B2, S1 to S4, O1, O2, H1, C1, G1, G2, T1 and V1 were registered before the code. The n = 8 rows
of G1 and G2 run with OPENPHYSICS_PLASTIC_MODELS_GATES=1.
"""
from dataclasses import fields
import os

import numpy as np
import pytest

import plastic_models_cases as cases
import plastic_models_reference as reference
import test_plasticity3d as sphere
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.plasticity3d import PlasticityConvergenceError, solve_j2_plasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

GATES = os.environ.get("OPENPHYSICS_PLASTIC_MODELS_GATES") == "1"
E, NU, SY = 200e9, .3, 250e6
STEEL = dict(youngs_modulus=E, poisson_ratio=NU, yield_stress=SY)
J2 = reference.Chaboche(E=E, nu=NU, sy=SY, C=(), g=())
CHABOCHE = reference.Chaboche(Q=60e6, b=20.)
ES, C, PHI, PSI = 1e9, 1e6, np.deg2rad(25), np.deg2rad(10)
SOIL = dict(youngs_modulus=ES, poisson_ratio=NU, friction_angle=PHI, dilation_angle=PSI, cohesion=C)
MODELS = {"j2": (solve_j2_plasticity_3d, STEEL | dict(isotropic_hardening_modulus=10e9), SY/E, SY),
          "chaboche": (solve_chaboche_plasticity_3d, CHABOCHE.inputs, 1e-3, 200e6),
          "drucker_prager": (solve_drucker_prager_3d, SOIL, 3e-3, C)}
# One strain component each: eps_ij is the factor of its case.
COMPONENTS = {"xx": (0, 0), "yy": (1, 1), "zz": (2, 2), "xy": (0, 1), "xz": (0, 2), "yz": (1, 2)}


def differing(one, other, skip=()):
    """Names of the result fields that are not bit-identical."""
    def same(a, b):
        if isinstance(a, tuple):
            return len(a) == len(b) and all(np.array_equal(x, y) for x, y in zip(a, b))
        return np.array_equal(a, b)
    return [f.name for f in fields(one) if f.name not in skip
            and not same(getattr(one, f.name), getattr(other, f.name))]


def moved(mesh, end, *, axis=0):
    return {(int(n), axis): end for n in mesh.boundary[("x1", "y1", "z1")[axis]]}


def strain_cases(mesh):
    unit = {}
    for name, (i, j) in COMPONENTS.items():
        gradient = np.zeros((3, 3))
        gradient[i, j] = gradient[j, i] = 1.
        unit[name] = {"prescribed_displacement": cases.homogeneous(mesh, gradient)}
    return unit


def strain_factors(strains):
    return {name: [strain[i, j] for strain in strains] for name, (i, j) in COMPONENTS.items()}


@pytest.mark.parametrize("name", MODELS)
def test_b2_one_case_is_the_one_factor_call(name):
    solve, inputs, strain, stress = MODELS[name]
    mesh, path = cases.block(1, 2), [.5, 1.5, 3., 1., -1., 0.]
    supports, load = cases.rollers(mesh), dict(traction={"y1": (0., .1*stress, .05*stress)},
                                               body_force_density=(0., .1*stress, 0.))
    plain = solve(mesh, **inputs, prescribed_displacement=supports | moved(mesh, strain), load_factors=path, **load)
    case = solve(mesh, **inputs, prescribed_displacement=supports, load_factors={"only": path},
                 load_cases={"only": load | dict(prescribed_displacement=moved(mesh, strain))})
    assert differing(plain, case, ("load_factor", "applied_force", "load_case_names")) == []
    assert plain.load_case_names == () and case.load_case_names == ("only",)
    assert np.array_equal(case.load_factor[:, 0], plain.load_factor)
    assert np.array_equal(case.applied_force[0], plain.applied_force)
    assert np.max(plain.equivalent_plastic_strain) > 0


def tension_then_shear(order, steps):
    """The axial strain sy/E in one step, then the shear stress in equal steps to 60 degrees on the yield surface."""
    mesh, tau = cases.block(order), SY/np.sqrt(3)*np.sin(np.deg2rad(60))
    supports = {(int(n), 0): 0. for n in mesh.boundary["x0"]} | {(int(n), 2): 0. for n in mesh.boundary["z0"]}
    supports[int(np.flatnonzero(np.all(mesh.nodes == 0, axis=1))[0]), 1] = 0.
    shear = {"x0": (0., -tau, 0.), "x1": (0., tau, 0.), "y0": (-tau, 0., 0.), "y1": (tau, 0., 0.)}
    r = solve_j2_plasticity_3d(mesh, **STEEL, prescribed_displacement=supports, relative_tolerance=1e-13,
                               load_cases={"stretch": {"prescribed_displacement": moved(mesh, SY/E)},
                                           "shear": {"traction": shear}},
                               load_factors={"stretch": [1.]*(steps + 1), "shear": np.linspace(0, 1, steps + 1)})
    sigma, gamma, plastic, p = reference.tension_then_shear(E, NU, SY, tau)
    return (cases.relative(r.stress[:, 0, 0], sigma, sigma),
            cases.relative(r.plastic_strain[:, 0, 0], plastic, plastic),
            cases.relative(2*r.strain[:, 0, 1], gamma, gamma), cases.relative(r.equivalent_plastic_strain, p, p))


@pytest.mark.parametrize("order", [1, 2])
def test_s1_tension_held_then_shear(order):
    steps = np.array([10, 20, 40, 80])
    errors = np.array([tension_then_shear(order, n) for n in steps])
    assert np.max(errors[:, :2]) <= 1e-9, errors
    slope = -np.polyfit(np.log(steps), np.log(errors[:, 2:]), 1)[0]
    print("S1", order, errors.tolist(), slope)
    assert np.all((slope >= .9) & (slope <= 1.15)) and np.all(errors[-1, 2:] <= 1e-2), (errors, slope)


def confinement(p0, **more):
    return {"traction": {"x1": (-p0, 0., 0.), "y1": (0., -p0, 0.), "z1": (0., 0., -p0)} | more}


@pytest.mark.parametrize("cone, sign", [("compression", -1), ("tension", 1)])
@pytest.mark.parametrize("p0", [1e6, 3e6])
@pytest.mark.parametrize("steps", [1, 7])
def test_s2_triaxial_strength(cone, sign, p0, steps):
    mesh, axial = cases.block(2), sign*.02
    # Both cases move the face x = 1: the first by the axial strain of the confining pressure.
    squeeze = {"traction": {"y1": (0., -p0, 0.), "z1": (0., 0., -p0)},
               "prescribed_displacement": moved(mesh, -p0*(1 - 2*NU)/ES)}
    r = solve_drucker_prager_3d(mesh, **SOIL, cone=cone, prescribed_displacement=cases.rollers(mesh),
                                load_cases={"confinement": squeeze,
                                            "axial": {"prescribed_displacement": moved(mesh, axial)}},
                                load_factors={"confinement": [1.]*(steps + 1), "axial": np.linspace(0, 1, steps + 1)},
                                relative_tolerance=1e-13)
    stress, lateral, plastic = reference.triaxial(ES, NU, C, PHI, PSI, p0, axial)
    assert cases.relative(r.stress, np.diag([stress, -p0, -p0])) <= 1e-9
    assert cases.relative(r.strain[:, [1, 2], [1, 2]], lateral, abs(lateral)) <= 1e-9
    assert cases.relative(r.plastic_strain[:, 0, 0], plastic, abs(plastic)) <= 1e-9
    assert np.all(r.equivalent_plastic_strain_history[0] == 0)


def test_s3_a_load_past_the_triaxial_strength_stops_with_the_confinement_in_place():
    mesh, p0 = cases.block(2), 3e6
    strength = -p0 - reference.triaxial(ES, NU, C, PHI, PSI, p0, -.02)[0]
    with pytest.raises(PlasticityConvergenceError, match="confinement 1 towards 1, axial") as stopped:
        solve_drucker_prager_3d(mesh, **SOIL, prescribed_displacement=cases.rollers(mesh),
                                load_cases={"confinement": confinement(p0),
                                            "axial": {"traction": {"x1": (-strength, 0., 0.)}}},
                                load_factors={"confinement": [1, 1, 1, 1], "axial": [0, .5, .9, 1.2]})
    held, axial = stopped.value.load_factor
    assert held == 1. and .99 <= axial <= 1 + 1e-10


def out_of_phase(t, amplitude=.006):
    first, second = np.diag([1., -.45, -.55]), np.array([[0, .5, .1], [.5, 0, 0], [.1, 0, 0]])
    return amplitude*(np.sin(2*np.pi*t)*first + (1 - np.cos(2*np.pi*t))*second)


def test_s4_chaboche_strain_path():
    mesh, state, history = cases.block(), CHABOCHE.tensor_start(), []
    strains = [out_of_phase(t) for t in np.linspace(0, .75, 31)[1:]]
    for strain in strains:
        stress, state = CHABOCHE.tensor_step(state, strain)
        history.append(state[2])
    r = solve_chaboche_plasticity_3d(mesh, **CHABOCHE.inputs, prescribed_displacement={},
                                     load_cases=strain_cases(mesh), load_factors=strain_factors(strains))
    assert cases.relative(r.stress, stress, CHABOCHE.sy) <= 1e-9
    assert cases.relative(r.plastic_strain, state[0], .01) <= 1e-9
    assert cases.relative(r.back_stress, state[1], CHABOCHE.sy) <= 1e-9
    assert cases.relative(r.equivalent_plastic_strain_history, np.array(history)[:, None], .01) <= 1e-9


@pytest.mark.parametrize("cone", ["compression", "tension", "plane_strain"])
def test_s4_drucker_prager_strain_paths(cone):
    rng, mesh, seen = np.random.default_rng(14), cases.block(), set()
    for k in range(10):
        hardening, state, strains = (0., 50e6)[k % 2], (np.zeros((3, 3)), 0.), []
        for _ in range(3):
            a = rng.standard_normal((3, 3))
            strains.append(.0015*(a + a.T) + rng.uniform(-.002, .002)*np.eye(3))
            stress, state, branch = reference.drucker_prager_step(ES, NU, C, hardening, reference.cone(PHI, PSI, cone),
                                                                  state, strains[-1])
            seen.add(branch)
        r = solve_drucker_prager_3d(mesh, **SOIL, cone=cone, cohesion_hardening_modulus=hardening,
                                    prescribed_displacement={}, load_cases=strain_cases(mesh),
                                    load_factors=strain_factors(strains))
        assert cases.relative(r.stress, stress, C) <= 1e-9
        assert cases.relative(r.plastic_strain, state[0], 1e-3) <= 1e-9
        assert cases.relative(r.cohesion, C + hardening*state[1], C) <= 1e-9
    assert {"cone", "apex"} <= seen


def test_o1_the_order_of_plastic_loading_changes_the_stress():
    mesh, axial, shear = cases.block(), np.diag([1., -.5, -.5])*.004, np.zeros((3, 3))
    shear[0, 1] = shear[1, 0] = .003
    load_cases = {name: {"prescribed_displacement": cases.homogeneous(mesh, gradient)}
                  for name, gradient in (("axial", axial), ("shear", shear))}
    s = np.linspace(0, 1, 41)[1:]
    early, late, found = np.minimum(1, 2*s), np.maximum(0, 2*s - 1), {}
    for name, a, b in (("axial first", early, late), ("shear first", late, early), ("together", s, s)):
        state = J2.tensor_start()
        for one, other in zip(a, b):
            stress, state = J2.tensor_step(state, one*axial + other*shear)
        r = solve_j2_plasticity_3d(mesh, **STEEL, prescribed_displacement={}, load_cases=load_cases,
                                   load_factors={"axial": a, "shear": b})
        assert cases.relative(r.stress, stress, SY) <= 1e-9
        assert cases.relative(r.strain, axial + shear) <= 1e-12
        found[name] = r.stress[0, 0, 1]/SY
    assert found["axial first"] - found["shear first"] > .5, found


COMPARED = ("displacement", "stress", "plastic_strain", "reaction_force")


def test_o2_order_does_not_matter_where_it_should_not():
    mesh = cases.block(1, 2)
    supports = cases.rollers(mesh)
    pull, push = {"traction": {"x1": (SY, 0., 0.)}}, {"traction": {"y1": (0., -.4*SY, 0.)},
                                                      "prescribed_displacement": moved(mesh, .3*SY/E, axis=2)}
    both = {"traction": pull["traction"] | push["traction"],
            "prescribed_displacement": push["prescribed_displacement"]}

    def run(load_cases, load_factors, held=supports):
        return solve_j2_plasticity_3d(mesh, **MODELS["j2"][1], prescribed_displacement=held, load_cases=load_cases,
                                      load_factors=load_factors, relative_tolerance=1e-13)

    def close(one, other):
        return max(cases.relative(getattr(one, name), getattr(other, name), scale) for name, scale in zip(
            COMPARED, (SY/E, SY, SY/E, SY))) <= 1e-10
    two = {"pull": pull, "push": push}
    first = run(two, {"pull": [.4, .4], "push": [0., .4]})
    second = run(two, {"pull": [0., .4], "push": [.4, .4]})
    assert np.all(first.equivalent_plastic_strain == 0) and close(first, second)
    for path in ([.4], [.5, 1.2, .2]):                                              # elastic, then plastic
        assert close(run(two, {"pull": path, "push": path}), run({"both": both}, {"both": path}))
    path = {"pull": [.5, 1.2, 1.2], "push": [0., .3, 1.]}
    plastic, reversed_order = run(two, path), run({"push": push, "pull": pull}, path)
    assert np.max(plastic.equivalent_plastic_strain) > 0 and close(plastic, reversed_order)
    assert reversed_order.load_case_names == ("push", "pull")
    # A component held outside the cases and moved by one: the sum, bit for bit the case alone.
    assert differing(plastic, run(two, path, supports | moved(mesh, 0., axis=2))) == []


def test_h1_a_failed_increment_is_halved_along_the_line_of_all_factors():
    mesh = cases.block()
    clamp = {(int(n), c): 0. for n in mesh.boundary["x0"] for c in range(3)}
    # Few iterations: which increments fail then does not hang on rounding.
    hardening = dict(isotropic_hardening_modulus=10e9, iteration_limit=3)
    inputs = STEEL | hardening | dict(prescribed_displacement=clamp, load_cases={
        "side": {"traction": {"x1": (0., .55*SY, 0.)}},
        "across": {"traction": {"x1": (0., 0., .8*SY)}, "body_force_density": (0., 1e-3*SY, 0.)}})
    path = {"side": [.3, 1., .1], "across": [.2, 1.1, .4]}
    r = solve_j2_plasticity_3d(mesh, **inputs, load_factors=path)
    steps, targets = r.load_factor, np.column_stack(list(path.values()))
    print("H1", steps.tolist())
    assert len(steps) > len(targets)
    ends = [int(np.flatnonzero(np.all(steps == target, axis=1))[0]) for target in targets]
    assert ends == sorted(ends) and ends[-1] == len(steps) - 1
    start, begin = np.zeros(2), 0
    for end, target in zip(ends, targets):
        along = (steps[begin:end + 1] - start)/(target - start)
        assert np.max(np.abs(along[:, 0] - along[:, 1])) <= 1e-14
        assert np.all(np.diff(along[:, 0]) > 0) and along[0, 0] > 0
        start, begin = target, end + 1
    again = solve_j2_plasticity_3d(mesh, **inputs, load_factors=dict(zip(path, steps.T)))
    assert differing(r, again) == []


def test_c1_cancelling_cases_unload_the_body():
    mesh = cases.block(1, 2)
    clamp = {(int(n), c): 0. for n in mesh.boundary["x0"] for c in range(3)}
    inputs = MODELS["j2"][1] | dict(prescribed_displacement=clamp)
    pull = {"traction": {"x1": (1.1*SY, .1*SY, 0.)}}
    push = {"traction": {"x1": (-1.1*SY, -.1*SY, 0.)}}
    falling = solve_j2_plasticity_3d(mesh, **inputs, **pull, load_factors=[1., 0.])
    r = solve_j2_plasticity_3d(mesh, **inputs, load_cases={"pull": pull, "push": push},
                               load_factors={"pull": [1., 1.], "push": [0., 1.]})
    assert np.array_equal(r.load_factor, [[1, 0], [1, 1]]) and np.max(r.plastic_strain) > 1e-4
    for name in ("displacement", "plastic_strain", "equivalent_plastic_strain"):
        assert cases.relative(getattr(r, name), getattr(falling, name)) <= 1e-9
    assert np.max(np.abs(r.applied_force.sum(axis=0))) == 0


def pressures(inner, outer):
    return {"inner": {"traction": {"inner": lambda p, normal: -inner*normal}},
            "outer": {"traction": {"outer": lambda p, normal: -outer*normal}}}


def confined_errors(n):
    """Drucker-Prager sphere, both faces under p0, then the inner pressure raised to plastic radii 1.2a, 1.5a."""
    p0, mesh = 3e6, QuadraticMesh3D(sphere.sphere_octant(n))
    exact = [reference.confined_sphere(ES, NU, C, reference.cone(PHI, PSI), sphere.A_IN, sphere.B_OUT,
                                       radius*sphere.A_IN, p0) for radius in (1.2, 1.5)]
    middle, top = exact[0][0]/p0, exact[1][0]/p0
    path = np.concatenate([np.linspace(1, middle, 6), np.linspace(middle, top, 6)[1:]])
    r = solve_drucker_prager_3d(mesh, **SOIL, prescribed_displacement=sphere.symmetry(mesh), curved_faces=cases.CURVED,
                                load_cases=pressures(p0, p0), load_factors={"inner": path, "outer": np.ones(11)})
    assert np.array_equal(r.load_factor[:, 0], path)
    return np.array([np.abs(cases.radial_means(mesh, r.displacement_history[k]) - np.array(e[1:]))/abs(e[1])
                     for k, e in ((5, exact[0]), (10, exact[1]))])


THETA = np.linspace(0, 2.5*np.pi, 41)[1:]
INNER, OUTER = np.sin(THETA), 1 - np.cos(THETA)


def out_of_phase_run(n, steps=40, **options):
    mesh = QuadraticMesh3D(sphere.sphere_octant(n))
    return mesh, solve_chaboche_plasticity_3d(
        mesh, **CHABOCHE.inputs, prescribed_displacement=sphere.symmetry(mesh), curved_faces=cases.CURVED,
        load_cases=pressures(250e6, 125e6), load_factors={"inner": INNER[:steps], "outer": OUTER[:steps]}, **options)


def out_of_phase_errors(n, turns=(7, 23, 39)):
    turns = list(turns)
    mesh, r = out_of_phase_run(n, turns[-1] + 1)
    assert len(r.load_factor) == turns[-1] + 1
    exact = reference.chaboche_sphere(CHABOCHE, sphere.A_IN, sphere.B_OUT, 250e6*INNER, outer=125e6*OUTER)[turns]
    ours = np.array([cases.radial_means(mesh, r.displacement_history[k]) for k in turns])
    return np.abs(ours - exact)/np.abs(exact[:, :1])


def test_g1_confined_sphere_coarse():
    errors = [confined_errors(n) for n in (3, 4)]
    print("G1 coarse", errors)
    assert np.all(errors[1] < errors[0]), errors


def test_g2_sphere_under_pressures_out_of_phase_coarse():
    errors = [out_of_phase_errors(n, (7, 23)) for n in (3, 4)]
    print("G2 coarse", errors)
    assert np.all(errors[1] < errors[0]), errors


if GATES:
    @pytest.mark.parametrize("case", [confined_errors, out_of_phase_errors])
    def test_g1_g2_registered_spheres(case):
        errors = np.array([case(n) for n in (4, 6, 8)])
        order = -np.polyfit(np.log([4, 6, 8]), np.log(errors.reshape(3, -1)), 1)[0]
        print(case.__name__, errors.tolist(), order)
        assert np.all(errors[-1] <= 2e-2) and np.all(order >= 1.), (errors, order)
        assert np.all(np.diff(errors, axis=0) < 0), errors


def test_t1_newton_is_quadratic():
    _, r = out_of_phase_run(4, relative_tolerance=1e-13)
    forces = np.einsum("kc,cni->kni", r.load_factor, r.applied_force)
    scale = np.max(np.linalg.norm(forces.reshape(len(forces), -1), axis=1))
    before = np.vstack([np.zeros(len(r.stress)), r.equivalent_plastic_strain_history[:-1]])
    plastic = np.any(r.equivalent_plastic_strain_history > before, axis=1)
    last = [pairs[-1] for history, on in zip(r.residual_history, plastic) if on
            and (pairs := cases.quadratic_constants([history], scale)).size]
    print("T1", len(last), int(plastic.sum()), max(last))
    assert len(last) >= 20 and max(last) <= 20, last


LOAD = {"traction": {"x1": (1., 0., 0.)}}


@pytest.mark.parametrize("solve, inputs", [m[:2] for m in MODELS.values()], ids=list(MODELS))
@pytest.mark.parametrize("change, error, message", [
    ({"load_cases": {}}, ValueError, "nonempty mapping"),
    ({"load_cases": [LOAD]}, ValueError, "nonempty mapping"),
    ({"load_cases": {1: LOAD, "b": LOAD}}, ValueError, "nonempty text, got 1"),
    ({"load_cases": {"a": {"force": 1.}, "b": LOAD}}, ValueError, r"\['a'\] has unknown entries \['force'\]"),
    ({"load_cases": {"a": {}, "b": LOAD}}, ValueError, r"\['a'\] must map at least one"),
    ({"load_cases": {"a": {"traction": None}, "b": LOAD}}, ValueError, r"\['a'\] has no load"),
    ({"load_cases": {"a": {"traction": {}}, "b": LOAD}}, ValueError, r"\['a'\] has no load"),
    ({"load_cases": {"a": {"traction": {"x1": ("1 MPa", 0., 0.)}}, "b": LOAD}}, TypeError, "SI numbers only"),
    (LOAD, ValueError, "belong inside the cases"),
    ({"body_force_density": (0., 0., 1.)}, ValueError, "belong inside the cases"),
    ({"prescribed_displacement": "moved"}, ValueError, "must be zero"),
    ({"load_factors": [1.]}, ValueError, "must map every case name"),
    ({"load_factors": {"a": [1.], "c": [1.]}}, ValueError,
     r"missing factors: \['b'\], factors without a case: \['c'\]"),
    ({"load_factors": {"a": [1., 2.], "b": [1.]}}, ValueError, "got 'a': 2, 'b': 1"),
    ({"load_factors": {"a": [], "b": []}}, ValueError, r"load_factors\['a'\] must be a nonempty"),
    ({"load_factors": {"a": [1.], "b": [np.nan]}}, ValueError, r"load_factors\['b'\] must be .* finite"),
    ({"load_factors": {"a": [[1.]], "b": [1.]}}, ValueError, r"load_factors\['a'\]"),
    ({"load_cases": None}, ValueError, "load_cases is not given"),
    ({"prescribed_displacement": {}}, ValueError, "rigid"),
])
def test_v1_refusals(solve, inputs, change, error, message):
    mesh = cases.block()
    given = dict(prescribed_displacement=cases.rollers(mesh), load_cases={"a": LOAD, "b": LOAD},
                 load_factors={"a": [1.], "b": [1.]}) | change
    if given["prescribed_displacement"] == "moved":
        given["prescribed_displacement"] = cases.rollers(mesh, 1e-6)
    with pytest.raises(error, match=message):
        solve(mesh, **inputs, **given)


@pytest.mark.parametrize("solve, inputs", [m[:2] for m in MODELS.values()], ids=list(MODELS))
def test_v1_all_factors_zero_takes_no_step(solve, inputs):
    mesh = cases.block()
    supports = dict(prescribed_displacement=cases.rollers(mesh))
    plain = solve(mesh, **inputs, **supports, **LOAD, load_factors=[0])
    r = solve(mesh, **inputs, **supports, load_cases={"a": LOAD, "b": LOAD}, load_factors={"a": [0, 0], "b": [0, 0]})
    assert plain.load_factor.shape == (0,) and r.load_factor.shape == (0, 2)
    assert differing(plain, r, ("load_factor", "applied_force", "load_case_names")) == []
    assert np.all(r.displacement == 0) and r.residual_history == ()


@pytest.mark.parametrize("case", ["traction", "prescribed_displacement", "body_force_density", "load_factors"])
def test_v1_jax_values_in_a_case_are_refused(case):
    jnp = pytest.importorskip("jax").numpy
    mesh = cases.block()
    load = {"traction": {"traction": {"x1": jnp.array([1., 0., 0.])}},
            "prescribed_displacement": {"prescribed_displacement": {(7, 0): jnp.asarray(1e-6)}},
            "body_force_density": {"body_force_density": jnp.array([1., 0., 0.])}}.get(case, LOAD)
    factors = jnp.array([1.]) if case == "load_factors" else [1.]
    for solve, inputs, *_ in MODELS.values():
        with pytest.raises(TypeError):
            solve(mesh, **inputs, prescribed_displacement=cases.rollers(mesh), load_cases={"a": load},
                  load_factors={"a": factors})
