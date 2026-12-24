# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""solve_progressive_shell: ply discount per triangle, against the section route and equilibrium.

Bounds were registered before the first run; docs/packages/galerkin/laminate_failure.md has the results.
"""
import numpy as np
import pytest
from test_laminate_failure_gates import (ANGLES, EPS, GRAPHITE, GRAPHITE_FULL, GRAPHITE_STRENGTH, KAPPA, SIDES,
                                         distorted, stack)

from galerkin import laminate_failure as lf
from galerkin.laminate_crack_band import PlyFractureEnergy, solve_crack_band_shell
from galerkin.laminated_plate import laminate_stiffness, solve_laminated_plate
from galerkin.mesh import rectangle_mesh
from galerkin.shell import FacetLaminates, planar_shell_mesh, solve_laminated_shell

RULE = dict(strengths=GRAPHITE_STRENGTH, criterion="maximum_stress", matrix_stiffness_retention=0.3,
            fiber_stiffness_retention=1e-3)
HOT = dict(linear_expansion_coefficient=(2e-8, 2.25e-5))


def strain_path(layers, eps, kappa, dt):
    """The section under a growing given strain: N and M from the present stiffness at every step."""
    n = len(layers)
    matrix, fibre, level, out = np.zeros(n, bool), np.zeros(n, bool), 0.0, []
    while not fibre.all():
        now = [p if not (m or f) else lf._discounted(p, 0.3 if m else 1.0, 1e-3 if f else 1.0)
               for p, m, f in zip(layers, matrix, fibre)]
        q = laminate_stiffness(now)
        load = dict(membrane_force_per_width=q.extensional_stiffness @ eps - q.coupling_stiffness @ kappa,
                    moment_per_width=q.coupling_stiffness @ eps - q.bending_stiffness @ kappa)
        mech = lf.laminate_ply_stresses(now, **load).mechanical_stress
        # the thermal part at zero strain: -Q alpha dT in ply axes
        free = np.zeros((n, 3))
        for i, p in enumerate(now):
            (e1, e2), nu = p.youngs_modulus, p.poisson_ratio
            a1, a2 = p.linear_expansion_coefficient or (0.0, 0.0)
            d = 1 - nu * nu * e2 / e1
            free[i] = [-dt * (e1 * a1 + nu * e2 * a2) / d, -dt * (nu * e2 * a1 + e2 * a2) / d, 0.0]
        best = {}
        x, y, s = 1500e6, (40e6, 246e6), 68e6
        for i in range(n):
            for h in range(3):
                for c, (up, down, name) in enumerate(((x, x, "fiber"), (*y, "matrix"), (s, s, "shear"))):
                    if fibre[i] or (c and matrix[i]) or mech[i, h, c] == 0:
                        continue
                    r = ((up if mech[i, h, c] > 0 else -down) - free[i, c]) / mech[i, h, c]
                    key = (i, name == "fiber")
                    best[key] = min(best.get(key, np.inf), r)
        low = min(best.values())
        level = max(level, low)
        hit = {k for k, r in best.items() if r <= low * (1 + 1e-9)}
        out.append((level, hit))
        for i, f in hit:
            (fibre if f else matrix)[i] = True
    return out


@pytest.mark.parametrize("turn", [False, True])
@pytest.mark.parametrize("dt", [None, -60.0])
def test_f4_uniform_patch_to_the_last_ply(turn, dt):
    layers = stack(ANGLES, 2e-3, **GRAPHITE, **HOT)
    c, s = np.cos(0.4), np.sin(0.4)
    q = np.array([[1, 0, 0], [0, c, -s], [0, s, c]]) @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]) if turn else np.eye(3)

    def displacement(x):
        y = (x @ q)[:, :2]
        return np.column_stack([y @ EPS, 0.5 * np.einsum("qi,ij,qj->q", y, KAPPA, y)]) @ q.T

    def rotation(x):
        b = (x @ q)[:, :2] @ KAPPA
        return np.column_stack([b[:, 1], -b[:, 0], 0 * b[:, 0]]) @ q.T

    mesh = distorted()
    p = lf.solve_progressive_shell(planar_shell_mesh(mesh, orientation=q), layers=layers, material_axis=q[:, 0],
                                   prescribed={v: (displacement, rotation) for v in SIDES}, temperature_change=dt, **RULE)
    want = strain_path(layers, np.array([1e-3, -5e-4, 4e-4]), np.array([2e-2, -1e-2, 1e-2]), dt or 0.0)
    assert len(want) >= 4 and len(p.steps) <= len(want)
    for step, (level, hit) in zip(p.steps, want):
        assert abs(step.load_factor / level - 1) <= 1e-9, (step.load_factor, level)
        got = {f: {(i, m.startswith("fiber")) for g, i, m in zip(step.failed_facet, step.failed_ply, step.mode) if g == f}
               for f in range(len(mesh.triangles))}
        assert all(v == hit for v in got.values())
    assert p.end == ("all_plies" if len(p.steps) == len(want) else "collapse")


def clamped(n, **change):
    layers = stack((0, 90, 90, 0), 5e-3, **GRAPHITE)
    kw = dict(layers=layers, material_axis=(1.0, 0.0, 0.0), gauge_pressure=1e5, held={s: "clamped" for s in SIDES})
    return planar_shell_mesh(rectangle_mesh(1.0, 1.0, n, n)), {**kw, **change}


@pytest.fixture(scope="module")
def pressed():
    mesh, kw = clamped(6)
    return mesh, kw, lf.solve_progressive_shell(mesh, **kw, **RULE, load_factor_window=0.02)


def test_f8_equilibrium_and_order(pressed):
    mesh, kw, p = pressed
    assert p.end in ("collapse", "all_plies") and len(p.steps) > 5
    seen = set()
    for step in p.steps:
        assert np.abs(step.applied_force + step.reaction_force).max() <= 1e-9 * np.abs(step.applied_force).max()
        assert abs(step.applied_force[2] / (-1e5 * step.load_factor) - 1) <= 1e-9
        for f, i, m in zip(step.failed_facet, step.failed_ply, step.mode):
            key = (int(f), int(i), m.startswith("fiber"))
            assert key not in seen
            seen.add(key)
    assert np.all(np.diff([s.load_factor for s in p.steps]) >= 0)


def test_f8_nothing_below_the_load_is_passed_over(pressed):
    mesh, kw, p = pressed
    shape = p.matrix_failed.shape
    matrix, fibre = np.zeros(shape, bool), np.zeros(shape, bool)
    shell = FacetLaminates(mesh, **{k: v for k, v in kw.items() if k != "layers"}, shear_correction_factor=5 / 6,
                           traction=None, force=None, temperature_change=None, temperature_gradient=None,
                           prescribed=None, held_vertices=None, caller="test")
    pick = np.linspace(0, len(p.steps) - 2, 6).astype(int)
    limits = np.array([1500e6, 40e6, 68e6]), np.array([1500e6, 246e6, 68e6])
    for j, step in enumerate(p.steps[:-1]):
        whole = np.char.startswith(step.mode, "fiber")
        fibre[step.failed_facet[whole], step.failed_ply[whole]] = True
        matrix[step.failed_facet[~whole], step.failed_ply[~whole]] = True
        if j not in pick:
            continue
        # a stack for every facet: no grouping, unlike the solver
        stacks = [[q if not (a or b) else lf._discounted(q, 0.3 if a else 1.0, 1e-3 if b else 1.0)
                   for q, a, b in zip(kw["layers"], matrix[f], fibre[f])] for f in range(shape[0])]
        e, k = shell.solve(stacks, np.arange(shape[0]))["mechanical"]
        following = p.steps[j + 1]
        listed = {(int(f), int(i), m.startswith("fiber")) for f, i, m in
                  zip(following.failed_facet, following.failed_ply, following.mode)}
        for f in range(shape[0]):
            q = laminate_stiffness(stacks[f])
            s = step.load_factor * lf.laminate_ply_stresses(
                stacks[f], membrane_force_per_width=q.extensional_stiffness @ e[f] - q.coupling_stiffness @ k[f],
                moment_per_width=q.coupling_stiffness @ e[f] - q.bending_stiffness @ k[f]).mechanical_stress
            ratio = np.where(s > 0, s / limits[0], -s / limits[1]).max(1)          # (plies, 3)
            for i in range(shape[1]):
                if not fibre[f, i] and ratio[i, 0] > 1 + 1e-9:
                    assert (f, i, True) in listed
                if not fibre[f, i] and not matrix[f, i] and ratio[i, 1:].max() > 1 + 1e-9:
                    assert (f, i, False) in listed


def test_f9_first_step_is_the_linear_solution():
    mesh, kw = clamped(6, temperature_change=-20.0)
    kw["layers"] = stack((0, 90, 30, 0), 5e-3, **GRAPHITE, **HOT)
    rule = {**RULE, "matrix_stiffness_retention": 1.0, "fiber_stiffness_retention": 1.0}
    p = lf.solve_progressive_shell(mesh, **kw, **rule, step_limit=1)
    # R scales the pressure alone, so the thermal and the mechanical solution are taken apart
    parts = [lf.recover_ply_stresses(solve_laminated_shell(mesh, **{**kw, **c}), kw["layers"], material_axis=(1.0, 0, 0),
                                     temperature_change=c.get("temperature_change", -20.0)).stress
             for c in ({"temperature_change": None}, {"gauge_pressure": None})]
    s = lf.PlyStresses(parts[0] + parts[1], parts[0], parts[1], np.zeros((4, 3)))
    r = lf.ply_failure(s, GRAPHITE_STRENGTH, criterion="maximum_stress").mechanical_reserve_factor
    assert abs(p.first_ply_load_factor / r.min() - 1) <= 1e-11, p.first_ply_load_factor / r.min() - 1
    assert p.end == "step_limit" and len(p.steps) == 1


@pytest.mark.parametrize("criterion", ["hashin", "puck", "maximum_stress"])
def test_pure_shear_turned(criterion):
    """A flat sheet sheared on all sides: the same path in every orientation (rounding decided Hashin's before)."""
    layers = stack((0, 90, 45, -45, -45, 45, 90, 0), 1e-3, **GRAPHITE)
    seen = []
    for angle in np.deg2rad([0.0, 30.0, 45.0]):
        c, s = np.cos(angle), np.sin(angle)
        turn = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])

        def sheared(p, turn=turn):
            return ((p @ turn)[:, [1, 0, 2]] * [5e-4, 5e-4, 0.0]) @ turn.T

        r = lf.solve_progressive_shell(
            planar_shell_mesh(rectangle_mesh(0.1, 0.1, 4, 4), orientation=turn), layers=layers,
            **{**RULE, "strengths": GRAPHITE_FULL, "criterion": criterion}, material_axis=turn[:, 0],
            load_factor_window=0.02, prescribed={side: (sheared, np.zeros_like) for side in SIDES})
        seen.append((r.first_ply_load_factor, r.ultimate_load_factor, len(r.steps)))
    assert np.abs(np.array(seen) / seen[0] - 1.0).max() <= 1e-9


def test_reserve_factor_with_restrained_expansion():
    """The documented recipe, loads and temperature solved apart, gives the load factor of the first failure; one
    solve gives a larger one here, because the reactions to the temperature grow with it."""
    layers = stack((0, 90, 90, 0), 5e-3, **GRAPHITE, **HOT)
    mesh = planar_shell_mesh(rectangle_mesh(1.0, 1.0, 6, 6))
    kw = dict(layers=layers, material_axis=(1.0, 0.0, 0.0), held={side: "clamped" for side in SIDES})

    def stresses(**load):
        heat = {k: v for k, v in load.items() if k == "temperature_change"}
        return lf.recover_ply_stresses(solve_laminated_shell(mesh, **kw, **load), layers,
                                       material_axis=(1.0, 0.0, 0.0), **heat)

    def lowest(s):
        return lf.ply_failure(s, GRAPHITE_STRENGTH, criterion="maximum_stress").mechanical_reserve_factor.min()

    loads, heat = stresses(gauge_pressure=1e5), stresses(temperature_change=60.0)
    apart = lowest(lf.PlyStresses(loads.stress + heat.stress, loads.stress, heat.stress, loads.position, layers))
    path = lf.solve_progressive_shell(mesh, **kw, **RULE, gauge_pressure=1e5, temperature_change=60.0, step_limit=1)
    assert abs(apart / path.first_ply_load_factor - 1) <= 1e-9
    assert lowest(stresses(gauge_pressure=1e5, temperature_change=60.0)) > 1.02 * apart


def test_a_temperature_needs_every_plys_expansion_coefficient():
    bare, warm = stack((0, 90), 1e-3, **GRAPHITE), stack((0, 90), 1e-3, **GRAPHITE, **HOT)
    still = stack((0, 90), 1e-3, **GRAPHITE, linear_expansion_coefficient=(0.0, 0.0))
    load = dict(membrane_force_per_width=[1e4, 0.0, 0.0])
    flat = rectangle_mesh(0.1, 0.1, 2, 2)
    mesh = planar_shell_mesh(flat)
    kw = dict(material_axis=(1.0, 0.0, 0.0), held={"left": "clamped"}, gauge_pressure=1e3)
    energies = PlyFractureEnergy(**{f"{k}_fracture_energy": 1e9 for k in (
        "fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear")})
    calls = {
        "laminate_ply_stresses": lambda layers, **t: lf.laminate_ply_stresses(layers, **load, **t).stress,
        "progressive_failure": lambda layers, **t: lf.progressive_failure(layers, **RULE, **load, **t).first_ply_load_factor,
        "solve_laminated_plate": lambda layers, **t: solve_laminated_plate(
            flat, layers=layers, supports={"left": "clamped"}, membrane_supports={"left": "fixed"}, gauge_pressure=1e3, **t).deflection,
        "solve_laminated_shell": lambda layers, **t: solve_laminated_shell(mesh, layers=layers, **kw, **t).displacement,
        "recover_ply_stresses": lambda layers, **t: lf.recover_ply_stresses(
            solve_laminated_shell(mesh, layers=still, **kw, **t), layers, material_axis=(1.0, 0.0, 0.0), **t).stress,
        "solve_progressive_shell": lambda layers, **t: lf.solve_progressive_shell(
            mesh, layers=layers, **kw, **RULE, step_limit=1, **t).first_ply_load_factor,
        "solve_crack_band_shell": lambda layers, **t: solve_crack_band_shell(
            mesh, layers=layers, **kw, strengths=RULE["strengths"], fracture_energies=energies, tooth_count=5, step_limit=1,
            **t).first_ply_load_factor}
    for name, call in calls.items():
        for temperature in ({"temperature_change": -100.0}, {"temperature_gradient": 1e3}):
            with pytest.raises(ValueError, match="linear_expansion_coefficient of every ply; ply 0, 1 has none"):
                call(bare, **temperature)
            with pytest.raises(ValueError, match="ply 1 has none. Give 0"):
                call([warm[0], bare[1]], **temperature)
        # a temperature of 0 needs none, and a stated 0 gives what the missing coefficient gave before
        assert np.array_equal(call(bare, temperature_change=0.0), call(bare)), name
        assert np.allclose(call(still, temperature_change=-100.0), call(bare), rtol=1e-12, atol=0), name


def test_prescribed_values_are_read_on_their_boundary():
    """Zero on its own edge only: a support beside a load, not a second thing to scale."""
    mesh = planar_shell_mesh(rectangle_mesh(0.1, 0.1, 2, 2))
    kw = dict(layers=stack((0, 90), 1e-3, **GRAPHITE), material_axis=(1.0, 0.0, 0.0), gauge_pressure=1e3, **RULE,
              step_limit=2)

    def off(p):
        return p[:, :1] * np.ones(3)                               # zero on the left edge, x = 0

    a = lf.solve_progressive_shell(mesh, **kw, held={"left": "clamped"})
    b = lf.solve_progressive_shell(mesh, **kw, prescribed={"left": (off, off)})
    assert abs(a.first_ply_load_factor / b.first_ply_load_factor - 1) <= 1e-12
    with pytest.raises(ValueError, match="not both"):
        lf.solve_progressive_shell(mesh, **kw, prescribed={"right": (off, off)})


@pytest.mark.parametrize("change, match", [
    (dict(held=("left",)), "held must be a mapping"), (dict(gauge_pressure=np.nan), "gauge_pressure must be finite"),
    (dict(traction=(0.0, np.inf, 0.0)), "traction must be finite")])
def test_shell_refusals_name_the_input(change, match):
    kw = dict(layers=stack((0, 90), 1e-3, **GRAPHITE), material_axis=(1.0, 0.0, 0.0), gauge_pressure=1e3,
              held={"left": "clamped"})
    with pytest.raises(ValueError, match=match):
        solve_laminated_shell(planar_shell_mesh(rectangle_mesh(0.1, 0.1, 2, 2)), **{**kw, **change})


def test_f10_load_factor_window():
    mesh, kw = clamped(4)
    # with the shear stiffness from the plies' equilibrium the two paths part by 15 %: a discounted ply inside the stack then
    # lets the whole plate shear, so the order of the failures counts for more
    one, two = (lf.solve_progressive_shell(mesh, **kw, **RULE, load_factor_window=w, shear_correction_factor=5 / 6) for w in (0.0, 0.02))
    assert len(two.steps) < len(one.steps)
    assert abs(two.ultimate_load_factor / one.ultimate_load_factor - 1) <= 0.02, (one.ultimate_load_factor,
                                                                                two.ultimate_load_factor)


@pytest.mark.parametrize("change, match", [
    ({"gauge_pressure": None}, "needs a load"), ({"load_factor_window": 1.0}, "load_factor_window"),
    ({"load_factor_window": -0.1}, "load_factor_window"), ({"step_limit": 0}, "step_limit"),
    ({"matrix_stiffness_retention": None}, "matrix_stiffness_retention is required"),
    ({"held": {"left": "clamped"}, "prescribed": {"right": (lambda x: x * 0 + 1e-3, lambda x: x * 0)}}, "not both"),
    ({"held": None}, "rigid motion")])
def test_refusals(change, match):
    mesh, kw = clamped(2)
    with pytest.raises(ValueError, match=match):
        lf.solve_progressive_shell(mesh, **{**kw, **RULE, **change})
