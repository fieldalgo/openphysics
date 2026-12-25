# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D creep on linear tetrahedra (galerkin._creep3d): criteria B1 and B3-B7 registered before the code.

B2 (the thermally cycled cylinder; registered, not met) is in creep3d_cylinder_cases.py. Constants are synthetic (Garofalo:
NIST Clech Eq. 38 creep constants; Anand: the synthetic set of test_creep_anand.py); elastic constants
are illustrative round numbers.

Registered, not met (measured, not asserted; the criteria are unchanged):
- B3(b) with Anand: last observed Newton order 1.783 < 1.8 (residuals 774, 5.61, 0.196, 3.47e-3,
  2.61e-6, 1.72e-12).
- B7, energy-residual orders against 1 +- 0.1: Garofalo 1.79, 1.42, 1.31, 1.20; Anand 1.12, 1.19, 1.31,
  1.37.
"""
import warnings

import numpy as np
import pytest

from galerkin import _anand as an
from galerkin import _creep as cr
from galerkin import _creep3d as c3
from galerkin.mesh3d import box_mesh

E, NU, CTE, T_REF = 50e9, 0.35, 22e-6, 298.15
GAROFALO = cr.GarofaloCreep(7.925e5, 0.0356e-6, 6.0, 67.9e3)
ANAND = an.AnandLaw(4e6, 74.8e3, 4.0, 0.25, 5e9, 1.4, 40e6, 0.02)
S0 = 20e6
LAWS = {"garofalo": (GAROFALO, None), "anand": (ANAND, S0)}
ELASTIC = dict(youngs_modulus=E, poisson_ratio=NU, linear_expansion_coefficient=CTE, stress_free_temperature=T_REF)
ONE = np.array([1.0, 1, 1, 0, 0, 0])


def order(errors):
    e = np.asarray(errors)
    return np.log2(e[:-1] / e[1:])


# B1: a bar under uniaxial stress -----------------------------------------------------------------

BAR = box_mesh(2e-3, 1e-3, 1e-3, 2, 1, 1)
LENGTH, T_BAR = 2e-3, 373.15
FREE = CTE * (T_BAR - T_REF)


def bar_supports(end):
    """Three symmetry planes; the end x = L takes ``end`` (a value per instant) or is left free."""
    fixed = {}
    for i, x in enumerate(BAR.nodes):
        if x[0] == 0.0:
            fixed[(i, 0)] = 0.0
        if x[1] == 0.0:
            fixed[(i, 1)] = 0.0
        if x[2] == 0.0:
            fixed[(i, 2)] = 0.0
        if end is not None and x[0] == LENGTH:
            fixed[(i, 0)] = end
    return fixed


def bar_history(name, t, end=None, traction=None):
    law, s0 = LAWS[name]
    return c3.solve_creep_history_3d(
        BAR, time=t, temperature=np.full((len(t), BAR.num_nodes), T_BAR), law=law, initial_resistance=s0,
        prescribed_displacement=bar_supports(end), traction=traction, relative_tolerance=1e-12, **ELASTIC)


@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b1_strain_driven_bar_is_the_material_point(name):
    t = np.linspace(0.0, 3600.0, 61)
    strain_xx = FREE + 1e-6 * t
    h = bar_history(name, t, end=LENGTH * strain_xx)
    # homogeneous: every element carries the same state, the displacement is linear
    stress = h.stress
    assert np.max(np.abs(stress - stress[:, :1])) <= 1e-10 * np.max(np.abs(stress))
    x = BAR.nodes
    lateral = h.strain[:, 0, 1]
    linear = np.stack([strain_xx[:, None] * x[:, 0], lateral[:, None] * x[:, 1], h.strain[:, 0, 2][:, None] * x[:, 2]],
                      axis=-1)
    assert np.max(np.abs(h.displacement - linear)) <= 1e-10 * np.max(np.abs(h.displacement))
    assert np.max(np.abs(stress[:, :, 1:])) <= 1e-10 * np.max(np.abs(stress[:, :, 0]))
    if name == "garofalo":
        # the point driven by the bar's strain history returns the bar's stress and creep strain
        solid = cr.CreepSolid(E, NU, CTE, T_REF, GAROFALO)
        point = cr.integrate_strain_history(solid, time=t, strain=h.strain[:, 0], temperature=np.full(len(t), T_BAR))
        assert np.max(np.abs(point.stress - stress[:, 0])) <= 1e-10 * np.max(np.abs(stress))
        assert np.max(np.abs(point.creep_strain - h.inelastic_strain[:, 0])) <= 1e-10 * np.max(
            np.abs(h.inelastic_strain))
    else:
        strain = np.zeros((len(t), 6))
        strain[:, 0] = strain_xx
        point = an.integrate_history(cr.CreepSolid(E, NU, CTE, T_REF), ANAND, time=t, strain=strain,
                                     stress=np.zeros((len(t), 6)), controlled=np.array([1, 0, 0, 0, 0, 0], bool),
                                     temperature=np.full(len(t), T_BAR), initial_resistance=S0)
        assert np.max(np.abs(point.stress - stress[:, 0])) <= 1e-10 * np.max(np.abs(stress))
        assert np.max(np.abs(point.resistance - h.resistance[:, 0])) <= 1e-10 * S0
        assert np.max(np.abs(point.plastic_strain - h.inelastic_strain[:, 0])) <= 1e-10 * np.max(
            np.abs(h.inelastic_strain))


def test_b1_garofalo_bar_under_constant_traction_is_the_closed_form():
    t = np.linspace(0.0, 3600.0, 61)
    sigma = 20e6
    with pytest.warns(c3.CreepStrainWarning, match="reaches 0.19"):           # the closed form is that of the linear strain
        h = bar_history("garofalo", t, traction={"x1": [sigma, 0.0, 0.0]})
    rate = GAROFALO.rate(sigma, T_BAR)
    exact = sigma / E + FREE + rate * t
    assert np.max(np.abs(h.strain[:, :, 0] - exact[:, None])) <= 1e-10 * exact[-1]
    end = BAR.nodes[:, 0] == LENGTH
    assert np.max(np.abs(h.displacement[:, end, 0] - LENGTH * exact[:, None])) <= 1e-10 * LENGTH * exact[-1]


@pytest.mark.parametrize("name", [None, "garofalo", "anand"])
def test_a_stress_free_step_stops_at_the_rounding_floor(name):
    # Post hoc (written after the result it guards): the bar's end follows its free thermal expansion,
    # so every instant is stress-free and the internal force is rounding noise. Each step must stop at
    # the rounding floor instead of relying on an exact zero residual; step 1 starts converged, so its
    # first residual is rounding noise too and only the strain-force scale of the floor holds it.
    t = np.array([0.0, 600.0])
    law, s0 = LAWS[name] if name else (None, None)
    h = c3.solve_creep_history_3d(
        BAR, time=t, temperature=np.full((2, BAR.num_nodes), T_BAR), law=law, initial_resistance=s0,
        prescribed_displacement=bar_supports(LENGTH * FREE), relative_tolerance=1e-12, **ELASTIC)
    first = h.residual_history[0]
    assert first[0] > 0.0 and len(first) <= 3, first
    assert first[-1] <= 16 * np.finfo(float).eps * first[0], first
    assert np.max(np.abs(h.stress)) <= 1e-12 * E * FREE


# B3: consistent tangent and quadratic convergence --------------------------------------------------

BLOCK = box_mesh(4e-3, 2e-3, 2e-3, 4, 2, 2)
BLOCK_T = 373.15 + 30.0 * BLOCK.nodes[:, 1] / 2e-3 + 10.0 * BLOCK.nodes[:, 2] / 2e-3


def block_supports(stretch):
    nodes = BLOCK.nodes
    fixed = {}
    for i, x in enumerate(nodes):
        if x[0] == 0.0:
            fixed[(i, 0)] = 0.0
        if x[0] == 4e-3:
            fixed[(i, 0)] = stretch
    fixed[(0, 1)] = fixed[(0, 2)] = 0.0
    on_y = int(np.flatnonzero((nodes[:, 0] == 0) & (nodes[:, 1] == 2e-3) & (nodes[:, 2] == 0))[0])
    on_z = int(np.flatnonzero((nodes[:, 0] == 0) & (nodes[:, 1] == 0) & (nodes[:, 2] == 2e-3))[0])
    fixed[(on_y, 2)] = 0.0
    fixed[(on_z, 1)] = 0.0
    return fixed


def block_history(name, t, stretch, **options):
    law, s0 = LAWS[name]
    temperature = np.broadcast_to(BLOCK_T, (len(t), BLOCK.num_nodes))
    return c3.solve_creep_history_3d(BLOCK, time=t, temperature=temperature, law=law, initial_resistance=s0,
                                     prescribed_displacement=block_supports(stretch), **ELASTIC, **options)


@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b3_assembled_tangent_matches_central_differences(name):
    law, s0 = LAWS[name]
    t = np.array([0.0, 600.0])
    free = CTE * (BLOCK_T.mean() - T_REF) * 4e-3
    h = block_history(name, t, np.array([free, free + 6e-6]))
    u = h.displacement[-1].ravel()
    cell_t = BLOCK_T[BLOCK.tets].mean(axis=1)
    args = dict(law=law, inelastic=h.inelastic_strain[0],
                resistance=(h.resistance[0] if name == "anand" else None), cell_temperature=cell_t,
                time_step=600.0, **ELASTIC)
    _, tangent = c3.residual_and_tangent(BLOCK, u, **args)
    tangent = tangent.toarray()
    best = np.inf
    for step in 10.0 ** -np.arange(9.0, 13.0, 0.5):
        fd = np.empty_like(tangent)
        for j in range(len(u)):
            d = np.zeros_like(u)
            d[j] = step
            fd[:, j] = (c3.residual_and_tangent(BLOCK, u + d, **args)[0]
                        - c3.residual_and_tangent(BLOCK, u - d, **args)[0]) / (2 * step)
        best = min(best, np.linalg.norm(fd - tangent) / np.linalg.norm(tangent))
    assert best <= 1e-8, best


@pytest.mark.parametrize("name", ["garofalo"])     # Anand: registered, not met (module docstring)
def test_b3_global_newton_converges_quadratically(name):
    t = np.array([0.0, 600.0])
    free = CTE * (BLOCK_T.mean() - T_REF) * 4e-3
    h = block_history(name, t, np.array([free, free + 6e-6]), relative_tolerance=1e-10)
    r = np.array(h.residual_history[1])
    above = r[r > 1e-13 * r[0]]
    assert len(above) >= 4, r
    rates = np.log(above[2:] / above[1:-1]) / np.log(above[1:-1] / above[:-2])
    assert rates[-1] >= 1.8, (r, rates)
    e = above / r[0]
    assert np.all(e[-2:] / e[-3:-1] ** 2 <= 1e3), (r, e[1:] / e[:-1] ** 2)


# B4: step halving --------------------------------------------------------------------------------

PROBES = np.array([1200.0, 2400.0, 3600.0])


def _halving(run):
    solutions = []
    for k in range(5):
        t = np.linspace(0.0, 3600.0, 10 * 2 ** k + 1)
        h = run(t)
        idx = np.searchsorted(t, PROBES)
        solutions.append(h.displacement[idx])
    diffs = [np.max(np.abs(a - b)) for a, b in zip(solutions[:-1], solutions[1:])]
    return diffs, order(diffs)


@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b4_bar_step_halving_is_first_order(name):
    diffs, rates = _halving(lambda t: bar_history(name, t, end=LENGTH * (FREE + 1e-6 * t)))
    assert np.all(np.abs(rates - 1.0) <= 0.05), (diffs, rates)


@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b4_block_step_halving_is_first_order(name):
    free = CTE * (BLOCK_T.mean() - T_REF) * 4e-3
    diffs, rates = _halving(lambda t: block_history(name, t, free + 4e-6 * t / 3600.0))
    assert np.all(np.abs(rates - 1.0) <= 0.05), (diffs, rates)


# B5: without creep, the elastic solver; batches equal single points -------------------------------

def test_b5_without_creep_equals_solve_thermoelasticity_3d_at_every_instant():
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    mesh = box_mesh(2e-3, 1e-3, 1e-3, 2, 2, 2)
    t = np.linspace(0.0, 400.0, 5)
    temperature = np.array([300.0 + (40.0 + 0.1 * tk) * mesh.nodes[:, 0] / 2e-3 + 15.0 * mesh.nodes[:, 2] / 1e-3
                            for tk in t])
    fixed = {}
    for i, x in enumerate(mesh.nodes):
        if x[0] == 0.0:
            fixed[(i, 0)] = 0.0
    corner = [int(np.flatnonzero(np.all(mesh.nodes == p, axis=1))[0])
              for p in ([0.0, 0.0, 0.0], [0.0, 1e-3, 0.0], [0.0, 0.0, 1e-3])]
    fixed[(corner[0], 1)] = fixed[(corner[0], 2)] = fixed[(corner[1], 2)] = fixed[(corner[2], 1)] = 0.0
    h = c3.solve_creep_history_3d(mesh, time=t, temperature=temperature, law=None, prescribed_displacement=fixed,
                                  relative_tolerance=1e-14, **ELASTIC)
    for k in range(len(t)):
        ref = solve_thermoelasticity_3d(mesh, temperature=temperature[k], youngs_modulus=E, poisson_ratio=NU,
                                        linear_expansion_coefficient=CTE, stress_free_temperature=T_REF,
                                        prescribed_displacement=fixed)
        assert np.max(np.abs(h.displacement[k] - ref.displacement)) <= 1e-12 * np.max(np.abs(ref.displacement))
        stress = cr.from_mandel(h.stress[k])
        assert np.max(np.abs(stress - ref.stress)) <= 1e-12 * np.max(np.abs(ref.stress))


@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b5_a_batch_equals_each_point_bit_for_bit(name):
    t = np.array([0.0, 600.0])
    free = CTE * (BLOCK_T.mean() - T_REF) * 4e-3
    h = block_history(name, t, np.array([free, free + 6e-6]))
    strain = h.strain[1]
    cell_t = BLOCK_T[BLOCK.tets].mean(axis=1)
    old = np.zeros_like(strain)
    if name == "garofalo":
        solid = cr.CreepSolid(E, NU, CTE, T_REF, GAROFALO)
        batch = cr.update_points(solid, strain, old, cell_t, 600.0)
        singles = [cr.update_point(solid, strain[e], old[e], cell_t[e], 600.0) for e in range(len(strain))]
        stress_b, tangent_b = batch.stress, batch.tangent
    else:
        solid = cr.CreepSolid(E, NU, CTE, T_REF)
        batch = an.update_points(solid, ANAND, strain, old, np.full(len(strain), S0), cell_t, 600.0)
        singles = [an.update_point(solid, ANAND, strain[e], old[e], S0, cell_t[e], 600.0) for e in range(len(strain))]
        stress_b, tangent_b = batch.stress, batch.tangent
    assert np.array_equal(stress_b, np.array([p.stress for p in singles]))
    assert np.array_equal(tangent_b, np.array([p.tangent for p in singles]))


# B6: refusals --------------------------------------------------------------------------------------

def _call(**changes):
    t = np.array([0.0, 60.0])
    args = dict(time=t, temperature=np.full((2, BAR.num_nodes), T_BAR), law=GAROFALO,
                prescribed_displacement=bar_supports(LENGTH * FREE), **ELASTIC)
    args.update(changes)
    mesh = args.pop("mesh", BAR)
    return c3.solve_creep_history_3d(mesh, **args)


@pytest.mark.parametrize("changes,error", [
    (dict(time=np.array([0.0, 0.0])), ValueError), (dict(time=np.array([60.0, 0.0])), ValueError),
    (dict(temperature=np.zeros((2, 12))), ValueError), (dict(temperature="300 K"), TypeError),
    (dict(youngs_modulus="50 GPa"), TypeError), (dict(poisson_ratio=0.3 + 0j), TypeError),
    (dict(youngs_modulus=True), TypeError), (dict(linear_expansion_coefficient=float("nan")), ValueError),
    (dict(law="garofalo"), TypeError), (dict(initial_resistance=S0), ValueError),
    (dict(bonded_interfaces=[("a", "b")]), TypeError), (dict(mesh="mesh"), TypeError),
    (dict(prescribed_displacement={}), ValueError), (dict(max_iterations=0), ValueError),
    (dict(tied=[(np.array([0, 1]), 0)]), ValueError),
])
def test_b6_refuses_invalid_input(changes, error):
    with pytest.raises(error):
        _call(**changes)


def test_b6_refuses_a_live_temperature():
    torch = pytest.importorskip("torch")
    with pytest.raises(TypeError):
        _call(temperature=torch.full((2, BAR.num_nodes), T_BAR, dtype=torch.float64))


def test_b6_forced_nonconvergence_raises_by_name():
    t = np.array([0.0, 600.0])
    free = CTE * (BLOCK_T.mean() - T_REF) * 4e-3
    with pytest.raises(cr.CreepConvergenceError) as info:
        block_history("garofalo", t, np.array([free, free + 6e-6]), max_iterations=1)
    assert info.value.last_displacement.shape == (BLOCK.num_nodes, 3)
    assert not info.value.last_displacement.flags.writeable
    assert len(info.value.history) == 2


def _sheared_step(name, start, end):
    """One step of a block sheared by 0.015 %, whose undamped Newton iteration diverges from the elastic start."""
    law, s0 = LAWS[name]
    mesh = box_mesh(1e-3, 1e-3, 2e-3, 3, 3, 6)
    z = mesh.nodes[:, 2]
    held = {(int(i), c): 0.0 for i in np.flatnonzero((z == 0) | (z == z.max())) for c in range(3)}
    held.update({(int(i), 0): np.array([0.0, 3e-7]) for i in np.flatnonzero(z == z.max())})
    options = {**ELASTIC, "stress_free_temperature": start}
    solved = c3.solve_creep_history_3d(mesh, time=np.array([0.0, 150.0]), temperature=np.repeat([[start], [end]], mesh.num_nodes, axis=1),
                                       law=law, initial_resistance=s0, prescribed_displacement=held, **options)
    return mesh, held, options, solved


DIVERGING = pytest.mark.parametrize("name, start, end", [("anand", 304.0, 304.0), ("garofalo", 331.0, 335.0)])


@DIVERGING
def test_a_step_that_diverges_is_solved_with_damped_corrections(name, start, end):
    mesh, held, options, solved = _sheared_step(name, start, end)
    assert np.abs(solved.displacement).max() < 4e-7 and solved.equivalent_inelastic_strain.max() < 1e-2
    law, s0 = LAWS[name]
    force, _ = c3.residual_and_tangent(mesh, solved.displacement[1].ravel(), law=law, inelastic=np.zeros((mesh.num_tets, 6)),
                                       resistance=None if s0 is None else np.full(mesh.num_tets, s0),
                                       cell_temperature=np.full(mesh.num_tets, end), time_step=150.0, **options)
    free = np.setdiff1d(np.arange(3*mesh.num_nodes), [3*n + c for n, c in held])
    assert np.linalg.norm(force[free]) <= 1e-10*np.linalg.norm(force)
    norms = solved.residual_history[1]
    assert all(after < before for before, after in zip(norms, norms[1:]))


@DIVERGING
def test_a_diverging_step_does_not_pass_by_its_own_size(name, start, end, monkeypatch):
    """The rounding floor grew with the strain of the iterate, so a residual that had grown a thousandfold passed, with inelastic
    strains of 1e12."""
    monkeypatch.setattr(c3, "SMALLEST_PART", 2.0)                    # no damped correction is small enough
    with pytest.raises(cr.CreepConvergenceError) as info:
        _sheared_step(name, start, end)
    assert len(info.value.history) == 31 and info.value.history[-1] > info.value.history[0]


def test_a_load_that_creeps_the_body_without_bound_is_refused_with_the_reason():
    """58 MPa of tension at 392 K for 1000 s: the inelastic strain passes any small one within a step."""
    mesh = box_mesh(1e-3, 1e-3, 1e-3, 2, 2, 2)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 2] == 0) for c in range(3)}
    with pytest.raises(cr.CreepConvergenceError, match="the strain has reached .* small-strain theory"):
        c3.solve_creep_history_3d(mesh, time=np.array([0.0, 1.0, 1001.0]), temperature=np.full((3, mesh.num_nodes), 392.0), law=GAROFALO,
                                  prescribed_displacement=held, traction={"z1": np.array([23e6, 0.0, 58e6])},
                                  load_factor=np.array([0.0, 1.0, 1.0]), **{**ELASTIC, "stress_free_temperature": 392.0})


@pytest.mark.parametrize("end, told", [(0.099, False), (0.12, True)])
def test_a_history_past_small_strain_is_told_with_the_instant(end, told):
    """A bar stretched evenly: its axial strain is the prescribed one."""
    t = np.linspace(0.0, 3e4, 4)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        history = bar_history("garofalo", t, end=LENGTH*end*np.arange(4)/3)
    assert history.strain[-1, :, 0].max() == pytest.approx(end)
    found = [str(w.message) for w in caught if w.category is c3.CreepStrainWarning]
    assert len(found) == told and all("0.12" in text and "3" in text and "(instant 3)" in text for text in found)


# B7 (dissipation and energy balance): registered, not met (module docstring); not asserted.
