# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Electrostatic actuation and pull-in in 2D (galerkin.electrostatic_actuation): the registered gates B1 to B9, B11, B12.

The criteria were registered before the code. References: the scalar equation of a column (exact in P2), beam equations
solved as boundary value problems, and an independent staggered scikit-fem solve whose values are stored below.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.optimize import minimize_scalar

import galerkin._surface_waves as waves
import galerkin.electrostatic_actuation as actuation
from electrostatic_actuation_cases import (cantilever, column, comb_finger, graded_beam, layer_over_one_cell, plate_beside_long_cells,
                                           plate_on_a_post, shared_path, tensor, two_plates, uneven_layer)
from galerkin.electrostatic_actuation import (ActuationConvergenceError, PullInError, UnjudgedMotionWarning,
                                              electrostatic_actuation_path_2d, solve_electrostatic_actuation_2d,
                                              solve_electrostatic_actuation_modes_2d)

E, NU = 1e6, 0.3
# beta = eps0 V^2 L^4 / (2 E' I g^3) at pull-in, E' = E/(1 - nu^2): Euler-Bernoulli beams without fringe field
CLAMPED = 70.99135711512346           # clamped-clamped, with mid-plane stretching, g/h = 1/3
CANTILEVER = 1.6808408998270608
# midpoint of a beam's lower surface over g at 14370 V and 25866 V (h = 1/20, g = h/3), scikit-fem, 160 x 16 cells
SKFEM = np.array([0.0499875606, 0.2179765607])


# the short-wave limit of the uniform layer over the voltage maximum, {g/H: ratio}: a 4 x 4 differential equation per
# wavenumber (matrix exponential) at k g = 300, which shares no code with the engine
SHORT_WAVES = {0.7: 0.9800107166849558, 1.0: 0.8714546260993290, 1.5: 0.6964166793570418, 2.0: 0.5667649464623241}
# the voltage maximum of the column with g = H = 1 mm (B1's scalar equation), volts
MAXIMUM_G_EQUALS_H = np.sqrt(2*0.24278589510897564*E*(1 - NU)/((1 + NU)*(1 - 2*NU))*1e-6/epsilon_0)


def orders(errors):
    e = np.abs(np.asarray(errors))
    return np.log2(e[:-1]/e[1:])


def beam_ratio(model, reference, inverse_h, level, nu=NU, **options):
    h = 1.0/inverse_h
    g = h/3
    p, _raised = shared_path(model, h, g, level, youngs_modulus=E, poisson_ratio=nu, options=tuple(options.items()),
                             maximum_travel=0.42 if reference == CLAMPED else 0.46)
    assert p.stability_limit_index == p.pull_in_index        # a beam loses its stability at the voltage maximum
    beta = p.pull_in_electric_potential**2*epsilon_0/(2*E/(1 - nu**2)*h**3/12*g**3)
    return np.sqrt(beta/reference) - 1, p


def column_equation(x, r):
    """eps V^2/(2 (lambda + 2 mu) g^2) at travel x, r = g/H."""
    F = 1 + r*x
    return (1 - x)**2*F*(F*F - 1)/2


@pytest.mark.filterwarnings("ignore:the solid loses its stability")
@pytest.mark.parametrize("r", [0.01, 0.1, 1.0])
def test_b1_column_is_exact_through_pull_in(r):
    g = 1e-3
    M = E*(1 - NU)/((1 + NU)*(1 - 2*NU))
    m, conditions = column(g/r, g, width=g)
    p = electrostatic_actuation_path_2d(m, youngs_modulus=E, poisson_ratio=NU, maximum_travel=0.8, **conditions)
    x = np.asarray(p.travel)
    volts = np.sqrt(2*M*g*g*column_equation(x, r)/epsilon_0)
    charge = epsilon_0*g/(g*(1 - x))*volts
    best = minimize_scalar(lambda x: -column_equation(x, r), bounds=(0.05, 0.95), method="bounded",
                           options=dict(xatol=1e-12))
    i = p.pull_in_index
    assert (p.stability_limit_index == i) == (r < 1)          # g = H ripples first
    errors = (np.max(np.abs(p.electric_potential[1:]/volts[1:] - 1)), np.max(np.abs(p.charge_per_depth[1:]/charge[1:] - 1)),
              p.pull_in_electric_potential/np.sqrt(-best.fun*2*M*g*g/epsilon_0) - 1, x[i] - best.x)
    print("B1", r, errors, x[i])
    force = 0.5*epsilon_0*(p.electric_potential[1:]/(g*(1 - x[1:])))**2*g           # upwards, on a width of g
    assert np.max(np.abs(p.reaction_force_per_depth[1:]/force[:, None] - [0.0, 1.0])) <= 1e-9
    assert errors[0] <= 1e-9 and errors[1] <= 1e-9 and abs(errors[2]) <= 1e-9 and abs(errors[3]) <= 1e-6
    assert abs(x[-1] - 0.8) <= 1e-12 and x[0] == 0.0
    assert not np.any(p.stable[i:])
    if r < 1:
        assert np.all(p.stable[:i])                          # g = H loses its stability to ripples first (test below)
    assert p.gap == pytest.approx(g, rel=1e-12) and p.units["electric_potential"] == "V"


def check_b2(level, nu):
    ratios = [beam_ratio(graded_beam, CLAMPED, n, level, nu)[0] for n in (20, 40, 80)]
    print(f"B2 level {level} nu {nu}", ratios, orders(ratios))
    assert np.all(orders(ratios) >= 1.7) and abs(ratios[-1]) <= 0.003


def test_b2_clamped_beam_approaches_the_beam_equation():
    check_b2(2, NU)


@pytest.mark.slow
@pytest.mark.parametrize("nu", [NU, 0.0])
def test_b2_clamped_beam_approaches_the_beam_equation_fine(nu):
    check_b2(3, nu)


def check_b3(level):
    ratios, tips = zip(*((r, p.travel[p.pull_in_index]) for r, p in
                         (beam_ratio(cantilever, CANTILEVER, n, level) for n in (20, 40, 80))))
    print(f"B3 level {level}", ratios, tips)
    assert abs(ratios[0]) > abs(ratios[1]) > abs(ratios[2]) and abs(ratios[2]) <= 0.02


def test_b3_cantilever_with_its_tip_field():
    ratio, _p = beam_ratio(cantilever, CANTILEVER, 40, 1)        # the three ratios are the slow test below
    print("B3 h/L = 1/40", ratio)
    assert abs(ratio) <= 0.02


@pytest.mark.slow
@pytest.mark.parametrize("level", [1, 2])
def test_b3_cantilever_with_its_tip_field_fine(level):
    check_b3(level)


def small_model(**options):
    m, conditions = graded_beam(0.05, 0.05/3, 1)
    arguments = dict(youngs_modulus=E, poisson_ratio=NU, relative_permittivity=1.0, solid_region="solid",
                     gap_region="gap", sliding_boundary=(), mesh_stiffness="area")
    return actuation._Model(m, **{**arguments, **conditions, **options})


def test_b4_equations_follow_from_one_potential():
    model = small_model()
    state = actuation._State(model.start, 0.0, np.zeros(len(model.free)), 1.0)
    for _ in range(4):
        state = actuation._advance(model, state, 0.05)
    rng = np.random.default_rng(0)
    n = model.n
    # a state off equilibrium whose gap still follows the extension, and a direction that keeps it so
    z = state.z.copy()
    beta = 1.3*state.beta
    interface = np.zeros(model.size)
    interface[model.surface + n] = -0.02*model.gap*np.sin(np.pi*model.points[model.surface, 0])
    interface *= np.isin(np.arange(model.size), model.free)
    gap = np.setdiff1d(model.free[model.free < 2*n], np.concatenate([model.solid.dofs.ravel()]))
    C = model.C.tocsr()
    follow = interface.copy()
    from scipy.sparse.linalg import spsolve
    follow[gap] = spsolve(C[gap][:, gap].tocsc(), -(C @ interface[:2*n])[gap])
    potential = np.zeros(model.size)
    inside = model.free[(model.free >= 2*n) & (model.free < 3*n)]
    potential[inside] = 0.01*rng.normal(size=len(inside))
    z[inside] += 0.1*rng.normal(size=len(inside))
    z[3*n:] = 0.0

    def total(z):
        U, W = model.energy(z)
        return U - beta*W
    r = model.residual(z, beta)
    for direction, scale in ((follow, 1.0), (potential, -beta)):       # the potential's rows are divided by -beta
        t = 1e-4
        slope = (total(z + t*direction) - total(z - t*direction))/(2*t)
        gradient = scale*(r @ direction)
        reference = max(abs(beta*model.field_vector(z)[:3*n] @ direction[:3*n]), abs(gradient))
        print("B4", slope, gradient)
        assert abs(slope - gradient) <= 1e-6*reference
    # symmetry of the condensed tangent, through its inverse
    K, _ = model.tangent(state.z, state.beta)
    lu = model.factor(K)
    a, b = rng.normal(size=(2, len(model.solid_free)))

    def inverse(v):
        full = np.zeros(len(model.free))
        full[model.solid_free] = v
        return lu.solve(full)[model.solid_free]
    x, y = inverse(a), inverse(b)
    print("B4 symmetry", abs(b @ x - a @ y)/(np.linalg.norm(x)*np.linalg.norm(b)))
    assert abs(b @ x - a @ y) <= 1e-10*np.linalg.norm(x)*np.linalg.norm(b)


def test_b5_pull_in_is_the_zero_of_the_stiffness():
    m, conditions = graded_beam(0.05, 0.05/3, 1)
    volts = [beam_ratio(graded_beam, CLAMPED, 20, 1)[1].pull_in_electric_potential,        # arc step 0.05
             electrostatic_actuation_path_2d(m, youngs_modulus=E, poisson_ratio=NU, maximum_travel=0.42, arc_step=0.031,
                                             **conditions).pull_in_electric_potential]
    model = small_model()
    states, i, _reason, _ = actuation._trace(model, stop_beta=None, stop_travel=0.48, targets=[], step=0.05)
    before = states[i - 1]
    crossing = actuation._between(model, before, 0.05, lambda s: model.stability(s.z, s.beta)[1], 1e-12)
    by_eigenvalue = np.sqrt(crossing.beta/epsilon_0*E)*model.L
    print("B5", volts[1]/volts[0] - 1, by_eigenvalue/volts[0] - 1)
    assert abs(volts[1]/volts[0] - 1) <= 1e-8 and abs(by_eigenvalue/volts[0] - 1) <= 1e-6


def test_b6_independent_staggered_solve():
    differences = []
    for level in (1, 2, 3):
        m, conditions = graded_beam(0.05, 0.05/3, level)
        s = solve_electrostatic_actuation_2d(m, youngs_modulus=E, poisson_ratio=NU, electric_potential=[14370.0, 25866.0],
                                             **conditions)
        middle = np.argmin(np.hypot(m.nodes[:, 0] - 0.5, m.nodes[:, 1]))
        differences.append(np.abs(-s.displacement[:, middle, 1]/s.gap/SKFEM - 1))
        assert np.all(s.stable) and np.allclose(s.electric_potential, [14370.0, 25866.0], rtol=1e-12, atol=0)
    print("B6", differences)
    assert np.all(differences[2] <= 1e-3) and np.all(np.diff(differences, axis=0) < 0)


@pytest.mark.slow
def test_b7_b12_mesh_convergence_and_extension_stiffness():
    volts = [beam_ratio(graded_beam, CLAMPED, 20, level)[1].pull_in_electric_potential for level in (2, 3, 4)]
    uniform = beam_ratio(graded_beam, CLAMPED, 20, 4, mesh_stiffness="uniform")[1].pull_in_electric_potential
    changes = np.abs(np.diff(volts))/volts[-1]
    print("B7", volts, changes, "B12", uniform/volts[-1] - 1)
    assert changes[1] < changes[0] and changes[1] <= 1e-4
    assert abs(uniform/volts[-1] - 1) <= changes[1]


def test_b12_extension_stiffness():
    a, b = (beam_ratio(graded_beam, CLAMPED, 20, 1, mesh_stiffness=s)[1].pull_in_electric_potential
            for s in ("area", "uniform"))
    print("B12", b/a - 1)
    assert abs(b/a - 1) <= 6e-5                              # B7's last mesh change


def test_b8_voltages_around_pull_in():
    m, conditions = column(1e-2, 1e-3, width=1e-3)
    material = dict(youngs_modulus=E, poisson_ratio=NU, **conditions)
    p = electrostatic_actuation_path_2d(m, maximum_travel=0.5, **material)
    limit, travel = p.pull_in_electric_potential, p.travel[p.pull_in_index]
    s = solve_electrostatic_actuation_2d(m, electric_potential=[0.0, 0.5*limit, 0.999*limit], **material)
    assert np.all(s.stable) and s.pull_in_index is None and s.travel[0] == 0.0 and s.travel[2] < travel
    with pytest.raises(PullInError, match="above the pull-in voltage") as caught:
        solve_electrostatic_actuation_2d(m, electric_potential=[0.5*limit, 1.001*limit], **material)
    assert caught.value.path.pull_in_electric_potential == pytest.approx(limit, rel=1e-9)


def negative_modes(path, model):
    """The number of negative eigenvalues of the solid's tangent at every state, by dense algebra from the public
    result alone: the potential is solved again on the deformed gap, everything but the solid condensed."""
    n, out = model.n, []
    potential = np.flatnonzero((model.free >= 2*n) & (model.free < 3*n))
    for volts, u in zip(path.electric_potential, path.displacement):
        z = model.start.copy()
        z[:n], z[n:2*n] = u[:, 0]/model.L, u[:, 1]/model.L
        beta = epsilon_0/model.E*(volts/model.L)**2
        K = model.tangent(z, beta)[0].toarray()
        z[model.free[potential]] -= np.linalg.solve(K[np.ix_(potential, potential)],
                                                    model.residual(z, beta)[model.free[potential]])
        K = model.tangent(z, beta)[0].toarray()
        s = model.solid_free
        g = np.setdiff1d(np.arange(len(K)), s)
        S = K[np.ix_(s, s)] - K[np.ix_(s, g)] @ np.linalg.solve(K[np.ix_(g, g)], K[np.ix_(g, s)])
        assert np.max(np.abs(S - S.T)) <= 1e-9*np.max(np.abs(S))
        out.append(int(np.sum(np.linalg.eigvalsh((S + S.T)/2) < 0)))
    return np.array(out)


def ripple_model(r, cells, width):
    """A soft layer over a gap, g/H = r: with r = 1 its surface ripples before the voltage has its maximum."""
    m, conditions = column(1e-3/r, 1e-3, width=width*1e-3, n=cells)
    model = actuation._Model(m, youngs_modulus=E, poisson_ratio=NU, relative_permittivity=1.0, solid_region="solid",
                             gap_region="gap", mesh_stiffness="area", **conditions)
    return m, dict(youngs_modulus=E, poisson_ratio=NU, **conditions), model


@pytest.mark.filterwarnings("ignore:the solid loses its stability")
@pytest.mark.parametrize("r, cells, width", [
    (1.0, 8, 4), (1.0, 4, 1), (0.5, 4, 2), (0.1, 4, 2), pytest.param(1.0, 12, 6, marks=pytest.mark.slow),
    pytest.param(0.5, 8, 4, marks=pytest.mark.slow)])
def test_stability_is_the_absence_of_negative_modes(r, cells, width):
    """Regression (independent review): with many ripples the negative eigenvalues move away from zero, and looking at
    the three nearest zero called such states stable."""
    m, material, model = ripple_model(r, cells, width)
    p, _raised = shared_path(column, 1e-3/r, 1e-3, width*1e-3, cells, maximum_travel=0.5)
    count = negative_modes(p, model)
    print("modes", r, cells, width, count.tolist(), p.stable.astype(int).tolist())
    located = {p.pull_in_index, getattr(p, "stability_limit_index", p.pull_in_index)}      # an eigenvalue is zero there
    for k in range(len(count)):
        if k not in located:                                   # of all motions of the mesh: its own diagnostic
            assert (p.unstable_modes[k] == 0) == (count[k] == 0)
            assert not p.stable[k] or p.resolved_unstable_modes[k] == 0
            assert p.resolved_unstable_modes[k] <= p.unstable_modes[k]
    # a state is unstable for a reason that the result shows, and stable only without one
    falling = np.append(False, np.diff(p.electric_potential) < 0)
    reason = (p.resolved_unstable_modes > 0) | (p.short_wave_stiffness <= 0) | falling
    reason[list(located - {None})] = True
    assert np.array_equal(p.stable, ~reason)


@pytest.mark.parametrize("arc_step", [0.05, pytest.param(0.02, marks=pytest.mark.slow)])
def test_ripples_within_the_last_step_before_pull_in_are_found(arc_step):
    """Regression (independent review): for g/H = 0.5 the ripples come at 0.99914 of the voltage maximum, between the last
    regular state and pull-in. The limit does not depend on the arc step."""
    m, material, _model = ripple_model(0.5, 10, 6)
    with pytest.warns(RuntimeWarning, match="below the voltage maximum"):
        p = electrostatic_actuation_path_2d(m, maximum_travel=0.4, arc_step=arc_step, **material)
    ratio = p.stability_limit_electric_potential/p.pull_in_electric_potential
    on_mesh = p.mesh_stability_limit_electric_potential/p.pull_in_electric_potential
    print("last step", ratio, on_mesh)
    assert p.stability_limit_index < p.pull_in_index and p.unstable_modes[p.pull_in_index] > 1
    assert on_mesh == pytest.approx(0.9991433, abs=1e-6)
    assert ratio == pytest.approx(0.99913551, abs=2e-5) and p.stability_limit_reason == "resolved_motions"   # per wavelength


def test_negative_modes_are_also_counted_inside_the_solid():
    """A strongly compressed St. Venant-Kirchhoff solid is unstable inside, whatever its surface does: the two parts of
    the count (interior and surface) against all eigenvalues of the condensed tangent."""
    m, _material, model = ripple_model(1.0, 4, 2)
    n, seen = model.n, set()
    solid = np.unique(model.solid.cells)
    y = model.points[solid, 1] - model.points[solid, 1].max()
    for squeeze in (0.0, 0.2, 0.45, 0.6):
        z = model.start.copy()
        z[solid + n] = -squeeze*y*(1 + 0.05*np.sin(7*model.points[solid, 0]))
        z[np.setdiff1d(np.arange(2*n), model.solid.dofs)] = 0.0
        K = model.tangent(z, 0.0)[0].toarray()                    # no voltage: the solid alone
        s = model.solid_free
        values = np.linalg.eigvalsh(K[np.ix_(s, s)])
        count = model.stability(z, 0.0)[0]
        interior = np.linalg.eigvalsh(K[np.ix_(model.solid_inside, model.solid_inside)])
        seen.add(bool(interior[0] < 0))
        assert count == int(np.sum(values < 0))
    assert seen == {True, False}


SLOW = pytest.mark.slow


@pytest.mark.parametrize("cells, width, fraction", [
    (8, 4, 0.97), pytest.param(12, 6, 0.999, marks=SLOW), pytest.param(8, 4, 0.94, marks=SLOW), pytest.param(8, 4, 0.999, marks=SLOW),
    pytest.param(12, 6, 0.94, marks=SLOW), pytest.param(12, 6, 0.97, marks=SLOW)])
def test_unstable_states_before_the_maximum_are_refused(cells, width, fraction):
    m, material, _model = ripple_model(1.0, cells, width)
    with pytest.raises(PullInError, match="stab"):
        solve_electrostatic_actuation_2d(m, electric_potential=fraction*MAXIMUM_G_EQUALS_H, **material)


def test_the_stability_limit_is_reported_below_the_voltage_maximum():
    m, material, model = ripple_model(1.0, 8, 4)
    p, raised = shared_path(column, 1e-3, 1e-3, 4e-3, 8, maximum_travel=0.5)
    assert len(raised) == 1 and "loses its stability" in raised[0] and "below the voltage maximum" in raised[0]
    limit, top = p.stability_limit_electric_potential, p.pull_in_electric_potential
    k, on_mesh = p.stability_limit_index, p.mesh_stability_limit_electric_potential
    print("stability limit", limit/top, "travel", p.travel[k], "on this mesh", on_mesh/top, p.unstable_modes.tolist())
    assert top == pytest.approx(MAXIMUM_G_EQUALS_H, rel=1e-9) and 0.88 < on_mesh/top < 0.94
    assert limit/top == pytest.approx(SHORT_WAVES[1.0], abs=2e-6) and p.stability_limit_reason == "short_waves"
    assert np.all(p.stable[:k]) and not np.any(p.stable[k:]) and p.unstable_modes[-1] > 0
    assert 0 < p.short_wave_stiffness[k] <= 1e-5 and p.short_wave_stiffness[k + 1] < 0
    near = solve_electrostatic_actuation_2d(m, electric_potential=limit*(1 - 1e-5), **material)
    assert np.all(near.stable)
    with pytest.raises(PullInError, match="above the stability limit"):
        solve_electrostatic_actuation_2d(m, electric_potential=limit*(1 + 1e-5), **material)


def test_b8_unconverged_states_are_never_returned(monkeypatch):
    model = small_model()
    start = actuation._State(model.start, 0.0, np.zeros(len(model.free)), 1.0)
    first = actuation._advance(model, start, 0.05)
    assert actuation._advance(model, first, 3.0) is None      # the predictor pushes the surface through the ground
    folded = model.start.copy()
    folded[model.surface + model.n] = -1.5*model.gap
    assert model.inverted(folded) and not model.inverted(first.z)
    m, conditions = column(1e-2, 1e-3, width=1e-3)
    material = dict(youngs_modulus=E, poisson_ratio=NU, **conditions)
    converged = actuation._advance

    def stops(model, state, ds):
        new = converged(model, state, ds)
        return None if new is None or np.max(model.travel_of(new.z)) > 0.2 else new
    monkeypatch.setattr(actuation, "_advance", stops)
    with pytest.raises(ActuationConvergenceError) as caught:
        electrostatic_actuation_path_2d(m, maximum_travel=0.5, **material)
    path = caught.value.path
    assert 0.19 < path.travel[-1] <= 0.2 and path.pull_in_index is None and np.all(path.stable)
    with pytest.raises(ActuationConvergenceError, match="before electric_potential"):
        solve_electrostatic_actuation_2d(m, electric_potential=2*path.electric_potential[-1], **material)


@pytest.mark.parametrize("scale", [1e-9, 1e-6, 1e3])
def test_b9_units(scale):
    curves = []
    for s, modulus in ((1.0, E), (scale, 1.0), (scale, 1e12)):
        if s == 1.0:
            p = beam_ratio(graded_beam, CLAMPED, 20, 1)[1]
        else:
            m, conditions = graded_beam(0.05, 0.05/3, 1, scale=s)
            p = electrostatic_actuation_path_2d(m, youngs_modulus=modulus, poisson_ratio=NU, maximum_travel=0.42, **conditions)
        curves.append((p.pull_in_index, np.asarray(p.travel), np.asarray(p.electric_potential)/(s*np.sqrt(modulus)),
                       np.asarray(p.charge_per_depth)/(s*np.sqrt(modulus))))
    for c in curves[1:]:
        assert c[0] == curves[0][0]
        for a, b in zip(c[1:], curves[0][1:]):
            assert np.max(np.abs(a - b)) <= 1e-9*np.max(np.abs(b))


def test_b11_no_pull_in_is_reported_as_none():
    m, conditions = column(1e-2, 1e-3, width=1e-3)
    material = dict(poisson_ratio=NU, **conditions)
    limit = electrostatic_actuation_path_2d(m, youngs_modulus=E, maximum_travel=0.5, **material).pull_in_electric_potential
    p = electrostatic_actuation_path_2d(m, youngs_modulus=1e4*E, maximum_travel=0.9, electric_potential=2*limit,
                                        **material)
    assert p.pull_in_index is None and p.pull_in_electric_potential is None and np.all(p.stable)
    assert p.electric_potential[-1] == pytest.approx(2*limit, rel=1e-12) and p.travel[-1] < 1e-3
    short = electrostatic_actuation_path_2d(m, youngs_modulus=E, maximum_travel=0.2, **material)
    assert short.pull_in_index is None and short.travel[-1] == pytest.approx(0.2, rel=1e-12)


def test_a_maximum_just_past_the_end_of_the_curve_is_its_last_state():
    """Found in the step that passes maximum_travel, the maximum is kept after the state at maximum_travel, not before it."""
    m, conditions = column(1e-2, 1e-3, width=1e-3)
    material = dict(youngs_modulus=E, poisson_ratio=NU, **conditions)
    whole = electrostatic_actuation_path_2d(m, **material)
    top = float(whole.travel[whole.pull_in_index])
    r = electrostatic_actuation_path_2d(m, maximum_travel=0.999*top, **material)
    assert np.all(np.diff(r.travel) > 0) and np.all(np.diff(r.electric_potential) > 0)
    assert r.pull_in_index == r.stability_limit_index == len(r.travel) - 1
    assert r.travel[-2] == pytest.approx(0.999*top, rel=1e-9)
    assert r.stability_limit_electric_potential == pytest.approx(whole.stability_limit_electric_potential, rel=1e-12)
    assert np.all(r.stable[:-1]) and not r.stable[-1]


def test_inputs_are_checked():
    m, conditions = column(1e-2, 1e-3, width=1e-3)
    good = dict(youngs_modulus=E, poisson_ratio=NU, electric_potential=1.0, **conditions)
    for change, message in ((dict(electric_potential=[2.0, 1.0]), "increasing"), (dict(electric_potential=-1.0), "increasing"),
                            (dict(youngs_modulus=0.0), "youngs_modulus"), (dict(poisson_ratio=0.5), "poisson_ratio"),
                            (dict(ground=[]), "ground"), (dict(ground=m.boundary["top"]), "gap region"),
                            (dict(prescribed_displacement={"top": (0, 1.0)}), "pair of 0"),
                            (dict(prescribed_displacement={"walls": (0, 0)}), "not on the solid"),
                            (dict(sliding_boundary="top"), "exterior boundary of the gap"),
                            (dict(prescribed_displacement={"sides": (0, None)}), "free to move rigidly"),
                            (dict(gap_region="air"), "gap_region"), (dict(arc_step=0.5), "arc_step"),
                            (dict(mesh_stiffness="stiff"), "mesh_stiffness")):
        with pytest.raises(ValueError, match=message):
            solve_electrostatic_actuation_2d(m, **{**good, **change})
    with pytest.raises(TypeError):
        solve_electrostatic_actuation_2d(m, **{**good, "youngs_modulus": "1e6"})


@pytest.mark.parametrize("ratio", sorted(SHORT_WAVES))
@pytest.mark.parametrize("turn", [0.0, np.pi/6])
def test_short_waves_at_a_point_against_the_equation_per_wavenumber(ratio, turn):
    """R1: from the local strain and field alone, in any orientation."""
    from scipy.optimize import brentq
    lam, mu = NU/((1 + NU)*(1 - 2*NU)), 0.5/(1 + NU)
    c, s = np.cos(turn), np.sin(turn)
    R = np.array([[c, -s], [s, c]])

    def pressure(x):
        return (1 + ratio*x)*(lam + 2*mu)*((1 + ratio*x)**2 - 1)/2

    def stiffness(x):
        F = (R @ np.diag([1.0, 1 + ratio*x]) @ R.T)[None]
        A = actuation._derivative(lambda q: actuation._solid_stress(q, lam, mu), F.reshape(-1, 4).T)
        return waves.short_wave_stiffness(A.transpose(2, 0, 1).reshape(-1, 2, 2, 2, 2), F, np.array([pressure(x)]),
                                          R[:, 0][None], R[:, 1][None])[0]
    squared = lambda x: (1 - x)**2*pressure(x)                                # noqa: E731
    top = minimize_scalar(lambda x: -squared(x), bounds=(0.1, 0.9), method="bounded", options={"xatol": 1e-12}).x
    x = brentq(stiffness, 1e-3, top, xtol=1e-14)
    assert np.sqrt(squared(x)/squared(top)) == pytest.approx(SHORT_WAVES[ratio], rel=1e-6)


@pytest.mark.filterwarnings("ignore:the solid loses its stability")
def test_the_limit_does_not_rest_on_the_shortest_motions_of_the_mesh():
    """R2, R5, R7, R10: the limit is that of the equation on an uneven mesh, whose own motions miss it."""
    ratios = []
    for scale in (1.0, 1e-6):
        p, _raised = shared_path(uneven_layer, scale, maximum_travel=0.3)
        top = MAXIMUM_G_EQUALS_H*scale
        ratios.append((p.stability_limit_electric_potential/top, p.mesh_stability_limit_electric_potential/top))
    print("uneven mesh", ratios)
    assert ratios[0][0] == pytest.approx(SHORT_WAVES[1.0], abs=2e-6) and p.surface_edges_near_corners == 0
    assert ratios[0][1] < SHORT_WAVES[1.0] - 0.02                               # single elements give way far too early
    assert ratios[1] == pytest.approx(ratios[0], rel=1e-6)                     # located to 1e-6 of the gap


@pytest.mark.parametrize("support, held", [({"left": (0, 0)}, False), ({"left": (0, 0), "right": (None, 0)}, True)])
def test_a_part_that_hangs_on_a_point_is_refused_unless_it_is_held(support, held):
    """Two blocks of the solid that meet at one node, over a gap: the right one turns about it when nothing holds it."""
    x = np.linspace(0, 2, 9)*1e-3
    y = np.array([-0.5, 0, 0.5, 1.0, 1.5, 2.0])*1e-3
    tol = 1e-9
    mesh = tensor(x, y, lambda px, py: (py < 0).astype(int),
                  {"left": (lambda px, py: px < tol, True), "right": (lambda px, py: px > 2e-3 - tol, True),
                   "ground": (lambda px, py: py < -0.5e-3 + tol, False)},
                  keep=lambda px, py: (py < 0) | ((px < 1e-3) == (py < 1e-3)))
    options = dict(youngs_modulus=E, poisson_ratio=NU, ground=mesh.boundary["ground"], prescribed_displacement=support)
    if held:
        result = solve_electrostatic_actuation_2d(mesh, electric_potential=10.0, **options)
        assert result.electric_potential[-1] == pytest.approx(10.0, rel=1e-6)
        return
    with pytest.raises(ValueError, match=r"1 free motion of parts of the solid that meet the rest only at a point"):
        solve_electrostatic_actuation_2d(mesh, electric_potential=10.0, **options)


def test_points_near_a_corner_are_left_out_of_the_short_waves():
    m, conditions = cantilever(0.05, 0.05/3, 1)
    model = actuation._Model(m, youngs_modulus=E, poisson_ratio=NU, relative_permittivity=1.0, solid_region="solid",
                             gap_region="gap", mesh_stiffness="area", **{"sliding_boundary": (), **conditions})
    assert int(np.sum(model.surface_points.left_out)) == 8                     # two edges on each side of two corners
    assert 0 < model.surface_points.count < 2*len(model.surface_points.left_out)


def test_resolution_counts_the_elements_on_both_sides_of_the_surface():
    """A fine surface next to long elements in the gap resolves no shorter waves than those elements do."""
    from electrostatic_actuation_cases import tensor
    kept = []
    for ny in (1, 8):
        side = lambda x, y: (x < 1e-9) | (x > 2 - 1e-9)                        # noqa: E731
        m = tensor(np.linspace(0, 2, 17), np.concatenate([np.linspace(-1, 0, ny + 1), np.linspace(0, 1, 9)[1:]]),
                   lambda x, y: (y < 0).astype(int),
                   {"sides": (side, True), "walls": (side, False), "top": (lambda x, y: y > 1 - 1e-9, True),
                    "ground": (lambda x, y: y < 1e-9 - 1, False)})
        model = actuation._Model(m, youngs_modulus=E, poisson_ratio=NU, relative_permittivity=1.0, solid_region="solid",
                                 gap_region="gap", mesh_stiffness="area", ground=m.boundary["ground"],
                                 prescribed_displacement={"sides": (0, None), "top": (0, 0)}, sliding_boundary="walls")
        assert model.surface_element_size == pytest.approx(np.hypot(1/ny, 1/8), rel=1e-12)
        kept.append(model.resolved.shape[1])
    # u = sin(m pi x/2) for m >= 1 and v = cos(m pi x/2) for m >= 0, wavelengths 4/m of at least twice that edge (less 1 %)
    assert kept == [1 + 2*int(np.sqrt(1.02)*2/np.hypot(1/ny, 1/8)) for ny in (1, 8)]


@pytest.mark.parametrize("post, n, volts", [(1.0, 1, 2.6805e9), (0.5, 2, 1.0624e9), (1.5, 1, 4.2204e9)])
def test_g1_g2_a_tilt_is_a_motion_of_the_solid_and_not_an_error_of_the_mesh(post, n, volts):
    """The limit had been the voltage maximum, up to 1.9 times too high. ``volts``: a slice of the same plate in the 3D engine, which counts all
    motions, on a mesh of its own."""
    mesh, conditions = plate_on_a_post(n=n, post=post)
    with pytest.warns(RuntimeWarning, match="loses its stability"):
        p = electrostatic_actuation_path_2d(mesh, maximum_travel=0.35, **conditions)
    limit = p.stability_limit_electric_potential
    print("G1", post, n, limit, limit/volts - 1)
    assert limit == pytest.approx(p.mesh_stability_limit_electric_potential, rel=1e-6) and limit == pytest.approx(volts, rel=0.025)
    assert p.stability_limit_reason == "resolved_motions" and p.symmetry_note is None
    with pytest.raises(PullInError, match="such as a tilt"):
        solve_electrostatic_actuation_2d(mesh, electric_potential=1.1*limit, **conditions)


@pytest.mark.parametrize("air", [2, 5, 10, 20, 30, 60])
def test_j1_a_tilt_beside_one_long_air_cell_is_counted_where_it_is_first_lost(air):
    """Review AT-1: at the next state of the curve its unresolved share had grown past the bound, and it was called stable."""
    mesh, conditions = plate_beside_long_cells(air)
    p = electrostatic_actuation_path_2d(mesh, maximum_travel=0.35, **conditions)
    limit = p.stability_limit_electric_potential
    assert limit == pytest.approx(p.mesh_stability_limit_electric_potential, rel=1e-6) and p.unjudged_motion_electric_potential is None
    for volts in (1.01*limit, 1.3*limit):
        with pytest.raises(PullInError):
            solve_electrostatic_actuation_2d(mesh, electric_potential=volts, **conditions)


def test_j4_a_tilt_that_the_mesh_cannot_judge_is_warned_of():
    import warnings
    mesh, conditions = plate_beside_long_cells(30, overhang=(6,))
    with pytest.warns(UnjudgedMotionWarning, match="States above that voltage are called stable"):
        p = electrostatic_actuation_path_2d(mesh, maximum_travel=0.35, **conditions)
    lost = p.unjudged_motion_electric_potential
    assert p.stability_limit_index is None and lost == p.mesh_stability_limit_electric_potential
    for volts in (1.3*lost, 1.75*lost):                                    # its share grows with the voltage, to 0.9 here
        with pytest.warns(UnjudgedMotionWarning, match="may be a tilt of the solid"):
            r = solve_electrostatic_actuation_2d(mesh, electric_potential=volts, **conditions)
        assert r.stable[0] and r.unjudged_motion_electric_potential == pytest.approx(lost, rel=1e-4)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert solve_electrostatic_actuation_2d(mesh, electric_potential=0.9*lost, **conditions).stable[0]
    with pytest.raises(ValueError, match="too poorly to judge"):
        solve_electrostatic_actuation_modes_2d(mesh, mass_density=2330.0, electric_potential=1.3*lost, **conditions)


def test_l1_a_tilt_that_looks_like_an_error_of_the_mesh_is_warned_of():
    """A second review: 35 nodes, one cell along each overhang. The tilt is lost at 0.49 of the voltage maximum with a share above 0.5."""
    mesh, conditions = plate_beside_long_cells(40, overhang=(6,), thickness=3, above=(7,))
    assert len(mesh.nodes) == 35
    with pytest.warns(UnjudgedMotionWarning, match="States above that voltage are called stable"):
        p = electrostatic_actuation_path_2d(mesh, maximum_travel=0.6, **conditions)
    lost = p.unjudged_motion_electric_potential
    assert lost == p.mesh_stability_limit_electric_potential == pytest.approx(2.98684e9, rel=1e-4)
    assert p.stability_limit_reason == "pull_in" and p.stability_limit_electric_potential > 2*lost        # not lowered
    for volts in (1.1*lost, 5.8e9):                                             # the curve ends before the maximum, unseen
        with pytest.warns(UnjudgedMotionWarning, match="may be a tilt of the solid"):
            r = solve_electrostatic_actuation_2d(mesh, electric_potential=volts, **conditions)
        assert r.stable[0] and r.unjudged_motion_electric_potential == pytest.approx(lost, rel=1e-4)


def test_l3_a_layer_that_ripples_is_not_warned_of_wherever_its_curve_ends():
    """Single elements give way far below the short waves of the layer: known only from the curve past the voltages asked for."""
    import warnings
    mesh, conditions = layer_over_one_cell()
    with warnings.catch_warnings():
        warnings.simplefilter("error", UnjudgedMotionWarning)
        with pytest.warns(RuntimeWarning, match="loses its stability"):
            p = electrostatic_actuation_path_2d(mesh, maximum_travel=0.6, **conditions)
        limit, lost = p.stability_limit_electric_potential, p.mesh_stability_limit_electric_potential
        assert p.stability_limit_reason == "short_waves" and lost < 0.6*limit
        middle = 0.5*(lost + limit)
        assert solve_electrostatic_actuation_2d(mesh, electric_potential=middle, **conditions).stable[0]
        assert electrostatic_actuation_path_2d(mesh, maximum_travel=0.6, electric_potential=middle, **conditions).stable[-1]


def test_h3_a_comb_finger_moves_sideways():
    """Far below the voltage maximum of the finger kept in the middle. Closed form: a rigid bar on a cantilever, pulled by both walls."""
    from scipy.linalg import eigh
    mesh, conditions = comb_finger()
    neck, bar, bending = 6.0, 11.0, 1.6e11/(1 - 0.22**2)/12
    K = bending/neck**3*np.array([[12, -6*neck], [-6*neck, 4*neck**2]])
    spread = np.array([[bar, bar**2/2], [bar**2/2, bar**3/3]])                               # of the deflection y + theta s along the bar
    rigid = np.sqrt(eigh(K, spread, eigvals_only=True)[0]/(2*epsilon_0))
    with pytest.warns(RuntimeWarning, match="loses its stability"):
        p = electrostatic_actuation_path_2d(mesh, maximum_travel=0.1, **conditions)
    assert p.stability_limit_electric_potential == pytest.approx(rigid, rel=0.1) and p.stability_limit_reason == "resolved_motions"


def test_h3_the_weaker_of_two_plates_sets_the_limit():
    mesh, conditions = two_plates()
    with pytest.warns(RuntimeWarning, match="loses its stability"):
        p = electrostatic_actuation_path_2d(mesh, maximum_travel=0.2, **conditions)
    assert p.stability_limit_electric_potential == pytest.approx(1.0552e9, rel=0.04)          # a slice in the 3D engine


def test_g3_a_plane_of_symmetry_hides_the_tilt_and_the_result_says_so():
    mesh, conditions = plate_on_a_post(half=True)
    p = electrostatic_actuation_path_2d(mesh, maximum_travel=0.6, **conditions)
    assert p.stability_limit_reason == "pull_in" and p.pull_in_electric_potential > 5e9
    assert "stable within the symmetry" in p.symmetry_note and "tilting" in p.symmetry_note
    # the plane of symmetry given by the support alone (independent review)
    r = solve_electrostatic_actuation_2d(mesh, electric_potential=4e9, **{**conditions, "sliding_boundary": ()})
    assert r.stable[0] and r.symmetry_note == p.symmetry_note
    held = {**conditions["prescribed_displacement"], "cut": (0, 0)}                          # held in both: no plane of symmetry
    r = solve_electrostatic_actuation_2d(mesh, electric_potential=1e9, **{**conditions, "sliding_boundary": (), "prescribed_displacement": held})
    assert r.symmetry_note is None


def test_parts_of_different_size_are_resolved_each_by_its_own_elements():
    """Independent review: one longest edge for the whole surface called every motion of a small beam unresolved when a big one stood
    beside it."""
    from electrostatic_actuation_cases import beside, clamped_beam
    small = clamped_beam(0.001, 0.001, 24, L=0.1)
    m, conditions = beside(clamped_beam(0.3, 0.1, 8), small)
    options = dict(youngs_modulus=E, poisson_ratio=NU, relative_permittivity=1.0, solid_region="solid", gap_region="gap",
                   mesh_stiffness="area", sliding_boundary=())
    both, alone = actuation._Model(m, **conditions, **options), actuation._Model(small[0], **small[1], **options)
    ids = both.free[both.surface_free]
    x = both.points[ids % both.n, 0]*both.L
    bend = np.where((ids >= both.n) & (x > 1.5), np.sin(np.pi*(x - 2.0)/0.1)**2, 0.0)       # the small beam's first bending
    rough = bend - both.resolved @ (both.resolved.T @ bend)
    assert np.sum(rough**2) <= 1e-3*np.sum(bend**2)
    on_small = np.sum(both.resolved[x > 1.5]**2)                                # the number of motions that live there
    assert on_small == pytest.approx(alone.resolved.shape[1], abs=1e-6)
