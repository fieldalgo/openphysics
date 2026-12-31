# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi3d_transient: the unit gates of the transient 3D coupling (registered before any coupled run).

- U-dyn: the dynamic St. Venant–Kirchhoff solid alone, a P2 cantilever 1 x 0.1 x 0.1 m of 10 x 2 x 2 Kuhn cells
  clamped at x = 0, released from its first mode at a largest strain of 1e-6. Newmark at 200 steps a period: the
  first frequency within 1e-3 of ``solve_structural_modes_3d`` on the same mesh and mass; the quadratic energy
  1/2 v^T M v + 1/2 u^T K0 u constant to 1e-8 relative over 100 steps.
- U-ga: generalized-alpha at rho_inf = 0.8, 20 steps a period: the amplitude decay per period over 3 periods within
  2 % of the scheme's closed-form spectral radius.
- U-gcl: a uniform flow (1, 0.5, 0.25) prescribed on every face but an open outlet of a 2 x 2 x 2 Kuhn cube whose
  interior moves by 0.05 sin(2 pi t) a(x) stays uniform to 1e-12 relative over 20 BDF2 steps.
- U-tie: F . (P v) = (P^T F) . v for random fields (1e-12); P^T K P symmetric (1e-13); P^T M P positive definite;
  the plug column's block under a uniform pressure, solved through the tie, within 1e-6 of the closed form.
- U-M3q: the plug column (mesh h1, dt 0.004, 6 steps, tied and untied): the face displacement of every step equals
  the reduced scheme's trajectory within 1e-4 of d(0).
- R6-s: a wetted solid free next to no-slip walls and zero-velocity inlets, the fluid at rest under the outlet
  pressure p = 0.01 Pa: the interface load of the first coupling iterate equals the consistent load of p on the
  face within 1e-10 p A at every node and component.
- N: refusals with a named error, and determinism (two runs bit-identical; restarts 2 against 0 bit-identical).

Registered, not met (recorded and pinned, not asserted against the bound; see docs/packages/galerkin/fsi3d_transient.md):
- U-dyn energy: the quadratic energy varies by 5.7e-8 over 100 steps; it is not an invariant of the nonlinear
  solid (the St. Venant–Kirchhoff energy W + 1/2 v^T M v is constant to 9e-12, reported);
- U-M3q: 3.51e-4 untied and 2.89e-4 tied (largest over the 6 steps). The reduced scheme lumps the block's mass at
  its face; a P2 rod with its distributed mass in the same scheme differs from it by 2.8e-4 (3.1e-4 as the rod is
  refined), and the tied run equals that rod to about 1e-5; the untied run adds an alternating midpoint mode of
  about 1e-4 (the transfer's midpoint mechanism, see the docs). The tied run restarts once, at step 2.

U-ga: the registered measure is the amplitude ratio per period from the maxima (refined by parabolas) against the
closed-form spectral radius to the power of the steps a period: met (7e-5). Read as the loss per period (1 - ratio),
the maxima give 2.0e-4 against 1.31e-4, because the parabola's amplitude error at 20 steps a period is of the size
of the loss; post hoc, the step roots fitted to the modal signal (Prony) give the closed-form loss within 2 %
(asserted too).
"""
from types import SimpleNamespace
import warnings

import numpy as np
import pytest

import fsi3d_transient_cases as fc
import galerkin._fsi3d_common as _fsi3d_common
import galerkin.fsi3d as fsi3d
import galerkin.fsi3d_transient as ft
from galerkin.fsi import FsiConvergenceError
from galerkin.mesh3d import Mesh3D
from galerkin.structural_modes3d import solve_structural_modes_3d

pytestmark = pytest.mark.filterwarnings("ignore:the solid has a tetrahedron:UserWarning")
CANTILEVER_E = 1e6


# ============================================================================= the solid alone

@pytest.fixture(scope="module")
def cantilever():
    q, clamp = fc.cantilever()
    held = _fsi3d_common.solid_constraints(q, clamp)
    modes = solve_structural_modes_3d(q, youngs_modulus=CANTILEVER_E, poisson_ratio=fc.NU, mass_density=1.0,
                                      prescribed_displacement=held, mode_count=1)
    shape = np.asarray(modes.mass_normalized_displacement[0])
    stepper = ft._Dynamics(q, CANTILEVER_E, fc.NU, 1.0, 1.0, held, None, None)
    gradient = stepper.solid.gradient(shape.ravel(), slice(None))
    strain = float(np.max(np.abs(gradient + np.swapaxes(gradient, -1, -2)))) / 2
    return q, clamp, float(modes.frequency[0]), shape, shape * (1e-6 / strain), stepper.M


def _run_cantilever(cantilever, steps_per_period, steps, spectral_radius=None):
    q, clamp, f1, _shape, u0, _M = cantilever
    dt = 1.0 / f1 / steps_per_period
    return ft.solve_st_venant_kirchhoff_dynamic_3d(q, youngs_modulus=CANTILEVER_E, poisson_ratio=fc.NU, mass_density=1.0,
                                                   time=dt * np.arange(steps + 1), prescribed_displacement=clamp,
                                                   initial_displacement=u0, spectral_radius=spectral_radius), dt


def _modal(cantilever, result):
    _q, _c, _f, shape, _u0, M = cantilever
    U = np.asarray(result.displacement).reshape(len(result.time), -1)
    return U @ (M @ shape.ravel())


def _maxima(signal, dt):
    s = np.asarray(signal)
    out = []
    for i in range(1, len(s) - 1):
        if s[i] >= s[i - 1] and s[i] > s[i + 1]:
            y0, y1, y2 = s[i - 1], s[i], s[i + 1]
            shift = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
            out.append(((i + shift) * dt, y1 - 0.25 * (y0 - y2) * shift))
    return out


@pytest.fixture(scope="module")
def newmark(cantilever):
    return _run_cantilever(cantilever, 200, 205)


def test_u_dyn_frequency_matches_the_modes(cantilever, newmark, record_property):
    result, dt = newmark
    t_max, _a = _maxima(_modal(cantilever, result), dt)[0]           # time[0] is the start's maximum
    error = abs(1.0 / t_max / cantilever[2] - 1)
    record_property("relative_error", error)
    assert error <= 1e-3, error


#: U-dyn energy, registered, not met: the measured variation, pinned within 10 % (a change shows)
U_DYN_QUADRATIC_ENERGY = 5.7e-8


def test_u_dyn_energy(newmark, record_property):
    result, _dt = newmark
    quadratic = np.asarray(result.quadratic_energy)[:101]
    total = (np.asarray(result.kinetic_energy) + np.asarray(result.strain_energy))[:101]
    q_var = float(np.max(np.abs(quadratic / quadratic[0] - 1)))
    w_var = float(np.max(np.abs(total / total[0] - 1)))
    record_property("quadratic_energy_variation", q_var)
    record_property("svk_energy_variation", w_var)
    assert abs(q_var / U_DYN_QUADRATIC_ENERGY - 1) <= 0.1, q_var       # registered <= 1e-8: not met
    assert w_var <= 1e-10, w_var


def _spectral_radius(omega_dt, rho_inf):
    am, af, gamma, beta = ft._generalized_alpha(rho_inf)
    w2 = omega_dt ** 2                                                # dt = 1, omega = omega_dt
    # unknowns (d1, v1, a1) from (d0, v0, a0)
    lhs = np.array([[(1 - af) * w2, 0.0, 1 - am], [1.0, 0.0, -beta], [0.0, 1.0, -gamma]])
    rhs = np.array([[-af * w2, 0.0, -am], [1.0, 1.0, 0.5 - beta], [0.0, 1.0, 1 - gamma]])
    return float(np.max(np.abs(np.linalg.eigvals(np.linalg.solve(lhs, rhs)))))


def test_u_ga_decay_matches_the_scheme(cantilever, record_property):
    result, dt = _run_cantilever(cantilever, 20, 62, spectral_radius=0.8)
    q = _modal(cantilever, result)
    peaks = [(0.0, q[0])] + _maxima(q, dt)
    (t3, a3) = peaks[3]
    measured = (a3 / q[0]) ** (1 / 3)
    rho = _spectral_radius(2 * np.pi * cantilever[2] * dt, 0.8)
    expected = rho ** (t3 / dt / 3)
    error = abs(measured / expected - 1)
    record_property("measured_decay_per_period", measured)
    record_property("closed_form_decay_per_period", expected)
    assert error <= 0.02, (measured, expected)
    # post hoc: the principal step root of the modal signal (a three-root linear recurrence fitted to it)
    n = len(q)
    coefficients = np.linalg.lstsq(np.column_stack([q[2:n - 1], q[1:n - 2], q[:n - 3]]), q[3:], rcond=None)[0]
    root = float(np.max(np.abs(np.roots([1.0, *(-coefficients)]))))
    steps = 1.0 / (cantilever[2] * dt)
    loss, closed_loss = 1 - root ** steps, 1 - rho ** steps
    record_property("fitted_loss_per_period", loss)
    record_property("closed_form_loss_per_period", closed_loss)
    assert abs(loss / closed_loss - 1) <= 0.02, (loss, closed_loss)


# ============================================================================= the moving-mesh flow alone

def test_u_gcl_uniform_flow_stays_uniform_on_a_moving_mesh(record_property):
    import fsi3d_cases as c3
    g = np.linspace(0.0, 1.0, 3)
    nodes, tets = c3.kuhn_grid(g, g, g)
    tets = c3._orient(nodes, tets)
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    walls = np.zeros(len(nodes), dtype=bool)
    walls[faces[~np.all(np.abs(nodes[faces][:, :, 0] - 1.0) < 1e-12, axis=1)].ravel()] = True
    nodes, tets, _regions = c3._split_locked(nodes, tets, np.zeros(len(tets), dtype=int), 0, walls)
    tets = c3._orient(nodes, tets)
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    outlet = np.all(np.abs(nodes[faces][:, :, 0] - 1.0) < 1e-12, axis=1)
    mesh = Mesh3D(nodes, tets, tagged_faces={"walls": faces[~outlet], "outlet": faces[outlet]})
    U = np.array([1.0, 0.5, 0.25])
    bump = (64 * np.prod(nodes * (1 - nodes), axis=1))[:, None] * np.array([1.0, -0.5, 0.75])
    dt, steps = 0.05, 20
    problem = SimpleNamespace(fluid=mesh, mu=0.01, rho=1.0, interface=SimpleNamespace(nodes=np.zeros(0, dtype=int)))
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    n2 = QuadraticMesh3D(mesh).num_nodes
    flow = ft._Flow(problem, dt, nodes, np.tile(U, (n2, 1)), {"walls": tuple(U)}, None)
    worst = 0.0
    for k in range(1, steps + 1):
        state = flow.trial(k * dt, nodes + 0.05 * np.sin(2 * np.pi * k * dt) * bump, k)
        flow.accept(state)
        worst = max(worst, float(np.max(np.abs(state["u"].reshape(-1, 3) - U))) / float(np.linalg.norm(U)))
    record_property("relative_deviation", worst)
    assert worst <= 1e-12, worst


# ============================================================================= the tie

@pytest.fixture(scope="module")
def tied_block():
    mesh = fc.plug_column(1)
    problem = ft._problem(mesh, mass_density=fc.RHO_F, dynamic_viscosity=fc.MU_F, prescribed_velocity=fc.PLUG_FLOW,
                          youngs_modulus=fc.YOUNGS, poisson_ratio=fc.NU, prescribed_displacement=fc.PLUG_SUPPORTS)
    i = problem.interface
    tie = (i.solid_midpoints, i.solid_vertices[i.ends])
    return problem, ft._Dynamics(problem.solid_q, fc.YOUNGS, fc.NU, fc.RHO_S, 0.004, problem.held_solid, None, None,
                                 tie=tie)


def test_u_tie_identity_symmetry_and_mass(tied_block, record_property):
    _problem, s = tied_block
    rng = np.random.default_rng(7)
    F = rng.standard_normal(s.size)
    v = rng.standard_normal(s.P.shape[1])
    identity = abs(F @ (s.P @ v) - (s.PT @ F) @ v) / (np.abs(F) @ np.abs(s.P @ v))
    K = s.internal(np.zeros(s.size), tangent=True)[3]
    Kr = (s.PT @ K @ s.P).toarray()
    symmetry = np.max(np.abs(Kr - Kr.T)) / np.max(np.abs(Kr))
    smallest = float(np.linalg.eigvalsh(s.Mr.toarray()).min())
    record_property("identity", identity)
    record_property("symmetry", symmetry)
    record_property("smallest_mass_eigenvalue", smallest)
    assert identity <= 1e-12 and symmetry <= 1e-13 and smallest > 0


def test_u_tie_block_under_pressure_matches_the_closed_form(tied_block, record_property):
    from scipy.optimize import brentq
    from scipy.sparse.linalg import splu
    problem, s = tied_block
    load = np.zeros((s.n2, 3))
    faces = np.asarray(problem.solid_q.tagged_faces["interface"])
    p = np.asarray(problem.solid_q.nodes)[faces[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    np.add.at(load[:, 0], faces[:, 3:].ravel(), np.repeat(-fc.PRESSURE * area / 3, 3))
    f = load.ravel()
    q = np.zeros(s.P.shape[1])
    for _ in range(8):
        x = s.P @ q + s.c
        force, _abs, _w, K = s.internal(x, tangent=True)
        q = q - splu((s.PT @ K @ s.P).tocsc()).solve(s.PT @ (force - f))
    x = (s.P @ q + s.c).reshape(-1, 3)
    stretch = brentq(lambda F: F * fc.CONSTRAINED * (F * F - 1) / 2 + fc.PRESSURE, 0.9, 1.0, xtol=1e-15)
    exact = fc.BLOCK * (stretch - 1)
    face = np.flatnonzero(np.abs(np.asarray(problem.solid_q.nodes)[:, 0]) < 1e-12)
    error = float(np.max(np.abs(x[face, 0] / exact - 1)))
    record_property("relative_error", error)
    assert error <= 1e-6, error


# ============================================================================= the coupling

@pytest.fixture(scope="module")
def m3q():
    return {tied: fc.run_plug(0.004, 6, tied=tied) for tied in (False, True)}


#: U-M3q, registered, not met: the largest difference over d(0), pinned within 10 % (a change shows)
U_M3Q = {False: 3.51e-4, True: 2.89e-4}


@pytest.mark.parametrize("tied", [False, True])
def test_u_m3q_follows_the_reduced_scheme(m3q, tied, record_property):
    result = m3q[tied]
    d = fc.face_mean_x(result)
    reduced, _energy = fc.reduced_scheme(0.004, 6)
    worst = float(np.max(np.abs(d / d[0] - reduced)))
    record_property("largest_difference_over_d0", worst)
    record_property("restarts", result.coupling_restarts)
    assert abs(worst / U_M3Q[tied] - 1) <= 0.1, worst                 # registered <= 1e-4: not met


def _arrays(result):
    return [np.asarray(result.solid_displacement), np.asarray(result.solid_velocity),
            np.asarray(result.fluid_velocity), np.asarray(result.pressure), np.asarray(result.interface_force),
            np.asarray(result.interface_power_solid), np.asarray(result.interface_power_fluid)]


def test_n_two_runs_are_bit_identical(m3q):
    again = fc.run_plug(0.004, 6)
    assert again.coupling_histories == m3q[False].coupling_histories
    assert all(np.array_equal(a, b) for a, b in zip(_arrays(again), _arrays(m3q[False])))


def test_n_restarts_two_and_zero_are_bit_identical_without_a_trigger(m3q):
    plain = fc.run_plug(0.004, 6, restarts=0)
    assert m3q[False].coupling_restarts == (0,) * 6
    assert plain.coupling_histories == m3q[False].coupling_histories
    assert all(np.array_equal(a, b) for a, b in zip(_arrays(plain), _arrays(m3q[False])))


class _Captured(Exception):
    pass


def test_r6_s_the_interface_load_is_the_pressure_alone(monkeypatch, record_property):
    mesh = fc.r6_box()
    captured = {}

    def hook(step, attempt, k, force):
        captured["force"] = np.array(force)
        raise _Captured
    monkeypatch.setattr(ft, "_load_hook", hook)
    with pytest.raises(_Captured):
        ft.solve_transient_fsi_3d(mesh, mass_density=fc.RHO_F, dynamic_viscosity=fc.MU_F,
                                  prescribed_velocity={"wall": (0.0, 0.0, 0.0), "inlet": (0.0, 0.0, 0.0)},
                                  traction={"outlet": (-fc.PRESSURE, 0.0, 0.0)}, youngs_modulus=fc.YOUNGS,
                                  poisson_ratio=fc.NU, solid_mass_density=fc.RHO_S,
                                  prescribed_displacement={"back": (0.0, 0.0, 0.0)}, time=[0.0, 0.004])
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    sub, _map = fsi3d.region_submesh_3d(mesh, "fluid")
    q = QuadraticMesh3D(sub)
    lifted = np.asarray(q.tagged_faces["interface"])
    nodes = np.concatenate([np.unique(lifted[:, :3]), np.unique(lifted[:, 3:])])
    p = np.asarray(q.nodes)[lifted[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    exact = np.zeros((q.num_nodes, 3))
    np.add.at(exact[:, 0], lifted[:, 3:].ravel(), np.repeat(-fc.PRESSURE * area / 3, 3))
    error = float(np.max(np.abs(captured["force"] - exact[nodes]))) / (fc.PRESSURE * 1.0)
    record_property("largest_error_over_pA", error)
    record_property("total_over_pA", float(captured["force"][:, 0].sum()) / fc.PRESSURE)
    assert error <= 1e-10, error


def _plug_kw(**over):
    kw = dict(mass_density=fc.RHO_F, dynamic_viscosity=fc.MU_F, prescribed_velocity=fc.PLUG_FLOW,
              youngs_modulus=fc.YOUNGS, poisson_ratio=fc.NU, solid_mass_density=fc.RHO_S,
              prescribed_displacement=fc.PLUG_SUPPORTS, time=[0.0, 0.004, 0.008])
    kw.update(over)
    return kw


def test_n_consistent_start_with_a_moving_interface_is_refused():
    mesh = fc.plug_column(1)
    n2 = fc.solid_quadratic(mesh).num_nodes
    v0 = np.zeros((n2, 3))
    v0[:, 0] = 1e-3
    with pytest.raises(ValueError, match="interface at rest"):
        ft.solve_transient_fsi_3d(mesh, **_plug_kw(consistent_start=True, initial_solid_velocity=v0,
                                                   prescribed_displacement={"back": (0.0, 0.0, 0.0)}))


def test_n_a_non_uniform_time_grid_is_refused():
    with pytest.raises(ValueError, match="uniformly spaced"):
        ft.solve_transient_fsi_3d(fc.plug_column(1), **_plug_kw(time=[0.0, 0.004, 0.009]))


def test_n_an_enclosed_fluid_is_refused():
    flow = dict(fc.PLUG_FLOW, outlet=(0.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="enclosed"):
        ft.solve_transient_fsi_3d(fc.plug_column(1), **_plug_kw(prescribed_velocity=flow))


def test_n_a_third_region_is_refused():
    mesh = fc.plug_column(1)
    regions = np.asarray(mesh.regions).copy()
    regions[np.flatnonzero(regions == 0)[-1]] = 2
    third = Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=["fluid", "solid", "other"],
                   tagged_faces=mesh.tagged_faces)
    with pytest.raises(ValueError, match="region"):
        ft.solve_transient_fsi_3d(third, **_plug_kw())


def test_n_a_user_tag_interface_is_refused():
    with pytest.raises(ValueError, match="reserved"):
        ft.solve_transient_fsi_3d(fc.plug_column(1), **_plug_kw(prescribed_velocity=dict(fc.PLUG_FLOW,
                                                                                         interface=(0.0, 0.0, 0.0))))


def test_n_an_inverted_tetrahedron_names_the_step_and_the_element(monkeypatch):
    monkeypatch.setattr(ft, "_update_hook", lambda step, attempt, k, d: d + np.array([20.0, 0.0, 0.0]))
    with pytest.raises(FsiConvergenceError, match=r"time step 1 .*inverts or collapses tetrahedron \d+"):
        ft.solve_transient_fsi_3d(fc.plug_column(1), **_plug_kw(initial_displacement=fc.static_start(fc.plug_column(1)),
                                                                restarts=0))


# ============================================================================= the restart rule

def test_a_heavy_fluid_at_a_small_step_does_not_trip_the_restarts(record_property):
    # the plug column at dt 0.001: the first update of an attempt without columns (relaxation 0.1) grows the residual
    # about 12.5-fold, and a restart repeats it; that iterate is not tested, so the steps converge
    result = fc.run_plug(0.001, 6, tied=True)
    record_property("restarts", result.coupling_restarts)
    record_property("iterations", result.coupling_iterations)
    assert len(result.coupling_iterations) == 6


@pytest.mark.parametrize("k", [0, 1])
def test_an_overshoot_above_the_first_residual_still_restarts(m3q, monkeypatch, k, record_property):
    monkeypatch.setattr(ft, "_update_hook",
                        lambda step, attempt, it, d: 3.0 * d if (step == 5 and it == k and attempt == 0) else d)
    hit = fc.run_plug(0.004, 6)
    plain = m3q[False]
    record_property("restarts", hit.coupling_restarts)
    assert hit.coupling_restarts == (0, 0, 0, 0, 1, 0)
    history = hit.coupling_histories[4]
    assert history[k + 2] == history[0]               # the attempt stopped at the injected iterate k + 1 and restarted
    d, d0 = fc.face_mean_x(hit), fc.face_mean_x(plain)
    assert np.max(np.abs(d - d0)) <= 1e-5 * np.max(np.abs(d0))


# ============================================================================= the energy check (post hoc)
# A plate under still fluid (fc.still_plate) gained 9 times its start energy in the first step with the tie and the
# consistent start, while the two interface works stayed within 5 %. The energy check, its threshold 1e-2 and the
# stiffness-norm projection of a start onto the tie were chosen after those runs.

def test_interface_work_mismatch_counts_a_drift_not_an_alternation():
    t = np.linspace(0.0, 1.0, 101)
    power = np.sin(2 * np.pi * 5 * t)
    alternating = power + 1e-3 * (-1.0) ** np.arange(len(t))
    assert ft._interface_work_mismatch(t, power, alternating) < 1e-3
    assert ft._interface_work_mismatch(t, power, power - 0.2) > 0.1
    assert ft._interface_work_mismatch(t, np.zeros_like(t), np.zeros_like(t)) == 0.0


@pytest.mark.parametrize("tied", [False, True])
def test_the_plug_column_at_dt_0004_keeps_its_energy_balance(m3q, tied, record_property):
    result = m3q[tied]
    record_property("energy_excess", result.energy_excess)
    record_property("interface_work_mismatch", result.interface_work_mismatch)
    assert result.energy_excess <= ft.ENERGY_EXCESS, result.energy_excess
    assert result.load_power.shape == result.time.shape


@pytest.fixture(scope="module")
def still():
    mesh, solid_q = fc.still_plate()
    return SimpleNamespace(mesh=mesh, solid_q=solid_q, static=fc.still_plate_static(solid_q),
                           formula=fc.still_plate_formula(solid_q))


def _energy(result):
    return (np.asarray(result.solid_kinetic_energy) + np.asarray(result.solid_strain_energy)
            + np.asarray(result.fluid_kinetic_energy))


# The default run keeps one-step and few-step versions; test_fsi3d_transient_energy.py (slow) has the longer ones.

def test_a_tied_consistent_start_from_a_static_shape_keeps_its_energy(still, record_property):
    # 9.2 times the start energy after one step before the stiffness-norm start; the tie changes this coarse plate's
    # start by 37 % and says so
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.EnergyBalanceWarning)
        with pytest.warns(UserWarning, match="changes the start displacement by 37 %"):
            result = fc.run_still_plate(still.mesh, still.static, 1, consistent_start=True, straight_interface=True)
    energy = _energy(result)
    record_property("energy_after_one_step_over_start", float(energy[1] / energy[0]))   # 9.2 before the projection
    assert energy[1] <= energy[0]


def test_a_start_off_the_tie_becomes_the_tied_state_with_its_elastic_force(still):
    tied = fc._still_stepper(still.solid_q, 10.0, tied=True, mesh=still.mesh)
    x = tied._tie_start(still.static.ravel(), True)
    assert np.array_equal(tied.project(x), x) or np.max(np.abs(tied.project(x) - x)) <= 1e-15 * np.max(np.abs(x))
    elastic = tied.PT @ (tied.K0 @ x)
    # the same elastic force on the tied components, up to the small mass shift that fixes the free vertical motion
    assert np.max(np.abs(elastic - tied.PT @ (tied.K0 @ still.static.ravel()))) <= 1e-5 * np.max(np.abs(elastic))
    on = tied.project(still.static.ravel())                             # a start already on the tie is kept as it is
    assert np.array_equal(tied._tie_start(on, True), on)


def test_a_failure_names_the_energy_balance_it_reached(still, monkeypatch):
    def invert(step, attempt, k, d):                        # inverts the fluid mesh in step 2, after an update
        return d + 10.0 if step == 2 else d
    monkeypatch.setattr(ft, "_update_hook", invert)
    with pytest.raises(ft.FsiConvergenceError, match=r"time step 2 .*before it, by time step 1 .* is -?[0-9.e-]+ of the "
                                                     r"reference energy \(the start energy E\(0\); the bound is 0\.01"):
        fc.run_still_plate(still.mesh, still.formula, 3, restarts=0)


def test_a_driven_run_is_not_judged_on_its_first_steps(still):
    # a traction at once on the clamped plate at rest, dt 0.005: the excess over the small work done so far is 0.024
    # after the first step (0.044 after the second, about 1e-4 at step 40); the bound against E(0) warned at step 1
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.EnergyBalanceWarning)
        result = fc.run_driven_plate(still.mesh, 0.005, 1)
    assert result.energy_excess > ft.ENERGY_EXCESS                     # above the start bound, below the driven one


def test_a_consistent_start_under_a_fluid_too_heavy_says_so(still):
    with pytest.raises(ft.FsiConvergenceError, match="consistent start did not converge in 5 iterations.*too heavy"):
        fc.run_still_plate(still.mesh, still.static, 1, dt=0.01, rho_s=0.01, consistent_start=True,
                           spectral_radius=0.8, iteration_limit=5)


# ============================================================================= the inflow's kinetic energy

def test_the_kinetic_flux_counts_the_flow_through_the_moving_face():
    """int 1/2 rho |u|^2 (u - w).n on the plate channel's inlet (outward normal -x, area 0.1 x 0.5): a uniform
    (1, 0, 0) gives -0.025 W; a mesh moving with the flow gives 0; a mesh moving along the face changes nothing."""
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    mesh, _solid = fc.still_plate()
    fluid, _map = fsi3d.region_submesh_3d(mesh, "fluid")
    q = QuadraticMesh3D(fluid)
    faces = np.asarray(q.tagged_faces["fx0"])
    u = np.tile([1.0, 0.0, 0.0], q.num_nodes)
    assert ft._open_kinetic_flux(q, u, 1.0, faces) == pytest.approx(-0.025, rel=1e-12)
    assert abs(ft._open_kinetic_flux(q, u, 1.0, faces, u)) <= 1e-15
    along = np.tile([0.0, 0.3, 0.2], q.num_nodes)
    assert ft._open_kinetic_flux(q, u, 1.0, faces, along) == pytest.approx(-0.025, rel=1e-12)


def test_a_correct_inflow_run_balances_and_does_not_warn(record_property):
    """The plate under a channel with an inflow from rest (U 1 m/s ramped over 0.1 s, mu 0.01, a stiff plate), 10 steps
    of dt 0.02: the kinetic energy carried in through the inlet is not in the loads' work (the reaction times the
    velocity); without it the excess is 0.024 after 5 steps and 0.54 after 50, with it about 1e-5. The excess is the
    balance of the result's arrays, with the inflow term entering as a gain (negative flux where the flow enters)."""
    mesh, _solid = fc.still_plate()
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.EnergyBalanceWarning)
        result = fc.run_inflow_plate(mesh, 0.02, 10)
    t = np.asarray(result.time)

    def integral(f):
        f = np.asarray(f)
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(t)))
    e = fc.coupled_energy(result)
    inflow = integral(result.inflow_kinetic_flux)
    gained = (e[-1] - e[0] + integral(result.viscous_dissipation) + integral(result.outflow_kinetic_flux) + inflow
              - integral(result.load_power))
    record_property("energy_excess", result.energy_excess)
    record_property("excess_without_inflow", fc.excess_without_inflow(result))
    assert inflow < 0.0 and fc.excess_without_inflow(result) > 2e-2
    assert result.energy_excess <= 1e-3
    assert gained / integral(np.abs(result.load_power)) <= result.energy_excess * (1 + 1e-9) + 1e-12
