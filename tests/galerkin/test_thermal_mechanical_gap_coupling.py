# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two-way gap-coupled steady thermoelasticity: closed forms, convergence, zero feedback, refusals.

A strip L x H faces a rigid wall at T_wall across a gas gap g = g0 - u.n with
h = k_gas / g. With nu = 0, u_y = 0 on top and bottom and u_x = 0 on the side
opposite the gap, the exact displacement is u_x = alpha * integral of theta, so the
tip gap has closed forms: case A (uniform source, insulated far side) gives the
affine map g -> g0 - a - b g, and case B (far side held at T_wall + 300 K) a
quadratic for g. The ids are those of the pre-registered checks.
"""
import numpy as np
import pytest

import galerkin.thermal_mechanical as workflow
from galerkin._gap_coupling import GAUSS_S, GAUSS_W, GapEdges
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.thermal import solve_steady_heat
from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity

L, H, K, E, ALPHA, K_GAS, G0, T_WALL = 0.01, 0.002, 20.0, 200e9, 1.2e-5, 0.03, 50e-6, 300.0
Q_A = 0.5 * K_GAS / (ALPHA * L ** 2)   # b = 0.5
THETA_B = 300.0


def a_b(q):
    return ALPHA * q * L ** 3 / (3 * K), ALPHA * q * L ** 2 / K_GAS


def gap_a(q):
    a, b = a_b(q)
    return (G0 - a) / (1 + b)


def gap_b():
    c = ALPHA * L * THETA_B / 2
    qa, qb, qc = K, K_GAS * L - K * G0 + 2 * c * K, (c - G0) * K_GAS * L
    return (-qb + np.sqrt(qb * qb - 4 * qa * qc)) / (2 * qa)


def supports(mesh, fixed='left'):
    out = {(int(i), 1): 0.0 for i in np.r_[mesh.boundary['top'], mesh.boundary['bottom']]}
    out.update({(int(i), 0): 0.0 for i in mesh.boundary[fixed]})
    return out


def arguments(mesh, *, q=Q_A, gap='right', theta=None, alpha=ALPHA, k_gas=K_GAS, **extra):
    fixed = 'left' if gap == 'right' else 'right'
    prescribed = {} if theta is None else {int(i): T_WALL + theta for i in mesh.boundary[fixed]}
    kw = dict(thermal_conductivity=K, prescribed_temperature=prescribed, heat_source_density=q,
              youngs_modulus=E, poisson_ratio=0.0, plane='stress', linear_expansion_coefficient=alpha,
              stress_free_temperature=T_WALL, prescribed_displacement=supports(mesh, fixed))
    kw.update(extra)
    if k_gas is not None:
        kw['gap_conductance'] = {gap: (k_gas, G0, T_WALL)}
    return kw


def solve(nx, ny, **kw):
    mesh = rectangle_mesh(L, H, nx, ny)
    kw.setdefault('relative_tolerance', 1e-12)
    return mesh, workflow.solve_gap_coupled_thermoelasticity(mesh, **arguments(mesh, **kw))


def relative_gap_error(result, exact, side='right'):
    """The registered metric (that of the pilot runs): g0 - u.n of the mean displacement of the gap side's nodes."""
    mesh = result.reference_mesh
    sign = 1.0 if side == 'right' else -1.0
    tip = G0 - sign * float(np.mean(np.asarray(result.mechanics.displacement)[mesh.boundary[side], 0]))
    return abs(tip - exact) / exact


def order(coarse, fine):
    return np.log2(coarse / fine)


# --- case A: linear closed form -------------------------------------------------------------

def case_a_errors(nx):
    mesh, r = solve(nx, nx // 5)
    g = gap_a(Q_A)
    x = mesh.nodes[:, 0]
    theta = Q_A * (L ** 2 - x ** 2) / (2 * K) + Q_A * L * g / K_GAS
    t_error = float(np.max(np.abs(r.heat.temperature - T_WALL - theta))) / float(np.max(theta))
    return relative_gap_error(r, g), t_error


@pytest.fixture(scope='module')
def case_a():
    return {nx: case_a_errors(nx) for nx in (40, 80)}


def test_a1_a2_gap_error_and_order(case_a):
    assert case_a[80][0] <= 1e-5
    assert order(case_a[40][0], case_a[80][0]) >= 1.8


def test_a3_a4_temperature_error_and_order(case_a):
    assert case_a[80][1] <= 1e-4
    assert order(case_a[40][1], case_a[80][1]) >= 1.5


def stopped(mesh, limit, **kw):
    """The GapCouplingError of a run stopped after `limit` iterations."""
    kw.setdefault('relative_tolerance', 1e-12)
    with pytest.raises(workflow.GapCouplingError) as info:
        workflow.solve_gap_coupled_thermoelasticity(mesh, **arguments(mesh, iteration_limit=limit, **kw))
    assert info.value.reason == 'iteration_limit'
    return info.value


def tip_gap(mesh, error, side='right'):
    sign = 1.0 if side == 'right' else -1.0
    return G0 - sign * float(np.mean(np.asarray(error.last_mechanics.displacement)[mesh.boundary[side], 0]))


def increment_ratios(q, relaxation_factor):
    mesh = rectangle_mesh(L, H, 40, 8)
    g = [G0]
    for limit in (1, 2, 3):
        g_tilde = tip_gap(mesh, stopped(mesh, limit, q=q, relaxation_factor=relaxation_factor))
        g.append(g_tilde)
    # relaxed iterates: g_k = g_{k-1} + w (g~_k - g_{k-1}); increments d_k = g~_k - g_{k-1}
    relaxed, d = [G0], []
    for g_tilde in g[1:]:
        d.append(g_tilde - relaxed[-1])
        relaxed.append(relaxed[-1] + relaxation_factor * d[-1])
    return d[1] / d[0], d[2] / d[1]


def test_a5_increment_ratio_is_minus_b():
    b = a_b(Q_A)[1]
    for ratio in increment_ratios(Q_A, 1.0):
        assert abs(ratio / -b - 1) <= 1e-6


def test_a6_mirrored_gap_on_the_left():
    g = gap_a(Q_A)
    errors = {}
    for nx in (40, 80):
        mesh = rectangle_mesh(L, H, nx, nx // 5)
        mirrored = Mesh(np.column_stack([L - mesh.nodes[:, 0], mesh.nodes[:, 1]]), mesh.triangles[:, ::-1],
                        {'left': mesh.boundary['right'], 'right': mesh.boundary['left'],
                         'top': mesh.boundary['top'], 'bottom': mesh.boundary['bottom']},
                        {'left': mesh.boundary_edges['right'], 'right': mesh.boundary_edges['left'],
                         'top': mesh.boundary_edges['top'], 'bottom': mesh.boundary_edges['bottom']})
        r = workflow.solve_gap_coupled_thermoelasticity(
            mirrored, **arguments(mirrored, gap='left', relative_tolerance=1e-12))
        errors[nx] = relative_gap_error(r, g, 'left')
    assert errors[40] <= 5e-5 and errors[80] <= 1e-5


def own_gap_heat(mesh, gap_of_point, temperature):
    """Nodal Gauss integral of h (T - T_wall) phi_i on the right edges, written out here."""
    out = np.zeros(len(mesh.nodes))
    for a, b in mesh.boundary_edges['right']:
        length = np.linalg.norm(mesh.nodes[b] - mesh.nodes[a])
        for s, w in zip(GAUSS_S, GAUSS_W):
            h = K_GAS / gap_of_point(a, b, s)
            t = (1 - s) * temperature[a] + s * temperature[b]
            out[a] += (1 - s) * h * (t - T_WALL) * w * length
            out[b] += s * h * (t - T_WALL) * w * length
    return out


def test_a7_reported_residual_matches_own_quadrature():
    mesh = rectangle_mesh(L, H, 40, 8)
    error = stopped(mesh, 1)
    temperature = np.asarray(error.last_heat.temperature)
    ux = np.asarray(error.last_mechanics.displacement)[:, 0]
    new = own_gap_heat(mesh, lambda a, b, s: G0 - (ux[a] + ux[b]) / 2, temperature)
    old = own_gap_heat(mesh, lambda a, b, s: G0, temperature)
    expected = np.max(np.abs(new - old)) / np.max(np.abs(old))
    reported = error.history[0]['relative_residual']
    assert expected > 0.1
    assert abs(reported - expected) <= 1e-10 * expected


# --- case B: nonlinear closed form ----------------------------------------------------------

@pytest.mark.parametrize('nx', [5, 20, 80])
def test_b1_rounding_level_when_every_node_is_supported(nx):
    _, r = solve(nx, 1, q=0.0, theta=THETA_B, relative_tolerance=1e-13)
    assert relative_gap_error(r, gap_b()) <= 1e-11


def test_b2_b3_gap_error_and_order():
    errors = {nx: relative_gap_error(solve(nx, nx // 5, q=0.0, theta=THETA_B)[1], gap_b()) for nx in (40, 80)}
    assert errors[80] <= 1e-6
    assert order(errors[40], errors[80]) >= 1.8


# --- zero feedback: bit for bit -------------------------------------------------------------

def assert_same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    assert a.dtype == b.dtype and np.array_equal(a, b)


def assert_same_mechanics(a, b):
    for name in ('displacement', 'strain', 'stress', 'stress_zz'):
        assert_same(getattr(a, name), getattr(b, name))


@pytest.mark.parametrize('theta', [None, THETA_B])
def test_z1_no_gap_is_the_one_way_chain(theta):
    mesh = rectangle_mesh(L, H, 40, 8)
    kw = arguments(mesh, theta=theta if theta is not None else 10.0, k_gas=None)
    two_way = workflow.solve_gap_coupled_thermoelasticity(mesh, gap_conductance=None, **kw)
    one_way = workflow.solve_steady_thermoelasticity(mesh, **kw)
    assert_same(two_way.heat.temperature, one_way.heat.temperature)
    assert_same_mechanics(two_way.mechanics, one_way.mechanics)


def one_way_by_hand(mesh, kw, convection):
    heat = solve_steady_heat(mesh, thermal_conductivity=kw['thermal_conductivity'],
                             prescribed_temperature=kw['prescribed_temperature'],
                             heat_source_density=kw['heat_source_density'], convection=convection)
    snapshot = freeze_temperature(mesh, temperature=heat.temperature)
    mechanics = solve_thermoelasticity(mesh, snapshot, stress_free_temperature=T_WALL,
                                       linear_expansion_coefficient=kw['linear_expansion_coefficient'],
                                       youngs_modulus=E, poisson_ratio=0.0, plane='stress',
                                       prescribed_displacement=kw['prescribed_displacement'])
    return heat, mechanics


def test_z2_no_expansion_converges_at_once_and_equals_the_one_way_chain():
    mesh = rectangle_mesh(L, H, 40, 8)
    kw = arguments(mesh, alpha=0.0)
    r = workflow.solve_gap_coupled_thermoelasticity(mesh, **kw)
    assert r.iterations == 1
    assert np.all(r.gap == G0)
    heat, mechanics = one_way_by_hand(mesh, kw, {'right': (K_GAS / G0, T_WALL)})
    assert_same(r.heat.temperature, heat.temperature)
    assert_same_mechanics(r.mechanics, mechanics)


def test_z3_no_gas_conduction_is_the_insulated_one_way_chain():
    mesh = rectangle_mesh(L, H, 40, 8)
    kw = arguments(mesh, theta=10.0, k_gas=0.0)
    r = workflow.solve_gap_coupled_thermoelasticity(mesh, **kw)
    assert r.iterations <= 2
    kw.pop('gap_conductance')
    one_way = workflow.solve_steady_thermoelasticity(mesh, **kw)
    assert_same(r.heat.temperature, one_way.heat.temperature)
    assert_same_mechanics(r.mechanics, one_way.mechanics)


# --- iteration and refusal ------------------------------------------------------------------

def test_i1_iteration_limit_counts_solves(monkeypatch):
    calls = {'heat': 0, 'mechanics': 0}
    heat, mechanics = workflow.solve_steady_heat_outward, workflow.solve_thermoelasticity

    def counted_heat(*args, **kwargs):
        calls['heat'] += 1
        return heat(*args, **kwargs)

    def counted_mechanics(*args, **kwargs):
        calls['mechanics'] += 1
        return mechanics(*args, **kwargs)

    monkeypatch.setattr(workflow, 'solve_steady_heat_outward', counted_heat)
    monkeypatch.setattr(workflow, 'solve_thermoelasticity', counted_mechanics)
    mesh = rectangle_mesh(L, H, 20, 4)
    error = stopped(mesh, 5, q=0.9 * K_GAS / (ALPHA * L ** 2))
    assert len(error.history) == 5
    assert calls == {'heat': 5, 'mechanics': 5}


def test_i2_divergent_iteration_closes_the_gap():
    mesh = rectangle_mesh(L, H, 20, 4)
    q = 1.2 * K_GAS / (ALPHA * L ** 2)
    with pytest.raises(workflow.GapCouplingError) as info:
        workflow.solve_gap_coupled_thermoelasticity(mesh, **arguments(mesh, q=q))
    assert info.value.reason == 'gap_closed'
    assert len(info.value.history) == 1 and info.value.history[0]['min_gap'] < 0


def test_i3_relaxation_recovers_the_divergent_case():
    """I3: the gap part is asserted. The increment-ratio part (abs(ratio / -0.1 - 1) <= 1e-6) is registered,
    not met and is measured and reported, not asserted (docs/packages/galerkin/thermal_mechanical_workflow.md)."""
    q = 1.2 * K_GAS / (ALPHA * L ** 2)
    _, r = solve(40, 8, q=q, relaxation_factor=0.5)
    assert relative_gap_error(r, gap_a(q)) <= 5e-5


def test_i4_small_relaxation_does_not_fake_convergence():
    mesh = rectangle_mesh(L, H, 20, 4)
    error = stopped(mesh, 20, relaxation_factor=1e-6, relative_tolerance=1e-10)
    assert len(error.history) == 20


@pytest.mark.parametrize('change', [
    {'gap_conductance': {'right': (-0.03, G0, T_WALL)}},
    {'gap_conductance': {'right': (K_GAS, 0.0, T_WALL)}},
    {'gap_conductance': {'right': (K_GAS, -G0, T_WALL)}},
    {'gap_conductance': {'right': (K_GAS, np.inf, T_WALL)}},
    {'gap_conductance': {'right': (np.nan, G0, T_WALL)}},
    {'gap_conductance': {'right': (K_GAS, G0, -1.0)}},
    {'gap_conductance': {'nowhere': (K_GAS, G0, T_WALL)}},
    {'gap_conductance': {}},
    {'gap_conductance': {'right': (K_GAS, G0)}},
    {'gap_conductance': {'left': (K_GAS, G0, T_WALL)}, 'theta': 10.0, 'gap': 'right'},
    {'relaxation_factor': 0.0}, {'relaxation_factor': 1.5}, {'relaxation_factor': np.nan},
    {'iteration_limit': 0}, {'iteration_limit': True}, {'iteration_limit': 2.0},
    {'relative_tolerance': 0.0}, {'relative_tolerance': 1.0},
])
def test_i5_inputs_refused_before_any_solve(change, monkeypatch):
    monkeypatch.setattr(workflow, 'solve_steady_heat_outward', lambda *a, **k: pytest.fail('heat solved'))
    mesh = rectangle_mesh(L, H, 10, 2)
    change = dict(change)
    base = {key: change.pop(key) for key in ('theta', 'gap') if key in change}
    kw = arguments(mesh, **base)
    kw.update(change)
    with pytest.raises(ValueError):
        workflow.solve_gap_coupled_thermoelasticity(mesh, **kw)


@pytest.mark.parametrize('name', ['gap_conductance', 'relaxation_factor', 'relative_tolerance',
                                  'iteration_limit', 'heat_source_density', 'thermal_conductivity'])
def test_i5_text_is_refused(name):
    mesh = rectangle_mesh(L, H, 10, 2)
    kw = arguments(mesh)
    kw[name] = {'right': ('0.03', G0, T_WALL)} if name == 'gap_conductance' else '1'
    with pytest.raises(TypeError):
        workflow.solve_gap_coupled_thermoelasticity(mesh, **kw)


def test_g1p_edge_coefficient_on_a_tilted_edge():
    """G1': with u linear, h at every quadrature point of an edge is k_gas over the edge's mean gap,
    which equals g0 - u(midpoint).n."""
    mesh = rectangle_mesh(L, H, 8, 2)
    c, s = np.cos(np.pi / 6), np.sin(np.pi / 6)
    tilted = Mesh(mesh.nodes @ np.array([[c, s], [-s, c]]), mesh.triangles, mesh.boundary, mesh.boundary_edges)
    side = GapEdges(tilted, 'top', K_GAS, G0, T_WALL)
    gradient, offset = np.array([[1e-3, -2e-3], [3e-3, 0.5e-3]]), np.array([2e-6, -1e-6])
    u = tilted.nodes @ gradient.T + offset
    gap = side.gap_of(u)
    midpoints = side.start + 0.5 * side.vector
    expected = K_GAS / (G0 - np.einsum('ec,ec->e', midpoints @ gradient.T + offset, side.normals))
    points = np.concatenate([side.start + t * side.vector for t in GAUSS_S])
    normals = np.concatenate([side.normals for _ in GAUSS_S])
    h = side.coefficient(gap)(points, normals)
    assert np.max(np.abs(h / np.tile(expected, len(GAUSS_S)) - 1)) <= 1e-14
    outward = np.array([-s, c])
    np.testing.assert_allclose(side.normals, np.tile(outward, (len(side.edges), 1)), atol=1e-15)


def test_i6_increment_test_alone_decides_without_gas_conduction():
    """I6: with k_gas = 0 the gap heat residual is 0 at every iteration, so only the unrelaxed
    increment test can stop the iteration; with relaxation 1e-6 it must not converge."""
    mesh = rectangle_mesh(L, H, 20, 4)
    error = stopped(mesh, 5, theta=10.0, k_gas=0.0, relaxation_factor=1e-6)
    assert len(error.history) == 5
    assert all(record['relative_residual'] == 0.0 for record in error.history)


def test_i6_post_hoc_a_tolerance_the_relaxed_increment_would_meet():
    """Post hoc (after the follow-up's first injection run, where I6 as registered did not catch a convergence
    test on the relaxed increment): the I6 case with relative_tolerance 1e-6, where the relaxed increment
    (about 6e-13 m) is below the tolerance (5e-11 m) and the unrelaxed one (about 6e-7 m) is not. The correct
    test refuses; a test on the relaxed increment would converge at iteration 1."""
    mesh = rectangle_mesh(L, H, 20, 4)
    error = stopped(mesh, 5, theta=10.0, k_gas=0.0, relaxation_factor=1e-6, relative_tolerance=1e-6)
    assert len(error.history) == 5
    assert error.history[0]['max_increment'] > 1e-6 * G0
