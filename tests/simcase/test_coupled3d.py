# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.coupled3d (cad_document_v14.md sections 4 and 9): temperature tables and the coupled Joule solve,
checked on a structured bar against references independent of the code: the exact backward Euler recursion
of an insulated bar (R1), a one-dimensional boundary value solve of the steady bar with its ends held (R2),
and the table's own closed forms."""
import math

import numpy as np
import pytest

L, W, H = 0.02, 0.01, 0.005           # m: the bar along x


def bar(nx, ny=1, nz=1):
    """A structured tetrahedral bar, ``nx`` x ``ny`` x ``nz`` cells, six tetrahedra per cell, its faces tagged
    left (x = 0), right (x = L) and sides; one region ``bar``."""
    from simcase import mesh3d_from_mesher
    xs, ys, zs = np.linspace(0, L, nx + 1), np.linspace(0, W, ny + 1), np.linspace(0, H, nz + 1)
    nodes = np.array([[x, y, z] for x in xs for y in ys for z in zs])
    idx = lambda i, j, k: (i * (ny + 1) + j) * (nz + 1) + k
    tets = []
    for i, j, k in np.ndindex(nx, ny, nz):
        c = [idx(i + a, j + b, k + d) for a in (0, 1) for b in (0, 1) for d in (0, 1)]   # 000 001 ... 111
        p0, p7 = c[0], c[7]
        for a, b in ((c[4], c[6]), (c[6], c[2]), (c[2], c[3]), (c[3], c[1]), (c[1], c[5]), (c[5], c[4])):
            tets.append([p0, a, b, p7])
    tets = np.array(tets)
    vol = np.linalg.det(nodes[tets[:, 1:]] - nodes[tets[:, :1]])
    tets[vol < 0] = tets[vol < 0][:, [0, 2, 1, 3]]
    faces = {}
    local = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))
    count = {}
    for t in tets:
        for f in local:
            tri = tuple(t[list(f)])
            count.setdefault(tuple(sorted(tri)), []).append(tri)
    for key, tris in count.items():
        if len(tris) != 1:
            continue
        x = nodes[list(key), 0]
        name = "left" if np.all(x == 0) else "right" if np.all(x == L) else "sides"
        faces.setdefault(name, []).append(tris[0])
    return mesh3d_from_mesher(dict(nodes=nodes, tetrahedra=tets, regions=np.zeros(len(tets), dtype=np.int64),
                                   region_names=["bar"], boundary_faces={k: np.array(v) for k, v in faces.items()}))


def test_a_table_is_linear_between_its_points_and_integrates_exactly():
    from simcase import TableRangeError, TemperatureTable
    t = TemperatureTable([250.0, 300.0, 400.0], [1e-5, 2e-5, 4e-5])
    assert t.at([250.0, 275.0, 300.0, 350.0, 400.0]).tolist() == pytest.approx([1e-5, 1.5e-5, 2e-5, 3e-5, 4e-5], rel=1e-15)
    # the integral of the instantaneous coefficient from 300 K: trapezoids, exact for a piecewise-linear table
    assert t.integral(300.0, [250.0, 300.0, 325.0, 400.0]).tolist() == pytest.approx(
        [-50 * 1.5e-5, 0.0, 25 * (2e-5 + 2.5e-5) / 2, 100 * 3e-5], rel=1e-14, abs=1e-20)
    with pytest.raises(TableRangeError) as hot:
        t.at([260.0, 401.0, 450.0])
    assert (hot.value.kelvin, hot.value.range) == (450.0, (250.0, 400.0))      # the hottest above the table
    with pytest.raises(TableRangeError) as cold:
        t.at([249.0, 200.0, 300.0])
    assert cold.value.kelvin == 200.0                                            # the coldest below it
    with pytest.raises(TableRangeError):
        t.integral(240.0, [300.0])                                                # the start outside it


def sigma_table(sigma0, gamma, t0, span=(250.0, 900.0)):
    from simcase import TemperatureTable
    return TemperatureTable(list(span), [sigma0 * (1 + gamma * (t - t0)) for t in span])


def test_an_insulated_bar_heats_as_the_backward_euler_recursion_r1():
    """R1: every face insulated, sigma = sigma0 (1 + gamma theta): the temperature stays uniform and each
    step solves C (theta_n - theta_(n-1)) / dt = P0 (1 + gamma theta_n), so
    theta_n = (theta_(n-1) + dt P0 / C) / (1 - gamma dt P0 / C) exactly; the Picard loop meets it to its
    tolerance and the current follows sigma(theta_n)."""
    from simcase import solve_transient_joule3d_coupled
    mesh = bar(4)
    sigma0, gamma, t0, dv, rho_c = 1e5, 2e-3, 300.0, 0.02, 1e6
    times = np.linspace(0.0, 1000.0, 21)
    T, joule, electric, history, _, _, _ = solve_transient_joule3d_coupled(
        mesh, times, np.full(mesh.num_nodes, t0), {"left": dv, "right": 0.0}, {"bar": sigma_table(sigma0, gamma, t0)},
        dict(prescribed={}, thermal_conductivity={"bar": 10.0}, volumetric_heat_capacity={"bar": rho_c}),
        tolerance_k=1e-10)
    A, V = W * H, L * W * H
    p0, c = sigma0 * A * dv ** 2 / L, rho_c * V
    theta = 0.0
    for s in range(1, len(times)):
        dt = times[s] - times[s - 1]
        theta = (theta + dt * p0 / c) / (1 - gamma * dt * p0 / c)
        assert np.ptp(T[s]) <= 1e-9 and T[s].mean() - t0 == pytest.approx(theta, rel=1e-9)
    current = electric.inward_current["left"]
    assert current == pytest.approx(sigma0 * (1 + gamma * theta) * A * dv / L, rel=1e-8)
    assert len(history["iterations"]) == 20 and all(k >= 2 for k in history["iterations"])
    assert max(history["temperature_change_k"]) <= 1e-10 and max(history["conductivity_change_rel"]) <= 1e-8


def steady_reference(sigma0, gamma, k, dv, n=4001):
    """R2 as a one-dimensional boundary value problem: (sigma(theta) V')' = 0, k theta'' = -sigma V'^2,
    V(0) = dv, V(L) = 0, theta(0) = theta(L) = 0 (scipy's solve_bvp, tolerance 1e-8, far below the errors checked)."""
    from scipy.integrate import solve_bvp
    x = np.linspace(0, L, n)

    def f(x, y):                       # y = V, J (= -sigma V'), theta, theta'
        s = sigma0 * (1 + gamma * y[2])
        return np.vstack([-y[1] / s, np.zeros_like(x), y[3], -(y[1] ** 2 / s) / k])

    guess = np.vstack([dv * (1 - x / L), np.full_like(x, sigma0 * dv / L), np.zeros_like(x), np.zeros_like(x)])
    sol = solve_bvp(f, lambda a, b: np.array([a[0] - dv, b[0], a[2], b[2]]), x, guess, tol=1e-8, max_nodes=2000000)
    assert sol.success
    return sol


def test_a_steady_bar_held_at_its_ends_converges_to_the_reference_r2():
    """R2: the ends held at T0 (also the electrodes), the sides insulated, sigma falling with T: the current
    and the midpoint temperature converge at second order in h to the one-dimensional reference."""
    from simcase import solve_joule3d_coupled
    sigma0, gamma, k, dv, t0 = 1e5, -4e-3, 10.0, 0.1, 300.0
    ref = steady_reference(sigma0, gamma, k, dv)
    i_ref, mid_ref = ref.sol(0.0)[1] * W * H, ref.sol(L / 2)[2]
    errors = []
    for nx in (8, 16, 32):
        mesh = bar(nx)
        ends = {int(n): t0 for n in np.unique(np.concatenate([mesh.tagged_faces["left"].ravel(), mesh.tagged_faces["right"].ravel()]))}
        electric, heat, history, _, _ = solve_joule3d_coupled(
            mesh, {"left": dv, "right": 0.0}, {"bar": sigma_table(sigma0, gamma, t0, (250.0, 400.0))},
            dict(prescribed=ends, thermal_conductivity={"bar": k}), initial_temperature=t0, tolerance_k=1e-10)
        T = np.asarray(heat.temperature)
        mid = T[np.isclose(np.asarray(mesh.nodes)[:, 0], L / 2)].mean() - t0
        errors.append((abs(electric.inward_current["left"] / i_ref - 1), abs(mid / mid_ref - 1)))
        assert history["temperature_change_k"][-1] <= 1e-10 and history["conductivity_change_rel"][-1] <= 1e-8
        # the power balance at the converged state: the electrodes' power is the Joule heat
        assert electric.inward_electric_power == pytest.approx(electric.joule_power, rel=1e-10)
    for (a, b), (c, d) in zip(errors, errors[1:]):
        assert a / c > 3.5 and b / d > 3.5, errors                                  # second order in h


def test_a_loop_that_does_not_converge_is_refused_with_its_last_changes():
    from simcase import CouplingError, solve_joule3d_coupled
    mesh = bar(4)
    ends = {int(n): 300.0 for n in np.unique(np.concatenate([mesh.tagged_faces["left"].ravel(), mesh.tagged_faces["right"].ravel()]))}
    with pytest.raises(CouplingError) as refused:
        solve_joule3d_coupled(mesh, {"left": 0.1, "right": 0.0}, {"bar": sigma_table(1e5, -4e-3, 300.0, (250.0, 400.0))},
                              dict(prescribed=ends, thermal_conductivity={"bar": 10.0}), initial_temperature=300.0,
                              iterations=1)
    e = refused.value
    assert e.iterations == 1 and e.interval is None and e.temperature_change_k > 1.0 and e.conductivity_change_rel > 1e-8


def test_an_iterate_outside_the_table_is_refused_not_clipped():
    from simcase import TableRangeError, solve_joule3d_coupled
    mesh = bar(4)
    ends = {int(n): 300.0 for n in np.unique(np.concatenate([mesh.tagged_faces["left"].ravel(), mesh.tagged_faces["right"].ravel()]))}
    with pytest.raises(TableRangeError) as refused:
        solve_joule3d_coupled(mesh, {"left": 0.5, "right": 0.0}, {"bar": sigma_table(1e5, -1e-3, 300.0, (290.0, 310.0))},
                              dict(prescribed=ends, thermal_conductivity={"bar": 10.0}), initial_temperature=300.0)
    assert refused.value.region == "bar" and refused.value.kelvin > 310.0 and refused.value.range == (290.0, 310.0)


def _planes(mesh, ends=("x0",)):
    """Symmetry supports: u_x = 0 at x = 0 (and at x = L with "xL"), u_y = 0 at y = 0, u_z = 0 at z = 0."""
    x = np.asarray(mesh.nodes)
    held = {}
    for n in range(len(x)):
        if x[n, 0] == 0.0:
            held[(n, 0)] = 0.0
        if "xL" in ends and x[n, 0] == L:
            held[(n, 0)] = 0.0
        if x[n, 1] == 0.0:
            held[(n, 1)] = 0.0
        if x[n, 2] == 0.0:
            held[(n, 2)] = 0.0
    return held


ALPHA_TABLE = ([250.0, 500.0], [1e-5, 2e-5])          # alpha(300) = 1.2e-5, alpha(400) = 1.6e-5


def test_a_free_bar_takes_the_integral_of_its_expansion_table_r3():
    """R3: a uniform temperature, held only by symmetry planes: the strain is the integral of alpha from
    T_ref in every direction, (1.2e-5 + 1.6e-5) / 2 x 100 K = 1.4e-3, the stress zero (exact on P1)."""
    from simcase import TemperatureTable, solve_linear_elastic3d
    mesh = bar(6)
    T = np.full(mesh.num_nodes, 400.0)
    strain = TemperatureTable(*ALPHA_TABLE).integral(300.0, T[np.asarray(mesh.tets)].mean(axis=1))
    solution, _ = solve_linear_elastic3d(mesh, _planes(mesh), 2e11, 0.3, temperature=T, stress_free_temperature=300.0,
                                         linear_expansion_coefficient=0.0, thermal_strain=strain)
    x = np.asarray(mesh.nodes)
    np.testing.assert_allclose(solution.displacement, 1.4e-3 * x, rtol=0, atol=1e-15)
    np.testing.assert_allclose(solution.stress, 0.0, atol=1e-3)


def test_a_clamped_bar_takes_minus_e_of_t_times_the_integral_r4():
    """R4: ends held axially, sides free, nu = 0, a uniform 400 K: sigma_xx = -E(400) x 1.4e-3 exactly, with
    E(T) a table (2.1e11 at 250 K, 1.6e11 at 500 K: E(400) = 1.8e11)."""
    from simcase import TemperatureTable, solve_linear_elastic3d
    mesh = bar(6)
    T = np.full(mesh.num_nodes, 400.0)
    mean = T[np.asarray(mesh.tets)].mean(axis=1)
    modulus = TemperatureTable([250.0, 500.0], [2.1e11, 1.6e11]).at(mean)
    strain = TemperatureTable(*ALPHA_TABLE).integral(300.0, mean)
    solution, _ = solve_linear_elastic3d(mesh, _planes(mesh, ("x0", "xL")), modulus, 0.0, temperature=T,
                                         stress_free_temperature=300.0, linear_expansion_coefficient=0.0,
                                         thermal_strain=strain)
    s = np.asarray(solution.stress)
    np.testing.assert_allclose(s[:, 0, 0], -1.8e11 * 1.4e-3, rtol=1e-12)
    np.testing.assert_allclose(s[:, 1:, 1:], 0.0, atol=1e-3)


def test_a_clamped_bar_with_a_linear_temperature_converges_to_r5():
    """R5: ends held axially at 300 K and 500 K, the temperature linear in x, nu = 0, alpha constant 1.2e-5,
    E(T) linear: N = -A alpha int (T - T_ref) dx / int dx / E(T(x)), a logarithm; the axial force from the
    end reactions, E at each tetrahedron's mean temperature, converges to it at second order in h refined
    in every direction (refined along x only, with one cell across, the tetrahedra of a cell take different
    E side by side and the rate falls to about first order)."""
    from simcase import TemperatureTable, solve_linear_elastic3d
    t1, t2, t_ref, alpha = 300.0, 500.0, 300.0, 1.2e-5
    table = TemperatureTable([250.0, 550.0], [2.25e11, 0.75e11])
    e1, e2 = table.at([t1, t2])
    compliance = L * math.log(e1 / e2) / (e1 - e2) if e1 != e2 else L / e1     # int dx / E for E linear in x
    exact = -alpha * L * ((t1 + t2) / 2 - t_ref) / compliance                    # N / A
    errors = []
    for n in (1, 2, 4):
        mesh = bar(8 * n, 4 * n, 2 * n)
        x = np.asarray(mesh.nodes)
        T = t1 + (t2 - t1) * x[:, 0] / L
        mean = T[np.asarray(mesh.tets)].mean(axis=1)
        solution, _ = solve_linear_elastic3d(mesh, _planes(mesh, ("x0", "xL")), table.at(mean), 0.0, temperature=T,
                                             stress_free_temperature=t_ref, linear_expansion_coefficient=alpha)
        force = np.asarray(solution.reaction_force)[x[:, 0] == 0, 0].sum() / (W * H)
        errors.append(abs(-force / exact - 1))
    for a, b in zip(errors, errors[1:]):
        assert a / b > 3.5, errors                                                # measured 3.75 and 3.92
    assert errors[-1] < 5e-5


SYNTHETIC = dict(E=1e9, nu=0.25, alpha=1e-3, t0=300.0, rho_c=3.8e6)     # R8's: beta 2e6, rho c_eps 2e6, delta 0.5


def _thermoelastic(mesh, held, q, times, per_iterate=False, **options):
    """The coupled loop on ``mesh`` with SYNTHETIC, a uniform source ``q`` and every face insulated: through one
    heat solve's factorization (``heat_run``, the capacity being fixed) or, with ``per_iterate``, a heat solve per
    iterate."""
    from simcase.thermal_transient3d import _iterated_heat3d
    from simcase import solve_linear_elastic3d, solve_transient_heat3d, solve_transient_thermoelastic3d_coupled
    m = SYNTHETIC
    tets = np.asarray(mesh.tets)
    beta = m["E"] * m["alpha"] / (1 - 2 * m["nu"])

    def heat_step(previous, a, b, source, capacity):
        solved, _, _ = solve_transient_heat3d(mesh, [a, b], previous, {}, {"bar": 10.0}, capacity,
                                              heat_source_density=source)
        return np.asarray(solved.temperature)[-1]

    def elastic(T):
        strain = m["alpha"] * (T[tets].mean(axis=1) - m["t0"])
        solution, _ = solve_linear_elastic3d(mesh, held, m["E"], m["nu"], temperature=T, stress_free_temperature=m["t0"],
                                             linear_expansion_coefficient=0.0, thermal_strain=strain)
        return solution, np.trace(np.asarray(solution.strain), axis1=1, axis2=2)

    def heat_run(grid, initial, capacity, interval_iteration):
        _iterated_heat3d(mesh, grid, initial, {}, {"bar": 10.0}, capacity, interval_iteration)

    moduli = lambda T: (np.full(len(tets), m["alpha"]), np.full(len(tets), beta))
    return solve_transient_thermoelastic3d_coupled(
        mesh, times, np.full(mesh.num_nodes, m["t0"]), heat_step=heat_step, elastic=elastic, moduli=moduli,
        rho_c=np.full(len(tets), m["rho_c"]), reference_kelvin=m["t0"], base_source=np.full(len(tets), q),
        heat_run=None if per_iterate else heat_run, **options)


def test_a_free_body_heated_uniformly_heats_as_uncoupled_r7():
    """R7: held only by symmetry planes, insulated, q uniform: tr eps = 3 alpha theta, so the thermoelastic heat
    -T0 beta 3 alpha dtheta/dt and the capacity rho c - 3 T0 alpha beta give theta = q t / (rho c) exactly."""
    mesh = bar(3)
    times = np.linspace(0.0, 10.0, 6)
    # the iteration contracts by -3 T0 alpha beta / rho c_eps = -0.9 per iterate; relaxation 1 / 1.9 removes it
    T, structures, sources, capacities, _, history = _thermoelastic(mesh, _planes(mesh), 3.8e6, times, tolerance_k=1e-10,
                                                                     relaxation=1 / 1.9)
    for s, t in enumerate(times):
        np.testing.assert_allclose(T[s], 300.0 + 3.8e6 * t / 3.8e6, rtol=0, atol=1e-8)
    np.testing.assert_allclose(capacities, 2e6, rtol=1e-12)
    np.testing.assert_allclose(sources, -1.8e6, rtol=1e-6)      # -T0 beta 3 alpha (1 K/s): the term heats 1.8e6 W/m3 less
    assert max(history["iterations"]) <= 4 and max(history["temperature_change_k"]) <= 1e-10
    # without relaxation the same loop needs about log(1e-10) / log(0.9) = 220 iterations, refused at 50
    from simcase import CouplingError
    with pytest.raises(CouplingError) as refused:
        _thermoelastic(mesh, _planes(mesh), 3.8e6, times[:2], tolerance_k=1e-10)
    assert refused.value.interval == 1 and 1e-4 < refused.value.temperature_change_k < 1e-1


def test_a_held_body_heats_with_the_capacity_at_constant_strain_r9():
    """R9: every displacement held: tr eps = 0, no thermoelastic heat, theta = q t / (rho c - 3 T0 alpha beta),
    1.9 times as fast as uncoupled."""
    mesh = bar(3)
    held = dict.fromkeys(np.ndindex(mesh.num_nodes, 3), 0.0)
    times = np.linspace(0.0, 10.0, 6)
    for per_iterate in (False, True):                 # through one heat solve's factorization, and a solve per iterate
        T, _, sources, _, _, history = _thermoelastic(mesh, held, 3.8e6, times, per_iterate=per_iterate,
                                                      tolerance_k=1e-10)
        for s, t in enumerate(times):
            np.testing.assert_allclose(T[s], 300.0 + 1.9 * t, rtol=0, atol=1e-8)
        np.testing.assert_allclose(sources, 0.0, atol=1e-6)
        assert history["iterations"] == [2] * 5      # the first iterate starts from the previous T; nothing moves


def test_a_capacity_at_constant_strain_that_is_not_positive_is_refused():
    from simcase import CapacityError
    mesh = bar(2)
    with pytest.raises(CapacityError) as refused:
        old = SYNTHETIC["rho_c"]
        SYNTHETIC["rho_c"] = 1.5e6                                       # 1.5e6 - 1.8e6 < 0
        try:
            _thermoelastic(mesh, _planes(mesh), 3.8e6, [0.0, 1.0])
        finally:
            SYNTHETIC["rho_c"] = old
    assert refused.value.capacity_j_m3_k == pytest.approx(-0.3e6) and refused.value.kelvin == pytest.approx(300.0)


def test_a_per_tetrahedron_value_of_the_wrong_length_is_refused():
    """work_terms called directly (its thermal terms) checks the length of a per-tetrahedron array, as the
    solve does."""
    from simcase import solve_linear_elastic3d
    from simcase.structure3d import work_terms
    mesh = bar(2)
    solution, _ = solve_linear_elastic3d(mesh, _planes(mesh), 2e11, 0.3)
    with pytest.raises(ValueError, match="per-tetrahedron"):
        work_terms(mesh, solution, np.full(mesh.num_tets - 1, 2e11), 0.3, temperature=np.full(mesh.num_nodes, 310.0),
                   stress_free_temperature=300.0, linear_expansion_coefficient=1e-5)
