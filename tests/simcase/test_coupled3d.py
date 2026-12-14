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


def bar(nx):
    """A structured tetrahedral bar, ``nx`` cells along x and one across, six tetrahedra per cell, its faces
    tagged left (x = 0), right (x = L) and sides; one region ``bar``."""
    from simcase import mesh3d_from_mesher
    xs, ys, zs = np.linspace(0, L, nx + 1), np.array([0.0, W]), np.array([0.0, H])
    nodes = np.array([[x, y, z] for x in xs for y in ys for z in zs])
    idx = lambda i, j, k: (i * 2 + j) * 2 + k
    tets = []
    for i in range(nx):
        c = [idx(i + a, b, d) for a in (0, 1) for b in (0, 1) for d in (0, 1)]   # 000 001 010 011 100 101 110 111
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
    T, joule, electric, history, _, _ = solve_transient_joule3d_coupled(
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
        electric, heat, history, _ = solve_joule3d_coupled(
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
