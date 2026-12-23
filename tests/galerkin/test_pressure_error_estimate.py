# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The estimated pressure error of the direct flow solves and its warning (galerkin._pressure_error).

A lid-driven bulk that only a thin channel ties to the outlet has a right velocity and a pressure level that rounding
shifts by the rounding of the flux times the channel's resistance. The reference refines the same matrices with 80-bit
residuals. Registered before the implementation: an error over 1e-3 of the region's pressure scale is always reported,
one under 1e-6 never, and the estimate is not under a twentieth of the error. The thresholds were set knowing the
measurements of a prototype; the scale became a mean over the region after the first version missed the corner cases.
"""
import warnings

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

import stokes_cases as cases
from galerkin import _flow_residual, _pressure_error, _saddle_point
from galerkin.level_set import solve_two_phase_flow
from galerkin.mesh import Mesh
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.non_newtonian import Carreau, solve_non_newtonian_flow
from galerkin.stokes import solve_stokes

EXTENDED = np.finfo(np.longdouble).eps < 1e-18


def mesh_of(rs, zs, keep, tag, power=1.0):
    """Every kept cell of the grid as four triangles around its centre; ``tag`` names an outer edge by its midpoint."""
    points, index, triangles = [], {}, []

    def node(x, y):
        if (x, y) not in index:
            index[x, y] = len(points)
            points.append((x, y))
        return index[x, y]
    for x0, x1 in zip(rs, rs[1:]):
        for y0, y1 in zip(zs, zs[1:]):
            x, y = (x0 + x1)/2, (y0 + y1)/2
            if keep(x, y):
                a, b, c, d, m = node(x0, y0), node(x1, y0), node(x1, y1), node(x0, y1), node(x, y)
                triangles += [[a, b, m], [b, c, m], [c, d, m], [d, a, m]]
    points, owned = np.array(points), {}
    for t in triangles:
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            owned.setdefault((min(a, b), max(a, b)), []).append((a, b))
    edges = np.array([v[0] for v in owned.values() if len(v) == 1])
    names = np.array([tag(*p) for p in points[edges].mean(axis=1)])
    tagged = {str(k): edges[names == k] for k in np.unique(names)}
    return Mesh(points, np.array(triangles), {k: np.unique(v) for k, v in tagged.items()}, tagged)


def bulk_with_channel(h, length=1.0, grading=1.0, n=6):
    """The unit square with a channel of height h from its lower right side; ``grading`` gathers the nodes at the lid's
    corners. Tags top, wall and out."""
    x = np.linspace(0, 1, 2*n + 1) if grading > 1 else np.linspace(0, 1, n + 1)
    x = np.where(x < .5, .5*(2*x)**grading, 1 - .5*(2*(1 - x))**grading)
    s = np.linspace(0, 1, n + 1)[1:]
    ys = np.concatenate([np.linspace(0, h, 5), 1 - (1 - h)*(1 - s)**grading])
    xs = np.concatenate([x, 1 + length*np.linspace(0, 1, 2*n + 1)[1:]])
    end = xs[-1]
    return mesh_of(xs, ys, lambda x, y: x < 1 or y < h,
                   lambda x, y: "out" if x == end else "top" if y == ys[-1] else "wall")


def lid(x, y):
    return np.stack([4*x*(1 - x), 0*x], axis=-1)


HELD = {"top": lid, "wall": (0.0, 0.0)}


def told(function, *args, **kwargs):
    """The result and the texts of its warnings."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = function(*args, **kwargs)
    return result, [str(w.message) for w in caught]


def refined(A, B, mean, momentum, continuity):
    """The pressure of the same system, refined with 80-bit residuals of node-wise scaled factors."""
    n, m = B.shape[1], B.shape[0]
    d = 1/np.sqrt(np.abs(A.diagonal()))
    q = 1/np.sqrt(np.asarray(((B @ sp.diags_array(d)).power(2)).sum(axis=1)).ravel())
    S = np.concatenate([d, 1e2*q])
    keep = np.arange(n + m) if mean is None else np.delete(np.arange(n + m), n)
    K = sp.block_array([[A, B.T], [B, None]], format="coo")
    lu = splu((sp.diags_array(S) @ K.tocsc() @ sp.diags_array(S)).tocsc()[:, keep][keep])
    b = np.concatenate([momentum, continuity]).astype(np.longdouble)
    x = np.zeros(n + m, dtype=np.longdouble)
    for _ in range(40):
        r = b.copy()
        np.subtract.at(r, K.row, K.data.astype(np.longdouble)*x[K.col])
        if mean is not None:                        # the rounding of the net flux, spread as the multiplier spreads it
            r[n:] -= np.sum(r[n:])/np.sum(mean)*mean
        y = np.zeros(n + m)
        y[keep] = lu.solve(np.asarray(r*S, dtype=float)[keep])
        x += y*S
        if np.max(np.abs(y*S)[n:]) <= 1e-9*np.max(np.abs(x[n:])):
            break
    p = x[n:]
    return np.asarray(p if mean is None else p - (mean @ p)/np.sum(mean), dtype=float)


def judged(monkeypatch, function, *args, **kwargs):
    """[(region, true error, estimate, reported)], both relative to the region's scale, of a Stokes solve."""
    solve, findings, seen, given = _saddle_point.solve, _pressure_error.findings, [], []
    with monkeypatch.context() as patch:
        patch.setattr(_saddle_point, "solve", lambda *a, **k: seen.append(a[:5]) or solve(*a, **k))
        patch.setattr(_pressure_error, "findings", lambda *a: given.append(a) or findings(*a))
        result, texts = told(function, *args, **kwargs)
    pressure, estimates, cells, *_rest, ids, names = given[-1]
    assert len(estimates) == 4 and any(np.array_equal(e, result.pressure_error_estimate) for e in estimates)
    reported = {name for name, *_ in findings(*given[-1])}
    assert bool(reported) == bool(texts)
    with monkeypatch.context() as patch:
        patch.setattr(_pressure_error, "LEVEL", -1.0)
        scales = {name: scale for name, _worst, scale, *_ in findings(*given[-1])}
    error = pressure - refined(*seen[-1])
    out = []
    for k, name in enumerate(names):
        nodes = np.unique(cells[ids == k])
        out.append((name, np.max(np.abs(error[nodes]))/scales[name], max(np.max(np.abs(e[nodes])) for e in estimates)/scales[name],
                    name in reported))
    return out


def check(rows):
    for name, true, estimate, reported in rows:
        assert reported or true <= 1e-3, (name, true, estimate)
        assert not reported or true >= 1e-6, (name, true, estimate)
        assert true <= 1e-10 or estimate >= true/20, (name, true, estimate)


@pytest.mark.skipif(not EXTENDED, reason="needs 80-bit long doubles for the reference")
@pytest.mark.parametrize("h,length,reported", [(1e-1, 1.0, False), (1e-3, 1.0, False), (1e-5, 1.0, True),
                                               (1e-2, 100.0, False), (1e-5, 100.0, True)])
def test_a_bulk_behind_a_thin_channel(monkeypatch, h, length, reported):
    rows = judged(monkeypatch, solve_stokes, bulk_with_channel(h, length), dynamic_viscosity=1.0, prescribed_velocity=HELD)
    check(rows)
    assert rows[0][3] == reported


@pytest.mark.skipif(not EXTENDED, reason="needs 80-bit long doubles for the reference")
@pytest.mark.parametrize("grading", [2.0, 3.0, 4.0])
def test_a_singular_corner_does_not_hide_the_error(monkeypatch, grading):
    """The lid's corners raise the largest pressure to 1e3 to 6e4 Pa where the mean is 3 Pa. Against the largest
    pressure and stress, errors of a tenth of the mean went unreported."""
    mesh = bulk_with_channel(1e-5, grading=grading)
    first = np.unique(mesh.nodes[:, 0])[1]

    def full_lid(x, y):
        return np.stack([np.clip(np.minimum(x, 1 - x)/(2*first), 0, 1), 0*x], axis=-1)
    check(judged(monkeypatch, solve_stokes, mesh, dynamic_viscosity=1.0,
                 prescribed_velocity={"top": full_lid, "wall": (0.0, 0.0)}))


@pytest.mark.skipif(not EXTENDED, reason="needs 80-bit long doubles for the reference")
@pytest.mark.parametrize("contrast,below", [(1e8, True), (1e13, True), (1e14, False)])
def test_two_layers_are_judged_each_by_its_own_pressure(monkeypatch, contrast, below):
    mesh = cases.box_mesh(1.0, 1.0, 12, 12, layers=0.5)
    mu = {"lower": 1.0, "upper": contrast} if below else {"lower": contrast, "upper": 1.0}
    held = {"top": lid, "left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": (0.0, 0.0)}
    rows = judged(monkeypatch, solve_stokes, mesh, dynamic_viscosity=mu, prescribed_velocity=held)
    check(rows)
    if contrast == 1e13:                             # the thin fluid's level is off, and only its level
        assert [r[3] for r in rows] == [True, False]
        _result, (text,) = told(solve_stokes, mesh, dynamic_viscosity=mu, prescribed_velocity=held)
        assert "region 'lower'" in text and "its level only" in text and "'upper'" not in text


def shear(x, y):
    return np.stack([y, 0*x], axis=-1)


@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
def test_a_flow_without_pressure_is_not_reported(ratio):
    held = {"bottom": (0.0, 0.0), "top": (1.0, 0.0), "left": shear, "right": shear}
    result, texts = told(solve_stokes, cases.box_mesh(ratio, 1.0, 16, 8), dynamic_viscosity=1.0, prescribed_velocity=held)
    assert not texts and np.max(np.abs(result.pressure)) <= 1e-5


@pytest.mark.parametrize("velocity,force", [((1.0, 0.0), (0.0, 0.0)), ((0.0, 0.0), (0.0, -9810.0)),
                                            ((0.0, 0.0), (0.0, 0.0))])
def test_uniform_flow_hydrostatics_and_nothing_are_not_reported(velocity, force):
    held = {side: velocity for side in ("left", "right", "bottom", "top")}
    _result, texts = told(solve_stokes, cases.box_mesh(1.0, 1.0, 8, 8), dynamic_viscosity=1e-3, prescribed_velocity=held,
                          body_force_density=force)
    assert not texts


def test_injections_the_scale_needs_each_of_its_parts(monkeypatch):
    """The largest pressure of the whole mesh as the scale misses the thin fluid; without the stress, Couette is
    reported."""
    findings = _pressure_error.findings
    mesh = cases.box_mesh(1.0, 1.0, 12, 12, layers=0.5)
    held = {"top": lid, "left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": (0.0, 0.0)}
    with monkeypatch.context() as patch:
        patch.setattr(_pressure_error, "findings", lambda p, e, cells, nodes, sizes, stress, speed, ids, names: findings(
            p, e, cells, nodes, sizes, stress, speed, 0*ids, ["all"]))
        _result, texts = told(solve_stokes, mesh, dynamic_viscosity={"lower": 1.0, "upper": 1e13}, prescribed_velocity=held)
        assert not texts
    with monkeypatch.context() as patch:
        patch.setattr(_pressure_error, "findings", lambda p, e, cells, nodes, sizes, stress, speed, ids, names: findings(
            p, e, cells, nodes, sizes, 0*stress, 0*speed, ids, names))
        _result, texts = told(solve_stokes, cases.box_mesh(1.0, 1.0, 8, 8), dynamic_viscosity=1.0,
                              prescribed_velocity={"bottom": (0.0, 0.0), "top": (1.0, 0.0), "left": shear, "right": shear})
        assert texts


@pytest.mark.parametrize("h,reported", [(1e-2, False), (1e-5, True)])
def test_the_nonlinear_solves_estimate_it_too(h, reported):
    mesh = bulk_with_channel(h)
    flow, texts = told(solve_navier_stokes, mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=HELD)
    assert bool(texts) == reported and flow.pressure_error_estimate.shape == flow.pressure.shape
    law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.1, time_constant=0.1, flow_behavior_index=0.5)
    flow, texts = told(solve_non_newtonian_flow, mesh, viscosity_model=law, mass_density=0.0, prescribed_velocity=HELD)
    assert bool(texts) == reported and flow.pressure_error_estimate.shape == flow.pressure.shape


def test_the_nonlinear_estimate_holds_what_the_iteration_left(monkeypatch):
    """Pushed through a channel and stopped at the residual alone, the flow holds an error of its iteration, far above rounding. The estimate is
    compared with four more Newton steps; the last linear solve's own correction would give 1e-15."""
    import galerkin.navier_stokes as steady
    monkeypatch.setattr(_flow_residual, "VELOCITY", np.inf)            # stop at the residual alone, before the velocity converged
    mesh = bulk_with_channel(1e-3, 100.0)
    held = {"top": lambda x, y: np.stack([0*x, -4*x*(1 - x)], axis=-1), "wall": (0.0, 0.0)}
    problem, u, pressure, *_ = steady._solve(mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=held)
    estimate = problem.error()[1]
    for _ in range(4):
        C = problem.oseen(u)
        u, converged, *_ = problem.solve(problem.A + C + problem.newton_part(u), problem.load + C @ u)
    true = np.max(np.abs(pressure - converged))
    assert true >= 1e-8*np.max(np.abs(converged))
    assert 0.05 <= np.max(np.abs(estimate))/true <= 20


@pytest.mark.parametrize("h,reported", [(1e-2, False), (1e-5, True)])
def test_the_force_on_a_closed_body_is_not_reported(h, reported):
    """Axisymmetric: a block in a container that only a thin channel ties to the outlet. The level pushes on the
    container's walls and not on the closed block."""
    rs = np.concatenate([np.linspace(0, .5, 5), np.linspace(.5, 2, 9)[1:], np.linspace(2, 3, 5)[1:]])
    zs = np.concatenate([np.linspace(-2, -.5, 9), np.linspace(-.5, .5, 5)[1:], np.linspace(.5, 1.5, 5)[1:],
                         1.5 + h*np.linspace(0, 1, 5)[1:], np.linspace(1.5 + h, 2, 3)[1:]])

    def tag(r, z):
        if r == 0:
            return "axis"
        if r == rs[-1]:
            return "out"
        return "body" if r <= .5 and abs(z) <= .5 else "top" if z == zs[-1] else "wall"
    mesh = mesh_of(rs, zs, lambda r, z: 1.5 < z < 1.5 + h if r > 2 else r > .5 or abs(z) > .5, tag)
    held = {"top": lambda r, z: np.stack([r*(2 - r), 0*r], axis=-1), "wall": (0.0, 0.0), "body": (0.0, 0.0)}
    result, texts = told(solve_stokes, mesh, dynamic_viscosity=1.0, prescribed_velocity=held,
                         coordinate_system="axisymmetric")
    assert result.reaction_force["body"] == pytest.approx(-2.1411, abs=1e-3)
    assert len(texts) == int(reported)
    if reported:
        assert "reaction_force['wall']" in texts[0] and "reaction_force['top']" in texts[0]
        assert "reaction_force['body']" not in texts[0]


def test_units_that_differ_by_powers_of_two_give_the_same_bits():
    mesh = bulk_with_channel(1e-5)
    one, first = told(solve_stokes, mesh, dynamic_viscosity=1.0, prescribed_velocity=HELD)
    for mu in (2.0**-30, 2.0**30):
        other, texts = told(solve_stokes, mesh, dynamic_viscosity=mu, prescribed_velocity=HELD)
        assert np.array_equal(other.pressure_error_estimate, mu*one.pressure_error_estimate)
        assert len(texts) == len(first) == 1


@pytest.mark.parametrize("jacobian", ["exact", "reused"])                         # each has factors of its own
def test_two_phase_flow_gives_an_estimate_at_every_time(jacobian):
    sides = ("left", "right", "bottom", "top")
    flow, texts = told(solve_two_phase_flow, cases.box_mesh(1.0, 1.0, 24, 24), time=np.linspace(0, 0.02, 3),
                       initial_level_set=lambda x, y: np.hypot(x - .5, y - .5) - .25, mass_density=(1.0, 1000.0),
                       dynamic_viscosity=(1e-2, 10.0), surface_tension=1.0, gravitational_acceleration=(0.0, -1.0),
                       prescribed_velocity={side: (0.0, 0.0) for side in sides}, newton_jacobian=jacobian)
    assert flow.pressure_error_estimate.shape == flow.pressure.shape and not flow.pressure_error_estimate.flags.writeable
    assert np.max(np.abs(flow.pressure_error_estimate)) <= 1e-6*np.max(np.abs(flow.pressure)) and not texts


def test_the_3d_solves_estimate_it_and_the_iterative_one_does_not(monkeypatch):
    from galerkin.mesh3d import box_mesh
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    from galerkin.stokes3d import solve_stokes_3d
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    held = {"z0": (0.0, 0.0, 0.0), "z1": (1.0, 0.0, 0.0)}
    pull = {"x1": lambda x: np.stack([0*x[:, 0] + 1, 0*x[:, 0], 0*x[:, 0] + 1], axis=-1)}
    creeping, texts = told(solve_stokes_3d, mesh, dynamic_viscosity=1.0, prescribed_velocity=held, traction=pull)
    flow, more = told(solve_navier_stokes_3d, mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=held,
                      traction=pull)
    assert not texts and not more
    for result in (creeping, flow):
        assert result.pressure_error_estimate.shape == result.pressure.shape
        assert not result.pressure_error_estimate.flags.writeable
        assert np.max(np.abs(result.pressure_error_estimate)) <= 1e-9*np.max(np.abs(result.pressure))
    iterative = solve_stokes_3d(mesh, dynamic_viscosity=1.0, prescribed_velocity=held, traction=pull, solver="minres")
    assert iterative.pressure_error_estimate is None
    monkeypatch.setattr(_pressure_error, "LEVEL", 0.0)
    for function, density in ((solve_stokes_3d, {}), (solve_navier_stokes_3d, {"mass_density": 1.0})):
        _result, (text,) = told(function, mesh, dynamic_viscosity=1.0, prescribed_velocity=held, traction=pull, **density)
        assert text.startswith(function.__name__ + ": the computed pressure is uncertain")


def renumbered(mesh, rng):
    """The same mesh with its nodes, its triangles and the first vertex of each in another order."""
    n = len(mesh.nodes)
    order, new = rng.permutation(n), np.empty(n, dtype=int)
    new[order] = np.arange(n)
    shift = rng.integers(3, size=len(mesh.triangles))
    triangles = new[np.asarray(mesh.triangles)][rng.permutation(len(mesh.triangles))]
    triangles = np.stack([triangles[np.arange(len(triangles)), (shift + k) % 3] for k in range(3)], axis=1)
    edges = {tag: new[np.asarray(e)] for tag, e in mesh.boundary_edges.items()}
    return Mesh(mesh.nodes[order], triangles, {tag: np.unique(e) for tag, e in edges.items()}, edges)


@pytest.mark.skipif(not EXTENDED, reason="needs 80-bit long doubles for the reference")
def test_the_order_of_the_nodes_does_not_hide_the_error(monkeypatch):
    """One residual is small by chance in the sensitive direction now and then (3.5 % of a review's orders of one mesh);
    the three random roundings beside it are not all small at once."""
    rng, mesh, errors = np.random.default_rng(7), bulk_with_channel(1e-5, 3.0), []
    for _ in range(12):
        rows = judged(monkeypatch, solve_stokes, renumbered(mesh, rng), dynamic_viscosity=1.0, prescribed_velocity=HELD)
        check(rows)
        errors.append(rows[0][1])
        assert rows[0][3]
    assert max(errors) > 1e-3


def test_the_same_input_gives_the_same_estimate_and_words():
    mesh = bulk_with_channel(1e-5)
    (one, first), (two, second) = (told(solve_stokes, mesh, dynamic_viscosity=1.0, prescribed_velocity=HELD) for _ in "ab")
    assert np.array_equal(one.pressure_error_estimate, two.pressure_error_estimate) and first == second != []


@pytest.mark.parametrize("solver", ["stokes", "navier_stokes", "non_newtonian"])
def test_the_warning_points_at_the_line_that_called(solver):
    mesh = bulk_with_channel(1e-5)
    law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.1, time_constant=0.1, flow_behavior_index=0.5)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        exec(compile({"stokes": "solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=HELD)",
                      "navier_stokes": "solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0, "
                                       "prescribed_velocity=HELD)",
                      "non_newtonian": "solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=0.0, "
                                       "prescribed_velocity=HELD)"}[solver], "the-calling-line", "exec"),
             {**globals(), "mesh": mesh, "law": law})
    assert [w.filename for w in caught] == ["the-calling-line"]
