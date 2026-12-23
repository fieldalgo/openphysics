# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_transient_fsi_2d: refusals and determinism (checks registered 2026-12-22, stage 3).

- N: input refusals naming the argument, among them an incompressible fluid enclosed by prescribed velocities and the
  deforming solid (no solution for a moving interface: refused by name, not hidden by the pressure gauge); two runs of
  5 steps on the plate cavity of fsi_transient_cases are bit-identical, and IQN-ILS and Aitken reach the same state to
  the coupling tolerance.
- The coupling's interface force equals the transient flow's wall_force_per_depth on the interface to 1e-11
  (added 2026-12-22, once that field was in the base).
"""
import hashlib

import numpy as np
import pytest

import fsi_transient_cases as c
from galerkin.fsi import FsiConvergenceError, solve_transient_fsi_2d

WALL = {"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}


@pytest.fixture(scope="module")
def cavity():
    mesh = c.plate_cavity()
    _solid, u0, _q = c.plate_start(mesh)
    return mesh, u0


def _base(cavity, **change):
    mesh, u0 = cavity
    kw = dict(mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, prescribed_velocity=WALL, youngs_modulus=c.E_S,
              poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S, prescribed_displacement={"clamp": (0.0, 0.0)},
              time=np.arange(6) * 0.01, initial_displacement=u0)
    kw.update(change)
    return mesh, kw


def test_n_an_enclosed_fluid_is_refused(cavity):
    mesh, kw = _base(cavity, prescribed_velocity=dict(WALL, open=(0.0, 0.0)))
    with pytest.raises(ValueError, match="is enclosed"):
        solve_transient_fsi_2d(mesh, **kw)


@pytest.mark.parametrize("change, error, words", [
    ({"coupling": "newton"}, ValueError, 'coupling must be "iqn-ils" or "aitken"'),
    ({"iteration_limit": 0}, ValueError, "iteration_limit must be an integer >= 1"),
    ({"reuse_steps": -1}, ValueError, "reuse_steps must be an integer >= 0"),
    ({"relative_tolerance": 0.0}, ValueError, "relative_tolerance must be finite and > 0"),
    ({"solid_mass_density": -1.0}, ValueError, "solid_mass_density must be finite and > 0"),
    ({"time": np.array([0.0, 0.01, 0.03])}, ValueError, "uniformly spaced"),
    ({"mesh_stiffness": "soft"}, ValueError, 'mesh_stiffness must be "area" or "uniform"'),
    ({"prescribed_velocity": "walls"}, TypeError, "prescribed_velocity"),
    ({"iteration_limit": "50"}, TypeError, "iteration_limit"),
    ({"initial_velocity": np.zeros((3, 2))}, ValueError, "initial_velocity must be a finite"),
])
def test_n_refusals(cavity, change, error, words):
    mesh, kw = _base(cavity, **change)
    with pytest.raises(error) as err:
        solve_transient_fsi_2d(mesh, **kw)
    assert words in str(err.value)


def test_n_a_too_small_iteration_limit_names_the_step(cavity):
    mesh, kw = _base(cavity, iteration_limit=1, relative_tolerance=1e-12)
    with pytest.raises(FsiConvergenceError, match="time step 1"):
        solve_transient_fsi_2d(mesh, **kw)


def _digest(r):
    arrays = [r.flow.velocity, r.flow.pressure, r.flow.node_coordinates, r.solid.displacement, r.solid.velocity]
    return hashlib.sha256(b"".join(np.ascontiguousarray(a).tobytes() for a in arrays)).hexdigest()


def test_n_runs_are_bit_identical_and_the_couplings_agree(cavity):
    mesh, kw = _base(cavity)
    first, second = solve_transient_fsi_2d(mesh, **kw), solve_transient_fsi_2d(mesh, **kw)
    assert _digest(first) == _digest(second)
    aitken = solve_transient_fsi_2d(mesh, **dict(kw, coupling="aitken"))
    tip = lambda r: r.solid.evaluate([(0.4, 0.5)])[-1, 0]                     # noqa: E731
    assert np.allclose(tip(aitken), tip(first), rtol=1e-5, atol=1e-9)
    assert len(first.coupling_iterations) == 5 and max(first.coupling_iterations) <= 100


@pytest.fixture(scope="module")
def coupled_and_alone(cavity):
    """The plate cavity coupled for 5 steps with the coupling's interface force of every step's converged iterate
    captured (galerkin.fsi._interface_force, at the solid's P2 rows), and the fluid alone
    (galerkin.transient_navier_stokes) on the coupled run's mesh motion with the coupled run's interface velocity.
    The fluid-alone run also tags "iface_mid", the interface edges that do not touch an end of the interface (where it
    meets the cavity's left wall), so that its wall force can be read there."""
    from scipy.spatial import cKDTree

    import galerkin.fsi as fsi
    from galerkin.mesh import Mesh
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes

    mesh, kw = _base(cavity)
    loads, plain_force, plain_step = [], fsi._interface_force, fsi._Coupling.step

    def capture(*a, **k):
        capture.last = plain_force(*a, **k)
        return capture.last

    def step(self, k):
        plain_step(self, k)
        loads.append(np.array(capture.last))          # the last force of a step is that of its converged iterate
    patch = pytest.MonkeyPatch()
    patch.setattr(fsi, "_interface_force", capture)
    patch.setattr(fsi._Coupling, "step", step)
    try:
        r = solve_transient_fsi_2d(mesh, **kw)
    finally:
        patch.undo()
    fluid, time = r.flow.mesh, np.asarray(r.time)
    X, xs, ws, e = (np.asarray(fluid.nodes), np.asarray(r.flow.node_coordinates), np.asarray(r.flow.mesh_velocity),
                    np.asarray(r.flow.edges))
    tables = [(cKDTree(np.concatenate([xs[k], 0.5 * (xs[k][e[:, 0]] + xs[k][e[:, 1]])])),
               np.concatenate([ws[k], 0.5 * (ws[k][e[:, 0]] + ws[k][e[:, 1]])])) for k in range(len(time))]

    def interface(x, y, t):
        tree, values = tables[int(round((t - time[0]) / (time[1] - time[0])))]
        dist, idx = tree.query(np.stack([np.ravel(x), np.ravel(y)], axis=-1))
        assert np.max(dist) <= 1e-12
        return values[idx].reshape(np.shape(x) + (2,))
    wet = np.sort(np.asarray(fluid.boundary_edges["interface"]), axis=1)
    others = np.unique(np.concatenate([np.asarray(v).ravel() for t, v in fluid.boundary_edges.items()
                                       if t != "interface"]))
    ends = np.intersect1d(np.unique(wet), others)                    # the interface nodes on the left wall
    at_end = np.isin(wet, ends).any(axis=1)
    edges = dict(fluid.boundary_edges, iface_mid=wet[~at_end])
    split = Mesh(X, fluid.triangles, {k: np.unique(v) for k, v in edges.items()}, edges)
    alone = solve_transient_navier_stokes(split, mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, time=time,
                                          initial_velocity=np.zeros((len(X) + len(e), 2)),
                                          prescribed_velocity=dict(WALL, interface=interface, iface_mid=interface),
                                          mesh_displacement=xs - X[None])
    return {"r": r, "loads": np.array(loads), "alone": alone, "ends": ends, "wet": wet, "at_end": at_end,
            "fluid": fluid, "edges": e}


def _solid_rows(r, fluid_points):
    """The solid's P2 rows at the given points (vertices or edge midpoints of the reference mesh)."""
    from scipy.spatial import cKDTree

    import galerkin._p2_geometry as p2
    solid = r.solid.mesh
    xs = np.asarray(solid.nodes)
    space = p2.space(solid)
    pts = np.concatenate([xs, 0.5 * (xs[space.edges[:, 0]] + xs[space.edges[:, 1]])])
    dist, rows = cKDTree(pts).query(np.asarray(fluid_points))
    assert np.max(dist) <= 1e-12
    return rows


def test_the_interface_force_equals_the_transient_flow_wall_force(coupled_and_alone):
    """Away from the interface's ends the coupling's force on the interface (its own residual with inertia,
    galerkin.fsi._interface_force) equals wall_force_per_depth of galerkin.transient_navier_stokes, an independent
    computation of the same force: the fluid alone on the coupled run's mesh motion with the coupled run's interface
    velocity, 5 steps of the plate cavity. Both are summed over the degrees of freedom of the interface edges that do
    not touch the left wall (the nodes the coupling's load leaves as the residual). They agree to 1e-11 of the force:
    the two fluid solves themselves differ by about 3e-13 of the velocity, since the standalone solve takes the
    interface value from the scheme's BDF2 formula and the coupling from its difference form, equal up to rounding.
    (At the two end nodes the coupling leaves the wall's share out; the next test checks them.)"""
    d = coupled_and_alone
    X, e = np.asarray(d["fluid"].nodes), d["edges"]
    mid = d["wet"][~d["at_end"]]
    own = {tuple(x): k for k, x in enumerate(np.sort(e, axis=1).tolist())}
    dofs_x = np.concatenate([X[np.unique(mid)], [0.5 * (X[a] + X[b]) for a, b in mid.tolist()]])
    rows = _solid_rows(d["r"], dofs_x)
    assert len(rows) == len(np.unique(mid)) + len(mid) and len(own)
    wall = np.asarray(d["alone"].wall_force_per_depth["iface_mid"])
    coupled = d["loads"][:, rows].sum(axis=1)
    assert coupled.shape == wall.shape == (5, 2)
    assert np.max(np.abs(coupled - wall)) <= 1e-11 * np.max(np.abs(wall)), np.max(np.abs(coupled - wall))


def test_n_a_solid_sliding_along_a_wall_is_refused_with_step_cause_and_remedy():
    """The block of the added-mass channel moved along the channel walls by its clamp: the interface's corner nodes
    slide along the no-slip walls. An earlier version stopped with the flow solver's bare "two different values"."""
    m = c.block_channel(1)

    def slide(x, y, t):
        return np.stack(np.broadcast_arrays(0.02 * t + 0 * x, 0 * x), -1)
    with pytest.raises(ValueError) as err:
        solve_transient_fsi_2d(m, mass_density=1.0, dynamic_viscosity=c.MU_M, prescribed_velocity={"wall": (0.0, 0.0)},
                               youngs_modulus=c.E_B, poisson_ratio=c.NU_B, solid_mass_density=c.RHO_B,
                               prescribed_displacement={"clamp": slide}, time=np.arange(3) * 0.5)
    text = str(err.value)
    assert "time step 1" in text and "slides along" in text and "['wall']" in text and "prescribed_displacement" in text


def _traction_at(result, k, wet, node):
    """minus int sigma_h n phi_node ds over the interface edges at ``node`` at time[k] of a transient flow result: the
    force of the fluid on the solid there by the integral of the discrete traction (n out of the fluid, sigma_h of the
    triangle that owns the edge, P2 velocity and P1 pressure, five-point Gauss)."""
    import galerkin._p2_geometry as p2
    mesh = result.mesh
    tri = np.asarray(mesh.triangles)
    x = np.asarray(result.node_coordinates[k])
    U = np.asarray(result.velocity[k])
    p = np.asarray(result.pressure[k - 1])
    n = len(x)
    own = {tuple(e): n + j for j, e in enumerate(np.sort(np.asarray(result.edges), axis=1).tolist())}
    g, gw = np.polynomial.legendre.leggauss(5)
    s, w = 0.5 * (g + 1), 0.5 * gw
    out = np.zeros(2)
    for a, b in wet[np.isin(wet, [node]).any(axis=1)].tolist():
        t = int(np.flatnonzero(np.isin(tri, [a, b]).sum(axis=1) == 2)[0])
        v = tri[t]
        cells = np.concatenate([v, [own[tuple(sorted((int(v[i]), int(v[j]))))] for i, j in p2.LOCAL_EDGES]])
        P = x[v]
        d1, d2 = P[1] - P[0], P[2] - P[0]
        J = np.array([[d1[0], d2[0]], [d1[1], d2[1]]])
        grad = np.linalg.solve(J.T, np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])).T   # (3, 2) d lambda / dx
        ia, ib = int(np.flatnonzero(v == a)[0]), int(np.flatnonzero(v == b)[0])
        tangent = x[b] - x[a]
        length = float(np.hypot(*tangent))
        normal = np.array([tangent[1], -tangent[0]]) / length
        if (x[v[3 - ia - ib]] - x[a]) @ normal > 0:
            normal = -normal
        for sq, wq in zip(s, w):
            bary = np.zeros((1, 3))
            bary[0, ia], bary[0, ib] = 1 - sq, sq
            N = p2.basis(bary)[0]
            G = p2.basis_gradients(grad[None], bary)[0, 0]                          # (6, 2)
            gu = np.einsum("id,ic->cd", G, U[cells])
            sigma = c.MU_F * (gu + gu.T) - float(bary[0] @ p[v]) * np.eye(2)
            phi = N[np.flatnonzero(cells == node)[0]]
            out -= wq * length * phi * (sigma @ normal)
    return out


def test_the_interface_force_at_its_ends_is_the_interface_traction_alone(coupled_and_alone, record_property):
    """At the two interface nodes on the cavity's left wall the coupling's force is the residual less the wall's
    share, which is the interface's own share: it equals minus the integral of the discrete traction over the
    interface edges at that node, computed here from the fluid-alone result, up to the residual's volume terms of the
    cells there (inertia, convection, div sigma_h), so not exactly: 0.39 % of the largest end-node force on this mesh,
    0.50 % and 0.45 % with the cells halved once and twice (the difference falls with the mesh as the end-node force
    does, about as h, next to the singular corner where the plate meets the wall). Bound: 1 % of that force. The
    residual alone (the earlier definition) also holds the left wall's reaction there: 51 % off."""
    d = coupled_and_alone
    X, alone = np.asarray(d["fluid"].nodes), d["alone"]
    rows = _solid_rows(d["r"], X[d["ends"]])
    worst, scale = 0.0, 0.0
    for k in range(1, 6):
        for node, row in zip(d["ends"].tolist(), rows.tolist()):
            ref = _traction_at(alone, k, d["wet"], node)
            worst = max(worst, float(np.max(np.abs(d["loads"][k - 1, row] - ref))))
            scale = max(scale, float(np.max(np.abs(ref))))
    record_property("relative_error", worst / scale)
    assert worst <= 1e-2 * scale, worst / scale
