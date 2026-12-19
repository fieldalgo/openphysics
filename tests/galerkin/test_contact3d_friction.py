# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact3d.solve_frictional_contact_3d: Coulomb friction on 3D mortar contact, exact checks.

The cases are those of the pre-registered validation (docs/packages/galerkin/contact3d.md, "Coulomb friction"):
a block pressed onto a rigid plane and sheared by its top face, whose state is uniform and exact (P1 holds the
linear field; standard P1 multipliers hold a constant pressure and traction on a fully covered surface). The exact
state follows the incremental return map q_trial = G (D_t - s_prev) / H: stick while |q_trial| < mu p, else slip
s = D_t - (mu p H / G) q_trial / |q_trial|. Tolerance 1e-9 relative.

- B1: one shear step at 0.99 and 1.01 of the threshold |D_t|* = mu (lambda + 2G) D_n / G (Q = mu N).
- B2: a load path (press, stick, slip, oblique slip, unload) ending in stick with residual slip and traction.
- B3: B2 driven by translating the rigid plane instead of the top face.
- B4: two nonmatching elastic boxes, two materials, the same kind of path, also rotated.
- B5: mu = 0 gives the frictionless solution.
Plus Coulomb admissibility and dissipation on a rigid spherical cap sheared along a path, the AMG path, the
refusals and the convergence error. The Cattaneo-Mindlin convergence study is in the documentation.
"""
import numpy as np
import pytest

from galerkin.contact3d import (ContactConvergenceError, ContactLoadStep3D, ContactPair3D, ElasticBody3D,
                                FrictionalContact3DResult, RigidSurface3D, solve_frictional_contact_3d,
                                solve_frictionless_contact_3d)
from galerkin.mesh3d import Mesh3D, box_mesh

E, NU, MU, DN = 1e9, 0.3, 0.3, 5e-5
H = 0.5


def moduli(e, nu):
    g = e / (2 * (1 + nu))
    lam = e * nu / ((1 + nu) * (1 - 2 * nu))
    return g, lam


G, LAM = moduli(E, NU)
THRESHOLD = MU * (LAM + 2 * G) * DN / G          # 5.25e-5 m: the top displacement at which Q = mu N


def rotation(degrees):
    a, b, c = np.radians(degrees)
    rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    ry = np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])
    rx = np.array([[1, 0, 0], [0, np.cos(c), -np.sin(c)], [0, np.sin(c), np.cos(c)]])
    return rz @ ry @ rx


def box(lo, size, cells, q=None):
    m = box_mesh(*size, *cells)
    nodes = m.nodes + np.asarray(lo, float)
    return Mesh3D(nodes if q is None else nodes @ q.T, m.tets, tagged_faces=m.tagged_faces)


def held(mesh, tag, values):
    return {(int(i), c): float(values[i, c]) for i in np.unique(mesh.tagged_faces[tag]) for c in range(3)}


def return_map(path, compliance, pressure):
    """Exact interface slip s (2,), shear traction tau (2,) and state per step of a uniform state."""
    s = np.zeros(2)
    out = []
    for d in path:
        trial = (np.asarray(d, float) - s) / compliance
        size = np.linalg.norm(trial)
        if size < MU * pressure:
            out.append((s.copy(), trial, 1))
        else:
            tau = MU * pressure * trial / size
            s = np.asarray(d, float) - compliance * tau
            out.append((s.copy(), tau, 2))
    return out


def side_tractions(sxx, tau, q):
    """Constant lateral tractions of a uniform state with sigma_xx = sigma_yy = sxx and shear tau (rotated by q)."""
    rot = (lambda v: v) if q is None else (lambda v: q @ v)
    return {"x0": rot(-np.array([sxx, 0, tau[0]])), "x1": rot(np.array([sxx, 0, tau[0]])),
            "y0": rot(-np.array([0, sxx, tau[1]])), "y1": rot(np.array([0, sxx, tau[1]]))}


def block_path(path, *, move_plane=False, mu=MU, linear_solver="direct"):
    """The block on a rigid plane along a path of top tangential displacements; returns result and exact states."""
    mesh = box((0, 0, 0), (1, 1, H), (6, 5, 3))
    pressure = (LAM + 2 * G) * DN / H
    states = return_map(path, H / G, pressure)
    steps, exact = [], []
    for d, (s, tau, code) in zip(path, states):
        d = np.asarray(d, float)
        z = mesh.nodes[:, 2:3]
        u = np.column_stack([s + (d - s) * z / H, -DN * z / H])
        shift = np.zeros(3)
        if move_plane:
            shift = np.array([-d[0], -d[1], 0.0])
            u = u + shift
        body = ElasticBody3D(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=held(mesh, "z1", u),
                             traction=side_tractions(-LAM * DN / H, tau, None))
        plane = RigidSurface3D([[-.5, -.5, 0], [1.5, -.5, 0], [1.5, 1.5, 0], [-.5, 1.5, 0]], [[0, 1, 2], [0, 2, 3]],
                               prescribed_displacement=shift)
        steps.append(ContactLoadStep3D([body], [ContactPair3D((0, "z0"), plane)]))
        exact.append(dict(u=[u], pressure=pressure, traction=-np.append(tau, 0.0), slip=np.append(s, 0.0), code=code,
                          shear=tau))
    return solve_frictional_contact_3d(steps, friction_coefficient=mu, linear_solver=linear_solver), exact


def check_exact(result, exact, q=None):
    assert isinstance(result, FrictionalContact3DResult)
    rot = np.eye(3) if q is None else q
    for step, ex in zip(result.steps, exact):
        scale = max(np.abs(e).max() for e in ex["u"])
        for u, e in zip(step.displacement, ex["u"]):
            assert np.abs(u - e).max() <= 1e-9 * scale
        c = step.contact[0]
        assert np.abs(c.contact_pressure - ex["pressure"]).max() <= 1e-9 * ex["pressure"]
        assert np.abs(c.tangential_traction - rot @ ex["traction"]).max() <= 1e-9 * ex["pressure"]
        assert np.abs(c.slip - rot @ ex["slip"]).max() <= 1e-9 * scale
        assert np.all(c.state == ex["code"])
        check_admissible(step, MU)


def check_admissible(step, mu):
    """Coulomb admissibility, dissipation, stick and equilibrium (registered criterion C)."""
    umax = max(np.abs(u).max() for u in step.displacement)
    for c in step.contact:
        lam_t = np.linalg.norm(c.tangential_traction, axis=1)
        assert np.all(c.contact_pressure >= 0) and np.all(c.contact_pressure[c.state == 0] == 0)
        assert np.all(lam_t <= mu * c.contact_pressure * (1 + 1e-9) + 1e-300)
        slip = c.state == 2
        np.testing.assert_allclose(lam_t[slip], mu * c.contact_pressure[slip], rtol=1e-9)
        work = np.sum(c.tangential_traction * c.weighted_slip_increment, axis=1)
        assert np.all(work <= 1e-12 * max(c.contact_pressure.max(initial=0), 1) * umax * c.weighted_gap.size)
        stick = c.state == 1
        assert np.abs(c.slip_increment[stick]).max(initial=0) <= 1e-9 * umax
        assert np.abs(np.sum(c.tangential_traction * c.normal, axis=1)).max(initial=0) <= 1e-12 * max(lam_t.max(initial=0), 1)
    for f in zip(step.applied_force, step.reaction_force, step.contact_force):
        total = sum(v.sum(axis=0) for v in f)
        assert np.abs(total).max() <= 1e-9 * max(np.abs(v).sum() for v in f)


@pytest.mark.parametrize("factor,code", [(0.99, 1), (1.01, 2)])
def test_slip_begins_at_q_equal_mu_n(factor, code):
    result, exact = block_path([(0, 0), (factor * THRESHOLD, 0)])
    check_exact(result, exact)
    last = result.steps[-1]
    force = last.contact[0].contact_force
    ratio = abs(force[0]) / (MU * abs(force[2]))
    assert ratio == pytest.approx(min(factor, 1.0), rel=1e-9)
    if code == 2:
        assert last.contact[0].slip[:, 0] == pytest.approx(np.full(len(last.contact[0].nodes), 0.01 * THRESHOLD),
                                                           rel=1e-9)
    else:
        assert np.abs(last.contact[0].slip).max() <= 1e-9 * np.abs(last.displacement[0]).max()


PATH = [(0, 0), (0.9 * THRESHOLD, 0), (1.5 * THRESHOLD, 0), (1.5 * THRESHOLD, THRESHOLD), (0, 0)]


def test_load_path_ends_in_residual_stick():
    result, exact = block_path(PATH)
    assert [e["code"] for e in exact] == [1, 1, 2, 2, 1]
    check_exact(result, exact)
    last = result.steps[-1].contact[0]
    residual = np.array([1.5 - 1 / np.sqrt(2), 1 - 1 / np.sqrt(2), 0]) * THRESHOLD
    assert np.abs(last.slip - residual).max() <= 1e-9 * THRESHOLD
    np.testing.assert_allclose(last.tangential_traction, np.tile(G * residual / H, (len(last.nodes), 1)),
                               rtol=0, atol=1e-9 * G * THRESHOLD / H)
    oblique = result.steps[3].contact[0].slip_increment
    np.testing.assert_allclose(oblique[:, :2] / np.linalg.norm(oblique[:, :2], axis=1)[:, None],
                               np.tile([1, 1], (len(oblique), 1)) / np.sqrt(2), atol=1e-9)


def test_load_path_amg_agrees_with_the_direct_solve():
    pytest.importorskip("pyamg")
    direct, exact = block_path(PATH)
    amg, _ = block_path(PATH, linear_solver="amg")
    check_exact(amg, exact)
    for a, d in zip(amg.steps, direct.steps):
        assert a.contact[0].state.tolist() == d.contact[0].state.tolist()
        assert np.abs(a.displacement[0] - d.displacement[0]).max() <= 1e-7 * np.abs(d.displacement[0]).max()


def test_rigid_translation_enters_the_slip():
    moved, exact = block_path(PATH, move_plane=True)
    check_exact(moved, exact)
    still, _ = block_path(PATH)
    for a, b in zip(moved.steps, still.steps):
        assert np.abs(a.contact[0].slip - b.contact[0].slip).max() <= 1e-9 * THRESHOLD
        assert a.contact[0].state.tolist() == b.contact[0].state.tolist()


@pytest.mark.parametrize("rotated", [False, True])
def test_two_elastic_boxes_slide_exactly(rotated):
    q = rotation((30, 20, 40)) if rotated else None
    (e1, n1), (e2, n2) = (1e9, 0.3), (3e9, 0.2)
    g1, l1 = moduli(e1, n1)
    g2, l2 = moduli(e2, n2)
    h1 = h2 = 0.5
    pressure = 1e5
    compliance = h1 / g1 + h2 / g2
    dn = pressure * (h1 / (l1 + 2 * g1) + h2 / (l2 + 2 * g2))
    thr = MU * pressure * compliance
    path = [(0, 0), (0.8 * thr, 0), (1.4 * thr, 0), (1.4 * thr, 1.2 * thr), (0, 0)]
    states = return_map(path, compliance, pressure)
    assert [s[2] for s in states] == [1, 1, 2, 2, 1]
    lo = box((0, 0, 0), (1, 1, h1), (6, 5, 3), q)
    up = box((0, 0, h1), (1, 1, h2), (4, 7, 2), q)
    rot = np.eye(3) if q is None else q
    ref_lo, ref_up = lo.nodes @ rot, up.nodes @ rot              # reference coordinates before rotation
    steps, exact = [], []
    for d, (s, tau, code) in zip(path, states):
        z = ref_lo[:, 2:3]
        u_lo = np.column_stack([tau * z / g1, -pressure * z / (l1 + 2 * g1)])
        z = ref_up[:, 2:3]
        u_up = np.column_stack([tau * h1 / g1 + s + tau * (z - h1) / g2,
                                -pressure * h1 / (l1 + 2 * g1) - pressure * (z - h1) / (l2 + 2 * g2)])
        u_lo, u_up = u_lo @ rot.T, u_up @ rot.T
        bodies = [ElasticBody3D(lo, youngs_modulus=e1, poisson_ratio=n1, prescribed_displacement=held(lo, "z0", u_lo),
                                traction=side_tractions(-l1 * pressure / (l1 + 2 * g1), tau, q)),
                  ElasticBody3D(up, youngs_modulus=e2, poisson_ratio=n2, prescribed_displacement=held(up, "z1", u_up),
                                traction=side_tractions(-l2 * pressure / (l2 + 2 * g2), tau, q))]
        steps.append(ContactLoadStep3D(bodies, [ContactPair3D((0, "z1"), (1, "z0"))]))
        exact.append(dict(u=[u_lo, u_up], pressure=pressure, traction=np.append(tau, 0.0), slip=-np.append(s, 0.0),
                          code=code))
    assert dn > 0
    check_exact(solve_frictional_contact_3d(steps, friction_coefficient=MU), exact, q)


def cap_bodies(depth, shift=(0.0, 0.0)):
    """A block pressed by a rigid spherical cap that may translate sideways (as test_contact3d.rigid_sphere)."""
    mesh = box((-.25, -.25, -.25), (.5, .5, .25), (8, 8, 4))
    fixed = {(int(i), c): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for c in range(3)}
    g = np.linspace(-.35, .35, 21)
    X, Y = np.meshgrid(g, g, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel()])
    nodes = np.column_stack([pts, 2.0 - np.sqrt(4.0 - (pts ** 2).sum(axis=1))])
    k = lambda i, j: i * len(g) + j  # noqa: E731
    i, j = (v.ravel() for v in np.meshgrid(np.arange(len(g) - 1), np.arange(len(g) - 1), indexing="ij"))
    tris = np.concatenate([np.stack([k(i, j), k(i + 1, j + 1), k(i, j + 1)], 1),
                           np.stack([k(i, j), k(i + 1, j), k(i + 1, j + 1)], 1)])
    up = np.cross(nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]])[:, 2] > 0
    tris[up] = tris[up][:, [0, 2, 1]]
    body = ElasticBody3D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
    cap = RigidSurface3D(nodes, tris, prescribed_displacement=(shift[0], shift[1], -depth))
    return [body], [ContactPair3D((0, "z1"), cap)]


def test_zero_friction_gives_the_frictionless_solution():
    bodies, pairs = cap_bodies(4e-3)
    frictionless = solve_frictionless_contact_3d(bodies, pairs)
    result = solve_frictional_contact_3d([ContactLoadStep3D(bodies, pairs)], friction_coefficient=0.0)
    step = result.steps[0]
    scale = np.abs(frictionless.displacement[0]).max()
    assert np.abs(step.displacement[0] - frictionless.displacement[0]).max() <= 1e-12 * scale
    lam = frictionless.contact[0].contact_pressure
    assert np.abs(step.contact[0].contact_pressure - lam).max() <= 1e-12 * lam.max()
    assert np.all(step.contact[0].tangential_traction == 0)


def cap_path(linear_solver="direct"):
    path = [(0, 0), (1e-4, 0), (4e-4, 2e-4), (2e-4, 4e-4), (0, 0)]
    steps = [ContactLoadStep3D(*cap_bodies(4e-3, d)) for d in path]
    return solve_frictional_contact_3d(steps, friction_coefficient=0.2, linear_solver=linear_solver)


def test_sheared_cap_is_admissible_and_partially_slips():
    result = cap_path()
    for step in result.steps:
        check_admissible(step, 0.2)
        assert step.iterations <= 50
    states = [set(s.contact[0].state.tolist()) for s in result.steps]
    assert all({1, 2} <= states[k] for k in (1, 2, 3))      # partial slip; an indenter alone slips radially
    assert result.friction_coefficient == (0.2,)
    c = result.steps[2].contact[0]
    assert c.units["tangential_traction"] == "Pa" and c.units["stick_area"] == "m^2"
    assert 0 < c.stick_area < c.contact_area


def test_amg_path_agrees_with_the_direct_solve():
    pytest.importorskip("pyamg")
    direct, amg = cap_path(), cap_path("amg")
    assert amg.linear_solver == "amg"
    for a, d in zip(amg.steps, direct.steps):
        assert a.contact[0].state.tolist() == d.contact[0].state.tolist()
        scale = np.abs(d.displacement[0]).max()
        assert np.abs(a.displacement[0] - d.displacement[0]).max() <= 1e-7 * scale
        lam = d.contact[0].contact_pressure.max()
        assert np.abs(a.contact[0].contact_pressure - d.contact[0].contact_pressure).max() <= 1e-7 * lam
        assert np.abs(a.contact[0].tangential_traction - d.contact[0].tangential_traction).max() <= 1e-7 * lam


def test_refusals():
    bodies, pairs = cap_bodies(4e-3)
    step = ContactLoadStep3D(bodies, pairs)
    with pytest.raises(ValueError, match="friction_coefficient"):
        solve_frictional_contact_3d([step], friction_coefficient=-0.1)
    with pytest.raises(ValueError, match="friction_coefficient"):
        solve_frictional_contact_3d([step], friction_coefficient=[0.1, 0.2])
    with pytest.raises(TypeError):
        solve_frictional_contact_3d([step], friction_coefficient="0.3")
    with pytest.raises(ValueError, match="at least one"):
        solve_frictional_contact_3d([], friction_coefficient=0.3)
    with pytest.raises(ValueError, match="ContactLoadStep3D"):
        solve_frictional_contact_3d([bodies], friction_coefficient=0.3)
    with pytest.raises(ValueError, match="linear_solver"):
        solve_frictional_contact_3d([step], friction_coefficient=0.3, linear_solver="cg")
    other = ElasticBody3D(bodies[0].mesh, youngs_modulus=2e9, poisson_ratio=.3,
                          prescribed_displacement=bodies[0].prescribed_displacement)
    with pytest.raises(ValueError, match="materials"):
        solve_frictional_contact_3d([step, ContactLoadStep3D([other], pairs)], friction_coefficient=0.3)
    moved = RigidSurface3D(pairs[0].master.nodes + [0, 0, 1e-3], pairs[0].master.triangles)
    with pytest.raises(ValueError, match="structure"):
        solve_frictional_contact_3d([step, ContactLoadStep3D(bodies, [ContactPair3D((0, "z1"), moved)])],
                                    friction_coefficient=0.3)


def test_convergence_error_carries_the_history(monkeypatch):
    from galerkin import contact3d
    monkeypatch.setattr(contact3d, "MAX_ITERATIONS", 1)
    with pytest.raises(ContactConvergenceError) as info:
        cap_path()
    assert len(info.value.active_set_history) >= 1
    assert len(info.value.active_set_history[0][0]) == 3
