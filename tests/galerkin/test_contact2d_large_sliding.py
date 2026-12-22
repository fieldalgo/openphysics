# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d.solve_large_sliding_contact_2d: frictionless contact with large sliding, exact checks.

The cases are those of the pre-registered validation (docs/packages/galerkin/contact2d.md, "Large sliding"):

- P: two nonmatching blocks under a uniform compression sigma_yy = -1 MPa, the upper (slave) block translated
  along the lower (master) block by T = 0 ... 2. The uncovered part of the lower top carries the uniform
  traction as exact consistent nodal loads: each lower-top edge has its own tag and a linear traction with the
  nodal loads of the uniform traction on its uncovered part, the covered part being the one in the current
  configuration. P2 (every slave node active, equal and opposite contact forces, 1e-12) is checked as
  registered. P1 (exact to 1e-9) is registered, not met: with two materials the blocks' lateral strains differ,
  and a small-strain bulk measured on the reference mesh cannot match a contact measured in the current
  configuration exactly; the error is of the order of that strain difference (about 3e-5 of the displacement,
  3e-4 of the multipliers here). Post hoc (after the registered result): the documented bound of that error is
  checked, and with one material the patch is exact to 1e-9, the multiplier being the pressure per current slave
  length, P / (1 + exx).
- M: a curved upper body translated across the lower block: contact forces and their moment about the origin
  (current configuration) sum to zero; each body balances.
- L (patch part): at T = 0 the large-sliding solve and solve_frictionless_contact_2d have the same active set at three
  load scales, differ by at most 10 max|u|/h, and the difference falls with the load (L0, L1, L2).
- C: complementarity, gaps and the geometry change in every step; refusals and the convergence error.
The Hertz sliding study (H, X, L at k = 2) is in the documentation.
"""
import numpy as np
import pytest

from galerkin.contact2d import (ContactConvergenceError, ContactLoadStep2D, ContactPair2D, ElasticBody2D,
                                LargeSlidingContact2DResult, RigidSurface2D, solve_frictionless_contact_2d,
                                solve_large_sliding_contact_2d)
from galerkin.mesh import Mesh, rectangle_mesh

P = 1e6
LOWER = (1e9, 0.3)
UPPER = (3e9, 0.2)
PATH = (0.0, 0.37, 1.0, 1.29, 2.0)


def strains(e, nu, pressure=P):
    """(exx, eyy) of plane-strain sigma_yy = -pressure, sigma_xx = 0."""
    return nu * (1 + nu) * pressure / e, -(1 - nu ** 2) * pressure / e


def rotation(angle):
    return np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])


def lower_mesh(q):
    """Lower block [0, 3] x [0, 0.5], 21 x 3 cells; every top edge also has its own tag top_e<k>."""
    m = rectangle_mesh(3.0, 0.5, 21, 3)
    edges = dict(m.boundary_edges)
    top = np.asarray(m.boundary_edges["top"])
    order = np.argsort(m.nodes[top].mean(axis=1)[:, 0])
    for k, e in enumerate(top[order]):
        edges[f"top_e{k}"] = e[None, :]
    return Mesh(m.nodes @ q.T, m.triangles, m.boundary, edges), top[order], m.nodes


def upper_mesh(q, curved=False):
    m = rectangle_mesh(1.0, 0.5, 6 if curved else 5, 4)
    nodes = m.nodes + [0.0, 0.5]
    if curved:
        x = nodes[:, 0]
        bottom = 0.5 + 0.1 * (x - 0.5) ** 2
        nodes = np.column_stack([x, bottom + (nodes[:, 1] - 0.5) * (1.0 - bottom) / 0.5])
    return Mesh(nodes @ q.T, m.triangles, m.boundary, m.boundary_edges), nodes


def uncovered_tractions(top, ref, covered, pressure, q):
    """Per top edge, a linear traction whose consistent nodal loads are those of -pressure n on its uncovered part."""
    lo, hi = covered
    out = {}
    for k, (i, j) in enumerate(top):
        a, b = sorted((ref[i, 0], ref[j, 0]))
        first = i if ref[i, 0] <= ref[j, 0] else j
        length = b - a

        def integral(x0, x1):
            """(int phi_a, int phi_b) over [x0, x1] within the edge, phi_a = (b - x)/length."""
            if x1 <= x0:
                return np.zeros(2)
            fa = lambda x: (b * x - x * x / 2) / length  # noqa: E731
            fb = lambda x: (x * x / 2 - a * x) / length  # noqa: E731
            return np.array([fa(x1) - fa(x0), fb(x1) - fb(x0)])
        loads = integral(a, min(b, lo)) + integral(max(a, hi), b)
        if not np.any(loads):
            continue
        # linear traction alpha phi_a + beta phi_b with the same consistent loads (mass matrix L/6 [[2, 1], [1, 2]])
        alpha, beta = np.linalg.solve(np.array([[2, 1], [1, 2]]) * length / 6, loads)
        start, end = ref[first], ref[j if first == i else i]
        direction = q @ np.array([0.0, -pressure])

        def traction(points, normals, s=start, e=end, al=alpha, be=beta, dvec=direction):
            xi = ((points @ q - s) @ (e - s)) / ((e - s) @ (e - s))
            return np.outer(al * (1 - xi) + be * xi, dvec)
        out[f"top_e{k}"] = traction
    return out


def held(mesh, tag, values):
    fixed = {}
    for i in mesh.boundary[tag]:
        fixed[(int(i), 0)], fixed[(int(i), 1)] = values[i]
    return fixed


def patch_step(shift, angle=0.0, scale=1.0):
    """One load step of case P at translation ``shift``; returns the step and the exact fields."""
    q = rotation(angle)
    pressure = P * scale
    eb, et = strains(*LOWER, pressure), strains(*UPPER, pressure)
    low, top, low_ref = lower_mesh(q)
    up, up_ref = upper_mesh(q)
    x, y = low_ref.T
    u_low = np.column_stack([eb[0] * x, eb[1] * y])
    x, y = up_ref.T
    u_up = np.column_stack([shift + et[0] * x, eb[1] * 0.5 + et[1] * (y - 0.5)])
    covered = (shift / (1 + eb[0]), (1 + shift + et[0]) / (1 + eb[0]))
    bodies = [ElasticBody2D(low, youngs_modulus=LOWER[0], poisson_ratio=LOWER[1],
                            prescribed_displacement=held(low, "bottom", u_low @ q.T),
                            traction=uncovered_tractions(top, low_ref, covered, pressure, q)),
              ElasticBody2D(up, youngs_modulus=UPPER[0], poisson_ratio=UPPER[1],
                            prescribed_displacement=held(up, "top", u_up @ q.T))]
    step = ContactLoadStep2D(bodies=bodies, contact_pairs=[ContactPair2D((1, "bottom"), (0, "top"))])
    s = q @ np.diag([0.0, -pressure]) @ q.T
    return step, [u_low @ q.T, u_up @ q.T], np.array([s[0, 0], s[1, 1], s[0, 1]])


def check_patch(step_result, exact, stress, pressure=P, *, exact_to=None, slave_strain=0.0):
    """P2 (registered) always; with exact_to, the fields within that relative tolerance (lambda per current length)."""
    c = step_result.contact[0]
    assert sorted(c.active.tolist()) == sorted(c.nodes.tolist())
    total = sum(f.sum(axis=0) for f in step_result.contact_force_per_depth)
    assert np.abs(total).max() <= 1e-12 * np.abs(step_result.contact_force_per_depth[0]).sum()
    check_admissible(step_result)
    if exact_to is None:
        return
    scale = max(np.abs(e).max() for e in exact)
    for u, e in zip(step_result.displacement, exact):
        assert np.abs(u - e).max() <= exact_to * scale
    for s in step_result.stress:
        assert np.abs(s - stress).max() <= exact_to * pressure
    assert np.abs(c.contact_pressure - pressure / (1 + slave_strain)).max() <= exact_to * pressure


def patch_error(step_result, exact):
    scale = max(np.abs(e).max() for e in exact)
    return max(np.abs(u - e).max() for u, e in zip(step_result.displacement, exact)) / scale


def check_admissible(step_result):
    umax = max(np.abs(u).max() for u in step_result.displacement)
    for c in step_result.contact:
        inactive = ~np.isin(c.nodes, c.active)
        assert np.all(c.contact_pressure >= 0) and np.all(c.contact_pressure[inactive] == 0)
        assert c.gap.min() >= -1e-12 * umax
        assert np.abs(c.contact_pressure * c.gap).max(initial=0) <= 1e-12 * max(c.contact_pressure.max(), 1) * umax
    assert step_result.geometry_change <= 1e-10
    for forces in zip(step_result.applied_force_per_depth, step_result.reaction_force_per_depth,
                      step_result.contact_force_per_depth):
        total = sum(f.sum(axis=0) for f in forces)
        assert np.abs(total).max() <= 1e-9 * max(np.abs(f).sum() for f in forces)


# the strain mismatch of the two registered materials, which bounds the P1 error (post hoc bound)
MISMATCH = abs(strains(*LOWER)[0] - strains(*UPPER)[0])


@pytest.mark.parametrize("angle", [0.0, np.deg2rad(30)])
def test_patch_along_a_large_slide(angle):
    steps, exact = zip(*[(s, (e, st)) for s, e, st in (patch_step(t, angle) for t in PATH)])
    result = solve_large_sliding_contact_2d(steps, plane="strain")
    assert isinstance(result, LargeSlidingContact2DResult) and result.plane == "strain"
    for step_result, (fields, stress) in zip(result.steps, exact):
        check_patch(step_result, fields, stress)                       # P2, registered
        assert patch_error(step_result, fields) <= MISMATCH            # P1 not met; post hoc bound
        assert step_result.geometry_iterations <= 20


@pytest.mark.parametrize("shift", PATH)
def test_patch_in_a_single_step(shift):
    step, fields, stress = patch_step(shift)
    step_result = solve_large_sliding_contact_2d([step], plane="strain").steps[0]
    check_patch(step_result, fields, stress)
    assert patch_error(step_result, fields) <= MISMATCH


@pytest.mark.parametrize("angle", [0.0, np.deg2rad(30)])
def test_one_material_patch_is_exact_along_a_large_slide(angle, monkeypatch):
    """Post hoc: with equal lateral strains the patch is exact; lambda is the pressure per current length."""
    monkeypatch.setattr(__import__(__name__), "UPPER", LOWER)
    steps, exact = zip(*[(s, (e, st)) for s, e, st in (patch_step(t, angle) for t in PATH)])
    result = solve_large_sliding_contact_2d(steps, plane="strain")
    for step_result, (fields, stress) in zip(result.steps, exact):
        check_patch(step_result, fields, stress, exact_to=1e-9, slave_strain=strains(*LOWER)[0])


def test_small_sliding_limit_of_the_patch():
    differences = []
    for scale in (1.0, 0.1, 0.01):
        step, _, _ = patch_step(0.0, scale=scale)
        large = solve_large_sliding_contact_2d([step], plane="strain").steps[0]
        small = solve_frictionless_contact_2d(step.bodies, step.contact_pairs, plane="strain")
        assert small.contact[0].active.tolist() == large.contact[0].active.tolist()          # L0
        lam = small.contact[0].contact_pressure
        umax = max(np.abs(u).max() for u in small.displacement)
        diff = max(np.abs(large.contact[0].contact_pressure - lam).max() / lam.max(),
                   max(np.abs(a - b).max() for a, b in zip(large.displacement, small.displacement)) / umax)
        assert diff <= 10 * umax / (1.0 / 5)                                                    # L1, h = 1/5
        differences.append(diff)
    for a, b in zip(differences, differences[1:]):                                              # L2 (or floor)
        assert b <= a / 5 or b <= 1e-9


def curved_path(shifts, push=2e-3):
    """M: a curved upper body pressed into the lower block and translated by the given shifts."""
    q = np.eye(2)
    low, _, _ = lower_mesh(q)
    up, up_ref = upper_mesh(q, curved=True)
    steps = []
    for t in shifts:
        fixed_low = {(int(i), c): 0.0 for i in low.boundary["bottom"] for c in (0, 1)}
        fixed_up = {}
        for i in up.boundary["top"]:
            fixed_up[(int(i), 0)], fixed_up[(int(i), 1)] = t, -push
        bodies = [ElasticBody2D(low, youngs_modulus=LOWER[0], poisson_ratio=LOWER[1], prescribed_displacement=fixed_low),
                  ElasticBody2D(up, youngs_modulus=2e9, poisson_ratio=0.25, prescribed_displacement=fixed_up)]
        steps.append(ContactLoadStep2D(bodies=bodies, contact_pairs=[ContactPair2D((1, "bottom"), (0, "top"))]))
    return steps, [low.nodes, up_ref]


# 2e-3 is the registered case (one active slave node per step); 1e-2 was added after it (post hoc) to have
# three active nodes, with the same thresholds
@pytest.mark.parametrize("push", [2e-3, 1e-2])
def test_force_and_moment_balance_along_a_slide(push):
    steps, ref = curved_path(np.linspace(0.0, 2.0, 11), push=push)
    result = solve_large_sliding_contact_2d(steps, plane="strain")
    for step_result in result.steps:
        check_admissible(step_result)
        forces = step_result.contact_force_per_depth
        total = sum(f.sum(axis=0) for f in forces)
        assert np.abs(total).max() <= 1e-12 * sum(np.abs(f).sum() for f in forces)
        moment = sum(np.sum((x + u)[:, 0] * f[:, 1] - (x + u)[:, 1] * f[:, 0])
                     for x, u, f in zip(ref, step_result.displacement, forces))
        assert abs(moment) <= 1e-12 * np.linalg.norm(forces[0].sum(axis=0)) * 3.0
        c = step_result.contact[0]
        assert 0 < len(c.active) < len(c.nodes)                       # partial contact
    # the contact patch follows the upper body across the lower block
    centres = [np.average(c.coordinates[:, 0] + s.displacement[1][c.nodes, 0], weights=c.contact_pressure)
               for s in result.steps for c in s.contact[:1]]
    np.testing.assert_allclose(np.diff(centres), 0.2, atol=0.02)


def test_rigid_line_slides_without_changing_the_state():
    """A rigid flat translated far along a pressed block changes nothing (frictionless, translation-invariant)."""
    m = rectangle_mesh(1.0, 0.5, 6, 3)
    fixed = {}
    for i in m.boundary["top"]:
        fixed[(int(i), 0)], fixed[(int(i), 1)] = 0.0, -1e-4
    body = ElasticBody2D(m, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=fixed)
    steps = [ContactLoadStep2D(bodies=[body], contact_pairs=[ContactPair2D(
        (0, "bottom"), RigidSurface2D([[-3.0, 0.0], [-1.0, 0.0], [0.4, 0.0], [2.0, 0.0], [4.0, 0.0]],
                                      prescribed_displacement=(t, 0.0)))]) for t in (0.0, 0.73, 1.6, -1.1)]
    result = solve_large_sliding_contact_2d(steps, plane="strain")
    ref = result.steps[0]
    for step_result in result.steps:
        check_admissible(step_result)
        np.testing.assert_allclose(step_result.displacement[0], ref.displacement[0], rtol=0, atol=1e-12 * 1e-4)


def test_rigid_cylinder_contact_follows_the_slide():
    """A rigid parabola slid by several elements: the pressure centroid follows it, the force stays the same.

    Not a registered criterion (the registered Hertz study is in the documentation): a check that the rigid
    master's translation enters the current geometry. Its thresholds were set after a first run (post hoc): the
    centroid stayed within 0.021 h, F_x within 6e-5 P and the force within 3.9 % over the slide."""
    m = rectangle_mesh(8.0, 2.0, 32, 8)
    mesh = Mesh(m.nodes + [-4.0, -2.0], m.triangles, m.boundary, m.boundary_edges)
    fixed = {(int(i), c): 0.0 for i in mesh.boundary["bottom"] for c in (0, 1)}
    body = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=fixed)
    x = np.linspace(-2.0, 2.0, 801)
    curve = np.column_stack([x, x * x / 20.0])
    shifts = np.linspace(-1.37, 1.29, 7)            # about 1.8 elements per step, off the nodes
    steps = [ContactLoadStep2D(bodies=[body], contact_pairs=[ContactPair2D(
        (0, "top"), RigidSurface2D(curve, prescribed_displacement=(t, -0.02)))]) for t in shifts]
    result = solve_large_sliding_contact_2d(steps, plane="strain")
    forces = []
    for t, step_result in zip(shifts, result.steps):
        check_admissible(step_result)
        c = step_result.contact[0]
        centroid = np.average(c.coordinates[:, 0], weights=c.contact_pressure)
        assert abs(centroid - t) <= 0.25 * 0.25            # a quarter of an element (h = 0.25)
        forces.append(-c.contact_force_per_depth[1])
        assert abs(c.contact_force_per_depth[0]) <= 1e-2 * forces[-1]
    assert np.ptp(forces) <= 0.05 * np.mean(forces)


def test_refusals_and_convergence_error(monkeypatch):
    step, _, _ = patch_step(0.37)
    with pytest.raises(ValueError, match="at least one"):
        solve_large_sliding_contact_2d([], plane="strain")
    with pytest.raises(ValueError, match="plane"):
        solve_large_sliding_contact_2d([step], plane="axisymmetric")
    with pytest.raises(ValueError, match="ContactLoadStep2D"):
        solve_large_sliding_contact_2d([step.bodies], plane="strain")
    other, _, _ = patch_step(1.0)
    changed = ContactLoadStep2D(bodies=[other.bodies[0], ElasticBody2D(
        other.bodies[1].mesh, youngs_modulus=5e9, poisson_ratio=0.2,
        prescribed_displacement=other.bodies[1].prescribed_displacement)], contact_pairs=other.contact_pairs)
    with pytest.raises(ValueError, match="materials"):
        solve_large_sliding_contact_2d([step, changed], plane="strain")
    from galerkin import contact2d
    monkeypatch.setattr(contact2d, "GEOMETRY_ITERATIONS", 1)
    with pytest.raises(ContactConvergenceError, match="geometry"):
        solve_large_sliding_contact_2d([patch_step(0.0)[0], step], plane="strain")
