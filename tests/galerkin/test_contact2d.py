# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d: frictionless small-strain mortar contact, fast checks.

Patch tests (exact): a uniform uniaxial compression is a linear displacement field that P1 holds exactly, and
standard P1 mortar multipliers reproduce a constant pressure exactly when the slave side is fully covered. The
cases are those of the pre-registered validation (docs/packages/galerkin/contact2d.md): nonmatching blocks of one
material (P1), of two materials that slide on each other (P2), P2 rotated by 30 degrees (P3), and a block pressed
by a rigid line (P4); tolerance 1e-9 relative. The Hertz convergence study and the scikit-fem comparisons are in
the documentation; test_crosscheck_skfem_contact2d.py checks the stored values.
"""
import numpy as np
import pytest

from galerkin.contact2d import (ContactConvergenceError, ContactPair2D, ElasticBody2D,
                                FrictionlessContact2DResult, RigidSurface2D, solve_frictionless_contact_2d)
from galerkin.mesh import Mesh, rectangle_mesh

P = 1e6


def block(x0, x1, y0, y1, nx, ny, rotation=None):
    m = rectangle_mesh(x1 - x0, y1 - y0, nx, ny)
    nodes = m.nodes + np.array([x0, y0])
    if rotation is not None:
        nodes = nodes @ rotation.T
    return Mesh(nodes, m.triangles, m.boundary, m.boundary_edges)


def uniaxial(e, nu):
    """(exx, eyy) of plane-strain sigma_yy = -P."""
    return nu * (1 + nu) * P / e, -(1 - nu ** 2) * P / e


def two_blocks(materials, slave_bottom, angle=0.0):
    q = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    eb, et = uniaxial(*materials["bottom"]), uniaxial(*materials["top"])
    meshes = {"bottom": block(0, 1, 0, .5, 7, 3), "top": block(0, 1, .5, 1, 5, 4)}
    exact, bodies = {}, {}
    for which, outer in (("bottom", "bottom"), ("top", "top")):
        x, y = meshes[which].nodes.T
        u = (np.column_stack([eb[0] * x, eb[1] * y]) if which == "bottom"
             else np.column_stack([et[0] * x, eb[1] * .5 + et[1] * (y - .5)]))
        mesh = Mesh(meshes[which].nodes @ q.T, meshes[which].triangles, meshes[which].boundary,
                    meshes[which].boundary_edges)
        exact[which] = u @ q.T
        fixed = {}
        for i in mesh.boundary[outer]:
            fixed[(int(i), 0)], fixed[(int(i), 1)] = exact[which][i]
        bodies[which] = ElasticBody2D(mesh, youngs_modulus=materials[which][0], poisson_ratio=materials[which][1],
                                      prescribed_displacement=fixed)
    order = ("bottom", "top") if slave_bottom else ("top", "bottom")
    tags = ("top", "bottom") if slave_bottom else ("bottom", "top")
    result = solve_frictionless_contact_2d([bodies[o] for o in order],
                                           [ContactPair2D((0, tags[0]), (1, tags[1]))], plane="strain")
    s = q @ np.diag([0.0, -P]) @ q.T
    return result, [exact[o] for o in order], np.array([s[0, 0], s[1, 1], s[0, 1]])


def check_exact(result, exact, stress):
    scale = max(np.abs(e).max() for e in exact)
    for u, e in zip(result.displacement, exact):
        assert np.abs(u - e).max() <= 1e-9 * scale
    for s in result.stress:
        assert np.abs(s - stress).max() <= 1e-9 * P
    c = result.contact[0]
    assert np.abs(c.contact_pressure - P).max() <= 1e-9 * P
    assert sorted(c.active.tolist()) == sorted(c.nodes.tolist())


@pytest.mark.parametrize("case", ["P1", "P2", "P3"])
def test_two_block_patch_is_exact(case):
    same = {"bottom": (1e9, .3), "top": (1e9, .3)}
    mixed = {"bottom": (1e9, .3), "top": (3e9, .2)}
    result, exact, stress = (two_blocks(same, slave_bottom=False) if case == "P1" else
                             two_blocks(mixed, slave_bottom=True, angle=np.deg2rad(30) if case == "P3" else 0.0))
    check_exact(result, exact, stress)
    # equal and opposite contact forces on the two bodies (fully covered slave side)
    total = sum(f.sum(axis=0) for f in result.contact_force_per_depth)
    assert np.abs(total).max() <= 1e-12 * np.abs(result.contact_force_per_depth[0]).sum()


def test_block_under_rigid_line_is_exact():
    exx, eyy = uniaxial(1e9, .3)
    mesh = block(0, 1, 0, .5, 6, 3)
    x, y = mesh.nodes.T
    exact = np.column_stack([exx * x, eyy * y])
    fixed = {}
    for i in mesh.boundary["bottom"]:
        fixed[(int(i), 0)], fixed[(int(i), 1)] = exact[i]
    line = RigidSurface2D([[-.5, .5], [1.5, .5]], prescribed_displacement=(0.0, eyy * .5))
    result = solve_frictionless_contact_2d(
        [ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)],
        [ContactPair2D((0, "top"), line)], plane="strain")
    check_exact(result, [exact], np.array([0.0, -P, 0.0]))
    np.testing.assert_allclose(result.contact[0].contact_force_per_depth, [0.0, -P], rtol=1e-9, atol=1e-9 * P)
    assert result.contact[0].contact_width == pytest.approx(1.0, rel=1e-12)


def rigid_cylinder(nx=48, depth=5e-3, radius=0.5):
    """A block pressed by a rigid circle: partial contact, the general (non-exact) case."""
    mesh = block(-0.5, 0.5, -0.5, 0.0, nx, nx // 2)
    fixed = {(int(i), c): 0.0 for i in mesh.boundary["bottom"] for c in (0, 1)}
    t = np.linspace(-np.pi / 3, np.pi / 3, 401)
    circle = np.column_stack([radius * np.sin(t), radius * (1 - np.cos(t)) - depth])
    body = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
    return solve_frictionless_contact_2d([body], [ContactPair2D((0, "top"), RigidSurface2D(circle))], plane="strain")


def test_partial_contact_complementarity_and_equilibrium():
    r = rigid_cylinder()
    assert isinstance(r, FrictionlessContact2DResult)
    c = r.contact[0]
    umax = np.abs(r.displacement[0]).max()
    inactive = ~np.isin(c.nodes, c.active)
    assert 0 < len(c.active) < len(c.nodes)
    assert np.all(c.contact_pressure >= 0) and np.all(c.contact_pressure[inactive] == 0)
    assert c.gap.min() >= -1e-10 * umax
    assert np.abs(c.contact_pressure * c.gap).max() <= 1e-10 * c.contact_pressure.max() * umax
    # the body is in equilibrium: applied + reaction + contact sums to zero
    total = (r.applied_force_per_depth[0] + r.reaction_force_per_depth[0] + r.contact_force_per_depth[0]).sum(axis=0)
    assert np.abs(total).max() <= 1e-10 * np.abs(c.contact_force_per_depth).max()
    # the pressure pushes the block down; the active set settled
    assert c.contact_force_per_depth[1] < 0
    assert r.active_set_history[-1] == r.active_set_history[-2]
    assert r.iterations <= 50
    assert r.units["contact_force_per_depth"] == "N/m" and c.units["contact_pressure"] == "Pa"


def test_contact_width_grows_with_the_indentation():
    widths = [rigid_cylinder(depth=d).contact[0].contact_width for d in (2e-3, 8e-3)]
    assert widths[0] < widths[1]


def test_a_body_held_only_through_contact_is_refused():
    lower = block(0, 1, 0, .5, 3, 2)
    upper = block(0, 1, .5, 1, 3, 2)
    fixed = {(int(i), c): 0.0 for i in lower.boundary["bottom"] for c in (0, 1)}
    loose = {(int(upper.boundary["top"][0]), 1): -1e-4}       # one component: rigid modes remain
    bodies = [ElasticBody2D(upper, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=loose),
              ElasticBody2D(lower, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)]
    with pytest.raises(ValueError, match="body 0.*only through contact"):
        solve_frictionless_contact_2d(bodies, [ContactPair2D((0, "bottom"), (1, "top"))], plane="strain")


def test_input_checks():
    mesh = block(0, 1, 0, 1, 2, 2)
    fixed = {(int(i), c): 0.0 for i in mesh.boundary["bottom"] for c in (0, 1)}
    body = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
    line = RigidSurface2D([[0., 1.], [1., 1.]])
    with pytest.raises(TypeError):
        ElasticBody2D(mesh, youngs_modulus="1 GPa", poisson_ratio=.3, prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="not found"):
        solve_frictionless_contact_2d([body], [ContactPair2D((0, "nowhere"), line)], plane="strain")
    with pytest.raises(ValueError, match="self contact"):
        solve_frictionless_contact_2d([body], [ContactPair2D((0, "top"), (0, "left"))], plane="strain")
    with pytest.raises(ValueError, match="plane"):
        solve_frictionless_contact_2d([body], [ContactPair2D((0, "top"), line)], plane="shell")
    with pytest.raises(ValueError):
        RigidSurface2D([[0., 1.]])
    with pytest.raises(ValueError):
        RigidSurface2D([[0., 1.], [1., 1.]], prescribed_displacement=(0., 0., 1.))


def test_initial_active_set_does_not_change_the_solution(monkeypatch):
    from galerkin import contact2d
    reference = rigid_cylinder()
    monkeypatch.setattr(contact2d, "_initial_active", lambda g: np.zeros(len(g), bool))
    other = rigid_cylinder()
    np.testing.assert_allclose(other.contact[0].contact_pressure, reference.contact[0].contact_pressure,
                               rtol=0, atol=1e-9 * reference.contact[0].contact_pressure.max())
    assert other.active_set_history[0] == ((),)


def test_convergence_error_carries_the_history(monkeypatch):
    from galerkin import contact2d
    monkeypatch.setattr(contact2d, "MAX_ITERATIONS", 1)
    with pytest.raises(ContactConvergenceError) as info:
        rigid_cylinder()
    assert len(info.value.active_set_history) >= 2


@pytest.mark.parametrize("elastic", [False, True])
@pytest.mark.parametrize("frictional", [False, True])
def test_a_master_behind_the_slave_is_refused(elastic, frictional):
    """A master below the slave's body (slave: the top of a block; master: a floor under its bottom) was paired
    through the body along the slave's outward normal: deeply negative gaps and a large tensile force, no warning."""
    from galerkin.contact2d import ContactLoadStep2D, solve_frictional_contact_2d
    from galerkin.mesh import Mesh, rectangle_mesh
    block = rectangle_mesh(1.0, 0.5, 6, 3)
    fixed = {(int(i), c): 0.0 for i in block.boundary["left"] for c in (0, 1)}
    fixed.update({(int(i), 1): -1e-4 for i in block.boundary["top"]})
    body = ElasticBody2D(block, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=fixed)
    if elastic:
        f = rectangle_mesh(2.0, 0.5, 8, 2)
        floor_mesh = Mesh(f.nodes + np.array([-0.5, -0.6]), f.triangles, f.boundary, f.boundary_edges)
        floor_fixed = {(int(i), c): 0.0 for i in floor_mesh.boundary["left"] for c in (0, 1)}
        bodies = [body, ElasticBody2D(floor_mesh, youngs_modulus=1e9, poisson_ratio=0.3,
                                      prescribed_displacement=floor_fixed)]
        master = (1, "bottom")                     # its normal faces the slave: paired through the block
    else:
        bodies, master = [body], RigidSurface2D(np.array([[-1.0, -0.1], [2.0, -0.1]]))
    pairs = [ContactPair2D((0, "top"), master)]
    with pytest.raises(ValueError, match="behind the slave"):
        if frictional:
            solve_frictional_contact_2d([ContactLoadStep2D(bodies, pairs)], plane="strain", friction_coefficient=0.3)
        else:
            solve_frictionless_contact_2d(bodies, pairs, plane="strain")


@pytest.mark.parametrize("overlap", [1e-5, 5e-5, 2e-4])
@pytest.mark.parametrize("cells", [10, 40, 200])
def test_a_press_fit_is_not_a_master_behind_the_slave(overlap, cells):
    """Two 10 mm x 4 mm blocks overlapping by `overlap` in the reference configuration (a press fit), slave edges of
    1, 0.25 and 0.05 mm: the overlap is far below half the slave's thickness, so it is solved, exactly (E = 200 GPa,
    nu = 0: the force per depth is E * overlap / 8 mm * 10 mm). A limit on the edge length refused the fine meshes."""
    def block(n, y0):
        m = rectangle_mesh(10e-3, 4e-3, n, 10)
        return Mesh(m.nodes + np.array([0.0, y0]), m.triangles, m.boundary, m.boundary_edges)

    def held(m, tag):
        return {(int(k), c): 0.0 for k in np.unique(m.boundary_edges[tag]) for c in (0, 1)}
    a, b = block(cells, 0.0), block(cells + 3 if cells < 200 else cells, 4e-3 - overlap)
    bodies = [ElasticBody2D(a, youngs_modulus=200e9, poisson_ratio=0.0, prescribed_displacement=held(a, "bottom")),
              ElasticBody2D(b, youngs_modulus=200e9, poisson_ratio=0.0, prescribed_displacement=held(b, "top"))]
    r = solve_frictionless_contact_2d(bodies, [ContactPair2D((0, "top"), (1, "bottom"))], plane="strain")
    exact = -200e9 * overlap / 8e-3 * 10e-3
    assert abs(r.contact[0].contact_force_per_depth[1] / exact - 1) <= 1e-6
