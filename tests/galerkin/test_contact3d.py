# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact3d: frictionless small-strain mortar contact of tetrahedral bodies, fast checks.

Patch tests (exact): a uniform uniaxial compression is a linear displacement field that P1 holds exactly, and
standard P1 mortar multipliers reproduce a constant pressure exactly when the slave surface is fully covered. The
cases are those of the pre-registered validation (docs/packages/galerkin/contact3d.md): nonmatching boxes of one
material (Q1), of two materials that slide on each other (Q2), Q2 rotated (Q3), and a box pressed by a rigid plane
(Q4); tolerance 1e-9 relative. The Hertz convergence study is in the documentation;
test_crosscheck_skfem_contact3d.py checks the stored scikit-fem values.
"""
import sys

import numpy as np
import pytest

from galerkin.contact3d import (ContactConvergenceError, ContactPair3D, ElasticBody3D,
                                FrictionlessContact3DResult, RigidSurface3D, solve_frictionless_contact_3d)
from galerkin.mesh3d import Mesh3D, box_mesh

P = 1e6


def box(lo, size, cells, rotation=None):
    m = box_mesh(*size, *cells)
    nodes = m.nodes + np.asarray(lo, float)
    if rotation is not None:
        nodes = nodes @ rotation.T
    return Mesh3D(nodes, m.tets, tagged_faces=m.tagged_faces)


def uniaxial(points, e, nu, z0, u0):
    return np.column_stack([nu * P * points[:, 0] / e, nu * P * points[:, 1] / e, -P * (points[:, 2] - z0) / e + u0])


def rotation(degrees):
    a, b, c = np.radians(degrees)
    rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    ry = np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])
    rx = np.array([[1, 0, 0], [0, np.cos(c), -np.sin(c)], [0, np.sin(c), np.cos(c)]])
    return rz @ ry @ rx


def held(mesh, tag, values):
    return {(int(i), c): float(values[i, c]) for i in np.unique(mesh.tagged_faces[tag]) for c in range(3)}


def two_boxes(lower_material, upper_material, slave_lower, q=None):
    lo = box((0, 0, 0), (1, 1, .5), (5, 4, 3))
    up = box((0, 0, .5), (1, 1, .5), (3, 5, 2))
    u_lo = uniaxial(lo.nodes, *lower_material, 0.0, 0.0)
    u_up = uniaxial(up.nodes, *upper_material, .5, -P * .5 / lower_material[0])
    if q is not None:
        lo = Mesh3D(lo.nodes @ q.T, lo.tets, tagged_faces=lo.tagged_faces)
        up = Mesh3D(up.nodes @ q.T, up.tets, tagged_faces=up.tagged_faces)
        u_lo, u_up = u_lo @ q.T, u_up @ q.T
    bodies = [ElasticBody3D(lo, youngs_modulus=lower_material[0], poisson_ratio=lower_material[1],
                            prescribed_displacement=held(lo, "z0", u_lo)),
              ElasticBody3D(up, youngs_modulus=upper_material[0], poisson_ratio=upper_material[1],
                            prescribed_displacement=held(up, "z1", u_up))]
    pair = ContactPair3D((0, "z1"), (1, "z0")) if slave_lower else ContactPair3D((1, "z0"), (0, "z1"))
    return solve_frictionless_contact_3d(bodies, [pair]), [u_lo, u_up]


def check_exact(result, exact, stress):
    scale = max(np.abs(e).max() for e in exact)
    for u, e in zip(result.displacement, exact):
        assert np.abs(u - e).max() <= 1e-9 * scale
    for s in result.stress:
        assert np.abs(s - stress).max() <= 1e-9 * P
    c = result.contact[0]
    assert np.abs(c.contact_pressure - P).max() <= 1e-9 * P
    assert sorted(c.active.tolist()) == sorted(c.nodes.tolist())


@pytest.mark.parametrize("case", ["Q1", "Q2", "Q3"])
def test_two_box_patch_is_exact(case):
    q = rotation((30, 20, 40)) if case == "Q3" else None
    upper = (1e9, .3) if case == "Q1" else (3e9, .2)
    result, exact = two_boxes((1e9, .3), upper, slave_lower=case != "Q1", q=q)
    q = np.eye(3) if q is None else q
    check_exact(result, exact, q @ np.diag([0, 0, -P]) @ q.T)
    total = sum(f.sum(axis=0) for f in result.contact_force)
    assert np.abs(total).max() <= 1e-12 * np.abs(result.contact_force[0]).sum()
    assert result.contact[0].contact_area == pytest.approx(1.0, rel=1e-12)


def test_box_under_rigid_plane_is_exact():
    mesh = box((0, 0, 0), (1, 1, .5), (6, 5, 3))
    exact = uniaxial(mesh.nodes, 1e9, .3, 0.0, 0.0)
    plane = RigidSurface3D([[-.5, -.5, .5], [1.5, -.5, .5], [1.5, 1.5, .5], [-.5, 1.5, .5]], [[0, 2, 1], [0, 3, 2]],
                           prescribed_displacement=(0, 0, -P * .5 / 1e9))
    result = solve_frictionless_contact_3d(
        [ElasticBody3D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=held(mesh, "z0", exact))],
        [ContactPair3D((0, "z1"), plane)])
    check_exact(result, [exact], np.diag([0, 0, -P]))
    np.testing.assert_allclose(result.contact[0].contact_force, [0, 0, -P], rtol=1e-9, atol=1e-9 * P)
    assert result.contact[0].contact_area == pytest.approx(1.0, rel=1e-12)


def rigid_sphere(n=12, depth=4e-3, radius=2.0, linear_solver="direct"):
    """A block pressed by a rigid spherical cap: partial contact, the general (non-exact) case."""
    mesh = box((-.25, -.25, -.25), (.5, .5, .25), (n, n, n // 2))
    fixed = {(int(i), c): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for c in range(3)}
    g = np.linspace(-.35, .35, 29)
    X, Y = np.meshgrid(g, g, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel()])
    nodes = np.column_stack([pts, radius - np.sqrt(radius ** 2 - (pts ** 2).sum(axis=1)) - depth])
    k = lambda i, j: i * len(g) + j
    I, J = (v.ravel() for v in np.meshgrid(np.arange(len(g) - 1), np.arange(len(g) - 1), indexing="ij"))
    tris = np.concatenate([np.stack([k(I, J), k(I + 1, J + 1), k(I, J + 1)], 1),
                           np.stack([k(I, J), k(I + 1, J), k(I + 1, J + 1)], 1)])
    up = np.cross(nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]])[:, 2] > 0
    tris[up] = tris[up][:, [0, 2, 1]]                 # wound toward the block (normal down)
    body = ElasticBody3D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
    return solve_frictionless_contact_3d([body], [ContactPair3D((0, "z1"), RigidSurface3D(nodes, tris))],
                                         linear_solver=linear_solver)


def test_partial_contact_complementarity_and_equilibrium():
    r = rigid_sphere()
    assert isinstance(r, FrictionlessContact3DResult)
    c = r.contact[0]
    umax = np.abs(r.displacement[0]).max()
    inactive = ~np.isin(c.nodes, c.active)
    assert 0 < len(c.active) < len(c.nodes)
    assert np.all(c.contact_pressure >= 0) and np.all(c.contact_pressure[inactive] == 0)
    assert c.gap.min() >= -1e-10 * umax
    assert np.abs(c.contact_pressure * c.gap).max() <= 1e-10 * c.contact_pressure.max() * umax
    total = (r.applied_force[0] + r.reaction_force[0] + r.contact_force[0]).sum(axis=0)
    assert np.abs(total).max() <= 1e-10 * np.abs(c.contact_force).max()
    assert c.contact_force[2] < 0 and np.abs(c.contact_force[:2]).max() <= 1e-9 * abs(c.contact_force[2])
    assert r.active_set_history[-1] == r.active_set_history[-2]
    assert r.iterations <= 50
    assert 0 < c.contact_area < .25
    assert r.units["contact_force"] == "N" and c.units["contact_area"] == "m^2" and c.units["weighted_gap"] == "m^3"


def test_contact_area_grows_with_the_indentation():
    areas = [rigid_sphere(depth=d).contact[0].contact_area for d in (2e-3, 6e-3)]
    assert areas[0] < areas[1]


def test_amg_path_agrees_with_the_direct_solve():
    pytest.importorskip("pyamg")
    direct, amg = rigid_sphere(), rigid_sphere(linear_solver="amg")
    assert amg.linear_solver == "amg" and direct.linear_solver == "direct"
    assert amg.contact[0].active.tolist() == direct.contact[0].active.tolist()
    scale = np.abs(direct.displacement[0]).max()
    assert np.abs(amg.displacement[0] - direct.displacement[0]).max() <= 1e-7 * scale
    lam = direct.contact[0].contact_pressure
    assert np.abs(amg.contact[0].contact_pressure - lam).max() <= 1e-7 * lam.max()


def test_without_pyamg_the_error_names_the_extra(monkeypatch):
    from galerkin._amg import AMGUnavailableError
    monkeypatch.setitem(sys.modules, "pyamg", None)
    with pytest.raises(AMGUnavailableError, match=r'^linear_solver="amg" needs PyAMG.*galerkin\[amg\]'):
        rigid_sphere(linear_solver="amg")


def test_a_body_held_only_through_contact_is_refused():
    lower = box((0, 0, 0), (1, 1, .5), (2, 2, 1))
    upper = box((0, 0, .5), (1, 1, .5), (2, 2, 1))
    fixed = {(int(i), c): 0.0 for i in np.unique(lower.tagged_faces["z0"]) for c in range(3)}
    loose = {(int(upper.tagged_faces["z1"][0, 0]), 2): -1e-4}
    bodies = [ElasticBody3D(upper, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=loose),
              ElasticBody3D(lower, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)]
    with pytest.raises(ValueError, match="body 0.*only through contact"):
        solve_frictionless_contact_3d(bodies, [ContactPair3D((0, "z0"), (1, "z1"))])


def test_overlapping_master_projections_are_refused():
    mesh = box((0, 0, 0), (1, 1, .5), (2, 2, 1))
    fixed = {(int(i), c): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for c in range(3)}
    # two stacked rigid planes above the box: both face it, their projections cover every slave face twice
    nodes = [[-.5, -.5, .6], [1.5, -.5, .6], [1.5, 1.5, .6], [-.5, 1.5, .6],
             [-.5, -.5, .7], [1.5, -.5, .7], [1.5, 1.5, .7], [-.5, 1.5, .7]]
    tris = [[0, 2, 1], [0, 3, 2], [4, 6, 5], [4, 7, 6]]
    body = ElasticBody3D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="overlap"):
        solve_frictionless_contact_3d([body], [ContactPair3D((0, "z1"), RigidSurface3D(nodes, tris))])


def test_input_checks():
    mesh = box((0, 0, 0), (1, 1, 1), (1, 1, 1))
    fixed = {(int(i), c): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for c in range(3)}
    body = ElasticBody3D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
    plane = RigidSurface3D([[0, 0, 1], [1, 0, 1], [0, 1, 1]], [[0, 2, 1]])
    with pytest.raises(TypeError):
        ElasticBody3D(mesh, youngs_modulus="1 GPa", poisson_ratio=.3, prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="Mesh3D"):
        ElasticBody3D(object(), youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=fixed)
    with pytest.raises(ValueError, match="not found"):
        solve_frictionless_contact_3d([body], [ContactPair3D((0, "nowhere"), plane)])
    with pytest.raises(ValueError, match="self contact"):
        solve_frictionless_contact_3d([body], [ContactPair3D((0, "z1"), (0, "x0"))])
    with pytest.raises(ValueError, match="linear_solver"):
        solve_frictionless_contact_3d([body], [ContactPair3D((0, "z1"), plane)], linear_solver="cg")
    with pytest.raises(ValueError):
        RigidSurface3D([[0, 0, 1], [1, 0, 1], [0, 1, 1]], [[0, 1, 3]])
    with pytest.raises(ValueError):
        RigidSurface3D([[0, 0, 1], [1, 0, 1], [2, 0, 1]], [[0, 1, 2]])
    with pytest.raises(ValueError):
        RigidSurface3D([[0, 0, 1], [1, 0, 1], [0, 1, 1]], [[0, 2, 1]], prescribed_displacement=(0, 1))


def test_initial_active_set_does_not_change_the_solution(monkeypatch):
    from galerkin import contact3d
    reference = rigid_sphere()
    monkeypatch.setattr(contact3d, "_initial_active", lambda g: np.zeros(len(g), bool))
    other = rigid_sphere()
    np.testing.assert_allclose(other.contact[0].contact_pressure, reference.contact[0].contact_pressure,
                               rtol=0, atol=1e-9 * reference.contact[0].contact_pressure.max())
    assert other.active_set_history[0] == ((),)


def test_convergence_error_carries_the_history(monkeypatch):
    from galerkin import contact3d
    monkeypatch.setattr(contact3d, "MAX_ITERATIONS", 1)
    with pytest.raises(ContactConvergenceError) as info:
        rigid_sphere()
    assert len(info.value.active_set_history) >= 2
