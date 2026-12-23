# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d frictional contact with dual (biorthogonal) multipliers: fast checks.

The default stays the standard multipliers, bit for bit. Dual multipliers psi_a = 2 N_a - N_b sum to one on every slave
edge, so they reproduce a constant pressure exactly on a fully covered slave side: the two-material nonmatching patch
is exact (registered tolerance 1e-9, multipliers 1e-9 of the pressure). The inclined-line uniform states are exact as
with the standard multipliers (1e-9; full-slip force ratio 1e-10). The Hertz and Cattaneo-Mindlin convergence studies
are in the documentation; test_crosscheck_skfem_contact2d_friction_dual.py checks stored values.

Traction convergence order: on the registered uniform meshes it is not met (M2: 0.619 and 0.633 over one of the last
pairs). The aligned meshes of the re-registered M2' need the analytical stick-slip boundary +-c in advance; M2' (met)
is the method's order separated from where the singular points fall, not the order on general meshes.
"""
import numpy as np
import pytest

from galerkin.contact2d import (ContactLoadStep2D, ContactPair2D, ElasticBody2D, RigidSurface2D,
                               solve_frictional_contact_2d)
from galerkin.mesh import Mesh, rectangle_mesh

from test_contact2d_friction import MU, incline


def patch_step():
    p, e1, nu1, e2, nu2 = 1e6, 1e9, .3, 3e9, .2
    lower = rectangle_mesh(1.0, .5, 7, 3)
    up = rectangle_mesh(1.0, .5, 5, 4)
    upper = Mesh(up.nodes + np.array([0., .5]), up.triangles, up.boundary, up.boundary_edges)
    eb = (nu1 * (1 + nu1) * p / e1, -(1 - nu1 ** 2) * p / e1)
    et = (nu2 * (1 + nu2) * p / e2, -(1 - nu2 ** 2) * p / e2)
    exact = [np.column_stack([eb[0] * lower.nodes[:, 0], eb[1] * lower.nodes[:, 1]]),
             np.column_stack([et[0] * upper.nodes[:, 0], eb[1] * .5 + et[1] * (upper.nodes[:, 1] - .5)])]
    fb = {}
    for i in lower.boundary["bottom"]:
        fb[(int(i), 0)], fb[(int(i), 1)] = exact[0][i]
    ft = {}
    for i in upper.boundary["top"]:
        ft[(int(i), 0)], ft[(int(i), 1)] = exact[1][i]
    bodies = [ElasticBody2D(lower, youngs_modulus=e1, poisson_ratio=nu1, prescribed_displacement=fb),
              ElasticBody2D(upper, youngs_modulus=e2, poisson_ratio=nu2, prescribed_displacement=ft)]
    return ContactLoadStep2D(bodies=bodies, contact_pairs=[ContactPair2D((0, "top"), (1, "bottom"))]), exact, p


def test_default_is_the_standard_multipliers_bit_for_bit():
    step, _ = incline(37)
    a = solve_frictional_contact_2d([step], plane="strain", friction_coefficient=MU)
    b = solve_frictional_contact_2d([step], plane="strain", friction_coefficient=MU, multipliers="standard")
    assert a.multipliers == b.multipliers == "standard"
    for x, y in zip(a.steps[0].displacement, b.steps[0].displacement):
        np.testing.assert_array_equal(x, y)
    np.testing.assert_array_equal(a.steps[0].contact[0].contact_pressure, b.steps[0].contact[0].contact_pressure)
    with pytest.raises(ValueError, match="multipliers"):
        solve_frictional_contact_2d([step], plane="strain", friction_coefficient=MU, multipliers="mortar")


def test_dual_patch_is_exact():
    step, exact, p = patch_step()
    r = solve_frictional_contact_2d([step], plane="strain", friction_coefficient=0.0, multipliers="dual").steps[0]
    scale = max(np.abs(e).max() for e in exact)
    for u, e in zip(r.displacement, exact):
        assert np.abs(u - e).max() <= 1e-9 * scale
    for s in r.stress:
        assert np.abs(s - [0.0, -p, 0.0]).max() <= 1e-9 * p
    c = r.contact[0]
    assert np.all(c.state > 0)
    assert np.abs(c.contact_pressure - p).max() <= 1e-9 * p
    assert np.abs(c.tangential_traction).max() <= 1e-9 * p


@pytest.mark.parametrize("theta, sticks", [(33, True), (37, False)])
def test_dual_inclined_line_exact(theta, sticks):
    step, ex = incline(theta)
    r = solve_frictional_contact_2d([step], plane="strain", friction_coefficient=MU, multipliers="dual")
    st = r.steps[0]
    c = st.contact[0]
    assert r.multipliers == "dual" and np.all(c.state == (1 if sticks else 2))
    assert np.abs(st.displacement[0] - ex["u"]).max() <= 1e-9 * np.abs(ex["u"]).max()
    assert np.abs(c.contact_pressure - ex["pressure"]).max() <= 1e-9 * ex["pressure"]
    assert np.abs(c.tangential_traction - ex["sigma_tn"]).max() <= 1e-9 * ex["pressure"]
    f = c.contact_force_per_depth
    ratio = abs(f @ ex["t"]) / abs(f @ ex["n"])
    if not sticks:
        assert ratio == pytest.approx(MU, rel=1e-10)
        assert np.abs(c.slip_increment + ex["s"]).max() <= 1e-9 * abs(ex["s"])


def _cylinder_on_block(end, multipliers, h=1e-4, radius=0.05, depth=2e-6, half=2e-3):
    """A rigid parabolic cylinder pressed into a block (slave top, element size h); its polyline ends at +-end."""
    m = rectangle_mesh(2 * half, half, int(round(2 * half / h)), int(round(half / h)))
    mesh = Mesh(m.nodes - np.array([half, half]), m.triangles, m.boundary, m.boundary_edges)
    fixed = {(int(i), c): 0.0 for i in mesh.boundary["bottom"] for c in (0, 1)}
    body = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=fixed)
    x = np.linspace(-end, end, 401)
    cylinder = RigidSurface2D(np.column_stack([x, x ** 2 / (2 * radius) - depth]))
    step = ContactLoadStep2D([body], [ContactPair2D((0, "top"), cylinder)])
    c = solve_frictional_contact_2d([step], plane="strain", friction_coefficient=0.0,
                                    multipliers=multipliers).steps[0].contact[0]
    return float(c.contact_force_per_depth[1]), int((c.state > 0).sum())


def test_dual_master_ending_inside_a_slave_edge():
    """The dual functions are built on the covered part of a partly covered slave edge: with the full-edge
    functions the far node's weight was negative there, an open gap counted as closed and the force was wrong
    (several times the standard one, extra active nodes). Ends on a node and at 0.5 and 0.25 of an edge."""
    standard, n_standard = _cylinder_on_block(1.5e-3, "standard")
    for end in (1.5e-3, 1.05e-3, 1.25e-3, 1.725e-3):
        dual, n_dual = _cylinder_on_block(end, "dual")
        assert n_dual == n_standard, (end, n_dual, n_standard)
        assert abs(dual / standard - 1) <= 1e-2, (end, dual, standard)
        if end == 1.5e-3:
            on_node = dual
        assert abs(dual / on_node - 1) <= 1e-4, (end, dual, on_node)     # the facets move with the end
