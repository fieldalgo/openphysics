# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Curved (isoparametric) P2 electrostatics: the patch, Jacobian and folding gates, registered before results.

Pre-registration: openphysics-lab 746387e (curved P2 cross-check and gates) with its amendment 1, before any
measurement. The earlier curved gates (``test_electrostatics_p2_curved.py``, set after a first run) are not
changed. Gates here:
- P-1 planar patch: on the coax mesh (annulus 1..3, n radial and 4n angular divisions, n = 2, 4, 8) with both
  circles curved, u = 0.3 + 1.7 x - 0.9 y on every boundary dof (vertices and geometric edge midpoints) and no
  source: every dof within 1e-11 max|u| and every centroid gradient within 1e-10 |(1.7, -0.9)|. x and y lie
  in the isoparametric space, so the error is rounding only. Assembled with the engine's P2 space and
  stiffness (amendment 1: the public solve takes constant conductor potentials only);
- P-2 axisymmetric patch: the spherical-capacitor half annulus (rho 1..3, n radial and 2n polar divisions,
  n = 2, 4, 8), u = 0.4 + 1.3 z on both arcs, the axis natural: the same thresholds;
- P-3 Jacobian: on the coax and spherical-capacitor meshes for n = 2, 4, 8, 16, det J of every triangle's
  quadratic map on the 231-point barycentric lattice (step 1/20) is positive (the engine checks its 36
  quadrature points only); the minimum of det J / (2 x straight area) is recorded;
- P-4 folding: annulus 1..1.05 with one radial and 3 angular divisions, both circles curved, is refused
  ("folds its triangle") and its lattice has a point with det J <= 0;
- P-5 (report only): the coax with n = 1 and 3 angular divisions: accepted or refused, and its minimum.
"""
import numpy as np
import pytest

from galerkin import Mesh, annulus_mesh, solve_electrostatics
from galerkin import _electrostatics_p2 as p2

COAX = {"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 3.0)}


def coax(n, n_theta=None, outer=3.0):
    return annulus_mesh(1.0, outer, n, 4*n if n_theta is None else n_theta)


def sphere_capacitor(n, a=1.0, b=3.0):
    """The registered half annulus in (r, z): rho_i = a + (b - a) i/n, theta_j = -pi/2 + pi j/m (m = 2n, ends
    included), node i (m + 1) + j, quads split [n(i,j), n(i,j+1), n(i+1,j+1)], [n(i,j), n(i+1,j+1), n(i+1,j)];
    r = 0 exactly on the axis."""
    m = 2*n
    rho = a + (b - a)*np.arange(n + 1)/n
    theta = -np.pi/2 + np.pi*np.arange(m + 1)/m
    R, TH = np.meshgrid(rho, theta, indexing="ij")
    r, z = R*np.cos(TH), R*np.sin(TH)
    r[:, 0] = r[:, -1] = 0.0
    nodes = np.column_stack([r.ravel(), z.ravel()])

    def nid(i, j):
        return i*(m + 1) + j
    tris = []
    for i in range(n):
        for j in range(m):
            tris += [[nid(i, j), nid(i, j + 1), nid(i + 1, j + 1)], [nid(i, j), nid(i + 1, j + 1), nid(i + 1, j)]]
    edges = {"inner": [[nid(0, j), nid(0, j + 1)] for j in range(m)],
             "outer": [[nid(n, j), nid(n, j + 1)] for j in range(m)],
             "axis": [[nid(i, 0), nid(i + 1, 0)] for i in range(n)] + [[nid(i, m), nid(i + 1, m)] for i in range(n)]}
    boundary = {tag: np.unique(np.asarray(e)) for tag, e in edges.items()}
    return Mesh(nodes, np.asarray(tris), boundary, {tag: np.asarray(e) for tag, e in edges.items()})


SPHERE = {"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 3.0)}


def dof_points(mesh, space):
    """(size, 2) the geometric position of every dof: the nodes, then the edge midpoints (curved ones moved)."""
    nodes = np.asarray(mesh.nodes)
    points = np.concatenate([nodes, nodes[space.edges].mean(axis=1)])
    for dof, point in (space.moved or {}).items():
        points[dof] = point
    return points


def patch(mesh, curves, field, gradient, axisymmetric, dirichlet_tags):
    space = p2.curve(p2.space(mesh), mesh, curves)
    local = p2.stiffness_of(mesh, space, axisymmetric)
    size = space.size
    rows = np.repeat(space.cells, 6, axis=1).ravel()
    cols = np.tile(space.cells, (1, 6)).ravel()
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve
    K = sp.csr_matrix((local.ravel(), (rows, cols)), shape=(size, size))
    points = dof_points(mesh, space)
    exact = field(points)
    fixed = np.zeros(size, dtype=bool)
    for tag in dirichlet_tags:
        e = np.sort(np.asarray(mesh.boundary_edges[tag]), axis=1)
        fixed[np.unique(e)] = True
        fixed[[space.edge_dof[(int(a), int(b))] for a, b in e]] = True
    free = np.flatnonzero(~fixed)
    u = exact.copy()
    u[free] = spsolve(K[free][:, free].tocsc(), -K[free][:, fixed] @ exact[fixed])
    value_error = float(np.max(np.abs(u - exact))/np.max(np.abs(exact)))
    grad = p2.gradient_of(mesh, space, u)
    gradient_error = float(np.max(np.hypot(*(grad - np.asarray(gradient)).T))/np.hypot(*gradient))
    return value_error, gradient_error


@pytest.mark.parametrize("n", [2, 4, 8])
def test_p1_planar_patch(n, record_property):
    values, gradients = patch(coax(n), COAX, lambda p: 0.3 + 1.7*p[:, 0] - 0.9*p[:, 1], (1.7, -0.9), False,
                              ("inner", "outer"))
    record_property(f"p1_n{n}", [values, gradients])
    assert values <= 1e-11 and gradients <= 1e-10


@pytest.mark.parametrize("n", [2, 4, 8])
def test_p2_axisymmetric_patch(n, record_property):
    values, gradients = patch(sphere_capacitor(n), SPHERE, lambda p: 0.4 + 1.3*p[:, 1], (0.0, 1.3), True,
                              ("inner", "outer"))
    record_property(f"p2_n{n}", [values, gradients])
    assert values <= 1e-11 and gradients <= 1e-10


def lattice_det_ratio(mesh, curves):
    """min over triangles and the 231-point lattice of det J / (2 x straight area), and the per-mesh minimum."""
    space = p2.space(mesh)
    moved = p2.curved_midpoints(mesh, space, curves)
    X = p2.element_nodes(mesh, space, moved)
    k = 20
    bary = np.array([(1 - (i + j)/k, i/k, j/k) for i in range(k + 1) for j in range(k + 1 - i)])
    assert len(bary) == 231
    ref = p2._reference_gradients(bary)
    J = np.einsum("tka,qkb->tqab", X, ref)
    det = J[..., 0, 0]*J[..., 1, 1] - J[..., 0, 1]*J[..., 1, 0]
    v = X[:, :3]
    straight = (v[:, 1, 0] - v[:, 0, 0])*(v[:, 2, 1] - v[:, 0, 1]) - (v[:, 1, 1] - v[:, 0, 1])*(v[:, 2, 0] - v[:, 0, 0])
    return float(np.min(det/straight[:, None]))


@pytest.mark.parametrize("n", [2, 4, 8, 16])
def test_p3_jacobian_positive_on_the_lattice(n, record_property):
    ratios = [lattice_det_ratio(coax(n), COAX), lattice_det_ratio(sphere_capacitor(n), SPHERE)]
    record_property(f"p3_n{n}", ratios)
    assert min(ratios) > 0


def test_p4_a_folded_triangle_is_refused():
    mesh = coax(1, 3, outer=1.05)
    with pytest.raises(ValueError, match="folds its triangle"):
        solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"in": (mesh.boundary["inner"], 1.0)},
                             ground=mesh.boundary["outer"], element_order=2,
                             curved_edges={"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 1.05)})
    assert lattice_det_ratio(mesh, {"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 1.05)}) <= 0


def test_p5_report_the_coarsest_coax(record_property):
    mesh = coax(1, 3)
    try:
        solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"in": (mesh.boundary["inner"], 1.0)},
                             ground=mesh.boundary["outer"], element_order=2, curved_edges=COAX)
        outcome = "accepted"
    except ValueError as exc:
        outcome = f"refused: {exc}"
    record_property("p5", [outcome, lattice_det_ratio(mesh, COAX)])
