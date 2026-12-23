# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Ten-node tetrahedra whose edges may be curved: the edge nodes are given, not taken at the midpoints."""
import functools
import itertools
import math

import numpy as np

from .core.checks import readonly_copy
from .core.quadrature import triangle_symmetric_rule
from .quadratic_mesh3d import QuadraticMesh3D, TET10_EDGES

__all__ = ["CurvedMesh3D"]

_CHUNK = 256
# the degree of the rule of every face integral: exact for the area vector times two shape functions of a flat face
FACE_DEGREE = 6
# d(barycentric k) / d(xi, eta, zeta) of the reference tetrahedron: x = p0 + xi (p1 - p0) + ...
_REFERENCE = np.vstack((-np.ones(3), np.eye(3)))

# The Jacobian determinant of a ten-node map is a cubic: 20 values on this lattice fix it, and with it its 20
# Bernstein coefficients. The determinant lies in the range of the coefficients over the whole tetrahedron, so
# positive coefficients prove that the element nowhere folds.
_LATTICE = np.array([p for p in itertools.product(range(4), repeat=4) if sum(p) == 3])


def _bernstein(points):
    factor = np.array([math.factorial(3) / math.prod(map(math.factorial, p)) for p in _LATTICE.tolist()])
    return factor * np.prod(points[:, None, :] ** _LATTICE[None], axis=2)


# The three tables below are made at their first use: at import, their linear algebra would make the BLAS library take
# its buffers (32 MB) in every process that imports galerkin.
@functools.cache
def _to_bernstein():
    return np.linalg.inv(_bernstein(_LATTICE / 3))


@functools.cache
def _load_moments():
    """(10, 20): the integral over the reference tetrahedron of shape function a times Bernstein cubic k, exact."""
    def monomial(power):
        return math.prod(map(math.factorial, power)) / math.factorial(sum(power) + 3)

    unit = np.eye(4, dtype=int)
    # lambda_i (2 lambda_i - 1) = lambda_i^2 - sum over j != i of lambda_i lambda_j, since the four sum to 1
    shapes = [[(1.0 if i == j else -1.0, unit[i] + unit[j]) for j in range(4)] for i in range(4)]
    shapes += [[(4.0, unit[i] + unit[j])] for i, j in TET10_EDGES]
    out = np.empty((10, 20))
    for a, terms in enumerate(shapes):
        for k, power in enumerate(_LATTICE):
            scale = math.factorial(3) / math.prod(map(math.factorial, power.tolist()))
            out[a, k] = scale * math.fsum(c * monomial((q + power).tolist()) for c, q in terms)
    return out


def shape_derivatives(barycentric):
    """(Q, 10, 3) derivatives of the ten shape functions along the reference coordinates."""
    start, end = TET10_EDGES.T
    deriv = np.zeros((len(barycentric), 10, 4))
    deriv[:, np.arange(4), np.arange(4)] = 4 * barycentric - 1
    deriv[:, np.arange(4, 10), start] = 4 * barycentric[:, end]
    deriv[:, np.arange(4, 10), end] = 4 * barycentric[:, start]
    return deriv @ _REFERENCE


@functools.cache
def _lattice_derivatives():
    return shape_derivatives(_LATTICE / 3)


def face_shapes(barycentric):
    """(Q, 6) values and (Q, 6, 2) derivatives of the six-node triangle's shape functions."""
    lam = barycentric
    pairs = TET10_EDGES[:3]
    values = np.column_stack((lam * (2 * lam - 1), 4 * lam[:, pairs[:, 0]] * lam[:, pairs[:, 1]]))
    deriv = np.zeros((len(lam), 6, 3))
    deriv[:, np.arange(3), np.arange(3)] = 4 * lam - 1
    deriv[:, np.arange(3, 6), pairs[:, 0]] = 4 * lam[:, pairs[:, 1]]
    deriv[:, np.arange(3, 6), pairs[:, 1]] = 4 * lam[:, pairs[:, 0]]
    return values, deriv @ np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])


class CurvedMesh3D:
    """A ten-node mesh whose edge nodes lie where they are given, so that its edges and faces can follow a curved body.

    The numbering is that of ``QuadraticMesh3D``: the vertices, then one node per edge in the order of ``edges``, and
    the same local order in tetrahedra and faces. The geometry is isoparametric: positions, like the solution, are the
    ten shape functions times the nodes. It is a type of its own, and no ``QuadraticMesh3D``, because most solvers of
    ten-node meshes integrate straight-sided elements; those refuse it. ``solve_elasticity_3d``,
    ``solve_thermoelasticity_3d`` and ``solve_steady_heat_3d(..., element_order=2)`` take it.

    Every element is proved not to fold anywhere when the mesh is made (the 20 Bernstein coefficients of its Jacobian
    determinant are positive), else ``ValueError``.
    """

    def __init__(self, quadratic, edge_nodes):
        """``quadratic``: the straight-sided ``QuadraticMesh3D``; ``edge_nodes`` (E, 3) in metres, one position per
        row of its ``edges``."""
        if not isinstance(quadratic, QuadraticMesh3D):
            raise TypeError("CurvedMesh3D requires a galerkin.QuadraticMesh3D")
        given = np.asarray(edge_nodes)
        if given.shape != (len(quadratic.edges), 3) or given.dtype.kind not in "fiu" or not np.isfinite(given).all():
            raise ValueError(f"edge_nodes must be finite with shape ({len(quadratic.edges)}, 3), one row per edge")
        self.linear_mesh = quadratic.linear_mesh
        self.edges, self.tets = quadratic.edges, quadratic.tets
        self.tagged_faces, self.boundary = quadratic.tagged_faces, quadratic.boundary
        self.lift_faces = quadratic.lift_faces
        self.nodes = readonly_copy(np.vstack((quadratic.linear_mesh.nodes, given.astype(float))))
        self._jacobian = readonly_copy(jacobian_coefficients(self.nodes, self.tets))
        folded = np.flatnonzero(~(self._jacobian > 0).all(axis=1))
        if len(folded):
            raise ValueError(f"{len(folded)} curved tetrahedra are not proved free of folds (the first is {folded[0]}): "
                             "move their nodes, or keep their edges straight")

    @property
    def num_nodes(self) -> int:
        """Number of vertex and edge nodes."""
        return len(self.nodes)

    @property
    def num_tets(self) -> int:
        """Number of tetrahedra."""
        return len(self.tets)

    def volumes(self):
        """(T,) volumes in m^3 of the curved tetrahedra, exact for their quadratic maps."""
        return self._jacobian.mean(axis=1) / 6

    def shape_volumes(self):
        """(T, 10) integrals of the ten shape functions over each curved tetrahedron (m^3), exact."""
        return self._jacobian @ _load_moments().T

    def face_shape_areas(self, triangles):
        """(F, 6) integrals in m^2 of the six shape functions over the curved six-node ``triangles`` (F, 6), numbered as
        ``lift_faces`` gives them; a row sums to the face's area."""
        shape, measure = self._face_measure(triangles)
        return measure @ shape

    def face_shape_products(self, triangles):
        """(F, 6, 6) integrals in m^2 of the products of two shape functions over the curved six-node ``triangles``."""
        shape, measure = self._face_measure(triangles)
        return np.einsum("fq,qi,qj->fij", measure, shape, shape)

    def face_area_vectors(self, triangles):
        """(F, 3) integrals in m^2 of the unit normal, along the winding, over the curved six-node ``triangles``, exact."""
        bary, weights = triangle_symmetric_rule(FACE_DEGREE)
        return np.einsum("q,fqi->fi", weights, self._face_points(np.asarray(triangles), bary)[1])

    def _face_measure(self, triangles):
        bary, weights = triangle_symmetric_rule(FACE_DEGREE)
        return face_shapes(bary)[0], weights * np.linalg.norm(self._face_points(np.asarray(triangles), bary)[1], axis=2)

    def _gradients(self, selected, derivatives):
        """Gradients (t, Q, 10, 3) of the shape functions and the Jacobian determinant (t, Q) of the tetrahedra
        ``selected``, at the points of ``derivatives`` (``shape_derivatives``)."""
        jacobian = np.einsum("tni,qnj->tqij", self.nodes[self.tets[selected]], derivatives)
        return derivatives @ np.linalg.inv(jacobian), np.linalg.det(jacobian)

    def _face_points(self, faces, barycentric):
        """Points (F, Q, 3) of the six-node ``faces`` (F, 6), and their area vectors (F, Q, 3): twice the area per
        unit of a rule whose weights sum to 1 over the triangle, along the normal of the faces' winding."""
        values, deriv = face_shapes(barycentric)
        nodes = self.nodes[faces]
        tangent = np.einsum("fni,qnj->fqij", nodes, deriv)
        return np.einsum("qn,fni->fqi", values, nodes), np.cross(tangent[..., 0], tangent[..., 1]) / 2


def jacobian_coefficients(nodes, tets):
    """(T, 20) Bernstein coefficients of each ten-node tetrahedron's Jacobian determinant."""
    out = np.empty((len(tets), 20))
    for first in range(0, len(tets), _CHUNK):
        s = slice(first, first + _CHUNK)
        jacobian = np.einsum("tni,qnj->tqij", nodes[tets[s]], _lattice_derivatives())
        out[s] = np.linalg.det(jacobian) @ _to_bernstein().T
    return out
