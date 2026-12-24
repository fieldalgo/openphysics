# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Element matrices of 8- and 27-node hexahedra (package-private, consistent units).

Every cell has the trilinear geometry of its eight corners. Heat uses the 8- or 27-node Lagrange basis with
2 x 2 x 2 or 3 x 3 x 3 Gauss points. The elastic elements add what keeps them from locking:

- 8 nodes: the three incompatible displacement modes ``1 - xi_k^2`` per component, whose gradients are taken with
  the centre Jacobian and scaled by ``det J0 / det J`` (so that constant stress does no work on them, the patch
  test), and three volumetric strains ``(det J0 / det J) xi_i xi_j I``. The twelve are eliminated cell by cell.
- 27 nodes: the dilatation is replaced in the lambda term by its L2 projection on {1, x, y, z} of the cell. The basis
  must be linear in the global coordinates: one linear in the cell's own coordinates does not contain them on a cell
  that is not a parallelepiped, and the quadratic patch test then fails.
"""
from dataclasses import dataclass

import numpy as np
from scipy import sparse

# Corner order of VTK and Gmsh: the bottom face 0-1-2-3, then the top face 4-5-6-7 above it.
CORNERS = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
                    (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)])
# Outward-wound corner faces, in VTK's order -x, +x, -y, +y, -z, +z.
FACES = np.array([(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)])
EDGES = np.array([(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)])
# Reference positions of the 27 nodes: corners, edge midpoints, face centres, the cell centre (VTK's order).
LATTICE = np.vstack([CORNERS, CORNERS[EDGES].sum(axis=1) // 2, CORNERS[FACES].sum(axis=1) // 4, np.zeros((1, 3), int)])
QUAD_CORNERS = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1)])
QUAD_LATTICE = np.vstack([QUAD_CORNERS, [(0, -1), (1, 0), (0, 1), (-1, 0)], [(0, 0)]])

#: matrix entries handled at a time
_CHUNK_ENTRIES = 1 << 22


def gauss(count, dimension):
    """Tensor Gauss-Legendre points (Q, dimension) and weights on [-1, 1]^dimension."""
    x, w = np.polynomial.legendre.leggauss(count)
    points = np.stack(np.meshgrid(*[x] * dimension, indexing="ij"), axis=-1).reshape(-1, dimension)
    weights = w
    for _ in range(dimension - 1):
        weights = np.multiply.outer(weights, w)
    return points, weights.ravel()


def lagrange(points, lattice, order):
    """Values (Q, n) and reference gradients (Q, n, d) of the tensor Lagrange basis at the ``lattice`` nodes."""
    p = points[:, None, :]
    at = lattice[None, :, :]
    if order == 1:
        value, slope = (1 + p * at) / 2, np.broadcast_to(at / 2, (len(points),) + lattice.shape)
    else:
        value = np.where(at == 0, 1 - p * p, p * (p + at) / 2)
        slope = np.where(at == 0, -2 * p, p + at / 2)
    d = lattice.shape[1]
    gradient = np.stack([np.prod([slope[..., k] if k == c else value[..., k] for k in range(d)], axis=0)
                         for c in range(d)], axis=-1)
    return value.prod(axis=-1), gradient


def jacobians(corners, points):
    """(E, Q, 3, 3) Jacobians d x_c / d xi_k, as [k, c], of cells with corner coordinates (E, 8, 3)."""
    _, slope = lagrange(points, CORNERS, 1)
    relative = corners - corners[:, :1]              # translations cancel before the products
    return np.einsum("qak,eac->eqkc", slope, relative, optimize=True)


def chunks(count, nodes_per_cell, components):
    step = max(1, _CHUNK_ENTRIES // (nodes_per_cell * components) ** 2)
    return [slice(start, min(start + step, count)) for start in range(0, count, step)]


class Rule:
    """The basis of one element order tabulated at its Gauss points."""

    def __init__(self, order):
        self.order = order
        self.points, self.weights = gauss(order + 1, 3)
        self.value, self.slope = lagrange(self.points, CORNERS if order == 1 else LATTICE, order)
        # values at the Gauss points -> the eight corners, by the trilinear field nearest to them: the interpolant of the
        # 2 x 2 x 2 points; with 3 x 3 x 3 it gives a quadratic field its values at the 2 x 2 x 2 points, the accurate ones
        linear = lagrange(self.points, CORNERS, 1)[0]
        weighted = linear.T * self.weights
        self.to_corners = np.linalg.solve(weighted @ linear, weighted)

    def geometry(self, corners):
        """Physical gradients (E, Q, n, 3), weights times det J (E, Q) and det J (E, Q)."""
        jacobian = jacobians(corners, self.points)
        determinant = np.linalg.det(jacobian)
        gradients = np.einsum("qak,eqck->eqac", self.slope, np.linalg.inv(jacobian), optimize=True)
        return gradients, determinant * self.weights, determinant


def _add(one, two):
    """``one + two`` with every stored entry of both, also where the sum is exactly zero, which SciPy's own sum leaves out.

    Boxes give such zeros. Without them the three unknowns of a node no longer couple to the same nodes, the minimum-degree
    order does not keep them together, and the factors fill about twice as much."""
    one, two = one.tocoo(), two.tocoo()
    return sparse.coo_matrix((np.concatenate([one.data, two.data]), (np.concatenate([one.row, two.row]), np.concatenate([one.col, two.col]))),
                             shape=one.shape).tocsr()


def _merge(parts):
    """Sum of sparse matrices, neighbours first, so that no list of every element entry is held."""
    while len(parts) > 1:
        parts = [_add(parts[i], parts[i + 1]) if i + 1 < len(parts) else parts[i] for i in range(0, len(parts), 2)]
    return parts[0]


def assembled_blocks(cells, blocks, components, num_nodes):
    dofs = (components * cells[:, :, None] + np.arange(components)).reshape(len(cells), -1)
    size = dofs.shape[1]
    return sparse.coo_matrix((blocks.ravel(), (np.repeat(dofs, size, axis=1).ravel(), np.tile(dofs, (1, size)).ravel())),
                             shape=(components * num_nodes,) * 2).tocsr()


def assemble(cells, corners, num_nodes, components, block):
    """CSR sum over the cells of ``block(cell slice, corner coordinates)``, a chunk of cells at a time."""
    parts = [assembled_blocks(cells[part], block(part, corners[part]), components, num_nodes)
             for part in chunks(len(cells), cells.shape[1], components)]
    return _merge(parts)


def mass_blocks(order, corners, density):
    """(E, n, n) consistent scalar masses; order + 2 Gauss points a direction integrate them exactly on these cells."""
    points, weights = gauss(order + 2, 3)
    value = lagrange(points, CORNERS if order == 1 else LATTICE, order)[0]
    weighted = np.linalg.det(jacobians(corners, points)) * weights * density[:, None]
    rows = np.sqrt(weighted)[..., None] * value
    return np.matmul(rows.transpose(0, 2, 1), rows)


def conduction_blocks(rule, corners, conductivity):
    gradients, weights, _ = rule.geometry(corners)
    scaled = np.sqrt(weights * conductivity[:, None])[..., None, None] * gradients
    rows = scaled.transpose(0, 1, 3, 2).reshape(len(corners), -1, gradients.shape[2])
    return np.matmul(rows.transpose(0, 2, 1), rows)


@dataclass(frozen=True)
class FreeExpansion:
    """Thermal strain at the Gauss points, what the lambda term uses of it (E, Q), its load on the cell's nodal
    displacements (E, k) and the internal unknowns it causes alone (E, 12), None for 27 nodes."""
    strain: np.ndarray
    dilatation: np.ndarray
    load: np.ndarray
    internal: np.ndarray | None


class ElasticCells:
    """One chunk of elastic cells: the strain operator with the internal modes and the stiffness before elimination.

    ``stiffness`` is ordered node displacements, incompatible displacements, volumetric strains. ``external`` counts
    the first. ``strain_stress`` evaluates what the element itself uses at its Gauss points."""

    def __init__(self, rule, corners, shear, lame):
        gradients, self.weights, determinant = rule.geometry(corners)
        count, self.shear, self.lame, self.value = len(corners), shear, lame, rule.value
        self.external = 3 * gradients.shape[2]
        centre = jacobians(corners, np.zeros((1, 3)))[:, 0]
        inverse, points = np.linalg.inv(centre), rule.points
        self.volumetric = self.projection = None
        if rule.order == 1:
            ratio = np.linalg.det(centre)[:, None] / determinant
            slopes = np.zeros((len(points), 3, 3))
            slopes[:, range(3), range(3)] = -2 * points
            modes = np.einsum("qak,eck->eqac", slopes, inverse) * ratio[..., None, None]
            gradients = np.concatenate([gradients, modes], axis=2)
        self.gradients, n = gradients, gradients.shape[2]
        rows = (np.sqrt(self.weights)[..., None, None] * gradients).reshape(count, len(points), 3 * n)
        products = np.matmul(rows.transpose(0, 2, 1), rows).reshape(count, n, 3, n, 3)
        matrix = shear[:, None, None, None, None] * products.transpose(0, 1, 4, 3, 2)
        dots = np.einsum("eaibi->eab", products)
        for axis in range(3):
            matrix[:, :, axis, :, axis] += shear[:, None, None] * dots
        if rule.order == 1:
            matrix = (matrix + lame[:, None, None, None, None] * products).reshape(count, 3 * n, 3 * n)
            # The strains are divided by the cell size, so that all internal unknowns are displacements.
            size = np.cbrt(np.linalg.det(centre))[:, None]
            products = points[:, [0, 1, 2]] * points[:, [1, 2, 0]]
            self.volumetric = products[None] * (ratio / size)[..., None]
            bulk = 3 * lame + 2 * shear
            weighted = self.weights[..., None] * self.volumetric
            coupling = bulk[:, None, None] * np.matmul(weighted.transpose(0, 2, 1),
                                                       gradients.reshape(count, len(points), 3 * n))
            own = 3 * bulk[:, None, None] * np.matmul(weighted.transpose(0, 2, 1), self.volumetric)
            matrix = np.block([[matrix, coupling.transpose(0, 2, 1)], [coupling, own]])
        else:
            # {1, x, y, z} written as {1, J0^-1 (x - x_centre)}: the same space, well conditioned for thin cells.
            shape = lagrange(points, CORNERS, 1)[0]
            position = np.einsum("qa,eac->eqc", shape, corners - corners.mean(axis=1, keepdims=True))
            basis = np.concatenate([np.ones((count, len(points), 1)), np.einsum("eqc,eck->eqk", position, inverse)], axis=2)
            weighted = (self.weights[..., None] * basis).transpose(0, 2, 1)
            moments = np.matmul(weighted, gradients.reshape(count, len(points), 3 * n))
            coefficients = np.linalg.solve(np.matmul(weighted, basis), moments)
            self.projection = basis, coefficients
            matrix = (matrix.reshape(count, 3 * n, 3 * n)
                      + lame[:, None, None] * np.matmul(moments.transpose(0, 2, 1), coefficients))
        self.stiffness = (matrix + matrix.transpose(0, 2, 1)) / 2

    def condensed(self):
        k = self.external
        if self.stiffness.shape[1] == k:
            return self.stiffness
        outer = self.stiffness[:, :k, k:]
        block = self.stiffness[:, :k, :k] - np.matmul(outer, np.linalg.solve(self.stiffness[:, k:, k:],
                                                                            outer.transpose(0, 2, 1)))
        return (block + block.transpose(0, 2, 1)) / 2

    def thermal(self, nodal):
        """The free expansion of cells whose nodes have the thermal strain ``nodal`` (E, n), a ``FreeExpansion``.

        It is interpolated to the Gauss points, not averaged: a mean would leave stress in a cell that bends freely
        under a temperature gradient. Its load also acts on the internal modes, which are eliminated with it."""
        strain = nodal @ self.value.T
        count, n = len(strain), self.gradients.shape[2]
        flat = self.gradients.reshape(count, -1, 3 * n)
        weighted, dilatation = self.weights * strain, strain
        if self.projection is None:
            bulk = 3 * self.lame + 2 * self.shear
            load = bulk[:, None] * np.matmul(weighted[:, None], flat)[:, 0]
            extra = 3 * bulk[:, None] * np.matmul(weighted[:, None], self.volumetric)[:, 0]
            load = np.concatenate([load, extra], axis=1)
        else:
            # The lambda term sees the projected dilatation, so it is given the projected expansion.
            basis, coefficients = self.projection
            moments = np.matmul(weighted[:, None], basis)
            gram = np.matmul((self.weights[..., None] * basis).transpose(0, 2, 1), basis)
            dilatation = np.matmul(basis, np.linalg.solve(gram, moments.transpose(0, 2, 1)))[..., 0]
            load = (2 * self.shear[:, None] * np.matmul(weighted[:, None], flat)[:, 0]
                    + 3 * self.lame[:, None] * np.matmul(moments, coefficients)[:, 0])
        k, inner = self.external, None
        external = load[:, :k]
        if load.shape[1] > k:
            inner = np.linalg.solve(self.stiffness[:, k:, k:], load[:, k:, None])
            external = external - np.matmul(self.stiffness[:, :k, k:], inner)[..., 0]
            inner = inner[..., 0]
        return FreeExpansion(strain, dilatation, external, inner)

    def strain_stress(self, displacement, expansion=None):
        """Strain and stress (E, Q, 3, 3) of cell displacements (E, n, 3); with ``expansion`` (``thermal``) the strain
        is the total one and the stress that of total minus free strain."""
        if expansion is not None:
            strain, stress = self._strain_stress(displacement, expansion.internal)
            free = (2 * self.shear[:, None] * expansion.strain + 3 * self.lame[:, None] * expansion.dilatation)
            return strain, stress - free[..., None, None] * np.eye(3)
        return self._strain_stress(displacement, None)

    def quadratic_strain(self, displacement):
        """The strain (E, Q, 3, 3) that linear theory drops, half of grad u . grad u^T with the incompatible modes in u."""
        _, modes = self._unknowns(displacement, None)
        gradient = np.einsum("eqai,eac->eqic", self.gradients, modes, optimize=True)
        return np.einsum("eqik,eqjk->eqij", gradient, gradient) / 2

    def dilatation(self, strain):
        """What the lambda term uses of the trace of a strain that is not a displacement's: its projection for 27 nodes."""
        trace = np.trace(strain, axis1=2, axis2=3)
        if self.projection is None:
            return trace
        basis = self.projection[0]
        weighted = (self.weights[..., None] * basis).transpose(0, 2, 1)
        return np.matmul(basis, np.linalg.solve(np.matmul(weighted, basis), np.matmul(weighted, trace[..., None])))[..., 0]

    def initial(self, strain):
        """``(load (E, k), internal (E, 12) or None)`` of a strain (E, Q, 3, 3) that the cells have without stress: ``thermal``
        for any symmetric tensor."""
        count, n = len(strain), self.gradients.shape[2]
        stress = 2 * self.shear[:, None, None, None] * strain
        load = np.einsum("eq,eqij,eqaj->eai", self.weights, stress, self.gradients, optimize=True).reshape(count, 3 * n)
        trace = np.trace(strain, axis1=2, axis2=3)
        if self.projection is None:
            flat = self.gradients.reshape(count, -1, 3 * n)
            load = load + self.lame[:, None] * np.matmul((self.weights * trace)[:, None], flat)[:, 0]
            extra = (3 * self.lame + 2 * self.shear)[:, None] * np.matmul((self.weights * trace)[:, None], self.volumetric)[:, 0]
            load = np.concatenate([load, extra], axis=1)
        else:
            basis, coefficients = self.projection
            load = load + self.lame[:, None] * np.matmul(np.matmul((self.weights * trace)[:, None], basis), coefficients)[:, 0]
        k = self.external
        if load.shape[1] == k:
            return load, None
        inner = np.linalg.solve(self.stiffness[:, k:, k:], load[:, k:, None])
        return load[:, :k] - np.matmul(self.stiffness[:, :k, k:], inner)[..., 0], inner[..., 0]

    def work(self, first, second):
        """(E,) J: the integral of the stress of one strain, ``(strain, dilatation)``, over another."""
        return ((self.weights * (2 * self.shear[:, None] * np.einsum("eqij,eqij->eq", first[0], second[0])
                                 + self.lame[:, None] * first[1] * second[1])).sum(axis=1))

    def tensors(self, displacement, internal=None):
        """``(strain, dilatation)`` of cell displacements for ``work``: the strain of the shear term and what the lambda term
        uses of its trace."""
        unknowns, modes = self._unknowns(displacement, internal)
        gradient = np.einsum("eqai,eac->eqci", self.gradients, modes, optimize=True)
        strain = (gradient + gradient.transpose(0, 1, 3, 2)) / 2
        if self.volumetric is not None:
            strain = strain + np.einsum("eqm,em->eq", self.volumetric, unknowns[:, modes.shape[1] * 3:])[..., None, None] * np.eye(3)
        if self.projection is None:
            return strain, np.trace(strain, axis1=2, axis2=3)
        basis, coefficients = self.projection
        return strain, np.einsum("eqm,emk,ek->eq", basis, coefficients, unknowns, optimize=True)

    def nodal_forces(self, stress):
        """Forces (E, n, 3) on the nodes that balance ``stress`` (E, Q, 3, 3) of ``strain_stress``: with the internal
        modes and the projection in that stress, they are the eliminated stiffness times the displacements."""
        nodes = self.external // 3
        return np.einsum("eq,eqij,eqaj->eai", self.weights, stress, self.gradients[:, :, :nodes], optimize=True)

    def _unknowns(self, displacement, internal):
        """All unknowns (E, k + 12 | k) of the cells, the eliminated ones found again, and those with a gradient (E, n, 3)."""
        # A rigid translation is removed first: it has no strain and can be far larger than what has.
        relative = displacement - displacement[:, :1]
        k, n = self.external, self.gradients.shape[2]
        unknowns = relative.reshape(len(relative), k)
        if self.stiffness.shape[1] > k:
            load = np.matmul(self.stiffness[:, k:, :k], unknowns[..., None])
            modes = -np.linalg.solve(self.stiffness[:, k:, k:], load)[..., 0]
            unknowns = np.concatenate([unknowns, modes if internal is None else modes + internal], axis=1)
        return unknowns, unknowns[:, :3 * n].reshape(len(relative), n, 3)

    def _strain_stress(self, displacement, internal):
        unknowns, modes = self._unknowns(displacement, internal)
        n = self.gradients.shape[2]
        gradient = np.einsum("eqai,eac->eqci", self.gradients, modes, optimize=True)
        strain = (gradient + gradient.transpose(0, 1, 3, 2)) / 2
        identity = np.eye(3)
        if self.volumetric is not None:
            strain = strain + np.einsum("eqm,em->eq", self.volumetric, unknowns[:, 3 * n:])[..., None, None] * identity
        dilatation = np.trace(strain, axis1=2, axis2=3)
        if self.projection is not None:
            basis, coefficients = self.projection
            projected = np.einsum("eqm,emk,ek->eq", basis, coefficients, unknowns, optimize=True)
            strain = strain + ((projected - dilatation) / 3)[..., None, None] * identity
            deviator = strain - (projected / 3)[..., None, None] * identity
            # the element's shear term acts on the unprojected dilatation
            stress = 2 * self.shear[:, None, None, None] * (deviator + (dilatation / 3)[..., None, None] * identity)
            return strain, stress + (self.lame[:, None] * projected)[..., None, None] * identity
        stress = 2 * self.shear[:, None, None, None] * strain
        return strain, stress + (self.lame[:, None] * dilatation)[..., None, None] * identity


def corner_slopes(corners, values):
    """Displacement gradients (E, 8, 3, 3) at the corners of cells from their corner displacements (E, 8, 3)."""
    slope = lagrange(CORNERS, CORNERS, 1)[1]
    inverse = np.linalg.inv(jacobians(corners, CORNERS))
    return np.einsum("eai,qak,eqck->eqic", values, slope, inverse, optimize=True)


def neighbours(cells, order):
    """(P, 2) node pairs next to each other on the reference lattice of a cell, each once."""
    lattice = CORNERS if order == 1 else LATTICE
    apart = np.abs(lattice[:, None] - lattice[None]).sum(axis=2)
    a, b = np.nonzero(np.triu(apart == (2 if order == 1 else 1)))
    return np.unique(np.sort(cells[:, np.column_stack([a, b])].reshape(-1, 2), axis=1), axis=0)


def bending_distortion(corners):
    """(E,) the larger of ``|c_ij . J_i| / |J_j|^2`` over ordered pairs of reference directions.

    ``J_i`` is a column of the centre Jacobian and ``c_ij`` the ``xi_i xi_j`` coefficient of the geometry: how far
    opposite edges along ``i`` differ over ``j``, times the cell's length along ``i`` over its thickness along ``j``.
    Zero for a parallelepiped. A warped face, ``c_ij`` normal to both directions, is not counted."""
    relative = corners - corners[:, :1]
    columns = [np.einsum("a,eac->ec", CORNERS[:, i], relative) / 8 for i in range(3)]
    worst = np.zeros(len(corners))
    for i in range(3):
        for j in range(3):
            if i != j:
                twist = np.einsum("a,eac->ec", CORNERS[:, i] * CORNERS[:, j], relative) / 8
                worst = np.maximum(worst, np.abs((twist * columns[i]).sum(axis=1)) / (columns[j] ** 2).sum(axis=1))
    return worst


def face_samples(nodes, faces):
    """Basis (Q, n), points (F, Q, 3), unit normals (F, Q, 3) and area weights (F, Q) of (F, 4) or (F, 9) faces."""
    points, weights = gauss(4, 2)
    order = 1 if faces.shape[1] == 4 else 2
    value = lagrange(points, QUAD_CORNERS if order == 1 else QUAD_LATTICE, order)[0]
    shape, slope = lagrange(points, QUAD_CORNERS, 1)
    corners = nodes[faces[:, :4]]
    tangent = np.einsum("qak,fac->fqkc", slope, corners - corners[:, :1], optimize=True)
    normal = np.cross(tangent[:, :, 0], tangent[:, :, 1])
    area = np.linalg.norm(normal, axis=2)
    return value, np.einsum("qa,fac->fqc", shape, corners), normal / area[..., None], area * weights
