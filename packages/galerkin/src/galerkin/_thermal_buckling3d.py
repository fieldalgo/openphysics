# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether a heated or cooled solid buckles before it reaches its temperature (internal; ``galerkin.kernels``).

``thin_parts`` looks for thin parts under compression, without a solve; ``thermal_buckling`` finds the factor of the temperature
change at which the solid first buckles, on ten-node tetrahedra whatever elements the caller solved with: linear ones are 4 to
100 times too stiff in the bending of a thin strip.
"""
from dataclasses import dataclass, replace
import math

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh

from . import _anisotropic3d
from ._elimination import DEFINITE_COUPLINGS, node_factor_counts, of_components
from ._quadratic_bulk3d import QuadraticBulk
from ._tetra_materials import region_property
from .buckling3d import D14, N14, NoPositive, definite_factor, geometric_stiffness, largest_theta
from .core.solve import out_of_memory, splu
from .mesh3d import Mesh3D, sorted_triple
from .quadratic_mesh3d import TET10_EDGES, QuadraticMesh3D

__all__ = ["BucklingTooLarge", "ThermalBuckling", "ThinPart", "thermal_buckling", "thin_parts"]

#: a strain of LEAST_COEFFICIENT (thickness / length)^2 buckles no part. A strip with pinned ends takes pi^2 / 12 = 0.82 and one
#: with clamped ends pi^2 / 3, where the length is the strip's; the margin is for a compression that is uneven
LEAST_COEFFICIENT = 0.5
CLAMPED_COEFFICIENT = math.pi**2 / 3
#: the start of a ray on its face: off the centroid, from which a ray in a structured mesh runs along faces and edges
RAY_START = np.array([0.31, 0.33, 0.36])
#: the largest system that is factored, in displacement unknowns and in the numbers a factorization by fronts holds at once, and the
#: largest made by cutting the elements of the given mesh
MOST_UNKNOWNS, MOST_NUMBERS, MOST_REFINED = 250_000, 90_000_000, 60_000
#: a factor is at most 1 + RESOLUTION (h k)^4 times too high, where h k is the length of the elements times the wave number of the
#: mode: four elements across a clamped square plate have h k = 2.4 and a factor 1.9 times too high, ten have 0.64 and 1.03. It is
#: taken as it is when this is at most 1 + FINE, or when it is above 1 all the same
RESOLUTION, FINE = 1.0, 0.2
#: cutting every element in two takes at least a third of the error off once h k is below CLOSE, so that the factor lies at most
#: twice the last change lower
CLOSE = 1.5
#: factors above this are not looked for
HIGHEST = 50.0
#: the eight tetrahedra of a ten-node one: its corners, then the four about the line between the midpoints of edges 01 and 23
EIGHT = np.array([(0, 4, 6, 7), (4, 1, 5, 8), (6, 5, 2, 9), (7, 8, 9, 3), (4, 9, 6, 5), (4, 9, 5, 8), (4, 9, 8, 7), (4, 9, 7, 6)])
#: the vertices of the face opposite each vertex of a tetrahedron
OPPOSITE = np.array([(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)])


class BucklingTooLarge(ValueError):
    """The ten-node system is larger than what this check factors. ``coarse``: the given mesh fits, but it is too coarse for the
    answer and cut elements are too many."""

    def __init__(self, text, coarse):
        super().__init__(text)
        self.coarse = coarse


@dataclass(frozen=True)
class ThinPart:
    """A thin part under compression. ``thickness`` and ``length`` (its largest extent) are in metres, ``strain`` is the mean
    compressive stress through its thickness over Young's modulus, and ``factor`` the factor on the load at which a strip of these
    sizes with clamped ends buckles."""

    thickness: float
    length: float
    strain: float
    factor: float


@dataclass(frozen=True)
class ThermalBuckling:
    """``factor``: of the temperature change from the stress-free temperature, at which the solid buckles with every other load as it
    is; infinite when it does not below ``HIGHEST``. ``at_most``: the mesh is so coarse that the real factor may be far lower.
    ``loads_alone``: the other loads buckle it without any temperature change; ``factor`` is then 0. ``where``: the point (3,) in metres that moves most."""

    factor: float
    loads_alone: bool
    at_most: bool
    where: np.ndarray | None
    unknowns: int


# ------------------------------------------------------------------------------------------------ thin parts under compression

def _neighbours(tets, count):
    """(T, 4) the tetrahedron across the face opposite each vertex, -1 on the exterior."""
    if count**3 < 2**63:
        key = np.empty((len(tets), 4), dtype=np.int64)
        for k, corners in enumerate(OPPOSITE):
            low, middle, high = sorted_triple(*tets[:, corners].T)
            key[:, k] = (low * count + middle) * count + high
        key = key.ravel()
    else:
        key = np.unique(np.sort(tets[:, OPPOSITE].reshape(-1, 3), axis=1), axis=0, return_inverse=True)[1].ravel()
    order = np.argsort(key)
    same = np.flatnonzero(key[order[1:]] == key[order[:-1]])
    out = np.full(len(key), -1, dtype=np.int64)
    first, second = order[same], order[same + 1]
    out[first], out[second] = second // 4, first // 4
    return out.reshape(-1, 4)


def _cross(a, b):
    """``np.cross`` of (R, 3) rows, without its checks."""
    return np.column_stack((a[:, 1]*b[:, 2] - a[:, 2]*b[:, 1], a[:, 2]*b[:, 0] - a[:, 0]*b[:, 2], a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0]))


def _through(nodes, tets, neighbours, cells, opposite, far, stress, young):
    """From the faces opposite vertex ``opposite`` of ``cells`` straight inwards: ``(thickness, compression, area)``. The thickness is
    infinite beyond ``far``; the compression is the largest compressive principal value of the mean stress on the way, over the
    mean of ``young``: a part that only bends has none."""
    p = nodes[tets[cells[:, None], OPPOSITE[opposite]]]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    size = np.linalg.norm(normal, axis=1)
    inwards, area, start = normal / size[:, None], size / 2, np.einsum("k,fki->fi", RAY_START, p)
    inwards *= np.sign(np.einsum("fi,fi->f", nodes[tets[cells, opposite]] - start, inwards))[:, None]
    passed, done = np.zeros(len(cells)), np.full(len(cells), np.inf)
    passes = []                                                                # (rays, cells, length in the cell) of every step
    ray, cell, entry = np.arange(len(cells)), np.asarray(cells), np.asarray(opposite)
    for _step in range(len(tets)):
        if not ray.size:
            break
        x = nodes[tets[cell]]
        first, second, third = (x[:, k] - x[:, 0] for k in (1, 2, 3))
        sides = np.stack((_cross(second, third), _cross(third, first), _cross(first, second)), axis=1)
        whole = np.einsum("ri,ri->r", first, sides[:, 0])[:, None]
        at, slope = np.empty((len(ray), 4)), np.empty((len(ray), 4))                   # of the barycentric coordinates
        np.divide(np.einsum("rki,ri->rk", sides, start[ray] - x[:, 0]), whole, out=at[:, 1:])
        np.divide(np.einsum("rki,ri->rk", sides, inwards[ray]), whole, out=slope[:, 1:])
        at[:, 0], slope[:, 0] = 1 - at[:, 1:].sum(axis=1), -slope[:, 1:].sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            leaves = np.where(slope < 0, -at / slope, np.inf)
        leaves[np.arange(len(ray)), entry] = np.inf
        out = np.argmin(leaves, axis=1)
        now = np.maximum(leaves[np.arange(len(ray)), out], passed[ray])
        now = np.where(np.isfinite(now), now, passed[ray])                     # along a face to rounding: the next cell decides
        passes.append((ray, cell, now - passed[ray]))
        passed[ray] = now
        following = neighbours[cell, out]
        outside = following < 0
        done[ray[outside]] = now[outside]
        go = ~outside & (now <= far)
        entry = np.argmax(neighbours[following[go]] == cell[go, None], axis=1)
        ray, cell = ray[go], following[go]
    found = np.isfinite(done) & (done > 0) & (done <= far)
    strain = np.zeros(len(cells))
    if not found.any():
        return np.full(len(cells), np.inf), strain, area
    force, stiff = np.zeros((len(cells), 3, 3)), np.zeros(len(cells))
    for ray, cell, part in passes:
        here = found[ray]
        ray, cell, part = ray[here], cell[here], part[here]
        force[ray] += part[:, None, None] * stress[cell]
        stiff[ray] += part * young[cell]
    strain[found] = np.maximum(-np.linalg.eigvalsh(force[found])[:, 0], 0) / stiff[found]
    return np.where(found, done, np.inf), strain, area


def _lowest_modulus(mesh, youngs_modulus, elasticity_tensor):
    """(T,) Young's modulus, the lowest along x, y and z of a directional material."""
    if elasticity_tensor is None:
        return np.broadcast_to(region_property(mesh, youngs_modulus, "youngs_modulus", positive=True), mesh.num_tets)
    tensor = _anisotropic3d.tensor_table(mesh, elasticity_tensor)
    kinds, which = np.unique(tensor.reshape(len(tensor), -1), axis=0, return_inverse=True)
    lowest = np.array([1 / np.diag(np.linalg.inv(kind.reshape(6, 6)))[:3].max() for kind in kinds])
    return lowest[which.ravel()]


def thin_parts(mesh, *, stress, youngs_modulus=None, elasticity_tensor=None) -> list:
    """The thin parts of a ``Mesh3D`` that are under so much compression that they may buckle, the nearest to buckling first; an empty
    list for a solid that cannot, without a solve. ``stress``: (T, 3, 3) Pa.

    From every exterior face the thickness is measured straight through the solid, so that a thin plate between thick blocks is
    found. Exterior faces up to a thickness that hang together make a part, for each halving of the thickness. A part is returned
    when its compressive strain is at least ``LEAST_COEFFICIENT`` (thickness / length)^2, as a mean over its area."""
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64)
    stress, young = np.asarray(stress, dtype=float), _lowest_modulus(mesh, youngs_modulus, elasticity_tensor)
    # a compressive principal stress is at most what a row sums to (Gershgorin), which needs no eigenvalues
    xx, yy, zz = (stress[:, k, k] for k in range(3))
    xy, xz, yz = (np.abs(stress[:, a, b]) for a, b in ((0, 1), (0, 2), (1, 2)))
    highest = float(np.max(np.maximum(np.maximum(xy + xz - xx, xy + yz - yy), xz + yz - zz) / young, initial=0.0))
    if not highest > 0:
        return []
    far = float(np.linalg.norm(np.ptp(nodes, axis=0))) * math.sqrt(highest / LEAST_COEFFICIENT)
    neighbours = _neighbours(tets, len(nodes))
    cells, opposite = np.nonzero(neighbours < 0)
    thickness, strain, area = _through(nodes, tets, neighbours, cells, opposite, far, stress, young)
    faces = tets[cells[:, None], OPPOSITE[opposite]]
    found, level, least = [], far, thickness.min(initial=np.inf)
    while level >= least:
        mine = np.flatnonzero(thickness <= level)
        ends = faces[mine]
        graph = coo_matrix((np.ones(2 * len(mine)), (np.repeat(ends[:, 0], 2), ends[:, 1:].ravel())), shape=(len(nodes),) * 2)
        part = np.unique(connected_components(graph, directed=False)[1][ends[:, 0]], return_inverse=True)[1].ravel()
        count = part.max() + 1
        low, high = np.full((count, 3), np.inf), np.full((count, 3), -np.inf)
        for corner in range(3):
            np.minimum.at(low, part, nodes[ends[:, corner]])
            np.maximum.at(high, part, nodes[ends[:, corner]])
        length = np.linalg.norm(high - low, axis=1)
        whole = np.bincount(part, area[mine])
        demand = np.bincount(part, area[mine] * strain[mine] / thickness[mine]**2) / whole * length**2
        for k in np.flatnonzero(demand >= LEAST_COEFFICIENT):
            t = float(np.bincount(part, area[mine] * thickness[mine])[k] / whole[k])
            found.append(ThinPart(t, float(length[k]), float(np.bincount(part, area[mine] * strain[mine])[k] / whole[k]),
                                  CLAMPED_COEFFICIENT / float(demand[k])))
        level /= 2
    return sorted(found, key=lambda one: one.factor)


# ------------------------------------------------------------------------------------------------ the factor

def _lifted(quadratic, fixed):
    """{dof: value} of the ten-node mesh from ``fixed``, {(vertex, component): value}: the midpoint of an edge is held where a whole
    exterior face beside it is."""
    linear = quadratic.linear_mesh
    value = np.full((quadratic.num_nodes, 3), np.nan)
    for (node, component), given in fixed.items():
        value[node, component] = given
    faces = quadratic.lift_faces(linear.boundary_faces())
    for component in range(3):
        held = faces[~np.isnan(value[faces[:, :3], component]).any(axis=1)]
        for k, (a, b) in enumerate(TET10_EDGES[:3]):
            value[held[:, 3 + k], component] = (value[held[:, a], component] + value[held[:, b], component]) / 2
    return value


def _refined(quadratic):
    """The ``Mesh3D`` of ``quadratic`` with every tetrahedron cut into eight; its vertices are the nodes of ``quadratic``."""
    linear = quadratic.linear_mesh
    return Mesh3D(quadratic.nodes, quadratic.tets[:, EIGHT].reshape(-1, 4), region_names=linear.region_names,
                  regions=None if linear.regions is None else np.repeat(linear.regions, 8))


def _check_size(quadratic, free, most):
    """``BucklingTooLarge`` before any matrix is made."""
    unknowns = 3 * quadratic.num_nodes
    if unknowns > most:
        raise BucklingTooLarge(f"{unknowns:,} unknowns with ten-node elements{' of half the size' * (most != MOST_UNKNOWNS)}; the "
                               f"limit is {most:,}", most != MOST_UNKNOWNS)
    if unknowns < 60_000:                                                      # a compact cube of this size is below the limit
        return
    nodes = np.unique(free // 3)
    number = np.full(quadratic.num_nodes, -1)
    number[nodes] = np.arange(len(nodes))
    cells = number[quadratic.tets]
    rows, columns = np.repeat(cells, 10, axis=1).ravel(), np.tile(cells, (1, 10)).ravel()
    both = (rows >= 0) & (columns >= 0)
    graph = coo_matrix((np.ones(int(both.sum())), (rows[both], columns[both])), shape=(len(nodes),) * 2).tocsc()
    held = node_factor_counts(graph, quadratic.nodes[nodes])
    if held is not None and held["numbers"] > MOST_NUMBERS:
        raise BucklingTooLarge(f"the factorization with ten-node elements holds {held['numbers']:,} numbers; the limit is "
                               f"{MOST_NUMBERS:,}", False)


def _stress(bulk, displacement, thermal_strain):
    """(T, Q, 3, 3) at the quadrature points of ``geometric_stiffness``."""
    gradient = np.einsum("qak,tkj->tqaj", D14, bulk.gradients)
    strain = np.einsum("tqaj,tai->tqij", gradient, displacement[bulk.mesh.tets])
    strain = (strain + strain.swapaxes(-1, -2)) / 2
    if bulk.tensor is not None:
        elastic = _anisotropic3d.components(strain)
        if thermal_strain is not None:
            elastic = elastic - np.einsum("qa,tak->tqk", N14, thermal_strain)
        return _anisotropic3d.stress_tensor(bulk.tensor[:, None], elastic)
    if thermal_strain is not None:
        strain = strain - np.einsum("qa,ta->tq", N14, thermal_strain)[:, :, None, None] * np.eye(3)
    trace = np.trace(strain, axis1=-2, axis2=-1)
    return bulk.lame[:, None, None, None] * trace[:, :, None, None] * np.eye(3) + 2 * bulk.shear[:, None, None, None] * strain


def _first(softening, stiffness, factor, elimination):
    """(theta, mode) of the largest theta of ``softening`` phi = theta ``stiffness`` phi; (0, None) when 1 / theta is above
    ``HIGHEST``. ``factor`` is that of ``stiffness``."""
    size = stiffness.shape[0]
    if size > 96:
        try:
            theta, mode = eigsh(softening, k=1, M=stiffness, Minv=LinearOperator(stiffness.shape, matvec=factor.solve, dtype=float),
                                which="LA", tol=1e-3, ncv=min(12, size), maxiter=20,
                                v0=np.random.default_rng(0).standard_normal(size))
            return (float(theta[0]), mode[:, 0]) if theta[0] * HIGHEST >= 1 else (0.0, None)
        except ArpackError:                                                     # no theta stands out: most often none is positive
            pass
    try:
        theta, modes = largest_theta(softening, stiffness, 1, HIGHEST, elimination)
    except NoPositive:
        return 0.0, None
    return float(theta[0]), modes[:, 0]


def _resolution(quadratic, mode):
    """The length of the elements times the wave number of a mode (N, 3), by the energy of its slopes."""
    bulk = quadratic.linear_mesh
    x = bulk.nodes[bulk.tets]
    edges = np.stack((x[:, 1] - x[:, 0], x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]), axis=1)
    length = np.linalg.norm(np.ptp(x, axis=1), axis=1)
    value = mode[bulk.tets]
    slope = np.linalg.solve(edges, value[:, 1:] - value[:, :1])
    volume = np.asarray(bulk.volumes())
    return math.sqrt(float(np.sum(volume * length**2 * np.sum(slope**2, axis=(1, 2)))
                           / np.sum(volume * np.mean(np.sum(mode[quadratic.tets]**2, axis=2), axis=1))))


def _once(linear, quadratic, value, temperature, load, material, expansion, most):
    """(``ThermalBuckling``, resolution of its mode) on one ten-node mesh."""
    free = np.flatnonzero(np.isnan(value.ravel()))
    _check_size(quadratic, free, most)
    bulk = QuadraticBulk(quadratic, **material)
    if bulk.tensor is None:
        alpha = region_property(linear, expansion, "linear_expansion_coefficient", positive=False)
    else:
        alpha = _anisotropic3d.expansion_table(linear, expansion)
    strain = bulk.thermal_strain(temperature, alpha)
    whole = bulk.stiffness.tocsr()
    stiffness = whole[free][:, free].tocsc()
    elimination = of_components(quadratic.nodes, free, DEFINITE_COUPLINGS, definite=True)

    def factored(matrix):
        # an entry that rounding makes exactly zero on one side only would leave a pattern that the fronts refuse, for SuperLU at
        # several times their time
        matrix = ((matrix + matrix.T) / 2).tocsc()
        found = elimination(splu, matrix)
        return definite_factor(matrix) if found is None else found
    factor = factored(stiffness)
    if factor is None:
        raise ValueError("the supported stiffness is not positive definite")

    def softening(force, start, thermal):
        u = start.copy()
        u[free] = factor.solve(force[free] - (whole[free] @ start if np.any(start) else 0))
        return -geometric_stiffness(quadratic, _stress(bulk, u.reshape(-1, 3), thermal))[free][:, free].tocsr()

    def result(theta, mode, alone=False):
        if mode is None:
            return ThermalBuckling(math.inf, False, False, None, 3 * quadratic.num_nodes), 0.0
        shape = np.zeros(3 * quadratic.num_nodes)
        shape[free] = mode
        shape = shape.reshape(-1, 3)
        where = quadratic.nodes[int(np.argmax(np.sum(shape**2, axis=1)))]
        return (ThermalBuckling(0.0 if alone else 1 / theta, alone, False, where, 3 * quadratic.num_nodes), _resolution(quadratic, shape))
    zero, given = np.zeros(3 * quadratic.num_nodes), np.nan_to_num(value.ravel())
    heat = softening(bulk.thermal_load(strain).ravel(), zero, strain)
    if not np.any(load) and not np.any(given):
        return result(*_first(heat, stiffness, factor, elimination))
    force = np.zeros((quadratic.num_nodes, 3))
    force[:len(load)] = load
    other = softening(force.ravel(), given, None)
    # Under both together the solid is stable exactly when the temperature's own factor is above 1 and the other loads alone do not
    # buckle it: K + K_sigma is definite on the whole way from no load to the loads if it is at its end.
    alone = (stiffness - other).tocsc()
    held = factored(alone)
    if held is None:
        return result(*_first(other, stiffness, factor, elimination), alone=True)
    return result(*_first(heat, alone, held, None))


def thermal_buckling(mesh, *, temperature, stress_free_temperature, linear_expansion_coefficient, prescribed_displacement,
                     youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None, force=None) -> ThermalBuckling:
    """The factor of ``temperature - stress_free_temperature`` at which a supported solid first buckles by linear theory, while its
    other loads stay as they are: K + K_sigma(other loads) + factor K_sigma(temperature) is then singular.

    ``mesh`` is a ``Mesh3D`` in metres, ``temperature`` (N,) K at its vertices and ``prescribed_displacement`` the solvers'
    {(vertex, component): m}. ``force``: (M, 3) N at the vertices, or at the nodes of ``QuadraticMesh3D(mesh)``. Ten-node elements
    give a factor that is too high on a coarse mesh, so where the mesh is too coarse for the mode
    it is found again with every tetrahedron cut into eight. ``BucklingTooLarge`` beyond ``MOST_UNKNOWNS`` or ``MOST_NUMBERS``, or
    ``MOST_REFINED`` for cut elements."""
    change = np.asarray(temperature, dtype=float) - float(stress_free_temperature)
    load = np.zeros((1, 3)) if force is None else np.asarray(force, dtype=float)
    material = ({"youngs_modulus": youngs_modulus, "poisson_ratio": poisson_ratio} if elasticity_tensor is None
                else {"elasticity_tensor": elasticity_tensor})
    fixed, most = prescribed_displacement, MOST_UNKNOWNS
    found, before = None, math.inf
    while True:
        quadratic = QuadraticMesh3D(mesh)
        value = _lifted(quadratic, fixed)
        try:
            try:
                found, resolution = _once(mesh, quadratic, value, change, load, material, linear_expansion_coefficient, most)
            except SystemError as exc:
                if out_of_memory(exc):                                          # SuperLU's way to say so
                    raise MemoryError("the factorization found no memory") from exc
                raise
        except BucklingTooLarge:
            if found is not None and found.factor < 1:
                return replace(found, at_most=True)
            raise
        error = RESOLUTION * resolution**4
        lowest = found.factor - 2 * (before - found.factor) if resolution < CLOSE else 0.0
        if error <= FINE or found.factor >= 1 + error or lowest >= 1 or found.loads_alone:
            return found
        before = found.factor
        mesh = _refined(quadratic)
        most = MOST_REFINED
        change = np.concatenate((change, change[quadratic.edges].mean(axis=1)))
        fixed = {(int(n), int(c)): float(value[n, c]) for n, c in np.argwhere(~np.isnan(value))}
