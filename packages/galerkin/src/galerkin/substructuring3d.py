# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Craig-Bampton reduction of 3D solid parts and the natural modes of their assembly.

A part's displacement is written as ``Psi u_b + Phi q``: the static shapes of unit interface
displacements and the lowest mass-normalized modes with the interface held (Craig and Bampton,
AIAA Journal 6(7), 1313-1319, 1968). In these coordinates the part's stiffness is
``diag(interface_stiffness, (2 pi f)^2)`` and its mass ``[[interface_mass, modal_coupling], [., I]]``.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import LinearOperator, eigsh, splu
from scipy.spatial import cKDTree

from . import _elasticity3d
from ._public import ResultSurface, refuse_text
from ._tetra_materials import region_property
from .core.checks import positive_integer, real_array
from .core.eigen import arpack_rng
from .mesh3d import Mesh3D

__all__ = ["AssembledModes3DResult", "ReducedSubstructure3D", "reduce_substructure_3d", "solve_assembled_modes_3d"]

_DENSE_BLOCK = 96
_RIGID_TOLERANCE = 1e-8
_MATCH_TOLERANCE = 1e-6


@dataclass(frozen=True, eq=False)
class ReducedSubstructure3D(ResultSurface):
    """One reduced part, in its own axes.

    ``interface_component`` lists the retained (node, axis) pairs, the order of every interface row
    and column; supported components are not in it but in ``supported_component``. The shapes have
    the leading axes (node, xyz) and give the displacement anywhere in the part from the interface
    displacements and the modal coordinates.
    """

    mesh: Mesh3D
    interface_nodes: Mapping
    interface_component: np.ndarray
    supported_component: np.ndarray
    interface_stiffness: np.ndarray
    interface_mass: np.ndarray
    modal_coupling: np.ndarray
    fixed_interface_frequency: np.ndarray
    constraint_modes: np.ndarray
    fixed_interface_modes: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({
        "interface_stiffness": "N/m", "interface_mass": "kg", "modal_coupling": "kg^(1/2)",
        "fixed_interface_frequency": "Hz", "constraint_modes": "1", "fixed_interface_modes": "1/kg^(1/2)"})

    @property
    def retained_frequency_limit(self):
        """Highest kept fixed-interface frequency (Hz): 0 with none kept, infinite with all kept."""
        kept = self.fixed_interface_frequency.size
        if kept == 3 * self.mesh.num_nodes - len(self.interface_component) - len(self.supported_component):
            return np.inf
        return float(self.fixed_interface_frequency[-1]) if kept else 0.


@dataclass(frozen=True, eq=False)
class AssembledModes3DResult(ResultSurface):
    """Zero-energy modes first (frequency exactly 0), then the elastic modes in ascending order.

    ``mass_normalized_displacement`` holds one (mode, node, xyz) array per part, in the assembly's axes.
    """

    frequency: np.ndarray
    mass_normalized_displacement: tuple
    rigid_mode_count: int
    retained_frequency_limit: float
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "mass_normalized_displacement": "1/kg^(1/2)",
                              "retained_frequency_limit": "Hz", "relative_residual": "1"})


def _rigid_rows(points, axes, origin, length):
    """Displacement component ``axes[i]`` at ``points[i]`` of three translations and three scaled rotations."""
    offsets = (points - origin) / length
    turned = np.cross(np.eye(3)[None, :, :], offsets[:, None, :])       # (point, rotation, xyz)
    return np.hstack((np.eye(3)[axes], turned[np.arange(len(axes)), :, axes]))


def _null_space(rows, count):
    """Orthonormal null space of ``rows`` (any number, ``count`` columns), singular values below 1e-8 as zero."""
    if not len(rows):
        return np.eye(count)
    if len(rows) > count:
        rows = linalg.qr(rows, mode="r")[0][:count]
    _, singular, vh = linalg.svd(rows, full_matrices=True)
    return vh[np.count_nonzero(singular > _RIGID_TOLERANCE * singular[0]):].T


def _sign(columns):
    """+1 or -1 per column: the first component within 1e-6 of the largest magnitude becomes positive."""
    size = np.abs(columns)
    first = np.argmax(size >= (1 - 1e-6) * size.max(axis=0), axis=0)
    return np.where(columns[first, np.arange(columns.shape[1])] < 0, -1., 1.)


def _interfaces(mesh, interface_nodes):
    if not isinstance(interface_nodes, Mapping) or not interface_nodes:
        raise ValueError("interface_nodes must map interface names to node indices")
    named = {}
    for name, nodes in interface_nodes.items():
        if not isinstance(name, str):
            raise ValueError("interface_nodes names must be text")
        refuse_text(f"interface_nodes[{name!r}]", nodes)
        index = np.asarray(nodes)
        if index.ndim != 1 or not index.size or index.dtype.kind not in "iu":
            raise ValueError(f"interface_nodes[{name!r}] must be a nonempty 1D array of node indices")
        if index.min() < 0 or index.max() >= mesh.num_nodes:
            raise ValueError(f"interface_nodes[{name!r}] has a node index out of range")
        if np.unique(index).size != index.size:
            raise ValueError(f"interface_nodes[{name!r}] repeats a node")
        index = index.astype(np.int64)
        index.flags.writeable = False
        named[name] = index
    return MappingProxyType(named)


def _check_held(mesh, held):
    """Refuse a solid that can still move as a rigid body with its interface and supports held."""
    count, labels = _elasticity3d.solid_components(mesh)
    nodes, axes = np.divmod(held, 3)
    for label in range(count):
        points = mesh.nodes[labels == label]
        origin = points.mean(axis=0)
        mine = labels[nodes] == label
        rows = _rigid_rows(mesh.nodes[nodes[mine]], axes[mine], origin, np.max(np.abs(points - origin)))
        if _null_space(rows, 6).shape[1]:
            raise ValueError(f"component {label} keeps a rigid-body motion with its interface and supports held; "
                             "an interface needs three nodes that are not on one line, or more supports")


def _interior_block(stiffness, mass, coupling, count):
    """Static shapes and the lowest ``count`` fixed-interface modes of one uncoupled interior block."""
    size = stiffness.shape[0]
    lower = splu(stiffness.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.,
                 options={"SymmetricMode": True})
    static = -lower.solve(coupling.toarray())
    if not count:
        return static, np.empty(0), np.empty((size, 0))
    if size <= _DENSE_BLOCK or 2 * count >= size:
        values, vectors = linalg.eigh(stiffness.toarray(), mass.toarray(), subset_by_index=(0, count - 1))
    else:
        values, vectors = eigsh(stiffness, k=count, M=mass, sigma=0., which="LM",
                                OPinv=LinearOperator((size, size), matvec=lower.solve, dtype=float),
                                v0=np.random.default_rng(0).standard_normal(size), **arpack_rng("eigsh"))
        order = np.argsort(values)
        values, vectors = values[order], vectors[:, order]
    return static, values, vectors


def reduce_substructure_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, interface_nodes,
                           mode_count, prescribed_displacement=None):
    """Reduce one tetrahedral part (Mesh3D, metres) to its interface and ``mode_count`` modes.

    ``interface_nodes`` maps interface names to node indices, for example
    ``{"joint": mesh.boundary["x1"]}``. Material values are SI scalars or region mappings, supports
    are zero prescribed displacements as in ``solve_structural_modes_3d``. ``mode_count`` may be 0
    (static condensation) up to the number of free interior components. With the interface and the
    supports held no rigid motion may remain.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("mode_count", mode_count),
                        ("prescribed_displacement", prescribed_displacement)):
        refuse_text(name, value)
    if isinstance(mode_count, (bool, np.bool_)) or not isinstance(mode_count, (int, np.integer)) or mode_count < 0:
        raise ValueError("mode_count must be a nonnegative integer")
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    density = region_property(mesh, mass_density, "mass_density", positive=True)
    named = _interfaces(mesh, interface_nodes)
    supported, free = _elasticity3d.supported_dofs(
        mesh, {} if prescribed_displacement is None else prescribed_displacement, allow_rigid_modes=True)
    supported = np.sort(supported)
    nodes = np.unique(np.concatenate(list(named.values())))
    interface = np.intersect1d((3 * nodes[:, None] + np.arange(3)).ravel(), free)
    interior = np.setdiff1d(free, interface)
    if mode_count > interior.size:
        raise ValueError(f"mode_count must not exceed the number of free interior components ({interior.size})")
    _check_held(mesh, np.union1d(interface, supported))

    stiffness = _elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame)
    mass = _elasticity3d.mass_matrix(mesh, density)
    shapes = np.zeros((3 * mesh.num_nodes, interface.size))
    shapes[interface, np.arange(interface.size)] = 1.
    k_ii, m_ii, k_ib = (stiffness[interior][:, interior], mass[interior][:, interior],
                        stiffness[interior][:, interface])
    solutions, candidates = [], []
    if interior.size:
        # An interface can cut a part into uncoupled blocks. A single Lanczos start vector can miss
        # copies of an eigenvalue that identical blocks repeat, so each block is solved by itself.
        graph = k_ii.astype(bool) + m_ii.astype(bool)
        _, labels = sparse.csgraph.connected_components(graph, directed=False)
        ordering = np.argsort(labels, kind="stable")
        for block, own in enumerate(np.split(ordering, np.flatnonzero(np.diff(labels[ordering])) + 1)):
            static, values, vectors = _interior_block(k_ii[own][:, own], m_ii[own][:, own], k_ib[own],
                                                      min(mode_count, own.size))
            shapes[interior[own]] = static
            solutions.append((own, vectors))
            candidates.extend((value, block, mode) for mode, value in enumerate(values))
    lowest = sorted(candidates)[:mode_count]
    values = np.array([value for value, _, _ in lowest])
    if not np.all(np.isfinite(shapes)) or not np.all(np.isfinite(values) & (values > 0)):
        raise ValueError("expected finite static shapes and positive fixed-interface eigenvalues")
    modes = np.zeros((3 * mesh.num_nodes, mode_count))
    for column, (_, block, mode) in enumerate(lowest):
        own, vectors = solutions[block]
        modes[interior[own], column] = vectors[:, mode]
    if mode_count:
        elastic, inertial = k_ii @ modes[interior], (m_ii @ modes[interior]) * values
        residual = linalg.norm(elastic - inertial, axis=0) / (
            linalg.norm(elastic, axis=0) + linalg.norm(inertial, axis=0))
        if not np.all(residual <= 1e-6):
            raise ValueError("fixed-interface eigenpair residual exceeds 1e-6; check mesh conditioning")
        modes *= _sign(modes)

    condensed = stiffness[interface] @ shapes
    inertia = mass @ shapes
    interface_mass = shapes.T @ inertia
    return ReducedSubstructure3D(
        mesh, named, np.column_stack(np.divmod(interface, 3)), np.column_stack(np.divmod(supported, 3)),
        (condensed + condensed.T) / 2, (interface_mass + interface_mass.T) / 2, inertia.T @ modes,
        np.sqrt(values) / (2 * np.pi), shapes.reshape(mesh.num_nodes, 3, -1), modes.reshape(mesh.num_nodes, 3, -1))


def _placement(value, index):
    if value is None:
        return np.eye(3), np.zeros(3)
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(f"placements[{index}] must be None or a (rotation, translation) pair")
    rotation = real_array(value[0], f"placements[{index}] rotation")
    translation = real_array(value[1], f"placements[{index}] translation")
    if rotation.shape != (3, 3) or translation.shape != (3,) or not np.all(np.isfinite(translation)):
        raise ValueError(f"placements[{index}] needs a 3 x 3 rotation and three finite translations in metres")
    if not np.all(np.abs(rotation @ rotation.T - np.eye(3)) <= 1e-12) or linalg.det(rotation) < 0:
        raise ValueError(f"placements[{index}] rotation must be orthonormal to 1e-12 with determinant +1")
    return rotation, translation


def _spacing(points, label):
    """Smallest distance between two nodes, or infinity for one node."""
    if len(points) < 2:
        return np.inf
    smallest = cKDTree(points).query(points, k=2)[0][:, 1].min()
    if smallest == 0:
        raise ValueError(f"{label} has coincident nodes")
    return smallest


def _match(a, b, extent, label_a, label_b):
    """For each point of ``a`` the one coincident point of ``b``; anything but a full pairing raises."""
    spacing = min(_spacing(a, label_a), _spacing(b, label_b))
    radius = _MATCH_TOLERANCE * (spacing if np.isfinite(spacing) else extent)
    near = cKDTree(b).query_ball_point(a, radius)
    counts = np.array([len(found) for found in near])
    if len(a) != len(b) or np.any(counts != 1) or len({found[0] for found in near}) != len(b):
        raise ValueError(f"{label_a} and {label_b} do not match: every node of one needs exactly one "
                         f"coincident node of the other ({np.count_nonzero(counts == 1)} of {len(a)} and "
                         f"{len(b)} nodes pair within {radius:.3g} m)")
    return np.array([found[0] for found in near])


def _joined_nodes(parts, positions, connections):
    """Global interface node of each (part, node), from the listed connections only."""
    retained = [np.unique(np.concatenate(list(part.interface_nodes.values()))) for part in parts]
    start = np.concatenate(([0], np.cumsum([len(nodes) for nodes in retained])))
    if not isinstance(connections, (list, tuple)):
        raise ValueError("connections must list ((part, interface), (part, interface)) pairs")
    first, second = [], []
    for entry in connections:
        try:
            ends = [(part, name) for part, name in entry]
        except (TypeError, ValueError):
            ends = []
        if len(ends) != 2:
            raise ValueError("connections must list ((part, interface), (part, interface)) pairs")
        points, index, labels = [], [], []
        for part, name in ends:
            if isinstance(part, (bool, np.bool_)) or not isinstance(part, (int, np.integer)) \
                    or not 0 <= part < len(parts):
                raise ValueError(f"connections name part {part!r}, but there are parts 0 to {len(parts) - 1}")
            if name not in parts[part].interface_nodes:
                raise ValueError(f"part {part} has no interface {name!r}")
            nodes = parts[part].interface_nodes[name]
            points.append(positions[part][nodes])
            index.append(start[part] + np.searchsorted(retained[part], nodes))
            labels.append(f"part {part} interface {name!r}")
        if ends[0][0] == ends[1][0]:
            raise ValueError("a connection joins two different parts")
        extent = min(linalg.norm(np.ptp(parts[part].mesh.nodes, axis=0)) for part, _ in ends)
        first.append(index[0])
        second.append(index[1][_match(*points, extent, *labels)])
    total = start[-1]
    first = np.concatenate(first) if first else np.empty(0, dtype=int)
    second = np.concatenate(second) if second else np.empty(0, dtype=int)
    graph = sparse.coo_matrix((np.ones(first.size), (first, second)), shape=(total, total))
    count, group = sparse.csgraph.connected_components(graph, directed=False)
    return retained, [group[a:b] for a, b in zip(start[:-1], start[1:])], count


def _zero_energy(parts, frames, positions, retained, groups, joint, held):
    """Displacements (3 per joint node) of every motion that strains no part, from geometry alone."""
    corner = np.vstack([p.min(axis=0) for p in positions] + [p.max(axis=0) for p in positions])
    origin, length = corner.mean(axis=0), np.max(np.ptp(corner, axis=0))
    solids = [_elasticity3d.solid_components(part.mesh) for part in parts]
    start = np.concatenate(([0], np.cumsum([count for count, _ in solids])))
    size = 6 * start[-1]
    # Displacement of each joint node seen from every solid that owns it.
    owner_node = np.concatenate(groups)
    owner_solid = np.concatenate([start[p] + solids[p][1][nodes] for p, nodes in enumerate(retained)])
    order = np.lexsort((owner_solid, owner_node))
    owner_node, owner_solid = owner_node[order], owner_solid[order]
    leader = np.unique(owner_node, return_index=True)[1]

    def block(nodes, solid):
        rows = np.zeros((3 * len(nodes), size))
        local = _rigid_rows(np.repeat(joint[nodes], 3, axis=0), np.tile(np.arange(3), len(nodes)), origin, length)
        columns = (6 * np.repeat(solid, 3)[:, None] + np.arange(6))
        np.put_along_axis(rows, columns, local, axis=1)
        return rows

    lead = block(np.arange(len(joint)), owner_solid[leader])
    follower = np.setdiff1d(np.arange(owner_node.size), leader)
    conditions = [lead[held]]
    if follower.size:
        same = (3 * owner_node[follower][:, None] + np.arange(3)).ravel()
        conditions.append(block(owner_node[follower], owner_solid[follower]) - lead[same])
    for p, part in enumerate(parts):
        nodes, axes = part.supported_component.T
        if nodes.size:
            # The component along the part's own axis: rotate the three assembly components back.
            rows = np.zeros((nodes.size, size))
            local = sum(frames[p][axis, axes][:, None] * _rigid_rows(
                positions[p][nodes], np.full(nodes.size, axis), origin, length) for axis in range(3))
            np.put_along_axis(rows, 6 * (start[p] + solids[p][1][nodes])[:, None] + np.arange(6), local, axis=1)
            conditions.append(rows)
    return lead @ _null_space(np.vstack(conditions), size)


def solve_assembled_modes_3d(parts, *, connections, mode_count, placements=None):
    """Natural modes of reduced parts joined at coincident interface nodes, undamped and unstressed.

    ``parts`` lists ``ReducedSubstructure3D`` results; one part may appear several times.
    ``placements`` gives each entry None or a (rotation, translation) pair: a node of the part sits
    at ``rotation @ x + translation`` (metres). ``connections`` lists the joined interfaces as
    ``((part, interface), (part, interface))`` with part positions in ``parts``. ``mode_count``
    elastic modes follow the zero-energy modes (rigid motions and hinges), which are found from the
    geometry and returned as well.
    """
    refuse_text("mode_count", mode_count)
    refuse_text("placements", placements)
    count = positive_integer(mode_count, "mode_count")
    if not isinstance(parts, (list, tuple)) or not parts or any(
            not isinstance(part, ReducedSubstructure3D) for part in parts):
        raise TypeError("parts must be a nonempty list of reduce_substructure_3d results")
    if placements is None:
        placements = [None] * len(parts)
    if not isinstance(placements, (list, tuple)) or len(placements) != len(parts):
        raise ValueError(f"placements needs one entry per part ({len(parts)})")
    frames, positions = [], []
    for p, (part, value) in enumerate(zip(parts, placements)):
        rotation, translation = _placement(value, p)
        frames.append(rotation)
        positions.append(part.mesh.nodes @ rotation.T + translation)
    retained, groups, joints = _joined_nodes(parts, positions, connections)

    joint = np.empty((joints, 3))
    held = np.zeros(3 * joints, dtype=bool)
    for p in reversed(range(len(parts))):
        joint[groups[p]] = positions[p][retained[p]]
    for p, part in enumerate(parts):
        nodes, axes = part.supported_component.T
        on = np.isin(nodes, retained[p])
        if not np.array_equal(frames[p], np.eye(3)) and np.any(np.unique(nodes[on], return_counts=True)[1] != 3):
            raise ValueError(f"part {p} is rotated and has an interface node supported in only some directions; "
                             "support all three components of the node or none")
        held[3 * groups[p][np.searchsorted(retained[p], nodes[on])] + axes[on]] = True

    # Reduced pencil: three components per joint node, then each part's modal coordinates.
    modal = np.cumsum([3 * joints] + [part.fixed_interface_frequency.size for part in parts])
    stiffness, mass = np.zeros((modal[-1], modal[-1])), np.eye(modal[-1])
    mass[:3 * joints, :3 * joints] = 0.
    maps = []
    for p, part in enumerate(parts):
        nodes, axes = part.interface_component.T
        columns = 3 * groups[p][np.searchsorted(retained[p], nodes)]
        # Rows of the part's components, columns of the assembly's: the transposed rotation.
        turn = np.zeros((nodes.size, 3 * joints))
        for axis in range(3):
            turn[np.arange(nodes.size), columns + axis] = frames[p][axis, axes]
        used = np.flatnonzero(np.any(turn != 0, axis=0))
        turn = turn[:, used]
        maps.append((used, turn))
        own = np.arange(modal[p], modal[p + 1])
        stiffness[np.ix_(used, used)] += turn.T @ part.interface_stiffness @ turn
        mass[np.ix_(used, used)] += turn.T @ part.interface_mass @ turn
        coupling = turn.T @ part.modal_coupling
        mass[np.ix_(used, own)] = coupling
        mass[np.ix_(own, used)] = coupling.T
        stiffness[own, own] = (2 * np.pi * part.fixed_interface_frequency) ** 2
    active = np.concatenate((np.flatnonzero(~held), np.arange(3 * joints, modal[-1])))
    motion = _zero_energy(parts, frames, positions, retained, groups, joint, held)
    rigid = motion.shape[1]
    if count > active.size - rigid:
        raise ValueError(f"mode_count must not exceed the elastic size of the reduced assembly ({active.size - rigid})")
    k, m = stiffness[np.ix_(active, active)], mass[np.ix_(active, active)]
    try:
        vectors = np.zeros((active.size, rigid + count))
        if rigid:
            shape = np.zeros((modal[-1], rigid))
            shape[:3 * joints] = motion
            shape = shape[active]
            factor = linalg.cholesky(shape.T @ m @ shape, lower=True)
            vectors[:, :rigid] = linalg.solve_triangular(factor, shape.T, lower=True).T
            # Elastic modes are mass-orthogonal to the rigid ones: solve in that complement.
            basis = linalg.qr(m @ vectors[:, :rigid])[0][:, rigid:]
            values, reduced = linalg.eigh(basis.T @ k @ basis, basis.T @ m @ basis, subset_by_index=(0, count - 1))
            vectors[:, rigid:] = basis @ reduced
        else:
            values, vectors = linalg.eigh(k, m, subset_by_index=(0, count - 1))
    except linalg.LinAlgError as exc:
        raise ValueError("the reduced mass matrix is not positive definite") from exc
    if not np.all(np.isfinite(values) & (values > 0)):
        raise ValueError("expected finite positive eigenvalues for the elastic modes of the assembly")
    values = np.concatenate((np.zeros(rigid), values))
    elastic, inertial = k @ vectors, (m @ vectors) * values
    scale = linalg.norm(elastic, axis=0) + linalg.norm(inertial, axis=0)
    scale[:rigid] = linalg.norm(np.abs(k) @ np.abs(vectors[:, :rigid]), axis=0)
    residual = linalg.norm(elastic - inertial, axis=0) / np.where(scale > 0, scale, 1.)
    if not np.all(residual <= 1e-6):
        raise ValueError("assembled eigenpair residual exceeds 1e-6; check the parts and their placement")

    coordinates = np.zeros((modal[-1], rigid + count))
    coordinates[active] = vectors
    fields = []
    for p, part in enumerate(parts):
        used, turn = maps[p]
        local = (part.constraint_modes @ (turn @ coordinates[used])
                 + part.fixed_interface_modes @ coordinates[modal[p]:modal[p + 1]])
        fields.append(np.einsum("ab,nbm->mna", frames[p], local))
    signs = _sign(np.concatenate([field.reshape(rigid + count, -1) for field in fields], axis=1).T)
    return AssembledModes3DResult(
        np.sqrt(values) / (2 * np.pi), tuple(field * signs[:, None, None] for field in fields), rigid,
        min(part.retained_frequency_limit for part in parts), residual)
