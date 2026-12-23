# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Static solution and natural frequencies of a 3D wheel of N equal sectors, from the mesh of one sector.

The rotation by 2 pi / N about ``rotation_axis`` through ``position`` must take the low cut face to the high one,
node to node and triangle to triangle. The displacement is a Fourier sum over the harmonic indices 0..N/2; each index
is a separate problem on the one sector (:mod:`galerkin._cyclic3d`). An index n holds the circumferential orders n, N - n,
N + n, ...: it is the number of nodal diameters only for the lowest family of modes.
"""
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np

from . import _cyclic3d, _elasticity3d, _pencil3d
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._quadratic_bulk3d import QuadraticBulk, applied_load
from .core.checks import finite_scalar, positive_integer, real_array
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["CyclicElasticity3DResult", "CyclicModes3DResult", "CyclicWheel3D", "WheelLoad3D",
           "solve_cyclic_elasticity_3d", "solve_cyclic_modes_3d"]

#: a harmonic load below this fraction of the largest nodal load is rounding
NO_LOAD = 1e-13
#: largest accepted force imbalance relative to the nodal sum of absolute internal and applied forces
IMBALANCE = 1e-9
#: shift for a free wheel, relative to the Rayleigh quotient of a uniform dilatation
SHIFT = 1e-4


@dataclass(frozen=True, eq=False)
class WheelLoad3D:
    """A load that does not repeat from sector to sector, in fixed global axes on the actual wheel.

    ``traction`` (Pa) maps the sector's exterior face tags to one vector for all sectors, to (N, 3) vectors, one per sector,
    or to a callable field(points (Q, 3), outward_normals (Q, 3)) -> (Q, 3), called once per sector at that sector's points.
    ``body_force_density`` (N/m^3) is one vector, such as gravity across the axis, or (N, 3) vectors.
    """

    traction: Mapping | None = field(default=None, kw_only=True)
    body_force_density: np.ndarray | None = field(default=None, kw_only=True)

    def __post_init__(self):
        refuse_tagged_text("traction", self.traction)
        refuse_text("body_force_density", self.body_force_density)
        if self.traction is not None and not isinstance(self.traction, Mapping):
            raise ValueError("traction must map exterior face tags to vectors or callables")


@dataclass(frozen=True, eq=False)
class CyclicWheel3D(ResultSurface):
    """The whole wheel: its mesh, ``node_index`` (sector, sector node) -> wheel node, and the fields on it.

    A static result fills ``displacement`` (node, xyz) and ``stress`` (tetrahedron, 3, 3), sector after sector. Modes fill
    ``frequency``, ``harmonic_index`` and the real ``mass_normalized_displacement`` (mode, node, xyz) with unit generalized mass of the
    whole wheel, in ascending order; an index with multiplicity 2 gives two modes.
    """

    mesh: Mesh3D | QuadraticMesh3D
    node_index: np.ndarray
    displacement: np.ndarray | None = None
    stress: np.ndarray | None = None
    frequency: np.ndarray | None = None
    harmonic_index: np.ndarray | None = None
    mass_normalized_displacement: np.ndarray | None = None

    BASIS = "3d"
    UNITS = MappingProxyType({"displacement": "m", "stress": "Pa", "frequency": "Hz",
                              "mass_normalized_displacement": "1/kg^(1/2)"})


@dataclass(frozen=True, eq=False)
class CyclicElasticity3DResult(ResultSurface):
    """Fields of every sector in global axes: displacement and forces (sector, node, xyz), strain and stress
    (sector, tetrahedron, 3, 3); quadratic solids report element means.

    A force at a cut-face node is that of the whole wheel, so both sectors that share the node report the same one.
    ``harmonic_index`` lists the indices that carry load.
    """

    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    harmonic_index: np.ndarray
    _sector: object = field(repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa", "applied_force": "N",
                              "reaction_force": "N", "residual_force": "N"})

    def wheel(self):
        """The mesh of the whole wheel with the displacement and stress on it."""
        mesh, index = self._sector.wheel()
        displacement = np.empty((mesh.num_nodes, 3))
        displacement[index] = self.displacement
        return CyclicWheel3D(mesh, index, displacement=displacement, stress=self.stress.reshape(-1, 3, 3))


@dataclass(frozen=True, eq=False)
class CyclicModes3DResult(ResultSurface):
    """Modes per harmonic index: frequency (index, mode), ascending, free rigid motions first with frequency exactly 0.

    ``mass_normalized_displacement`` (index, mode, node, xyz) is the complex amplitude w on the meshed sector, with unit
    generalized mass of that sector; sector j moves by R^j Re(w exp(2 pi i n j / N)). ``multiplicity`` is the number of
    wheel modes each frequency of an index stands for: 1 for the index 0 and N/2, otherwise 2.
    """

    harmonic_index: np.ndarray
    multiplicity: np.ndarray
    frequency: np.ndarray
    mass_normalized_displacement: np.ndarray
    rigid_mode_count: np.ndarray
    relative_residual: np.ndarray
    _sector: object = field(repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "mass_normalized_displacement": "1/kg^(1/2)", "relative_residual": "1"})

    def wheel(self):
        """The mesh of the whole wheel with its real modes: both of a pair, ascending over all solved indices."""
        sector = self._sector
        mesh, index = sector.wheel()
        order = np.argsort(self.frequency, axis=None, kind="stable")
        frequency, harmonic, shapes = [], [], []
        for row, mode in zip(*np.unravel_index(order, self.frequency.shape)):
            n, copies = int(self.harmonic_index[row]), int(self.multiplicity[row])
            w = self.mass_normalized_displacement[row, mode] * np.sqrt(copies / sector.count)
            for part in (w, -1j * w)[:copies]:
                turned = sector.sectors({n: part}) / copies
                shape = np.empty((mesh.num_nodes, 3))
                shape[index] = np.einsum("jab,jnb->jna", sector.turns, turned)
                frequency.append(self.frequency[row, mode])
                harmonic.append(n)
                shapes.append(shape)
        return CyclicWheel3D(mesh, index, frequency=np.array(frequency), harmonic_index=np.array(harmonic),
                             mass_normalized_displacement=np.array(shapes))


def _held(mesh, prescribed):
    """((nodes, 3) supported components, (nodes, 3) their values)."""
    held, values = np.zeros((mesh.num_nodes, 3), dtype=bool), np.zeros((mesh.num_nodes, 3))
    for dof, value in _elasticity3d.constrained_dofs(mesh, prescribed, allow_rigid_modes=True).items():
        held.flat[dof], values.flat[dof] = True, value
    return held, values


class _Solid:
    """Stiffness, loads and stress of the meshed sector."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio):
        self.mesh = mesh
        self.linear = mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh
        self.gradients, self.volumes = _elasticity3d.element_geometry(self.linear)
        self.bulk = None
        if self.linear is mesh:
            _, _, self.shear, self.lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
            self.stiffness = _elasticity3d.stiffness_matrix(mesh, self.gradients, self.volumes, self.shear, self.lame)
        else:
            self.bulk = QuadraticBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)
            self.stiffness = self.bulk.stiffness

    def load(self, traction, body):
        if self.bulk is None:
            return _elasticity3d.applied_load(self.mesh, self.volumes, body, traction)
        return applied_load(self.mesh, self.volumes, body, traction)

    def strain_stress(self, displacement):
        if self.bulk is None:
            return _elasticity3d.strain_stress(self.mesh, displacement, self.gradients, self.shear, self.lame)
        return self.bulk.fields(displacement)[:2]


def _per_sector(value, name, count):
    vectors = real_array(value, name)
    if vectors.shape not in ((3,), (count, 3)):
        raise ValueError(f"{name} of a WheelLoad3D must be one Cartesian vector or one per sector, ({count}, 3)")
    return np.broadcast_to(vectors, (count, 3))


def _refuse_cut_traction(sector, traction):
    if isinstance(traction, Mapping):
        for tag in sector.cut_faces:
            if tag in traction:
                raise ValueError(f"traction on the cut face {tag!r}: it is inside the wheel and carries no load")


def _wheel_load(sector, solid, load):
    """(N, nodes, 3) nodal forces of a WheelLoad3D, each sector in its own turned axes."""
    if not isinstance(load, WheelLoad3D):
        raise TypeError("wheel_load takes a WheelLoad3D")
    _refuse_cut_traction(sector, load.traction)
    body = None if load.body_force_density is None else _per_sector(load.body_force_density, "body_force_density", sector.count)
    traction = {tag: value if callable(value) else _per_sector(value, "traction", sector.count)
                for tag, value in (load.traction or {}).items()}

    def turned_field(value, turn):
        def local(points, normals):
            return real_array(value((points - sector.point) @ turn.T + sector.point, normals @ turn.T), "traction callback") @ turn
        return local

    forces = []
    for j, turn in enumerate(sector.turns):
        local = {tag: turned_field(value, turn) if callable(value) else value[j] @ turn for tag, value in traction.items()}
        forces.append(solid.load(local or None, None if body is None else body[j] @ turn))
    return np.array(forces)


def _refuse_rigid(sector, index, motions):
    if motions.shape[1]:
        raise ValueError(f"the supports leave {motions.shape[1]} rigid motion(s) free in harmonic index {index}, which carries "
                         "load; hold more components in prescribed_displacement")


def solve_cyclic_elasticity_3d(mesh, *, cut_faces, sector_count, rotation_axis, position, youngs_modulus, poisson_ratio,
                               prescribed_displacement, traction=None, body_force_density=None, angular_velocity=None,
                               mass_density=None, wheel_load=None):
    """Linear static displacement and stress of a wheel of ``sector_count`` equal sectors from the mesh of one.

    ``mesh`` is a ``Mesh3D`` or a straight-sided ``QuadraticMesh3D`` in metres. ``cut_faces`` are the tags (low, high) of its two cut
    faces: the right-hand rotation by 360/N degrees about ``rotation_axis`` through ``position`` (m) takes low to high. Their nodes
    and triangles must match. E (Pa), Poisson's ratio and the density (kg/m^3) are scalars or region mappings.

    ``prescribed_displacement`` {(node, component): metres}, ``traction`` and ``body_force_density`` are those of
    ``solve_elasticity_3d`` on the meshed sector and repeat in every other sector, turned with it. ``angular_velocity`` (rad/s)
    with ``mass_density`` adds the centrifugal force at the undeformed positions. ``wheel_load`` (``WheelLoad3D``) adds a load that
    differs between sectors, in fixed global axes. Supports must hold the wheel in every harmonic index that carries load.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density),
                        ("angular_velocity", angular_velocity), ("mass_density", mass_density)):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    sector = _cyclic3d.Sector(mesh, cut_faces, sector_count, rotation_axis, position)
    count = sector.count
    if (angular_velocity is None) != (mass_density is None):
        raise ValueError("the centrifugal force needs both angular_velocity and mass_density")
    _refuse_cut_traction(sector, traction)
    held, values = _held(mesh, prescribed_displacement)
    solid = _Solid(mesh, youngs_modulus, poisson_ratio)
    cyclic = solid.load(traction, body_force_density)
    if angular_velocity is not None:
        speed = finite_scalar(angular_velocity, "angular_velocity")
        cyclic = cyclic + speed ** 2 * (_pencil3d.scalar_mass(mesh, mass_density) @ sector.outward)
    forces = np.broadcast_to(cyclic, (count, *cyclic.shape))
    if wheel_load is not None:
        forces = forces + _wheel_load(sector, solid, wheel_load)
    harmonic = sector.harmonics(forces)

    components, stiffness = {}, solid.stiffness
    largest = np.max(np.abs(forces))
    for n in sector.indices:
        moved = n == 0 and np.any(values)
        if not moved and not np.max(np.abs(harmonic[n])) > NO_LOAD * largest:
            continue
        _refuse_rigid(sector, n, sector.free_motions(n, held))
        reduction = sector.reduction(n, held, values if n == 0 else None)
        basis = reduction.basis
        f = (harmonic[n].real if sector.is_real(n) else harmonic[n]).ravel()
        given = None if reduction.particular is None else reduction.particular.ravel()
        if given is not None:
            f = f - stiffness @ given
        w = np.zeros(3 * mesh.num_nodes, dtype=basis.dtype)
        if basis.shape[1]:
            try:
                w = basis @ _cyclic3d.solve(_cyclic3d.hermitian(basis, stiffness), _cyclic3d.adjoint(basis) @ f)
            except _pencil3d.Singular as exc:
                raise ValueError(f"singular elastic system in harmonic index {n} ({exc}): a part can move without strain, "
                                 "for example about nodes shared by two parts") from None
        components[n] = (w if given is None else w + given).reshape(-1, 3)
    turned = sector.sectors(components) if components else np.zeros((count, mesh.num_nodes, 3))
    return _static_result(sector, solid, held, turned, forces, sorted(components))


def _static_result(sector, solid, held, turned, forces, indices):
    """Sector fields in global axes, with the forces of the whole wheel at shared nodes."""
    stiffness, count = solid.stiffness, sector.count
    # Internal minus applied force in turned axes; the two sides of a cut face are added in the axes of the low one.
    internal = np.array([(stiffness @ v.ravel()).reshape(-1, 3) for v in turned])
    magnitude = np.array([(abs(stiffness) @ np.abs(v).ravel()).reshape(-1, 3) for v in turned]) + np.abs(forces)
    moving = sector.low != sector.high
    low, high, axis_nodes = sector.low[moving], sector.high[moving], sector.low[~moving]
    turn = sector.turns[1]

    def joined(values):
        values = values.copy()
        # The high face of sector j is the low face of sector j + 1.
        total = values[:, low] + np.roll(values[:, high], 1, axis=0) @ turn
        values[:, low] = total
        values[:, high] = np.roll(total, -1, axis=0) @ turn.T
        whole = np.einsum("jab,jnb->na", sector.turns, values[:, axis_nodes])
        values[:, axis_nodes] = np.einsum("jba,nb->jna", sector.turns, whole)
        return values

    applied, unbalanced = joined(forces), joined(internal - forces)
    reaction = np.where(held, unbalanced, 0.0)
    for a, b in zip(low, high):
        if held[a].any() or held[b].any():
            span = _span(np.concatenate([np.eye(3)[held[a]], turn[held[b]]]))
            reaction[:, a] = unbalanced[:, a] @ span
            reaction[:, b] = unbalanced[:, b] @ (turn @ span @ turn.T)
    for a in axis_nodes:
        if held[a].any():
            span = _span(sector.turns[:, held[a]].reshape(-1, 3))
            reaction[:, a] = unbalanced[:, a] @ span
    residual = unbalanced - reaction
    if not np.all(np.isfinite(turned)) or np.max(np.abs(residual)) > IMBALANCE * np.max(magnitude):
        raise ValueError("cyclic elasticity solve left forces unbalanced; check supports and mesh conditioning")
    pairs = [solid.strain_stress(v) for v in turned]
    strain, stress = (np.einsum("jab,jtbc,jdc->jtad", sector.turns, np.array(part), sector.turns) for part in zip(*pairs))

    def to_global(values):
        return np.einsum("jab,jnb->jna", sector.turns, values)

    return CyclicElasticity3DResult(to_global(turned), strain, stress, to_global(applied), to_global(reaction),
                                    to_global(residual), np.array(indices, dtype=int), _sector=sector)


def _span(rows):
    """Orthogonal projector on the row space of ``rows`` (m, 3)."""
    _, singular, vh = np.linalg.svd(rows)
    basis = vh[:int(np.sum(singular > _cyclic3d.RANK))]
    return basis.T @ basis


def solve_cyclic_modes_3d(mesh, *, cut_faces, sector_count, rotation_axis, position, youngs_modulus, poisson_ratio,
                          mass_density, prescribed_displacement=None, harmonic_indices=None, mode_count=1):
    """The ``mode_count`` lowest natural frequencies and modes in each harmonic index of a wheel of equal sectors.

    Geometry, materials and supports are those of ``solve_cyclic_elasticity_3d``; supports are zero and may be left out. Rigid
    motions of a free or partly held wheel count as modes and come first, with frequency exactly 0. ``harmonic_indices``
    selects indices from 0 to N/2 (default: all). Every index other than 0 and N/2 stands for two wheel modes of equal
    frequency. The number of modes below the highest returned one is checked, so that no copy of a repeated one is missing.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio), ("mass_density", mass_density),
                        ("prescribed_displacement", prescribed_displacement), ("harmonic_indices", harmonic_indices),
                        ("mode_count", mode_count)):
        refuse_text(name, value)
    count = positive_integer(mode_count, "mode_count")
    sector = _cyclic3d.Sector(mesh, cut_faces, sector_count, rotation_axis, position)
    if harmonic_indices is None:
        indices = list(sector.indices)
    else:
        given = np.atleast_1d(np.asarray(harmonic_indices))
        if given.dtype.kind not in "iu" or given.ndim != 1 or not given.size:
            raise ValueError("harmonic_indices must be integers")
        indices = [int(n) for n in given]
        if len(set(indices)) != len(indices) or min(indices) < 0 or max(indices) > sector.count // 2:
            raise ValueError(f"harmonic_indices must be different integers from 0 to {sector.count // 2} for "
                             f"{sector.count} sectors; the index N - n has the frequencies of n")
    held, values = _held(mesh, {} if prescribed_displacement is None else prescribed_displacement)
    if np.any(values):
        raise ValueError("structural dynamics require zero prescribed displacement")
    stiffness = _Solid(mesh, youngs_modulus, poisson_ratio).stiffness
    mass = _pencil3d.vector_mass(_pencil3d.scalar_mass(mesh, mass_density))
    dilatation = sector.offsets.ravel()
    shift = SHIFT * float(dilatation @ (stiffness @ dilatation)) / float(dilatation @ (mass @ dilatation))

    frequency, residual = np.zeros((len(indices), count)), np.zeros((len(indices), count))
    shapes = np.zeros((len(indices), count, mesh.num_nodes, 3), dtype=complex)
    rigid_count = np.zeros(len(indices), dtype=int)
    for row, n in enumerate(indices):
        basis = sector.reduction(n, held).basis
        if count > basis.shape[1]:
            raise ValueError(f"mode_count must not exceed the number of free displacement components ({basis.shape[1]}) of "
                             f"harmonic index {n}")
        k, m = _cyclic3d.hermitian(basis, stiffness), _cyclic3d.hermitian(basis, mass)
        weight = np.asarray(abs(basis).power(2).sum(axis=0)).ravel()
        motions = sector.free_motions(n, held)
        rigid = (_cyclic3d.adjoint(basis) @ motions) / weight[:, None]
        if sector.is_real(n):
            rigid = rigid.real
        try:
            eigenvalues, vectors, rigid_count[row] = _cyclic3d.lowest_modes(k, m, rigid, count, shift)
        except _pencil3d.Singular as exc:
            raise ValueError(f"the stiffness of harmonic index {n} is singular beyond its rigid motions ({exc}): a part can "
                             "move without strain, for example about nodes shared by two parts") from None
        elastic, inertial = k @ vectors, (m @ vectors) * eigenvalues
        scale = np.linalg.norm(abs(k) @ np.abs(vectors), axis=0)
        residual[row] = np.linalg.norm(elastic - inertial, axis=0) / np.where(
            eigenvalues > 0, np.linalg.norm(elastic, axis=0) + np.linalg.norm(inertial, axis=0), scale)
        if not np.all(np.isfinite(residual[row]) & (residual[row] <= 1e-6)):
            raise ValueError("structural eigenpair residual exceeds 1e-6; check supports and mesh conditioning")
        frequency[row] = np.sqrt(eigenvalues) / (2 * np.pi)
        shapes[row] = (basis @ vectors).T.reshape(count, mesh.num_nodes, 3)
    return CyclicModes3DResult(np.array(indices), np.array([1 if sector.is_real(n) else 2 for n in indices]), frequency, shapes,
                               rigid_count, residual, _sector=sector)
