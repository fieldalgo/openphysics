# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Statics, natural frequencies and steady heat conduction of a 3D wheel of N equal sectors, from the mesh of one.

The rotation by 2 pi / N about ``rotation_axis`` through ``position`` must take the low cut face to the high one,
node to node and triangle to triangle. The field is a Fourier sum over the harmonic indices 0..N/2; each index
is a separate problem on the one sector (:mod:`galerkin._cyclic3d`). An index n holds the circumferential orders n, N - n,
N + n, ...: it is the number of nodal diameters only for the lowest family of modes.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy import sparse

from . import _cyclic3d, _cyclic_diameters3d, _cyclic_preload3d, _elasticity3d, _pencil3d, _structural_eigen, _thermal3d
from ._heat_balance import balance_decision
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._quadratic_bulk3d import QuadraticBulk, applied_load
from ._tetra_materials import region_property
from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from ._cyclic3d import OpenCutWarning
from .core.checks import finite_scalar, positive_integer, real_array
from .core.quadrature import triangle_symmetric_rule
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["CoriolisWarning", "CyclicElasticity3DResult", "CyclicModes3DResult", "CyclicSteadyHeat3DResult", "CyclicWheel3D", "NearBucklingWarning",
           "NoLoadWarning", "OpenCutWarning", "WheelHeatLoad3D", "WheelLoad3D", "solve_cyclic_elasticity_3d", "solve_cyclic_modes_3d",
           "solve_cyclic_steady_heat_3d"]

#: a harmonic load below this fraction of the largest nodal load is rounding
NO_LOAD = 1e-13
#: largest accepted force imbalance relative to the nodal sum of absolute internal and applied forces
IMBALANCE = 1e-9
#: relative change of a frequency by the Coriolis force, as estimated, above which a result warns
CORIOLIS = 0.01
#: a mode warns when a preload leaves less than this part of its elastic stiffness
LITTLE_STIFFNESS = 0.1
#: modes computed beyond those asked for, to find the ones that the Coriolis force couples to them: at first, and at most
NEIGHBOURS, MOST_NEIGHBOURS = 4, 36
#: shift for a free wheel, relative to the Rayleigh quotient of a uniform dilatation
SHIFT = 1e-4


_INSEPARABLE = _structural_eigen.CAUSES.replace("a body so", "a wheel so")


class NoLoadWarning(RuntimeWarning):
    """A static solve got no load and no prescribed motion, so its result is zero everywhere."""


class CoriolisWarning(RuntimeWarning):
    """The Coriolis force, which the cyclic modes leave out, would change a frequency by about 1 % or more."""


class NearBucklingWarning(RuntimeWarning):
    """A preload has taken away nearly all the stiffness of a mode, so its frequency depends strongly on the load."""


@dataclass(frozen=True, eq=False)
class WheelLoad3D:
    """A load that does not repeat from sector to sector, in fixed global axes on the actual wheel.

    Together with ``angular_velocity`` it turns with the wheel. A load fixed in space, such as gravity, on a spinning wheel is a
    vibration problem and not this static one.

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
class WheelHeatLoad3D:
    """A heat load that does not repeat from sector to sector.

    ``inward_heat_flux`` (W/m^2) maps the sector's exterior face tags to one value for all sectors, to N values, one per
    sector, or to a callable field(points (Q, 3)) -> (Q,), called once per sector at that sector's actual points.
    ``heat_source_density`` (W/m^3) is one value or N values.
    """

    inward_heat_flux: Mapping | None = field(default=None, kw_only=True)
    heat_source_density: np.ndarray | None = field(default=None, kw_only=True)

    def __post_init__(self):
        refuse_tagged_text("inward_heat_flux", self.inward_heat_flux)
        refuse_text("heat_source_density", self.heat_source_density)
        if self.inward_heat_flux is not None and not isinstance(self.inward_heat_flux, Mapping):
            raise ValueError("inward_heat_flux must map exterior face tags to values or callables")


@dataclass(frozen=True, eq=False)
class CyclicWheel3D(ResultSurface):
    """The whole wheel: its mesh, ``node_index`` (sector, sector node) -> wheel node, and the fields on it.

    A static result fills ``displacement`` (node, xyz) and ``stress`` (tetrahedron, 3, 3), sector after sector. Modes fill
    ``frequency``, ``harmonic_index`` and the real ``mass_normalized_displacement`` (mode, node, xyz) with unit generalized mass of the
    whole wheel, in ascending order; an index with multiplicity 2 gives two modes. Heat fills ``temperature`` (node,) and
    ``heat_flux`` (tetrahedron, xyz).
    """

    mesh: Mesh3D | QuadraticMesh3D
    node_index: np.ndarray
    displacement: np.ndarray | None = None
    stress: np.ndarray | None = None
    frequency: np.ndarray | None = None
    harmonic_index: np.ndarray | None = None
    mass_normalized_displacement: np.ndarray | None = None
    temperature: np.ndarray | None = None
    heat_flux: np.ndarray | None = None

    BASIS = "3d"
    UNITS = MappingProxyType({"displacement": "m", "stress": "Pa", "frequency": "Hz",
                              "mass_normalized_displacement": "1/kg^(1/2)", "temperature": "K", "heat_flux": "W/m^2"})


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
    wheel modes each frequency of an index stands for: 1 for the index 0 and N/2, otherwise 2. ``relative_residual`` is relative to
    the forces |K| |v|. ``relative_rounding_estimate`` estimates how far rounding can move each frequency; it grows for slender wheels.

    With a preload, else None: ``displacement`` (node, xyz) of the static state on the meshed sector; it repeats in every sector, turned
    with it. With ``angular_velocity``, else None: ``coriolis_shift`` (index, mode, 2), the first-order change of the frequency by the Coriolis force, which
    ``frequency`` does not contain: first for the wave w exp(-2 pi i f t), whose phase runs from sector to sector in the positive sense about the axis, then for
    the other. Of the first, n nodal diameters run in the positive sense, but N - n against it.
    The index 0 and N/2 has one wave per mode and both are the same. Modes close to each other are taken together; nan where that is not possible.
    ``relative_coriolis_size`` (index, mode) is the size, not the value, of the relative change by its terms
    of second order. It is small for motion along the axis and not for motion across it.
    """

    harmonic_index: np.ndarray
    multiplicity: np.ndarray
    frequency: np.ndarray
    mass_normalized_displacement: np.ndarray
    rigid_mode_count: np.ndarray
    relative_residual: np.ndarray
    relative_rounding_estimate: np.ndarray
    displacement: np.ndarray | None = None
    coriolis_shift: np.ndarray | None = None
    relative_coriolis_size: np.ndarray | None = None
    _sector: object = field(repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "mass_normalized_displacement": "1/kg^(1/2)", "relative_residual": "1",
                              "relative_rounding_estimate": "1", "displacement": "m", "coriolis_shift": "Hz", "relative_coriolis_size": "1"})

    def nodal_diameters(self):
        """(number of nodal diameters (index, mode), its share between 0 and 1 of the squared displacement). An index n holds the numbers n, N - n,
        N + n and so on; this is the one that dominates the mode's radial, circumferential and axial displacement on rings about the axis. A small
        share means that the mode, such as one of separate blades, has no single number."""
        return _cyclic_diameters3d.diameters(self._sector, self.harmonic_index, self.mass_normalized_displacement)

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


@dataclass(frozen=True, eq=False)
class CyclicSteadyHeat3DResult(ResultSurface):
    """Temperature (sector, node), heat flux (sector, tetrahedron, xyz) in global axes and nodal heat rates (sector, node).

    A rate at a cut-face node is that of the whole wheel, so both sectors that share the node report the same one.
    ``applied_heat_rate`` holds sources and prescribed fluxes, positive into the wheel, as is ``reaction_heat_rate``, the rate that
    holds the prescribed temperatures. ``harmonic_index`` lists the solved indices.
    """

    temperature: np.ndarray
    heat_flux: np.ndarray
    applied_heat_rate: np.ndarray
    outward_convective_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    relative_conservation_residual: float
    harmonic_index: np.ndarray
    _sector: object = field(repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"temperature": "K", "heat_flux": "W/m^2", "applied_heat_rate": "W",
                              "outward_convective_heat_rate": "W", "reaction_heat_rate": "W", "residual_heat_rate": "W",
                              "relative_conservation_residual": "1"})

    def wheel(self):
        """The mesh of the whole wheel with the temperature and heat flux on it."""
        mesh, index = self._sector.wheel()
        temperature = np.empty(mesh.num_nodes)
        temperature[index] = self.temperature
        return CyclicWheel3D(mesh, index, temperature=temperature, heat_flux=self.heat_flux.reshape(-1, 3))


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


def _refuse_on_cut(sector, name, data):
    if isinstance(data, Mapping):
        for tag in sector.cut_faces:
            if tag in data:
                raise ValueError(f"{name} on the cut face {tag!r}: it is inside the wheel and carries no load")


def _wheel_load(sector, solid, load):
    """(N, nodes, 3) nodal forces of a WheelLoad3D, each sector in its own turned axes."""
    if not isinstance(load, WheelLoad3D):
        raise TypeError("wheel_load takes a WheelLoad3D")
    _refuse_on_cut(sector, "traction", load.traction)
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
    and triangles must match. Either may be a tuple of tags; an ``OpenCutWarning`` names faces outside them that also meet the next sector. E (Pa), Poisson's ratio and the density (kg/m^3) are scalars or region mappings.

    ``prescribed_displacement`` {(node, component): metres}, ``traction`` and ``body_force_density`` are those of
    ``solve_elasticity_3d`` on the meshed sector and repeat in every other sector, turned with it. ``angular_velocity`` (rad/s)
    with ``mass_density`` adds the centrifugal force at the undeformed positions, without spin softening. ``wheel_load`` (``WheelLoad3D``) adds a load that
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
    _refuse_on_cut(sector, "traction", traction)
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
    if not components:
        warnings.warn("the wheel has no load and no prescribed motion other than zero, so every displacement and stress is zero: give a traction, "
                      "body_force_density, angular_velocity or wheel_load", NoLoadWarning, stacklevel=2)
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

    applied, unbalanced = sector.join(forces), sector.join(internal - forces)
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
                          mass_density, prescribed_displacement=None, harmonic_indices=None, mode_count=1, angular_velocity=None,
                          traction=None, body_force_density=None, temperature=None, stress_free_temperature=None,
                          linear_expansion_coefficient=None, prestress_displacement=None):
    """The ``mode_count`` lowest natural frequencies and modes in each harmonic index of a wheel of equal sectors.

    Geometry, materials and supports are those of ``solve_cyclic_elasticity_3d``; supports are zero and may be left out. Rigid
    motions of a free or partly held wheel count as modes and come first, with frequency exactly 0; more of them than a
    connected wheel has, from parts that share no node, are refused. Very slender wheels give a
    ``FrequencyRoundingWarning`` above a rounding estimate of 1 % and are refused above 10 %. A ``LockingWarning`` tells when linear tetrahedra are much too stiff. ``harmonic_indices``
    selects indices from 0 to N/2 (default: all). Every index other than 0 and N/2 stands for two wheel modes of equal
    frequency. The number of modes below the highest returned one is checked, so that no copy of a repeated one is missing.

    A preload changes the frequencies through its static stress. ``angular_velocity`` (rad/s) adds the centrifugal stress and the spin softening, not
    the Coriolis force: ``coriolis_shift`` and ``relative_coriolis_size`` of the result tell how much it matters, and a ``CoriolisWarning`` comes above
    1 %. ``traction`` and ``body_force_density`` act on the meshed sector and turn with every copy; they keep their direction as the wheel moves.
    ``temperature`` holds one value (K) per node and needs ``stress_free_temperature`` and ``linear_expansion_coefficient``. ``prestress_displacement``
    gives other supports, all zero, for the static state. The static displacement must be small (``LargeStaticDeformationWarning``). Refused: loads that
    buckle the wheel in any index, a speed above a critical speed of an index asked for (others are not checked), a load that differs between sectors, and a spinning wheel that
    can move across its axis or tilt.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio), ("mass_density", mass_density),
                        ("prescribed_displacement", prescribed_displacement), ("harmonic_indices", harmonic_indices),
                        ("mode_count", mode_count), ("angular_velocity", angular_velocity), ("body_force_density", body_force_density),
                        ("temperature", temperature), ("stress_free_temperature", stress_free_temperature),
                        ("linear_expansion_coefficient", linear_expansion_coefficient), ("prestress_displacement", prestress_displacement)):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    _cyclic_preload3d.refuse_wheel_load(traction, body_force_density)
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
    solid = _Solid(mesh, youngs_modulus, poisson_ratio)
    stiffness, scalar_mass = solid.stiffness, _pencil3d.scalar_mass(mesh, mass_density)
    mass = _pencil3d.vector_mass(scalar_mass)
    dilatation = sector.offsets.ravel()
    shift = SHIFT * float(dilatation @ (stiffness @ dilatation)) / float(dilatation @ (mass @ dilatation))
    speed = 0.0 if angular_velocity is None else finite_scalar(angular_velocity, "angular_velocity")
    preload, tangent = None, stiffness
    if speed or any(value is not None for value in (traction, body_force_density, temperature, stress_free_temperature,
                                                    linear_expansion_coefficient)):
        _refuse_on_cut(sector, "traction", traction)
        static = held
        if prestress_displacement is not None:
            static, values = _held(mesh, prestress_displacement)
            if np.any(values):
                raise ValueError("prestress_displacement takes zeros only")
        preload = _cyclic_preload3d.Preload(
            sector, solid, scalar_mass, mass, static, load=solid.load(traction, body_force_density), speed=speed, temperature=temperature,
            stress_free_temperature=stress_free_temperature, linear_expansion_coefficient=linear_expansion_coefficient)
        preload.refuse_unstable(stiffness, shift)
        tangent = (stiffness + preload.stress - preload.softening).tocsr()
        lumping = 3 * float(scalar_mass.sum()) / float(mass.diagonal().sum())
    elif prestress_displacement is not None:
        raise ValueError("prestress_displacement needs a preload")

    frequency, residual = np.zeros((len(indices), count)), np.zeros((len(indices), count))
    shapes = np.zeros((len(indices), count, mesh.num_nodes, 3), dtype=complex)
    rigid_count, rounding = np.zeros(len(indices), dtype=int), np.zeros((len(indices), count))
    coriolis, second, weak = np.zeros((len(indices), count, 2)), np.zeros((len(indices), count)), []
    for row, n in enumerate(indices):
        basis = sector.reduction(n, held).basis
        if count > basis.shape[1]:
            raise ValueError(f"mode_count must not exceed the number of free displacement components ({basis.shape[1]}) of "
                             f"harmonic index {n}")
        k, m = _cyclic3d.hermitian(basis, stiffness), _cyclic3d.hermitian(basis, mass)
        weight = np.asarray(abs(basis).power(2).sum(axis=0)).ravel()
        motions = sector.free_motions(n, held)
        expected = sector.free_motions(n, held, one_body=True).shape[1]
        if motions.shape[1] > expected:
            raise ValueError(f"harmonic index {n} has {motions.shape[1]} rigid motions where a connected wheel with these supports "
                             f"has {expected}: the sector mesh has {sector.part_count} parts that share no node; join them, or "
                             "solve them separately")
        terms = (k,)
        if preload is not None:
            motions = preload.neutral(n, basis, motions, preload.stress - preload.softening)
            terms = (k, _cyclic3d.hermitian(basis, preload.stress), -_cyclic3d.hermitian(basis, preload.softening))
        rigid = (_cyclic3d.adjoint(basis) @ motions) / weight[:, None]
        if sector.is_real(n):
            rigid = rigid.real
        try:
            matrix = k if preload is None else _cyclic3d.hermitian(basis, tangent)
            total = min(count + NEIGHBOURS, basis.shape[1]) if speed else count
            try:
                values, wide, zeros = _cyclic3d.lowest_modes(matrix, m, rigid, total, shift)
            except _pencil3d.Unresolved:
                if total == count:
                    raise
                total = count
                values, wide, zeros = _cyclic3d.lowest_modes(matrix, m, rigid, count, shift)
            eigenvalues, vectors, zeros = values[:count], wide[:, :count], min(zeros, count)
        except _pencil3d.Singular as exc:
            if preload is None:
                raise ValueError(f"harmonic index {n} cannot be told from singular beyond its rigid motions ({exc}): {_INSEPARABLE}") from None
            if not speed or preload.unstable(n, basis, sector.free_motions(n, held), stiffness, shift):
                raise ValueError(f"the loads have buckled the wheel on the supports of the vibration, in harmonic index {n} ({exc})") from None
            raise ValueError(f"{abs(speed):.6g} rad/s is above a critical speed of harmonic index {n}: there the frequencies need the Coriolis terms, which are "
                             "not in this problem; use solve_rotating_modes_3d on the whole wheel") from None
        except (_pencil3d.Singular, _pencil3d.Unresolved) as exc:
            raise ValueError(f"harmonic index {n} cannot be told from singular beyond its rigid motions ({exc}): {_INSEPARABLE}") from None
        rigid_count[row] = zeros
        residual[row], moved = _structural_eigen.rounding(terms, m, eigenvalues, vectors)
        if not np.all(residual[row] <= _structural_eigen.RESIDUAL):
            raise ValueError(f"eigenpair residual exceeds {_structural_eigen.RESIDUAL:g} in harmonic index {n}; check supports and mesh "
                             "conditioning")
        rounding[row, zeros:] = moved[zeros:]
        if not np.all(moved[zeros:] <= _structural_eigen.ROUNDING_LIMIT):
            worst = zeros + int(np.argmax(moved[zeros:]))
            size = np.abs(vectors[:, worst])
            moved = np.finfo(float).eps * float(size @ (abs(k) @ size))
            raise ValueError(f"harmonic index {n} has an elastic eigenvalue of {eigenvalues[worst] * SHIFT / shift:.1e} of that of a "
                             f"uniform dilatation, where rounding alone gives up to {moved * SHIFT / shift:.1e}: {_INSEPARABLE}")
        frequency[row] = np.sqrt(eigenvalues) / (2 * np.pi)
        if preload is not None and zeros < count:
            own, omega = vectors[:, zeros:], np.sqrt(eigenvalues[zeros:])
            forces = k @ own
            elastic_part = np.sum(own.real * forces.real + own.imag * forces.imag, axis=0)
            weak += [(eigenvalues[mode] / part, n, frequency[row, mode]) for mode, part in enumerate(elastic_part, start=zeros)
                     if eigenvalues[mode] < LITTLE_STIFFNESS * part]
            if speed:
                lumped = lumping * m.diagonal().real
                while True:      # until no mode is left out that the Coriolis force couples to a returned one
                    shifts, sizes = preload.coriolis(basis, wide[:, zeros:], np.sqrt(values[zeros:]), lumped, total == basis.shape[1])
                    coriolis[row, zeros:], second[row, zeros:] = shifts[:count - zeros] / (2 * np.pi), sizes[:count - zeros]
                    if not count < total < min(count + MOST_NEIGHBOURS, basis.shape[1]) or not np.isnan(coriolis[row]).any():
                        break
                    total = min(count + 3 * (total - count), basis.shape[1])
                    try:
                        values, wide, _ = _cyclic3d.lowest_modes(matrix, m, rigid, total, shift)
                    except _pencil3d.Unresolved:
                        break
        shapes[row] = (basis @ vectors).T.reshape(count, mesh.num_nodes, 3)
    _structural_eigen.warn_rounding(rounding)
    if weak:
        part, n, value = min(weak)
        warnings.warn(f"the preload leaves {part:.1%} of the elastic stiffness of a mode of harmonic index {n} ({value:.4g} Hz): a few per cent more load "
                      "change such a frequency strongly or buckle the wheel, and the linear static stress is hardly enough", NearBucklingWarning, stacklevel=2)
    if speed:
        with np.errstate(divide="ignore", invalid="ignore"):
            change = np.maximum(np.abs(np.nan_to_num(coriolis / frequency[..., None])).max(axis=-1), second)
        unknown = np.isnan(coriolis).any(axis=-1)
        if change.max() > CORIOLIS:
            row, mode = np.unravel_index(np.argmax(change), change.shape)
            warnings.warn(f"the Coriolis force, which is not in these frequencies, may change them by about {change.max():.1%} (harmonic index {indices[row]}, "
                          f"{frequency[row, mode]:.4g} Hz): motion across the axis is affected, motion purely along it, as in a flat disc, is not. solve_rotating_modes_3d on the whole "
                          "wheel contains it", CoriolisWarning, stacklevel=2)
        if unknown.any():
            row, mode = np.argwhere(unknown)[0]
            warnings.warn(f"the change by the Coriolis force is not determined for {unknown.sum()} mode(s), the first in harmonic index {indices[row]} at "
                          f"{frequency[row, mode]:.4g} Hz: too many modes lie close together. Their coriolis_shift is nan; use solve_rotating_modes_3d on the "
                          "whole wheel", CoriolisWarning, stacklevel=2)
    # The larger of the real and the imaginary part is a motion of the sector like any other.
    elastic = [w.real if np.linalg.norm(w.real) >= np.linalg.norm(w.imag) else w.imag for row in range(len(indices)) for w in shapes[row, rigid_count[row]:]]
    _structural_eigen.warn_locking(mesh, elastic, youngs_modulus, poisson_ratio)
    return CyclicModes3DResult(np.array(indices), np.array([1 if sector.is_real(n) else 2 for n in indices]), frequency, shapes,
                               rigid_count, residual, rounding, displacement=None if preload is None else preload.displacement,
                               coriolis_shift=coriolis if speed else None, relative_coriolis_size=second if speed else None, _sector=sector)


def _wheel_heat(sector, load, volumes, natural):
    """(N, nodes) nodal heat rates of a WheelHeatLoad3D. ``natural(tag)`` returns the checked faces and areas of a tag."""
    if not isinstance(load, WheelHeatLoad3D):
        raise TypeError("wheel_load of a heat solve takes a WheelHeatLoad3D")
    _refuse_on_cut(sector, "inward_heat_flux", load.inward_heat_flux)
    mesh, count = sector.mesh, sector.count

    def per_sector(value, name):
        values = real_array(value, name)
        if values.shape not in ((), (count,)):
            raise ValueError(f"{name} of a WheelHeatLoad3D must be one value or one per sector, ({count},)")
        return np.broadcast_to(values, (count,))

    rates = np.zeros((count, mesh.num_nodes))
    if load.heat_source_density is not None:
        share = np.zeros(mesh.num_nodes)
        np.add.at(share, mesh.tets, volumes[:, None] / 4)
        rates += np.multiply.outer(per_sector(load.heat_source_density, "heat_source_density"), share)
    shape, weight = triangle_symmetric_rule(_elasticity3d.TRACTION_RULE_DEGREE)
    for tag, value in (load.inward_heat_flux or {}).items():
        faces, area = natural(tag)
        if not callable(value):
            share = np.zeros(mesh.num_nodes)
            np.add.at(share, faces, area[:, None] / 3)
            rates += np.multiply.outer(per_sector(value, f"inward_heat_flux[{tag!r}]"), share)
            continue
        points = np.einsum("qa,fad->fqd", shape, sector.offsets[faces])
        for j, turn in enumerate(sector.turns):
            flux = real_array(value((points @ turn.T + sector.point).reshape(-1, 3)), "inward_heat_flux callback")
            if flux.shape != (points.shape[0] * points.shape[1],):
                raise ValueError("an inward_heat_flux callback must return one value per point in W/m^2")
            np.add.at(rates[j], faces, np.einsum("f,q,qa,fq->fa", area, weight, shape, flux.reshape(points.shape[:2])))
    return rates


def solve_cyclic_steady_heat_3d(mesh, *, cut_faces, sector_count, rotation_axis, position, thermal_conductivity,
                                prescribed_temperature, heat_source_density=None, inward_heat_flux=None, convection=None,
                                wheel_load=None):
    """Steady heat conduction in a wheel of ``sector_count`` equal sectors from the ``Mesh3D`` of one (linear tetrahedra).

    The geometry is that of ``solve_cyclic_elasticity_3d``. ``thermal_conductivity`` (W/(m K)), ``prescribed_temperature``
    {exterior node: K}, ``heat_source_density`` (W/m^3), ``inward_heat_flux`` {tag: W/m^2} and ``convection``
    {tag: (W/(m^2 K), ambient K)} are those of ``solve_steady_heat_3d`` and repeat in every sector. ``wheel_load``
    (``WheelHeatLoad3D``) adds fluxes and sources that differ between sectors. The temperature must be determined by a
    prescribed temperature or a positive convection.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity), ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_cyclic_steady_heat_3d takes a galerkin.Mesh3D")
    sector = _cyclic3d.Sector(mesh, cut_faces, sector_count, rotation_axis, position)
    count, nodes = sector.count, mesh.num_nodes
    _refuse_on_cut(sector, "inward_heat_flux", inward_heat_flux)
    _refuse_on_cut(sector, "convection", convection)
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    conductivity = region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    exterior = mesh.boundary_faces()
    prescribed = _thermal3d.prescribed_nodes(mesh, exterior, prescribed_temperature)
    held, values = np.zeros(nodes, dtype=bool), np.zeros(nodes)
    for node, value in prescribed.items():
        held[node], values[node] = True, value
    samples = list(_thermal3d.natural_faces(mesh, exterior, prescribed, inward_heat_flux, convection))
    ambients = [value[1] for kind, _, _, value in samples if kind == "convection" and value[0] > 0]
    # Temperatures are solved as differences from one reference: conduction does not see a uniform temperature.
    reference = float(np.mean([*prescribed.values(), *ambients])) if prescribed or ambients else 0.0
    values = np.where(held, values - reference, 0.0)

    stiffness = _assemble_stiffness_3d(mesh, conductivity).tocsr()
    cyclic = np.zeros(nodes)
    if heat_source_density is not None:
        source = _thermal3d.element_source(mesh, heat_source_density)
        np.add.at(cyclic, mesh.tets, (source * volumes / 4)[:, None])
    exchange, ambient, anchored = sparse.csr_matrix((nodes, nodes)), np.zeros(nodes), held.copy()
    for kind, faces, area, value in samples:
        if kind == "inward_heat_flux":
            np.add.at(cyclic, faces, (value * area / 3)[:, None])
        elif value[0] > 0:
            blocks = (value[0] * area / 12)[:, None, None] * (1 + np.eye(3))
            exchange = exchange + sparse.coo_matrix(
                (blocks.ravel(), (np.repeat(faces, 3, axis=1).ravel(), np.tile(faces, (1, 3)).ravel())),
                shape=(nodes, nodes)).tocsr()
            np.add.at(ambient, faces, (value[0] * (value[1] - reference) * area / 3)[:, None])
            anchored[faces] = True

    applied = np.broadcast_to(cyclic, (count, nodes))
    if wheel_load is not None:
        def natural(tag):
            return next(iter(_thermal3d.natural_faces(mesh, exterior, prescribed, {tag: 0.0}, None)))[1:3]
        applied = applied + _wheel_heat(sector, wheel_load, volumes, natural)
    operator = (stiffness + exchange).tocsr()
    harmonic = sector.harmonics(applied + ambient)

    components, largest = {}, np.max(np.abs(applied + ambient))
    for n in sector.indices:
        # Index 0 always carries the reference temperature, so it is solved without load as well.
        if n and not np.max(np.abs(harmonic[n])) > NO_LOAD * largest:
            continue
        if sector.free_levels(n, anchored):
            raise ValueError(f"the temperature is not determined in harmonic index {n}: each connected part needs a prescribed "
                             "temperature or a positive convection")
        reduction = sector.scalar_reduction(n, held, None if n else values)
        basis = reduction.basis
        f = harmonic[n].real if sector.is_real(n) else harmonic[n]
        if reduction.particular is not None:
            f = f - operator @ reduction.particular
        w = np.zeros(nodes, dtype=basis.dtype)
        if basis.shape[1]:
            try:
                w = basis @ _cyclic3d.solve(_cyclic3d.hermitian(basis, operator), _cyclic3d.adjoint(basis) @ f)
            except _pencil3d.Singular as exc:
                raise ValueError(f"singular or ill-conditioned heat system in harmonic index {n} ({exc})") from None
        components[n] = w if reduction.particular is None else w + reduction.particular
    difference = sector.sectors(components)

    outward = (exchange @ difference.T).T - ambient
    raw = (stiffness @ difference.T).T + outward - applied
    unbalanced = sector.join(raw)
    supported = held.copy()
    supported[sector.low] |= held[sector.high]
    supported[sector.high] |= held[sector.low]
    reaction = np.where(supported, unbalanced, 0.0)
    residual = unbalanced - reaction
    magnitude = (abs(operator) @ np.abs(difference).T).T + np.abs(applied) + np.abs(ambient)
    if not np.all(np.isfinite(difference)) or np.max(np.abs(residual)) > IMBALANCE * np.max(magnitude):
        raise ValueError("cyclic heat solve left heat rates unbalanced; check the mesh and the conductivities")
    # Each wheel node once: a cut-face node in its low sector, an axis node shared by all.
    once = np.ones(nodes)
    once[sector.high] = 0
    once[sector.low[sector.low == sector.high]] = 1 / count
    supplied = reaction * once
    scale = max(float(np.abs(applied).sum() + np.abs(outward).sum() + np.abs(supplied).sum()), np.finfo(float).tiny)
    imbalance = float(applied.sum() - outward.sum() + supplied.sum())
    if balance_decision(abs(imbalance) / scale, scale, imbalance, float(magnitude.sum())) is None:
        raise ValueError("cyclic heat solve failed the normalized heat balance tolerance")
    corner = difference[:, mesh.tets]
    flux = -conductivity[:, None] * np.einsum("tad,jta->jtd", gradients[:, 1:], corner[:, :, 1:] - corner[:, :, :1])
    temperature = difference + reference
    for node, value in prescribed.items():
        temperature[:, node] = value
    return CyclicSteadyHeat3DResult(temperature, np.einsum("jab,jtb->jta", sector.turns, flux), sector.join(applied),
                                    sector.join(outward), reaction, residual, abs(imbalance) / scale,
                                    np.array(sorted(components), dtype=int), _sector=sector)
