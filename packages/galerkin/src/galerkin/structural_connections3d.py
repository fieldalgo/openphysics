# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bolt preload, rigid and distributing links, point springs and point masses of 3D solids, in SI units.

A link ties the faces of a solid to one reference point with a displacement and a small rotation. Import this submodule
explicitly; docs/packages/galerkin/structural_connections3d.md holds the contract. There is no contact: joined surfaces
stay joined, also in tension.
"""
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from types import MappingProxyType

import numpy as np

from . import _connections3d, _elasticity3d, _structural_eigen
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar, positive_integer, real_array
from .elasticity3d import Elasticity3DResult
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .slender_solid3d import warn_joined_solids
from .structural_modes3d import StructuralModes3DResult

__all__ = ["RigidLink", "DistributingLink", "PointSpring", "PretensionSection", "PointMass", "ConnectionPoint",
           "SpringLoad", "PretensionState", "ConnectedElasticity3DResult", "solve_connected_elasticity_3d",
           "solve_connected_modes_3d"]


def _vector(name, value):
    refuse_text(name, value)
    vector = real_array(value, name)
    if vector.shape != (3,):
        raise ValueError(f"{name} must have three Cartesian components")
    vector.flags.writeable = False
    return vector


def _tags(faces):
    tags = (faces,) if isinstance(faces, str) else faces
    if not isinstance(tags, (list, tuple)) or not tags or any(not isinstance(tag, str) for tag in tags):
        raise ValueError("faces must be a face tag or a nonempty sequence of face tags")
    return tuple(tags)


@dataclass(frozen=True, eq=False)
class RigidLink:
    """Every node of ``faces`` (a tag or several) moves as one rigid body with the point at ``position`` (m)."""

    faces: str | tuple
    position: np.ndarray = field(kw_only=True)

    def __post_init__(self):
        object.__setattr__(self, "faces", _tags(self.faces))
        object.__setattr__(self, "position", _vector("position", self.position))


@dataclass(frozen=True, eq=False)
class DistributingLink:
    """The point at ``position`` (m) follows the surface-average motion of ``faces``, which stay free to deform.

    Its displacement and rotation are the rigid motion closest to the faces' displacement in the surface integral of
    the squared difference. A force and a moment on the point act on the faces as a traction that varies linearly over
    them. Tools that weight nodes instead of surface give other values.
    """

    faces: str | tuple
    position: np.ndarray = field(kw_only=True)

    def __post_init__(self):
        object.__setattr__(self, "faces", _tags(self.faces))
        object.__setattr__(self, "position", _vector("position", self.position))


@dataclass(frozen=True, eq=False)
class PointSpring:
    """Linear springs between the points of two links, or of one link and ground (``second=None``).

    Three translational (N/m) and three rotational (N m per radian) stiffnesses act along ``axes``, the rows of a
    rotation matrix (default: the global axes). Zero, the default of the rotational ones, leaves a direction free. Both ends are carried rigidly to
    ``position`` (m; default: midway between the points, or the point itself for a spring to ground), so that a rigid
    motion of everything produces no force.
    """

    first: str
    second: str | None = None
    translational_spring_stiffness: np.ndarray = field(kw_only=True)
    rotational_spring_stiffness: np.ndarray | None = field(default=None, kw_only=True)
    position: np.ndarray | None = field(default=None, kw_only=True)
    axes: np.ndarray | None = field(default=None, kw_only=True)

    def __post_init__(self):
        for end in (self.first, self.second):
            if end is not None and not isinstance(end, str):
                raise ValueError("a spring joins link names")
        if self.first is None or self.first == self.second:
            raise ValueError("a spring joins two different links, or one link and ground")
        for name in ("translational_spring_stiffness", "rotational_spring_stiffness"):
            given = getattr(self, name)
            value = _vector(name, (0., 0., 0.) if given is None else given)
            if np.any(value < 0):
                raise ValueError(f"{name} must not be negative")
            object.__setattr__(self, name, value)
        if not np.any(self.translational_spring_stiffness) and not np.any(self.rotational_spring_stiffness):
            raise ValueError("a spring needs a positive stiffness")
        if self.position is not None:
            object.__setattr__(self, "position", _vector("position", self.position))
        axes = np.eye(3) if self.axes is None else real_array(self.axes, "axes")
        if axes.shape != (3, 3) or np.max(np.abs(axes @ axes.T - np.eye(3))) > 1e-12 or np.linalg.det(axes) < 0:
            raise ValueError("axes must be a 3 x 3 rotation matrix, orthonormal to 1e-12, with the axes as rows")
        axes.flags.writeable = False
        object.__setattr__(self, "axes", axes)


@dataclass(frozen=True, eq=False)
class PretensionSection:
    """A planar cut through a bolt: ``faces`` are the tags of its two sides, matching triangles with their own nodes.

    Tangential displacements are equal on both sides. The normal overlap of the two sides is one number for the whole
    section. Give ``axial_force`` (N, zero or tension) to tighten, or ``adjustment`` (m, positive shortens the bolt) to
    lock the overlap found before.
    """

    faces: tuple
    axial_force: float | None = field(default=None, kw_only=True)
    adjustment: float | None = field(default=None, kw_only=True)

    def __post_init__(self):
        object.__setattr__(self, "faces", _tags(self.faces))
        if len(self.faces) != 2:
            raise ValueError("a pretension section needs the face tags of its two sides")
        for name in ("axial_force", "adjustment"):
            refuse_text(name, getattr(self, name))
        if (self.axial_force is None) == (self.adjustment is None):
            raise ValueError("give a pretension section either axial_force or adjustment")
        for name in ("axial_force", "adjustment"):
            if getattr(self, name) is not None:
                object.__setattr__(self, name, finite_scalar(getattr(self, name), name))
        if self.axial_force is not None and self.axial_force < 0:
            raise ValueError("axial_force must not be negative: a bolt is tightened in tension")


@dataclass(frozen=True, eq=False)
class PointMass:
    """A rigid body carried by a link's point: ``mass`` (kg), with its centre of mass at the point.

    ``rotational_inertia`` is its symmetric 3 x 3 inertia tensor (kg m^2) about the point in global axes, zero by
    default. Put the point of the link where the centre of mass is."""

    mass: float = field(kw_only=True)
    rotational_inertia: np.ndarray | None = field(default=None, kw_only=True)

    def __post_init__(self):
        refuse_text("mass", self.mass)
        refuse_text("rotational_inertia", self.rotational_inertia)
        mass = finite_scalar(self.mass, "mass")
        if mass <= 0:
            raise ValueError("mass must be positive")
        inertia = np.zeros((3, 3)) if self.rotational_inertia is None else real_array(self.rotational_inertia,
                                                                                     "rotational_inertia")
        if inertia.shape != (3, 3) or np.max(np.abs(inertia - inertia.T)) > 1e-12 * np.max(np.abs(inertia)):
            raise ValueError("rotational_inertia must be a symmetric 3 x 3 tensor")
        principal = np.linalg.eigvalsh(inertia)
        # a real body: the largest principal inertia is at most the sum of the other two
        if principal[0] < -1e-12 * principal[2] or principal[2] > (1 + 1e-9) * (principal[0] + principal[1]):
            raise ValueError("rotational_inertia is not that of a rigid body: principal values must not be negative and "
                             "none may exceed the sum of the other two")
        inertia.flags.writeable = False
        object.__setattr__(self, "mass", mass)
        object.__setattr__(self, "rotational_inertia", inertia)


@dataclass(frozen=True, eq=False)
class ConnectionPoint(ResultSurface):
    """One link's point: its motion and the loads on it. Moments are about the point, right-handed.

    ``applied_*`` is the caller's load and ``reaction_*`` the external support on prescribed components. ``force`` and
    ``moment`` are what the link passes to its faces: those two plus the springs on the point.
    """

    displacement: np.ndarray
    rotation: np.ndarray
    applied_force: np.ndarray
    applied_moment: np.ndarray
    reaction_force: np.ndarray
    reaction_moment: np.ndarray
    force: np.ndarray
    moment: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"displacement": "m", "rotation": "rad", "applied_force": "N", "applied_moment": "N m",
                              "reaction_force": "N", "reaction_moment": "N m", "force": "N", "moment": "N m"})


@dataclass(frozen=True, eq=False)
class SpringLoad(ResultSurface):
    """Force and moment of a spring on its first point's side, in global axes, the moment about the spring position."""

    force: np.ndarray
    moment: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"force": "N", "moment": "N m"})


@dataclass(frozen=True, eq=False)
class PretensionState(ResultSurface):
    """Overlap (positive shortens the bolt) and axial force (positive in tension) of a pretension section."""

    adjustment: float
    axial_force: float

    BASIS = "3d"
    UNITS = MappingProxyType({"adjustment": "m", "axial_force": "N"})


@dataclass(frozen=True, eq=False)
class ConnectedElasticity3DResult(Elasticity3DResult):
    """An ``Elasticity3DResult`` with the state of every link point, spring and pretension section by name.

    ``bond_force`` is the force on each node from all its connections: links, sections and bonded interfaces. Internal
    minus applied force (``residual_force``) equals ``reaction_force`` plus ``bond_force``.
    """

    points: Mapping = field(kw_only=True)
    springs: Mapping = field(kw_only=True)
    pretension_sections: Mapping = field(kw_only=True)
    _perfect_bond_force: np.ndarray = field(repr=False, kw_only=True)

    def bond_resultant(self, face_tag, *, position, face_indices=None):
        """As ``Elasticity3DResult.bond_resultant``, for the tags of ``bonded_interfaces``."""
        bonds = replace(self, bond_force=self._perfect_bond_force)
        return Elasticity3DResult.bond_resultant(bonds, face_tag, position=position, face_indices=face_indices)


def _named(name, value, kinds):
    if value is None:
        return {}
    if not isinstance(value, Mapping) or any(not isinstance(key, str) for key in value):
        raise ValueError(f"{name} must map names to {' or '.join(kind.__name__ for kind in kinds)}")
    for key, entry in value.items():
        if not isinstance(entry, kinds):
            raise TypeError(f"{name}[{key!r}] must be a {' or '.join(kind.__name__ for kind in kinds)}")
    return dict(value)


def _point_loads(name, value, links):
    if value is None:
        return {}
    refuse_text(name, value)
    if not isinstance(value, Mapping):
        raise ValueError(f"{name} must map link names to Cartesian vectors")
    for key in value:
        if key not in links:
            raise ValueError(f"{name} names {key!r}, which is not a link")
    return {key: _vector(name, vector) for key, vector in value.items()}


def _prescribed_points(value, links):
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ValueError("prescribed_points must map (link name, component) to a value")
    refuse_text("prescribed_points", value)
    held = {}
    for key, number in value.items():
        if (not isinstance(key, tuple) or len(key) != 2 or key[0] not in links
                or key[1] not in _connections3d.COMPONENTS):
            raise ValueError(f"prescribed_points keys must be (link name, component) with a component of "
                             f"{', '.join(_connections3d.COMPONENTS)}; got {key!r}")
        if isinstance(links[key[0]], DistributingLink):
            raise ValueError(f"the point of the distributing link {key[0]!r} follows its faces and cannot be prescribed; "
                             "hold it with a PointSpring to ground")
        held.setdefault(key[0], {})[_connections3d.COMPONENTS.index(key[1])] = finite_scalar(
            number, "prescribed_points")
    return held


def connected_system(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, links, prescribed_points, springs,
            pretension_sections, bonded_interfaces, force=None, moment=None, body_force_density=None, traction=None):
    """The checked operator and the loads on its points."""
    _elasticity3d.refuse_mechanical_text(youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density,
                                         traction)
    links = _named("links", links, (RigidLink, DistributingLink))
    loads = _point_loads("force", force, links), _point_loads("moment", moment, links)
    springs = _named("springs", springs, (PointSpring,))
    sections = _named("pretension_sections", pretension_sections, (PretensionSection,))
    bonds = () if bonded_interfaces is None else bonded_interfaces
    if isinstance(bonds, (str, bytes)) or not isinstance(bonds, (list, tuple)):
        raise ValueError("bonded_interfaces must be a sequence of pairs of exterior face tags")
    system = _connections3d.Connected(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
        prescribed={} if prescribed_displacement is None else prescribed_displacement,
        links=[(name, link, isinstance(link, DistributingLink)) for name, link in links.items()],
        prescribed_points=_prescribed_points(prescribed_points, links), springs=list(springs.items()),
        sections=list(sections.items()), bonds=list(bonds), body_force_density=body_force_density, traction=traction)
    return system, loads


def solve_connected_elasticity_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement=None, links=None,
                                  prescribed_points=None, force=None, moment=None, springs=None,
                                  pretension_sections=None, bonded_interfaces=None, body_force_density=None,
                                  traction=None):
    """Solve static linear 3D elasticity with links, springs and pretension sections on a Mesh3D or QuadraticMesh3D.

    Materials, ``prescribed_displacement``, ``body_force_density`` and ``traction`` are those of
    ``solve_elasticity_3d``. ``links`` maps names to ``RigidLink`` or ``DistributingLink``. ``force`` (N) and ``moment``
    (N m) map link names to Cartesian vectors on their points. ``prescribed_points`` maps ``(link name, component)``
    to metres (``ux``, ``uy``, ``uz``) or radians (``rx``, ``ry``, ``rz``) for rigid links. ``springs`` maps names to
    ``PointSpring`` and ``pretension_sections`` names to ``PretensionSection``. ``bonded_interfaces`` lists pairs of
    matching face tags that share their displacement. A node may belong to one rigid link, section or bond only.

    A bolt is tightened with one solve and loaded with the next: give ``axial_force`` first, then
    ``adjustment=first.pretension_sections[name].adjustment`` with the service loads. The model has no contact.
    Anything that can move without strain or spring energy is refused with ``ValueError``.
    """
    system, loads = connected_system(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
        prescribed_displacement=prescribed_displacement, links=links, prescribed_points=prescribed_points,
        springs=springs, pretension_sections=pretension_sections, bonded_interfaces=bonded_interfaces,
        force=force, moment=moment, body_force_density=body_force_density, traction=traction)
    warn_joined_solids(mesh, system)
    return _answer(system, loads)


def solve_connected_keeping(mesh, **given):
    """``solve_connected_elasticity_3d`` and the system it solved, with its matrix and factor, for ``_connected_error.StressJumps``.
    The system is as large as the solve: drop it soon."""
    system, loads = connected_system(mesh, **{"links": None, "prescribed_points": None, "springs": None, "pretension_sections": None,
                                              "bonded_interfaces": None, "prescribed_displacement": None, **given})
    warn_joined_solids(mesh, system)
    return _answer(system, loads), system


def _answer(system, loads):
    load = system.load(*loads)
    fields, points, spring_loads, sections = system.fields(system.solve(load), load)
    return ConnectedElasticity3DResult(
        **fields, points=MappingProxyType({name: ConnectionPoint(**values) for name, values in points.items()}),
        springs=MappingProxyType({name: SpringLoad(**values) for name, values in spring_loads.items()}),
        pretension_sections=MappingProxyType({name: PretensionState(**values) for name, values in sections.items()}))


def solve_connected_modes_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement=None,
                             links=None, prescribed_points=None, springs=None, point_masses=None,
                             bonded_interfaces=None, mode_count=1):
    """Lowest undamped natural frequencies of a Mesh3D or QuadraticMesh3D with links, springs and point masses.

    ``point_masses`` maps link names to ``PointMass``. The other connections are those of
    ``solve_connected_elasticity_3d``; supports and ``prescribed_points`` must be zero and hold every rigid motion,
    with springs counted as holding. A tightened and locked bolt is a bonded pair here: list the two sides of its
    section in ``bonded_interfaces``. Preload does not change the frequencies. Returns a ``StructuralModes3DResult``;
    its mass normalization includes the point masses. Linear tetrahedra are far too stiff in bending: a
    ``LinearTetrahedraLockingWarning`` (from the shape) or a ``LockingWarning`` (from the modes) tells when, and a
    QuadraticMesh3D removes it.
    """
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("connected modes take a galerkin.Mesh3D or QuadraticMesh3D")
    refuse_text("mass_density", mass_density)
    refuse_text("mode_count", mode_count)
    count = positive_integer(mode_count, "mode_count")
    system, _ = connected_system(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
        prescribed_displacement=prescribed_displacement, links=links, prescribed_points=prescribed_points,
        springs=springs, pretension_sections=None, bonded_interfaces=bonded_interfaces)
    if np.any(system.known):
        raise ValueError("structural dynamics require zero prescribed displacement")
    masses = _named("point_masses", point_masses, (PointMass,))
    for name in masses:
        if name not in system.index:
            raise ValueError(f"point_masses names {name!r}, which is not a link")
    told = warn_joined_solids(mesh, system)
    values, shapes, residual, estimate = system.modes(
        mass_density, [(name, body.mass, body.rotational_inertia) for name, body in masses.items()], count)
    _structural_eigen.warn_rounding(estimate)
    if not told:                                                      # one warning for one cause
        _structural_eigen.warn_locking(mesh, shapes, youngs_modulus, poisson_ratio, connected=(system, values))
    return StructuralModes3DResult(np.sqrt(values) / (2 * np.pi), shapes, residual, estimate)
