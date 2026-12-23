# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A fine local model driven by a coarse global solution on the faces where it is cut out.

The global finite element field itself, not a refit of it, prescribes the displacement (or temperature) of every local node on
the cut faces; loads, supports and materials inside the local model are the caller's. On each cut face the traction (or
normal heat flux) of both models is compared at the centroids of the local tetrahedra behind it; forces and heat rates are
integrated on the face itself.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np

from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._quadratic_bulk3d import tet10_basis
from .core.checks import finite_scalar, real_array
from .coupling.transfer3d import Source, TransferRefused, boundary_faces, evaluate_at
from .elasticity3d import Elasticity3DResult, solve_elasticity_3d
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .thermal3d import QuadraticSteadyHeat3DResult, SteadyHeat3DResult, solve_steady_heat_3d

__all__ = ["CutHeat3D", "CutTraction3D", "SubmodelCutWarning", "SubmodelElasticity3DResult", "SubmodelSteadyHeat3DResult",
           "SubmodelStressChange3D", "compare_submodel_stress_3d", "solve_submodel_elasticity_3d", "solve_submodel_steady_heat_3d"]

#: a cut whose mean local traction (or flux) is below this fraction of the largest in the model carries none
NO_TRACTION = 1e-12
#: relative difference on a cut above which the solve warns: in 18 development cases (a twisted cantilever, stress near its middle) all
#: submodels within 5 % of a fine solution stayed below 0.27 and all with 50 % error or more exceeded 0.9
CUT_WARNING = 0.3
_CENTROID = np.full(4, 0.25)
_LIMITS = ("It is not an error bound: it mixes a cut too near the detail, a coarse global mesh and a coarse local mesh, and it "
           "does not show how much of the difference reaches the result of interest. A cut that is too near can stay unnoticed: move "
           "it outward by at least a factor of 2 from the detail and compare the peak. The change is not the remaining error, and a "
           "small change does not show that the global model is right: both pieces inherit its error.")


class SubmodelCutWarning(RuntimeWarning):
    """The local and the global model disagree strongly on a cut."""


@dataclass(frozen=True, eq=False)
class CutTraction3D(ResultSurface):
    """Tractions that the removed material exerts on the local model through one cut, in both models.

    ``relative_traction_difference`` is sqrt(sum A |t_local - t_global|^2 / sum A |t_local|^2): nan where neither model carries a
    traction, infinite where only the global one does. ``force`` and ``moment`` (about ``centroid``) integrate the local traction, ``global_force`` and ``global_moment`` the global one.
    ``reaction_force`` sums the local model's nodal reactions on the cut; it includes those of supports on the same nodes.
    ``stress_ratio`` is the largest von Mises stress behind the cut over the largest in the local model.
    """

    area: float
    centroid: np.ndarray
    relative_traction_difference: float
    force: np.ndarray
    global_force: np.ndarray
    moment: np.ndarray
    global_moment: np.ndarray
    reaction_force: np.ndarray
    stress_ratio: float

    BASIS = "3d"
    UNITS = MappingProxyType({"area": "m^2", "centroid": "m", "relative_traction_difference": "1", "force": "N",
                              "global_force": "N", "moment": "N m", "global_moment": "N m", "reaction_force": "N",
                              "stress_ratio": "1"})


@dataclass(frozen=True, eq=False)
class CutHeat3D(ResultSurface):
    """Heat that enters the local model through one cut, in both models.

    ``relative_heat_flux_difference`` is that of ``CutTraction3D`` for the normal heat flux. ``heat_rate`` integrates the local flux,
    ``global_heat_rate`` the global one; ``reaction_heat_rate`` sums the local model's nodal reactions on the cut.
    """

    area: float
    relative_heat_flux_difference: float
    heat_rate: float
    global_heat_rate: float
    reaction_heat_rate: float

    BASIS = "3d"
    UNITS = MappingProxyType({"area": "m^2", "relative_heat_flux_difference": "1", "heat_rate": "W", "global_heat_rate": "W",
                              "reaction_heat_rate": "W"})


def _summary(cuts, name, nodes_outside, largest):
    differences = {tag: getattr(cut, name) for tag, cut in cuts.items()}
    known = {tag: value for tag, value in differences.items() if not np.isnan(value)}
    if known:
        tag = max(known, key=known.get)
        text = f"Largest {name.replace('_', ' ')} on a cut: {known[tag]:.3g} ({tag!r}). {_LIMITS}"
    else:
        text = f"No cut carries a load, so the {name.replace('_', ' ')} is undefined."
    if nodes_outside:
        text += f" {nodes_outside} cut node(s) outside the global mesh took its nearest boundary value, up to {largest:.3g} m away."
    return text


@dataclass(frozen=True, eq=False)
class SubmodelElasticity3DResult(ResultSurface):
    """The local solution ``local``, the comparison per cut face tag ``cuts`` and over all of them ``total``, and the cut nodes that
    lay outside the global mesh within the given limit: their number and largest distance. ``global_result`` is the given one."""

    local: Elasticity3DResult
    cuts: Mapping
    total: CutTraction3D
    nodes_outside: int
    largest_outside_distance: float
    global_result: Elasticity3DResult = field(repr=False)

    BASIS = "3d"
    UNITS = MappingProxyType({"largest_outside_distance": "m"})

    def summary(self):
        """The largest relative traction difference on a cut, and what it cannot show."""
        return _summary(self.cuts, "relative_traction_difference", self.nodes_outside, self.largest_outside_distance)


@dataclass(frozen=True, eq=False)
class SubmodelSteadyHeat3DResult(ResultSurface):
    """As ``SubmodelElasticity3DResult`` for steady heat conduction."""

    local: SteadyHeat3DResult
    cuts: Mapping
    total: CutHeat3D
    nodes_outside: int
    largest_outside_distance: float

    BASIS = "3d"
    UNITS = MappingProxyType({"largest_outside_distance": "m"})

    def summary(self):
        """The largest relative heat flux difference on a cut, and what it cannot show."""
        return _summary(self.cuts, "relative_heat_flux_difference", self.nodes_outside, self.largest_outside_distance)


def _warn(cuts, name, advice):
    high = {tag: getattr(cut, name) for tag, cut in cuts.items() if getattr(cut, name) > CUT_WARNING}
    if high:
        listed = ", ".join(f"{tag!r} {value:.2g}" for tag, value in high.items())
        warnings.warn(f"the {name.replace('_', ' ')} exceeds {CUT_WARNING:g} on: {listed}. The local result may be no better than the global "
                      f"one: refine the global mesh or move the cut away{advice}", SubmodelCutWarning, stacklevel=3)


def _linear(mesh):
    return mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh


def _locate(source, points, limit, what, where, advice):
    """(tetrahedron, barycentric coordinates, distance outside) of points in a mesh; refused beyond ``limit``."""
    try:
        return evaluate_at(source, points, np.zeros(len(points), dtype=int), limit=limit)
    except TransferRefused as exc:
        worst = int(np.argmax(exc.distances))
        place = ", ".join(f"{x:.6g}" for x in np.asarray(points)[exc.nodes[worst]])
        raise ValueError(f"{len(exc.nodes)} of {len(points)} {what} lie outside {where}, the farthest {exc.distances[worst]:.3g} m "
                         f"from it at ({place}) m; allowed: {limit:.3g} m. {advice}") from None


class _Cut:
    """The cut faces of a local mesh and their place in the global one."""

    def __init__(self, mesh, cut_faces, global_mesh, limit, loads):
        for name, value in (("mesh", mesh), ("global_mesh", global_mesh)):
            if not isinstance(value, (Mesh3D, QuadraticMesh3D)):
                raise TypeError(f"{name} must be a galerkin.Mesh3D or a QuadraticMesh3D")
            _linear(value).check()
        refuse_text("outside_distance_limit", limit)
        self.limit = 0.0 if limit is None else finite_scalar(limit, "outside_distance_limit")
        if self.limit < 0:
            raise ValueError("outside_distance_limit must not be negative")
        tags = (cut_faces,) if isinstance(cut_faces, str) else cut_faces
        if (not isinstance(tags, (tuple, list)) or not tags or any(not isinstance(tag, str) for tag in tags)
                or len(set(tags)) != len(tags)):
            raise ValueError("cut_faces must be an exterior face tag of the local mesh or several different ones")
        for tag in tags:
            if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
                raise ValueError(f"cut_faces needs nonempty exterior face tags of the local mesh, got {tag!r}")
            for name, data in loads.items():
                if isinstance(data, Mapping) and tag in data:
                    raise ValueError(f"{name} on the cut face {tag!r}: the global solution prescribes that face")
        self.mesh, self.linear, self.tags = mesh, _linear(mesh), tuple(tags)
        self.nodes = {tag: np.unique(mesh.tagged_faces[tag]) for tag in tags}
        self.all_nodes = np.unique(np.concatenate(list(self.nodes.values())))
        # Regions are dropped: the field is continuous across them, and a cut node on an interface may take either side.
        base = _linear(global_mesh)
        self.source = Source(Mesh3D(base.nodes, base.tets.copy()))
        self.global_mesh = global_mesh
        faces, owner = boundary_faces(self.linear)
        cut = np.concatenate([np.asarray(mesh.tagged_faces[tag])[:, :3] for tag in tags])
        self.of_tag = np.repeat(np.arange(len(tags)), [len(mesh.tagged_faces[tag]) for tag in tags])
        _, key = np.unique(np.sort(np.concatenate([faces, cut]), axis=1), axis=0, return_inverse=True)
        key = key.ravel()
        place = np.empty(key.max() + 1, dtype=int)
        place[key[:len(faces)]] = owner
        self.owner = place[key[len(faces):]]
        corners = self.linear.nodes[cut]
        normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
        self.area = np.linalg.norm(normal, axis=1) / 2
        self.normal = normal / (2 * self.area[:, None])
        #: three edge midpoints of each face (exact for a quadratic integrand), their positions and local coordinates
        self.points = (corners + np.roll(corners, -1, axis=1)) / 2
        behind = self.linear.tets[self.owner]
        weight = (behind[:, None, :] == cut[:, :, None]).astype(float)
        self.on_face = (weight + np.roll(weight, -1, axis=1)) / 2

    def locate(self, points, what):
        """(tetrahedron, barycentric coordinates, distance) in the global mesh."""
        return _locate(self.source, points, self.limit, what, "the global mesh",
                       "Move the cut inside the global mesh, or raise outside_distance_limit where a fine curved surface sticks "
                       "out of coarse facets")

    def boundary_values(self, field, tets):
        """The global finite element field at every cut node, with the number and largest distance of those outside."""
        tet, bary, distance = self.locate(self.mesh.nodes[self.all_nodes], "cut nodes")
        shape = bary if tets.shape[1] == 4 else tet10_basis(bary)[0]
        corner = field[tets[tet]]
        # Differences to the first node keep a uniform field exact.
        values = corner[:, 0] + np.einsum("na,na...->n...", shape[:, 1:], corner[:, 1:] - corner[:, :1])
        return values, int(np.sum(distance > 0)), float(distance.max())

    def behind(self):
        """The comparison points, the centroids of the local tetrahedra behind the cut: (local, global) (tetrahedron, coordinates)."""
        points = self.linear.nodes[self.linear.tets[self.owner]].mean(axis=1)
        return (self.owner, np.tile(_CENTROID, (len(points), 1))), self.locate(points, "comparison points")[:2]

    def face(self):
        """As ``behind`` for the three integration points of every cut face, face after face."""
        return ((np.repeat(self.owner, 3), self.on_face.reshape(-1, 4)),
                self.locate(self.points.reshape(-1, 3), "integration points")[:2])


def _relative_difference(area, local, other, largest):
    """sqrt(sum A |local - other|^2 / sum A |local|^2); a side below NO_TRACTION of ``largest`` counts as zero: nan when both are
    zero, infinite when only the local one is."""
    size, reference = (np.sqrt(np.sum(area[:, None] * values ** 2) / np.sum(area)) for values in (local, other))
    if not size > NO_TRACTION * largest:
        return float("inf") if reference > NO_TRACTION * largest else float("nan")
    return float(np.sqrt(np.sum(area[:, None] * (local - other) ** 2) / np.sum(area)) / size)


def _flux_field(result, mesh):
    """-k grad T of a heat result of either element order, at (tetrahedron, barycentric coordinates)."""
    quadratic = _quadratic_mesh(result)
    if quadratic is None:
        return lambda tet, bary: result.heat_flux[tet]
    conductivity = np.asarray(result.thermal_conductivity)

    def flux(tet, bary):
        corners = mesh.nodes[mesh.tets[tet]]
        inverse = np.linalg.inv(corners[:, 1:] - corners[:, :1])
        gradients = np.concatenate([-inverse.sum(axis=2)[:, :, None], inverse], axis=2).swapaxes(1, 2)
        nodal = result.full_temperature[quadratic.tets[tet]]
        slope = np.einsum("nak,nki,na->ni", tet10_basis(bary)[1], gradients, nodal - nodal[:, :1])
        return -conductivity[tet, None] * slope

    return flux


def _quadratic_mesh(result):
    return result.quadratic_mesh if isinstance(result, QuadraticSteadyHeat3DResult) else None


def _von_mises(stress):
    deviator = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    return np.sqrt(1.5 * np.einsum("nij,nij->n", deviator, deviator))


def solve_submodel_elasticity_3d(mesh, *, cut_faces, global_mesh, global_result, youngs_modulus, poisson_ratio,
                                 prescribed_displacement=None, traction=None, body_force_density=None,
                                 outside_distance_limit=None):
    """Solve a local model whose cut faces take the displacement of a global solution.

    ``mesh`` is the local mesh in the position of the global one, a ``Mesh3D`` or a straight-sided ``QuadraticMesh3D`` in metres;
    ``cut_faces`` is one of its exterior face tags or several. ``global_result`` is the ``Elasticity3DResult`` of ``global_mesh``,
    linear or quadratic. Materials, supports and loads are those of ``solve_elasticity_3d`` and apply to the local model
    only: give it the loads that the global model has there. A component in ``prescribed_displacement`` wins over the cut.

    A cut node outside the global mesh is refused unless it is within ``outside_distance_limit`` (m, default 0) of it; it then
    takes the displacement of the nearest boundary point. The result compares the tractions of both models on each cut;
    a relative difference above 0.3 gives a ``SubmodelCutWarning``.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density)):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    if not isinstance(global_result, Elasticity3DResult) or global_result.stress_field is None:
        raise TypeError("global_result must be the Elasticity3DResult of a solve on global_mesh")
    cut = _Cut(mesh, cut_faces, global_mesh, outside_distance_limit, {"traction": traction})
    field = real_array(global_result.displacement, "global_result.displacement")
    base = _linear(global_mesh)
    if field.shape != global_mesh.nodes.shape or len(global_result.stress) != base.num_tets:
        raise ValueError(f"global_result belongs to another mesh: it has {len(field)} nodes and {len(global_result.stress)} tetrahedra, "
                         f"global_mesh has {global_mesh.num_nodes} and {base.num_tets}")
    values, outside, largest = cut.boundary_values(field, global_mesh.tets)
    prescribed = {(int(node), axis): float(value[axis]) for node, value in zip(cut.all_nodes, values) for axis in range(3)}
    if prescribed_displacement is not None:
        if not isinstance(prescribed_displacement, Mapping):
            raise ValueError("prescribed_displacement must map (node, component) to metres")
        prescribed.update(prescribed_displacement)
    local = solve_elasticity_3d(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                prescribed_displacement=prescribed, traction=traction, body_force_density=body_force_density)

    fields = local.stress_field, global_result.stress_field
    stress = [solved.stress_at(*place) for solved, place in zip(fields, cut.behind())]
    inner, outer = (np.einsum("fij,fj->fi", s, cut.normal) for s in stress)
    on_face = [np.einsum("fqij,fj->fqi", solved.stress_at(*place).reshape(-1, 3, 3, 3), cut.normal) * cut.area[:, None, None] / 3
               for solved, place in zip(fields, cut.face())]
    equivalent = _von_mises(stress[0])
    highest = max(float(_von_mises(local.stress).max()), float(equivalent.max()))
    size = max(float(np.abs(s).max()) for s in (local.stress, *stress))

    def compare(chosen, nodes):
        area = cut.area[chosen]
        centroid = area @ cut.points[chosen].mean(axis=1) / area.sum()
        arm = cut.points[chosen] - centroid
        forces = [f[chosen] for f in on_face]
        moments = [np.cross(arm, f).sum(axis=(0, 1)) for f in forces]
        return CutTraction3D(
            float(area.sum()), centroid, _relative_difference(area, inner[chosen], outer[chosen], size),
            forces[0].sum(axis=(0, 1)), forces[1].sum(axis=(0, 1)), *moments, local.reaction_force[nodes].sum(axis=0),
            float(equivalent[chosen].max()) / highest if highest > 0 else float("nan"))

    cuts = {tag: compare(cut.of_tag == i, cut.nodes[tag]) for i, tag in enumerate(cut.tags)}
    _warn(cuts, "relative_traction_difference", "" if base is not global_mesh else
          "; the global mesh has linear tetrahedra, which are far too stiff in bending: try a QuadraticMesh3D")
    return SubmodelElasticity3DResult(local, MappingProxyType(cuts), compare(cut.of_tag >= 0, cut.all_nodes), outside, largest,
                                      global_result)


def solve_submodel_steady_heat_3d(mesh, *, cut_faces, global_mesh, global_result, thermal_conductivity,
                                  prescribed_temperature=None, heat_source_density=None, inward_heat_flux=None,
                                  convection=None, outside_distance_limit=None):
    """Solve steady heat conduction in a local model whose cut faces take the temperature of a global solution.

    ``mesh`` is a ``Mesh3D``, or a straight-sided ``QuadraticMesh3D`` for a local solve of element order 2 (node numbers are then
    those of the quadratic mesh). ``global_result`` is the ``SteadyHeat3DResult`` of ``global_mesh``, of element order 1 or 2. The other arguments are those of ``solve_steady_heat_3d`` on the local model, and those of
    ``solve_submodel_elasticity_3d``. A node in ``prescribed_temperature`` wins over the cut.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity), ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    if not isinstance(global_result, SteadyHeat3DResult):
        raise TypeError("global_result must be the SteadyHeat3DResult of a solve on global_mesh")
    cut = _Cut(mesh, cut_faces, global_mesh, outside_distance_limit,
               {"inward_heat_flux": inward_heat_flux, "convection": convection})
    base = _linear(global_mesh)
    if len(global_result.temperature) != base.num_nodes or len(global_result.heat_flux) != base.num_tets:
        raise ValueError(f"global_result belongs to another mesh: it has {len(global_result.temperature)} nodes and "
                         f"{len(global_result.heat_flux)} tetrahedra, global_mesh has {base.num_nodes} and {base.num_tets}")
    quadratic = _quadratic_mesh(global_result)
    if quadratic is None:
        field, tets = real_array(global_result.temperature, "global_result.temperature"), base.tets
    else:
        field, tets = np.asarray(global_result.full_temperature, dtype=float), quadratic.tets
    values, outside, largest = cut.boundary_values(field, tets)
    prescribed = {int(node): float(value) for node, value in zip(cut.all_nodes, values)}
    if prescribed_temperature is not None:
        if not isinstance(prescribed_temperature, Mapping):
            raise ValueError("prescribed_temperature must map exterior node indices to temperatures in K")
        prescribed.update(prescribed_temperature)
    local = solve_steady_heat_3d(
        cut.linear, element_order=1 if cut.linear is mesh else 2, thermal_conductivity=thermal_conductivity,
        prescribed_temperature=prescribed, heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux,
        convection=convection)

    fields = (_flux_field(local, cut.linear), _flux_field(global_result, base))
    # Positive into the local model, as reactions are.
    inner, outer = (-np.einsum("fi,fi->f", flux(*place), cut.normal) for flux, place in zip(fields, cut.behind()))
    on_face = [-np.einsum("fqi,fi->f", flux(*place).reshape(-1, 3, 3), cut.normal) * cut.area / 3
               for flux, place in zip(fields, cut.face())]
    size = max(float(np.abs(local.heat_flux).max()), float(np.abs(outer).max()))
    reaction = local.reaction_heat_rate if cut.linear is mesh else local.full_reaction_heat_rate

    def compare(chosen, nodes):
        return CutHeat3D(float(cut.area[chosen].sum()),
                         _relative_difference(cut.area[chosen], inner[chosen, None], outer[chosen, None], size),
                         float(on_face[0][chosen].sum()), float(on_face[1][chosen].sum()), float(reaction[nodes].sum()))

    cuts = {tag: compare(cut.of_tag == i, cut.nodes[tag]) for i, tag in enumerate(cut.tags)}
    _warn(cuts, "relative_heat_flux_difference", "")
    return SubmodelSteadyHeat3DResult(local, MappingProxyType(cuts), compare(cut.of_tag >= 0, cut.all_nodes), outside, largest)


@dataclass(frozen=True, eq=False)
class SubmodelStressChange3D(ResultSurface):
    """Von Mises stress of two submodels at the same points (point,), and ``relative_peak_change``: the change of its largest
    value from the first to the second, relative to the second."""

    first_von_mises_stress: np.ndarray
    second_von_mises_stress: np.ndarray
    relative_peak_change: float

    BASIS = "3d"
    UNITS = MappingProxyType({"first_von_mises_stress": "Pa", "second_von_mises_stress": "Pa", "relative_peak_change": "1"})


def compare_submodel_stress_3d(first, second, *, position, outside_distance_limit=None):
    """Compare two submodels of the same detail at ``position`` (P, 3) in m, the second with its cut farther away.

    This is the check for a cut that is too near, which the comparison on the cut does not show. Use elements of the same size in
    both, so that the change comes from the cut, and move it by at least a factor of 2 from the detail. The change is not the remaining
    error: for a hole-like detail with cuts at r1 and r2 that is roughly change / ((r2/r1)^2 - 1), and can be larger. Nor does a small
    change show that the global model is right: both submodels inherit its error. Both must come from one global result. Points must lie in both local meshes, or within ``outside_distance_limit`` (m,
    default 0) of them, where curved surfaces have different facets.
    """
    for name, value in (("position", position), ("outside_distance_limit", outside_distance_limit)):
        refuse_text(name, value)
    limit = 0.0 if outside_distance_limit is None else finite_scalar(outside_distance_limit, "outside_distance_limit")
    if limit < 0:
        raise ValueError("outside_distance_limit must not be negative")
    points = np.atleast_2d(real_array(position, "position"))
    if points.ndim != 2 or points.shape[1] != 3 or not len(points):
        raise ValueError("position must be Cartesian points (P, 3)")
    stresses = []
    for name, result in (("first", first), ("second", second)):
        if not isinstance(result, SubmodelElasticity3DResult):
            raise TypeError(f"{name} must be the result of solve_submodel_elasticity_3d")
    if first is second:
        raise ValueError("first and second are the same submodel; solve a second one with its cut farther away")
    if first.global_result is not second.global_result:
        raise ValueError("the two submodels come from different global results, so their change does not come from the cut")
    for name, result in (("first", first), ("second", second)):
        solved = result.local.stress_field
        source = Source(Mesh3D(solved.mesh.nodes, solved.mesh.tets.copy()))
        tet, bary, _ = _locate(source, points, limit, "points", f"the local mesh of the {name} submodel",
                               "Choose points that both submodels contain")
        stresses.append(_von_mises(solved.stress_at(tet, bary)))
    peaks = [float(s.max()) for s in stresses]
    return SubmodelStressChange3D(*stresses, abs(peaks[0] - peaks[1]) / peaks[1] if peaks[1] > 0 else float("nan"))
