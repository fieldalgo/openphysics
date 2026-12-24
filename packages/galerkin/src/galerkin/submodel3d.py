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
from scipy.spatial import cKDTree

from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._elasticity3d import body_force_rows
from ._quadratic_bulk3d import tet10_basis
from .core.checks import finite_scalar, real_array
from .coupling.transfer3d import Source, SourceIndex, TransferRefused, boundary_faces, evaluate_at
from .elasticity3d import Elasticity3DResult, solve_elasticity_3d
from .mesh3d import Mesh3D
from .quadratic_mesh3d import TET10_EDGES, QuadraticMesh3D
from .thermal3d import QuadraticSteadyHeat3DResult, SteadyHeat3DResult, solve_steady_heat_3d

__all__ = ["CutHeat3D", "CutTraction3D", "SubmodelCutWarning", "SubmodelElasticity3DResult", "SubmodelLoadWarning",
           "SubmodelSteadyHeat3DResult", "SubmodelStressChange3D", "compare_submodel_stress_3d", "solve_submodel_elasticity_3d", "solve_submodel_steady_heat_3d"]

#: a cut whose mean local traction (or flux) is below this fraction of the largest in the model carries none
NO_TRACTION = 1e-12
#: relative difference on a cut above which the solve warns: in 18 development cases (a twisted cantilever, stress near its middle) all
#: submodels within 5 % of a fine solution stayed below 0.27 and all with 50 % error or more exceeded 0.9
CUT_WARNING = 0.3
#: ... and when detail_faces is given: a forgotten cut listed there reached 0.29, and a hole five radii from the cut
#: gives 0.18, or 0.21 on a coarse linear mesh
DETAIL_WARNING = 0.25
#: relative difference of a material constant of both models behind a cut that counts as another material
OTHER_MATERIAL = 1e-3
#: relative difference between the stored flux of a global heat result and that of its temperature on the given mesh
OTHER_MESH = 1e-6
#: a free face has global material in front of it when this part of a global element's edge ahead of it is inside
AHEAD = 0.25
#: a face is held when the squared part of its normal along held components is at least this
HELD_ACROSS = 0.1
#: a load or support of the global model is absent when all force of the piece at that place is below this share of it; it is reversed below
#: the second and too large above the third share of its signed sum. In complete pieces at a clamp that sum went down to 0.33
ABSENT, REVERSED, TOO_LARGE = 0.1, -0.5, 1.5
#: the global force at a place is a load when its reactions are below this part of the applied forces
LOADED = 0.1
#: a force named as missing must be matched by this part of it in the difference of all forces at its vertices
REAL_PART = 0.5
#: a reversed or too large force must differ by this part of all force there, along all axes together
NOTABLE_PART = 0.1
#: forces below this part of what the cuts carry are not compared; one of 0.0016 bent a slender bar by 2 % of its stress
LEAST_FORCE = 0.001
#: nodes of the piece must sample this part of the hat functions of a place, or it is not compared
SAMPLED = 0.5
#: a global vertex counts as inside the piece up to this part of its shortest edge outside
NEAR = 0.05
_CENTROID = np.full(4, 0.25)
_LIMITS = ("It is not an error bound: it mixes a cut too near the detail, a coarse global mesh and a coarse local mesh, and it "
           "does not show how much of the difference reaches the result of interest. A cut that is too near can stay unnoticed: move "
           "it outward by at least a factor of 2 from the detail and compare the peak. The change is not the remaining error, and a "
           "small change does not show that the global model is right: both pieces inherit its error.")


class SubmodelCutWarning(RuntimeWarning):
    """The local and the global model disagree on a cut, in their load or their material, or a free local face lies inside the global body."""


class SubmodelLoadWarning(SubmodelCutWarning):
    """The global model has a load or a support on the piece that the local model lacks."""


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


def _summary(cuts, name, nodes_outside, largest, inside, detail, compared, blind, apart):
    differences = {tag: getattr(cut, name) for tag, cut in cuts.items()}
    known = {tag: value for tag, value in differences.items() if not np.isnan(value)}
    if known:
        tag = max(known, key=known.get)
        text = f"Largest {name.replace('_', ' ')} on a cut: {known[tag]:.3g} ({tag!r}). {_LIMITS}"
    else:
        text = f"No cut carries a load, so the {name.replace('_', ' ')} is undefined."
    if nodes_outside:
        text += f" {nodes_outside} cut node(s) outside the global mesh took its nearest boundary value, up to {largest:.3g} m away."
    if inside:
        for tags, what in (([tag for tag in inside if tag not in detail], ""), ([tag for tag in inside if tag in detail],
                                                                               ", declared as a detail that it lacks")):
            if tags:
                text += f" Free faces inside the global body{what}: {', '.join(map(repr, tags))}."
    where = f" and not on the global faces {', '.join(map(repr, blind))}, of which it holds too little: check these yourself" if blind else ""
    if not compared:
        loads = ("Loads and supports: NOT CHECKED, because the piece holds no vertex of the global mesh with all its tetrahedra. Check yourself that the "
                 "piece has all that the global model has there.")
    elif apart:
        loads = f"Loads and supports: they DIFFER from those of the global model: {'; '.join(apart)}. Checked at {compared} global vertices{where}."
    else:
        loads = f"Loads and supports: checked against the global model at {compared} of its vertices{where}."
    return f"{loads} {text}"


@dataclass(frozen=True, eq=False)
class SubmodelElasticity3DResult(ResultSurface):
    """The local solution ``local``, the comparison per cut face tag ``cuts`` and over all of them ``total``, and the cut nodes that
    lay outside the global mesh within the given limit: their number and largest distance. ``free_faces_inside`` names the local face tags
    with free faces inside the global body, ``detail_faces`` those that the caller declared as a detail. ``global_result`` is the given one. The loads and
    supports were compared with the global model at ``compared_vertices`` of its vertices (0: not at all), and on ``faces_not_compared``
    only along an edge with another face or not at all; ``load_differences`` holds what differs, in words."""

    local: Elasticity3DResult
    cuts: Mapping
    total: CutTraction3D
    nodes_outside: int
    largest_outside_distance: float
    free_faces_inside: tuple
    detail_faces: tuple
    global_result: Elasticity3DResult = field(repr=False)
    compared_vertices: int
    faces_not_compared: tuple
    load_differences: tuple

    BASIS = "3d"
    UNITS = MappingProxyType({"largest_outside_distance": "m"})

    def summary(self):
        """The largest relative traction difference on a cut, and what it cannot show."""
        return _summary(self.cuts, "relative_traction_difference", self.nodes_outside, self.largest_outside_distance,
                        self.free_faces_inside, self.detail_faces, self.compared_vertices, self.faces_not_compared, self.load_differences)


@dataclass(frozen=True, eq=False)
class SubmodelSteadyHeat3DResult(ResultSurface):
    """As ``SubmodelElasticity3DResult`` for steady heat conduction."""

    local: SteadyHeat3DResult
    cuts: Mapping
    total: CutHeat3D
    nodes_outside: int
    largest_outside_distance: float
    free_faces_inside: tuple
    detail_faces: tuple
    compared_vertices: int
    faces_not_compared: tuple
    load_differences: tuple

    BASIS = "3d"
    UNITS = MappingProxyType({"largest_outside_distance": "m"})

    def summary(self):
        """The largest relative heat flux difference on a cut, and what it cannot show."""
        return _summary(self.cuts, "relative_heat_flux_difference", self.nodes_outside, self.largest_outside_distance,
                        self.free_faces_inside, self.detail_faces, self.compared_vertices, self.faces_not_compared, self.load_differences)


def _warn(cuts, name, advice, more, limit):
    high = {tag: getattr(cut, name) for tag, cut in cuts.items() if getattr(cut, name) > limit}
    if high:
        listed = ", ".join(f"{tag!r} {value:.2g}" for tag, value in high.items())
        warnings.warn(f"the {name.replace('_', ' ')} exceeds {limit:g} on: {listed}. The local result may be no better than the global "
                      f"one: refine the global mesh or move the cut away{advice}{more()}", SubmodelCutWarning, stacklevel=3)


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

    def __init__(self, mesh, cut_faces, global_mesh, limit, loads, detail_faces):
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
        detail = () if detail_faces is None else (detail_faces,) if isinstance(detail_faces, str) else detail_faces
        if not isinstance(detail, (tuple, list)) or any(not isinstance(t, str) or t not in mesh.tagged_faces or t in tags for t in detail):
            raise ValueError("detail_faces must be exterior face tags of the local mesh that are not cut faces")
        self.mesh, self.linear, self.tags = mesh, _linear(mesh), tuple(tags)
        self.detail = set(detail)
        #: tags that need no warning when they lie inside the global body
        self.known = {*tags, *detail, *(tag for data in loads.values() if isinstance(data, Mapping) for tag in data)}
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

    def warn_free_faces(self, held):
        """Tags of the other local faces that carry no load, are not held and have global material in front of them. ``held`` (nodes, 3) marks
        held components; those along a face do not hold it."""
        base, inside = self.source.mesh, []
        index = SourceIndex(base)
        for tag, faces in self.linear.tagged_faces.items():
            if tag in self.known - self.detail or not len(faces):
                continue
            faces = np.asarray(faces)
            corners = self.linear.nodes[faces]
            normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
            normal /= np.linalg.norm(normal, axis=1, keepdims=True)
            free = np.sum(normal ** 2 * held[faces].all(axis=1), axis=1) < HELD_ACROSS
            middle, normal = corners[free].mean(axis=1), normal[free]
            if not len(middle):
                continue
            tet = index.locate(middle).tet
            middle, normal, tet = middle[tet >= 0], normal[tet >= 0], tet[tet >= 0]
            p = base.nodes[base.tets[tet]]
            size = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) ** (1 / 3)
            if len(middle) and np.any(index.locate(middle + AHEAD * size[:, None] * normal).tet >= 0):
                inside.append(tag)
        silent = [tag for tag in inside if tag not in self.detail]
        if silent:
            warnings.warn(f"local faces inside the global body are neither cut, loaded nor held: {', '.join(map(repr, silent))}. If the piece was cut "
                          "out there, add them to cut_faces; if they belong to a detail that the global model lacks, name them in detail_faces",
                          SubmodelCutWarning, stacklevel=3)
        return tuple(inside)

    def warn_material(self, name, local, other):
        """Warn when a constant of the material behind the cut differs: (face, ...) values of the two models."""
        axes = tuple(range(1, local.ndim))
        change = np.abs(local - other).max(axis=axes) / np.abs(other).max(axis=axes) if axes else np.abs(local / other - 1)
        differs = change > OTHER_MATERIAL
        if np.any(differs):
            tags = ", ".join(repr(tag) for i, tag in enumerate(self.tags) if np.any(differs & (self.of_tag == i)))
            warnings.warn(f"the {name} behind the cut differs from that of the global model by up to {change.max():.3g} (relative) on {tags}: "
                          "both models need the same material there", SubmodelCutWarning, stacklevel=3)

    def warn_missing(self, local, body, holds, applied, held, source, carried, unit, repeat):
        """Warn when the piece lacks an external force of the global model: a load, a support or a source.

        ``local`` (dofs of the piece, components) is its force from loads and supports together, ``body`` the part of it from the body force,
        ``holds`` marks the components that its supports hold.
        ``applied`` and ``held`` are the loads and reactions of the global model on its dofs or vertices, ``source`` the part of ``applied`` from
        the body force where that is known, else None. ``carried`` is the size of what passes the cuts. The linear hat functions of the global
        vertices weigh both models, so the meshes need not match. Only vertices whose tetrahedra all lie in the piece and away from the cuts are
        compared. Returns their number, the tags of global faces
        that touch the piece without one of their own, which lies on no other face, and the texts of the warning."""
        base, rounding = self.source.mesh, NO_TRACTION * np.abs(applied + held).sum(axis=0)
        applied, held = (_on_vertices(force, self.global_mesh) for force in (applied, held))
        used, inside = self._inner_vertices()
        corner, weight = self._hats(self.mesh.nodes[:len(local)])

        def gathered(force):
            """Forces at the nodes of the piece brought to the vertices of the global mesh."""
            out = np.zeros((base.num_nodes, force.shape[1]))
            for k in range(4):
                np.add.at(out, corner[:, k], weight[:, k, None] * force)
            return out

        volume = _shape_volumes(base)
        # Near ``volume`` where the nodes of the piece are dense enough to sample the hat functions.
        reached = gathered(_shape_volumes(self.mesh if len(local) == self.mesh.num_nodes else self.linear)[:, None])[:, 0]
        least = np.maximum(LEAST_FORCE * carried, rounding)
        # How far all force together differs, whatever part of it the split below takes for a body force,
        # less what the uneven nodes of the piece alone can make of it.
        whole = applied + held
        uneven = np.abs(np.divide(reached, volume, out=np.ones_like(volume), where=volume > 0) - 1)
        apart, holds = np.abs(whole - gathered(local)) - uneven[:, None] * np.abs(whole), gathered(holds[:len(local), :held.shape[1]].astype(float)) > 0

        def compare(member, load, reaction, forces):
            """The differences of a place with ``forces`` of the piece: their sum and their size at the global vertices."""
            if not reached[member].sum() > SAMPLED * volume[member].sum():
                return None
            crowded = max(1.0, reached[member].sum() / volume[member].sum())      # the nodes of a coarse piece can count more
            return self._differences(load[member], reaction[member], *(force[member] for force in forces), least, crowded, apart[member], holds[member])

        tags = {}
        for tag, faces in self.global_mesh.tagged_faces.items():      # every exterior face has a tag
            tags[tag] = np.zeros(base.num_nodes, dtype=bool)
            tags[tag][np.asarray(faces)[:, :3]] = True
        count, texts, blind = sum(tag.astype(int) for tag in tags.values()), [], []
        within = count == 0
        if source is None:
            source = np.zeros_like(applied)
            mean = within & used if np.any(within & used) else within
            if np.any(mean):
                source = applied[mean].sum(axis=0) / volume[mean].sum() * volume[:, None]
                source[within] = applied[within]
            else:
                body = np.zeros_like(body)      # no vertex inside: body and surface forces of the global model cannot be told apart
        applied, local, zero = applied - source, local - body, np.zeros_like(held)
        # Not "too large": on a coarse piece the error of sampling a body force that varies can be many times a small nodal force.
        lacking = [row for row in compare(used, source, zero, (gathered(body), gathered(np.abs(body)))) or [] if row[2] < TOO_LARGE]
        if lacking:
            texts.append(self._describe("inside the body", used, source, zero, lacking, unit))
        given, forces, places = applied + held, (gathered(local), gathered(np.abs(local))), {}
        for tag, member in tags.items():
            if compare(member & used, applied, held, forces) is not None:
                places[tag] = member & used
            if not np.any(member & used & (count == 1)) and np.any(inside[np.asarray(self.global_mesh.tagged_faces[tag])[:, :3]].all(axis=1)):
                blind.append(tag)
        while places:
            lacking = {}
            for tag, member in places.items():
                rows = compare(member, applied, held, forces) or []
                own = compare(member & (count == 1), applied, held, forces) or []      # at an edge the force of the other face may hide it
                lacking[tag] = sorted(rows + [row for row in own if row[0] not in [axis for axis, *_ in rows]], key=lambda row: -row[1])
            # A face that shares only an edge with the right one has the force on few of its vertices.
            tag = max(lacking, key=lambda name: max((row[1] * _spread(given[places[name], row[0]]) for row in lacking[name]), default=0.0))
            if not lacking[tag]:
                break
            member = places.pop(tag)
            texts.append(self._describe(f"on the global face {tag!r}", member, applied, held, lacking[tag], unit))
            places = {name: other & ~member for name, other in places.items()}
        if not np.any(used):
            near = np.unique(corner)
            force = np.abs(applied + source + held)[near].sum(axis=0)
            if np.any(force > least):
                warnings.warn("the loads and supports of the piece were NOT CHECKED, because it holds no vertex of the global mesh with all its tetrahedra, and "
                              f"the global model has loads or supports there: check yourself that the piece has them ({repeat})", SubmodelLoadWarning, stacklevel=3)
        if texts:
            warnings.warn(f"loads or supports of the piece differ from those that the global model has there: {'; '.join(texts)}. The cut does not bring them "
                          f"along: repeat them on the piece with {repeat}. A load inside the body can count on its faces too. If the piece has them "
                          "all, a cut face is missing", SubmodelLoadWarning, stacklevel=3)
        return int(used.sum()), tuple(blind), tuple(texts)

    @staticmethod
    def _differences(applied, held, found, size, least, crowded, apart, holds):
        """[(component, force, share that the piece has, what is wrong)] of a place, the largest force first."""
        given = applied + held
        total, out = np.abs(given).sum(axis=0), []
        for axis in np.argsort(-total):
            if total[axis] > least[axis]:
                share = np.sign(given[:, axis]) @ found[:, axis] / total[axis]
                load = np.abs(held[:, axis]).sum() < LOADED * np.abs(applied[:, axis]).sum()      # a reaction is a result: it may change
                wrong = ("lacks" if size[:, axis].sum() < ABSENT * total[axis] else "has reversed" if load and share < REVERSED else
                         f"has {share:.2g} times" if load and share > TOO_LARGE * crowded else None)
                if wrong and apart[:, axis].sum() <= REAL_PART * total[axis]:
                    continue      # only the split into body and surface forces differs
                if wrong != "lacks" and wrong and apart[:, axis].sum() <= NOTABLE_PART * total.sum():
                    continue      # a force that crosses 0 there is small along this axis, and its share means nothing
                if wrong == "lacks" and np.any(holds[:, axis]) and np.abs(held[:, axis]).sum() > np.abs(applied[:, axis]).sum():
                    continue      # the support is there; its force differs because the global model is poor
                if wrong:
                    out.append((axis, total[axis], share, wrong))
        return out

    def _describe(self, place, member, applied, held, rows, unit):
        size = np.abs(applied[member] + held[member])
        where = size.sum(axis=1) @ self.source.mesh.nodes[member] / size.sum()
        parts = []
        for axis, force, _, wrong in rows:
            kind = "support" if np.abs(held[member, axis]).sum() > np.abs(applied[member, axis]).sum() else "load"
            along = f" along {'xyz'[axis]}" if size.shape[1] == 3 else ""
            parts.append(f"the piece {wrong} a {kind} of {force:.3g} {unit}{along}")
        return f"{place} around ({', '.join(f'{x:.4g}' for x in where)}) m {', '.join(parts)}"

    def _hats(self, points):
        """(corners (n, 4) of the global tetrahedron at each point or nearest to it, their linear shape functions there)."""
        tet, bary, _ = evaluate_at(self.source, points, np.zeros(len(points), dtype=int), limit=np.inf)
        return self.source.mesh.tets[tet], bary

    def _inner_vertices(self):
        """Masks of the global vertices: those whose tetrahedra all lie in the piece and whose hat function is zero on the cuts, and all in the piece."""
        base = self.source.mesh
        x, tets = base.nodes, base.tets
        shortest = np.full(base.num_nodes, np.inf)
        for i, j in TET10_EDGES:
            length = np.linalg.norm(x[tets[:, i]] - x[tets[:, j]], axis=1)
            np.minimum.at(shortest, tets[:, i], length)
            np.minimum.at(shortest, tets[:, j], length)
        near = NEAR * np.where(np.isfinite(shortest), shortest, 0.0)
        low, high = self.linear.nodes.min(axis=0), self.linear.nodes.max(axis=0)
        within = np.flatnonzero(np.all((x >= low - near[:, None]) & (x <= high + near[:, None]), axis=1))
        inside = np.zeros(base.num_nodes, dtype=bool)
        if len(within):
            piece = Source(Mesh3D(self.linear.nodes, self.linear.tets.copy()))
            distance = evaluate_at(piece, x[within], np.zeros(len(within), dtype=int), limit=np.inf)[2]
            inside[within] = distance <= near[within]
        used = np.ones(base.num_nodes, dtype=bool)
        used[tets[~inside[tets].all(axis=1)]] = False
        used[np.setdiff1d(np.arange(base.num_nodes), tets)] = False
        corner, weight = self._hats(np.concatenate([self.mesh.nodes[self.all_nodes], self.points.reshape(-1, 3)]))
        used[corner[weight > 1e-6]] = False
        return used, inside

    @property
    def limit_of_difference(self):
        return DETAIL_WARNING if self.detail else CUT_WARNING

    def jump_advice(self):
        """A hint for global meshes with a crack or an open joint: separate nodes at one position."""
        nodes = self.source.mesh.nodes[np.unique(boundary_faces(self.source.mesh)[0])]
        if not cKDTree(nodes).query_pairs(1e-9 * np.ptp(nodes, axis=0).max()):
            return ""
        return ("; the global mesh has separate nodes at one position, as at a crack or an open joint: its displacement jumps there, and a cut that "
                "crosses it takes the value of one side only, so lead the cut around it")

    def face(self):
        """As ``behind`` for the three integration points of every cut face, face after face."""
        return ((np.repeat(self.owner, 3), self.on_face.reshape(-1, 4)),
                self.locate(self.points.reshape(-1, 3), "integration points")[:2])


def _spread(force):
    """The part of the vertices that carry a force."""
    size = np.abs(force)
    return np.mean(size > 1e-3 * size.max())


def _node_volumes(mesh, density):
    """(nodes, components): the integral of the shape function of every node times ``density``, a row for all tetrahedra or one per tetrahedron."""
    weight = np.full(4, 1 / 4) if isinstance(mesh, Mesh3D) else np.array([-1 / 20] * 4 + [1 / 5] * 6)
    rows = _linear(mesh).volumes()[:, None] * np.reshape(density, (-1, np.shape(density)[-1]))
    out = np.zeros((mesh.num_nodes, rows.shape[1]))
    np.add.at(out, mesh.tets, weight[:, None] * rows[:, None, :])
    return out


def _shape_volumes(mesh):
    """The integral of the shape function of every node, m^3."""
    return _node_volumes(mesh, np.ones(1))[:, 0]


def _body_force(mesh, density):
    """The nodal forces (nodes, 3) of a body force."""
    return np.zeros((mesh.num_nodes, 3)) if density is None else _node_volumes(mesh, body_force_rows(density, len(mesh.tets)))


def _on_vertices(force, mesh):
    """Nodal forces weighed with the linear hat functions of the vertices: a mid-edge node gives half to each end of its edge."""
    count = _linear(mesh).num_nodes
    if len(force) == count:
        return np.array(force, dtype=float)
    out = np.array(force[:count], dtype=float)
    middle, first = np.unique(mesh.tets[:, 4:], return_index=True)
    row, edge = np.divmod(first, 6)
    for end in TET10_EDGES[edge].T:
        np.add.at(out, mesh.tets[row, end], force[middle] / 2)
    return out


def _relative_difference(area, local, other, largest):
    """sqrt(sum A |local - other|^2 / sum A |local|^2); a side below NO_TRACTION of ``largest`` counts as zero: nan when both are
    zero, infinite when only the local one is."""
    size, reference = (np.sqrt(np.sum(area[:, None] * values ** 2) / np.sum(area)) for values in (local, other))
    if not size > NO_TRACTION * largest:
        return float("inf") if reference > NO_TRACTION * largest else float("nan")
    return float(np.sqrt(np.sum(area[:, None] * (local - other) ** 2) / np.sum(area)) / size)


def _moduli(space, tets):
    """(n, 6, 6) elasticity tensors of tetrahedra on engineering strains."""
    if space.tensor is not None:
        return space.tensor[tets]
    tensor = np.zeros((len(tets), 6, 6))
    tensor[:, :3, :3] = space.lame[tets][:, None, None]
    tensor[:, np.arange(6), np.arange(6)] += np.outer(space.shear[tets], [2, 2, 2, 1, 1, 1])
    return tensor


def _flux_field(result, mesh, *, recompute=False):
    """-k grad T of a heat result of either element order, at (tetrahedron, barycentric coordinates)."""
    quadratic = _quadratic_mesh(result)
    if quadratic is None and not recompute:
        return lambda tet, bary: result.heat_flux[tet]
    conductivity = np.asarray(result.thermal_conductivity)

    def flux(tet, bary):
        corners = mesh.nodes[mesh.tets[tet]]
        inverse = np.linalg.inv(corners[:, 1:] - corners[:, :1])
        gradients = np.concatenate([-inverse.sum(axis=2)[:, :, None], inverse], axis=2).swapaxes(1, 2)
        if quadratic is None:
            nodal = result.temperature[mesh.tets[tet]]
            return -conductivity[tet, None] * np.einsum("nai,na->ni", gradients, nodal - nodal[:, :1])
        nodal = result.full_temperature[quadratic.tets[tet]]
        slope = np.einsum("nak,nki,na->ni", tet10_basis(bary)[1], gradients, nodal - nodal[:, :1])
        return -conductivity[tet, None] * slope

    return flux


def _heat_sources(result):
    """Generated, inward boundary and reaction rates at the vertices (vertices, 1), W; a quadratic result holds them lumped there."""
    lost = [getattr(result, f"outward_{name}_heat_rate") for name in (
        "prescribed", "convective", "radiative", "natural_convective", "enclosure_radiative")]
    boundary = -sum((np.asarray(rate) for rate in lost if rate is not None), np.zeros(len(result.generated_heat_rate)))
    return tuple(np.asarray(part)[:, None] for part in (result.generated_heat_rate, boundary, result.reaction_heat_rate))


def _quadratic_mesh(result):
    return result.quadratic_mesh if isinstance(result, QuadraticSteadyHeat3DResult) else None


def _von_mises(stress):
    deviator = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    return np.sqrt(1.5 * np.einsum("nij,nij->n", deviator, deviator))


def solve_submodel_elasticity_3d(mesh, *, cut_faces, global_mesh, global_result, youngs_modulus, poisson_ratio,
                                 prescribed_displacement=None, traction=None, body_force_density=None,
                                 outside_distance_limit=None, detail_faces=None):
    """Solve a local model whose cut faces take the displacement of a global solution.

    ``mesh`` is the local mesh in the position of the global one, a ``Mesh3D`` or a straight-sided ``QuadraticMesh3D`` in metres;
    ``cut_faces`` is one of its exterior face tags or several. ``global_result`` is the ``Elasticity3DResult`` of ``global_mesh``,
    linear or quadratic. Materials, supports and loads are those of ``solve_elasticity_3d`` and apply to the local model
    only: give it the loads that the global model has there. A component in ``prescribed_displacement`` wins over the cut.

    A cut node outside the global mesh is refused unless it is within ``outside_distance_limit`` (m, default 0) of it; it then
    takes the displacement of the nearest boundary point. The result compares the tractions of both models on each cut;
    a relative difference above 0.3, or 0.25 with ``detail_faces``, gives a ``SubmodelCutWarning``. So does another material behind a cut, and a local face inside the global
    body that is neither cut, loaded nor held: name the faces of a detail that the global model lacks in ``detail_faces``.

    ``global_result`` must be free of thermal strain, which this local model does not have.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density)):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    if not isinstance(global_result, Elasticity3DResult) or global_result.stress_field is None:
        raise TypeError("global_result must be the Elasticity3DResult of a solve on global_mesh")
    solved = global_result.stress_field
    if solved.expansion is not None or solved.temperature_delta is not None:
        raise ValueError("global_result holds thermal strain, which would turn into stress in the local model: submodels of thermoelastic "
                         "solutions are not supported")
    cut = _Cut(mesh, cut_faces, global_mesh, outside_distance_limit, {"traction": traction}, detail_faces)
    field = real_array(global_result.displacement, "global_result.displacement")
    base = _linear(global_mesh)
    if field.shape != global_mesh.nodes.shape or len(global_result.stress) != base.num_tets:
        raise ValueError(f"global_result belongs to another mesh: it has {len(field)} nodes and {len(global_result.stress)} tetrahedra, "
                         f"global_mesh has {global_mesh.num_nodes} and {base.num_tets}")
    if not (np.array_equal(solved.mesh.nodes, base.nodes) and np.array_equal(solved.space.tets, global_mesh.tets)):
        raise ValueError("global_result belongs to another mesh: its nodes or tetrahedra differ from those of global_mesh")
    values, outside, largest = cut.boundary_values(field, global_mesh.tets)
    prescribed = {(int(node), axis): float(value[axis]) for node, value in zip(cut.all_nodes, values) for axis in range(3)}
    if prescribed_displacement is not None:
        if not isinstance(prescribed_displacement, Mapping):
            raise ValueError("prescribed_displacement must map (node, component) to metres")
        prescribed.update(prescribed_displacement)
    local = solve_elasticity_3d(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                prescribed_displacement=prescribed, traction=traction, body_force_density=body_force_density)

    fields, places = (local.stress_field, solved), cut.behind()
    stress = [each.stress_at(*place) for each, place in zip(fields, places)]
    cut.warn_material("elastic material", *(_moduli(each.space, place[0]) for each, place in zip(fields, places)))
    held = np.zeros((mesh.num_nodes, 3), dtype=bool)
    for node, axis in prescribed_displacement or {}:
        held[node, axis] = True
    inside = cut.warn_free_faces(held)
    inner, outer = (np.einsum("fij,fj->fi", s, cut.normal) for s in stress)
    on_face = [np.einsum("fqij,fj->fqi", each.stress_at(*place).reshape(-1, 3, 3, 3), cut.normal) * cut.area[:, None, None] / 3
               for each, place in zip(fields, cut.face())]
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
          "; the global mesh has linear tetrahedra, which are far too stiff in bending: try a QuadraticMesh3D", cut.jump_advice, cut.limit_of_difference)
    checked = cut.warn_missing(local.applied_force + local.reaction_force, _body_force(mesh, body_force_density), held, global_result.applied_force,
                                       global_result.reaction_force, None,
                     float(cut.area @ np.linalg.norm(outer, axis=1)), "N", "prescribed_displacement, traction or body_force_density")
    return SubmodelElasticity3DResult(local, MappingProxyType(cuts), compare(cut.of_tag >= 0, cut.all_nodes), outside, largest,
                                      inside, tuple(sorted(cut.detail)), global_result, *checked)


def solve_submodel_steady_heat_3d(mesh, *, cut_faces, global_mesh, global_result, thermal_conductivity,
                                  prescribed_temperature=None, heat_source_density=None, inward_heat_flux=None,
                                  convection=None, outside_distance_limit=None, detail_faces=None):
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
               {"inward_heat_flux": inward_heat_flux, "convection": convection}, detail_faces)
    base = _linear(global_mesh)
    if len(global_result.temperature) != base.num_nodes or len(global_result.heat_flux) != base.num_tets:
        raise ValueError(f"global_result belongs to another mesh: it has {len(global_result.temperature)} nodes and "
                         f"{len(global_result.heat_flux)} tetrahedra, global_mesh has {base.num_nodes} and {base.num_tets}")
    quadratic = _quadratic_mesh(global_result)
    if quadratic is None:
        field, tets = real_array(global_result.temperature, "global_result.temperature"), base.tets
    else:
        field, tets = np.asarray(global_result.full_temperature, dtype=float), quadratic.tets
    # A linear result does not keep its mesh; its flux must be that of its temperature on the given one.
    stored = global_result.heat_flux
    again = _flux_field(global_result, base, recompute=True)(np.arange(base.num_tets), np.tile(_CENTROID, (base.num_tets, 1)))
    if (quadratic is not None and not np.array_equal(quadratic.linear_mesh.tets, base.tets)
            or np.max(np.abs(again - stored)) > OTHER_MESH * np.max(np.abs(stored)) + NO_TRACTION * np.max(np.abs(again))):
        raise ValueError("global_result belongs to another mesh: on global_mesh its temperature does not give its heat flux")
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
    places = cut.behind()
    inner, outer = (-np.einsum("fi,fi->f", flux(*place), cut.normal) for flux, place in zip(fields, places))
    cut.warn_material("thermal conductivity", *(np.asarray(result.thermal_conductivity)[place[0]]
                                                for result, place in zip((local, global_result), places)))
    held = np.zeros((mesh.num_nodes, 3), dtype=bool)
    for place in prescribed_temperature or {}:
        held[mesh.tagged_faces[place] if isinstance(place, str) else place] = True
    inside = cut.warn_free_faces(held)
    on_face = [-np.einsum("fqi,fi->f", flux(*place).reshape(-1, 3, 3), cut.normal) * cut.area / 3
               for flux, place in zip(fields, cut.face())]
    size = max(float(np.abs(local.heat_flux).max()), float(np.abs(outer).max()))
    reaction = local.reaction_heat_rate if cut.linear is mesh else local.full_reaction_heat_rate

    def compare(chosen, nodes):
        return CutHeat3D(float(cut.area[chosen].sum()),
                         _relative_difference(cut.area[chosen], inner[chosen, None], outer[chosen, None], size),
                         float(on_face[0][chosen].sum()), float(on_face[1][chosen].sum()), float(reaction[nodes].sum()))

    cuts = {tag: compare(cut.of_tag == i, cut.nodes[tag]) for i, tag in enumerate(cut.tags)}
    _warn(cuts, "relative_heat_flux_difference", "", cut.jump_advice, cut.limit_of_difference)
    (made, lost, given), parts = (_heat_sources(result) for result in (local, global_result))
    checked = cut.warn_missing(made + lost + given, made, held, parts[0] + parts[1], parts[2], parts[0], float(cut.area @ np.abs(outer)), "W",
                     "prescribed_temperature, inward_heat_flux, convection or heat_source_density")
    return SubmodelSteadyHeat3DResult(local, MappingProxyType(cuts), compare(cut.of_tag >= 0, cut.all_nodes), outside, largest, inside,
                                      tuple(sorted(cut.detail)), *checked)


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
