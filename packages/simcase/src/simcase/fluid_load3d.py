# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The force of a flow on the part it cools, from a ``thermal.conjugate3d`` entry to a ``mechanics.thermoelastic3d`` entry of a
multiphysics document: the ports ``interface_force``, the key ``system_gauge_pressure`` and the note of a deformed passage.

The field is a force in N at the vertices of the faces between solid and fluid, integrated with the linear shape functions of
the structure's tetrahedra (``galerkin.kernels.wall_force_3d``), so that its sum is the force the solved flow exerts. One way:
the flow is that of the undeformed passage. See docs/packages/simcase/multiphysics_document.md.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: the output port of the flow and the input port of the structure
PORT = "interface_force"
#: the structure's key: how far the real pressure is above the surroundings where the flow's pressure is zero
LEVEL = "system_gauge_pressure"
CODE = "W-CHANNEL-DEFORMED"
#: a change of a passage's width, as part of it; the pressure drop between plates goes as the width to the power -3, so 10 %
LARGEST_CHANGE = 0.03
#: the part of the measured interface area that may exceed it unsaid: a width goes to zero in a sharp corner
LEAST_PART = 0.01


@dataclass(frozen=True)
class Passage:
    """Where the normal of each interface face, from its centroid through the fluid, meets the fluid's border again: ``faces``
    (F, 3) and the ``far`` face (F, 3) in the nodes of the solid part, ``weight`` (F, 3) of the point met in the far face,
    ``moves`` whether that face is an interface face too (an outer face of the fluid is taken to stand still), ``width`` (F,) in
    m and ``direction`` (F, 3), the unit normal into the fluid. Faces that look at an opening are left out."""

    faces: np.ndarray
    far: np.ndarray
    weight: np.ndarray
    moves: np.ndarray
    width: np.ndarray
    direction: np.ndarray


class NodeVectors:
    """(N, 3) values at the nodes of a mesh, as ``galerkin.coupling.Field`` holds (N,): bound to the mesh by its signature."""

    location = "node"

    def __init__(self, mesh, values, *, unit, name, passage=None, pressure_part=None, ten_node=None):
        from galerkin.coupling import MeshSignature
        data = np.array(values, dtype=float)
        if data.shape != (len(mesh.nodes), 3) or not np.all(np.isfinite(data)):
            raise ValueError(f"{name} must be finite, of shape (N, 3)")
        data.setflags(write=False)
        self.signature, self.values, self.unit, self.name = MeshSignature(mesh), data, unit, name
        self.passage, self.pressure_part = passage, pressure_part
        #: the same load for ten-node tetrahedra: the values at the nodes (N, 3), the ends (E, 2) of the edges that carry some
        #: and those at their midpoints (E, 3); None without
        self.ten_node = ten_node

    def transferred(self, mesh, *, regions=True, message="field mesh does not match"):
        """The same values on ``mesh``, which must be this field's mesh (``galerkin.coupling.transfer``)."""
        if not self.signature.matches(mesh, regions=regions):
            raise ValueError(message)
        return NodeVectors(mesh, self.values, unit=self.unit, name=self.name, passage=self.passage,
                           pressure_part=self.pressure_part, ten_node=self.ten_node)


# ----------------------------------------------------------------------------- the document

def check_couplings(tree, checks) -> None:
    """What the whole document must hold where a force is coupled: the structure takes its temperature from the same entry."""
    couplings = tree.get("couplings") or {}
    for cname, c in couplings.items():
        source, _, output = c["from"].partition(".")
        target, _, port = c["to"].partition(".")
        if output != PORT or port != PORT or source == target:
            continue
        heat = [o["from"] for o in couplings.values() if o["to"] == f"{target}.temperature"]
        if heat != [f"{source}.temperature"] and source in tree["physics"] and target in tree["physics"]:
            had = f"its temperature comes from {heat[0]}" if heat else "no temperature is coupled into it"
            checks.add("E-CONTRACT", ["couplings", cname], f"{target} takes the force of the fluid of {source} only together with "
                       f"that entry's temperature, and {had}; add a coupling from {source}.temperature to {target}.temperature")


def coupled(doc) -> bool:
    """Whether a coupling gives this view of a multiphysics document the force of a fluid."""
    return doc._resolution is not None and PORT in doc._resolution.coupled_inputs


def validate(doc, name, p, path, refuse, note) -> None:
    """The checks and the note of ``system_gauge_pressure`` in a structure's entry."""
    if not coupled(doc):
        if LEVEL in p:
            refuse(f"{path}.{LEVEL}: this pressure is added to the force of a fluid, and no coupling gives {name} one; couple a "
                   f"thermal.conjugate3d entry's {PORT} to {name}.{PORT}, or solve a given pressure with "
                   "mechanics.elasticity3d and its gauge_pressure", f"{path}.{LEVEL}")
        return
    if LEVEL not in p:
        from physmat.units import Diagnostic
        note(doc, Diagnostic("I-DEFAULT-BOUNDARY", f"{path}.{LEVEL}", "not given, so 0 Pa: the fluid presses on the solids with the "
                             "flow's own pressure, which is zero at its outlet unless a traction there says otherwise. A flow "
                             "solve does not know how far the pressure of the real system is above the surroundings, and that "
                             f"is often the larger load: give it as {LEVEL}, such as \"2 bar\""))


def text_lines(doc, p, authored) -> list:
    return [f"  solid regions only: the force of the fluid loads the faces between them; {LEVEL} "
            + (authored if LEVEL in p else "0 Pa (not given)")]


# ----------------------------------------------------------------------------- the flow's side

def sends(doc, name) -> bool:
    """Whether a coupling of the multiphysics document ``doc`` takes the force from its entry ``name``."""
    return any(c["from"] == f"{name}.{PORT}" for c in doc.si["couplings"].values())


def field(result, part, kept, interface):
    """The ``NodeVectors`` of a solved ``thermal.conjugate3d`` result on ``part``, the solid part of its mesh, whose nodes are
    the nodes ``kept`` of the whole mesh."""
    from galerkin.kernels import wall_force_3d
    prepared = result.prepared
    given = {k: prepared.flow_kwargs.get(k) for k in ("dynamic_viscosity", "prescribed_velocity", "traction",
                                                      "body_force_density", "mass_density")}
    found = wall_force_3d(result.flow, interface, **given)
    whole = prepared.mesh
    fluid = np.isin(np.asarray(whole.regions), [list(whole.region_names).index(r) for r in prepared.fluid_regions])
    to_part = np.full(len(whole.nodes), -1)
    to_part[kept] = np.arange(len(kept))
    to_part = to_part[np.unique(np.asarray(whole.tets)[fluid])]              # of each vertex of the fluid mesh
    at = to_part[found.vertices]
    force, pressure, corner = (np.zeros((len(part.nodes), 3)) for _ in range(3))
    force[at], pressure[at], corner[at] = found.force, found.pressure_force, found.corner_force
    return NodeVectors(part, force, unit="N", name=PORT, pressure_part=pressure,
                       ten_node=(corner, to_part[found.ends], found.midpoint_force),
                       passage=_passage(prepared.fluid_mesh, interface, set(prepared.flow_kwargs["traction"] or {})
                                        | set(prepared.requested_flow), to_part))


_OPPOSITE = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])           # the face of a tetrahedron opposite each vertex


def _passage(mesh, interface, openings, to_part) -> Passage:
    """Walk from each interface face along its normal through the tetrahedra of the fluid to its border."""
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64)
    faces = np.sort(tets[:, _OPPOSITE].reshape(-1, 3), axis=1)
    n = np.int64(len(nodes))
    keys = (faces[:, 0]*n + faces[:, 1])*n + faces[:, 2]
    order = np.argsort(keys, kind="stable")
    same = np.flatnonzero(keys[order][1:] == keys[order][:-1])
    neighbour = np.full(len(keys), -1)
    neighbour[order[same]], neighbour[order[same + 1]] = order[same + 1] // 4, order[same] // 4

    def positions(tagged):
        f = np.sort(np.asarray(tagged, dtype=np.int64).reshape(-1, 3), axis=1)
        return order[np.searchsorted(keys[order], (f[:, 0]*n + f[:, 1])*n + f[:, 2])]
    start = positions(mesh.tagged_faces[interface])
    kind = np.zeros(len(keys), dtype=int)                                     # 1 interface, 2 opening, 0 any other border
    kind[start] = 1
    for tag in openings:
        kind[positions(mesh.tagged_faces.get(tag, np.zeros((0, 3))))] = 2
    own = tets[start // 4][np.arange(len(start))[:, None], _OPPOSITE[start % 4]]
    corner = nodes[own]
    normal = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    begin = corner.mean(axis=1)
    inward = nodes[tets[start // 4, start % 4]] - begin
    normal[np.einsum("fi,fi->f", normal, inward) < 0] *= -1.0

    tet, came, end, distance = start // 4, start % 4, np.full(len(start), -1), np.zeros(len(start))
    walking = np.arange(len(start))
    for _ in range(len(tets)):
        if not len(walking):
            break
        x = nodes[tets[tet[walking]]]
        edges = np.swapaxes(x[:, 1:] - x[:, :1], 1, 2)
        origin = np.linalg.solve(edges, (begin[walking] - x[:, 0])[:, :, None])[:, :, 0]
        slope = np.linalg.solve(edges, normal[walking][:, :, None])[:, :, 0]
        origin, slope = (np.column_stack([first - a.sum(axis=1), a]) for first, a in ((1.0, origin), (0.0, slope)))
        with np.errstate(divide="ignore", invalid="ignore"):
            at = np.where(slope < 0, -origin / slope, np.inf)                 # where each barycentric coordinate becomes 0
        at[np.arange(len(walking)), came[walking]] = np.inf
        out = at.argmin(axis=1)
        distance[walking] = at[np.arange(len(walking)), out]
        face = 4*tet[walking] + out
        beyond = neighbour[face]
        end[walking[beyond < 0]] = face[beyond < 0]
        walking, face, beyond = walking[beyond >= 0], face[beyond >= 0], beyond[beyond >= 0]
        left = tet[walking]
        came[walking] = np.argmax(neighbour[4*beyond[:, None] + np.arange(4)] == left[:, None], axis=1)
        tet[walking] = beyond
    met = (end >= 0) & np.isfinite(distance) & (distance > 0)
    met[met] = kind[end[met]] != 2
    start, end, own = start[met], end[met], own[met]
    far = tets[end // 4][np.arange(len(end))[:, None], _OPPOSITE[end % 4]]
    point, c = begin[met] + distance[met][:, None]*normal[met], nodes[far]
    plane = np.stack([c[:, 1] - c[:, 0], c[:, 2] - c[:, 0]], axis=2)
    two = np.linalg.solve(np.swapaxes(plane, 1, 2) @ plane, np.swapaxes(plane, 1, 2) @ (point - c[:, 0])[:, :, None])[:, :, 0]
    moves = kind[end] == 1
    return Passage(to_part[own], np.where(moves[:, None], to_part[far], 0), np.column_stack([1 - two.sum(axis=1), two]), moves,
                   distance[met], normal[met])


# ----------------------------------------------------------------------------- the structure's side

@dataclass(frozen=True)
class Load:
    """The load of the fluid on the structure: ``traction`` as the elastic solve takes it, and the parts of its sum in N."""

    traction: dict
    force: np.ndarray
    pressure_force: np.ndarray
    level: float
    level_force: np.ndarray
    passage: Passage

    def line(self) -> str:
        """The line of a printed report."""
        x, y, z = self.force + self.level_force
        return f"force of the fluid on the solids: ({x:.6g}, {y:.6g}, {z:.6g}) N, with {LEVEL} {self.level:.6g} Pa"

    def summary(self, change) -> dict:
        """The ``fluid_load`` entry of the structure's summary; ``change`` from ``check_deformation``."""
        from . import results_common
        ta, vo = results_common.tagged_array, results_common.value_object
        total = self.force + self.level_force
        return {"force": ta(total, "force"), "flow_pressure_force": ta(self.pressure_force, "force"),
                "friction_force": ta(self.force - self.pressure_force, "force"),
                LEVEL: vo(self.level, "gauge_pressure"), "system_pressure_force": ta(self.level_force, "force"),
                "largest_passage_width_change": change}


def load(part, field_, level, interface, quadratic=None) -> Load:
    """``Load`` on the solid part ``part``: the coupled force and ``level`` Pa pressing on every interface face; with
    ``quadratic``, the ten-node mesh of ``part``, as the load of its faces."""
    from galerkin.kernels import NodalLoad
    nodes, faces = np.asarray(part.nodes, dtype=float), np.asarray(part.tagged_faces[interface], dtype=np.int64)
    at = nodes[faces]
    outward = np.cross(at[:, 1] - at[:, 0], at[:, 2] - at[:, 0]) / 2         # the faces of a sub-mesh turn outward
    press = np.zeros_like(nodes)
    np.add.at(press, faces, np.repeat(-level * outward[:, None] / 3, 3, axis=1))
    force = np.asarray(field_.values)
    nodal = force + press
    if quadratic is not None:
        from .coupled_structure_p2 import at_edges
        corner, ends, midpoint = field_.ten_node
        nodal = np.zeros((quadratic.num_nodes, 3))
        nodal[:len(nodes)] = corner
        np.add.at(nodal, at_edges(quadratic, ends), midpoint)
        # a constant pressure on a six-node face: a third of its force at each midpoint, none at the corners
        np.add.at(nodal, np.asarray(quadratic.tagged_faces[interface])[:, 3:], np.repeat(-level * outward[:, None] / 3, 3, axis=1))
    return Load({interface: NodalLoad(nodal)}, force.sum(axis=0), field_.pressure_part.sum(axis=0), float(level),
                press.sum(axis=0), field_.passage)


def width_change(part, passage, displacement):
    """The change of each measured passage's width as part of it (F,), and the area of its interface face (F,)."""
    nodes, moved = np.asarray(part.nodes, dtype=float), np.asarray(displacement, dtype=float)
    here = moved[passage.faces].mean(axis=1)
    there = np.einsum("fk,fki->fi", passage.weight, moved[passage.far]) * passage.moves[:, None]
    p = nodes[passage.faces]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2
    return np.einsum("fi,fi->f", there - here, passage.direction) / passage.width, area


def typical_largest(change, area) -> int:
    """The position of the largest change in size but for ``LEAST_PART`` of the area."""
    order = np.argsort(-np.abs(change), kind="stable")
    return int(order[np.searchsorted(np.cumsum(area[order]), LEAST_PART*area.sum())])


def check_deformation(doc, name, part, load_, displacement) -> float | None:
    """The largest change of a passage's width but for ``LEAST_PART`` of the area, signed; ``W-CHANNEL-DEFORMED`` above
    ``LARGEST_CHANGE``. None where no interface face looks at another wall."""
    change, area = width_change(part, load_.passage, displacement)
    if not len(change):
        return None
    k = typical_largest(change, area)
    largest = float(change[k])
    if abs(largest) > LARGEST_CHANGE:
        from ._small_strain import add
        x, y, z = (float(v) for v in np.asarray(part.nodes)[load_.passage.faces[k]].mean(axis=0) * 1e3)
        width, where = f"{load_.passage.width[k]*1e3:.3g} mm", f"near ({x:.4g}, {y:.4g}, {z:.4g}) mm"
        if largest <= -1:
            add(doc, CODE, f"physics.{name}", f"the part closes a passage of the fluid: its walls, {width} apart, move "
                f"{-largest*load_.passage.width[k]*1e3:.3g} mm towards each other {where}, so they would meet and the solution has them "
                "pass through each other. Contact is not modelled and the flow was solved in the open passage, so neither the flow "
                "nor the deformation holds. Check the loads and their signs, or stiffen the part")
        else:
            add(doc, CODE, f"physics.{name}", f"the part deforms enough to change a passage of the fluid: its width of {width} changes "
                f"by {100*largest:+.2g} % {where}. The flow was solved in the undeformed passage; the pressure drop between plates goes "
                f"as the width to the power -3, so that of the same flow would be {(1 + largest)**-3:.2g} times as large there. Solve the "
                "flow again in the deformed shape, or stiffen the part")
    return largest
