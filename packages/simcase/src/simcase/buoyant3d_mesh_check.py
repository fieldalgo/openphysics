# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.mesh_check`` of ``thermal.buoyant3d``: the flow solved again on a finer mesh with the temperature held.

One coupled solve does not show that its mesh is fine enough: on coarse meshes of a side-heated box the heat was 6 to
32 % low with every one-solve sign quiet, and re-solving the temperature alone on a finer mesh changed it by at most
0.1 %, because the error is in the velocity. This check solves the flow again, Stokes with the buoyancy of the solved
temperature held as a body force, on the document's own mesh and on a finer one, then the temperature with each of
the two velocities; the change between the two is reported, never an error. Taking the same pipeline on the own mesh
removes what Stokes leaves out (inertia): the two differ only by the mesh. The document's result stays that of its
own coupled solve.

The finer mesh is the document's split into eight (``octasect``: every tetrahedron cut at its edge midpoints) or the
document meshed again at two thirds of its element size (``remesh``). The quantities compared are the gross wall heat
(half the sum of the magnitudes of the heat through every held boundary, the convection, the fluxes and the source)
and the temperature range.

``buoyant3d`` calls ``check``; docs/packages/simcase/buoyant_flow3d.md holds the contract.
"""

from __future__ import annotations

import copy
import time
import warnings
from dataclasses import dataclass

import numpy as np

KEY = "results.mesh_check"
CODE = "W-MESH-CHANGE"
UNCHECKED = "I-MESH-CHECK-OFF"
#: the refinements the check can make
REFINEMENTS = ("octasect", "remesh")
#: the remeshed size, a share of the document's element size
REMESH_SHARE = 2.0 / 3.0


@dataclass
class Change:
    """The check of one solved document: the relative changes of the gross wall heat and of the temperature range
    between the flow solved with the held temperature on the own mesh and on the finer one."""
    refinement: str
    heat: float
    span: float
    coarse_heat: float
    fine_heat: float
    coarse_span: float
    fine_span: float
    flow_unknowns: int
    seconds: float

    @property
    def largest(self) -> float:
        return max(abs(self.heat), abs(self.span))

    def summary(self) -> dict:
        return {"checked": True, "refinement": self.refinement, "heat_change": float(self.heat),
                "temperature_range_change": float(self.span), "largest_change": float(self.largest),
                "refined_flow_unknowns": int(self.flow_unknowns), "seconds": float(self.seconds)}


# ----------------------------------------------------------------------------- meshes

def octasect(mesh):
    """``mesh`` (galerkin.Mesh3D) with every tetrahedron cut into eight at its edge midpoints: the nodes are the P2
    nodes of ``mesh``, the inner octahedron split along its shortest diagonal; tagged and interior faces are cut into
    four, regions kept."""
    from galerkin import Mesh3D, QuadraticMesh3D
    q = QuadraticMesh3D(mesh)
    nodes, t10 = np.asarray(q.nodes, dtype=float), np.asarray(q.tets, dtype=np.int64)
    v0, v1, v2, v3, m01, m12, m20, m03, m13, m23 = t10.T
    corners = [np.column_stack(c) for c in ((v0, m01, m20, m03), (v1, m12, m01, m13), (v2, m20, m12, m23),
                                            (v3, m03, m23, m13))]
    diagonals = np.column_stack([np.linalg.norm(nodes[a] - nodes[b], axis=1)
                                 for a, b in ((m01, m23), (m12, m03), (m20, m13))])
    choice = np.argmin(diagonals, axis=1)
    inner = np.zeros((len(t10), 4, 4), dtype=np.int64)
    for c, (a, b, ring) in enumerate(((m01, m23, (m12, m20, m03, m13)), (m12, m03, (m01, m13, m23, m20)),
                                      (m20, m13, (m01, m12, m23, m03)))):
        chosen = choice == c
        for i in range(4):
            inner[chosen, i] = np.column_stack([a, b, ring[i], ring[(i + 1) % 4]])[chosen]
    tets = np.concatenate([np.stack(corners, axis=1), inner], axis=1).reshape(-1, 4)
    x = nodes[tets]
    signed = np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))
    y = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)]
    wanted = np.repeat(np.sign(np.einsum("ij,ij->i", y[:, 1] - y[:, 0],
                                         np.cross(y[:, 2] - y[:, 0], y[:, 3] - y[:, 0]))), 8)
    flip = np.sign(signed) != wanted
    tets[flip] = tets[flip][:, [1, 0, 2, 3]]

    def quartered(faces):
        f0, f1, f2, f3, f4, f5 = np.asarray(q.lift_faces(np.asarray(faces)), dtype=np.int64).T
        return np.concatenate([np.column_stack(c) for c in ((f0, f3, f5), (f3, f1, f4), (f5, f4, f2), (f3, f4, f5))])
    tagged = {tag: quartered(f) for tag, f in mesh.tagged_faces.items()}
    interior = {tag: quartered(f) for tag, f in (getattr(mesh, "interior_faces", None) or {}).items()}
    return Mesh3D(nodes.copy(), tets, regions=np.repeat(np.asarray(mesh.regions), 8),
                  region_names=list(mesh.region_names), tagged_faces=tagged, interior_faces=interior or None)


def fluid_parts(fluid):
    """The face-connected parts of the fluid sub-mesh, each a galerkin.Mesh3D with its regions and tagged faces."""
    from galerkin import Mesh3D
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    tets = np.asarray(fluid.tets, dtype=np.int64)
    faces = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    _keys, inverse = np.unique(faces, axis=0, return_inverse=True)
    owner = np.repeat(np.arange(len(tets)), 4)
    order = np.argsort(inverse.ravel(), kind="stable")
    shared = inverse.ravel()[order]
    pair = np.flatnonzero(shared[1:] == shared[:-1])
    a, b = owner[order][pair], owner[order][pair + 1]
    graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(len(tets), len(tets)))
    count, label = connected_components(graph, directed=False)
    nodes, regions = np.asarray(fluid.nodes, dtype=float), np.asarray(fluid.regions)
    out = []
    for k in range(count):
        mine = np.flatnonzero(label == k)
        used = np.unique(tets[mine])
        index = np.full(len(nodes), -1, dtype=np.int64)
        index[used] = np.arange(len(used))
        kept_regions = sorted(set(regions[mine].tolist()))
        names = [fluid.region_names[r] for r in kept_regions]
        renumber = {r: i for i, r in enumerate(kept_regions)}
        tagged = {}
        for tag, f in fluid.tagged_faces.items():
            f = np.asarray(f, dtype=np.int64)
            inside = np.all(index[f] >= 0, axis=1)
            if np.any(inside):
                tagged[tag] = index[f[inside]]
        out.append(Mesh3D(nodes[used], index[tets[mine]], regions=np.array([renumber[r] for r in regions[mine]]),
                          region_names=names, tagged_faces=tagged))
    return out


# ----------------------------------------------------------------------------- fields at points

def _p2(bary):
    l0, l1, l2, l3 = bary.T
    return np.column_stack([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3 * (2 * l3 - 1),
                            4 * l0 * l1, 4 * l1 * l2, 4 * l2 * l0, 4 * l0 * l3, 4 * l1 * l3, 4 * l2 * l3])


class Field:
    """A P2 field (nodal values in galerkin.QuadraticMesh3D numbering) of a galerkin.Mesh3D, at any points: its value
    and the region of the tetrahedron holding the point (0 and -1 outside)."""

    def __init__(self, mesh, values):
        from galerkin import QuadraticMesh3D
        from scipy.spatial import cKDTree
        self.nodes, self.tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64)
        self.t10 = np.asarray(QuadraticMesh3D(mesh).tets, dtype=np.int64)
        self.regions = np.asarray(mesh.regions)
        self.values = np.asarray(values, dtype=float)
        self.origin = self.nodes[self.tets[:, 0]]
        self.inverse = np.linalg.inv(np.stack([self.nodes[self.tets[:, k]] - self.origin for k in (1, 2, 3)], axis=2))
        self.tree = cKDTree(self.nodes[self.tets].mean(axis=1))
        lo, hi = self.nodes.min(axis=0), self.nodes.max(axis=0)
        self.box = (lo, hi, 1e-9 * float(np.max(hi - lo)))

    def _bary(self, cells, points):
        lam = np.einsum("nij,nj->ni", self.inverse[cells], points - self.origin[cells])
        return np.column_stack([1 - lam.sum(axis=1), lam])

    def locate(self, points):
        """(the holding tetrahedron or -1, barycentric coordinates) of each point."""
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        best = np.full(len(points), -np.inf)
        cell = np.zeros(len(points), dtype=np.int64)
        bary = np.zeros((len(points), 4))
        _d, near = self.tree.query(points, k=min(24, len(self.tets)))
        near = np.atleast_2d(near.T).T if near.ndim == 1 else near
        for j in range(near.shape[1]):
            c = near[:, j]
            b = self._bary(c, points)
            better = b.min(axis=1) > best
            best[better], cell[better], bary[better] = b.min(axis=1)[better], c[better], b[better]
        lo, hi, tol = self.box
        missed = np.flatnonzero((best < -1e-9) & np.all((points >= lo - tol) & (points <= hi + tol), axis=1))
        for s in range(0, len(missed), 16):                    # the points the nearest centroids missed: all cells
            m = missed[s:s + 16]
            lam = np.einsum("tij,ntj->nti", self.inverse, points[m][:, None, :] - self.origin[None])
            b = np.concatenate([1 - lam.sum(axis=2, keepdims=True), lam], axis=2)
            c = np.argmax(b.min(axis=2), axis=1)
            best[m], cell[m], bary[m] = b.min(axis=2)[np.arange(len(m)), c], c, b[np.arange(len(m)), c]
        cell[best < -1e-9] = -1
        return cell, bary

    def __call__(self, points):
        cell, bary = self.locate(points)
        out = np.zeros((len(cell),) + self.values.shape[1:])
        inside = cell >= 0
        out[inside] = np.einsum("nk,nk...->n...", _p2(bary[inside]), self.values[self.t10[cell[inside]]])
        return out

    def with_region(self, points):
        cell, bary = self.locate(points)
        inside = cell >= 0
        value = np.zeros(len(cell))
        value[inside] = np.einsum("nk,nk->n", _p2(bary[inside]), self.values[self.t10[cell[inside]]])
        region = np.full(len(cell), -1)
        region[inside] = self.regions[cell[inside]]
        return value, region


# ----------------------------------------------------------------------------- the pipeline

def flow_unknowns(parts) -> int:
    from galerkin import QuadraticMesh3D
    return int(sum(3 * QuadraticMesh3D(p).num_nodes + p.num_nodes for p in parts))


def _held_flow(prep, velocities, temperature, parts):
    """Per fluid part: Stokes with the buoyancy -rho beta (T - T_ref) g of ``temperature`` (a Field of the own mesh)
    held as a body force, with the document's boundary velocities and tractions; Fields of the velocities."""
    from galerkin import QuadraticMesh3D
    from galerkin.stokes3d import solve_stokes_3d

    from . import flow3d
    from .buoyant3d import INTERFACE
    k = prep.kwargs
    g = np.asarray(k["gravitational_acceleration"], dtype=float)
    t_ref = float(k["reference_temperature"])
    names = list(temperature.region_names)
    rho_beta = np.array([float(k["mass_density"].get(r, 0.0)) * float(k[_beta_key()].get(r, 0.0)) for r in names])
    body = None if k.get("body_force_density") is None else np.asarray(k["body_force_density"], dtype=float)
    fields = []
    for part in parts:
        quadratic = QuadraticMesh3D(part)
        held = {INTERFACE: (0.0, 0.0, 0.0)} if INTERFACE in part.tagged_faces else {}
        held.update({t: v for t, v in velocities.items() if t in part.tagged_faces})
        prescribed, _taken, _corrected = flow3d.boundary_values(quadratic, held)
        traction = {t: v for t, v in (k.get("traction") or {}).items() if t in part.tagged_faces} or None

        def force(points, body=body):
            value, region = temperature.with_region(points)
            weight = np.where(region >= 0, rho_beta[np.maximum(region, 0)], 0.0)
            out = -(weight * (value - t_ref))[:, None] * g[None, :]
            return out if body is None else out + body[None, :]
        mu = {r: float(k["dynamic_viscosity"][r]) for r in part.region_names}
        flow = solve_stokes_3d(quadratic, dynamic_viscosity=mu, prescribed_velocity=prescribed, traction=traction,
                               body_force_density=force)
        fields.append(Field(part, np.asarray(flow.velocity, dtype=float)))
    return fields


def _beta_key():
    from .buoyant3d import BETA_KEY
    return BETA_KEY


def _heat(heat_kwargs, mesh, velocity):
    """(gross wall heat, temperature range) of the temperature solved on ``mesh`` with ``velocity`` (points ->
    (n, 3))."""
    from galerkin import QuadraticMesh3D
    from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
    h = solve_conjugate_heat_3d(mesh, prescribed_velocity=velocity, **{**heat_kwargs, "element_order": 2})
    quadratic = QuadraticMesh3D(mesh)
    reaction = np.asarray(h.reaction_heat_rate, dtype=float)
    held = sum(abs(float(reaction[np.unique(np.asarray(quadratic.tagged_faces[tag]))].sum()))
               for tag in heat_kwargs["prescribed_temperature"])
    others = sum(abs(float(np.sum(a))) for a in (h.outward_convective_heat_rate, h.outward_prescribed_heat_rate,
                                                  h.generated_heat_rate) if a is not None)
    T = np.asarray(h.temperature, dtype=float)
    return 0.5 * (held + others), float(T.max() - T.min())


def refined(doc, prep, refinement):
    """(solve mesh, fluid sub-mesh, heat arguments) of the finer mesh."""
    from galerkin.conjugate_heat3d import region_submesh_3d

    from .buoyant3d import INTERFACE, prepare
    if refinement == "octasect":
        mesh = octasect(prep.mesh)
        return mesh, region_submesh_3d(mesh, prep.fluid_regions, INTERFACE), prep.heat_kwargs
    finer = doc.copy()
    es = float(doc.si["mesh"]["element_size"])
    finer.data["mesh"]["element_size"] = f"{es * REMESH_SHARE * 1e3!r} mm"
    finer.validate()
    other = prepare(finer)
    if other.tag_of != prep.tag_of or other.fluid_regions != prep.fluid_regions:
        raise RuntimeError("the remeshed document names other boundaries or fluid regions")
    return other.mesh, other.fluid_mesh, other.heat_kwargs


def check(doc, prep, temperature, refinement="octasect", unknown_cap=None) -> Change | str:
    """The ``Change`` of a solved document (``temperature``: the coupled solve's P2 temperature on ``prep.mesh``), or
    the reason it was not made: the refined flow above ``unknown_cap``."""
    start = time.perf_counter()
    if refinement not in REFINEMENTS:
        raise ValueError(f"refinement must be one of {REFINEMENTS}, not {refinement!r}")
    mesh, fluid, heat_kwargs = refined(doc, prep, refinement)
    parts = fluid_parts(fluid)
    unknowns = flow_unknowns(parts)
    if unknown_cap is not None and unknowns > unknown_cap:
        return (f"the finer flow has {unknowns:,} unknowns, above the check's {unknown_cap:,}")
    held = Field(prep.mesh, temperature)
    held.region_names = list(prep.mesh.region_names)
    velocities = flow3d_velocities(doc, prep.tag_of)
    with warnings.catch_warnings():         # the check's own solves: the document's warnings come from its own solve
        warnings.simplefilter("ignore")
        coarse = _heat(prep.heat_kwargs, prep.mesh, _sum(_held_flow(prep, velocities, held,
                                                                    fluid_parts(prep.fluid_mesh))))
        fine = _heat(heat_kwargs, mesh, _sum(_held_flow(prep, velocities, held, parts)))
    tiny = np.finfo(float).tiny
    return Change(refinement, (fine[0] - coarse[0]) / max(coarse[0], tiny), (fine[1] - coarse[1]) / max(coarse[1], tiny),
                  coarse[0], fine[0], coarse[1], fine[1], unknowns, time.perf_counter() - start)


def flow3d_velocities(doc, tag_of):
    """``{tag: (u, v, w)}`` in m/s of the document's ``flow.prescribed_velocity``, in its order."""
    from . import flow3d
    flow = flow3d._entry(doc)[1]["flow"]
    return {tag_of[b]: tuple(float(c) for c in v) for b, v in flow["prescribed_velocity"].items()}


def _sum(fields):
    if len(fields) == 1:
        return fields[0]
    return lambda points: sum(f(points) for f in fields)


def tree_without_check(tree):
    """A copy of the document tree with the check turned off (for a second solve inside it)."""
    out = copy.deepcopy(tree)
    out.setdefault("results", {})["mesh_check"] = False
    return out
