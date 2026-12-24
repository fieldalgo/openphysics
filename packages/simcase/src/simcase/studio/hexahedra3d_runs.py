# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D structure and natural frequency runs on hexahedra (``mesh.element_type`` "hexahedron").

The run route's table (``run_kinds``) gives a ``mechanics.elasticity3d`` or ``mechanics.modes3d`` document with that key the
rows here (``STRUCTURE``, ``FREQUENCIES``), with record formats of their own: a Studio that does not know hexahedra refuses such
a record by name instead of reading it as tetrahedra. Every other kind refuses the key in the engine's words.

- Mesh (``mesh``, in the mesh child): ``simcase.build_hexahedra3d``, then the 8- or 27-node mesh of ``element_order``.
- Solve: ``simcase.run`` of the document. It builds the same grid again, which costs little beside the solve; a grid other
  than the kept one is an internal error.
- Drawing (``CellView``): every cell is cut into 6 (8 nodes) or 48 (27 nodes) tetrahedra on its own nodes, equal cuts on both
  sides of a face, so the surface, the cut and the point search are the tetrahedral ones. These tetrahedra are not saved, and
  not counted anywhere.
- Stress: ``corner_stress``, the stress at the corners of each cell, interpolated in the cell. The mean of a cell leaves out
  the bending inside it, and is answered beside it as a value only. A field is given at the three corners of each triangle
  (``triangle_corners``), because neighbouring cells are not averaged.
- Probe: the cell's own shape functions, not the tetrahedra.
"""

from __future__ import annotations

import copy
import logging
import types

import numpy as np

import simcase
from simcase import Document, DocumentError, GeometryError

from . import elasticity3d_runs, modes3d_runs, stress3d_runs

STRUCTURE_RECORD = "mechanics-elasticity3d-hexahedra-run-v1"
MODES_RECORD = "mechanics-modes3d-hexahedra-run-v1"
KINDS = (elasticity3d_runs.PHYSICS, modes3d_runs.PHYSICS)
#: a rough speed of the grid and its drawing, for the expected time (s per cell, beside a start of 1 s)
SECONDS_PER_CELL = 1e-4
#: the grid of up to so many nodes is made with the estimate, in a quarter of a second, so that whatever would stop
#: it is said at the check, where the page can go back to tetrahedra; the page's own limit for hexahedra it chose
CHECKED_NODES = 7000
_PAIRS = stress3d_runs._PAIRS
#: the six tetrahedra a box of eight corners is drawn as, all around its diagonal 0-6: equal cuts of equal boxes match on
#: the face between them
_CUT = np.array([(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)])
_CORNERS = np.array([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)])
_TET_FACES = np.array([(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)])


def wanted(doc) -> bool:
    """Whether a document of one of ``KINDS`` asks for hexahedra."""
    physics = doc.get("physics") if isinstance(doc, dict) else None
    types_ = [p.get("type") for p in physics.values() if isinstance(p, dict)] if isinstance(physics, dict) else []
    mesh_ = doc.get("mesh") if isinstance(doc, dict) else None
    hexahedra = isinstance(mesh_, dict) and mesh_.get("element_type") == "hexahedron"
    return hexahedra and len(types_) == 1 and types_[0] in KINDS


def order_of(doc):
    """``element_order`` of the document's one physics entry, as written."""
    return next(iter(doc["physics"].values())).get("element_order")


# ----------------------------------------------------------------------------- the mesh

def _read(doc) -> Document:
    """The document as the engine reads it; a refusal as ``GeometryError``, which the mesh routes answer."""
    try:
        out = Document.from_dict(copy.deepcopy(doc))
        out.validate()
        return out
    except DocumentError as exc:
        errors = [d for d in getattr(exc, "diagnostics", None) or [] if getattr(d, "severity", None) == "error"]
        first = errors[0] if errors else exc
        raise GeometryError(getattr(first, "message", None) or str(first), path=getattr(first, "path", None),
                            code=getattr(first, "code", None)) from exc


def _estimate(read):
    """``simcase.estimate_hexahedra3d``, and the grid itself up to ``CHECKED_NODES``; a refusal as ``GeometryError``, and any
    other failure too: the check then still shows the model."""
    try:
        size = simcase.estimate_hexahedra3d(read)
        if size.nodes <= CHECKED_NODES:
            simcase.build_hexahedra3d(read)
        return size
    except DocumentError as exc:
        raise GeometryError(getattr(exc, "message", None) or str(exc), path=exc.path, code=exc.code) from exc
    except GeometryError:
        raise
    except Exception as exc:
        logging.getLogger(__name__).exception("the grid of hexahedra failed")
        raise GeometryError(f"mesh.element_type: the grid of hexahedra could not be made ({type(exc).__name__}: {exc}); this is an "
                            "error of the program, not of the model", path="mesh.element_type", code="E-CONTRACT") from exc


def estimate(doc: dict, component: str | None = None) -> dict:
    """``mesh3d_jobs.estimate`` of a hexahedral document: the exact count, or the engine's refusal (a shape the grid cannot
    follow, too many cells, too many unknowns, a grid that cannot be made)."""
    read = _read(doc)
    name = read.component.name
    if component is not None and component != name:
        raise GeometryError(f"no component {component!r}")
    size = _estimate(read)
    found = next(d for d in size.diagnostics if d.code == "I-MESH-ESTIMATE")
    return {"code": found.code, "message": found.message, "component": name, "hexahedra": size.hexahedra,
            "nodes_per_cell": size.nodes_per_cell, "nodes": size.nodes, "limit": size.limit,
            "seconds": 1.0 + SECONDS_PER_CELL * size.hexahedra, "route": size.route, "count": "exact",
            "notes": [d.message for d in size.diagnostics if d.code == "W-MESH-ASPECT"]}


def _lattice(nodes, hexes, order) -> np.ndarray:
    """(H, n, n, n) node numbers of box cells by place along x, y and z, n = order + 1."""
    x = nodes[hexes]
    low = x.min(axis=1, keepdims=True)
    at = np.rint((x - low) / (x.max(axis=1, keepdims=True) - low) * order).astype(int)
    out = np.full((len(hexes),) + (order + 1,) * 3, -1, dtype=np.int64)
    out[np.arange(len(hexes))[:, None], at[..., 0], at[..., 1], at[..., 2]] = hexes
    return out


def split(nodes, hexes, order) -> tuple[np.ndarray, np.ndarray]:
    """(tetrahedra (T, 4), the cell of each): 6 or 48 a cell, on the cell's own nodes."""
    grid = _lattice(nodes, hexes, order)
    parts = []
    for i, j, k in np.ndindex(order, order, order):
        corner = np.stack([grid[:, i + a, j + b, k + c] for a, b, c in _CORNERS], axis=1)
        parts.append(corner[:, _CUT])
    tets = np.concatenate(parts, axis=1).reshape(-1, 4)
    return tets, np.repeat(np.arange(len(hexes)), 6 * order ** 3)


def drawn_faces(tets, regions) -> np.ndarray:
    """The triangles between a filled place and an empty one, or between two regions, wound out of the lower tetrahedron."""
    faces = tets[:, _TET_FACES].reshape(-1, 3)
    owner = np.repeat(np.arange(len(tets)), 4)
    key = np.sort(faces, axis=1)
    order = np.lexsort(key.T[::-1])
    key, faces, owner = key[order], faces[order], owner[order]
    same = np.all(key[1:] == key[:-1], axis=1)
    first = np.concatenate([[True], ~same])
    paired = np.concatenate([same, [False]])
    differ = np.zeros(len(key), dtype=bool)
    differ[:-1] = same & (regions[owner[1:]] != regions[owner[:-1]])
    return faces[first & (~paired | differ)]


def mesh(doc: dict, component, cx) -> tuple[dict, dict, dict]:
    """(arrays, summary, the kept mesh's own arrays) of the mesh child, as it writes them for tetrahedra."""
    from . import mesh3d_jobs
    read = _read(doc)
    order = int(order_of(read.si))
    size, linear = _estimate(read), simcase.build_hexahedra3d(read)
    solver = simcase.quadratic_hexahedra3d(linear) if order == 2 else linear
    nodes, hexes = np.asarray(solver.nodes, dtype=np.float64), np.asarray(solver.hexes, dtype=np.int64)
    regions = np.asarray(linear.regions, dtype=np.int64)
    tets, cell = split(nodes, hexes, order)
    drawn = types.SimpleNamespace(nodes=nodes, tagged_faces={"drawn": drawn_faces(tets, regions[cell])}, interfaces={})
    used, triangles, faces, colour, names = mesh3d_jobs._surface_extrude(drawn, cx)
    stats = {"nodes": int(len(nodes)), "hexahedra": int(len(hexes)), "nodes_per_cell": size.nodes_per_cell,
             "regions": int(len(linear.region_names)), "longest_over_shortest": size.longest_over_shortest,
             "surface_triangles": int(len(triangles))}
    summary = {"component": read.component.name, "region_names": names, "route": size.route,
               "mesh_region_names": list(linear.region_names), "estimate": float(len(hexes)),
               "diagnostics": [d.message for d in size.diagnostics],
               "stats": stats, "corner_nodes": int(linear.num_nodes)}
    arrays = {"nodes": nodes, "tetrahedra": tets, "tetrahedron_regions": regions[cell], "surface_nodes": used,
              "surface_triangles": triangles, "surface_faces": faces, "surface_regions": colour, "quality": np.zeros(0)}
    return arrays, summary, {"hexahedra": hexes, "hexahedron_regions": regions}


def cell_edges(positions, edges, global_ids, corner_nodes) -> np.ndarray:
    """Mask of the drawn triangle ``edges`` that lie on an edge of a cell: along one axis and with a corner of a cell at an
    end. The others are the cuts of a face, which are not drawn."""
    ends = positions[edges]
    along = np.count_nonzero(ends[:, 0] != ends[:, 1], axis=1) == 1
    return along & np.any(np.asarray(global_ids)[edges] < corner_nodes, axis=1)


# ----------------------------------------------------------------------------- the result

class _DrawnMesh:
    """The tetrahedra a hexahedral result is drawn on, with the names the answers read of a tetrahedral mesh."""

    def __init__(self, kept, hexes):
        self.nodes, self.tets, self.regions = kept.nodes, kept.tetrahedra, kept.tetrahedron_regions
        self.region_names = list(kept.region_names)
        self.num_nodes, self.num_tets = len(self.nodes), len(self.tets)
        self.hexes = hexes
        self.cell = np.repeat(np.arange(len(hexes)), len(self.tets) // len(hexes))


class CellView:
    """A hexahedral result on its drawn mesh; everything else is the result's own."""

    def __init__(self, result, kept):
        self.result, self.mesh = result, _DrawnMesh(kept, np.asarray(result.mesh.hexes))
        self.order = int(result.mesh.order)
        self.lattice = _lattice(self.mesh.nodes, self.mesh.hexes, self.order)

    def __getattr__(self, name):
        return getattr(self.__dict__["result"], name)

    def place(self, cells, points):
        """The place of ``points`` (..., 3) in their ``cells`` (...), 0 to 1 along each axis."""
        x = self.mesh.nodes[self.mesh.hexes[cells][..., :8]]
        low, high = x.min(axis=-2), x.max(axis=-2)
        return (np.asarray(points) - low) / (high - low)

    def stress_at(self, cells, points) -> np.ndarray:
        """(..., 3, 3) Pa: ``corner_stress`` interpolated in each point's cell."""
        s = self.place(cells, points)
        x = self.mesh.nodes[self.mesh.hexes[cells][..., :8]]
        upper = x > (x.min(axis=-2, keepdims=True) + x.max(axis=-2, keepdims=True)) / 2
        weight = np.where(upper, s[..., None, :], 1 - s[..., None, :]).prod(axis=-1)
        return np.einsum("...a,...aij->...ij", weight, np.asarray(self.result.solid.corner_stress)[cells])

    def nodal_at(self, cell, point, values) -> np.ndarray:
        """A nodal field (N, ...) at a point of one cell, by the cell's shape functions."""
        s = self.place(cell, point)
        at = np.arange(self.order + 1) / self.order
        basis = [np.array([np.prod([(t - at[j]) / (at[i] - at[j]) for j in range(len(at)) if j != i])
                           for i in range(len(at))]) for t in s]
        return np.einsum("i,j,k,ijk...->...", *basis, np.asarray(values, dtype=np.float64)[self.lattice[cell]])


def solve(doc: dict, kept) -> CellView:
    result = simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    if not (np.array_equal(result.mesh.nodes, kept.nodes) and np.array_equal(result.mesh.hexes, kept.mesh_arrays["hexahedra"])):
        raise RuntimeError("the solved grid is not the kept one")
    return CellView(result, kept)


def _component(tensor, field) -> np.ndarray:
    if field == "von_mises_stress":
        return simcase.von_mises(tensor)
    a, b = _PAIRS[field.rsplit("_", 1)[1]]
    return tensor[..., a, b]


def surface_values(view, field, kept, triangle_tets) -> np.ndarray:
    """(3 x triangles,): the field at the three corners of each surface triangle, in the triangle's own cell."""
    ids = np.asarray(kept.surface["surface_nodes"])[np.asarray(kept.surface["surface_triangles"])]
    cells = np.repeat(view.mesh.cell[triangle_tets][:, None], 3, axis=1)
    return _component(view.stress_at(cells, view.mesh.nodes[ids]), field).ravel()


def cut_values(view, field, cut) -> np.ndarray:
    """(3 x triangles,): the field at the three corners of each triangle of a cut."""
    cells = np.repeat(view.mesh.cell[cut.tetrahedra][:, None], 3, axis=1)
    return _component(view.stress_at(cells, cut.points[cut.triangles]), field).ravel()


def _largest(view) -> tuple[dict, dict]:
    """The largest von Mises stress of each region: at a corner of a cell, and as a mean of a cell."""
    corner = _component(np.asarray(view.result.solid.corner_stress), "von_mises_stress")
    mean, regions, hexes = np.asarray(view.result.von_mises_stress), np.asarray(view.result.mesh.regions), view.mesh.hexes
    at, means = {}, {}
    for j, name in enumerate(view.mesh.region_names):
        mine = np.flatnonzero(regions == j)
        if not len(mine):
            continue
        c, k = np.unravel_index(int(np.argmax(corner[mine])), corner[mine].shape)
        cell = int(mine[c])
        at[name] = {"value": float(corner[cell, k]), "unit": "Pa", "hexahedron": cell,
                    "position_m": view.mesh.nodes[hexes[cell, k]].tolist()}
        cell = int(mine[int(np.argmax(mean[mine]))])
        means[name] = {"value": float(mean[cell]), "unit": "Pa", "hexahedron": cell,
                       "position_m": view.mesh.nodes[hexes[cell, :8]].mean(axis=0).tolist()}
    return at, means


def structure_values(view, run, base: dict, mesh: dict) -> dict:
    """``elasticity3d_runs.values`` with the stress at the corners of the cells, and the largest cell mean beside it."""
    i = int(view.maximum_displacement_node)
    at, means = _largest(view)
    applied = np.asarray(view.solid.applied_force, dtype=np.float64)
    reaction = np.asarray(view.reaction_force, dtype=np.float64)
    return {**base,
            "maximum_displacement": {"value": float(view.maximum_displacement), "unit": "m", "node": i,
                                     "position_m": view.mesh.nodes[i].tolist(),
                                     "region": stress3d_runs._region_of_node(view.mesh, i)},
            "maximum_von_mises_stress_by_region": at, "maximum_cell_mean_von_mises_stress_by_region": means,
            "reaction_force_by_support": {k: {"value": [float(v) for v in f], "unit": "N"}
                                          for k, f in view.reaction_force_by_support().items()},
            "strain_energy": {"value": float(view.strain_energy), "unit": "J"},
            "force_imbalance": {"value": [float(v) for v in (applied + reaction).sum(axis=0)], "unit": "N"},
            "mesh": mesh}


def structure_probe(view, mesh, found) -> dict:
    """``stress3d_runs.probe_values`` in the point's cell."""
    cell = int(mesh.cell[found.tetrahedron])
    u = view.nodal_at(cell, found.point, view.displacement)
    s = view.stress_at(cell, found.point)
    return {"displacement": {"value": [float(v) for v in u], "unit": "m"},
            "displacement_magnitude": {"value": float(np.linalg.norm(u)), "unit": "m"},
            "stress": {"value": {c: float(s[a, b]) for c, (a, b) in _PAIRS.items()}, "unit": "Pa"},
            "von_mises_stress": {"value": float(_component(s, "von_mises_stress")), "unit": "Pa"}}


class _ModeView(modes3d_runs.ModeView):
    def __init__(self, view, mode):
        super().__init__(view, mode)
        self.nodal_at = view.nodal_at


def at_mode(view, value) -> _ModeView:
    return _ModeView(view, modes3d_runs.mode_of(view, value))


def mode_probe(view, mesh, found) -> dict:
    u = view.nodal_at(int(mesh.cell[found.tetrahedron]), found.point, view.shape)
    return {"mode": view.mode, "frequency": {"value": view.frequency, "unit": "Hz"},
            "mode_shape": {"value": [float(v) for v in u], "unit": modes3d_runs.UNIT},
            "mode_shape_magnitude": {"value": float(np.linalg.norm(u)), "unit": modes3d_runs.UNIT}}


def _answers(module, **changed):
    """A kind's answers module with some of its names replaced; without its check on a kept mesh, which reads tetrahedra:
    Run answers the supports and loads before it solves."""
    names = {k: v for k, v in vars(module).items() if not k.startswith("__") and k != "check_on_mesh"}
    return types.SimpleNamespace(**{**names, **changed})


STRUCTURE = _answers(
    elasticity3d_runs, values=structure_values, probe_values=structure_probe, surface_values=surface_values,
    cut_values=cut_values,
    FIELDS={k: ("triangle_corners" if where == "triangles" else where, unit, column)
            for k, (where, unit, column) in elasticity3d_runs.FIELDS.items()})
FREQUENCIES = _answers(modes3d_runs, at_mode=at_mode, probe_values=mode_probe)
