# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mesh.element_type: "hexahedron"``: a grid of box cells for a ``3d`` component whose faces are all normal to x, y or z.

Grid lines run through every face of the component and cut each interval between them into the fewest equal parts at
most ``mesh.element_size`` long; cells in void are left out. No mesher is needed. Boundary names, selections and
boundary tags are those of the tetrahedral routes. A shape the grid cannot follow is refused by the feature's name before
any meshing, never meshed with tetrahedra instead. Lengths are pm in the geometry and m in the mesh.
"""
from __future__ import annotations

import numpy as np
from physmat.kernels import told_apart

from .diagnostics import DocumentError

HEXAHEDRON, TETRAHEDRON = "hexahedron", "tetrahedron"
ELEMENT_TYPES = (TETRAHEDRON, HEXAHEDRON)
#: the physics types that solve on hexahedra; every other type refuses the key's value by name
KINDS = ("mechanics.elasticity3d", "mechanics.modes3d", "mechanics.thermoelastic3d")
#: element_order -> nodes of a cell
NODES = {1: 8, 2: 27}
#: a cell longer than this many times its smallest side is reported (``W-MESH-ASPECT``)
MAXIMUM_ASPECT = 1e4
ROUTE = "hexahedra"


def _refuse(message, path, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def wanted(data) -> bool:
    """Whether a document's data (or SI tree) asks for hexahedra."""
    mesh = data.get("mesh") if isinstance(data, dict) else None
    return isinstance(mesh, dict) and mesh.get("element_type") == HEXAHEDRON


def layout(kind, order) -> str:
    """The field layout of a kind's result on cells of an order."""
    return f"{kind}-hex{NODES[order]}-node-cell-regions-v1"


def refuse_other_kinds(data) -> None:
    """Refuse ``"hexahedron"`` for a document with a physics type outside ``KINDS``."""
    if not wanted(data):
        return
    physics = data.get("physics")
    for entry in physics.values() if isinstance(physics, dict) else ():
        kind = entry.get("type") if isinstance(entry, dict) else None
        if kind not in KINDS:
            _refuse(f'mesh.element_type: {kind} does not solve on hexahedra; "hexahedron" is taken by {", ".join(KINDS)}. '
                    "Remove mesh.element_type", "mesh.element_type")


def validate(doc, kind) -> None:
    """The refusals of a hexahedral document of one of ``KINDS`` that need no meshing."""
    name, p = next(iter(doc.si["physics"].items()))
    where = f"physics.{name}.element_order"
    order = p.get("element_order")
    if not wanted(doc.si):
        if order == 2 and kind == "mechanics.elasticity3d":
            _refuse(f'{where}: {kind} takes no ten-node tetrahedra; element_order 2 needs mesh.element_type "hexahedron" '
                    "(27-node cells), for a component of boxes and slab layers", where)
        return
    if order is None:
        _refuse(f'{where}: required with mesh.element_type "hexahedron": 1 (8-node cells) or 2 (27-node cells, advised)',
                where, "E-KEY-MISSING")
    if (doc.data.get("results") or {}).get("derived"):
        _refuse('results.derived: not evaluated on hexahedra yet; remove it or mesh.element_type', "results.derived")
    if p.get("preconditioner") is not None:
        _refuse(f"physics.{name}.preconditioner: the solve on hexahedra chooses its own; remove it or mesh.element_type",
                f"physics.{name}.preconditioner")
    if (doc.data.get("results") or {}).get("mesh_check"):
        _refuse("results.mesh_check: not made on hexahedra yet; remove it and compare a run with a smaller mesh.element_size, or "
                "remove mesh.element_type", "results.mesh_check")
    if p.get("material_axes"):
        _refuse(f"physics.{name}.material_axes: hexahedra take isotropic materials only; remove mesh.element_type",
                f"physics.{name}.material_axes")
    for material, constants in (doc.si.get("materials") or {}).items():
        if isinstance(constants, dict) and "orthotropic" in constants:
            _refuse(f"materials.{material}.orthotropic: hexahedra take isotropic materials only; remove "
                    "mesh.element_type to solve this document on tetrahedra", f"materials.{material}.orthotropic")
        if isinstance(constants, dict) and np.ndim(constants.get("thermal_conductivity")) == 1:
            _refuse(f"materials.{material}.thermal_conductivity: hexahedra take one value, not three along the material axes; "
                    "remove mesh.element_type to solve this document on tetrahedra", f"materials.{material}.thermal_conductivity")
    comp = doc.component
    base = f"geometry.components.{comp.name}"
    if (doc.data.get("mesh") or {}).get("controls"):
        _refuse('mesh.controls: mesh.element_type "hexahedron" takes one mesh.element_size for the whole grid',
                "mesh.controls")
    if comp.background.get("mesh_size") is not None:
        _refuse(f'{base}.background.element_size: mesh.element_type "hexahedron" takes one mesh.element_size for the '
                "whole grid", f"{base}.background.element_size")
    from .thermal3d import is_extrude_route
    lone = is_extrude_route(comp)
    for i, feature in enumerate(comp.features):
        path = f"{base}.features[{i}]"
        what = _unfit(feature)
        if what:
            _refuse(f'mesh.element_type "{HEXAHEDRON}" takes boxes, slab layers and rectangular extrudes, whose faces are '
                    f"all normal to x, y or z; {what}. Remove mesh.element_type to mesh this component with tetrahedra",
                    path, "E-3D-COMBINATION")
        if feature.mesh_size is not None and not lone:
            _refuse(f'{path}.element_size: mesh.element_type "hexahedron" takes one mesh.element_size for the whole grid',
                    f"{path}.element_size")


def fits(comp) -> bool:
    """Whether a component's shape can be meshed as a grid."""
    return not getattr(comp, "from_file", False) and not any(_unfit(feature) for feature in comp.features)


def _unfit(feature):
    """Why the grid cannot follow a feature, or None."""
    if feature.type == "box":
        return None
    if feature.type == "layers":
        layer = next((lay for lay in feature.data["layers"] if "footprint" in lay), None)
        return None if layer is None else f"layers {feature.name!r} has footprint layers"
    if feature.type == "extrude":
        profile = (feature.data.get("profile") or {}).get("type") or feature.data.get("profile_type")
        return None if profile == "rect" else f"extrude {feature.name!r} has a {profile} profile"
    return f"{feature.type} {feature.name!r} is not one of them"


def _cuts(edges, h):
    """Parts of each interval between consecutive pm ``edges``: the fewest at most ``h`` m long."""
    lengths = np.diff(np.array([_metres(e) for e in edges]))
    return np.maximum(1, np.ceil(lengths / h * (1 - 1e-12))).astype(np.int64)


def _metres(value):
    from .thermal3d import _metres as metres
    return metres(value)


class Blocks:
    """The coarse grid of a component: its faces' coordinates, and who owns each block between them."""

    def __init__(self, doc):
        from .thermal3d import is_extrude_route
        self.doc, self.comp = doc, doc.component
        d = self.comp.domain
        self.lone = is_extrude_route(self.comp)
        self.size = float(doc.si["mesh"]["element_size"])
        if self.lone:
            from .geometry_document import layer_stack
            stack = layer_stack(doc.geometry_model, self.comp.name)
            if self.comp.features[0].mesh_size is not None:
                self.size = _metres(self.comp.features[0].mesh_size)
            self.edges = [[d["xmin"], d["xmax"]], [d["ymin"], d["ymax"]], list(stack.levels)]
            owners = stack.table_for(["plate"])["plate"]
            self.names = [r for r in stack.materials if r in owners]
            self.region = np.array([self.names.index(r) if r is not None else -1 for r in owners]).reshape(1, 1, -1)
            self.complex = None
        else:
            from . import geometry_engine3d as engine
            self.complex = cx = engine._evaluate(self.comp, through_meshloom=False)
            # the domain cuts a box that reaches outside it (I-SHAPE-CLIPPED), in x and y as in z
            xs, ys = ([v for v in lines if d[a + "min"] <= v <= d[a + "max"]] for a, lines in zip("xy", engine._grid_lines(cx)))
            self.edges = [list(xs), list(ys), list(cx.levels)]
            present = {c.region for c in cx.cells if not c.void}
            self.names = [r for r in cx.region_names() if r in present]
            fine = engine._grid_cells(cx, xs, ys)
            region = {(c.fine, c.slab): -1 if c.void else self.names.index(c.region) for c in cx.cells}
            self.region = np.array([[[region[fine[i][j], k] for k in range(len(cx.levels) - 1)]
                                     for j in range(len(ys) - 1)] for i in range(len(xs) - 1)])
        self.cuts = [_cuts(edges, self.size) for edges in self.edges]

    @property
    def intervals(self) -> tuple:
        return tuple(int(c.sum()) for c in self.cuts)

    def count(self) -> int:
        """Cells, counted without building them."""
        nx, ny, nz = (c.astype(object) for c in self.cuts)           # exact however large
        return int(np.sum((nx[:, None, None] * ny[None, :, None] * nz[None, None, :])[self.region >= 0]))

    def node_count(self, order) -> int:
        """Nodes of the mesh of an order, counted without building it: the corners, edges, faces and insides of the blocks
        that a filled block touches."""
        inside = [order * c.astype(object) - 1 for c in self.cuts]
        filled = np.pad(self.region >= 0, 1)
        total = 0
        for corner in np.ndindex(2, 2, 2):              # along each axis: the faces between intervals, or their insides
            used, sizes = filled, []
            for axis, on_face in enumerate(corner):
                low = np.moveaxis(used, axis, 0)
                used = np.moveaxis(low[:-1] | low[1:] if on_face else low[1:-1], 0, axis)
                sizes.append(np.ones(len(inside[axis]) + 1, dtype=object) if on_face else inside[axis])
            nx, ny, nz = sizes
            total += int(np.sum((nx[:, None, None] * ny[None, :, None] * nz[None, None, :])[used]))
        return total

    def aspect(self):
        """(the largest ratio of a cell's sides, the two pm edges of its shortest side, that side's axis)."""
        sides = [np.diff(np.array([_metres(e) for e in edges])) / cuts for edges, cuts in zip(self.edges, self.cuts)]
        grid = np.stack(np.broadcast_arrays(sides[0][:, None, None], sides[1][None, :, None], sides[2][None, None, :]))
        ratio = np.where(self.region >= 0, grid.max(axis=0) / grid.min(axis=0), 0.0)
        at = np.unravel_index(int(ratio.argmax()), ratio.shape)
        axis = int(grid[(slice(None), *at)].argmin())
        return float(ratio[at]), self.edges[axis][at[axis]:at[axis] + 2], axis

    def check(self) -> None:
        """Refuse more cells than ``mesh.element_count_limit`` before any is built; report the count and the shape."""
        from physmat.units import Diagnostic

        from .geometry_engine3d import DEFAULT_ELEMENT_COUNT_LIMIT
        limit = int((self.doc.data.get("mesh") or {}).get("element_count_limit", DEFAULT_ELEMENT_COUNT_LIMIT))
        n, (nx, ny, nz) = self.count(), self.intervals
        grid = f"{n:,} hexahedra on a grid of {nx:,} x {ny:,} x {nz:,}"
        if n > limit:
            _refuse(f"component {self.comp.name}: {grid}; the limit is {limit:,}. Grid lines run through the faces of every "
                    "box, across the whole component, so many small boxes multiply the cells. Use a larger "
                    'mesh.element_size, remove mesh.element_type ("tetrahedron" refines near the boxes only) or raise '
                    "mesh.element_count_limit.", "mesh.element_count_limit", "E-MESH-ESTIMATE")
        ratio, pair, axis = self.aspect()
        found = [Diagnostic("I-MESH-ESTIMATE", f"geometry.components.{self.comp.name}",
                            f"{grid}; the longest side of a cell is at most {ratio:.3g} times its shortest")]
        if ratio > MAXIMUM_ASPECT:
            unit = float(self.comp.pm_per_unit)
            told = told_apart(pair[0] / unit, pair[1] / unit, spec=".12g")
            found.append(Diagnostic("W-MESH-ASPECT", "mesh.element_type", (
                f"a cell is {ratio:.3g} times as long as it is thick: two faces lie at {'xyz'[axis]} = "
                f"{told[0]} and {told[1]} {self.comp.length_unit}. If they are meant to coincide, "
                "give them the same coordinate; so flat a cell loses digits in the solve")))
        seen = {(d.code, d.path) for d in self.doc.diagnostics}
        self.doc.diagnostics.extend(d for d in found if (d.code, d.path) not in seen)


class Grid:
    """The mesh of a hexahedral document: ``linear`` (``galerkin.hexahedra.HexMesh3D``, metres, its exterior faces under the
    component's boundary tags) and the selection of its exterior faces by a document's boundary names."""

    def __init__(self, doc, blocks=None):
        from galerkin.hexahedra import HexMesh3D, box_hex_mesh
        self.blocks = blocks = Blocks(doc) if blocks is None else blocks
        blocks.check()
        axes, owner = [], []
        for edges, cuts in zip(blocks.edges, blocks.cuts):
            points = [_metres(e) for e in edges]
            axes.append(np.concatenate([np.linspace(a, b, n + 1)[:-1] for a, b, n in zip(points, points[1:], cuts)]
                                       + [points[-1:]]))
            owner.append(np.repeat(np.arange(len(cuts)), cuts))
        box = box_hex_mesh(*axes)
        # the block of each cell, from its lowest corner: a node number of the grid is not assumed
        low = box.nodes[box.hexes].min(axis=1)
        at = [own[np.searchsorted(points, low[:, a])] for a, (own, points) in enumerate(zip(owner, axes))]
        region = blocks.region[at[0], at[1], at[2]]
        kept = region >= 0
        used, local = np.unique(box.hexes[kept], return_inverse=True)
        bare = HexMesh3D(box.nodes[used], local.reshape(-1, 8), regions=region[kept], region_names=list(blocks.names))
        self.faces = bare.outward_boundary_faces()
        self.tags = self._name_faces(bare.nodes)
        tagged = {str(t): self.faces[self.tags == t] for t in sorted(set(self.tags.tolist()))}
        self.linear = HexMesh3D(bare.nodes, bare.hexes, regions=bare.regions, region_names=bare.region_names,
                                tagged_faces=tagged)

    def _name_faces(self, nodes):
        x = nodes[self.faces]
        self.axis = np.argmin(np.ptp(x, axis=1), axis=1)
        self.level = x[np.arange(len(x)), 0, self.axis]
        self.centre = x.mean(axis=1)
        tags = np.full(len(x), "void", dtype=object)
        if self.blocks.lone:
            for axis, names in enumerate((("left", "right"), ("bottom", "top"), ("z0", "z1"))):
                for name, edge in zip(names, (self.blocks.edges[axis][0], self.blocks.edges[axis][-1])):
                    tags[(self.axis == axis) & (self.level == _metres(edge))] = name
            return tags
        self.face_of = np.full(len(x), -1)
        for f in self.blocks.complex.faces:
            if f.exterior:
                on = (self.axis == f.axis) & (self.level == _metres(f.coord))
                on[on] = _inside(f, self.centre[on])
                if np.any(self.face_of[on] >= 0):
                    raise RuntimeError("two faces of the geometry claim one face of the grid")
                self.face_of[on] = f.index
                tags[on] = f.tag
        if np.any(self.face_of < 0):
            raise RuntimeError("a face of the grid lies on no face of the geometry")
        return tags

    def select(self, key, where=None):
        """Mask over ``faces``: the exterior faces a boundary name of the document selects."""
        if self.blocks.lone:
            return self.tags == key
        from .geometry_engine3d import _resolve_boundary
        chosen = _resolve_boundary(self.blocks.complex, self.blocks.comp, key, key if where is None else where, ())
        return np.isin(self.face_of, sorted(chosen))

    def mesh(self, order, claims=None):
        """The solver's mesh, of 8- or 27-node cells. ``claims`` {name: mask} are named faces of their own, taken out of the
        tags they overlap: galerkin names every exterior face once."""
        from galerkin.hexahedra import HexMesh3D
        linear = self.linear
        if claims:
            free = ~np.any(list(claims.values()), axis=0)
            tagged = {t: self.faces[free & (self.tags == t)] for t in linear.tagged_faces}
            tagged = {**{t: f for t, f in tagged.items() if len(f)}, **{n: self.faces[mask] for n, mask in claims.items()}}
            linear = HexMesh3D(linear.nodes, linear.hexes, regions=linear.regions, region_names=linear.region_names,
                               tagged_faces=tagged)
        return linear if order == 1 else quadratic_hexahedra3d(linear)


def _inside(face, centres):
    """Whether each centre lies in the polygon with holes of an axis-aligned complex face (even-odd rule)."""
    a, b = [k for k in range(3) if k != face.axis]
    inside = np.zeros(len(centres), dtype=bool)
    u, v = centres[:, a], centres[:, b]
    for loop in face.loops:
        for p, q in zip(loop, loop[1:] + loop[:1]):
            if p[a] == q[a]:                            # an edge along b crosses the ray in the direction of a
                lo, hi = sorted((_metres(p[b]), _metres(q[b])))
                inside ^= (lo < v) & (v < hi) & (_metres(p[a]) > u)
    return inside


def build_hexahedra3d(document):
    """The 8-node grid (``galerkin.hexahedra.HexMesh3D``, metres) a document with ``mesh.element_type`` "hexahedron" is
    solved on, without solving. ``quadratic_hexahedra3d`` of it is the 27-node mesh."""
    from .schema import Document
    doc = document if isinstance(document, Document) else Document.from_dict(document)
    if not wanted(doc.data):
        _refuse('build_hexahedra3d takes a document with mesh.element_type "hexahedron"', "mesh.element_type")
    doc.validate()
    return Grid(doc.copy()).linear


def quadratic_hexahedra3d(mesh):
    """The 27-node mesh (``galerkin.hexahedra.QuadraticHexMesh3D``) that ``element_order`` 2 solves on, of the 8-node
    ``mesh`` of ``build_hexahedra3d``: its nodes first, then those of the edges, faces and cells."""
    from galerkin.hexahedra import QuadraticHexMesh3D
    return QuadraticHexMesh3D.from_mesh(mesh)


def triangles(quads):
    """Two triangles of each quadrilateral, wound alike."""
    quads = np.asarray(quads).reshape(-1, 4)
    return np.concatenate([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])


class Tetrahedra:
    """The grid cut into six tetrahedra a cell, for simcase's checks that walk tetrahedra (rigid motions, separate
    bodies, load scales). Equal cuts of a grid's cells match across faces, so its bodies and parts are the grid's."""

    CUT = np.array([(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)])

    def __init__(self, linear):
        self.nodes, self.num_nodes = linear.nodes, linear.num_nodes
        self.tets = np.asarray(linear.hexes)[:, self.CUT].reshape(-1, 4)
        self.regions = np.repeat(np.asarray(linear.regions), 6)
        self.region_names = list(linear.region_names)
        self.tagged_faces = {t: triangles(f) for t, f in linear.tagged_faces.items()}


#: node pairs of a 27-node cell and the node halfway between them: its edges, then the diagonals of its faces
_HALFWAY = np.array([(0, 1, 8), (1, 2, 9), (2, 3, 10), (3, 0, 11), (4, 5, 12), (5, 6, 13), (6, 7, 14), (7, 4, 15), (0, 4, 16),
                     (1, 5, 17), (2, 6, 18), (3, 7, 19), (0, 7, 20), (4, 3, 20), (1, 6, 21), (2, 5, 21), (0, 5, 22), (1, 4, 22),
                     (3, 6, 23), (7, 2, 23), (0, 2, 24), (3, 1, 24), (4, 6, 25), (5, 7, 25)])


def flag_corners(doc, mesh, linear, arguments, temperature) -> None:
    """``W-CONVECTION-CORNER`` of a heat solve on hexahedra, read on their tetrahedral cut. ``linear``: the solve's mesh of
    8-node cells, whose face tags are ``heat:<boundary>``; ``mesh``: that of the solve, ``temperature`` (N,) K at its nodes."""
    from . import convection_corner
    cut, corners, halfway = Tetrahedra(linear), linear.num_nodes, None
    corner = np.asarray(linear.hexes)[:, _HALFWAY[12:, :2]].reshape(-1, 2)[::2]      # the diagonal of each face that the cut has
    diagonals = np.unique(np.sort(corner, axis=1) @ [corners, 1])

    def along_the_cut(quads):
        quads = np.asarray(quads, dtype=np.int64).reshape(-1, 4)
        other = ~np.isin(np.sort(quads[:, [0, 2]], axis=1) @ [corners, 1], diagonals)
        return triangles(np.where(other[:, None], np.roll(quads, 1, axis=1), quads))
    cut.tagged_faces = {tag.removeprefix("heat:"): along_the_cut(quads) for tag, quads in linear.tagged_faces.items()}
    if mesh.hexes.shape[1] == 27:
        pairs = np.asarray(mesh.hexes)[:, _HALFWAY].reshape(-1, 3)
        halfway = convection_corner.midpoints(pairs[:, :2], corners, np.concatenate([temperature[:corners], temperature[pairs[:, 2]]]))
    convection_corner.flag(doc, cut, {
        "thermal_conductivity": arguments["thermal_conductivity"],
        "prescribed_temperature": {node: t for node, t in arguments["prescribed_temperature"].items() if node < corners},
        "convection": {tag.removeprefix("heat:"): value for tag, value in (arguments.get("convection") or {}).items()}},
        temperature[:corners], midpoint=halfway)


#: integrals over a unit interval of the products and values of its linear, and of its quadratic, shape functions
#: (ends, then the middle)
_LINE_MASS = {1: np.array([[2, 1], [1, 2]]) / 6, 2: np.array([[4, -1, 2], [-1, 4, 2], [2, 2, 16]]) / 30}
_LINE_LOAD = {1: np.array([1, 1]) / 2, 2: np.array([1, 1, 4]) / 6}
#: (line function along the first edge, along the second) of each face node, in galerkin's order
_FACE = {1: [(0, 0), (1, 0), (1, 1), (0, 1)],
         2: [(0, 0), (1, 0), (1, 1), (0, 1), (2, 0), (1, 2), (2, 1), (0, 2), (2, 2)]}


def shares_by_name(points, faces, reaction, order, weight=None) -> dict:
    """``thermal3d.heat_rates_by_name`` on rectangular 4- or 9-node faces: the part of a nodal reaction (N,) that each name
    of ``faces`` {name: (F, 4 | 9)} carries. A name that shares no node with another gets the sum over its nodes; names
    that share nodes are read through the field on their faces whose boundary mass matrix gives the reaction. ``weight`` (N,)
    gives the integral of weight times that field: a coordinate, for a moment."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    reaction = np.asarray(reaction, dtype=float)
    nodes = {k: np.unique(f) for k, f in faces.items()}
    held = np.bincount(np.concatenate(list(nodes.values())), minlength=len(reaction)) if nodes else np.zeros(0)
    shared = [k for k, ids in nodes.items() if np.any(held[ids] > 1)]
    out = {k: float(reaction[ids].sum() if weight is None else (weight[ids] * reaction[ids]).sum())
           for k, ids in nodes.items() if k not in shared}
    if shared:
        pairs = _FACE[order]
        block = np.array([[_LINE_MASS[order][i, k] * _LINE_MASS[order][j, m] for k, m in pairs] for i, j in pairs])
        load = np.array([_LINE_LOAD[order][i] * _LINE_LOAD[order][j] for i, j in pairs])

        def area(f):
            return np.linalg.norm(points[f[:, 1]] - points[f[:, 0]], axis=1) * np.linalg.norm(
                points[f[:, 3]] - points[f[:, 0]], axis=1)

        every = np.concatenate([faces[k] for k in shared])
        every = every[np.unique(np.sort(every, axis=1), axis=0, return_index=True)[1]]
        ids, local = np.unique(every, return_inverse=True)
        local, n = local.reshape(every.shape), every.shape[1]
        mass = coo_matrix(((area(every)[:, None, None] * block).ravel(),
                           (np.repeat(local, n, axis=1).ravel(), np.tile(local, (1, n)).ravel())),
                          shape=(len(ids), len(ids))).tocsc()
        field = np.zeros(len(reaction))
        field[ids] = spsolve(mass, reaction[ids])
        for k in shared:
            f = faces[k]
            out[k] = float(area(f) @ (field[f] @ load if weight is None else np.einsum("fi,ij,fj->f", weight[f], block, field[f])))
    return {k: out[k] for k in faces}
