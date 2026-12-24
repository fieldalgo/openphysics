# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Hexahedral meshes with steady heat, linear elasticity, thermal stress and natural frequencies on them, in SI units.

``HexMesh3D`` (8 nodes a cell) and ``QuadraticHexMesh3D`` (27) are separate from the tetrahedral ``Mesh3D``, and
the solvers here are separate from the tetrahedral ones, which take tetrahedra only.
The mesh given sets the element order. See docs/packages/galerkin/hexahedra.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType, SimpleNamespace
import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from . import _temperature_bounds
from . import _hex_elements as _cells
from . import _spd_solve, _structural_eigen, large_deflection
from ._elasticity3d import (CORRECTION_LIMIT, REACH_LIMIT, ROUNDING_KEPT, accepted_rounding, check_constraints,
                            check_parts_held, constrained_dofs, correction_sizes, direct_fallback_option, elastic_moduli,
                            factor_operator, load_vector, refine, refuse_factor, refuse_mechanical_text, similar_elements,
                            solid_components, support_reach)
from ._elimination import Elimination, of_components
from ._heat_balance import balance_decision
from ._public import ResultSurface, refuse_text
from ._tetra_materials import region_property
from ._thermal3d import (conductivity_regions, cross_region_rates, fully_prescribed_tag, prescribed_nodes,
                         reference_temperatures, regional_references, weighted_region_means)
from .core.checks import finite_scalar, positive_integer, readonly_copy, real_array
from .core.dissection import cross_section
from .core.solve import scipy_solve_dirichlet
from .elasticity3d import Elasticity3DResult
from .mesh import region_values
from .mesh3d import MeshCheckError

__all__ = ["HexMesh3D", "QuadraticHexMesh3D", "HexDistortionWarning", "HexSteadyHeat3DResult",
           "HexElasticity3DResult", "HexStructuralModes3DResult", "box_hex_mesh", "extrude_quads",
           "solve_steady_heat_hex_3d", "solve_elasticity_hex_3d", "solve_thermoelasticity_hex_3d",
           "solve_structural_modes_hex_3d", "displacement_gradients_hex_3d",
           "estimate_large_deflection_hex_3d"]

_RESIDUAL_TOLERANCE = 1e-10
#: above this ``bending_distortion`` a first-order elastic cell can lose more than about a tenth of its bending
_DISTORTION_LIMIT = 0.2
#: The layers of nodes and the couplings in a section of the mesh (``core.dissection.cross_section``) from which the dense fronts
#: of the elastic matrix pay: a plate two 27-node cells thick took 1.2 times as long as with SuperLU
FRONT_LAYERS, FRONT_COUPLINGS = 6, 36_000
#: The most numbers the fronts of 27-node cells may hold (8 bytes each; the solve's peak was up to 3.6 times that) for the
#: matrix to be factored before conjugate gradients are tried
FRONT_ENTRIES = 100_000_000


class HexDistortionWarning(UserWarning):
    """First-order elastic hexahedra are distorted enough to be much too stiff in bending."""


def _canonical_quads(faces):
    """Each (a, b, c, d) turned to start at its smallest node, winding kept."""
    first = np.argmin(faces, axis=1)
    return np.take_along_axis(faces, (first[:, None] + np.arange(4)) % 4, axis=1)


def _single_faces(hexes):
    """Outward faces (F, 4) of exactly one cell, ordered by their sorted nodes, and the largest number of cells at a face."""
    faces = hexes[:, _cells.FACES].reshape(-1, 4)
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    return faces[first[count == 1]], int(count.max(initial=0))


def _index_array(value, width, name):
    array = np.asarray(value)
    if array.ndim != 2 or array.shape[1] != width or (array.size and array.dtype.kind not in "iu"):
        raise ValueError(f"{name} must be an integer (n, {width}) array, got shape {array.shape} of {array.dtype}")
    return array.astype(np.int64, copy=True)


class HexMesh3D:
    """Conforming 8-node hexahedra: nodes (N, 3) in metres, hexes (H, 8), optional regions and named faces.

    A cell lists its bottom face 0-1-2-3, counter-clockwise seen from above, then 4-5-6-7 above those: the order of
    VTK and Gmsh. A cell listed as its mirror image is turned (its two faces swapped). A cell whose Jacobian
    determinant is not positive at its eight corners and 3 x 3 x 3 Gauss points is refused; that is a sample, not a
    proof for every point of the cell. Faces need not be plane: neighbours share the same bilinear face.

    tagged_faces: {name: (F, 4)} exterior faces, wound outward, each exterior face named exactly once.
    boundary: {name: node ids}; derived from the faces when they are given and it is not.
    regions, region_names: a region id per cell and the names they index.
    interfaces: {(a, b): (F, 4)}, stored and not verified.
    """

    def __init__(self, nodes, hexes, boundary=None, regions=None, region_names=None, tagged_faces=None,
                 interfaces=None):
        self.nodes = np.array(nodes, dtype=float)
        if self.nodes.ndim != 2 or self.nodes.shape[1] != 3 or not np.all(np.isfinite(self.nodes)):
            raise ValueError(f"nodes must be a finite (N, 3) array, got shape {self.nodes.shape}")
        self.hexes = _index_array(hexes, 8, "hexes")
        if not len(self.hexes):
            raise ValueError("a hexahedral mesh needs at least one cell")
        if self.hexes.min() < 0 or self.hexes.max() >= self.num_nodes:
            raise ValueError(f"hexes reference node indices outside [0, {self.num_nodes})")
        self.tagged_faces = {str(k): _index_array(v, 4, f"tagged_faces[{k!r}]") if len(v) else np.zeros((0, 4), int)
                             for k, v in (tagged_faces or {}).items()}
        if boundary is None:
            boundary = {k: np.unique(v) for k, v in self.tagged_faces.items()}
        self.boundary = {str(k): np.asarray(v, dtype=int) for k, v in boundary.items()}
        self.interfaces = {tuple(k): _index_array(v, 4, f"interfaces[{k!r}]") for k, v in (interfaces or {}).items()}
        self.regions = None if regions is None else np.array(regions, dtype=int)
        self.region_names = None if region_names is None else list(region_names)
        self._check_regions()
        self._orient()

    @property
    def num_nodes(self):
        return len(self.nodes)

    @property
    def num_hexes(self):
        return len(self.hexes)

    def _check_regions(self):
        names = self.region_names
        if names is not None and (not all(isinstance(n, str) for n in names) or len(set(names)) != len(names)):
            raise ValueError("region_names must be unique strings")
        if self.regions is None:
            return
        if self.regions.shape != (self.num_hexes,):
            raise ValueError(f"regions must hold one id per hexahedron: got shape {self.regions.shape} for "
                             f"{self.num_hexes} hexahedra")
        negative = int(np.count_nonzero(self.regions < 0))
        if negative:
            raise ValueError(f"{negative} hexahedra carry a negative region id; name every volume or drop them "
                             "before building the mesh")
        if names is not None and self.regions.max() >= len(names):
            raise ValueError(f"region ids must lie in [0, {len(names)}) = range(len(region_names)); "
                             f"got {self.regions.max()}")

    def _orient(self):
        samples = np.vstack([_cells.CORNERS, _cells.gauss(3, 3)[0]])
        bad = 0
        for start in range(0, self.num_hexes, 1 << 14):
            part = self.hexes[start:start + (1 << 14)]
            determinant = np.linalg.det(_cells.jacobians(self.nodes[part], samples))
            mirrored = np.all(determinant < 0, axis=1)
            part[mirrored] = part[mirrored][:, [4, 5, 6, 7, 0, 1, 2, 3]]
            bad += int(np.count_nonzero(~(mirrored | np.all(determinant > 0, axis=1))))
        if bad:
            raise ValueError(f"{bad} of {self.num_hexes} hexahedra are folded or flat: their Jacobian determinant is "
                             "not positive at every corner and Gauss point (the corner order must be the bottom "
                             "face 0-1-2-3, then the top face 4-5-6-7 above it)")

    def volumes(self):
        """(H,) cell volumes in m^3, exact for the trilinear geometry."""
        points, weights = _cells.gauss(2, 3)
        return np.linalg.det(_cells.jacobians(self.nodes[self.hexes], points)) @ weights

    def by_region(self, values):
        """(H,) coefficients from a {region name: value} mapping or a sequence indexed by region id."""
        if self.regions is None:
            raise ValueError("this mesh carries no region information")
        if isinstance(values, Mapping):
            if self.region_names is None:
                raise ValueError("this mesh has no region names to look up")
            missing = set(self.region_names) - set(values)
            if missing:
                raise KeyError(f"no value given for region(s) {sorted(missing)}")
            values = [values[name] for name in self.region_names]
        return region_values(values, self.regions, self.region_names)

    def outward_boundary_faces(self):
        """(F, 4) outward-wound faces that belong to exactly one cell."""
        return _single_faces(self.hexes)[0]

    def validate(self):
        """Every violation of the face rules; empty when the mesh satisfies them or names no faces."""
        exterior, shared = _single_faces(self.hexes)
        problems = []
        if shared > 2:
            problems.append(f"a face belongs to {shared} hexahedra")
        if not self.tagged_faces:
            return problems
        for tag, faces in self.tagged_faces.items():
            if len(faces) and (faces.min() < 0 or faces.max() >= self.num_nodes):
                problems.append(f"tagged_faces[{tag!r}] references node indices outside [0, {self.num_nodes})")
        if problems:
            return problems
        tags = list(self.tagged_faces)
        given = np.concatenate([self.tagged_faces[t] for t in tags])
        owner = np.repeat(np.arange(len(tags)), [len(self.tagged_faces[t]) for t in tags])
        both = np.sort(np.concatenate([exterior, given]), axis=1)
        _, inverse = np.unique(both, axis=0, return_inverse=True)
        inverse = inverse.reshape(-1)
        position = np.full(int(inverse.max()) + 1, -1)
        position[inverse[:len(exterior)]] = np.arange(len(exterior))
        where = position[inverse[len(exterior):]]
        inside = where < 0
        if inside.any():
            problems.append(f"{int(inside.sum())} tagged faces are not exterior faces (interior or unknown), e.g. "
                            f"{given[inside][:3].tolist()}")
        hits = np.bincount(where[~inside], minlength=len(exterior))
        if np.any(hits == 0):
            problems.append(f"{int(np.count_nonzero(hits == 0))} exterior faces carry no tag, e.g. "
                            f"{exterior[hits == 0][:3].tolist()}")
        if np.any(hits > 1):
            face = np.flatnonzero(hits > 1)[0]
            names = sorted({tags[o] for o in owner[where == face]})
            problems.append(f"{int(np.count_nonzero(hits > 1))} exterior faces are tagged more than once, e.g. "
                            f"{exterior[face].tolist()} by {names}")
        listed, true = _canonical_quads(given[~inside]), _canonical_quads(exterior[where[~inside]])
        inward = np.all(listed == true[:, [0, 3, 2, 1]], axis=1)
        crossed = ~inward & ~np.all(listed == true, axis=1)
        if inward.any():
            problems.append(f"{int(inward.sum())} tagged faces are wound inward, e.g. "
                            f"{given[~inside][inward][:3].tolist()}")
        if crossed.any():
            problems.append(f"{int(crossed.sum())} tagged faces do not list their nodes around the face, e.g. "
                            f"{given[~inside][crossed][:3].tolist()}")
        if set(self.boundary) != set(tags):
            problems.append("boundary (node sets) and tagged_faces have different tags: "
                            f"{sorted(set(self.boundary) ^ set(tags))}")
        for tag in tags:
            if tag in self.boundary and not np.array_equal(np.unique(self.boundary[tag]),
                                                           np.unique(self.tagged_faces[tag])):
                problems.append(f"boundary[{tag!r}] is not the node set of tagged_faces[{tag!r}]")
        return problems

    def check(self):
        """The mesh itself, or ``MeshCheckError`` listing every violation of ``validate``."""
        problems = self.validate()
        if problems:
            error = MeshCheckError(problems)
            error.args = ("hexahedral mesh contract violated:\n- " + "\n- ".join(problems),)
            raise error
        return self


class QuadraticHexMesh3D:
    """27-node cells on the trilinear geometry of a ``HexMesh3D``; build one with ``from_mesh``.

    ``nodes`` lists the vertices of ``linear_mesh``, then the midpoints of ``edges`` (sorted vertex pairs), one node
    per face and one per cell. ``hexes`` (H, 27) follows VTK's triquadratic order: corners, edges 01 12 23 30 45 56 67
    74 04 15 26 37, faces -x +x -y +y -z +z, centre. A tagged face (F, 9) lists its corners, its edges 01 12 23 30 and
    its centre, wound outward; ``boundary[name]`` holds every node of the name's faces.
    """

    @classmethod
    def from_mesh(cls, mesh):
        """Copy a HexMesh3D and add its edge, face and cell nodes."""
        return cls(mesh)

    def __init__(self, mesh):
        if not isinstance(mesh, HexMesh3D):
            raise TypeError("QuadraticHexMesh3D requires a galerkin.hexahedra.HexMesh3D")
        mesh.check()
        self.linear_mesh = linear = HexMesh3D(mesh.nodes, mesh.hexes, mesh.boundary, mesh.regions, mesh.region_names,
                                              mesh.tagged_faces, mesh.interfaces)
        n, cells = linear.num_nodes, linear.num_hexes
        pairs = np.sort(linear.hexes[:, _cells.EDGES].reshape(-1, 2), axis=1)
        self.edges, edge_of = np.unique(pairs, axis=0, return_inverse=True)
        quads = np.sort(linear.hexes[:, _cells.FACES].reshape(-1, 4), axis=1)
        self._faces, face_of = np.unique(quads, axis=0, return_inverse=True)
        first_face = n + len(self.edges)
        first_cell = first_face + len(self._faces)
        self.nodes = np.vstack([linear.nodes, linear.nodes[self.edges].mean(axis=1),
                                linear.nodes[self._faces].mean(axis=1), linear.nodes[linear.hexes].mean(axis=1)])
        self.hexes = np.column_stack([linear.hexes, n + edge_of.reshape(-1, 12), first_face + face_of.reshape(-1, 6),
                                      first_cell + np.arange(cells)])
        faces = {tag: readonly_copy(self.lift_faces(f)) for tag, f in linear.tagged_faces.items()}
        boundary = {tag: readonly_copy(np.unique(f)) for tag, f in faces.items()}
        if not faces:
            boundary = {tag: readonly_copy(ids) for tag, ids in linear.boundary.items()}
        for array in (self.nodes, self.hexes, self.edges, linear.nodes, linear.hexes):
            array.flags.writeable = False
        self.tagged_faces, self.boundary = MappingProxyType(faces), MappingProxyType(boundary)

    def lift_faces(self, faces):
        """(F, 9) nodes of faces of ``linear_mesh`` given as (F, 4) vertices around the face: the vertices, the edges
        01 12 23 30 and the centre."""
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 4)

        def rows(table, wanted):
            both = np.concatenate([table, np.sort(wanted, axis=1)])
            inverse = np.unique(both, axis=0, return_inverse=True)[1].reshape(-1)
            return inverse[len(table):]              # every wanted row is one of the sorted table's
        n = self.linear_mesh.num_nodes
        edges = rows(self.edges, faces[:, [[0, 1], [1, 2], [2, 3], [3, 0]]].reshape(-1, 2)).reshape(-1, 4)
        return np.column_stack([faces, n + edges, n + len(self.edges) + rows(self._faces, faces)])

    def outward_boundary_faces(self):
        """(F, 9) the exterior faces of ``linear_mesh.outward_boundary_faces()`` with their edge and face nodes."""
        return self.lift_faces(self.linear_mesh.outward_boundary_faces())

    @property
    def num_nodes(self):
        return len(self.nodes)

    @property
    def num_hexes(self):
        return len(self.hexes)


def _levels(value, name):
    levels = real_array(value, name)
    if levels.ndim != 1 or len(levels) < 2 or not np.all(np.diff(levels) > 0):
        raise ValueError(f"{name} must be a one-dimensional, strictly increasing array of at least two coordinates")
    return levels


def box_hex_mesh(x, y, z):
    """Box of cells between the increasing coordinates ``x``, ``y`` and ``z`` in metres, spaced as given.

    One region ``domain``; faces ``x0``, ``x1``, ``y0``, ``y1``, ``z0``, ``z1``.
    """
    x, y, z = _levels(x, "x"), _levels(y, "y"), _levels(z, "z")
    nx, ny = len(x) - 1, len(y) - 1
    X, Y = np.meshgrid(x, y, indexing="ij")
    i, j = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij"))
    at = lambda a, b: a * (ny + 1) + b
    quads = np.column_stack([at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)])
    a, b = np.arange(nx), np.arange(ny)
    sides = {"x0": np.column_stack([at(0, b), at(0, b + 1)]), "x1": np.column_stack([at(nx, b), at(nx, b + 1)]),
             "y0": np.column_stack([at(a, 0), at(a + 1, 0)]), "y1": np.column_stack([at(a, ny), at(a + 1, ny)])}
    return extrude_quads(np.column_stack([X.ravel(), Y.ravel()]), quads, z, sides=sides)


def extrude_quads(nodes, quads, z, *, cell_regions=None, region_names=None, sides=None, bottom="z0", top="z1",
                  void="void"):
    """Extrude a plane quadrilateral mesh through the levels ``z``, one layer of cells between two levels.

    nodes (N, 2) in metres and quads (Q, 4), listed around each quadrilateral in either sense. ``cell_regions`` is an
    integer (Q, L) array: the region of each quadrilateral in each of the L layers, or -1 to leave that cell out;
    ``region_names`` names the ids. Without them everything is the region ``domain``. ``sides`` maps names to (E, 2)
    node pairs and must cover every outer edge exactly once; without it the sides are one face set ``side``. The
    first and last level's faces are named ``bottom`` and ``top``, faces against a left-out cell ``void``.
    Quadrilaterals are not generated here.
    """
    z = _levels(z, "z")
    nodes = real_array(nodes, "nodes")
    if nodes.ndim != 2 or nodes.shape[1] != 2:
        raise ValueError(f"nodes must be an (N, 2) array, got shape {nodes.shape}")
    quads = _index_array(quads, 4, "quads")
    if not len(quads) or quads.min() < 0 or quads.max() >= len(nodes):
        raise ValueError(f"quads must hold at least one row of node indices in [0, {len(nodes)})")
    p = nodes[quads]
    turn = np.stack([np.linalg.det(np.stack([p[:, (k + 1) % 4] - p[:, k], p[:, (k + 3) % 4] - p[:, k]], axis=1))
                     for k in range(4)], axis=1)
    clockwise = np.all(turn < 0, axis=1)
    bad = int(np.count_nonzero(~(clockwise | np.all(turn > 0, axis=1))))
    if bad:
        raise ValueError(f"{bad} quadrilaterals are not strictly convex")
    quads[clockwise] = quads[clockwise][:, ::-1]
    layers = len(z) - 1
    if (cell_regions is None) != (region_names is None):
        raise ValueError("give cell_regions and region_names together")
    if cell_regions is None:
        cell_regions, region_names = np.zeros((len(quads), layers), dtype=int), ["domain"]
    cell_regions = np.asarray(cell_regions)
    if cell_regions.shape != (len(quads), layers) or cell_regions.dtype.kind not in "iu" or cell_regions.min() < -1:
        raise ValueError(f"cell_regions must be an integer array of shape ({len(quads)}, {layers}) with ids >= -1")
    if not np.any(cell_regions >= 0):
        raise ValueError("cell_regions leaves no cell")

    edges = quads[:, [[0, 1], [1, 2], [2, 3], [3, 0]]].reshape(-1, 2)
    _, first, count = np.unique(np.sort(edges, axis=1), axis=0, return_index=True, return_counts=True)
    outer = {tuple(sorted(e)) for e in edges[first[count == 1]].tolist()}
    names = {}
    if sides is None:
        names, sides = dict.fromkeys(outer, "side"), {"side": None}
    else:
        for name, given in sides.items():
            for edge in _index_array(given, 2, f"sides[{name!r}]").tolist():
                key = tuple(sorted(edge))
                if key not in outer or key in names:
                    raise ValueError(f"sides[{name!r}]: {edge} is " + ("named twice" if key in names
                                                                       else "not an outer edge of the quadrilaterals"))
                names[key] = name
        if len(names) != len(outer):
            raise ValueError(f"{len(outer) - len(names)} outer edges carry no side name")
    labels = [*sides, bottom, top, void]
    if not all(isinstance(n, str) for n in labels) or len(set(labels)) != len(labels):
        raise ValueError(f"sides, bottom, top and void need different names, got {labels}")

    n = len(nodes)
    points = np.column_stack([np.tile(nodes, (len(z), 1)), np.repeat(z, n)])
    layer, quad = np.nonzero(cell_regions.T >= 0)
    hexes = np.column_stack([quads[quad] + (layer * n)[:, None], quads[quad] + ((layer + 1) * n)[:, None]])
    exterior = _single_faces(hexes)[0]
    level, base = np.divmod(exterior, n)
    label = np.empty(len(exterior), dtype=object)
    for f in range(len(exterior)):
        if np.all(level[f] == level[f, 0]):
            label[f] = bottom if level[f, 0] == 0 else top if level[f, 0] == layers else void
        else:
            label[f] = names.get(tuple(sorted(set(base[f].tolist()))), void)
        # a horizontal face on the first or last level is the stack's own; every other one looks into a gap
    tagged = {name: exterior[label == name] for name in labels if np.any(label == name)}
    used, renumbered = np.unique(hexes, return_inverse=True)
    new = np.full(len(points), -1)
    new[used] = np.arange(len(used))
    return HexMesh3D(points[used], renumbered.reshape(hexes.shape), regions=cell_regions[quad, layer],
                     region_names=region_names, tagged_faces={k: new[v] for k, v in tagged.items()}).check()


def _solver_mesh(mesh, caller):
    """``(linear mesh, element order, view)``; the view is what the shared tetrahedral helpers read of a mesh."""
    if isinstance(mesh, QuadraticHexMesh3D):
        linear, order = mesh.linear_mesh, 2
    elif isinstance(mesh, HexMesh3D):
        linear, order = mesh.check(), 1
    else:
        raise TypeError(f"{caller} takes a galerkin.hexahedra.HexMesh3D or QuadraticHexMesh3D")
    volumes = linear.volumes()
    if np.any(volumes < np.finfo(float).tiny):
        raise ValueError("a hexahedron volume is below the smallest normal floating-point number; the mesh is too "
                         "small to solve in metres")
    if len(np.unique(mesh.hexes)) != mesh.num_nodes:
        raise ValueError("every node must belong to a hexahedron")
    view = SimpleNamespace(nodes=mesh.nodes, tets=mesh.hexes, num_nodes=mesh.num_nodes, num_tets=mesh.num_hexes,
                           regions=linear.regions, region_names=linear.region_names, by_region=linear.by_region)
    return linear, order, view


def _tag_faces(mesh, tag, label):
    if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
        raise ValueError(f"{label} needs a nonempty exterior face tag, got {tag!r}")
    return mesh.tagged_faces[tag]


@dataclass(frozen=True, eq=False)
class HexSteadyHeat3DResult(ResultSurface):
    """temperature (N,) K, heat_flux (H, 3) W/m^2 as cell-volume means, and nodal heat rates (N,) W.

    The reaction is positive into the domain and zero at free nodes. ``relative_conservation_residual`` is the sum of
    generated plus reaction minus both outward rates over the sum of their magnitudes.
    """
    temperature: np.ndarray
    heat_flux: np.ndarray
    generated_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    outward_prescribed_heat_rate: np.ndarray
    outward_convective_heat_rate: np.ndarray
    relative_conservation_residual: float
    prescribed_node_ids: np.ndarray
    temperature_bounds: dict | None = None

    BASIS = "3d"
    UNITS = MappingProxyType({"temperature": "K", "heat_flux": "W/m^2", "generated_heat_rate": "W",
                              "reaction_heat_rate": "W", "residual_heat_rate": "W",
                              "outward_prescribed_heat_rate": "W", "outward_convective_heat_rate": "W",
                              "relative_conservation_residual": "1"})


def solve_steady_heat_hex_3d(mesh, *, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                             inward_heat_flux=None, convection=None):
    """Solve -div(k grad T) = Q on hexahedra; ``HexMesh3D`` gives 8-node cells, ``QuadraticHexMesh3D`` 27-node cells.

    thermal_conductivity: k > 0 in W/(m K), or {region name: k} over every region.
    prescribed_temperature: {node: K} at exterior nodes; ``mesh.boundary[name]`` lists the nodes of a named face,
        edge, face and cell nodes included on a quadratic mesh.
    heat_source_density: Q in W/m^3, or {region name: Q}; None is no source.
    inward_heat_flux: {face name: W/m^2}, positive into the mesh.
    convection: {face name: (h W/(m^2 K), ambient K)}, h >= 0. Unnamed faces are insulated.

    Every connected component needs a prescribed node or positive convection. NumPy numbers only. Raises ValueError
    on invalid input or when the residual (1e-10) or the heat balance (1e-10) of the solve is not met.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    linear, order, view = _solver_mesh(mesh, "solve_steady_heat_hex_3d")
    k = region_property(view, thermal_conductivity, "thermal_conductivity", positive=True)
    source = region_property(view, 0.0 if heat_source_density is None else heat_source_density,
                             "heat_source_density", positive=False)
    n, cells = mesh.num_nodes, mesh.hexes
    outside = mesh.outward_boundary_faces()
    prescribed = prescribed_nodes(view, outside, prescribed_temperature)
    fixed = np.array(sorted(prescribed), dtype=int)
    is_fixed = np.zeros(n, dtype=bool)
    is_fixed[fixed] = True

    samples = []
    for kind, data in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        if data is not None and not isinstance(data, Mapping):
            raise ValueError(f"{kind} must map exterior face tags to boundary values")
        for tag, value in (data or {}).items():
            label = f"{kind} on {tag!r}"
            faces = _tag_faces(mesh, tag, label)
            if np.all(is_fixed[faces]):
                raise ValueError(fully_prescribed_tag(label))
            if kind == "inward_heat_flux":
                value = finite_scalar(value, label), None
            else:
                try:
                    h, ambient = value
                except (TypeError, ValueError) as exc:
                    raise ValueError(f"{label} must be a (h, ambient_temperature) pair") from exc
                value = finite_scalar(h, f"{label} coefficient"), finite_scalar(ambient, f"{label} ambient temperature")
                if value[0] < 0:
                    raise ValueError(f"{label} coefficient must be >= 0")
            samples.append((faces, *value))

    # Solve for the rise above a reference temperature: conduction annihilates constants. One reference per connected
    # component, refined to one per region of equal conductivity: in a good conductor beside an insulator the variation is
    # far smaller than the temperature, and is lost in a rise that carries the temperature.
    _, labels = solid_components(view)
    kinds = [("inward_heat_flux" if ambient is None else "convection", faces, None, (value, ambient))
             for faces, value, ambient in samples]
    reference, anchored = reference_temperatures(int(labels.max()) + 1, labels, prescribed, kinds)
    if not anchored.all():
        raise ValueError("each connected component of the mesh needs a prescribed node or positive convection; "
                         f"components {np.flatnonzero(~anchored).tolist()} have neither")
    split = conductivity_regions(n, cells, _cells.neighbours(cells, order), k)
    refined = regional_references(split, labels, reference, prescribed, kinds)
    if refined is not None:
        labels, reference = refined[:2]

    rule = _cells.Rule(order)
    corners = linear.nodes[linear.hexes]
    conduction = _cells.assemble(cells, corners, n, 1, lambda part, x: _cells.conduction_blocks(rule, x, k[part]))
    generated = np.zeros(n)
    for part in _cells.chunks(len(cells), cells.shape[1], 1):
        weights = rule.geometry(corners[part])[1]
        np.add.at(generated, cells[part], source[part, None] * (weights @ rule.value))
    outward, robin, exchanges = np.zeros(n), sparse.csr_matrix((n, n)), []
    for faces, value, ambient in samples:
        basis, _, _, area = _cells.face_samples(mesh.nodes, faces)
        if ambient is None:
            np.add.at(outward, faces, -value * (area @ basis))
        else:
            local = value * np.einsum("fq,qa,qb->fab", area, basis, basis, optimize=True)
            robin = robin + _cells.assembled_blocks(faces, local, 1, n)
            exchanges.append((faces, local, ambient))
    stiffness = conduction + robin
    if not (np.all(np.isfinite(stiffness.data)) and np.all(np.isfinite(generated - outward))):
        raise ValueError("assembled heat system exceeds floating-point range")
    row = np.asarray(abs(conduction).sum(axis=1)).ravel() + np.asarray(abs(robin).sum(axis=1)).ravel()
    last = {}

    def attempt(offset):
        """The checked solve for the rise above the nodal references ``offset``; ``last`` keeps the temperature and the
        heat rate of a solve that the checks refuse."""
        last.clear()
        cross, cross_scale = cross_region_rates(conduction, offset)
        ambient_load = np.zeros(n)
        for faces, local, ambient in exchanges:
            np.add.at(ambient_load, faces, np.einsum("fab,fb->fa", local, ambient - offset[faces]))
        rhs = generated - outward + ambient_load - cross
        values = {node: prescribed[node] - offset[node] for node in fixed}

        def finish(rise):
            temperature = rise + offset
            temperature[fixed] = [prescribed[node] for node in fixed]
            residual = stiffness @ rise - rhs
            if not np.all(np.isfinite(residual)):
                raise ValueError("nonfinite heat solution or residual")
            scale = abs(stiffness) @ np.abs(rise) + np.abs(rhs) + cross_scale
            reaction = np.where(is_fixed, residual, 0.0)
            convective = robin @ rise - ambient_load
            rates = generated, reaction, -outward, -convective
            total = max(sum(float(np.abs(r).sum()) for r in rates), np.finfo(float).tiny)
            last.update(temperature=temperature, total=total)
            largest = max(float(np.max(scale)), np.finfo(float).tiny)
            if np.max(np.abs(residual[~is_fixed]), initial=0) > _RESIDUAL_TOLERANCE * largest:
                raise ValueError("heat solve failed the normalized free residual tolerance")
            imbalance = sum(float(r.sum()) for r in rates)
            error = abs(imbalance) / total
            if balance_decision(error, total, imbalance, float(scale.sum())) is None:
                raise ValueError("heat solve failed the normalized heat balance tolerance")
            return temperature, rise, offset, residual, reaction, convective, error

        if n - len(fixed) > _spd_solve.ITERATIVE_ABOVE:
            rise = _spd_solve.iterate_dirichlet(stiffness, rhs, values, correction_limit=CORRECTION_LIMIT)
            if rise is not None:
                try:
                    return finish(rise)
                except ValueError:
                    last.clear()                         # the direct solve decides
        return finish(scipy_solve_dirichlet(stiffness, rhs, values, spd=True))

    # A region without a prescribed node has a guessed reference. When the rounding of the rise above it could reach 1e-12
    # of the heat rate, or the solve is refused, the solve is made once more from the first one's regional means.
    regions, region = split
    own = np.zeros(regions, dtype=bool)
    own[region[fixed]] = True
    offset, refusal, fields = reference[labels], None, None
    try:
        fields = attempt(offset)
    except ValueError as error:
        if "temperature" not in last:
            raise
        refusal = error
    rounding = np.finfo(float).eps * float(row @ np.abs(last["temperature"] - offset))
    if not own.all() and (refusal is not None or rounding > 1e-12 * last["total"]):
        means = weighted_region_means(region, last["temperature"], row, regions)
        fields = attempt(np.where(own[region], offset, means[region]))
    elif refusal is not None:
        raise refusal
    temperature, rise, offset, residual, reaction, convective, error = fields

    flux = np.empty((len(cells), 3))
    for part in _cells.chunks(len(cells), cells.shape[1], 1):
        gradients, weights, _ = rule.geometry(corners[part])
        high, low = offset[cells[part]], rise[cells[part]]      # differences of the references are exact, then small
        local = (high - high[:, :1]) + (low - low[:, :1])
        slope = np.einsum("eq,eqac,ea->ec", weights, gradients, local, optimize=True)
        flux[part] = -k[part, None] * slope / weights.sum(axis=1)[:, None]
    return HexSteadyHeat3DResult(temperature=temperature, heat_flux=flux, generated_heat_rate=generated,
                                 reaction_heat_rate=reaction, residual_heat_rate=residual,
                                 outward_prescribed_heat_rate=outward, outward_convective_heat_rate=convective,
                                 relative_conservation_residual=error, prescribed_node_ids=fixed)


@dataclass(frozen=True, eq=False)
class HexElasticity3DResult(ResultSurface):
    """displacement (N, 3) m, strain and stress (H, 3, 3) as cell-volume means, corner_stress (H, 8, 3, 3), nodal forces
    (N, 3) N.

    Strain and stress are those the element works with, its internal modes or projected dilatation included; stress
    is in Pa, tension positive. ``corner_stress`` is the stress at the eight corners of each cell (``mesh.hexes[:, :8]``), the
    trilinear field nearest to the element's Gauss points: read it where a body bends, since the mean of a cell leaves out the
    bending inside it. It is each cell's own, not averaged between cells. The residual is internal minus applied force; the reaction is the force of the
    supports on the body, zero on free components.
    """
    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    corner_stress: np.ndarray
    _rounding: tuple | None = field(default=None, repr=False, kw_only=True)

    relative_rounding_estimate = Elasticity3DResult.relative_rounding_estimate
    relative_strain_rounding_estimate = Elasticity3DResult.relative_strain_rounding_estimate

    BASIS = "3d"
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa", "corner_stress": "Pa", "applied_force": "N",
                              "reaction_force": "N", "residual_force": "N"})


def _face_parts(linear):
    """The number of groups of cells joined through common faces, and the group of each cell."""
    faces = np.sort(linear.hexes[:, _cells.FACES].reshape(-1, 4), axis=1)
    _, face = np.unique(faces, axis=0, return_inverse=True)
    order = np.argsort(face.reshape(-1), kind="stable")
    same = face.reshape(-1)[order][1:] == face.reshape(-1)[order][:-1]
    owner = order // 6
    graph = sparse.coo_matrix((np.ones(int(same.sum()), dtype=bool), (owner[:-1][same], owner[1:][same])),
                              shape=(linear.num_hexes,) * 2)
    return connected_components(graph, directed=False)


_MOTIONS = ("translation along x", "translation along y", "translation along z",
            "rotation about an axis along x", "rotation about an axis along y", "rotation about an axis along z")


def _refuse_free_motion(view, held):
    """Refuse supports that leave a connected component a rigid motion, naming the free directions."""
    count, labels = solid_components(view)
    nodes, axes = np.divmod(np.fromiter(held, dtype=int, count=len(held)), 3)
    for part in range(count):
        points = view.nodes[labels == part]
        centre, size = points.mean(axis=0), float(np.max(np.ptp(points, axis=0)))
        mine = labels[nodes] == part
        arm, unit = (view.nodes[nodes[mine]] - centre) / size, np.eye(3)[axes[mine]]
        rows = np.vstack([np.column_stack([unit, np.cross(arm, unit)]), np.zeros((6, 6))])
        _, values, vectors = np.linalg.svd(rows, full_matrices=False)
        free = vectors[values <= 1e-9 * max(values[0], 1.0)]
        if not len(free):
            continue
        # A translation is free if it lies in the free space; a rotation if some free motion turns about that axis.
        turning = np.linalg.svd(free[:, 3:])
        turns = turning[2][:int(np.sum(turning[1] > 1e-6))]
        names = [name for k, name in enumerate(_MOTIONS)
                 if np.linalg.norm(free[:, k] if k < 3 else turns[:, k - 3]) > 1 - 1e-6]
        named = "; ".join(names) if len(names) == len(free) else (
            f"{len(free)} independent motions" + (f", among them {'; '.join(names)}" if names else " oblique to the axes"))
        raise ValueError(f"component {part} has unconstrained rigid-body modes: {named}. Prescribe displacement "
                         "components that stop them")


def _held_dofs(view, linear, prescribed_displacement):
    """{degree of freedom: m} of supports that hold every connected component and every part of it."""
    held = constrained_dofs(view, prescribed_displacement, allow_rigid_modes=True)
    _refuse_free_motion(view, held)
    components = check_constraints(view, held, None)
    parts, part_of = _face_parts(linear)
    if parts != components:
        check_parts_held(view, held, None, solid_components(view)[1], part_of)
    return held


def _warn_distortion(corners, depth):
    """The ``HexDistortionWarning`` of first-order cells, at the caller of the public solver ``depth`` calls up."""
    distortion = _cells.bending_distortion(corners)
    over = int(np.count_nonzero(distortion > _DISTORTION_LIMIT))
    if over:
        warnings.warn(f"{over} of {len(corners)} first-order hexahedra are distorted (bending distortion up to "
                      f"{distortion.max():.2g}, limit {_DISTORTION_LIMIT}) and can be much too stiff in bending; "
                      "use QuadraticHexMesh3D.from_mesh(mesh)", HexDistortionWarning, stacklevel=depth + 2)


def solve_elasticity_hex_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density=None,
                            traction=None, direct_fallback=True):
    """Solve small-strain isotropic elasticity on hexahedra in metres; the mesh sets the element.

    ``HexMesh3D``: 8-node cells with twelve internal modes, made for bending with one straight-sided cell through the
    thickness. **They lose that on tapered cells**: a 6 x 0.2 x 0.1 cantilever of six cells whose sides lean 45 degrees
    in alternation deflects 3 % to 5 % of the exact value, against 98 % with straight cells. A ``HexDistortionWarning``
    is issued when a cell's bending distortion exceeds 0.2 (a loss of about a tenth of the deflection and more); the
    result is not changed. ``QuadraticHexMesh3D``: 27-node cells with the dilatation projected on {1, x, y, z}, which
    give 98 % on that cantilever. Both take Poisson ratios close to 0.5.

    youngs_modulus > 0 in Pa and poisson_ratio in (-1, 0.5): scalars, or {region name: value} over every region.
    prescribed_displacement: {(node, component): m}, components 0, 1, 2; ``mesh.boundary[name]`` lists a face's nodes.
        The supports must hold all six rigid motions of every connected component.
    body_force_density: constant Cartesian vector in N/m^3.
    traction: {face name: vector in Pa, or field(points (Q, 3), outward_normals (Q, 3)) -> (Q, 3) in Pa}. The field is
        called once per name with the 4 x 4 Gauss points of its faces.

    NumPy numbers only. Up to 10,000 free unknowns, and for a body that reaches further from its supports than 3.5
    times its thickness, the system is factored; otherwise it is solved by conjugate gradients accepted by a correction,
    with that factorization as the fallback, as in ``solve_elasticity_3d``. direct_fallback=False changes only a system
    above 10,000: the iteration alone solves it, whatever the reach, and one it does not accept is refused (ValueError).
    """
    return _equilibrium(mesh, "solve_elasticity_hex_3d", youngs_modulus, poisson_ratio, prescribed_displacement,
                        body_force_density, traction, None, direct_fallback)


def solve_thermoelasticity_hex_3d(mesh, *, temperature, stress_free_temperature, linear_expansion_coefficient,
                                  youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density=None,
                                  traction=None, direct_fallback=True):
    """Solve linear elasticity with isotropic free expansion alpha (T - T_ref) on hexahedra; the mesh sets the element.

    temperature: (N,) K at the nodes of ``mesh``, such as ``solve_steady_heat_hex_3d(mesh, ...).temperature``. A
        ``QuadraticHexMesh3D`` also takes the temperatures of its vertices alone, interpolated linearly along the cell.
    stress_free_temperature: K, one number. Temperatures are finite and nonnegative.
    linear_expansion_coefficient: 1/K, of either sign: a scalar, or {region name: value} over every region.

    The other arguments, the solve and the result are those of ``solve_elasticity_hex_3d``; strain is the total strain
    and stress that of total minus free strain, both cell means. ``applied_force`` holds the mechanical loads only.

    The temperature varies inside a cell. Under a temperature linear in the coordinates a free body has no stress, and
    27-node cells give that on any mesh, 8-node cells only when they are parallelepipeds: with their nodes moved at
    random by 20 % of the spacing they leave a false stress of 0.05 to 0.07 E alpha dT at points inside the cells at a
    Poisson ratio of 0.3 (dT the temperature difference over the body). Use ``QuadraticHexMesh3D`` for warped meshes and
    for Poisson ratios close to 0.5. 8-node cells also issue the ``HexDistortionWarning`` of the elastic solve.
    """
    for name, value in (("temperature", temperature), ("stress_free_temperature", stress_free_temperature),
                        ("linear_expansion_coefficient", linear_expansion_coefficient)):
        refuse_text(name, value)

    def expansion(mesh, linear, view):
        nodal, quadratic = real_array(temperature, "temperature"), isinstance(mesh, QuadraticHexMesh3D)
        shapes = [(linear.num_nodes,), (mesh.num_nodes,)] if quadratic else [(mesh.num_nodes,)]
        if nodal.shape not in shapes:
            raise ValueError(f"temperature must have shape {' or '.join(map(str, shapes))} in mesh node order, "
                             f"got {nodal.shape}")
        reference = finite_scalar(stress_free_temperature, "stress_free_temperature")
        if np.any(nodal < 0) or reference < 0:
            raise ValueError("temperature and stress_free_temperature must be nonnegative in K")
        alpha = region_property(view, linear_expansion_coefficient, "linear_expansion_coefficient", positive=False)
        rise = nodal - reference
        if nodal.shape != (mesh.num_nodes,):
            local = rise[linear.hexes] @ _cells.lagrange(_cells.LATTICE.astype(float), _cells.CORNERS, 1)[0].T
        else:
            local = rise[mesh.hexes]
        return alpha[:, None] * local

    return _equilibrium(mesh, "solve_thermoelasticity_hex_3d", youngs_modulus, poisson_ratio, prescribed_displacement,
                        body_force_density, traction, expansion, direct_fallback)


def displacement_gradients_hex_3d(mesh, *, displacement):
    """``(gradients (H, Q, 3, 3), volumes (H, Q) m^3)``: d u_j / d x_i of a nodal displacement (N, 3) m at the Gauss points of the
    cells, 8 of a ``HexMesh3D`` and 27 of a ``QuadraticHexMesh3D``, and the volume that each stands for."""
    refuse_text("displacement", displacement)
    linear, order, _view = _solver_mesh(mesh, "displacement_gradients_hex_3d")
    u = real_array(displacement, "displacement")
    if u.shape != (mesh.num_nodes, 3):
        raise ValueError(f"displacement must have shape ({mesh.num_nodes}, 3) in mesh node order, got {u.shape}")
    rule, corners, cells = _cells.Rule(order), linear.nodes[linear.hexes], mesh.hexes
    out, volumes = np.empty((len(cells), len(rule.points), 3, 3)), np.empty((len(cells), len(rule.points)))
    for part in _cells.chunks(len(cells), cells.shape[1], 3):
        gradients, volumes[part], _ = rule.geometry(corners[part])
        local = u[cells[part]]
        out[part] = np.einsum("eqai,eaj->eqij", gradients, local - local[:, :1], optimize=True)
    return out, volumes


def _solver(operator, mesh, free, supports, order, fallback):
    """What solves the stiffness of the ``free`` degrees of freedom. The dense fronts of ``_elimination`` factor it where the
    mesh is thick enough for them, SuperLU elsewhere and when they refuse it. Above ``ITERATIVE_ABOVE`` unknowns, on a body that
    does not reach far from its supports, conjugate gradients come first, with the factor as the fallback; not on 27-node cells
    whose fronts hold at most FRONT_ENTRIES numbers, which are factored in less time than the iteration takes. Without
    ``fallback`` nothing of that size is factored: the iteration alone solves it, whatever the reach."""
    nodes = mesh.nodes
    if len(free) > _spd_solve.ITERATIVE_ABOVE and not fallback:
        return _spd_solve.RepeatedSolve(operator, lambda: refuse_factor(len(free)), correction_limit=CORRECTION_LIMIT, stop_early=False)
    direct = len(free) <= _spd_solve.ITERATIVE_ABOVE or support_reach(nodes, supports) > REACH_LIMIT

    def superlu():
        return factor_operator(operator)
    layers, couplings = cross_section(operator, nodes[free // 3])
    if layers < FRONT_LAYERS or couplings < FRONT_COUPLINGS:
        return superlu() if direct else _spd_solve.RepeatedSolve(operator, superlu, correction_limit=CORRECTION_LIMIT)

    def fronts():
        return of_components(nodes, free, 0, definite=True)(None, _symmetric_pattern(operator))

    def factor():
        lu = fronts()
        return superlu() if lu is None else lu
    if direct:
        return factor()
    if order == 2 and _front_entries(mesh, free) <= FRONT_ENTRIES:
        lu = fronts()
        if lu is not None:
            return lu
        factor = superlu
    return _spd_solve.RepeatedSolve(operator, factor, correction_limit=CORRECTION_LIMIT)


def _front_entries(mesh, free):
    """The numbers the fronts of the ``free`` degrees of freedom will hold, counted on the graph of the nodes, which has a ninth
    of the entries: a mesh too large for them is then solved without the memory of its fronts. Too many by the held components of
    nodes that are free in others."""
    kept = np.unique(free // 3)
    cells, corners = mesh.hexes.shape
    touch = sparse.csr_matrix((np.ones(mesh.hexes.size, dtype=np.int32), mesh.hexes.ravel(),
                               np.arange(0, mesh.hexes.size + 1, corners)), shape=(cells, mesh.num_nodes))[:, kept]
    graph = (touch.T @ touch).tocsc()
    graph.sum_duplicates()
    return 9 * (Elimination(mesh.nodes[kept], 0, definite=True).entries(graph) or np.inf)


def _symmetric_pattern(matrix):
    """The CSC ``matrix``, with a stored zero where only the transposed entry is stored: on a regular grid rounding leaves
    some entries exactly zero on one side of the diagonal, and assembly drops them."""
    if not matrix.has_canonical_format:
        matrix = matrix.copy()
        matrix.sum_duplicates()
    ones = sparse.csc_matrix((np.ones(matrix.nnz, dtype=np.int8), matrix.indices, matrix.indptr), shape=matrix.shape)
    missing = (ones.T.tocsc() - ones).tocoo()                         # the sum keeps only entries that are not zero
    lone = missing.data > 0
    if not np.any(lone):
        return matrix
    marked = sparse.csc_matrix((np.full(np.count_nonzero(lone), np.nan), (missing.row[lone], missing.col[lone])), shape=matrix.shape)
    whole = matrix + marked                                           # not zeros, which the sum would drop
    whole.sort_indices()
    whole.data[np.isnan(whole.data)] = 0.0
    return whole


def _equilibrium(mesh, caller, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density, traction,
                 expansion, direct_fallback):
    """The static solve; ``expansion(mesh, linear, view)`` gives the thermal strain at each cell's nodes (H, n)."""
    refuse_mechanical_text(youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density, traction)
    fallback = direct_fallback_option(direct_fallback)
    linear, order, view = _solver_mesh(mesh, caller)
    _, _, shear, lame = elastic_moduli(view, youngs_modulus, poisson_ratio)
    held = _held_dofs(view, linear, prescribed_displacement)
    n, cells, corners = mesh.num_nodes, mesh.hexes, linear.nodes[linear.hexes]
    if order == 1:
        _warn_distortion(corners, 2)
    strain = None if expansion is None else expansion(mesh, linear, view)

    rule = _cells.Rule(order)
    applied = np.zeros((n, 3))
    if body_force_density is not None:
        body = load_vector(body_force_density, "body_force_density")
        for part in _cells.chunks(len(cells), cells.shape[1], 3):
            shares = rule.geometry(corners[part])[1] @ rule.value
            np.add.at(applied, cells[part], shares[..., None] * body)
    if traction is not None and not isinstance(traction, Mapping):
        raise ValueError("traction must map exterior face tags to Cartesian vectors")
    for tag, value in (traction or {}).items():
        faces = _tag_faces(mesh, tag, "traction")
        basis, points, normals, area = _cells.face_samples(mesh.nodes, faces)
        if callable(value):
            field = np.asarray(value(points.reshape(-1, 3).copy(), normals.reshape(-1, 3).copy()))
            if field.dtype.kind not in "iuf" or field.shape != (area.size, 3) or not np.all(np.isfinite(field)):
                raise ValueError(f"a traction callback must return finite real values of shape ({area.size}, 3) in Pa")
            field = field.astype(float).reshape(points.shape)
        else:
            field = np.broadcast_to(load_vector(value, "traction"), points.shape)
        np.add.at(applied, faces, np.einsum("fq,qa,fqc->fac", area, basis, field, optimize=True))

    stiffness = _cells.assemble(cells, corners, n, 3, lambda part, x: _cells.ElasticCells(
        rule, x, shear[part], lame[part]).condensed())
    loads = applied
    if strain is not None:
        loads = applied.copy()
        for part in _cells.chunks(len(cells), cells.shape[1], 3):
            chunk = _cells.ElasticCells(rule, corners[part], shear[part], lame[part])
            np.add.at(loads, cells[part], chunk.thermal(strain[part]).load.reshape(-1, cells.shape[1], 3))
    supports = np.array(sorted(held), dtype=int)
    free = np.setdiff1d(np.arange(3 * n), supports)
    solution = np.zeros(3 * n)
    solution[supports] = [held[dof] for dof in supports]
    if len(free):
        rows = stiffness[free]
        operator, load = rows[:, free].tocsc(), loads.ravel()[free] - rows[:, supports] @ solution[supports]
        if not (np.all(np.isfinite(operator.data)) and np.all(np.isfinite(load))):
            raise ValueError("elastic stiffness or prescribed displacement load exceeds floating-point range")
        solver = _solver(operator, mesh, free, supports, order, fallback)
        solution[free] = solver.solve(load)

    def evaluate():
        """Cell means of total strain and stress, the stress at the corners, internal minus applied force of the element
        stresses."""
        total, stress, force = np.empty((len(cells), 3, 3)), np.empty((len(cells), 3, 3)), -applied
        corner = np.empty((len(cells), 8, 3, 3))
        for part in _cells.chunks(len(cells), cells.shape[1], 3):
            chunk = _cells.ElasticCells(rule, corners[part], shear[part], lame[part])
            share = chunk.weights / chunk.weights.sum(axis=1)[:, None]
            thermal = None if strain is None else chunk.thermal(strain[part])
            fields = chunk.strain_stress(solution.reshape(n, 3)[cells[part]], thermal)
            for mean, value in zip((total, stress), fields):
                mean[part] = np.einsum("eq,eqij->eij", share, value)
            corner[part] = np.einsum("aq,eqij->eaij", rule.to_corners, fields[1])
            np.add.at(force, cells[part], chunk.nodal_forces(fields[1]))
        return total, stress, corner, force

    def correction():
        step = solver.solve(state[-1].ravel()[free])
        change = np.zeros(3 * n)
        change[free] = step
        return step, correction_sizes(change.reshape(n, 3), solution.reshape(n, 3), np.max(np.abs(solution)),
                                      linear.hexes, similar, lambda part, values: _cells.corner_slopes(corners[part], values),
                                      strain)

    def apply(step):
        nonlocal state
        solution[free] -= step
        state = evaluate()

    state, sizes, refined = evaluate(), np.zeros(2), False
    if len(free):
        sizes = None
        if not isinstance(solver, _spd_solve.RepeatedSolve):
            similar = similar_elements(linear.volumes(), linear.regions, solid_components(view)[1][linear.hexes[:, 0]])
            step, sizes = correction()
            refined = not np.all(sizes <= ROUNDING_KEPT)
            if refined:
                sizes = refine(step, sizes, apply, correction)
    total, stress, corner, residual = state
    displacement = solution.reshape(n, 3)
    if not refined:
        residual = (stiffness @ solution).reshape(n, 3) - loads
    scale = float(np.max(abs(stiffness) @ np.abs(solution) + np.abs(loads.ravel()), initial=0))
    if not np.all(np.isfinite(residual)) or np.max(np.abs(residual.ravel()[free]), initial=0) > _RESIDUAL_TOLERANCE * scale:
        raise ValueError("elasticity solve failed the normalized free residual tolerance")
    reaction = np.zeros((n, 3))
    reaction.ravel()[supports] = residual.ravel()[supports]
    return HexElasticity3DResult(displacement=displacement, strain=total, stress=stress, applied_force=applied,
                                 reaction_force=reaction, residual_force=residual, corner_stress=corner,
                                 _rounding=None if sizes is None else accepted_rounding(sizes))


def estimate_large_deflection_hex_3d(mesh, *, displacement, youngs_modulus, poisson_ratio, prescribed_displacement,
                                      direct_fallback=True):
    """``large_deflection.estimate_large_deflection`` of a ``solve_elasticity_hex_3d`` solution, with the strains and the stiffness of its cells.

    mesh: the solver's ``HexMesh3D`` or ``QuadraticHexMesh3D``. displacement: the solution's, (N, 3) m. The other arguments are
    those of ``estimate_large_deflection``. Cut into linear tetrahedra the cells of a thin plate would bend much too stiffly, and
    the stretching beside that energy would look small.
    """
    for name, value in (("displacement", displacement), ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement)):
        refuse_text(name, value)
    linear, order, view = _solver_mesh(mesh, "estimate_large_deflection_hex_3d")
    u = np.asarray(displacement, dtype=float)
    if u.shape != (mesh.num_nodes, 3):
        raise ValueError("displacement must hold one row per node of the mesh")
    if any(float(value) for value in prescribed_displacement.values()):
        raise ValueError("prescribed_displacement must be zero: with a support that moves the deflection is not what changes")
    _, _, shear, lame = elastic_moduli(view, youngs_modulus, poisson_ratio)
    rule, cells, corners = _cells.Rule(order), mesh.hexes, linear.nodes[linear.hexes]
    parts = _cells.chunks(len(cells), cells.shape[1], 3)

    def cell(part):
        return _cells.ElasticCells(rule, corners[part], shear[part], lame[part])

    whole = cubic = extra = 0.0
    for part in parts:
        chunk = cell(part)
        strain, dropped = chunk.tensors(u[cells[part]]), chunk.quadratic_strain(u[cells[part]])
        dropped = dropped, chunk.dilatation(dropped)
        whole += float(chunk.work(strain, strain).sum())
        cubic += float(chunk.work(strain, dropped).sum())
        extra += float(chunk.work(dropped, dropped).sum())
    if not whole > 0:
        return large_deflection.LargeDeflection(1.0, False)
    cubic /= whole
    if 3*abs(cubic) < large_deflection.NEGLIGIBLE:
        faces = linear.nodes[linear.outward_boundary_faces()]
        surface = sum(np.linalg.norm(np.cross(faces[:, a] - faces[:, 0], faces[:, b] - faces[:, 0]), axis=1).sum()/2
                      for a, b in ((1, 2), (2, 3)))
        thickness = 2*linear.volumes().sum()/surface
        if 3*abs(cubic) + 2*(extra/whole + cubic**2) < large_deflection.NEGLIGIBLE or np.linalg.norm(u, axis=1).max() < large_deflection.LEAST_DEFLECTION*thickness:
            return large_deflection.LargeDeflection(1.0, False)
    if u.size > large_deflection.UNKNOWNS:
        return large_deflection.LargeDeflection(None, False)
    count = 3*mesh.num_nodes
    stiffness = _cells.assemble(cells, corners, mesh.num_nodes, 3, lambda part, _x: cell(part).condensed())
    load, inner = np.zeros((mesh.num_nodes, 3)), []
    for part in parts:                                           # the displacement that relaxes the dropped strain most
        chunk = cell(part)
        force, internal = chunk.initial(-chunk.quadratic_strain(u[cells[part]]))
        inner.append(internal)
        np.add.at(load, cells[part], force.reshape(-1, cells.shape[1], 3))
    supports = np.unique([3*int(node) + int(axis) for node, axis in prescribed_displacement])
    free = np.setdiff1d(np.arange(count), supports)
    motion = np.zeros(count)
    try:
        if len(free):
            operator = stiffness[free][:, free].tocsc()
            motion[free] = _solver(operator, mesh, free, supports, order, direct_fallback).solve(load.ravel()[free])
    except ValueError:                                           # the iteration of a large mesh did not converge
        return large_deflection.LargeDeflection(None, True)
    if not np.isfinite(motion).all():
        return large_deflection.LargeDeflection(None, True)
    motion, quartic = motion.reshape(-1, 3), 0.0
    for part, internal in zip(parts, inner):
        chunk = cell(part)
        dropped, relaxed = chunk.quadratic_strain(u[cells[part]]), chunk.tensors(motion[cells[part]], internal)
        left = dropped + relaxed[0], chunk.dilatation(dropped) + relaxed[1]
        quartic += float(chunk.work(left, left).sum())
    return large_deflection.LargeDeflection(large_deflection.amplitude(cubic, quartic/whole + cubic**2), True)


@dataclass(frozen=True, eq=False)
class HexStructuralModes3DResult(ResultSurface):
    """Ascending frequencies (mode,) Hz, nodal modes (mode, node, xyz) of unit generalized mass and their residuals."""
    frequency: np.ndarray
    mass_normalized_displacement: np.ndarray
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "mass_normalized_displacement": "1/kg^(1/2)",
                              "relative_residual": "1"})


def solve_structural_modes_hex_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
                                  mode_count=1):
    """The lowest undamped natural frequencies of a supported solid on hexahedra: K u = (2 pi f)^2 M u.

    The stiffness is that of ``solve_elasticity_hex_3d``, the mass the consistent one of the nodal displacements (the
    internal modes of 8-node cells carry none). mass_density > 0 in kg/m^3 and the moduli are scalars or {region name:
    value}. prescribed_displacement: {(node, component): 0.0}; it must stop all six rigid motions of every connected
    component, and a refusal names the free ones. Signs of modes, and the basis of a repeated frequency, are arbitrary.

    On coarse meshes the frequency can lie on either side of the exact one: the projected dilatation of 27-node cells
    and the internal modes of 8-node cells lower it, the discretization raises it. 8-node cells issue the
    ``HexDistortionWarning`` of the elastic solve; warped thin plates need ``QuadraticHexMesh3D`` (on a laminate of
    length 20 times its thickness, warped by 20 % of the spacing, 16 x 16 x 8 cells on a quarter give the first
    frequency 7.9 % too high).
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("mode_count", mode_count)):
        refuse_text(name, value)
    count = positive_integer(mode_count, "mode_count")
    linear, order, view = _solver_mesh(mesh, "solve_structural_modes_hex_3d")
    _, _, shear, lame = elastic_moduli(view, youngs_modulus, poisson_ratio)
    density = region_property(view, mass_density, "mass_density", positive=True)
    held = _held_dofs(view, linear, prescribed_displacement)
    if any(value != 0 for value in held.values()):
        raise ValueError("structural dynamics require zero prescribed displacement")
    n, cells, corners = mesh.num_nodes, mesh.hexes, linear.nodes[linear.hexes]
    free = np.setdiff1d(np.arange(3 * n), np.fromiter(held, dtype=int, count=len(held)))
    if count > free.size:
        raise ValueError(f"mode_count must not exceed the number of free displacement components ({free.size})")
    if order == 1:
        _warn_distortion(corners, 1)
    rule = _cells.Rule(order)
    stiffness = _cells.assemble(cells, corners, n, 3, lambda part, x: _cells.ElasticCells(
        rule, x, shear[part], lame[part]).condensed())[free][:, free]
    scalar = _cells.assemble(cells, corners, n, 1, lambda part, x: _cells.mass_blocks(order, x, density[part]))
    mass = sparse.kron(scalar, sparse.eye(3), format="csr")[free][:, free]
    values, vectors = _structural_eigen.lowest_modes(stiffness, mass, count, nodes=mesh.nodes, free=free)
    if not np.all(np.isfinite(values) & (values > 0)):
        raise ValueError("expected finite positive eigenvalues for a supported solid")
    elastic, inertial = stiffness @ vectors, (mass @ vectors) * values
    residual = np.linalg.norm(elastic - inertial, axis=0) / (np.linalg.norm(elastic, axis=0)
                                                             + np.linalg.norm(inertial, axis=0))
    if not np.all(np.isfinite(residual) & (residual <= 1e-6)):
        raise ValueError(_structural_eigen.RESIDUAL_REFUSAL)
    shapes = np.zeros((count, 3 * n))
    shapes[:, free] = vectors.T
    return HexStructuralModes3DResult(np.sqrt(values) / (2 * np.pi), shapes.reshape(count, n, 3), residual)


# after the solve, the temperature bound check and the heat warning of the convective faces (they change no number)
solve_steady_heat_hex_3d = _temperature_bounds.checked(_temperature_bounds.steady_hex)(
    solve_steady_heat_hex_3d)
