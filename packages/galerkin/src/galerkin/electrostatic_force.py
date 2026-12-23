# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Electrostatic forces on conductors and rigid dielectric bodies, by virtual work.

The co-energy of a linear dielectric at fixed conductor potentials is ``W* = 1/2 int eps |grad V|^2``. Moving
the points of the mesh by ``w`` changes the discrete co-energy by

    dW* = -int sigma : grad w,    sigma = eps (E (x) E - |E|^2 I / 2),

exactly, because the discrete potential makes W* stationary. That is the work of the electric force. Two choices
of ``w``:

- the *force on a body*: ``w = e phi`` with a weight ``phi`` that is 1 on and near the body and 0 on and near
  everything that stays in place. The strip in which it falls keeps its width when the mesh is refined, so the
  singular field at a corner of the body does not enter the integral;
- the *nodal forces*: ``w = e N_i``, the loads a structure takes. Their sum over a body's surface is also a force
  on it, but it uses one layer of elements at the surface: at a corner it converges slowly, and at a
  zero-thickness edge it does not converge.

The weight is built for each component k of the force. A surface parallel to e_k is not changed by a motion along
e_k, so only the surfaces with a normal component along e_k matter: those of the body must move (``phi = 1``), and
those of the other conductors, the permittivity interfaces away from the body and the exterior boundary must stay
(``phi = 0``). With ``d_move`` and ``d_stay`` the distances to them and ``s = d_move/(d_move + d_stay)``, ``phi`` is 1
for ``s`` below ``weight_band[0]``, 0 above ``weight_band[1]`` and linear in ``s`` between. When the two sets touch,
or one element reaches from one to the other, the weight does not exist on that mesh and the solve is refused: the
one-layer sum never takes its place.

NumPy only, real permittivity, no free charge. The fields come from the solves of galerkin.electrostatics and
galerkin.electrostatics3d, unchanged. SI throughout; docs/packages/galerkin/electrostatic_force.md is the contract.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.constants import epsilon_0
from scipy.spatial import cKDTree

from . import _electrostatics_p2 as p2
from ._public import ResultSurface, refuse_text
from .core.backend import is_live
from .core.checks import readonly_copy
from .core.tets import tet_gradients as _tet_gradients
from .electrostatics import solve_with_dofs
from .electrostatics3d import solve_electrostatics_3d
from .mesh import Mesh

__all__ = ["ElectrostaticForceResult", "AxisymmetricElectrostaticForceResult", "ElectrostaticForce3DResult",
           "solve_electrostatic_force", "solve_electrostatic_force_3d"]

_PARALLEL = 1e-9                    # a unit normal's component below this: the surface is parallel to the motion


@dataclass(frozen=True, eq=False)
class ElectrostaticForceResult(ResultSurface):
    """Electrostatic forces of a planar model, per metre of depth.

    electrostatics: the ElectrostaticsResult of the solve; force_per_depth: {body: (2,) N/m}, a component that was
    not asked for is nan; applied_force_per_depth: (N, 2) N/m, or (N + E, 2) with element_order=2 (the nodes, then
    the midpoints of ``edges``), the electrostatic force on every degree of freedom; weight: {body: (N or N + E, 2)}
    the weights phi of the two components; weight_layers: {body: (2,)} the smallest number of element layers between
    what moves and what stays, 0 where nothing resists or drives a motion along that axis (the force is then 0);
    edges: (E, 2) with element_order=2, else None."""
    electrostatics: object
    force_per_depth: dict
    applied_force_per_depth: np.ndarray
    weight: dict
    weight_layers: dict
    edges: object

    PER_DEPTH_KIND = "forces"
    UNITS = MappingProxyType({"force_per_depth": "N/m", "applied_force_per_depth": "N/m"})


@dataclass(frozen=True, eq=False)
class AxisymmetricElectrostaticForceResult(ResultSurface):
    """Electrostatic forces of an axisymmetric model over the full revolution, in (r, z).

    As ElectrostaticForceResult with ``force`` {body: (2,) N} and ``applied_force`` (N or N + E, 2) N. The net radial
    force of a body of revolution is zero by symmetry; the nodal radial forces are the ring totals."""
    electrostatics: object
    force: dict
    applied_force: np.ndarray
    weight: dict
    weight_layers: dict
    edges: object

    PER_DEPTH_KIND = "forces"
    UNITS = MappingProxyType({"force": "N", "applied_force": "N"})


@dataclass(frozen=True, eq=False)
class ElectrostaticForce3DResult(ResultSurface):
    """Electrostatic forces of a 3D model: electrostatics (an Electrostatics3DResult), force {body: (3,) N},
    applied_force (N, 3) N on every node, weight {body: (N, 3)} and weight_layers {body: (3,)}, as in
    ElectrostaticForceResult."""
    electrostatics: object
    force: dict
    applied_force: np.ndarray
    weight: dict
    weight_layers: dict

    BASIS = "3d"
    PER_DEPTH_KIND = "forces"
    UNITS = MappingProxyType({"force": "N", "applied_force": "N"})


# ============================================================================= inputs

def _band(value):
    try:
        low, high = (float(v) for v in value)
    except (TypeError, ValueError):
        raise ValueError("weight_band must be a pair (low, high)") from None
    if not 0.0 < low < high < 1.0:
        raise ValueError("weight_band must satisfy 0 < low < high < 1")
    return low, high


def _checked_conductors(conductors, ground):
    if not isinstance(conductors, Mapping) or not all(isinstance(k, str) for k in conductors):
        raise ValueError("conductors must map names to (node ids, volts)")
    if any(is_live(v[1]) for v in conductors.values() if isinstance(v, (tuple, list)) and len(v) == 2):
        raise TypeError("electrostatic forces are computed on NumPy only")


def _bodies(bodies, conductor_names, region_names):
    """{body: (conductor names, region names)}; by default every conductor but the ground."""
    regions = tuple(region_names or ())
    if bodies is None:
        return {name: ((name,), ()) for name in conductor_names if name != "ground"}
    if not isinstance(bodies, Mapping) or not bodies:
        raise ValueError("bodies must map body names to a conductor or region name, or to a list of them")
    out = {}
    for body, parts in bodies.items():
        parts = (parts,) if isinstance(parts, str) else tuple(parts)
        if not parts:
            raise ValueError(f"bodies[{body!r}] is empty")
        for part in parts:
            if part in conductor_names and part in regions:
                raise ValueError(f"bodies[{body!r}]: {part!r} names both a conductor and a region; rename one")
            if part not in conductor_names and part not in regions:
                raise ValueError(f"bodies[{body!r}]: {part!r} is neither a conductor nor a mesh region")
        out[body] = (tuple(q for q in parts if q in conductor_names), tuple(q for q in parts if q in regions))
    return out


def _components(components, axes):
    if components is None:
        return tuple(range(len(axes)))
    names = tuple(components) if not isinstance(components, str) else (components,)
    if not names or any(c not in axes for c in names):
        raise ValueError(f"components must be chosen from {list(axes)}")
    return tuple(axes.index(c) for c in names)


# ============================================================================= surfaces and the weight

class _Facets:
    """The facets of a simplex mesh (edges of triangles, faces of tetrahedra) with their cells and unit normals."""

    def __init__(self, points, cells):
        self.points = points
        d = points.shape[1]
        local = [[j for j in range(d + 1) if j != i] for i in range(d + 1)]
        every = np.sort(np.concatenate([cells[:, k] for k in local]), axis=1)
        owner = np.tile(np.arange(len(cells)), d + 1)
        self.nodes, inverse, counts = np.unique(every, axis=0, return_inverse=True, return_counts=True)
        inverse = inverse.reshape(-1)
        order = np.argsort(inverse, kind="stable")
        first = np.concatenate([[0], np.cumsum(counts)[:-1]])
        self.cell0 = owner[order][first]
        self.cell1 = np.where(counts > 1, owner[order][np.minimum(first + 1, len(order) - 1)], -1)
        self.exterior = counts == 1
        p = points[self.nodes]
        if d == 2:
            t = p[:, 1] - p[:, 0]
            normal = np.stack([t[:, 1], -t[:, 0]], axis=1)
        else:
            normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        # scaled first, so that a nanometre mesh does not square into the subnormal range
        normal = normal/np.max(np.abs(normal), axis=1, keepdims=True)
        self.normal = np.abs(normal/np.linalg.norm(normal, axis=1, keepdims=True))

    def ends(self, chosen, k):
        """The rim nodes of the surface made of ``chosen`` facets that a motion along axis k displaces: the end
        points in 2D, the nodes of the rim edges not parallel to e_k in 3D."""
        f = self.nodes[chosen]
        if not len(f):
            return np.zeros(0, dtype=int)
        if f.shape[1] == 2:
            nodes, counts = np.unique(f, return_counts=True)
            return nodes[counts == 1]
        ridges, counts = np.unique(np.concatenate([f[:, [0, 1]], f[:, [0, 2]], f[:, [1, 2]]]), axis=0,
                                   return_counts=True)
        ridges = ridges[counts == 1]
        t = np.abs(self.points[ridges[:, 1]] - self.points[ridges[:, 0]])
        across = np.delete(t, k, axis=1).max(axis=1) > _PARALLEL*t.max(axis=1)
        return np.unique(ridges[across])


class _Surfaces:
    """What moves with a body and what stays, for a motion along each axis."""

    def __init__(self, points, cells, eps, region_index, region_names, conductors, curved=()):
        self.points, self.cells, self.eps = points, cells, eps
        self.region_index, self.region_names = region_index, region_names
        f = self.facets = _Facets(points, cells)
        self.curved = (np.array([tuple(e) in curved for e in f.nodes.tolist()], dtype=bool) if curved
                       else np.zeros(len(f.nodes), dtype=bool))
        n = len(points)
        self.conductor_facets, self.full = {}, np.zeros(len(cells), dtype=bool)
        any_conductor = np.zeros(len(f.nodes), dtype=bool)
        two = f.cell1 >= 0
        for name, nodes in conductors.items():
            member = np.zeros(n, dtype=bool)
            member[nodes] = True
            full = np.all(member[cells], axis=1)          # inside the conductor: no field
            inside = np.all(member[f.nodes], axis=1)
            buried = full[f.cell0] & (~two | full[f.cell1])
            self.conductor_facets[name] = np.flatnonzero(inside & ~buried)
            any_conductor |= inside
            self.full |= full
        self.lone = {name: np.setdiff1d(nodes, f.nodes[self.conductor_facets[name]])
                     if not len(self.conductor_facets[name]) else np.zeros(0, dtype=int)
                     for name, nodes in conductors.items()}
        self.any_conductor = any_conductor
        self.natural = f.exterior & ~any_conductor & ~self.full[f.cell0]
        other = np.where(two, f.cell1, f.cell0)
        self.jump = two & (eps[f.cell0] != eps[other]) & ~self.full[f.cell0] & ~self.full[other]

    def split(self, body, conductor_names, region_names, k):
        """(moving nodes, staying nodes) of a motion of ``body`` along axis k."""
        f = self.facets
        across = (f.normal[:, k] > _PARALLEL) | self.curved
        in_region = np.zeros(len(self.cells), dtype=bool)
        for name in region_names:
            in_region |= self.region_index == self.region_names.index(name)
        two = f.cell1 >= 0
        other = np.where(two, f.cell1, f.cell0)
        side0, side1 = in_region[f.cell0], in_region[other]
        touches = side0 | side1
        moving = touches & ((two & (side0 != side1)) | (two & self.jump) | self.any_conductor)
        staying = (self.natural | (self.jump & ~touches)) & across
        held = np.zeros(len(self.points), dtype=bool)
        held[f.nodes[self.natural & across]] = True
        move_nodes, stay_nodes = [], [f.nodes[staying].ravel()]
        for name, chosen in self.conductor_facets.items():
            rim = np.concatenate([f.ends(chosen, k), self.lone[name]])
            if name in conductor_names:
                moving[chosen] = True
                move_nodes.append(rim[~held[rim]])        # a surface that runs out of the model has no edge there
            else:
                stay_nodes += [f.nodes[chosen[across[chosen]]].ravel(), rim]
        move_nodes.append(f.nodes[moving & across].ravel())
        return np.unique(np.concatenate(move_nodes)), np.unique(np.concatenate(stay_nodes))

    def layers(self, body, moving, staying, axis):
        """The smallest number of element layers with field between the two sets; refuses 0 and 1."""
        if len(np.intersect1d(moving, staying)):
            raise ValueError(f"the force on body {body!r} along {axis} is not defined by this model: a surface that "
                             "must move with the body touches one that must stay in place (another conductor, a "
                             "dielectric outside the body, or the exterior boundary). Add the touching part to the "
                             "body, or leave this component out with components=")
        cells = self.cells[~self.full]
        reached = np.zeros(len(self.points), dtype=bool)
        reached[moving] = True
        target = np.zeros(len(self.points), dtype=bool)
        target[staying] = True
        layer = 0
        while True:
            hit = np.any(reached[cells], axis=1)
            new = reached.copy()
            new[cells[hit]] = True
            layer += 1
            if np.any(new & target):
                break
            if np.array_equal(new, reached):
                return 0                                  # the body is not connected to anything that stays
            reached = new
        if layer < 2:
            raise ValueError(f"the force on body {body!r} along {axis} needs at least two element layers between the "
                             "body and what stays in place; this mesh has one there, so the weight would fall across "
                             "the elements at the surface. Refine the mesh in the gap")
        return layer

    def weight(self, moving, staying, where, band):
        """phi at the points ``where``."""
        if not len(moving):
            return np.zeros(len(where))
        if not len(staying):
            return np.ones(len(where))
        d_move = cKDTree(self._samples(moving)).query(where)[0]
        d_stay = cKDTree(self._samples(staying)).query(where)[0]
        s = d_move/(d_move + d_stay)
        return np.clip((band[1] - s)/(band[1] - band[0]), 0.0, 1.0)

    def _samples(self, nodes):
        """The nodes of a surface and the centres of its facets."""
        member = np.zeros(len(self.points), dtype=bool)
        member[nodes] = True
        f = self.facets.nodes
        return np.concatenate([self.points[nodes], self.points[f[np.all(member[f], axis=1)]].mean(axis=1)])


def _weights(surfaces, bodies, components, axes, where, band):
    out, layers = {}, {}
    for body, (conductor_names, region_names) in bodies.items():
        phi = np.full((len(where), len(axes)), np.nan)
        count = np.zeros(len(axes), dtype=int)
        for k in components:
            moving, staying = surfaces.split(body, conductor_names, region_names, k)
            if len(moving) and len(staying):
                count[k] = surfaces.layers(body, moving, staying, axes[k])
            phi[:, k] = surfaces.weight(moving, staying, where, band)
        out[body], layers[body] = phi, count
    return out, layers


# ============================================================================= the stress integral

def _nodal_forces(size, cells, grad, shape, w, eps, values, radius=None):
    """(size, d) -int sigma : grad(e_k N_i) from basis gradients (T, Q, n, d), basis values (Q, n), weights (T, Q),
    element permittivities and nodal potentials; ``radius`` (T, Q) adds the hoop term of a radial motion."""
    d = grad.shape[-1]
    E = np.einsum("tqid,ti->tqd", grad, values[cells])     # -E; sigma is even in E
    square = np.einsum("tqd,tqd->tq", E, E)
    local = -np.einsum("tq,tqk,tqi->tik", w, E, np.einsum("tqd,tqid->tqi", E, grad))
    local += 0.5*np.einsum("tq,tq,tqik->tik", w, square, grad)
    if radius is not None:
        local[:, :, 0] += 0.5*np.einsum("tq,tq,tq,qi->ti", w, square, 1.0/radius, shape)
    local *= eps[:, None, None]
    return np.stack([np.bincount(cells.ravel(), weights=local[:, :, k].ravel(), minlength=size) for k in range(d)],
                    axis=1)


def _net(nodal, weights, components, d):
    """{body: (d,)}: the weighted sums of the nodal forces, the same integral as -int sigma : grad(e_k phi)."""
    out = {}
    for body, phi in weights.items():
        total = np.full(d, np.nan)
        for k in components:
            total[k] = phi[:, k] @ nodal[:, k]
        out[body] = readonly_copy(total)
    return out


def _real_permittivity(value):
    values = value.values() if isinstance(value, Mapping) else (value,)
    for v in values:
        if is_live(v):
            raise TypeError("electrostatic forces are computed on NumPy only")
        if np.iscomplexobj(getattr(v, "values", v) if not isinstance(v, np.ndarray) else v):
            raise ValueError("electrostatic forces need a real relative_permittivity")


def solve_electrostatic_force(mesh, *, relative_permittivity, conductors, ground=None, bodies=None, components=None,
                              weight_band=(0.25, 0.75), coordinate_system="cartesian", element_order=1,
                              curved_edges=None):
    """Solve the 2D electrostatic problem and return the electric forces on its bodies.

    mesh, relative_permittivity, conductors ({name: (node ids, volts)}), ground, coordinate_system, element_order and
    curved_edges: as in galerkin.electrostatics.solve_electrostatics; the permittivity must be real and there is no
    free charge.
    bodies: {body name: a conductor name, a mesh region name, or a list of them that moves as one rigid body}; by
    default every conductor but the ground. A dielectric that touches the body and moves with it must be listed.
    components: the force components to compute, "x" and "y" ("r" and "z" when axisymmetric); None (the default) is
    every one, axisymmetric "z" only (the net radial force is zero by symmetry). A component along which the body
    touches something that stays, or runs out of the model, is refused.
    weight_band: the weight phi of the motion is 1 where s = d_move/(d_move + d_stay) is below the first number, 0
    above the second and linear in s between.

    Returns an ElectrostaticForceResult or, axisymmetric, an AxisymmetricElectrostaticForceResult. ValueError when
    the model does not define a force, or when only one element layer separates the body from what stays."""
    for name, value in (("relative_permittivity", relative_permittivity), ("conductors", conductors)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    _checked_conductors(conductors, ground)
    _real_permittivity(relative_permittivity)
    band = _band(weight_band)
    axisymmetric = coordinate_system == "axisymmetric"
    axes = ("r", "z") if axisymmetric else ("x", "y")
    chosen = _components(components, axes)
    if axisymmetric:
        if components is not None and 0 in chosen:
            raise ValueError("the net radial force of a body of revolution is zero; components may only be 'z'")
        chosen = (1,)
    solved, potential = solve_with_dofs(mesh, relative_permittivity=relative_permittivity, conductors=conductors,
                                        ground=ground, coordinate_system=coordinate_system,
                                        element_order=element_order, curved_edges=curved_edges)
    bodies = _bodies(bodies, tuple(solved.conductor_node_ids), mesh.region_names)
    nodes, tri = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    eps = np.asarray(solved.relative_permittivity, dtype=float)
    if element_order == 1:
        grad, area, _b, _w, _p = p2.affine_geometry(mesh)
        bary, weights = np.full((1, 3), 1/3), np.ones(1)
        G, shape, w = grad[:, None], bary, area[:, None]*weights
        points = nodes[tri].mean(axis=1)[:, None]
        cells, size, values, where, edges, curved = tri, len(nodes), potential, nodes, None, ()
    else:
        space = p2.curve(p2.space(mesh), mesh, curved_edges)
        cells, size, values, edges = space.cells, space.size, potential, space.edges
        where = np.concatenate([nodes, nodes[space.edges].mean(axis=1)])
        curved = ()
        if space.geometry is None:
            grad, area, bary, weights, points = p2.affine_geometry(mesh)
            G, w = p2.basis_gradients(grad, bary), weights[None]*area[:, None]
        else:
            for dof, point in space.moved.items():
                where[dof] = point
            curved = {tuple(edges[dof - space.nodes].tolist()) for dof in space.moved}
            bary, weights = p2.triangle_product_rule()
            points, G, det = p2.iso_geometry(space.geometry, bary)
            w = weights[None]*det/2
        shape = p2.basis(bary)
    surfaces = _Surfaces(nodes, tri, eps, mesh.regions, mesh.region_names, solved.conductor_node_ids, curved)
    phi, layers = _weights(surfaces, bodies, chosen, axes, where, band)
    radius = None
    if axisymmetric:
        radius = points[..., 0]
        w = w*2*np.pi*radius
    base = np.asarray(values, dtype=float)
    nodal = _nodal_forces(size, cells, G, shape, w, epsilon_0*eps, base - base[0], radius)
    force = _net(nodal, phi, chosen, 2)
    if axisymmetric:
        force = {body: readonly_copy(np.array([0.0, f[1]])) for body, f in force.items()}
    result = AxisymmetricElectrostaticForceResult if axisymmetric else ElectrostaticForceResult
    return result(solved, force, readonly_copy(nodal),
                  {b: readonly_copy(v) for b, v in phi.items()}, {b: readonly_copy(v) for b, v in layers.items()},
                  None if edges is None else readonly_copy(edges))


def solve_electrostatic_force_3d(mesh, *, relative_permittivity, conductors, ground=None, bodies=None,
                                 components=None, weight_band=(0.25, 0.75)):
    """Solve the 3D electrostatic problem on P1 tetrahedra and return the electric forces on its bodies.

    mesh, relative_permittivity, conductors ({name: (node ids, volts)}) and ground: as in
    galerkin.electrostatics3d.solve_electrostatics_3d; the permittivity must be real and there is no free charge.
    bodies, components ("x", "y", "z") and weight_band: as in solve_electrostatic_force. Returns an
    ElectrostaticForce3DResult."""
    for name, value in (("relative_permittivity", relative_permittivity), ("conductors", conductors)):
        refuse_text(name, value)
    _checked_conductors(conductors, ground)
    _real_permittivity(relative_permittivity)
    band = _band(weight_band)
    axes = ("x", "y", "z")
    chosen = _components(components, axes)
    solved = solve_electrostatics_3d(mesh, relative_permittivity=relative_permittivity, conductors=conductors,
                                         ground=ground)
    bodies = _bodies(bodies, tuple(solved.conductor_node_ids), mesh.region_names)
    grad, volumes = _tet_gradients(mesh)
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
    eps = np.asarray(solved.relative_permittivity, dtype=float)
    surfaces = _Surfaces(nodes, tets, eps, mesh.regions, None if mesh.region_names is None else
                         list(mesh.region_names), solved.conductor_node_ids)
    phi, layers = _weights(surfaces, bodies, chosen, axes, nodes, band)
    base = np.asarray(solved.electric_potential, dtype=float)
    nodal = _nodal_forces(len(nodes), tets, grad[:, None], None, volumes[:, None], epsilon_0*eps, base - base[0])
    return ElectrostaticForce3DResult(solved, _net(nodal, phi, chosen, 3), readonly_copy(nodal),
                                      {b: readonly_copy(v) for b, v in phi.items()},
                                      {b: readonly_copy(v) for b, v in layers.items()})
