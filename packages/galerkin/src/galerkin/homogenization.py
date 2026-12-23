# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Periodic unit cells on P1 triangles and tetrahedra: effective conductivity and stiffness, in SI units.

The cell is the axis-aligned bounding box of the mesh nodes, which the triangles must fill.
Every node on the right edge is tied to the node on the left edge with the same y, every node
on the top edge to the bottom node with the same x, and the four corners to the lower-left
corner (``periodic_node_map``). A mesh whose opposite boundary nodes do not pair up within
1e-9 of the box diagonal is refused; ``mirror_quarter_cell`` builds a matching mesh from any
mesh of a quarter cell by reflection, and structured meshes (``rectangle_mesh``,
``layered_rectangle_mesh``) match as they are.

Heat: for a macroscopic temperature gradient G the temperature is T = G . x + chi with chi
periodic, int k (G + grad chi) . grad v = 0 for every periodic v. One solve per unit gradient
(x, y) gives the effective conductivity K[i, j] = (x_i + chi_i)^T A (x_j + chi_j) / |Y| (A the P1
stiffness), so that the mean heat flux is -K G. Elasticity: u = E x + u~ with u~ periodic, unit
strains [eps_xx, eps_yy, gamma_xy] (Voigt, as galerkin.elasticity.constitutive_matrix), and
C[I, J] = U_I^T A U_J / |Y|, so that the mean stress is C E. One node is held to remove the
constant (translation) mode; every fluctuation is then shifted to zero area-weighted mean.
Three dimensions (``Mesh3D``, P1 tetrahedra): the faces x1, y1, z1 are tied to x0, y0, z0 (edges and
corners by composition), ``mirror_octant_cell`` reflects an octant, the conductivity is (3, 3) and the
stiffness (6, 6) on Voigt [eps_xx, eps_yy, eps_zz, gamma_yz, gamma_xz, gamma_xy] (engineering shear).
Thermal expansion (3D cells): the free strain per kelvin of the cell without mean stress, from the unit
strain solutions, and the microscopic stress of that state from one more solve with the thermal load.
NumPy values only. See docs/packages/galerkin/homogenization.md.
"""
from __future__ import annotations

import copy
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from .assembly import assemble_stiffness as _assemble_stiffness
from .core.checks import one_of, refuse_live
from .core.materials import region_index
from .core.triangles import triangle_geometry, vector_strain
from ._mechanics_kernels import PLANES, element_constitutive as _element_constitutive, vector_stiffness as _vector_stiffness
from ._public import ResultSurface, refuse_text
from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from ._elasticity3d import (elastic_moduli as _elastic_moduli, element_geometry as _element_geometry,
                            stiffness_matrix as _stiffness_matrix_3d)
from ._tetra_materials import region_property as _region_property
from .mesh import Mesh
from .mesh3d import Mesh3D, tag_faces_by_node_sets as _tag_faces
from ._wording import told_apart

__all__ = ["periodic_node_map", "mirror_quarter_cell", "mirror_octant_cell", "ConductivityHomogenizationResult",
           "ElasticityHomogenizationResult", "ElasticityHomogenization3DResult",
           "ThermalExpansionHomogenizationResult", "homogenize_conductivity", "homogenize_elasticity",
           "homogenize_thermal_expansion", "homogenize_elasticity_and_expansion"]

#: pairing tolerance, as a fraction of the cell diagonal
PAIR_TOLERANCE = 1e-9


def _box(nodes):
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    if np.any(hi - lo <= 0):
        raise ValueError("the mesh nodes must span a box of positive size in every direction")
    return lo, hi, float(np.linalg.norm(hi - lo))


def periodic_node_map(mesh):
    """(N,) index of the node each node is tied to (itself for the independent nodes).

    The cell is the bounding box of mesh.nodes. Right-edge nodes map to the left-edge node
    with the same y, top to bottom with the same x, every corner to the lower-left corner; in 3D
    (Mesh3D) the faces x1, y1, z1 map to x0, y0, z0 and edges and corners by composition.
    ValueError, with the number of unpaired nodes and the largest distance, when the opposite
    edges do not hold matching nodes (tolerance 1e-9 of the box diagonal).
    """
    nodes = np.asarray(mesh.nodes, dtype=float)
    if nodes.ndim != 2 or nodes.shape[1] not in (2, 3) or not np.all(np.isfinite(nodes)):
        raise ValueError("mesh.nodes must be finite (N, 2) or (N, 3) coordinates")
    lo, hi, diag = _box(nodes)
    tol = PAIR_TOLERANCE * diag
    master = np.arange(len(nodes))
    for axis in range(nodes.shape[1]):
        low = np.flatnonzero(np.abs(nodes[:, axis] - lo[axis]) <= tol)
        high = np.flatnonzero(np.abs(nodes[:, axis] - hi[axis]) <= tol)
        other = [a for a in range(nodes.shape[1]) if a != axis]
        tree = cKDTree(nodes[low][:, other])
        dist, nearest = tree.query(nodes[high][:, other])
        unpaired = dist > tol
        back = cKDTree(nodes[high][:, other]).query(nodes[low][:, other])[0] > tol
        if np.any(unpaired) or np.any(back) or len(low) != len(high):
            far = float(max(dist.max(initial=0.0), 0.0))
            raise ValueError(
                f"the boundary nodes at the two cell faces normal to axis {axis} do not pair up: "
                f"{int(unpaired.sum())} + {int(back.sum())} unpaired nodes ({len(low)} against {len(high)}), "
                f"largest distance {far:.3g} m (tolerance {tol:.3g} m); mesh both faces alike, "
                f"for example with mirror_quarter_cell")
        master[high] = low[nearest]
    for _ in range(nodes.shape[1] + 1):        # chains: a corner goes right -> left -> bottom
        master = master[master]
    if np.any(master[master] != master):
        raise ValueError("periodic node map did not settle")
    return master


def mirror_quarter_cell(mesh):
    """Mesh of the full cell from a mesh of its lower-left quarter, by reflection.

    The quarter is the bounding box [x0, xm] x [y0, ym] of mesh.nodes; the result covers
    [x0, 2 xm - x0] x [y0, 2 ym - y0], reflected about x = xm and y = ym, with the nodes on
    the mirror lines merged (tolerance 1e-9 of the quarter's diagonal). Its opposite edges pair up
    node for node. Regions and region names are copied; boundary tags are 'left', 'right',
    'bottom' and 'top' of the full cell (node sets and edges). For microstructures symmetric about
    both mirror lines.
    """
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    nodes = np.asarray(mesh.nodes, dtype=float)
    lo, hi, diag = _box(nodes)
    tol = PAIR_TOLERANCE * diag
    tri = np.asarray(mesh.triangles)
    regions = None if mesh.regions is None else np.asarray(mesh.regions)
    for axis in (0, 1):
        on_line = np.abs(nodes[:, axis] - hi[axis]) <= tol
        mirrored = nodes.copy()
        mirrored[:, axis] = 2 * hi[axis] - nodes[:, axis]
        new_index = np.empty(len(nodes), dtype=int)
        new_index[on_line] = np.flatnonzero(on_line)
        fresh = np.flatnonzero(~on_line)
        new_index[fresh] = len(nodes) + np.arange(len(fresh))
        nodes = np.vstack([nodes, mirrored[fresh]])
        tri = np.vstack([tri, new_index[tri]])
        if regions is not None:
            regions = np.concatenate([regions, regions])
        lo[axis], hi[axis] = lo[axis], 2 * hi[axis] - lo[axis]
    _, _, diag = _box(nodes)
    tol = PAIR_TOLERANCE * diag
    sides = {"left": (0, lo[0]), "right": (0, hi[0]), "bottom": (1, lo[1]), "top": (1, hi[1])}
    boundary, edges = {}, {}
    pairs = np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    for name, (axis, value) in sides.items():
        on = np.abs(nodes[:, axis] - value) <= tol
        boundary[name] = np.flatnonzero(on)
        edges[name] = np.unique(np.sort(pairs[on[pairs].all(axis=1)], axis=1), axis=0)
    names = None if mesh.region_names is None else list(mesh.region_names)
    return Mesh(nodes, tri, boundary, edges, regions, names)


def mirror_octant_cell(mesh):
    """Mesh3D of the full cell from a Mesh3D of its lower octant, by reflection about x = xm, y = ym, z = zm.

    As mirror_quarter_cell in 3D: the octant is the bounding box of mesh.nodes, the nodes on the three
    mirror planes are merged (1e-9 of the octant's diagonal), regions, region names and interior_faces are copied and the
    faces of the full cell are tagged 'x0', 'x1', 'y0', 'y1', 'z0', 'z1'.
    """
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.mesh3d.Mesh3D")
    nodes = np.asarray(mesh.nodes, dtype=float)
    lo, hi, diag = _box(nodes)
    tol = PAIR_TOLERANCE * diag
    tets = np.asarray(mesh.tets)
    regions = None if mesh.regions is None else np.asarray(mesh.regions)
    interior = mesh.interior_faces
    for axis in (0, 1, 2):
        on_plane = np.abs(nodes[:, axis] - hi[axis]) <= tol
        mirrored = nodes.copy()
        mirrored[:, axis] = 2 * hi[axis] - nodes[:, axis]
        new_index = np.empty(len(nodes), dtype=int)
        new_index[on_plane] = np.flatnonzero(on_plane)
        fresh = np.flatnonzero(~on_plane)
        new_index[fresh] = len(nodes) + np.arange(len(fresh))
        nodes = np.vstack([nodes, mirrored[fresh]])
        reflected = new_index[tets][:, [1, 0, 2, 3]]          # keep the orientation positive
        interior = {name: np.vstack([f, new_index[f][:, [0, 2, 1]]]) for name, f in interior.items()}   # and side 1
        tets = np.vstack([tets, reflected])
        if regions is not None:
            regions = np.concatenate([regions, regions])
        hi[axis] = 2 * hi[axis] - lo[axis]
    _, _, diag = _box(nodes)
    tol = PAIR_TOLERANCE * diag
    sets = {}
    for axis, name in enumerate("xyz"):
        sets[name + "0"] = np.flatnonzero(np.abs(nodes[:, axis] - lo[axis]) <= tol)
        sets[name + "1"] = np.flatnonzero(np.abs(nodes[:, axis] - hi[axis]) <= tol)
    names = None if mesh.region_names is None else list(mesh.region_names)
    full = Mesh3D(nodes, tets, sets, regions=regions, region_names=names, interior_faces=interior)
    full.tagged_faces = _tag_faces(full, sets)
    return full


def _from_corner(mesh):
    """The mesh moved so that the lower corner of its box is the origin (itself when it already is)."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    if nodes.ndim != 2 or not len(nodes) or not np.all(np.isfinite(nodes)):
        return mesh                                       # refused with the caller's geometry checks
    corner = nodes.min(axis=0)
    if not np.any(corner):
        return mesh
    moved = copy.copy(mesh)
    moved.nodes = nodes - corner
    return moved


def _cell(mesh):
    """Checked geometry, the periodic map and the reduction matrix P (N x N_independent).

    Returns (nodes, cells, measures, cell measure, P, nodal weights, gradients): the gradients of the
    P1 basis per cell, (T, 3, 2) or (T, 4, 3). The nodes are taken from the cell's lower corner: the macroscopic
    fields E x and G . x are added to fluctuations of the cell's size, so with absolute coordinates a cell drawn far
    from the origin would lose digits in proportion to that distance.
    """
    mesh = _from_corner(mesh)
    if isinstance(mesh, Mesh3D):
        grads, measure = _element_geometry(mesh)
        p, t = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
        unit = "m^3"
    else:
        p, t, measure, _boundary, _count, _labels = triangle_geometry(mesh, counterclockwise=False)
        grads = _element_gradients(p, t)
        unit = "m^2"
    lo, hi, _ = _box(p)
    cell = float(np.prod(hi - lo))
    covered = float(measure.sum())
    if abs(covered - cell) > 1e-9 * cell:
        told = told_apart(covered, cell, spec=".12g")
        raise ValueError(f"the cells cover {told[0]} {unit} of the {told[1]} {unit} unit cell: it "
                         f"must be filled (give a void a small conductivity or stiffness)")
    master = periodic_node_map(mesh)
    independent, column = np.unique(master, return_inverse=True)
    n = len(p)
    reduce = sp.csr_array((np.ones(n), (np.arange(n), column)), shape=(n, len(independent)))
    weight = np.zeros(n)
    corners = t.shape[1]
    np.add.at(weight, t, np.repeat(measure[:, None] / corners, corners, axis=1))
    return p, t, measure, cell, reduce, weight, grads


def _periodic_solver(stiffness, reduce, components):
    """``solve(loads)``: the periodic fluctuations for the columns of ``loads`` (n*c, m), ``components`` per node.

    The first independent node's components are held at zero (constant mode); the matrix is factored once.
    """
    if components == 1:
        r = reduce
    else:
        r = sp.kron(reduce, sp.eye(components), format="csr")
    a = (r.T @ stiffness @ r).tocsc()
    free = np.arange(components, a.shape[0])
    lu = splu(a[free][:, free].tocsc())

    def solve(loads):
        rhs = r.T @ loads
        sol = np.zeros((a.shape[0], loads.shape[1]))
        sol[free] = lu.solve(np.ascontiguousarray(rhs[free]))
        return r @ sol
    return solve


def _regions(mesh, cells):
    regions, names = getattr(mesh, "regions", None), getattr(mesh, "region_names", None)
    if regions is None or names is None:
        raise ValueError("a per-region material needs mesh.regions and mesh.region_names")
    if isinstance(mesh, Mesh):
        return region_index(mesh)
    regions = np.asarray(regions)
    if regions.shape != (cells,) or regions.dtype.kind not in "iu":
        raise ValueError("mesh.regions must be one integer region id per cell")
    return regions, list(names)


def _conductivity_tensors(mesh, thermal_conductivity, dim, cells):
    """(T, d, d) element conductivity from a scalar, a (d, d) tensor or a region mapping of either."""
    def one(value, label):
        k = np.asarray(value, dtype=float)
        if k.shape == ():
            k = k * np.eye(dim)
        if k.shape != (dim, dim) or not np.all(np.isfinite(k)):
            raise ValueError(f"{label} must be a finite scalar or ({dim}, {dim}) tensor in W/(m K)")
        if np.max(np.abs(k - k.T)) > 1e-12 * np.max(np.abs(k)) or np.min(np.linalg.eigvalsh(k)) <= 0:
            raise ValueError(f"{label} must be symmetric positive definite")
        return k
    if isinstance(thermal_conductivity, Mapping):
        regions, names = _regions(mesh, cells)
        if set(thermal_conductivity) != set(names):
            raise ValueError(f"thermal_conductivity needs exactly one entry per region {names}")
        table = np.stack([one(thermal_conductivity[name], f"thermal_conductivity[{name!r}]") for name in names])
        return table[regions]
    return np.broadcast_to(one(thermal_conductivity, "thermal_conductivity"), (cells, dim, dim)).copy()


def _element_gradients(p, t):
    q = p[t]
    inv = np.linalg.inv(q[:, 1:] - q[:, :1])
    return np.stack([-inv.sum(axis=2), inv[:, :, 0], inv[:, :, 1]], axis=1)    # (T, 3 nodes, 2)


@dataclass(frozen=True)
class ConductivityHomogenizationResult(ResultSurface):
    """Effective conductivity (2, 2) in W/(m K) of a periodic cell, and the two unit-gradient solutions.

    ``temperature`` (2, N) in K is the periodic fluctuation chi for the macroscopic gradient
    1 K/m along x (row 0) and along y (row 1), with zero area-weighted mean; ``heat_flux``
    (2, T, 2) in W/m^2 is the element flux -k (G + grad chi) of the same two solutions, whose
    area mean is -K G.
    """
    UNITS = MappingProxyType({"thermal_conductivity": "W/(m K)", "temperature": "K", "heat_flux": "W/m^2"})
    BASIS = "planar"

    thermal_conductivity: np.ndarray
    temperature: np.ndarray
    heat_flux: np.ndarray


@dataclass(frozen=True)
class ElasticityHomogenizationResult(ResultSurface):
    """Effective plane stiffness (3, 3) in Pa on [eps_xx, eps_yy, gamma_xy], and the unit-strain solutions.

    ``displacement`` (3, N, 2) in m is the periodic fluctuation for the unit macroscopic strains
    eps_xx = 1, eps_yy = 1 and gamma_xy = 1 (rows), with zero area-weighted mean per component;
    ``stress`` (3, T, 3) in Pa is the element stress [sigma_xx, sigma_yy, sigma_xy] of the same
    solutions, whose area mean is the column of ``elasticity_tensor``.
    """
    UNITS = MappingProxyType({"elasticity_tensor": "Pa", "displacement": "m", "stress": "Pa"})
    BASIS = "planar"

    elasticity_tensor: np.ndarray
    displacement: np.ndarray
    stress: np.ndarray
    plane: str


@dataclass(frozen=True)
class ElasticityHomogenization3DResult(ResultSurface):
    """Effective stiffness (6, 6) in Pa on [eps_xx, eps_yy, eps_zz, gamma_yz, gamma_xz, gamma_xy] of a 3D cell.

    ``displacement`` (6, N, 3) in m is the periodic fluctuation for the six unit macroscopic strains
    (rows, in the Voigt order), with zero volume-weighted mean per component; ``stress`` (6, T, 6) in Pa is
    the element stress [sigma_xx, sigma_yy, sigma_zz, sigma_yz, sigma_xz, sigma_xy] of the same solutions,
    whose volume mean is the column of ``elasticity_tensor``.
    """
    UNITS = MappingProxyType({"elasticity_tensor": "Pa", "displacement": "m", "stress": "Pa"})
    BASIS = "3d"

    elasticity_tensor: np.ndarray
    displacement: np.ndarray
    stress: np.ndarray


@dataclass(frozen=True)
class ThermalExpansionHomogenizationResult(ResultSurface):
    """Effective linear expansion coefficient (6,) in 1/K of a 3D cell, and the cell heated by 1 K without mean stress.

    ``linear_expansion_coefficient`` is on [xx, yy, zz, yz, xz, xy] with engineering shear, and
    ``elasticity_tensor`` (6, 6) in Pa is that of homogenize_elasticity. ``displacement`` (N, 3) in m is the
    periodic fluctuation about the free strain for a uniform 1 K rise, with zero volume-weighted mean, and
    ``stress`` (T, 6) in Pa the microscopic stress of that state, whose volume mean is zero.
    """
    UNITS = MappingProxyType({"linear_expansion_coefficient": "1/K", "elasticity_tensor": "Pa", "displacement": "m",
                              "stress": "Pa"})
    BASIS = "3d"

    linear_expansion_coefficient: np.ndarray
    elasticity_tensor: np.ndarray
    displacement: np.ndarray
    stress: np.ndarray


def homogenize_conductivity(mesh, *, thermal_conductivity):
    """Effective conductivity of the periodic cell spanned by ``mesh`` (P1 triangles or tetrahedra).

    thermal_conductivity: a scalar or a symmetric positive definite (d, d) tensor in W/(m K) (d = 2 for
    a Mesh, 3 for a Mesh3D), or {region name: either} with one entry for every mesh.region_names entry.
    NumPy values only (JAX and PyTorch values raise TypeError); a str raises TypeError.
    """
    refuse_text("thermal_conductivity", thermal_conductivity)
    for v in (thermal_conductivity.values() if isinstance(thermal_conductivity, Mapping) else (thermal_conductivity,)):
        refuse_live(v, "thermal_conductivity")
    p, t, measure, cell, reduce, weight, grads = _cell(mesh)
    dim = p.shape[1]
    k = _conductivity_tensors(mesh, thermal_conductivity, dim, len(t))
    if dim == 3:
        stiffness = sp.csr_array(_assemble_stiffness_3d(Mesh3D(p, t), k))
    else:
        stiffness = sp.csr_array(_assemble_stiffness(Mesh(p, t, {}), k))
    linear = p.copy()                                                     # one column per axis
    fluct = _periodic_solver(stiffness, reduce, 1)(-(stiffness @ linear))
    fluct -= (weight @ fluct) / weight.sum()
    total = linear + fluct
    tensor = total.T @ (stiffness @ total) / cell
    grad_total = np.einsum("tnd,tnj->tjd", grads, total[t])               # (T, load, d)
    flux = -np.einsum("tde,tje->jtd", k, grad_total)
    return ConductivityHomogenizationResult(thermal_conductivity=tensor, temperature=fluct.T.copy(),
                                            heat_flux=flux)


def homogenize_elasticity(mesh, *, youngs_modulus, poisson_ratio, plane=None):
    """Effective stiffness of the periodic cell spanned by ``mesh`` (P1 triangles or tetrahedra).

    youngs_modulus (Pa) and poisson_ratio: scalars or {region name: value} mappings over
    mesh.region_names, isotropic in each region. A Mesh needs plane='strain' or 'stress' and gives an
    ElasticityHomogenizationResult (3, 3); a Mesh3D takes no plane (ValueError otherwise) and gives an
    ElasticityHomogenization3DResult (6, 6). NumPy values only (JAX and PyTorch values raise
    TypeError); a str raises TypeError.
    """
    refuse_text("youngs_modulus", youngs_modulus)
    refuse_text("poisson_ratio", poisson_ratio)
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio)):
        for v in (value.values() if isinstance(value, Mapping) else (value,)):
            refuse_live(v, name)
    if isinstance(mesh, Mesh3D):
        if plane is not None:
            raise ValueError("a Mesh3D cell takes no plane")
        return _elasticity_3d(mesh, youngs_modulus, poisson_ratio)
    one_of(plane, PLANES, "plane")
    p, t, area, cell, reduce, weight, _grads = _cell(mesh)
    d = np.asarray(_element_constitutive(mesh, youngs_modulus, poisson_ratio, plane=plane), dtype=float)
    b, dofs = vector_strain(p, t)
    n = 2 * len(p)
    stiffness = sp.csr_array(_vector_stiffness(np, b, dofs, d, area, n).to_scipy())
    x, y = p[:, 0], p[:, 1]
    zero = np.zeros_like(x)
    linear = np.stack([np.column_stack([x, zero]).ravel(), np.column_stack([zero, y]).ravel(),
                       np.column_stack([y / 2, x / 2]).ravel()], axis=1)    # (2N, 3)
    fluct = _periodic_solver(stiffness, reduce, 2)(-(stiffness @ linear))
    per_node = fluct.reshape(len(p), 2, 3)
    per_node -= np.einsum("n,ncj->cj", weight, per_node)[None] / weight.sum()
    fluct = per_node.reshape(n, 3)
    total = linear + fluct
    tensor = total.T @ (stiffness @ total) / cell
    strain = np.einsum("tij,tjk->tik", b, total[dofs])                     # (T, 3 comps, 3 loads)
    stress = np.einsum("tij,tjk->kti", d, strain) if d.ndim == 3 else np.einsum("ij,tjk->kti", d, strain)
    return ElasticityHomogenizationResult(elasticity_tensor=tensor, displacement=per_node.transpose(2, 0, 1).copy(),
                                          stress=stress, plane=plane)


#: unit strains of the Voigt order [xx, yy, zz, yz, xz, xy] as displacement gradients u_i = G_ij x_j
_UNIT_STRAINS_3D = [np.diag([1.0, 0, 0]), np.diag([0, 1.0, 0]), np.diag([0, 0, 1.0]),
                    np.array([[0, 0, 0], [0, 0, .5], [0, .5, 0]]), np.array([[0, 0, .5], [0, 0, 0], [.5, 0, 0]]),
                    np.array([[0, .5, 0], [.5, 0, 0], [0, 0, 0]])]


def _zero_mean(fluct, weight, columns):
    """(N, 3, columns) fluctuations with zero volume-weighted mean per component."""
    per_node = fluct.reshape(len(weight), 3, columns)
    per_node -= np.einsum("n,ncj->cj", weight, per_node)[None] / weight.sum()
    return per_node


def _element_stress_3d(u, grads, shear, lame):
    """(load, T, 6) stress [xx, yy, zz, yz, xz, xy] of the element displacements u (T, 4, 3, load)."""
    gradient = np.einsum("tacj,tad->tjcd", u, grads)                                # (T, load, i, j) = du_i/dx_j
    eps = (gradient + gradient.transpose(0, 1, 3, 2)) / 2
    trace = np.trace(eps, axis1=2, axis2=3)
    sig = 2 * shear[:, None, None, None] * eps + (lame[:, None] * trace)[:, :, None, None] * np.eye(3)
    return np.stack([sig[..., 0, 0], sig[..., 1, 1], sig[..., 2, 2], sig[..., 1, 2], sig[..., 0, 2],
                     sig[..., 0, 1]], axis=-1).transpose(1, 0, 2)


def _unit_strain_solutions(cell_data, shear, lame):
    """The solver of the 3D cell, its six unit-strain solutions (total (3N, 6), fluctuations (N, 3, 6)) and C."""
    p, t, volume, cell, reduce, weight, grads = cell_data
    stiffness = sp.csr_array(_stiffness_matrix_3d(Mesh3D(p, t), grads, volume, shear, lame))
    linear = np.stack([(p @ g.T).ravel() for g in _UNIT_STRAINS_3D], axis=1)        # (3N, 6), node-major
    solve = _periodic_solver(stiffness, reduce, 3)
    per_node = _zero_mean(solve(-(stiffness @ linear)), weight, 6)
    total = linear + per_node.reshape(3 * len(p), 6)
    return solve, total, per_node, total.T @ (stiffness @ total) / cell


def _elasticity_3d(mesh, youngs_modulus, poisson_ratio):
    cell_data = _cell(mesh)
    _young, _poisson, shear, lame = _elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    return _elasticity_result_3d(cell_data, shear, lame, _unit_strain_solutions(cell_data, shear, lame))


def _elasticity_result_3d(cell_data, shear, lame, solutions):
    p, t, grads = cell_data[0], cell_data[1], cell_data[-1]
    _solve, total, per_node, tensor = solutions
    stress = _element_stress_3d(total.reshape(len(p), 3, 6)[t], grads, shear, lame)
    return ElasticityHomogenization3DResult(elasticity_tensor=tensor, displacement=per_node.transpose(2, 0, 1).copy(),
                                            stress=stress)


def homogenize_thermal_expansion(mesh, *, youngs_modulus, poisson_ratio, linear_expansion_coefficient):
    """Effective linear expansion coefficient of the periodic cell spanned by ``mesh``, a Mesh3D.

    youngs_modulus (Pa), poisson_ratio and linear_expansion_coefficient (1/K): scalars or {region name: value}
    mappings over mesh.region_names, isotropic in each region. Gives a ThermalExpansionHomogenizationResult; its
    linear_expansion_coefficient (6,) is what solve_thermoelasticity_3d takes with its elasticity_tensor.
    A 2D cell is refused: extrude the cross-section by one layer of elements (in plane strain the in-plane
    values would hold the constraint, not the material). NumPy values only (JAX and PyTorch values raise
    TypeError); a str raises TypeError.
    """
    return _expansion_3d(mesh, "homogenize_thermal_expansion", youngs_modulus, poisson_ratio,
                         linear_expansion_coefficient)[1]


def homogenize_elasticity_and_expansion(mesh, *, youngs_modulus, poisson_ratio, linear_expansion_coefficient):
    """``(homogenize_elasticity(...), homogenize_thermal_expansion(...))`` of a Mesh3D cell, from one factorization.

    The arguments and the refusals are those of homogenize_thermal_expansion; the pair is an
    ElasticityHomogenization3DResult and a ThermalExpansionHomogenizationResult with the same bits as the two calls.
    """
    return _expansion_3d(mesh, "homogenize_elasticity_and_expansion", youngs_modulus, poisson_ratio,
                         linear_expansion_coefficient)


def _expansion_3d(mesh, caller, youngs_modulus, poisson_ratio, linear_expansion_coefficient):
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("linear_expansion_coefficient", linear_expansion_coefficient)):
        refuse_text(name, value)
        for v in (value.values() if isinstance(value, Mapping) else (value,)):
            refuse_live(v, name)
    if not isinstance(mesh, Mesh3D):
        raise ValueError(f"{caller} takes a Mesh3D: extrude a 2D cross-section by one layer")
    cell_data = _cell(mesh)
    _young, _poisson, shear, lame = _elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    alpha = _region_property(mesh, linear_expansion_coefficient, "linear_expansion_coefficient", positive=False,
                             elements=True)
    solutions = _unit_strain_solutions(cell_data, shear, lame)
    return (_elasticity_result_3d(cell_data, shear, lame, solutions),
            _expansion_result_3d(cell_data, shear, lame, alpha, solutions))


def _expansion_result_3d(cell_data, shear, lame, alpha, solutions):
    p, t, volume, cell, _reduce, weight, grads = cell_data
    solve, total, unit, tensor = solutions
    thermal = (3 * lame + 2 * shear) * alpha                      # stress of a held element per kelvin, Pa/K
    load = np.zeros((len(p), 3))
    np.add.at(load, t, (volume * thermal)[:, None, None] * grads)
    load = load.ravel()
    # the mean stress of the held cell is -held: the thermal load does work on the unit-strain solutions
    held = total.T @ load / cell
    expansion = np.linalg.solve((tensor + tensor.T) / 2, held)
    # the free cell: the strain `expansion` and the fluctuation of the thermal load, without mean stress
    warped = _zero_mean(solve(load[:, None]), weight, 1)[..., 0]
    moved = warped + (total @ expansion).reshape(len(p), 3)
    stress = _element_stress_3d(moved[t][..., None], grads, shear, lame)[0]
    stress[:, :3] -= thermal[:, None]
    return ThermalExpansionHomogenizationResult(linear_expansion_coefficient=expansion, elasticity_tensor=tensor,
                                                displacement=warped + unit @ expansion, stress=stress)
