# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady heat conduction with quadratic (P2) triangles, straight-sided or curved (isoparametric).

Internal module, SI units: the ``element_order=2`` body of galerkin.thermal.solve_steady_heat, which
validates the public arguments, refuses what P2 does not support and builds the result.

-div(k grad T) = Q with prescribed temperatures, an outward heat flux g and convection h (T - ambient)
on tagged exterior edges (the outward form of galerkin.thermal). The unknowns are the nodes and one per
mesh edge (galerkin._p2_geometry); every triangle uses its quadratic map, which is affine for a
straight-sided one. Element integrals use the 6 x 6 Gauss-Duffy rule at the mapped points (the 2 pi r
measure inside when axisymmetric), edge integrals the 6-point rule of galerkin._p2_boundary along the
quadratic edge. NumPy values only.
"""
import numpy as np
from scipy.sparse import coo_array
from scipy.sparse.linalg import splu

from .core.loads import ElementSource
from .core.quadrature import triangle_product_rule
from .core.triangles import triangle_geometry
from .materials import is_per_region, region_property
from ._electrostatics_p2 import lump
from ._p2_boundary import check_repeats, dof_points, edge_rule, held, numbers, sample, split_keys
from ._p2_geometry import basis, curve, element_nodes, iso_geometry, measure, space

CENTROID = np.full((1, 3), 1/3)


def _per_cell(mesh, value, name, positive):
    """(T,) values of a scalar or {region: value} property."""
    cells = len(mesh.triangles)
    if is_per_region(value):
        out = np.asarray(region_property(mesh, value, name, positive=positive), dtype=float)
        return np.broadcast_to(out, (cells,)).astype(float)
    number = numbers(value, name)
    if number.shape != () or not np.isfinite(number):
        raise ValueError(f"{name} must be a finite scalar or a {{region name: value}} mapping")
    if positive and not number > 0:
        raise ValueError(f"{name} must be a finite scalar > 0")
    return np.full(cells, float(number))


def _matrix(cells, local, size):
    rows = np.repeat(cells, cells.shape[1], axis=1).ravel()
    cols = np.tile(cells, (1, cells.shape[1])).ravel()
    return coo_array((local.ravel(), (rows, cols)), shape=(size, size)).tocsr()


def _vector(dofs, local, size):
    out = np.zeros(size)
    np.add.at(out, dofs.ravel(), local.ravel())
    return out


def solve(mesh, *, conductivity, prescribed, heat_source, outward_flux, convection, axisymmetric, curved_edges):
    """The P2 temperature and heat rates. Returns a dict of the result fields (heat rates by their
    planar/axisymmetric-neutral names) for galerkin.thermal to build its result class."""
    _, _, _, _, count, labels = triangle_geometry(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    if axisymmetric and np.any(nodes[:, 0] < 0):
        raise ValueError("axisymmetric radius r must be nonnegative")
    sp = curve(space(mesh), mesh, curved_edges)
    X = element_nodes(mesh, sp, sp.moved or {})
    points_of = dof_points(mesh, sp)
    # Essential data: node keys and tag keys, then the edges between held nodes.
    node_keys, tag_keys = split_keys(prescribed, "prescribed_temperature", "scalar")
    node_values = {}
    for node, value in node_keys.items():
        if isinstance(node, (bool, np.bool_)) or not isinstance(node, (int, np.integer)):
            raise ValueError("prescribed_temperature node indices must be integers")
        if not 0 <= node < len(nodes):
            raise ValueError(f"prescribed_temperature node {node} is outside the mesh's {len(nodes)} nodes")
        number = numbers(value, "prescribed_temperature value")
        if number.shape != ():
            raise ValueError("prescribed_temperature values must be scalar")
        node_values[int(node)] = float(number)
    repeats = []
    fixed = held(mesh, sp, points_of, node_values, tag_keys, "prescribed_temperature", repeats)
    check_repeats(repeats, fixed.values())
    if axisymmetric and fixed:
        node_fixed = [d for d in fixed if d < sp.nodes]
        if node_fixed and np.all(nodes[node_fixed, 0] == 0):
            raise ValueError("prescribed_temperature on the symmetry axis alone is not permitted")
    # Volume: stiffness and source at the mapped quadrature points.
    k = _per_cell(mesh, conductivity, "thermal_conductivity", positive=True)
    bary, weights = triangle_product_rule()
    qpoints, grad, det = iso_geometry(X, bary)
    w = weights[None, :]*det/2*measure(qpoints, axisymmetric)                       # (T, Q)
    stiffness = _matrix(sp.cells, k[:, None, None]*np.einsum("tq,tqid,tqjd->tij", w, grad, grad), sp.size)
    phi = basis(bary)                                                                 # (Q, 6)
    if isinstance(heat_source, ElementSource):
        density = np.asarray(heat_source.values, dtype=float)[:, None]*np.ones_like(w)
    elif is_per_region(heat_source):
        density = np.asarray(region_property(mesh, heat_source, "heat_source_density"), dtype=float)
        density = np.broadcast_to(density, (len(w),))[:, None]*np.ones_like(w)
    elif callable(heat_source):
        values = numbers(heat_source(qpoints.reshape(-1, 2).copy()), "heat_source_density callback")
        if values.shape != (qpoints.shape[0]*qpoints.shape[1],):
            raise ValueError("heat_source_density callback must return exactly shape (Q,)")
        density = values.reshape(w.shape)
    else:
        number = numbers(heat_source, "heat_source_density")
        if number.shape != ():
            raise ValueError("constant heat_source_density must be scalar")
        density = np.full(w.shape, float(number))
    if not np.all(np.isfinite(density)):
        raise ValueError("heat_source_density must be finite")
    generated = _vector(sp.cells, np.einsum("tq,tq,qi->ti", w, density, phi), sp.size)
    # Edges: outward flux G, convection matrix H and ambient load B.
    selected = [*((tag, ("flux", v)) for tag, v in (outward_flux or {}).items()),
                *((tag, ("convection", v)) for tag, v in (convection or {}).items())]
    rules, shape = edge_rule(mesh, sp, points_of, selected, "heat boundary data", axisymmetric)
    G, B = np.zeros(sp.size), np.zeros(sp.size)
    H_rows, H_cols, H_vals = [], [], []
    supported = np.zeros(count, dtype=bool)
    dof_labels = np.concatenate([labels, labels[sp.edges[:, 0]]])
    for tag, (kind, value), dofs, points, normals, weights_e in rules:
        if any(int(a) in fixed and int(b) in fixed for a, b in dofs[:, :2]):
            raise ValueError(f"{'inward_heat_flux' if kind == 'flux' else 'convection'} on tag {tag!r} "
                             "overlaps an edge whose two nodes are both in prescribed_temperature")
        if kind == "flux":
            g = sample(value, points, normals, f"inward_heat_flux[{tag!r}]")
            np.add.at(G, dofs.ravel(), np.einsum("eq,eq,kq->ek", weights_e, g, shape).ravel())
            continue
        if not isinstance(value, (tuple, list)) or len(value) != 2:
            raise ValueError(f"convection[{tag!r}] must be a pair (heat_transfer_coefficient, ambient_temperature)")
        h = sample(value[0], points, normals, f"convection[{tag!r}] heat_transfer_coefficient")
        ambient = sample(value[1], points, normals, f"convection[{tag!r}] ambient_temperature")
        if np.any(h < 0):
            raise ValueError(f"convection[{tag!r}] heat_transfer_coefficient must be nonnegative")
        if axisymmetric and np.any((h != 0) & (points[..., 0] == 0)):
            raise ValueError("a nonzero convection heat_transfer_coefficient on the symmetry axis is not permitted")
        local = np.einsum("eq,eq,kq,lq->ekl", weights_e, h, shape, shape)
        H_rows.append(np.repeat(dofs, 3, axis=1).ravel())
        H_cols.append(np.tile(dofs, (1, 3)).ravel())
        H_vals.append(local.ravel())
        np.add.at(B, dofs.ravel(), np.einsum("eq,eq,eq,kq->ek", weights_e, h, ambient, shape).ravel())
        positive = np.any(h > 0, axis=1)
        supported[np.unique(dof_labels[dofs[positive].ravel()])] = True
    H = coo_array((np.concatenate(H_vals) if H_vals else np.zeros(0),
                   (np.concatenate(H_rows) if H_rows else np.zeros(0, int),
                    np.concatenate(H_cols) if H_cols else np.zeros(0, int))), shape=(sp.size, sp.size)).tocsr()
    for dof in fixed:
        supported[dof_labels[dof]] = True
    missing = np.flatnonzero(~supported)
    if len(missing):
        raise ValueError("each connected component requires prescribed_temperature or a positive convection "
                         f"heat_transfer_coefficient; missing {missing.tolist()}")
    # Solve on the free unknowns.
    system = (stiffness + H).tocsr()
    applied = generated + B - G
    if not all(np.all(np.isfinite(a)) for a in (system.data, applied)):
        raise ValueError("assembled heat system exceeds floating-point range")
    held_dofs = np.array(sorted(fixed), dtype=int)
    temperature = np.zeros(sp.size)
    temperature[held_dofs] = [fixed[d] for d in held_dofs]
    free = np.setdiff1d(np.arange(sp.size), held_dofs)
    rhs = applied - system @ temperature
    try:
        temperature[free] = splu(system[free][:, free].tocsc()).solve(rhs[free])
    except RuntimeError as exc:
        raise ValueError("singular or ill-conditioned constrained heat system") from exc
    residual = system @ temperature - applied
    scale = max(np.abs(applied).max(initial=0.0), np.abs(system).max()*np.abs(temperature).max(), 1e-300)
    if not np.all(np.isfinite(temperature)) or np.abs(residual[free]).max(initial=0.0) > 1e-9*scale:
        raise ValueError("singular or ill-conditioned constrained heat system")
    reaction = np.zeros(sp.size)
    reaction[held_dofs] = residual[held_dofs]
    # The flux at each triangle's (mapped) centroid.
    grad_c = iso_geometry(X, CENTROID)[1][:, 0]                                      # (T, 6, 2)
    flux = -k[:, None]*np.einsum("tid,ti->td", grad_c, temperature[sp.cells])
    convective = H @ temperature - B
    return {
        "temperature": temperature[:sp.nodes].copy(),
        "heat_flux": flux,
        "generated": lump(sp, generated),
        "reaction": lump(sp, reaction),
        "residual": lump(sp, residual),
        "outward_prescribed": lump(sp, G),
        "ambient_convective": lump(sp, B),
        "outward_convective": lump(sp, convective),
        "applied": lump(sp, applied),
        "full_temperature": temperature,
    }
