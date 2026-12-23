# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Plane strain or plane stress elasticity with quadratic (P2) triangles, straight-sided or curved.

Internal module, SI units: the ``element_order=2`` body of galerkin.elasticity.solve_elasticity, which
validates the public arguments, refuses what P2 does not support and builds the result.

-div(sigma) = f with prescribed displacement components, boundary traction and a body force. The
unknowns are two displacement components at the nodes and at one point per mesh edge
(galerkin._p2_geometry), numbered 2*unknown + component; every triangle uses its quadratic map. Element
integrals use the 6 x 6 Gauss-Duffy rule at the mapped points, traction the 6-point rule of
galerkin._p2_boundary along the quadratic edge. NumPy values only.
"""
import numpy as np
from scipy.sparse import coo_array
from scipy.sparse.linalg import splu

from .core.quadrature import triangle_product_rule
from .core.triangles import triangle_geometry
from ._electrostatics_p2 import lump
from ._mechanics_kernels import constitutive, element_materials
from ._p2_boundary import check_repeats, dof_points, edge_rule, held, numbers, sample, split_keys
from ._p2_geometry import basis, curve, element_nodes, iso_geometry, space

CENTROID = np.full((1, 3), 1/3)


def _strain_matrix(grad):
    """(..., 3, 12) engineering strain [exx, eyy, gamma_xy] of the 12 element unknowns (2*local + component)
    from basis gradients (..., 6, 2)."""
    shape = grad.shape[:-2]
    B = np.zeros((*shape, 3, 12))
    B[..., 0, 0::2] = grad[..., 0]
    B[..., 1, 1::2] = grad[..., 1]
    B[..., 2, 0::2] = grad[..., 1]
    B[..., 2, 1::2] = grad[..., 0]
    return B


def _rigid_check(points, fixed, labels_of, count):
    """Every connected component held against its three planar rigid motions."""
    keys = np.array(sorted(fixed), dtype=int)
    for c in range(count):
        local = keys[labels_of[keys//2] == c]
        mine = points[labels_of == c]
        xy = points[local//2] - mine.mean(axis=0)
        xy = xy/max(np.ptp(mine, axis=0).max(), 1e-300)
        rigid = np.column_stack([local % 2 == 0, local % 2 == 1, np.where(local % 2 == 0, -xy[:, 1], xy[:, 0])])
        if len(local) < 3 or np.linalg.matrix_rank(rigid, tol=1e-10) < 3:
            raise ValueError(f"insufficient Dirichlet constraints: rigid modes in component {c}")


def solve(mesh, *, youngs_modulus, poisson_ratio, plane, prescribed, body_force, traction, curved_edges):
    """The P2 displacement, strain, stress and nodal forces: a dict of the result fields."""
    _, _, _, boundary, count, labels = triangle_geometry(mesh, counterclockwise=False)
    sp = curve(space(mesh), mesh, curved_edges)
    X = element_nodes(mesh, sp, sp.moved or {})
    points_of = dof_points(mesh, sp)
    n_dofs = 2*sp.size
    # Essential data per component: node keys (exterior nodes) and tag keys.
    node_keys, tag_keys = split_keys(prescribed, "prescribed_displacement", "vector")
    per_component = [({}, []), ({}, [])]
    for key, value in node_keys.items():
        if (not isinstance(key, tuple) or len(key) != 2
                or any(isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer)) for k in key)):
            raise ValueError("prescribed_displacement keys must be (node, component) or (tag, component) tuples")
        node, component = key
        if not 0 <= node < sp.nodes or component not in (0, 1):
            raise ValueError("prescribed_displacement node/component index out of range")
        if node not in boundary:
            raise ValueError("prescribed_displacement nodes must lie on the exterior mesh boundary")
        number = numbers(value, "prescribed_displacement value")
        if number.shape != () or not np.isfinite(number):
            raise ValueError("each prescribed displacement must be a finite scalar")
        per_component[component][0][int(node)] = float(number)
    for (tag, component), value in tag_keys:
        if isinstance(component, (bool, np.bool_)) or component not in (0, 1):
            raise ValueError(f"prescribed_displacement[{(tag, component)!r}]: the component must be 0 or 1")
        per_component[component][1].append((tag, value))
    fixed, repeats = {}, []
    for component, (node_values, tags) in enumerate(per_component):
        for dof, value in held(mesh, sp, points_of, node_values, tags,
                               f"prescribed_displacement component {component}", repeats).items():
            fixed[2*dof + component] = value
    check_repeats(repeats, fixed.values())
    dof_labels = np.concatenate([labels, labels[sp.edges[:, 0]]])
    _rigid_check(points_of, fixed, dof_labels, count)
    # Volume: stiffness and body force at the mapped quadrature points.
    e, nu = element_materials(mesh, youngs_modulus, poisson_ratio)
    e, nu = numbers(e, "youngs_modulus"), numbers(nu, "poisson_ratio")
    D = constitutive(np, e, nu, plane)                                              # (3, 3) or (T, 3, 3)
    if not np.all(np.isfinite(D)):
        raise ValueError("constitutive parameters exceed floating-point range")
    D = np.broadcast_to(D, (len(sp.cells), 3, 3))
    bary, weights = triangle_product_rule()
    qpoints, grad, det = iso_geometry(X, bary)
    w = weights[None, :]*det/2                                                      # (T, Q)
    B = _strain_matrix(grad)                                                        # (T, Q, 3, 12)
    local = np.einsum("tq,tqai,tab,tqbj->tij", w, B, D, B)
    cells = (2*sp.cells[:, :, None] + np.arange(2)[None, None, :]).reshape(len(sp.cells), 12)
    if not np.all(np.isfinite(local)):
        raise ValueError("element stiffness exceeds floating-point range")
    rows = np.repeat(cells, 12, axis=1).ravel()
    cols = np.tile(cells, (1, 12)).ravel()
    stiffness = coo_array((local.ravel(), (rows, cols)), shape=(n_dofs, n_dofs)).tocsr()
    if callable(body_force):
        force = numbers(body_force(qpoints.reshape(-1, 2).copy()), "body_force_density")
        if force.shape != (qpoints.shape[0]*qpoints.shape[1], 2):
            raise ValueError("body_force_density callable must return shape (Q, 2)")
        force = force.reshape(qpoints.shape)
    else:
        force = numbers(body_force, "body_force_density")
        if force.shape != (2,):
            raise ValueError("constant body_force_density must have shape (2,)")
        force = np.broadcast_to(force, qpoints.shape)
    if not np.all(np.isfinite(force)):
        raise ValueError("body_force_density must be finite")
    phi = basis(bary)
    body = np.zeros(n_dofs)
    np.add.at(body, cells.ravel(), np.einsum("tq,qi,tqd->tid", w, phi, force).reshape(len(cells), 12).ravel())
    # Traction along the quadratic edges.
    line = np.zeros(n_dofs)
    if traction is not None:
        if not hasattr(traction, "items"):
            raise ValueError("traction must map boundary edge tags to vectors or callables")
        rules, shape = edge_rule(mesh, sp, points_of, list(traction.items()), "traction", False)
        for tag, value, dofs, points, normals, weights_e in rules:
            t = sample(value, points, normals, f"traction[{tag!r}]", components=2)
            local_t = np.einsum("eq,eqd,kq->ekd", weights_e, t, shape)                # (E, 3, 2)
            np.add.at(line, (2*dofs[:, :, None] + np.arange(2)).ravel(), local_t.ravel())
    load = body + line
    if not np.all(np.isfinite(load)):
        raise ValueError("total body and traction load exceeds floating-point range")
    # Solve on the free unknowns.
    held_dofs = np.array(sorted(fixed), dtype=int)
    u = np.zeros(n_dofs)
    u[held_dofs] = [fixed[d] for d in held_dofs]
    free = np.setdiff1d(np.arange(n_dofs), held_dofs)
    rhs = load - stiffness @ u
    try:
        u[free] = splu(stiffness[free][:, free].tocsc()).solve(rhs[free])
    except RuntimeError as exc:
        raise ValueError("singular or ill-conditioned constrained elasticity system") from exc
    residual = stiffness @ u - load
    scale = max(np.linalg.norm(abs(stiffness) @ abs(u) + abs(load), np.inf), np.finfo(float).tiny)
    if not np.all(np.isfinite(u)) or np.abs(residual[free]).max(initial=0.0) > 1e-9*scale:
        raise ValueError("constrained elasticity solve failed its residual tolerance")
    reaction = np.zeros(n_dofs)
    reaction[held_dofs] = residual[held_dofs]
    # Strain and stress at each triangle's (mapped) centroid.
    grad_c = iso_geometry(X, CENTROID)[1][:, 0]                                    # (T, 6, 2)
    strain = np.einsum("tai,ti->ta", _strain_matrix(grad_c), u[cells])
    stress = np.einsum("tab,tb->ta", D, strain)
    if not np.all(np.isfinite(strain)) or not np.all(np.isfinite(stress)):
        raise ValueError("computed strain/stress exceeds floating-point range")

    def nodal(vector):
        pairs = vector.reshape(-1, 2)
        return np.column_stack([lump(sp, pairs[:, 0]), lump(sp, pairs[:, 1])])
    return {"displacement": u.reshape(-1, 2)[:sp.nodes].copy(), "strain": strain, "stress": stress,
            "applied": nodal(load), "reaction": nodal(reaction), "residual": nodal(residual),
            "full_displacement": u.reshape(-1, 2)}
