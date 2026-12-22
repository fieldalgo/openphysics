# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A uniform applied magnetic flux density for the time-harmonic 2D and axisymmetric eddy-current solvers.

Internal module, consistent units: not part of galerkin's public API. galerkin.eddy_current and
galerkin.eddy_current_axisymmetric call it only when ``applied_magnetic_flux_density`` is given.

The applied field is given through its vector potential on the flux walls,

    A_z = B_x y - B_y x   (planar),        A_phi = B_z r / 2   (axisymmetric),

both linear in the coordinates and so exact in every element used here. Everything is in the kernel
convention exp(+i omega t). See docs/packages/galerkin/eddy_current.md for the formulation.
"""
import numpy as np
from scipy.sparse.linalg import splu

from .core.backend import is_live
from .core.triangles import edge_table
from ._conventions import to_kernel
from ._public import refuse_text

NAME = "applied_magnetic_flux_density"
# |B . t| above this fraction of |B| on a natural edge is a tangential applied field (rounded coordinates pass)
TANGENTIAL_TOLERANCE = 1e-9
# Largest |mu_r - 1| of an element on a flux wall. It admits air (4e-7), water, copper and aluminium (2e-5); a half-space
# with mu_r = 1 + 1e-4 up to the wall changes the loss of bars below it by at most 1e-4.
PERMEABILITY_TOLERANCE = 1e-4


def components(value, axisymmetric):
    """The two finite components in T, in the kernel convention."""
    refuse_text(NAME, value)
    if is_live(value) or (isinstance(value, (tuple, list)) and any(is_live(v) for v in value)):
        raise TypeError(f"{NAME}: NumPy values only")
    pair = "(B_r, B_z)" if axisymmetric else "(B_x, B_y)"
    message = f"{NAME} must be two finite real or complex numbers {pair} in T"
    if isinstance(value, (tuple, list)) and any(isinstance(v, (bool, np.bool_)) for v in value):
        raise ValueError(message)
    try:
        array = np.asarray(value)
    except ValueError:
        raise ValueError(message) from None
    if array.shape != (2,) or array.dtype.kind not in "iufc" or not np.all(np.isfinite(array)):
        raise ValueError(message)
    if axisymmetric and array[0] != 0:
        raise ValueError(f"{NAME}: B_r must be 0; a uniform axisymmetric field is axial")
    return to_kernel(array.astype(complex))


def _check(mesh, fixed, walls, field, carrying, element, mu_r, edge_dof, axisymmetric):
    """Refuse a wall inside the mesh, a conductor or magnetic material on a wall and a natural edge with a tangential
    applied field."""
    nodes, triangles = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    edges, counts, _ = edge_table(triangles, len(nodes))
    exterior = edges[counts == 1]
    outside = np.zeros(len(nodes), dtype=bool)
    outside[exterior] = True
    wall = np.zeros(len(nodes), dtype=bool)
    wall[walls[walls < len(nodes)]] = True
    if np.any(wall & ~outside):
        raise ValueError(f"with {NAME} every flux wall must lie on the exterior boundary of the mesh")
    if np.any(wall[triangles[carrying]]):
        raise ValueError(f"with {NAME} {element} must not touch a flux wall, which carries the applied field's "
                         "potential: move the wall away from it")
    magnetic = wall[triangles].any(axis=1) & (np.abs(mu_r - 1) > PERMEABILITY_TOLERANCE)
    if np.any(magnetic):
        where = f"relative_permeability up to {mu_r[magnetic].max():g}"
        if mesh.regions is not None and mesh.region_names is not None:
            found = np.unique(np.asarray(mesh.regions)[magnetic])
            where = f"region {', '.join(repr(mesh.region_names[k]) for k in found)}, {where}"
        raise ValueError(f"with {NAME} magnetic material ({where}) must not touch a flux wall: the wall carries the "
                         "potential of the field in vacuum, and the result would depend on where the wall is. Surround "
                         "the material with air and move the wall away from it")
    held = np.zeros(max(int(fixed.max(initial=0)) + 1, len(nodes)), dtype=bool)
    held[fixed] = True
    on_wall = held[exterior].all(axis=1)
    if edge_dof is not None and np.any(on_wall):
        dofs = np.array([edge_dof[(int(a), int(b))] for a, b in exterior[on_wall]])
        on_wall[on_wall] = np.isin(dofs, fixed)
    natural = exterior[~on_wall]
    along = nodes[natural[:, 1]] - nodes[natural[:, 0]]
    tangential = np.abs(along @ field) > TANGENTIAL_TOLERANCE * np.linalg.norm(field) * np.hypot(*along.T)
    if np.any(tangential):
        x, y = nodes[natural[tangential][0]].mean(axis=0)
        raise ValueError(f"{np.count_nonzero(tangential)} exterior edges that are not flux walls, the first at "
                         f"({x:.6g}, {y:.6g}) m, are not normal to {NAME}: zero tangential H there contradicts the "
                         "applied field. Make them flux walls"
                         + (" (only planes z = constant may stay natural)" if axisymmetric else
                            ", or keep them natural only on symmetry planes normal to the field"))


def _lift(matrix, free, walls, potential):
    """The free-node load -S_fw A_w of the wall values and the vector holding them."""
    a = np.zeros(matrix.shape[0], dtype=complex)
    a[walls] = potential[walls]
    return a, np.ascontiguousarray(-(matrix[free][:, walls] @ a[walls]))


def solve_planar(problem, omega, current, field):
    """Nodal A, conductor fields E and recovered currents of ``current`` (n_c,) and the applied field together:

    S_ff A_f = Q_f E - S_fw A_w,   D E - i omega Q^T A = I,   S = K + i omega M."""
    mesh, space, walls, free = problem.mesh, problem.space, problem.fixed, problem.free
    _check(mesh, walls, walls, field, problem.labels >= 0, "a conductor", problem.mu_r,
           None if space is None else space.edge_dof, False)
    points = np.asarray(mesh.nodes, dtype=float)
    if space is not None:
        points = np.concatenate([points, points[space.edges].mean(axis=1)])
        for dof, point in (space.moved or {}).items():
            points[dof] = point
    potential = field[0] * points[:, 1] - field[1] * points[:, 0]
    load, conductance = problem.load, problem.conductance
    matrix = (problem.stiffness + 1j * omega * problem.mass).tocsr()
    a, wall_load = _lift(matrix, free, walls, potential)
    factor = splu(matrix[free][:, free].tocsc())
    if omega == 0:
        e = current / conductance
        a[free] = factor.solve(load[free] @ e + wall_load)
    else:
        q = load[free]
        response, driven = factor.solve(np.ascontiguousarray(q.astype(complex))), factor.solve(wall_load)
        admittance = np.diag(conductance).astype(complex) - 1j * omega * (q.T @ response)
        e = np.linalg.solve(admittance, current + 1j * omega * (q.T @ driven))
        a[free] = driven + response @ e
    return a, e, conductance * e - 1j * omega * (load.T @ a)


def solve_axisymmetric(problem, omega, field):
    """Nodal A_phi of the applied field alone (no coil current)."""
    system, free = problem.system, problem.free
    nodes = np.asarray(system.nodes, dtype=float)
    fixed = np.asarray(system.fixed, dtype=int)
    walls = fixed[nodes[fixed, 0] > 0]
    if not len(walls):
        raise ValueError(f"{NAME} needs a flux wall (prescribed_magnetic_vector_potential, {{tag: 0.0}}) that "
                         "carries it")
    _check(problem.mesh, fixed, walls, field, problem.sigma > 0, "a conducting region", problem.mu_r, None,
           True)
    matrix = (system.K + 1j * omega * problem.mass).tocsr()
    a, wall_load = _lift(matrix, free, walls, 0.5 * field[1] * nodes[:, 0])
    a[free] = splu(matrix[free][:, free].tocsc()).solve(wall_load)
    return a
