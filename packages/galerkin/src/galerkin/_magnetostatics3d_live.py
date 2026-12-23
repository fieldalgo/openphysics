# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Derivatives of linear 3D magnetostatics with respect to permeability, current and wall field (JAX or PyTorch).

Internal: reached through ``magnetostatics3d.solve_magnetostatics_3d`` on its linear path (no
``magnetic_material``, no ``permanent_magnet``) when ``relative_permeability`` or ``current_density`` is a JAX
or PyTorch array, or when ``wall_vector_potential`` returns one. The ordinary NumPy solve on the numbers of
those inputs gives every number and every check (compatibility, gauge, the direct or ``"hx-pcg"`` path). One
more solve then attaches the derivative: the curl-curl matrix K(nu) with nu = 1/(mu0 mu_r) per tetrahedron
(``core.kernels.nedelec3d_curlcurl``), the load b(J) and the wall line integrals are formed in the inputs'
library on the fixed mesh, and a = a0 + delta with K delta = b - K a0 on the cotree edges, the tree edges held
(delta = 0) and the wall edges taking their live values, solved by ``core.solve`` (SciPy's sparse LU, the
adjoint for the derivative) whatever path the NumPy solve took. ``a`` equals the ordinary vector potential up
to rounding (on the ``"hx-pcg"`` path, the same up to the solver's tolerance, including its gradient part);
B = curl a, the energy a.K a / 2 and the source work b.a follow from it. ``stiffness`` stays the NumPy matrix.
"""
import numpy as np
from scipy.constants import mu_0

from . import _magnetostatics3d_common as common
from . import _mesh_holes3d
from .core import kernels
from .core import solve as core_solve
from .core.backend import is_live, lift, live_namespace, require_float64, scatter_add, to_numpy
from .core.checks import contains_live
from .core.sparse import CooMatrix
from .core.tets import tet_gradients


def wall_values(mesh, field):
    """The wall potential callable evaluated at the mesh nodes (used only to see whether it returns live values)."""
    return None if field is None else field(np.array(mesh.nodes, dtype=float))


def live_inputs(mesh, current_density, relative_permeability, wall_vector_potential):
    """The JAX or PyTorch arrays among the inputs this path differentiates (the wall callable is probed once)."""
    probe = wall_values(mesh, wall_vector_potential)
    return [v for v in (current_density, relative_permeability, probe) if contains_live(v)]


def _numbers(value):
    if is_live(value):
        out = to_numpy(value)
        return float(out) if out.shape == () else out
    return value


def _line_integrals(xp, space, field, edges):
    """int_e F . dl over ``edges`` in the inputs' library (the 6-point rule of _edge_line_integrals)."""
    p = space.mesh.nodes
    a, b = p[space.edges[edges, 0]], p[space.edges[edges, 1]]
    x, w = common.EDGE_LINE_GAUSS
    d = b - a
    total = xp.zeros(len(edges), dtype=xp.float64)
    for ti, wi in zip(0.5 * (x + 1.0), w):
        F = xp.reshape(lift(xp, field(a + ti * d), xp.float64), (len(edges), 3))
        total = total + 0.5 * float(wi) * xp.sum(F * lift(xp, d), axis=1)
    return total


def solve_magnetostatics_3d_live(mesh, *, solve, current_density, relative_permeability, flux_walls,
                                 wall_vector_potential, tree, space, solver, direct_fallback=True):
    """``magnetostatics3d.solve_magnetostatics_3d`` (linear path) with derivatives with respect to its live inputs.

    ``solve`` is the ordinary NumPy solve; it receives the numbers of every input and decides every check."""
    from .magnetostatics3d import Magnetostatics3DResult

    leaves = live_inputs(mesh, current_density, relative_permeability, wall_vector_potential)
    xp = live_namespace(*leaves)                 # JAX and PyTorch together: TypeError
    require_float64(xp, "solve_magnetostatics_3d")
    for leaf in leaves:
        dtype = str(leaf.dtype).removeprefix("torch.")
        if dtype != "float64":
            raise TypeError(f"solve_magnetostatics_3d: live inputs must be real float64, got {dtype}")
    numbers_wall = (None if wall_vector_potential is None
                    else (lambda p: np.asarray(_numbers(wall_vector_potential(p)), dtype=float)))
    base = solve(mesh, current_density=_numbers(current_density), relative_permeability=_numbers(relative_permeability),
                 flux_walls=flux_walls, wall_vector_potential=numbers_wall, tree=tree, space=space, solver=solver,
                 direct_fallback=direct_fallback)

    space, gauge = base.space, base.gauge
    T, E = mesh.num_tets, space.num_edges
    g, vol = tet_gradients(mesh)
    mur = xp.reshape(lift(xp, relative_permeability, xp.float64), (-1,))
    mur = mur * xp.ones(T, dtype=xp.float64) if mur.shape[0] == 1 else mur
    nu = 1.0 / (mu_0 * mur)
    local = kernels.nedelec3d_curlcurl(space, nu)                                    # (T, 6, 6) live
    te = space.tet_edges
    K = CooMatrix(np.repeat(te, 6, axis=1).ravel(), np.tile(te, (1, 6)).ravel(), xp.reshape(local, (-1,)), (E, E))

    J = lift(xp, current_density, xp.float64)
    single = len(J.shape) == 2
    J = xp.reshape(J, (T, 3, 1)) if single else J
    whitney = lift(xp, common.whitney_integrals(g, vol, space.signs))                        # (T, 6, 3)
    curls = lift(xp, common.curls(g, space.signs))                                          # (T, 6, 3)
    columns = J.shape[2]
    a0 = np.asarray(base.vector_potential, dtype=float).reshape(E, columns)
    walls, tree_edges = gauge.wall_edges, gauge.tree_edges
    # one edge per hole through the mesh; the NumPy solve has refused loads that link one
    extra_edges = np.setdiff1d(gauge.cotree_edges, _mesh_holes3d.regular_edges(space, gauge, {}))
    wall_live = (None if wall_vector_potential is None or not len(walls)
                 else _line_integrals(xp, space, wall_vector_potential, walls))
    midpoints, orders = np.asarray(mesh.nodes)[space.edges].mean(axis=1), []

    def order(pattern, free):                        # the free edges are the same in every column
        if not orders:
            orders.append(common.elimination_order(pattern, midpoints[free]))
        return orders[0]
    potentials, loads = [], []
    for k in range(columns):
        per_edge = xp.sum(whitney * J[:, None, :, k], axis=2)                           # (T, 6)
        b = scatter_add(xp, E, te.ravel(), xp.reshape(per_edge, (-1,)))
        held = {}
        if len(tree_edges):
            held[tuple(int(e) for e in tree_edges)] = np.zeros(len(tree_edges))
        if len(extra_edges):
            held[tuple(int(e) for e in extra_edges)] = np.zeros(len(extra_edges))
        if len(walls):
            wall = (wall_live if wall_live is not None else lift(xp, np.zeros(len(walls)), xp.float64))
            held[tuple(int(e) for e in walls)] = wall - lift(xp, a0[walls, k])
        u0 = lift(xp, a0[:, k])
        if common.rounding_dominates(base.reluctivity):              # K u0 from the flux density, as the NumPy solve does
            flux = xp.sum(u0[te][:, :, None]*curls, axis=1)*(nu*lift(xp, vol))[:, None]
            product = scatter_add(xp, E, te.ravel(), xp.reshape(xp.sum(curls*flux[:, None, :], axis=2), (-1,)))
        else:
            product = K.matvec(u0)
        delta = core_solve.solve_dirichlet([K], b - product, held, order=order)
        potentials.append(u0 + delta)
        loads.append(b)
    a = xp.stack(potentials, axis=1)
    b = xp.stack(loads, axis=1)
    B = xp.sum(a[te][:, :, None, :] * curls[:, :, :, None], axis=1)                 # (T, 3, k)
    if common.rounding_dominates(base.reluctivity):                                    # from B, as in the NumPy solve
        energy = 0.5 * xp.sum((nu*lift(xp, vol))[:, None]*xp.sum(B*B, axis=1), axis=0)
    else:
        Ka = xp.stack([K.matvec(a[:, k]) for k in range(columns)], axis=1)
        energy = 0.5 * xp.sum(a * Ka, axis=0)
    work = xp.sum(b * a, axis=0)
    extra = dict(remanent_flux_density=base.remanent_flux_density, reluctivity=nu, current_density=current_density,
                 magnet_load=base.magnet_load, solver_info=base.solver_info)
    if single:
        return Magnetostatics3DResult(mesh, space, gauge, a[:, 0], B[:, :, 0], b[:, 0], base.stiffness, energy[0],
                                      work[0], base.compatibility, **extra)
    return Magnetostatics3DResult(mesh, space, gauge, a, B, b, base.stiffness, energy, work, base.compatibility, **extra)
