# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``element_order=2`` of ``galerkin.electrostatics3d.capacitance_matrix_3d``: quadratic (P2, 10-node) tetrahedra.

Internal module, consistent units (SI), kernel convention (exp(+i omega t)) for a complex permittivity.

The space is ``galerkin.QuadraticMesh3D`` (the mesh nodes, then one node per mesh edge at its midpoint) on the
straight-sided P1 mesh; the element stiffness is the one of ``galerkin._thermal3d_p2`` (``unit_stiffness``, exact for a
permittivity constant on each tetrahedron) times ``eps0 eps_r``.

Held nodes. Conductors and the ground are node sets of the P1 mesh, as for ``element_order=1``. A vertex keeps the
potential of the set that holds it; the midpoint of an edge whose two endpoints are held by the same set takes that
set's potential too. That is the potential P1 gives the edge (constant along it), so the P1 space with its held values
is a subspace of this one: ``C`` of order 2 is at most the one of order 1 on the same mesh (a real permittivity), and
nothing is inferred beyond what P1 already implies. An edge between two different sets keeps its midpoint free.

Each column is solved as in the P1 path: the direct solve factors the free block (a symmetric ordering for a real
permittivity) and adds one correction from the residual of the potential differences; ``solver="amg-pcg"`` runs
``galerkin._electrostatics3d_iterate.solve`` on this matrix. Charges are the reactions summed over each conductor's held
nodes. The energy route sums ``V_i^T K_e V_j`` over the element matrices, which reads neither the assembled matrix nor
the reactions; it must agree with the charges to ``ROUTE_TOLERANCE`` of the largest entry.
"""
import warnings

import numpy as np
from scipy.constants import epsilon_0
from scipy.sparse.csgraph import connected_components

from . import _electrostatics3d_iterate as _iterate
from . import _electrostatics_common as common
from . import _thermal3d_p2 as _p2
from ._potential_differences import edge_differences, flux
from .core.solve import scipy_solve_dirichlet
from .quadratic_mesh3d import QuadraticMesh3D

ORDERS = (1, 2)


def require(element_order, shared_factor):
    """Check ``element_order`` of a public call; order 2 does not take a ``shared_factor`` yet."""
    if isinstance(element_order, (bool, np.bool_)) or not isinstance(element_order, (int, np.integer)):
        raise TypeError(f"element_order must be the integer 1 or 2, got {element_order!r}")
    if int(element_order) not in ORDERS:
        raise ValueError(f"element_order must be 1 (linear) or 2 (quadratic tetrahedra), got {element_order!r}")
    if int(element_order) == 2 and shared_factor is not None:
        raise ValueError("shared_factor is not available with element_order=2; leave it out")
    return int(element_order)


def held_nodes(quad, sets):
    """``{name: (sorted node ids of the quadratic space, volts)}``: each set's vertices and the midpoints of the edges
    whose two endpoints it holds."""
    n = quad.linear_mesh.num_nodes
    owner = np.full(n, -1)
    names = list(sets)
    for index, name in enumerate(names):
        owner[sets[name][0]] = index
    a, b = owner[quad.edges[:, 0]], owner[quad.edges[:, 1]]
    same = (a >= 0) & (a == b)
    out = {}
    for index, name in enumerate(names):
        vertices, volts = sets[name]
        midpoints = n + np.flatnonzero(same & (a == index))
        out[name] = (np.concatenate([np.asarray(vertices, dtype=np.int64), midpoints.astype(np.int64)]), volts)
    return out


def element_matrices(mesh, eps_r):
    """(T, 10, 10) ``int eps0 eps_r grad phi_i . grad phi_j`` per tetrahedron."""
    return _p2.unit_stiffness(mesh) * (epsilon_0 * eps_r)[:, None, None]


def _column(K, held, parts, cache, solver, direct_fallback):
    """``(potential, residual)`` of one excitation; ``held`` is ``{(node,): volts}``."""
    load = np.zeros(K.shape[0])
    increment = correction = None
    if solver == "amg-pcg":
        key = tuple(sorted(node for (node,) in held))
        given_up = cache.setdefault("given up", {})
        if key not in given_up:
            increment, correction, info = _iterate.solve(K, load, held, cache.setdefault("hierarchies", {}), parts)
            if increment is None:
                where = (f'solver="amg-pcg" was not accepted on {K.shape[0] - len(held):,} unknowns of the '
                         f'quadratic space: {info["reason"]}')
                if not direct_fallback:
                    raise ValueError(f"{where}; direct_fallback is off, so nothing was factored")
                warnings.warn(f"{where}; solved by the direct factorization instead", RuntimeWarning, stacklevel=5)
                given_up[key] = info
    if increment is None:
        try:
            factors = cache.setdefault("factors", {})
            real = K.dtype.kind == "f"
            increment = scipy_solve_dirichlet(K, load.astype(K.dtype), held, factor=True, cache=factors, spd=real)
            differences = edge_differences(K, increment)
            correction = scipy_solve_dirichlet(K, load - flux(K, differences), dict.fromkeys(held, 0.0),
                                               factor=True, cache=factors, spd=real)
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned electrostatic system") from exc
    differences = edge_differences(K, increment) + edge_differences(K, correction)
    residual = flux(K, differences) - load
    potential = increment + correction
    if not np.all(np.isfinite(potential)) or not np.all(np.isfinite(residual)):
        raise ValueError("nonfinite electrostatic solution or residual")
    if any(potential[node] != value for (node,), value in held.items()):
        raise ValueError("electrostatic solve moved a prescribed potential")
    fixed = np.array(sorted(node for (node,) in held), dtype=int)
    free = np.setdiff1d(np.arange(K.shape[0]), fixed)
    if not _iterate.residual_excess(K, load, differences, residual, free, parts) <= _iterate.RESIDUAL:
        raise ValueError("electrostatic solve failed the normalized free residual tolerance")
    return potential, residual


def capacitance_matrix(mesh, *, eps_r, conductors, ground, solver, direct_fallback):
    """The raw (unsymmetrised, kernel-convention) charge matrix of ``capacitance_matrix_3d`` with quadratic tetrahedra,
    after the route check; the caller symmetrises and converts."""
    quad = QuadraticMesh3D.from_mesh(mesh)
    n = mesh.num_nodes
    names = list(conductors)
    sets = common.conductors({name: (nodes, 0.0) for name, nodes in conductors.items()}, ground, n)
    held = held_nodes(quad, sets)
    local = element_matrices(mesh, eps_r)
    K = _p2.assemble(quad, local).tocsr()
    K.sum_duplicates()
    if not np.all(np.isfinite(K.data)):
        raise ValueError("assembled electrostatic stiffness exceeds floating-point range")
    count, parts = connected_components(K, directed=False)
    anchored = np.zeros(count, dtype=bool)
    for nodes, _ in held.values():
        anchored[parts[nodes]] = True
    if not np.all(anchored):
        raise ValueError("every connected part of the mesh needs a conductor or ground node with element_order=2 "
                         "(a reference potential is not available here)")
    cache = {}
    potentials, charges = [], []
    for excited in names:
        bc = {}
        for name, (nodes, _) in held.items():
            volts = 1.0 if name == excited else 0.0
            bc.update({(int(node),): volts for node in nodes})
        potential, residual = _column(K, bc, parts, cache, solver, direct_fallback)
        potentials.append(potential)
        charges.append([residual[held[name][0]].sum() for name in names])
    V = np.stack(potentials, axis=1)                                     # (N, k)
    element = V[quad.tets]                                               # (T, 10, k)
    energy = np.einsum("tik,tij,tjl->kl", element, local, element)
    charge = np.array(charges).T                                         # (i: conductor, j: excitation)
    scale = max(np.max(np.abs(charge)), np.finfo(float).tiny)
    if np.max(np.abs(energy - charge)) > common.ROUTE_TOLERANCE * scale:
        raise ValueError("capacitance energy and charge routes disagree beyond 1e-10 of the largest entry")
    if not np.all(np.isfinite(charge)):
        raise ValueError("electrostatic charges exceed floating-point range")
    return charge
