# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Second-order (ten-node) solves on a mesh-level ``Mesh3D``, for Studio's CAD studies.

The straight-sided ten-node mesh of a four-node one (``quadratic_mesh3d``), and the ten-node counterparts of
``solve_linear_elastic3d`` and ``solve_steady_heat3d`` through galerkin's public solvers. Units are SI.
"""
import numpy as np

from .structure3d import _check_supports


def quadratic_mesh3d(mesh):
    """galerkin's ``QuadraticMesh3D`` of ``mesh``: its vertices, then the midpoint of each edge."""
    from galerkin import QuadraticMesh3D
    return QuadraticMesh3D.from_mesh(mesh)


def curved_mesh3d(quadratic, edge_nodes):
    """galerkin's ``CurvedMesh3D``: ``quadratic`` (``quadratic_mesh3d``) with its edge nodes at ``edge_nodes`` (E, 3)
    in place of the midpoints; ``ValueError`` where an element is not proved free of folds."""
    from galerkin import CurvedMesh3D
    return CurvedMesh3D(quadratic, edge_nodes)


def factor_entries_estimate_p2(num_nodes, tets, held_nodes):
    """An estimate of the entries of the sparse factor (``nnz(L) + nnz(U)``) of the free elastic system of a
    ten-node mesh: 9 times those of the one-unknown-per-node matrix on the same pattern. ``tets`` (T, 10) are the
    node indices of each tetrahedron and ``held_nodes`` the nodes whose three components are all prescribed, which
    are left out (a node held in one or two components stays). The matrix couples the nodes of each tetrahedron
    (a graph Laplacian plus 1 on the diagonal, positive definite) and is factored as galerkin factors the elastic
    system (its symmetric minimum-degree ordering, ``galerkin.kernels.spd_splu``), at about a 27th of the
    time and a 9th of the memory. Measured against the real factors: 0.81 to 1.15 times their entries.

    Above a few thousand unknowns galerkin first tries a Cholesky factor by dense fronts, and makes the one estimated
    here when that refuses the matrix. The Cholesky factor holds fewer entries: the estimate is 2.1 to 3.1 times them
    (cubes, a bar, an arm and a plate of 20,739 to 128,625 unknowns), on the safe side."""
    return _factor_counts(num_nodes, tets, held_nodes)["entries"]


def factor_counts_estimate(num_nodes, tets, held_nodes):
    """``{"entries", "multiplications", "matrix_entries"}``: estimates of the factorization of the free elastic system
    of a four-node or ten-node mesh, from the one-unknown-per-node matrix on the same pattern factored as galerkin
    factors the elastic system (``factor_entries_estimate_p2``). ``entries`` is ``factor_entries_estimate_p2``'s
    estimate of the factor's entries, 9 times the one-unknown factor's; ``multiplications`` is 27 times the sum over
    the columns of its L of their entries squared, about the elastic factorization's multiplications;
    ``matrix_entries`` is 9 times the one-unknown matrix's entries, about the elastic matrix's. ``tets`` (T, 4) or
    (T, 10) are the node indices of each tetrahedron and ``held_nodes`` the nodes whose three components are all
    prescribed. Estimates of the elastic system's counts, not its own: Studio's order 1 CAD structures compare the
    multiplications per matrix entry with a bound (CAD document version 16 section 25). All 0 with no free node."""
    return _factor_counts(num_nodes, tets, held_nodes, work=True)


def dense_factor_counts_p2(nodes, tets, held_nodes):
    """``{"numbers", "matrix_entries"}`` of the Cholesky factor by dense fronts that galerkin first tries for the free
    elastic system of a ten-node mesh, or None where it factors that system by SuperLU instead (thin and small meshes:
    ``factor_entries_estimate_p2`` then counts it). ``nodes`` (N, 3) are the positions; ``tets`` and ``held_nodes`` as
    there. ``numbers`` is the most numbers the factorization holds at once and ``matrix_entries`` the elastic matrix's
    entries: both counted on the graph of the nodes and exact where every held node is held in all three components, at
    a ninth of the matrix's memory and before any of it is made."""
    import scipy.sparse as sp
    from galerkin.kernels import node_factor_counts
    free, graph = _node_graph(len(nodes), tets, held_nodes)
    if not free.any():
        return None
    graph = (graph + sp.identity(graph.shape[0], format="csr")).tocsc()
    graph.sum_duplicates()
    return node_factor_counts(graph, np.asarray(nodes, dtype=float)[free])


def _node_graph(num_nodes, tets, held_nodes):
    """``(free, graph)``: which nodes are not held, and the CSR matrix with an entry for each two free nodes of a tetrahedron."""
    import scipy.sparse as sp
    tets = np.asarray(tets, dtype=np.int64)
    free = np.ones(int(num_nodes), dtype=bool)
    free[np.asarray(held_nodes, dtype=np.int64)] = False
    n = int(free.sum())
    index = np.full(int(num_nodes), -1, dtype=np.int64)
    index[free] = np.arange(n)
    i, j = np.triu_indices(tets.shape[1], 1)
    a, b = index[tets[:, i]].ravel(), index[tets[:, j]].ravel()
    both = (a >= 0) & (b >= 0)
    graph = sp.coo_matrix((np.ones(int(both.sum())), (a[both], b[both])), shape=(n, n)).tocsr()
    return free, graph + graph.T


def _factor_counts(num_nodes, tets, held_nodes, work=False):
    """``{entries[, multiplications, matrix_entries]}`` of ``factor_entries_estimate_p2``'s factorization, for a mesh
    of any order (``factor_counts_estimate`` with ``work``): ``entries`` its estimate (9 times the one-unknown factor's entries); with ``work``, also
    ``multiplications``, 27 times the sum over the columns of L of their entries squared (the elastic
    factorization's multiplications, about), and ``matrix_entries``, 9 times the one-unknown matrix's (the elastic
    matrix's entries). Without ``work`` nothing more is made than before (order 2's referee). 0 with no free node."""
    import scipy.sparse as sp
    from galerkin.kernels import spd_splu
    free, graph = _node_graph(num_nodes, tets, held_nodes)
    if not free.any():
        return dict(entries=0, **(dict(multiplications=0.0, matrix_entries=0) if work else {}))
    graph.data[:] = -1.0
    matrix = (graph + sp.diags(np.asarray(-graph.sum(axis=1)).ravel() + 1.0)).tocsc()
    factor = spd_splu(matrix)
    entries = 9 * int(factor.L.nnz + factor.U.nnz)
    if not work:
        return dict(entries=entries)
    column = np.diff(factor.L.tocsc().indptr).astype(float)
    return dict(entries=entries, multiplications=27.0 * float(np.dot(column, column)), matrix_entries=9 * int(matrix.nnz))


def amg_status():
    """``{"available", "installed", "reason"}``: whether PyAMG (``galerkin[amg]``) can precondition an iteration.
    ``installed`` is whether Python finds the package; ``available`` also needs it to import and to offer the solver
    galerkin builds (``smoothed_aggregation_solver``). A package that is installed but does not load (a broken
    install, a NumPy it was not built for) gives ``reason``, the error's type and first line, so the iteration falls
    back to the diagonal instead of ending the process."""
    import importlib.util
    if importlib.util.find_spec("pyamg") is None:
        return dict(available=False, installed=False, reason=None)
    try:
        import pyamg
        pyamg.smoothed_aggregation_solver
    except Exception as exc:              # anything the import raises: ImportError, AttributeError, a NumPy ABI error
        first = (str(exc).strip().splitlines() or [""])[0][:160]
        return dict(available=False, installed=True, reason=f"{type(exc).__name__}: {first}" if first
                    else type(exc).__name__)
    return dict(available=True, installed=True, reason=None)


def amg_available():
    """Whether PyAMG is installed and loads (``amg_status``), so that an iteration may be preconditioned with AMG."""
    return amg_status()["available"]


def solve_linear_elastic3d_p2(quadratic, mesh, vertex_supports, prescribed_displacement, youngs_modulus, poisson_ratio,
                              traction=None, temperature=None, stress_free_temperature=None,
                              linear_expansion_coefficient=None, direct_fallback=True, preconditioner="diagonal",
                              time_limit_s=None, body_force_density=None, before_factorization=None):
    """Small-strain elasticity on ``quadratic`` (``quadratic_mesh3d(mesh)``), thermo-elastic with a ``temperature``
    in K at every one of its nodes. Moduli in Pa, displacements in m and tractions in Pa as
    ``solve_linear_elastic3d`` takes them, but ``prescribed_displacement`` is per (ten-node mesh node, component).
    ``body_force_density`` (N/m³): a constant (3,) vector or one per tetrahedron (T, 3), the consistent ten-node load.

    ``vertex_supports``, the same supports on the vertices of ``mesh``, is what the rigid-motion check reads: the
    rule and the ``ValueError`` of ``solve_linear_elastic3d``. ``direct_fallback`` False ends a solve whose
    iteration is not accepted instead of factoring. ``preconditioner`` "amg" (``amg_available``) preconditions the
    iteration with one smoothed-aggregation V-cycle in place of the diagonal; which systems are iterated and the
    acceptance of the result are galerkin's, the same. The force and work balances are the caller's to check.

    ``time_limit_s`` (s from the call) bounds the iteration (``galerkin.elasticity3d.iteration_time_limit``): once its solve
    cannot end within it, the iteration is not accepted, and with ``direct_fallback`` False the ``ValueError`` carries
    ``iteration_stopped`` ``{elapsed_s, at_least_s, iterations}``.

    ``before_factorization`` is galerkin's (``solve_elasticity_3d``): asked with the free unknowns right before a
    factorization begins; False, and nothing is factored.

    Returns ``(solution, solver_version)``: galerkin's ten-node result and galerkin's version."""
    from galerkin import __version__ as solver_version
    _check_supports(mesh, vertex_supports)
    common = dict(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                  prescribed_displacement=prescribed_displacement, traction=traction or None,
                  direct_fallback=direct_fallback, preconditioner=preconditioner)
    if before_factorization is not None:
        common["before_factorization"] = before_factorization
    if body_force_density is not None:
        common["body_force_density"] = np.asarray(body_force_density, dtype=float)
    from galerkin.elasticity3d import iteration_time_limit
    with iteration_time_limit(duration=time_limit_s):
        if temperature is None:
            from galerkin.elasticity3d import solve_elasticity_3d
            solution = solve_elasticity_3d(quadratic, **common)
        else:
            from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
            solution = solve_thermoelasticity_3d(quadratic, temperature=np.asarray(temperature, dtype=float),
                                                 stress_free_temperature=float(stress_free_temperature),
                                                 linear_expansion_coefficient=linear_expansion_coefficient, **common)
    return solution, solver_version


def solve_steady_heat3d_p2(mesh, prescribed_temperature, thermal_conductivity, heat_source_density=None,
                           inward_heat_flux=None, convection=None, before_factorization=None, preconditioner="diagonal"):
    """``solve_steady_heat3d`` with ten-node elements: the same arguments on the four-node ``mesh``, with a fixed
    temperature per node of ``quadratic_mesh3d(mesh)``; ``mesh`` may be a ``curved_mesh3d``. Returns ``(solution, solver_version)``; the solution has
    ``quadratic_mesh`` and ``full_temperature``, the temperature at each of its nodes. ``before_factorization`` is
    galerkin's (``solve_steady_heat_3d``): called with the free unknowns before the factorization that follows an
    iteration that was not accepted; what it raises ends the solve, and nothing is factored. ``preconditioner`` is
    galerkin's, the iteration's: "diagonal" (the default) or "amg" (PyAMG, ``amg_available``)."""
    from galerkin import __version__ as solver_version
    from galerkin.thermal3d import solve_steady_heat_3d
    solution = solve_steady_heat_3d(mesh, thermal_conductivity=thermal_conductivity,
                                    prescribed_temperature=prescribed_temperature,
                                    heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux,
                                    convection=convection, element_order=2, preconditioner=preconditioner,
                                    **({} if before_factorization is None else
                                       {"before_factorization": before_factorization}))
    return solution, solver_version
