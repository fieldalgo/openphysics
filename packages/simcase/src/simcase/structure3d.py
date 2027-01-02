# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Static linear elasticity and one-way thermo-elasticity on a mesh-level ``Mesh3D`` (metres).

``solve_linear_elastic3d`` is the mesh-level wrapper of Studio's CAD structural studies
(cad_document_v11.md section 9). It checks the supports of every connected part of the mesh before the
solve (naming the region names of a part that can move or turn, and the motions left free), solves with
galerkin's public ``elasticity3d`` or ``thermoelasticity3d``, and checks the force balance and the work
of the solution (section 10) after it.
"""
import math

import numpy as np

#: the force balance and the work of a solution are refused above this ratio (cad_document_v11.md
#: section 10; provisional until measured on the finest registered mesh)
BALANCE_BOUND = 1e-9
#: a singular value of a part's support constraints below this fraction of the largest is a free motion
RIGID_TOLERANCE = 1e-9
AXES = "xyz"


def _parts(mesh):
    """Each tetrahedron's connected part (tetrahedra joined through shared nodes) and the part count."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    tets = np.asarray(mesh.tets, dtype=np.int64)
    n = len(mesh.nodes)
    rows = np.repeat(tets[:, 0], 3)
    cols = tets[:, 1:].ravel()
    graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    count, node_part = connected_components(graph, directed=False)
    used = np.unique(tets)
    relabel = -np.ones(count, dtype=np.int64)
    relabel[np.unique(node_part[used])] = np.arange(len(np.unique(node_part[used])))
    return relabel[node_part], len(np.unique(node_part[used]))


def _rref(rows, tol):
    """Reduced row echelon form of ``rows`` (k, 6) with partial pivoting by column order."""
    a = np.array(rows, dtype=float)
    r = 0
    for c in range(a.shape[1]):
        if r == len(a):
            break
        p = r + int(np.argmax(np.abs(a[r:, c])))
        if abs(a[p, c]) <= tol:
            continue
        a[[r, p]] = a[[p, r]]
        a[r] /= a[r, c]
        for i in range(len(a)):
            if i != r:
                a[i] -= a[i, c] * a[r]
        r += 1
    a[np.abs(a) <= tol] = 0.0
    return a[:r]


def _motion(vector, centre, scale):
    """A null-space vector (translation, scaled rotation) as section 9 names it."""
    t, w = vector[:3], vector[3:]
    tol = RIGID_TOLERANCE * max(np.abs(vector).max(), 1.0)
    if not np.any(np.abs(w) > tol):
        nz = np.flatnonzero(np.abs(t) > tol)
        if len(nz) == 1:
            return {"kind": "translation", "axis": AXES[int(nz[0])]}
    else:
        nz = np.flatnonzero(np.abs(w) > tol)
        if len(nz) == 1 and abs(float(t[nz[0]])) <= tol:
            # u(x) = t + (w/scale) x (x - c) = (w/scale) x (x - p) with p - c = scale (w x t) / |w|^2
            point = centre + scale * np.cross(w, t) / float(w @ w)
            return {"kind": "rotation", "axis": AXES[int(nz[0])], "point_mm": [float(x) * 1e3 for x in point]}
    unit = vector / np.linalg.norm(vector)
    rotation = unit[3:] / scale
    norm = math.hypot(*rotation) if np.any(rotation) else 1.0
    return {"kind": "other", "rotation": [float(x) / norm for x in rotation],
            "translation_mm": [float(x) * 1e3 / norm for x in unit[:3]]}


def free_motions(nodes, prescribed_dofs, members, centre):
    """The rigid motions that the prescribed components ``prescribed_dofs`` (``3 node + component``) leave
    free on the nodes ``members`` of one part: section 9's row echelon basis over tx, ty, tz and the
    rotations about x, y and z through ``centre``, the part's volume centroid (m). Empty when all six are
    held."""
    nodes = np.asarray(nodes, dtype=float)
    centre = np.asarray(centre, dtype=float)
    scale = max(float(np.ptp(nodes[members], axis=0).max()), np.finfo(float).tiny)
    dofs = np.asarray(sorted(prescribed_dofs), dtype=np.int64)
    node, axis = np.divmod(dofs, 3)
    basis = np.eye(3)[axis]
    r = (nodes[node] - centre) / scale
    rows = np.hstack([basis, np.cross(r, basis)]) if len(dofs) else np.zeros((0, 6))
    if len(rows):
        # The rows' singular values and right singular vectors are those of their QR factor R (at most
        # 6 x 6): an SVD of the rows themselves with full_matrices builds an m x m U, m the prescribed
        # components; 11,052 of them raised a solve's peak memory by 1.8 GB.
        _, s, vh = np.linalg.svd(np.linalg.qr(rows, mode="r"), full_matrices=True)
        rank = int(np.sum(s > RIGID_TOLERANCE * s.max())) if s.size and s.max() > 0 else 0
    else:
        vh, rank = np.eye(6), 0
    if rank == 6:
        return []
    null = _rref(vh[rank:], 1e-12)
    return [_motion(v, centre, scale) for v in null]


def _check_supports(mesh, prescribed):
    part, count = _parts(mesh)
    dofs = np.fromiter((3 * int(n) + int(c) for n, c in prescribed), dtype=np.int64, count=len(prescribed))
    tets = np.asarray(mesh.tets)
    corners = np.asarray(mesh.nodes, dtype=float)[tets]
    volume = np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1])) / 6.0
    of_tet = part[tets[:, 0]]
    for k in range(count):
        members = np.flatnonzero(part == k)
        mine = dofs[np.isin(dofs // 3, members)]
        inside = of_tet == k
        centre = (volume[inside, None] * corners[inside].mean(axis=1)).sum(axis=0) / volume[inside].sum()
        free = free_motions(mesh.nodes, mine, members, centre)
        if free:
            regions = np.unique(np.asarray(mesh.regions)[part[np.asarray(mesh.tets)[:, 0]] == k]) \
                if mesh.regions is not None else []
            names = [mesh.region_names[int(i)] for i in regions] if mesh.region_names else []
            exc = ValueError(f"the supports of part {k} ({', '.join(names) or 'unnamed'}) leave "
                             f"{len(free)} rigid motion{'' if len(free) == 1 else 's'} free")
            exc.bodies = names
            exc.free = free
            raise exc


def _by_tet(mesh, value):
    """A value per tetrahedron from a (T,) array, ``{region name: value}`` or a number."""
    if isinstance(value, np.ndarray) and value.ndim == 1:
        if len(value) != len(mesh.tets):
            raise ValueError(f"a per-tetrahedron value needs {len(mesh.tets)} entries, not {len(value)}")
        return np.asarray(value, dtype=float)
    if isinstance(value, dict):
        return np.array([float(value[mesh.region_names[int(r)]]) for r in mesh.regions])
    return np.full(len(mesh.tets), float(value))


#: free unknowns from which a problem solved once takes AMG where the diagonal does not converge: the smallest
#: measured size from which AMG was never more than 10 % slower than the factorization on any model (the slowest of
#: three runs each). NIST CTC-05 sets it: AMG 1.64, 1.40 and 1.18 times the factorization's time at 139,227, 190,656
#: and 210,552 free unknowns, 1.01 at 262,116 and 0.68 at 374,655. The other models measured agree from far smaller
#: sizes (a compact cube from 45,000, NIST FTC-11 at 0.4 to 0.7 mm and a thin plate within 10 % throughout), and the
#: larger value is taken where models disagree. The only factorizations measured not to fit (the cube at 267,300 and
#: 438,204, killed above 8 GB) lie above it.
AMG_FROM_FREE = 262_116


def one_solve_preconditioner(free):
    """The ``preconditioner`` for a problem solved once with ``free`` free unknowns: the diagonal, and where that does
    not converge AMG before a factorization from ``AMG_FROM_FREE`` free unknowns on, where PyAMG loads; below it the
    factorization, which was faster there. What the diagonal solves keeps its bits. A problem solved at many
    temperatures is better left with ``"diagonal"``: where the diagonal does not converge, its later solves reuse the
    factorization, which costs less than AMG's iteration each time. Below the threshold a compact body factors at a
    cost AMG would beat (a cube of 147,852 free unknowns: 281 s and 6.0 GB factored, 78 s and 0.8 GB with AMG), and a
    factorization over the run's memory limit is refused as before."""
    from .structure3d_p2 import amg_available
    return "diagonal_then_amg" if amg_available() and free >= AMG_FROM_FREE else "diagonal"


def solve_linear_elastic3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None,
                           temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None,
                           thermal_strain=None, preconditioner="diagonal", body_force_density=None, first_pause=None):
    """Static small-strain elasticity on ``mesh`` (``mesh3d_from_mesher``, metres; P1 tetrahedra).

    ``prescribed_displacement`` maps ``(node, component)`` (component 0, 1 or 2 along x, y, z) to metres;
    Young's modulus (Pa) and Poisson's ratio are numbers or ``{region name: value}``; ``traction`` maps
    exterior face tags to a constant Cartesian vector in Pa or to ``field(points, outward_normals)`` as
    galerkin takes it. With ``temperature`` (K per node), the solve adds the thermal strain
    ``linear_expansion_coefficient (T̄_e - stress_free_temperature) I`` of each tetrahedron (T̄_e the mean of
    its four nodal temperatures, as galerkin computes it). Bonded bodies share nodes; separated faces are
    traction-free. ``body_force_density`` (N/m³), a constant (3,) vector or one per tetrahedron (T, 3), loads the
    solid as galerkin takes it (a density times an acceleration, cad_document_v16.md section 19); its nodal loads
    are in the applied force, so the balance and the work below include them.

    Before the solve, each connected part of the mesh (tetrahedra joined through shared nodes) must hold
    all six rigid motions with its prescribed components, or ``ValueError`` is raised with ``bodies`` (the
    part's region names) and ``free`` (the motions left free, cad_document_v11.md section 9). After it,
    the force balance (the applied plus reaction forces summed per component) and the work
    (``Σ (f_applied + f_reaction) · u`` against ``Σ V_e σ_e : ε_e``) are checked against
    ``BALANCE_BOUND`` of their scales; a failure raises ``ValueError`` with ``balance_error`` (the worst
    ratio). The scales are the contract's (``work_terms``): the reactions and loads, and the works, with
    the thermal strain's own internal forces and work added, so that a stress-free thermal expansion has a
    scale. A solution whose exact work is zero without a thermal strain (a body moved rigidly by its
    supports) has no scale and is refused for its rounding (an open item of the contract).

    Young's modulus may also be a (T,) array, one value per tetrahedron, and ``thermal_strain`` ((T,), with a
    ``temperature``) gives each tetrahedron its isotropic thermal strain in place of
    ``linear_expansion_coefficient (T̄_e - stress_free_temperature)``: the temperature-dependent modulus and
    the integral of an instantaneous expansion coefficient of cad_document_v14.md section 9.

    ``preconditioner`` is galerkin's (``solve_elasticity_3d``): ``"diagonal"``, ``"amg"`` or ``"diagonal_then_amg"``
    (``one_solve_preconditioner``). ``first_pause`` ``(iterations, decide)`` is galerkin's, with or without a
    ``temperature``: one question at that iteration of the first iterated run whether to factor there
    (``solve_elasticity_3d``, ``solve_thermoelasticity_3d``); the corrected solve below is asked again.

    Returns ``(solution, solver_version)``: galerkin's ``Elasticity3DResult`` (displacement (N, 3) m,
    total strain and physical stress (T, 3, 3), applied, reaction and residual forces (N, 3) N) and
    galerkin's version.
    """
    from galerkin import __version__ as solver_version
    prescribed = {(int(n), int(c)): float(v) for (n, c), v in prescribed_displacement.items()}
    _check_supports(mesh, prescribed)
    common = dict(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, prescribed_displacement=prescribed,
                  traction=traction or None, preconditioner=preconditioner)
    if body_force_density is not None:
        common["body_force_density"] = np.asarray(body_force_density, dtype=float)

    asked = {} if first_pause is None else {"first_pause": first_pause}

    def solved(correction):
        if temperature is None:
            from galerkin.elasticity3d import solve_elasticity_3d
            return solve_elasticity_3d(mesh, **common, **({"correction": True} if correction else {}), **asked)
        from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
        extra = {} if thermal_strain is None else dict(thermal_strain=np.asarray(thermal_strain, dtype=float))
        return solve_thermoelasticity_3d(mesh, temperature=np.asarray(temperature, dtype=float),
                                         stress_free_temperature=float(stress_free_temperature),
                                         linear_expansion_coefficient=linear_expansion_coefficient, **common,
                                         **extra, **({"correction": True} if correction else {}), **asked)

    checked = lambda solution: check_solution(mesh, solution, youngs_modulus, poisson_ratio, temperature,
                                              stress_free_temperature, linear_expansion_coefficient, thermal_strain)
    solution = solved(False)
    try:
        checked(solution)
    except ValueError as exc:
        if not hasattr(exc, "balance_error"):
            raise
        # corrected once (cad_document_v16.md section 15.5): solved again with galerkin's correction against the
        # element stresses' residual, every field taken from it, and checked again at the same bound; a failure of
        # galerkin's own checks inside the corrected solve gives the first refusal, a balance refusal as before
        try:
            solution = solved(True)
        except ValueError as second:
            if hasattr(second, "balance_error"):
                raise
            raise exc from second
        checked(solution)
    return solution, solver_version


#: the warnings of galerkin's modes solve that a CAD record names (cad_document_v17.md section 4), by its class
def _modes_warnings():
    """cad_document_v17.md section 4: the codes simcase documents use (``engine_warnings.CODES``); the slender solid's two
    warnings that the map does not name are first-order elements too stiff in bending, ``W-P1-LOCKING`` too."""
    from .engine_warnings import CODES
    locking = CODES["LockingWarning"]
    return {"LockingWarning": locking, "LinearTetrahedraLockingWarning": locking, "CoarseThinPlateWarning": locking,
            "FrequencyRoundingWarning": CODES["FrequencyRoundingWarning"]}


def modes_factor_counts(nodes, tets, held_nodes, held_components=()):
    """``{"entries", "path", "blocks", "unknowns"}`` of galerkin's ``modes_factor_count`` before
    ``solve_structural_modes3d`` factors: the most numbers the factor of the largest uncoupled part holds at once, in the
    order the engine factors it, and its path (``"dissection"``, ``"superlu"`` or ``"dense"``), taken on the free
    components as the engine takes it. ``nodes`` (N, 3) are the positions of every node, ``tets`` the elements (four or
    ten nodes), ``held_nodes`` the nodes held in all three components and ``held_components`` the others' held
    components, as 3 node + component. Counted on the graph of the nodes, before any matrix is made."""
    import scipy.sparse as sp
    from galerkin.kernels import modes_factor_count
    from .structure3d_p2 import _node_graph
    free, graph = _node_graph(len(nodes), tets, held_nodes)
    graph = (graph + sp.identity(graph.shape[0], format="csr")).tocsc()
    graph.sum_duplicates()
    standing = np.ones((len(nodes), 3), dtype=bool)
    standing.reshape(-1)[np.asarray(held_components, dtype=np.int64)] = False
    components = np.flatnonzero(standing[free].reshape(-1))
    return modes_factor_count(graph, np.asarray(nodes, dtype=float)[free], components)


class ContactRefused(ValueError):
    """A contact solve refused by ``solve_matched_contact3d``: ``reason`` is "free" or "lifts" (before the solve),
    "unfixed" (after it), "settle" (the pressing set did not settle) or "time" (the solve stopped itself at its
    ``duration``: then ``duration`` s, ``sets`` active sets begun and ``inner_iterations``); ``bodies`` the region names that move in a motion
    left free, in region order; ``free`` the motions, ``[{"moves": [{"bodies", "motion"}]}]`` with each engine body's
    regions and its own motion in the kinds of cad_document_v11.md section 9 (cad_document_v17.md section 11.6);
    ``one_way`` whether some motion is free in one sense only."""

    def __init__(self, message, reason, bodies=(), free=(), one_way=False):
        super().__init__(message)
        self.reason, self.bodies, self.free, self.one_way = reason, list(bodies), list(free), bool(one_way)


def _rigid_motion(t, r, centre):
    """One body's rigid motion, (tx, ty, tz) and (rx, ry, rz) in rad about ``centre`` (m), as section 9 names it."""
    t, r = np.asarray(t, dtype=float), np.asarray(r, dtype=float)
    if not np.any(r):
        nz = np.flatnonzero(t)
        if len(nz) == 1:
            return {"kind": "translation", "axis": AXES[int(nz[0])]}
    else:
        nz = np.flatnonzero(r)
        if len(nz) == 1 and t[nz[0]] == 0.0:
            # u(x) = t + r x (x - c) = r x (x - p) with p = c + (r x t) / |r|^2
            point = np.asarray(centre, dtype=float) + np.cross(r, t) / float(r @ r)
            return {"kind": "rotation", "axis": AXES[int(nz[0])], "point_mm": [float(x) * 1e3 for x in point]}
    norm = float(np.linalg.norm(r)) if np.any(r) else float(np.linalg.norm(t))
    return {"kind": "other", "rotation": [float(x) / norm for x in r], "translation_mm": [float(x) * 1e3 / norm for x in t]}


def _sensed_motions(row):
    """The motion of every body in one row with a sense (cad_document_v17.md section 11.9): the "lifts" certificate,
    and the one-way motion of "unfixed" with ``one_way``, each as
    ``{"kind": "other", "rotation", "translation_mm"}`` about its group's centroid (which the caller adds as
    ``centroid_mm``), so that the sense and the ratios
    between the groups are kept: every group divided by one factor, the largest rotation (rad) of any group, or the
    largest translation (mm) where none turns. The kinds ``translation`` and ``rotation`` name an axis without a
    sense."""
    row = np.asarray(row, dtype=float)
    turn = np.linalg.norm(row[:, 3:], axis=1)
    scale = float(turn.max()) if turn.max() > 0 else float(np.linalg.norm(row[:, :3] * 1e3, axis=1).max())
    return [{"kind": "other", "rotation": [float(x) / scale for x in r[3:]],
             "translation_mm": [float(x) * 1e3 / scale for x in r[:3]]} for r in row]


def solve_matched_contact3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, pairs, traction=None,
                            body_force_density=None, normals=None, quadratic=None, before_factorization=None,
                            duration=None):
    """Frictionless contact on the matched faces of a split CAD mesh (cad_document_v17.md section 11): galerkin's
    ``matched_contact3d.solve_matched_contact_3d`` with each connected part of ``mesh`` (tetrahedra joined through shared
    nodes, a group of bonded bodies) as one of its bodies.

    ``mesh``: a ``mesh3d_from_mesher`` mesh, metres, P1, its ``tagged_faces`` holding both sides of every pair.
    ``prescribed_displacement`` maps ``(node, component)`` to metres; Young's modulus and Poisson's ratio are numbers or
    ``{region name: value}``; ``traction`` maps face tags to what galerkin takes; ``body_force_density`` is (3,) or one per
    tetrahedron (T, 3). ``pairs``: ``[(slave tag, master tag)]``, tags of ``mesh.tagged_faces`` on two different parts whose
    faces coincide vertex for vertex. ``normals``: None or one entry per pair, None or ``callable(points, facet_normals)``,
    the outward unit normal of the slave's surface. ``quadratic``: None (four-node elements), or the ten-node mesh of
    ``mesh`` (``quadratic_mesh3d``'s, or ``curved_mesh3d``'s where the edge nodes follow the CAD): each part is then solved
    on its own ten-node mesh with the same edge nodes, and ``prescribed_displacement`` and the results are in
    ``quadratic``'s numbering (the vertices, then one node per edge); the pressure stays on the slave's vertices.
    ``before_factorization``: galerkin's hook, asked with the free unknowns at order 2 right before the contact's
    matrix would be factored; False solves it by conjugate gradients with the two-level cycle (PyAMG) instead.
    ``duration``: None, or the s the solve may take from the call; past it the engine stops between its solves and
    ``ContactRefused`` "time" follows (a factorization under way runs to its end).

    Returns ``(solution, solver_version, warnings)``. ``solution`` holds, in the numbering of ``mesh``, the displacement,
    the applied, reaction and contact forces (N, 3), the strain and stress (T, 3, 3), ``pairs`` (per pair ``nodes`` of the
    slave in ``mesh``, ``twins`` the master's, ``pressure`` Pa, ``gap`` m, ``pressing``, ``touching``, ``force`` (3,) N on
    the slave, ``normal_force`` N, ``area`` and ``paired_area`` m², ``parts`` the slave's and the master's engine
    bodies, indices into ``parts``), ``iterations`` and ``complementarity_residual``
    (N m), ``parts`` each engine body's nodes in ``mesh`` (a group of bonded bodies is one), ``factorized`` whether the
    contact's matrix was factored and ``inner_iterations`` the engine's count of the
    iterations of the solves without a factor (0 with one). ``warnings`` are ``[{"code", "message"}]``, in the engine's order: ``W-CONTACT-COARSE`` and
    ``W-CONTACT-PRESSURE`` for a pressing patch too coarse for its force or its largest pressure, and
    ``W-CONTACT-P1-CURVED`` for a pair on a curved face. The holding and settling refusals are ``ContactRefused``;
    galerkin's other refusals are its ``ValueError``."""
    import types
    import warnings
    from galerkin import __version__ as solver_version
    from galerkin.contact2d import ContactConvergenceError
    from galerkin.contact3d import CoarseContactWarning, ContactPair3D, ContactPressureWarning, ElasticBody3D
    from galerkin.matched_contact3d import (ContactHoldingError, ContactTimeLimitError, CurvedContactWarning,
                                            solve_matched_contact_3d)
    from galerkin.mesh3d import Mesh3D
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets)
    part, count = _parts(mesh)
    regions = np.asarray(mesh.regions) if mesh.regions is not None else np.zeros(len(tets), dtype=np.int64)
    names = list(mesh.region_names) if mesh.region_names else ["solid"]
    of_tet = part[tets[:, 0]]
    local = np.full(len(nodes), -1, dtype=np.int64)
    members, cells = [], []
    for k in range(count):
        mine = np.flatnonzero(part == k)
        local[mine] = np.arange(len(mine))
        members.append(mine)
        cells.append(np.flatnonzero(of_tet == k))
    tagged = {t: np.asarray(f, dtype=np.int64) for t, f in (mesh.tagged_faces or {}).items()}
    owner_of = {t: int(part[f[0, 0]]) for t, f in tagged.items() if len(f)}
    force = None if body_force_density is None else np.asarray(body_force_density, dtype=float)
    total, node_part, node_local, glob = len(nodes), part, local, [m for m in members]
    if quadratic is not None:
        from galerkin.curved_mesh3d import CurvedMesh3D
        from galerkin.quadratic_mesh3d import QuadraticMesh3D
        qnodes, qedges = np.asarray(quadratic.nodes, dtype=float), np.asarray(quadratic.edges, dtype=np.int64)
        if not np.array_equal(np.asarray(quadratic.tets)[:, :4], tets) or len(qnodes) != len(nodes) + len(qedges):
            raise ValueError("the ten-node mesh is not that of the four-node mesh")
        edge_node = {(int(a), int(b)): len(nodes) + e for e, (a, b) in enumerate(qedges)}
        total = len(qnodes)
        node_part = np.concatenate([part, part[qedges[:, 0]]])
        node_local = np.full(total, -1, dtype=np.int64)
    bodies = []
    for k in range(count):
        faces = {t: local[f] for t, f in tagged.items() if owner_of.get(t) == k}
        sub = Mesh3D(nodes[members[k]], local[tets[cells[k]]], regions=regions[cells[k]], region_names=names,
                     tagged_faces=faces)
        if quadratic is not None:
            # the part's own ten-node mesh, each edge node where the whole mesh has it (members is ascending, so
            # the local ends of an edge keep their order)
            lifted = QuadraticMesh3D(sub)
            ends = members[k][np.asarray(lifted.edges)]
            glob[k] = np.concatenate([members[k], [edge_node[(int(a), int(b))] for a, b in ends]]).astype(np.int64)
            node_local[glob[k]] = np.arange(len(glob[k]))
            sub = CurvedMesh3D(lifted, qnodes[glob[k][len(members[k]):]]) if isinstance(quadratic, CurvedMesh3D) \
                else lifted
        held = {(int(node_local[n]), int(c)): float(v) for (n, c), v in prescribed_displacement.items()
                if node_part[n] == k}
        load = None if traction is None else {t: v for t, v in traction.items() if owner_of.get(t) == k}
        extra = {}
        if force is not None:
            extra["body_force_density"] = force[cells[k]] if force.ndim == 2 else force
        bodies.append(ElasticBody3D(sub, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                    prescribed_displacement=held, traction=load or None, **extra))
    contact = [ContactPair3D((owner_of[a], a), (owner_of[b], b)) for a, b in pairs]
    in_pair = {owner_of[t] for pair in pairs for t in pair}
    loose = {(n, c): v for (n, c), v in prescribed_displacement.items() if n < len(nodes) and part[n] not in in_pair}
    _check_supports(types.SimpleNamespace(nodes=nodes, tets=tets[np.isin(of_tet, sorted(set(range(count)) - in_pair))],
                                          regions=regions[np.isin(of_tet, sorted(set(range(count)) - in_pair))],
                                          region_names=names), loose)

    def body_names(b):
        return [names[int(r)] for r in np.unique(regions[cells[b]])]
    found = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            timed = {} if duration is None else dict(duration=max(float(duration), 0.0))
            result = solve_matched_contact_3d(bodies, contact, normals=normals, before_factorization=before_factorization,
                                              **timed)
        except ContactHoldingError as exc:
            def motions(row):
                sensed = exc.reason == "lifts" or (exc.reason == "unfixed" and exc.one_way)
                out = _sensed_motions(row) if sensed else [
                    _rigid_motion(row[b, :3], row[b, 3:], exc.centroids[b]) if np.any(row[b]) else None
                    for b in range(len(bodies))]
                for b, m in enumerate(out):                  # the point an "other" motion is about (v17 records only)
                    if m is not None and m["kind"] == "other":
                        m["centroid_mm"] = [float(x) * 1e3 for x in exc.centroids[b]]
                return out
            free = [{"moves": [{"bodies": body_names(b), "motion": m} for b, m in enumerate(motions(row)) if np.any(row[b])]}
                    for row in exc.free]
            moving = sorted({names.index(n) for b in exc.bodies for n in body_names(b)})
            raise ContactRefused(str(exc), exc.reason, [names[i] for i in moving], free, exc.one_way) from None
        except ContactTimeLimitError as exc:
            refused = ContactRefused(str(exc), "time")
            refused.duration, refused.sets, refused.inner_iterations = exc.duration, exc.sets, exc.inner_iterations
            raise refused from None
        except ContactConvergenceError as exc:
            refused = ContactRefused(str(exc), "settle")
            refused.iterations = len(exc.history) if getattr(exc, "history", None) else None
            raise refused from None
    # outside the recording block: a warning passed on there would be recorded again, and the loop never end
    codes = {CoarseContactWarning: "W-CONTACT-COARSE", ContactPressureWarning: "W-CONTACT-PRESSURE",
             CurvedContactWarning: "W-CONTACT-P1-CURVED"}
    for w in caught:
        code = next((c for k, c in codes.items() if issubclass(w.category, k)), None)
        if code is None:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)     # not ours to word: passed on
        else:
            found.append({"code": code, "message": str(w.message)})
    n3 = lambda: np.zeros((total, 3))                                                       # noqa: E731
    out = dict(displacement=n3(), applied_force=n3(), reaction_force=n3(), contact_force=n3(),
               strain=np.zeros((len(tets), 3, 3)), stress=np.zeros((len(tets), 3, 3)))
    for k in range(count):
        for name in ("displacement", "applied_force", "reaction_force", "contact_force"):
            out[name][glob[k]] = getattr(result, name)[k]
        for name in ("strain", "stress"):
            out[name][cells[k]] = getattr(result, name)[k]
    per_pair = []
    for (a, b), c in zip(pairs, result.contact):
        slave = glob[owner_of[a]][c.nodes]
        per_pair.append(dict(nodes=slave, pressure=np.asarray(c.contact_pressure), gap=np.asarray(c.gap),
                             weighted_gap=np.asarray(c.weighted_gap),
                             pressing=np.asarray(c.pressing), touching=np.asarray(c.touching),
                             force=np.asarray(c.contact_force), normal_force=float(c.normal_force),
                             area=float(c.contact_area), paired_area=float(c.paired_area),
                             parts=(int(owner_of[a]), int(owner_of[b]))))
    solution = types.SimpleNamespace(**out, pairs=per_pair, parts=[np.asarray(glob[k]) for k in range(count)],
                                     iterations=int(result.iterations),
                                     factorized=bool(result.factorized), inner_iterations=int(result.inner_iterations),
                                     complementarity_residual=float(result.complementarity_residual))
    return solution, solver_version, found


def solve_structural_modes3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, density, count):
    """The ``count`` lowest natural frequencies and mode shapes of the free vibration ``K u = (2 pi f)^2 M u``
    (galerkin's ``structural_modes3d.solve_structural_modes_3d``) on ``mesh``: a ``mesh3d_from_mesher`` mesh (four-node
    tetrahedra) or its straight-sided ten-node ``quadratic_mesh3d``, in metres. ``prescribed_displacement`` maps
    ``(node, component)`` to a value; every component it names is held at zero, whatever the value (the modes are about
    the held position). Young's modulus (Pa), Poisson's ratio and the density (kg/m³) are numbers or
    ``{region name: value}``. The supports are checked first, as ``solve_linear_elastic3d`` checks them: a part left with
    a rigid motion raises ``ValueError`` with ``bodies`` and ``free``.

    Returns ``(solution, solver_version, warnings)``: galerkin's result (``frequency`` Hz ascending,
    ``mass_normalized_displacement`` (count, N, 3), ``relative_residual``, ``relative_rounding_estimate``), galerkin's
    version, and ``[{"code", "message"}]`` of the solve's warnings on locking and rounding (``_modes_warnings``), in the
    order they came. galerkin's refusals (a count above the free components, residuals, rounding, modes it cannot
    separate) are its ``ValueError``. A factorization that ran out of memory is a ``MemoryError``, also where SuperLU says
    so by a ``SystemError`` ("gstrf was called with invalid arguments", as under an address-space limit); any other
    ``SystemError`` passes through."""
    import warnings
    from galerkin import __version__ as solver_version
    from galerkin.kernels import out_of_memory
    from galerkin.structural_modes3d import solve_structural_modes_3d
    held = {(int(n), int(c)): 0.0 for n, c in prescribed_displacement}
    linear = getattr(mesh, "linear_mesh", None)
    _check_supports(mesh if linear is None else linear, {k: v for k, v in held.items() if k[0] < len(
        (mesh if linear is None else linear).nodes)})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solution = solve_structural_modes_3d(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                                 mass_density=density, prescribed_displacement=held,
                                                 mode_count=int(count))
        except SystemError as exc:
            if not out_of_memory(exc):
                raise
            raise MemoryError(f"the factorization ran out of memory: {exc}") from exc
    said = []
    for w in caught:
        code = _modes_warnings().get(type(w.message).__name__)
        if code is None:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)     # not ours to word: passed on
        elif dict(code=code, message=str(w.message)) not in said:
            said.append(dict(code=code, message=str(w.message)))
    return solution, solver_version, said


def solve_structural_buckling3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, static_displacement, count):
    """The ``count`` lowest positive load factors and buckling shapes of ``mesh`` under the prestress of
    ``static_displacement`` (N, 3) in metres, the static solution of the loads that the caller has solved on this mesh
    with these supports (galerkin's ``buckling3d.solve_linear_buckling_3d`` with its ``static_displacement``): a
    ``mesh3d_from_mesher`` mesh or its straight-sided ten-node ``quadratic_mesh3d``. ``prescribed_displacement`` maps
    ``(node, component)`` to a value; every component it names is held at zero in the buckling problem. Young's modulus
    (Pa) and Poisson's ratio are numbers or ``{region name: value}``. The supports are checked first, as
    ``solve_structural_modes3d`` checks them.

    Returns ``(solution, solver_version, warnings)``: galerkin's result (``load_factor`` ascending,
    ``buckling_displacement`` (count, N, 3), ``relative_residual``), galerkin's version and ``[{"code", "message"}]`` of
    the solve's warnings on locking, as ``solve_structural_modes3d`` words them. galerkin's refusals (no positive factor
    below the load at which the prestress reaches Young's modulus, fewer positive factors than ``count``, residuals, a
    zero prestress) are its ``ValueError``; a factorization that ran out of memory is a ``MemoryError``."""
    import warnings
    from galerkin import __version__ as solver_version
    from galerkin.buckling3d import solve_linear_buckling_3d
    from galerkin.kernels import out_of_memory
    held = {(int(n), int(c)): 0.0 for n, c in prescribed_displacement}
    linear = getattr(mesh, "linear_mesh", None)
    _check_supports(mesh if linear is None else linear, {k: v for k, v in held.items() if k[0] < len(
        (mesh if linear is None else linear).nodes)})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solution = solve_linear_buckling_3d(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                                prescribed_displacement=held, static_displacement=static_displacement,
                                                mode_count=int(count))
        except SystemError as exc:
            if not out_of_memory(exc):
                raise
            raise MemoryError(f"the factorization ran out of memory: {exc}") from exc
    said = []
    for w in caught:
        code = _modes_warnings().get(type(w.message).__name__)
        if code is None:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)     # not ours to word: passed on
        elif dict(code=code, message=str(w.message)) not in said:
            said.append(dict(code=code, message=str(w.message)))
    return solution, solver_version, said


class LinearElastic3D:
    """One elastic problem of ``solve_linear_elastic3d`` (mesh, supports, moduli and traction) solved at several
    temperatures: ``solve(temperature, stress_free_temperature, linear_expansion_coefficient, thermal_strain=None)``
    returns what ``solve_linear_elastic3d`` returns for the same arguments, to the bit, with the same errors
    (those of the supports and the operator come at the first solve, before the temperature's). The supports
    are checked and galerkin's operator (``ThermoelasticOperator3D``) is built once, at the first solve, and
    reused: only the temperature or the thermal strain may differ between solves. ``preconditioner`` is that of
    ``solve_linear_elastic3d``, and ``body_force_density`` as ``solve_linear_elastic3d`` takes it, the same at every
    solve. ``first_pause`` is galerkin's (``ThermoelasticOperator3D``): asked in the first run of every solve, the
    corrected operator's included; a solve answered to factor uses the one factorization the operator keeps.
    ``reuse_factorization`` is galerkin's (``ThermoelasticOperator3D``): True, once the operator keeps a factorization,
    every later solve uses it at once; its results then differ from ``solve_linear_elastic3d`` only where the later
    solve's iteration would have been accepted, within that iteration's tolerance."""

    def __init__(self, mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None,
                 preconditioner="diagonal", body_force_density=None, first_pause=None, reuse_factorization=False):
        self.mesh = mesh
        self.asked = {} if first_pause is None else {"first_pause": first_pause}
        if reuse_factorization:
            self.asked["reuse_factorization"] = True
        self.body = {} if body_force_density is None else dict(
            body_force_density=np.asarray(body_force_density, dtype=float))
        self.prescribed = {(int(n), int(c)): float(v) for (n, c), v in prescribed_displacement.items()}
        self.youngs_modulus, self.poisson_ratio, self.traction = youngs_modulus, poisson_ratio, traction
        self.preconditioner = preconditioner
        self._operator, self._corrected = None, False

    def _built(self, correction):
        from galerkin.thermoelasticity3d import ThermoelasticOperator3D
        return ThermoelasticOperator3D(
            self.mesh, youngs_modulus=self.youngs_modulus, poisson_ratio=self.poisson_ratio,
            prescribed_displacement=self.prescribed, traction=self.traction or None,
            preconditioner=self.preconditioner, **self.body, **({"correction": True} if correction else {}),
            **self.asked)

    def solve(self, temperature, stress_free_temperature, linear_expansion_coefficient, thermal_strain=None):
        """A solve whose balance check fails is solved once more with the corrected operator and checked again, as
        ``solve_linear_elastic3d`` does. The first operator is dropped before the corrected one is built (one
        factorization held at a time), and every later solve uses the corrected one."""
        from galerkin import __version__ as solver_version
        if self._operator is None:
            _check_supports(self.mesh, self.prescribed)
            self._operator = self._built(self._corrected)
        extra = {} if thermal_strain is None else dict(thermal_strain=np.asarray(thermal_strain, dtype=float))
        given = dict(temperature=np.asarray(temperature, dtype=float),
                     stress_free_temperature=float(stress_free_temperature),
                     linear_expansion_coefficient=linear_expansion_coefficient, **extra)
        checked = lambda solution: check_solution(self.mesh, solution, self.youngs_modulus, self.poisson_ratio,
                                                  temperature, stress_free_temperature, linear_expansion_coefficient,
                                                  thermal_strain)
        solution = self._operator.solve(**given)
        try:
            checked(solution)
        except ValueError as exc:
            if not hasattr(exc, "balance_error") or self._corrected:
                raise
            # the first factorization is dropped before the corrected operator is built, so one is held at a time;
            # every later solve uses the corrected operator (such runs were refused before: there are no bits to keep)
            self._operator, self._corrected = None, True
            try:
                self._operator = self._built(True)
                solution = self._operator.solve(**given)
            except ValueError as second:
                if hasattr(second, "balance_error"):
                    raise
                raise exc from second
            checked(solution)
        return solution, solver_version


def work_terms(mesh, solution, youngs_modulus, poisson_ratio, temperature=None, stress_free_temperature=None,
               linear_expansion_coefficient=None, thermal_strain=None):
    """``(load_work, stress_work, force_sum (3,), force_scale, work_scale, thermal_force, thermal_work)`` of a
    solution (cad_document_v11.md section 10). ``thermal_force`` is ``Σ_e Σ_a V_e |σ_th,e ∇N_a|`` and
    ``thermal_work`` is ``Σ_e V_e |σ_th,e : ε_e|`` with ``σ_th = C ε_th`` (both 0 without a temperature). The
    force scale is ``Σ |f_reaction| + Σ |f_applied| + thermal_force`` and the work scale is
    ``max(|load work|, |stress work|, thermal_work)``."""
    nodes, tets = np.asarray(mesh.nodes), np.asarray(mesh.tets)
    p = nodes[tets]
    edges = p[:, 1:] - p[:, :1]
    volume = np.abs(np.linalg.det(edges)) / 6.0
    grads = np.linalg.inv(edges)                       # columns: gradients of the barycentric coordinates 1..3
    grads = np.concatenate([-grads.sum(axis=2, keepdims=True), grads], axis=2).transpose(0, 2, 1)  # (T, 4, 3)
    u = np.asarray(solution.displacement, dtype=float)
    applied, reaction = (np.asarray(solution.applied_force, dtype=float), np.asarray(solution.reaction_force, dtype=float))
    stress, strain = np.asarray(solution.stress, dtype=float), np.asarray(solution.strain, dtype=float)
    load_work = math.fsum(((applied + reaction) * u).ravel())
    stress_work = math.fsum(volume * np.einsum("tij,tij->t", stress, strain))
    force_sum = (applied + reaction).sum(axis=0)
    thermal_force = thermal_work = 0.0
    if temperature is not None:
        thermal_force, thermal_work = thermal_terms(mesh, strain, volume, grads, youngs_modulus, poisson_ratio,
                                                    temperature, stress_free_temperature, linear_expansion_coefficient,
                                                    thermal_strain)
    force_scale = float(np.abs(applied).sum() + np.abs(reaction).sum()) + thermal_force
    work_scale = max(abs(load_work), abs(stress_work), thermal_work)
    return load_work, stress_work, force_sum, force_scale, work_scale, thermal_force, thermal_work


def thermal_terms(mesh, strain, volume, grads, youngs_modulus, poisson_ratio, temperature, stress_free_temperature,
                  linear_expansion_coefficient, thermal_strain=None):
    """``(Σ_e Σ_a V_e |σ_th,e ∇N_a|, Σ_e V_e |σ_th,e : ε_e|)``: σ_th = C α (T̄_e − T_ref) I = 3K α (T̄_e − T_ref) I,
    3K = E / (1 − 2ν), T̄_e the mean of the tetrahedron's nodal temperatures; with ``thermal_strain`` given,
    σ_th = 3K ε_th,e I."""
    E, nu = _by_tet(mesh, youngs_modulus), _by_tet(mesh, poisson_ratio)
    if thermal_strain is None:
        alpha = _by_tet(mesh, linear_expansion_coefficient)
        mean = np.asarray(temperature, dtype=float)[np.asarray(mesh.tets)].mean(axis=1)
        sigma = E / (1.0 - 2.0 * nu) * alpha * (mean - float(stress_free_temperature))
    else:
        sigma = E / (1.0 - 2.0 * nu) * np.asarray(thermal_strain, dtype=float)
    force = math.fsum(volume * np.abs(sigma) * np.linalg.norm(grads, axis=2).sum(axis=1))
    work = math.fsum(volume * np.abs(sigma * np.trace(strain, axis1=1, axis2=2)))
    return force, work


def check_solution(mesh, solution, youngs_modulus, poisson_ratio, temperature=None, stress_free_temperature=None,
                   linear_expansion_coefficient=None, thermal_strain=None):
    """Raise ``ValueError`` with ``balance_error`` when the force balance or the work of section 10 is off by
    more than ``BALANCE_BOUND`` of its scale (``work_terms``); ``balance_error`` is the worse ratio."""
    load_work, stress_work, force_sum, force_scale, work_scale, _, _ = work_terms(
        mesh, solution, youngs_modulus, poisson_ratio, temperature, stress_free_temperature, linear_expansion_coefficient,
        thermal_strain)
    force_error = float(np.abs(force_sum).max()) / force_scale if force_scale > 0 else 0.0
    work_error = abs(load_work - stress_work) / work_scale if work_scale > 0 else 0.0
    worst = max(force_error, work_error)
    if not math.isfinite(worst) or worst > BALANCE_BOUND:
        which = "force balance" if force_error >= work_error else "work"
        exc = ValueError(f"the {which} of the elastic solution is off by {worst:.3g} of its scale, "
                         f"over {BALANCE_BOUND:g}")
        exc.balance_error = worst if math.isfinite(worst) else None
        raise exc
