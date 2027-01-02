# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared tetrahedral equilibrium and stress recovery with optional initial strain."""
from collections.abc import Mapping

from types import MappingProxyType, SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from .core.solve import splu as _scipy_splu

from .core.factor_notes import note as _note
from scipy.spatial import cKDTree

from . import _anisotropic3d, _spd_solve
from ._bond_resultant3d import bond_sides
from ._elastic_interface3d import ElasticInterface, interface_geometry
from ._elastic_patch3d import ElasticPatches
from ._elimination import DEFINITE_COUPLINGS, of_components
from ._solid_section_field3d import SectionField, SectionSpace
from ._public import refuse_text
from ._rigid_parts import rank_by_parts
from .assembly3d import assemble_mass_3d
from .core.checks import finite_scalar, real_array, refuse_live
from .core.quadrature import triangle_symmetric_rule
from .core import p1csr
from .core.solve import DEFAULT_ORDERING, factored, spd_factor


def splu(operator, **options):
    """SuperLU's factor (``scipy.sparse.linalg.splu``); without options, those of a symmetric positive
    definite matrix (``core.solve.spd_options``: a symmetric ordering, no pivoting), retried with SciPy's
    default ordering and pivoting if exactly singular (``core.solve.spd_factor``). The one place this
    module factors, so that a caller can watch or replace it."""
    return factored(_scipy_splu, operator, **options) if options else spd_factor(_scipy_splu, operator)
from .core.tets import refuse_subnormal_volumes, tet_gradients as _tet_gradients
from .mesh3d import Mesh3D
from ._tetra_materials import region_property


CORRECTION_LIMIT = 1e-10
# Rounding of a static solve. The assembled stiffness holds each entry to a few ulps of the largest forces of rigid
# motion, which in a slender body are (length / thickness)**2 or more times those of its bending: its solution can be
# wrong while its residual is small. The residual of the element stresses, from displacements relative to each
# element's first node, does not have that rounding. One solve with it measures the error twice: the correction
# relative to the largest displacement, and its strain relative to the largest strain of similar elements (the same
# region, connected body and size within a factor of two), since the motion of a large body hides the error of a small
# part on it.
# Above ROUNDING_KEPT (displacement, strain) the correction is applied and repeated until both are ROUNDING_SETTLED or
# they stop shrinking; a solve whose last correction is above ROUNDING_REFUSED is refused.
ROUNDING_KEPT = np.array([1e-8, 1e-6])
ROUNDING_SETTLED = np.array([1e-12, 1e-9])
ROUNDING_REFUSED = np.array([1e-4, 1e-2])
ROUNDING_STEPS = 30
ROUNDING_ADVICE = ("The body is too slender or its stiffness contrast too large for double precision; use a frame, plate or shell "
                   "model of the slender part, or shorten its unsupported length")
ROUNDING_PATIENCE = 3
# What is left after the last correction is its size times r + r^2 + ... = r / (1 - r) when each correction is r times
# the one before: more than the correction itself above r = 0.5. Larger ratios than this are taken as this.
ROUNDING_RATE = 0.99
# Strains below this many ulps of displacement per element size are noise around zero, not a part's own strain.
ROUNDING_STRAIN_FLOOR = 1e3 * np.finfo(float).eps
# Nodal displacements are stored to an ulp of themselves, which in a slender body already unbalances the forces by about
# eps |K| |u|. After a correction a residual up to this many times that is rounding, and the correction judges the solution.
ROUNDING_RESIDUAL = 64 * np.finfo(float).eps
# Elements whose strains are compared at once.
ROUNDING_BLOCK = 65_536
REACH_LIMIT = 3.5
#: rigid parts of a body whose free motions are found from one dense matrix (``free_part_motions``)
DENSE_PARTS = 300
# One int64 key per sorted face, (a N + b) N + c, while N**3 fits (the key of mesh3d's face tables).
_KEY_LIMIT = 2 ** 63


def _face_keys(sorted_faces, num_nodes):
    """(F,) int64 keys of (F, 3) faces whose rows are sorted, or None when the row sort must run:
    ``num_nodes**3`` does not fit an int64, or a node index lies outside ``[0, num_nodes)``. The same
    expressions as mesh3d's face-table keys, which that module keeps for itself."""
    n = int(num_nodes)
    if n ** 3 >= _KEY_LIMIT:
        return None
    if len(sorted_faces) and (sorted_faces[:, 0].min() < 0 or sorted_faces[:, 2].max() >= n):
        return None
    f = sorted_faces.astype(np.int64, copy=False)
    return (f[:, 0] * n + f[:, 1]) * n + f[:, 2]


def support_reach(nodes, prescribed_dofs):
    """How far the body reaches from its supports, in units of the smallest extent of its bounding box.

    nodes: (N, 3) coordinates; prescribed_dofs: indices ``3 * node + component`` of the prescribed
    displacement components. For each of the three components, the largest distance from any node to
    the nearest node whose that component is prescribed; the result is the largest of the three over
    the smallest extent. A cantilever or a plate held on an edge has a large value; a layer held on its
    large face has about 1 whatever its width; a constraint on one component alone (a symmetry plane,
    plane strain) does not shorten the reach of the others. Coordinates and the prescribed set only;
    infinite when a component is prescribed nowhere or the box has no thickness.
    """
    nodes = np.asarray(nodes, dtype=float)
    prescribed_dofs = np.asarray(prescribed_dofs, dtype=int)
    thickness = float(np.min(np.ptp(nodes, axis=0), initial=np.inf)) if len(nodes) else 0.0
    if not thickness > 0.0:
        return np.inf
    furthest = 0.0
    for component in range(3):
        held = np.unique(prescribed_dofs[prescribed_dofs % 3 == component] // 3)
        if not len(held):
            return np.inf
        distance, _ = cKDTree(nodes[held]).query(nodes, workers=1)
        furthest = max(furthest, float(distance.max()))
    return furthest / thickness


def factor_operator(operator, spd=True):
    """SuperLU's factor of the supported free block; ``spd``: the block is symmetric positive definite (no
    spring interface), factored with a symmetric ordering and no pivoting (``core.solve.spd_options``);
    otherwise with SciPy's default ordering and pivoting, as before."""
    try:
        return _note(splu(operator) if spd else splu(operator, permc_spec=DEFAULT_ORDERING))
    except RuntimeError as exc:
        raise ValueError("singular supported elastic system") from exc


def _free_block(matrix, free):
    """``matrix[free][:, free]`` of a CSR matrix for increasing ``free``, with its indices sorted: the entries are
    selected in one pass, without the intermediate row block, which is as large as the matrix itself."""
    is_free = np.zeros(matrix.shape[0], dtype=bool)
    is_free[free] = True
    index = matrix.indices.dtype
    counts = np.diff(matrix.indptr)
    keep = is_free[matrix.indices]
    keep &= np.repeat(is_free, counts)
    kept = np.zeros(matrix.shape[0], dtype=matrix.indptr.dtype)
    filled = np.flatnonzero(counts)
    if len(filled):
        kept[filled] = np.add.reduceat(keep, matrix.indptr[filled], dtype=kept.dtype)
    out = type(matrix)((len(free), len(free)), dtype=matrix.dtype)
    out.data = matrix.data[keep]
    out.indices = (np.cumsum(is_free, dtype=index) - 1)[matrix.indices[keep]].astype(index, copy=False)
    out.indptr = np.concatenate([np.zeros(1, kept.dtype), np.cumsum(kept[free], dtype=kept.dtype)])
    out.sort_indices()
    return out


def _definite_factor(operator, dissected):
    """The factor of a definite block by its ``_elimination.Elimination``, or that of ``factor_operator`` when it gives none."""
    lu = dissected(_scipy_splu, operator)
    if lu is not None:
        return _note(lu)
    dissected.release()                          # a refused Cholesky factor's memory, before the other one takes its own
    return factor_operator(operator)


def preconditioner_option(value):
    """``value`` if it is ``"diagonal"``, ``"amg"`` or ``"diagonal_then_amg"`` (PyAMG present for the last two), else
    ValueError, or AMGUnavailableError for those two without PyAMG."""
    if not (isinstance(value, str) and value in ("diagonal", "amg", "diagonal_then_amg")):
        raise ValueError('preconditioner must be "diagonal", "amg" or "diagonal_then_amg"')
    if value != "diagonal":
        from . import _amg
        _amg.require(f'preconditioner="{value}"')
    return value


def pause_option(value):
    """``_spd_solve.Pause`` of ``first_pause`` ``(iterations, decide)``, or None; ValueError or TypeError otherwise."""
    if value is None:
        return None
    if not (isinstance(value, tuple) and len(value) == 2):
        raise TypeError("first_pause is (iterations, decide)")
    return _spd_solve.Pause(*value)


def before_factorization_option(value):
    """``value`` if it is None or callable, else TypeError."""
    if value is not None and not callable(value):
        raise TypeError("before_factorization must be None or a callable")
    return value


def _amg_builder(mesh, reduced, held, groups):
    """``build(matrix_exponent)`` for ``RepeatedSolve``: the elastic AMG hierarchy (``_amg.elastic_preconditioner``)
    of the reduced operator scaled by 2^-matrix_exponent, with a point of each node group (its first node). On a
    ten-node mesh (``QuadraticMesh3D`` or ``CurvedMesh3D``) whose vertices span a first-order field of the node
    groups (``_amg.vertex_interpolation``), the two-level cycle of ``_amg.two_level_elastic_preconditioner``
    instead: the same hierarchy on the vertex operator, under one block Gauss-Seidel sweep on the ten-node one."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    if groups is None:
        coordinates = nodes
    else:
        _, first = np.unique(groups, return_index=True)
        coordinates = nodes[first]
    if 3 * len(coordinates) != reduced.shape[0]:
        raise ValueError("the elastic operator does not have three unknowns per node group")
    is_held = np.zeros(reduced.shape[0], dtype=bool)
    is_held[held] = True
    interpolation = None
    if getattr(mesh, "linear_mesh", None) is not None and np.shape(mesh.tets)[1:] == (10,):
        from . import _amg
        interpolation = _amg.vertex_interpolation(mesh.edges, mesh.linear_mesh.num_nodes, groups)

    def build(matrix_exponent):
        from . import _amg
        if interpolation is not None:
            return _amg.two_level_elastic_preconditioner(reduced, is_held, coordinates, interpolation,
                                                         matrix_exponent)
        scaled = reduced.tocsr(copy=True)
        scaled.data = np.ldexp(scaled.data, -matrix_exponent)
        return _amg.elastic_preconditioner(scaled, is_held, coordinates)
    return build


_NO_FALLBACK = ("the elastic system of {unknowns:,} unknowns was not solved: {why}, and direct_fallback is off, "
                "so nothing was factored")


def refuse_factor(unknowns, stopped=None):
    """What stands in for the factorization when ``direct_fallback`` is off: the refusal, raised where the
    factorization would have been built (``RepeatedSolve`` then raises it at every later solve). ``stopped``
    (``RepeatedSolve.stopped``: the time budget of ``elasticity3d.iteration_time_limit`` ended the iteration) is said in the words
    and kept on the exception as ``iteration_stopped``."""
    if stopped is None:
        why = "the iteration was not accepted (its cap, its correction test or a check of the solve)"
    else:
        why = (f"the iteration would not have finished before its deadline (after {stopped['iterations']:,} "
               f"iterations in {stopped['elapsed_s']:.0f} s it needed at least {stopped['at_least_s']:.0f} s)")
    exc = ValueError(_NO_FALLBACK.format(unknowns=unknowns, why=why))
    exc.iteration_stopped = stopped
    raise exc


def direct_fallback_option(value):
    """``value`` as a bool if it is one, else TypeError."""
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError("direct_fallback must be True or False")
    return bool(value)


def constrained_dofs(mesh, prescribed, bonds=None, *, allow_rigid_modes=False):
    if not isinstance(prescribed, Mapping):
        raise ValueError("prescribed_displacement must map (node, component) to metres")
    fixed = {}
    for key, value in prescribed.items():
        if not isinstance(key, tuple) or len(key) != 2 or any(
                isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer)) for i in key):
            raise ValueError("prescribed_displacement keys must be integer (node, component) pairs")
        node, axis = map(int, key)
        if not 0 <= node < mesh.num_nodes or not 0 <= axis < 3:
            raise ValueError("prescribed_displacement node or component is out of range")
        fixed[3 * node + axis] = finite_scalar(value, "prescribed_displacement")
    if not allow_rigid_modes:
        check_constraints(mesh, fixed, bonds)
    return fixed


def _supported_components(mesh, prescribed, bonds):
    """``constrained_dofs`` and the number of connected components whose supports it checked."""
    fixed = constrained_dofs(mesh, prescribed, bonds, allow_rigid_modes=True)
    return fixed, check_constraints(mesh, fixed, bonds)


def solid_components(mesh, bonds=None):
    tets = mesh.tets
    graph = sparse.csr_matrix((np.ones(tets.size, dtype=bool),
                               (np.repeat(tets[:, 0], tets.shape[1]), tets.ravel())),
                              shape=(mesh.num_nodes, mesh.num_nodes))
    if bonds is not None:
        graph = graph + bonds
    return connected_components(graph, directed=False)


def _not_collinear(points):
    """Whether three of the (n, 3) points are not on one line: differences and cross products only,
    no library factorization, so that the answer does not depend on the processor's kernels."""
    if len(points) < 3:
        return False
    offsets = points - points[0]
    squared = offsets[:, 0] * offsets[:, 0] + offsets[:, 1] * offsets[:, 1] + offsets[:, 2] * offsets[:, 2]
    far = int(np.argmax(squared))
    if not squared[far] > 0.0:
        return False
    a = offsets[far]
    cross = np.column_stack((a[1] * offsets[:, 2] - a[2] * offsets[:, 1], a[2] * offsets[:, 0] - a[0] * offsets[:, 2],
                             a[0] * offsets[:, 1] - a[1] * offsets[:, 0]))
    area = cross[:, 0] * cross[:, 0] + cross[:, 1] * cross[:, 1] + cross[:, 2] * cross[:, 2]
    # |a x b| > 1e-8 |a|^2: a triangle at least 1e-8 as high as the set is long
    return bool(np.max(area) > 1e-16 * squared[far] * squared[far])


def rigid_bodies(mesh, merged=None):
    """Number of parts of the mesh that a displacement without strain energy moves as one rigid body each.

    Elements are joined through common faces (three corner nodes): two such neighbours agree on three
    nodes that are not collinear, and a rigid motion is fixed by three such points. Two groups of
    elements are then joined when the nodes they have in common, tied nodes counted as one
    (``merged``: the tied group of each node; a bonded interface identifies the nodes of coincident
    triangles and enters the operator by that identification alone), contain three that are not
    collinear. A part that hangs on the rest through one node or along one line stays a part of its own.

    When this number equals the number of connected components that ``check_constraints`` tested,
    each of which has supports of rank 6, the only displacement without strain energy that vanishes
    on the prescribed components is zero: the supported operator is positive definite. That holds for
    linear tetrahedra and for straight-sided ten-node tetrahedra, whose stiffness is integrated
    exactly, with positive volumes and moduli.
    """
    return rigid_parts(mesh, merged)[0]


def rigid_parts(mesh, merged=None):
    """``rigid_bodies`` and the part of each element, numbered from 0."""
    tets = np.asarray(mesh.tets)
    corners = tets[:, :4]
    count = len(corners)
    faces = np.sort(np.concatenate([corners[:, [1, 2, 3]], corners[:, [0, 2, 3]],
                                    corners[:, [0, 1, 3]], corners[:, [0, 1, 2]]]), axis=1)
    keys = _face_keys(faces, mesh.num_nodes)
    if keys is None:
        keys = np.unique(faces, axis=0, return_inverse=True)[1].ravel()
    order = np.argsort(keys, kind="stable")
    same = keys[order][1:] == keys[order][:-1]
    owner = np.tile(np.arange(count), 4)[order]
    joined = sparse.coo_matrix((np.ones(int(same.sum()), dtype=bool), (owner[:-1][same], owner[1:][same])),
                               shape=(count, count))
    parts, part = connected_components(joined, directed=False)
    if parts == 1:
        return 1, np.zeros(count, dtype=int)
    identity = np.arange(mesh.num_nodes) if merged is None else np.asarray(merged)
    # One integer per (node, part) pair, node first, sorted: the parts of a node are then adjacent.
    pairs = np.unique(identity[tets].astype(np.int64).ravel() * parts + np.repeat(part, tets.shape[1]))
    node_of, part_of = np.divmod(pairs, parts)
    _node, first, members = np.unique(node_of, return_index=True, return_counts=True)
    common = {}
    for start, size in zip(first[members > 1], members[members > 1]):
        here = part_of[start:start + size]
        for i in range(size):
            for j in range(i + 1, size):
                common.setdefault((int(here[i]), int(here[j])), []).append(int(node_of[start]))
    representative = np.empty(int(identity.max()) + 1, dtype=int)
    representative[identity] = np.arange(mesh.num_nodes)
    nodes = np.asarray(mesh.nodes, dtype=float)
    rows, columns = [], []
    for (a, b), shared in common.items():
        if _not_collinear(nodes[representative[shared]]):
            rows.append(a)
            columns.append(b)
    tied = sparse.coo_matrix((np.ones(len(rows), dtype=bool), (rows, columns)), shape=(parts, parts))
    bodies, body = connected_components(tied, directed=False)
    return bodies, body[part]


def _modes(points, axes):
    """(n, 6) values of the three translations and the three rotations ``e_a x r`` at ``points`` (n, 3), each
    in the Cartesian component ``axes`` (n,)."""
    modes = np.zeros((len(points), 6))
    modes[np.arange(len(points)), axes] = 1.0
    for a in range(3):
        modes[:, 3 + a] = np.cross(np.eye(3)[a], points)[np.arange(len(points)), axes]
    return modes


def check_parts_held(mesh, fixed, merged, labels, body_of):
    """Refuse a supported component of several rigid parts (``rigid_parts``) whose parts can still move.

    The only displacements without strain energy are one rigid motion per part, equal where parts share a
    node (tied nodes counted as one, ``merged``) and zero on the prescribed components: six unknowns per
    part, three equations per shared node and part beyond its first, one per prescribed component. The
    operator is positive definite iff these have rank 6 x (parts) on each component (``labels``: the
    component of each node). A part held on its own supports, or by a face, passes; a part that meets the
    rest only along a line or at a point, and has no supports of its own that hold it, does not. Each part
    turns about its own centre, coordinates over the component's largest extent; the rank tolerance is
    1e-9, as for the supports check of simcase's mechanics.thermoelastic3d."""
    for component, count, blocks, *_where in _part_equations(mesh, fixed, merged, labels, body_of):
        rank = rank_by_parts(blocks, count, 6)
        if rank < 6 * count:
            free = 6 * count - rank
            raise ValueError(f"component {component} has unconstrained rigid-body modes: {free} free "
                             f"motion{'' if free == 1 else 's'} of parts that meet the rest only along a line "
                             "or at a point")


def free_part_motions(mesh, fixed):
    """(3 N, F) orthonormal displacements without strain energy that the supports leave to parts of the mesh that meet
    the rest only along a line or at a point; F = 0 when every part is held. Every separate part has its supports."""
    parts, part_of = rigid_parts(mesh)
    components, labels = solid_components(mesh)
    motions = [np.zeros((3 * mesh.num_nodes, 0))]
    if parts == components:
        return motions[0]
    nodes = np.asarray(mesh.nodes, dtype=float)
    for _component, count, blocks, first_part, centres, scale in _part_equations(mesh, fixed, None, labels, part_of):
        free = 6 * count - rank_by_parts(blocks, count, 6)
        if not free:
            continue
        if count > DENSE_PARTS:
            raise ValueError(f"{free} free motions of parts that meet the rest only along a line or at a point, in a body of "
                             f"{count} such parts; more than {DENSE_PARTS} are not followed: support them")
        dense = np.zeros((sum(len(rows) for _members, rows in blocks), 6 * count))
        at = 0
        for members, rows in blocks:
            for k, part in enumerate(members):
                dense[at:at + len(rows), 6 * part:6 * part + 6] = rows[:, 6 * k:6 * k + 6]
            at += len(rows)
        null = np.linalg.svd(np.vstack((dense, np.zeros((max(0, 6 * count - len(dense)), 6 * count)))))[2][6 * count - free:].T
        members = np.array(list(first_part))
        owner = np.array([first_part[int(n)][0] for n in members])
        turned = np.zeros((3 * mesh.num_nodes, free))
        for axis in range(3):
            modes = _modes((nodes[members] - centres[owner]) / scale, np.full(len(members), axis))
            turned[3 * members + axis] = np.einsum("nk,nkf->nf", modes, null.reshape(count, 6, free)[owner])
        motions.append(np.linalg.qr(turned)[0])
    return np.hstack(motions)


def _part_equations(mesh, fixed, merged, labels, body_of):
    """For each component of several rigid parts, the equations of ``check_parts_held``: (component, parts, blocks for
    ``rank_by_parts``, {tied node: (part, node)}, centres of the parts, length unit)."""
    tets = np.asarray(mesh.tets)
    identity = np.arange(mesh.num_nodes) if merged is None else np.asarray(merged)
    component_of = labels[tets[:, 0]]
    nodes = np.asarray(mesh.nodes, dtype=float)
    dofs = np.fromiter(fixed, dtype=int)
    held_nodes, held_axes = np.divmod(dofs, 3)
    for component in np.unique(component_of):
        inside = component_of == component
        own = np.unique(body_of[inside])
        if len(own) == 1:
            continue
        local = np.searchsorted(own, body_of[inside])
        count = len(own)
        members = np.unique(tets[inside])
        scale = max(float(np.ptp(nodes[members], axis=0).max()), np.finfo(float).tiny)
        # (identity, part, node) of every element node, unique: the parts at each identity are adjacent
        corner = tets[inside].ravel()
        triples = np.unique(np.column_stack((identity[corner], np.repeat(local, tets.shape[1]), corner)), axis=0)
        centres = np.zeros((count, 3))
        np.add.at(centres, triples[:, 1], nodes[triples[:, 2]])
        centres /= np.bincount(triples[:, 1], minlength=count)[:, None]
        blocks = []
        mine = labels[held_nodes] == component
        # a prescribed component holds every part at its node; one part per node suffices with the ties
        first_part = {}
        for node_id, part_id, node in triples.tolist():
            first_part.setdefault(node_id, (part_id, node))
        if np.any(mine):
            where = np.array([first_part[int(identity[n])] for n in held_nodes[mine]])
            for part_id in np.unique(where[:, 0]):
                chosen = where[:, 0] == part_id
                rows = _modes((nodes[held_nodes[mine][chosen]] - centres[part_id]) / scale, held_axes[mine][chosen])
                blocks.append(((int(part_id),), np.linalg.qr(rows, mode="r")[:6]))
        pairs = np.unique(triples[:, :2], axis=0)
        ident, first, size = np.unique(pairs[:, 0], return_index=True, return_counts=True)
        representative = np.empty(int(identity.max()) + 1, dtype=int)
        representative[identity] = np.arange(mesh.num_nodes)
        for node_id, start, k in zip(ident[size > 1], first[size > 1], size[size > 1]):
            point = nodes[representative[node_id]]
            p0 = pairs[start, 1]
            base = _modes(np.repeat(((point - centres[p0]) / scale)[None], 3, axis=0), np.arange(3))
            for q in pairs[start + 1:start + k, 1]:
                there = _modes(np.repeat(((point - centres[q]) / scale)[None], 3, axis=0), np.arange(3))
                blocks.append(((int(p0), int(q)), np.hstack((base, -there))))
        yield component, count, blocks, first_part, centres, scale


def check_constraints(mesh, fixed, bonds):
    count, labels = solid_components(mesh, bonds)
    dofs = np.array(list(fixed), dtype=int)
    nodes, axes = np.divmod(dofs, 3)
    basis = np.eye(3)
    for label in range(count):
        selected = labels[nodes] == label
        component_nodes = nodes[selected]
        component_axes = axes[selected]
        if len(component_nodes) >= 6:
            points = mesh.nodes[component_nodes]
            relative = points - points[0]
            length = np.max(np.abs(relative))
            if length > 0:
                translation = basis[component_axes]
                rotation = np.cross(relative / length, translation)
                if np.linalg.matrix_rank(np.column_stack((translation, rotation))) == 6:
                    continue
        raise ValueError(f"component {label} has unconstrained rigid-body modes")
    return count


def _reference_translations(mesh, fixed, bonds, springs):
    """Remove known translations before recovering small bulk strains and interface jumps."""
    _, bodies = solid_components(mesh, bonds)
    if springs is None:
        assembly = bodies
    else:
        _, assembly = solid_components(mesh, springs if bonds is None else springs + bonds)
    supports = np.fromiter(fixed, dtype=int)
    nodes, axes = np.divmod(supports, 3)
    values = np.fromiter(fixed.values(), dtype=float)
    translation = np.zeros_like(mesh.nodes)
    # Start with the assembly's translation for an unloaded, spring-supported
    # body. Bodies with their own prescribed component can use its own value.
    for labels in (assembly, bodies):
        for axis in range(3):
            selected = axes == axis
            order = np.argsort(np.abs(values[selected]), kind="stable")
            label, first = np.unique(labels[nodes[selected]][order], return_index=True)
            offsets = np.zeros(labels.max() + 1)
            offsets[label] = values[selected][order[first]]
            known = np.isin(labels, label)
            translation[known, axis] = offsets[labels[known]]
    return translation, bodies


def refuse_free_parts(mesh, fixed):
    """Refuse supports that leave a separate part of the mesh, or a part that meets the rest only along a line
    or at a point, a rigid motion: the stiffness at the start of a solve is then singular, and the factorization
    does not always say so. ``fixed``: the held components, 3 node + axis."""
    try:
        check_constraints(mesh, fixed, None)
    except ValueError as exc:
        if solid_components(mesh)[0] == 1:
            raise ValueError(f"{exc}: prescribed_displacement does not hold the body against its six rigid "
                             "motions") from None
        raise ValueError(f"{exc}: prescribed_displacement does not hold this separate part of the mesh; support "
                         "every separate part against its six rigid motions") from None
    parts, part_of = rigid_parts(mesh)
    if parts == 1:
        return
    components, labels = solid_components(mesh)
    if parts != components:
        try:
            check_parts_held(mesh, fixed, None, labels, part_of)
        except ValueError as exc:
            raise ValueError(f"{exc}; join them to the rest by a face, or support each of them") from None


def held_dofs(mesh, prescribed):
    """``constrained_dofs`` of a solve that starts from the undeformed stiffness, with ``refuse_free_parts``."""
    fixed = constrained_dofs(mesh, prescribed, allow_rigid_modes=True)
    refuse_free_parts(mesh, fixed)
    return fixed


def supported_dofs(mesh, prescribed, *, allow_rigid_modes=False):
    """Indices of prescribed (homogeneous) and free Cartesian displacement components."""
    fixed = constrained_dofs(mesh, prescribed, allow_rigid_modes=allow_rigid_modes)
    if any(value != 0 for value in fixed.values()):
        raise ValueError("structural dynamics require zero prescribed displacement")
    fixed = np.fromiter(fixed, dtype=int)
    return fixed, np.setdiff1d(np.arange(3 * mesh.num_nodes), fixed)


def load_vector(value, label, complex_amplitude=False):
    if complex_amplitude:
        refuse_live(value, label)
        vector = np.asarray(value)
        if vector.dtype.kind not in "iufc" or (isinstance(value, (list, tuple))
                and any(isinstance(v, (bool, np.bool_)) for v in value)):
            raise ValueError(f"{label} must contain finite numeric amplitudes")
        vector = np.asarray(vector, dtype=complex)
        if not np.all(np.isfinite(vector)):
            raise ValueError(f"{label} must contain finite numeric amplitudes")
    else:
        vector = real_array(value, label)
    if vector.shape != (3,):
        raise ValueError(f"{label} must be a Cartesian vector of three components")
    return vector


def body_force_rows(value, count, label="body_force_density", complex_amplitude=False):
    """A constant body force (3,) as ``load_vector`` gives it, or one per tetrahedron (count, 3) in N/m^3, broadcast
    to (count, 1, 3) against a tetrahedron's nodes; a (3,) value keeps its shape (3,), so its loads are those of
    a constant vector to the bit."""
    if complex_amplitude or np.ndim(value) != 2:
        return load_vector(value, label, complex_amplitude)
    rows = real_array(value, label)
    if rows.shape != (count, 3):
        raise ValueError(f"{label} must be a Cartesian vector of three components or one per tetrahedron "
                         f"({count}, 3), got {rows.shape}")
    return rows[:, None, :]


def traction_geometry(mesh, tag):
    if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
        raise ValueError(f"traction requires a nonempty exterior face tag, got {tag!r}")
    faces = mesh.tagged_faces[tag]
    points = mesh.nodes[faces[:, :3]]
    area = np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1) / 2
    return faces, area


#: the face rule of callable traction: Dunavant's 12-point rule, exact for polynomials of degree 6 on a triangle
TRACTION_RULE_DEGREE = 6


def outward_normals(nodes, tets, faces):
    """Unit outward normals (F, 3) of exterior faces (F, 3 corner ids), from the tetrahedron owning each face."""
    n = np.int64(len(nodes))
    local = ((1, 2, 3, 0), (0, 2, 3, 1), (0, 1, 3, 2), (0, 1, 2, 3))
    keys, opposite = [], []
    for a, b, c, o in local:
        tri = np.sort(tets[:, [a, b, c]], axis=1).astype(np.int64)
        keys.append((tri[:, 0]*n + tri[:, 1])*n + tri[:, 2])
        opposite.append(tets[:, o])
    keys, opposite = np.concatenate(keys), np.concatenate(opposite)
    order = np.argsort(keys, kind="stable")
    keys, opposite = keys[order], opposite[order]
    tri = np.sort(faces, axis=1).astype(np.int64)
    wanted = (tri[:, 0]*n + tri[:, 1])*n + tri[:, 2]
    where = np.searchsorted(keys, wanted)
    if np.any(where >= len(keys)) or np.any(keys[np.minimum(where, len(keys) - 1)] != wanted):
        raise ValueError("a traction face is not a face of the mesh")
    p = nodes[faces]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    inward = nodes[opposite[where]] - p.mean(axis=1)
    return np.where((np.einsum("fi,fi->f", normal, inward) > 0)[:, None], -normal, normal)


def callable_traction_load(nodes, tets, faces, field, *, quadratic):
    """Nodal loads sum_q w_q |F| N_i(q) t(q, n) of a callable traction on straight faces (F, 3) or (F, 6).

    ``field(points (Q, 3), outward_normals (Q, 3)) -> (Q, 3)`` in Pa is called once with every point of the
    tag; Dunavant's degree-6 rule (12 points per face) integrates N_i t exactly when t is a polynomial of
    degree up to 6 - p (5 on P1 faces, 4 on P2 faces)."""
    corners = faces[:, :3]
    bary, weights = triangle_symmetric_rule(TRACTION_RULE_DEGREE)
    p = nodes[corners]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)/2
    points = np.einsum("qa,fad->fqd", bary, p)
    normals = np.broadcast_to(outward_normals(nodes, tets, corners)[:, None, :], points.shape)
    count = points.shape[0]*points.shape[1]
    values = field(points.reshape(-1, 3).copy(), normals.reshape(-1, 3).copy())
    values = np.asarray(values)
    if values.dtype.kind not in "iuf" or values.shape != (count, 3) or not np.all(np.isfinite(values)):
        raise ValueError(f"a traction callback must return finite real values of shape ({count}, 3) in Pa")
    values = values.astype(float).reshape(points.shape)
    if quadratic:
        lam = bary
        shape = np.concatenate([lam*(2*lam - 1), 4*np.stack([lam[:, 0]*lam[:, 1], lam[:, 1]*lam[:, 2],
                                                               lam[:, 2]*lam[:, 0]], axis=1)], axis=1)
    else:
        shape = bary
    local = np.einsum("f,q,qi,fqd->fid", area, weights, shape, values)
    load = np.zeros((len(nodes), 3))
    np.add.at(load, faces, local)
    return load


class NodalLoad:
    """Forces (N, 3) in N at the vertices of a mesh, given in place of a traction on a face tag: a load that is already
    integrated with the shape functions of the mesh's faces, as the one of ``galerkin._fluid_load3d``. Four-node or straight
    ten-node tetrahedra (then at every ten-node dof); not public."""

    def __init__(self, force):
        self.force = np.array(force, dtype=float)

    def on(self, mesh, faces):
        """The forces, after checking that they are finite and act on nodes of ``faces`` only."""
        off = np.ones(mesh.num_nodes, dtype=bool)
        off[np.unique(faces)] = False
        if self.force.shape != (mesh.num_nodes, 3) or not np.all(np.isfinite(self.force)) or np.any(self.force[off]):
            raise ValueError(f"a nodal load must be finite, of shape ({mesh.num_nodes}, 3), and zero off the faces of its tag")
        return self.force


def applied_load(mesh, volumes, body_force_density, traction, *, complex_amplitude=False):
    force = np.zeros((mesh.num_nodes, 3), dtype=complex if complex_amplitude else float)
    if body_force_density is not None:
        body = body_force_rows(body_force_density, len(mesh.tets), complex_amplitude=complex_amplitude)
        np.add.at(force, mesh.tets, volumes[:, None, None] * body / 4)
    if traction is None:
        return force
    if not isinstance(traction, Mapping):
        raise ValueError("traction must map exterior face tags to Cartesian vectors")
    for tag, value in traction.items():
        faces, area = traction_geometry(mesh, tag)
        if isinstance(value, NodalLoad):
            force += value.on(mesh, faces)
            continue
        if callable(value):
            if complex_amplitude:
                raise ValueError("traction callbacks are not taken by harmonic solves; give constant amplitudes")
            force += callable_traction_load(mesh.nodes, mesh.tets, faces, value, quadratic=False)
            continue
        np.add.at(force, faces, area[:, None, None] * load_vector(value, "traction", complex_amplitude) / 3)
    return force


def stiffness_matrix(mesh, gradients, volumes, shear, lame, tensor=None):
    """Assemble C acting on the symmetric gradients of the 12 local vector bases.

    Above ``p1csr.COO_UP_TO`` tetrahedra the element blocks are added straight into the CSR data, a
    chunk of tetrahedra at a time (``core.p1csr``), so the peak memory is the matrix plus one chunk;
    up to it through one COO list, as before. ``tensor`` (T, 6, 6), when given, replaces the two moduli.
    """
    count = len(mesh.tets)
    if tensor is not None:
        def anisotropic(start, stop):
            blocks = _anisotropic3d.element_blocks(tensor[start:stop], gradients[start:stop])
            return blocks.swapaxes(2, 3) * volumes[start:stop, None, None, None, None]
        return _assembled(mesh, anisotropic)
    shear = np.broadcast_to(shear, (count,))
    lame = np.broadcast_to(lame, (count,))
    identity = np.eye(3)
    if count <= p1csr.COO_UP_TO:
        direct = np.einsum("tai,tbj->taibj", gradients, gradients)
        swapped = direct.transpose(0, 1, 4, 3, 2)
        dot = np.einsum("tai,tbi->tab", gradients, gradients)
        blocks = ((lame * volumes)[:, None, None, None, None] * direct
                  + (shear * volumes)[:, None, None, None, None]
                  * (swapped + dot[:, :, None, :, None] * identity[None, :, None, :]))
        indices = (3 * mesh.tets[:, :, None] + np.arange(3)).reshape(-1, 12)
        return sparse.coo_matrix((blocks.ravel(), (np.repeat(indices, 12, axis=1).ravel(),
                                                    np.tile(indices, (1, 12)).ravel())),
                                 shape=(3 * mesh.num_nodes, 3 * mesh.num_nodes)).tocsr()

    def element(start, stop):
        g, v = gradients[start:stop], volumes[start:stop]
        direct = np.einsum("tai,tbj->taibj", g, g)
        swapped = direct.transpose(0, 1, 4, 3, 2)
        dot = np.einsum("tai,tbi->tab", g, g)
        return ((lame[start:stop] * v)[:, None, None, None, None] * direct
                + (shear[start:stop] * v)[:, None, None, None, None]
                * (swapped + dot[:, :, None, :, None] * identity[None, :, None, :]))

    pattern = p1csr.NodePattern(mesh.tets, mesh.num_nodes)
    data, indices, indptr = p1csr.vector_csr(pattern, mesh.tets, element, 144 * count)
    del pattern
    return sparse.csr_matrix((data, indices, indptr), shape=(3 * mesh.num_nodes, 3 * mesh.num_nodes))


def _assembled(mesh, element):
    """The (3N, 3N) CSR matrix of ``element(start, stop)`` blocks (t, a, i, b, j), by the two routes above."""
    count, size = len(mesh.tets), 3 * mesh.num_nodes
    if count <= p1csr.COO_UP_TO:
        indices = (3 * mesh.tets[:, :, None] + np.arange(3)).reshape(-1, 12)
        return sparse.coo_matrix((element(0, count).ravel(), (np.repeat(indices, 12, axis=1).ravel(),
                                                              np.tile(indices, (1, 12)).ravel())),
                                 shape=(size, size)).tocsr()
    pattern = p1csr.NodePattern(mesh.tets, mesh.num_nodes)
    data, indices, indptr = p1csr.vector_csr(pattern, mesh.tets, element, 144 * count)
    del pattern
    return sparse.csr_matrix((data, indices, indptr), shape=(size, size))


def mass_matrix(mesh, density):
    """Consistent vector mass with the same node-major Cartesian ordering as stiffness."""
    return sparse.kron(assemble_mass_3d(mesh, density), sparse.eye(3), format="csr")


def element_geometry(mesh):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("3D elasticity takes a galerkin.Mesh3D")
    mesh.check()
    if not mesh.num_tets:
        raise ValueError("elasticity needs at least one tetrahedron")
    try:
        gradients, volumes = _tet_gradients(mesh)
    except np.linalg.LinAlgError as exc:
        raise ValueError("elasticity needs nondegenerate tetrahedra") from exc
    if not np.all(np.isfinite(gradients)) or not np.all(np.isfinite(volumes) & (volumes > 0)):
        raise ValueError("elasticity needs finite tetrahedra with positive volumes")
    refuse_subnormal_volumes(volumes)
    return gradients, volumes


def elastic_moduli(mesh, youngs_modulus, poisson_ratio):
    young = region_property(mesh, youngs_modulus, "youngs_modulus", positive=True, elements=True)
    poisson = region_property(mesh, poisson_ratio, "poisson_ratio", positive=False, elements=True)
    if np.any((poisson <= -1) | (poisson >= 0.5)):
        raise ValueError("poisson_ratio must lie strictly between -1 and 0.5")
    shear = young / (2 * (1 + poisson))
    lame = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    return young, poisson, shear, lame


#: tetrahedra per block of ``strain_stress``: its temporaries are several times its results
STRESS_BLOCK = 65_536


def strain_stress(mesh, displacement, gradients, shear, lame, thermal_strain=None, tensor=None):
    """(T, 3, 3) strain and stress, computed in blocks of ``STRESS_BLOCK`` tetrahedra (each tetrahedron's numbers
    do not depend on the block it is in)."""
    count = len(mesh.tets)
    if count <= STRESS_BLOCK:
        return _strain_stress_block(mesh, displacement, gradients, shear, lame, thermal_strain, tensor)
    strain = stress = None
    for start in range(0, count, STRESS_BLOCK):
        part = slice(start, start + STRESS_BLOCK)
        values = _strain_stress_block(SimpleNamespace(tets=mesh.tets[part]), displacement, gradients[part],
                                      *(None if v is None else v[part] for v in (shear, lame, thermal_strain, tensor)))
        if strain is None:
            strain, stress = (np.empty((count, 3, 3), dtype=v.dtype) for v in values)
        strain[part], stress[part] = values
    return strain, stress


def _strain_stress_block(mesh, displacement, gradients, shear, lame, thermal_strain, tensor):
    # The P1 basis gradients sum to zero. Form relative displacements first
    # to remove even a large rigid translation before taking the gradient.
    differences = displacement[mesh.tets[:, 1:]] - displacement[mesh.tets[:, :1]]
    gradient = np.einsum("tai,taj->tij", differences, gradients[:, 1:])
    if tensor is not None:
        strain = (gradient + gradient.transpose(0, 2, 1)) / 2
        elastic = _anisotropic3d.components(strain)
        if thermal_strain is not None:
            elastic = elastic - thermal_strain
        return strain, _anisotropic3d.stress_tensor(tensor, elastic)
    return stress_from_gradient(gradient, shear, lame, thermal_strain)


def stress_from_gradient(gradient, shear, lame, thermal_strain):
    strain = (gradient + gradient.transpose(0, 2, 1)) / 2
    elastic_strain = strain
    if thermal_strain is not None:
        elastic_strain = strain - thermal_strain[:, None, None] * np.eye(3)
    stress = (2 * shear[:, None, None] * elastic_strain
              + (lame * np.trace(elastic_strain, axis1=1, axis2=2))[:, None, None] * np.eye(3))
    return strain, stress


def refuse_mechanical_text(youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density, traction):
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("traction", traction)):
        refuse_text(name, value)


def refine(step, sizes, apply, correction):
    """Apply ``step`` and further corrections until they are settled or stop shrinking; the sizes of what is left.

    apply(step) changes the solution; correction() returns the next (step, sizes) of the changed solution. The
    largest component need not shrink at every step of a converging refinement: it has stopped only when
    ``ROUNDING_PATIENCE`` steps in a row bring no new smallest correction. What is left is the size of the last
    correction, or the sum of those that would follow at the ratio of the last two where that is more."""
    smallest, waited, before, applied = np.max(sizes / ROUNDING_REFUSED), 0, None, None
    for count in range(1, ROUNDING_STEPS + 1):
        apply(step)
        before, applied = applied, step
        if np.all(sizes <= (ROUNDING_KEPT if count == 1 else ROUNDING_SETTLED)) or count == ROUNDING_STEPS:
            break
        step, following = correction()
        size = np.max(following / ROUNDING_REFUSED)
        waited = 0 if size < smallest else waited + 1
        smallest = min(size, smallest)
        if waited == ROUNDING_PATIENCE or not np.isfinite(size):
            break
        sizes = following
    return sizes * _following(before, applied)


def _following(before, applied):
    """The corrections still to come over the last one, ``applied``, at its signed ratio to the one ``before``; at
    least 1, which corrections of alternating sign do not reach."""
    largest = 0.0 if before is None else np.max(np.abs(before), initial=0.0)
    if not largest > 0.0:
        return 1.0
    before = before / largest
    ratio = min(np.vdot(before, applied / largest).real / np.vdot(before, before).real, ROUNDING_RATE)
    return max(1.0, ratio / (1 - ratio))


def accepted_rounding(sizes, what="elasticity", fields=("displacement", "strain"), advice=ROUNDING_ADVICE):
    """``sizes`` of the last correction as a tuple; ``ValueError`` above ``ROUNDING_REFUSED``. ``what``: the solve;
    ``fields``: what the two sizes measure; ``advice``: what to do about it."""
    if not np.all(sizes <= ROUNDING_REFUSED):
        raise ValueError(f"{what}: rounding leaves the {fields[0]} unresolved: the correction left is "
                         f"{sizes[0]:.1e} of the largest {fields[0]} (limit {ROUNDING_REFUSED[0]:g}) and "
                         f"{sizes[1]:.1e} of the largest {fields[1]} among similar elements (limit {ROUNDING_REFUSED[1]:g}). "
                         + advice)
    return tuple(float(v) for v in sizes)


def similar_elements(volumes, regions, bodies):
    """``(group of each element, number of groups, element size)``: one group per region, connected body (``bodies``:
    the number of each element's) and octave of size."""
    length = np.cbrt(volumes)
    octave = np.floor(np.log2(length)).astype(np.int64)
    octave -= octave.min()
    regions = np.zeros(len(length), dtype=np.int64) if regions is None else np.asarray(regions)
    kind = regions * (int(np.max(bodies)) + 1) + bodies
    _, group = np.unique(kind * (int(octave.max()) + 1) + octave, return_inverse=True)
    return group, int(group.max()) + 1, length


def correction_sizes(change, displacement, scale, corners, similar, gradient, free_strain=None):
    """``[displacement, strain]`` size of the nodal correction ``change`` (N, 3): its largest component relative to
    ``scale``, and, over the groups of ``similar_elements``, the largest of its strain relative to theirs.

    corners: the vertices of each element; gradient(part, values): displacement gradients (..., 3, 3) of the elements
    ``part`` from their vertex values, one or several points an element. free_strain: the thermal strain by element
    (T, ...), which sets a strain and, over an element, a displacement where the supports leave no other: a heated
    block held all round has stress and no displacement."""
    group, count, length = similar
    size = np.max(np.abs(change), initial=0.0)
    largest = np.zeros((3, count))                              # strain of the correction, of the solution, its floor
    if free_strain is not None:
        free = np.abs(free_strain).reshape(len(length), -1).max(axis=1)
        scale = max(scale, np.max(free * length))
        np.maximum.at(largest[1], group, free)
    for start in range(0, len(corners), ROUNDING_BLOCK):
        part = slice(start, start + ROUNDING_BLOCK)
        for row, field in enumerate((change, displacement)):
            values = field[corners[part]]
            slope = gradient(part, values - values[:, :1])
            strain = np.abs(slope + slope.swapaxes(-1, -2)).reshape(len(values), -1).max(axis=1) / 2
            np.maximum.at(largest[row], group[part], strain)
        np.maximum.at(largest[2], group[part], np.max(np.abs(values), axis=(1, 2)) / length[part])
    reference = np.maximum(largest[1], ROUNDING_STRAIN_FLOOR * largest[2])
    strained = largest[0] > 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.array([np.divide(size, scale) if size else 0.0,
                         np.max(largest[0][strained] / reference[strained], initial=0.0)])


class ElasticEquilibrium:
    """One elastic operator, factored on the supported independent displacements."""

    refinement = None   # of the last solve: "solved" or "skipped" against the element stresses, None without one
    tensor = None       # (T, 6, 6) stiffness of an anisotropic solid; None: isotropic, shear and lame

    def __init__(self, mesh, *, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None,
                 prescribed_displacement, body_force_density=None, traction=None, bonded_interfaces=None,
                 interface_normal_stiffness=None, interface_tangential_stiffness=None, preconditioner="diagonal",
                 direct_fallback=True, correction=False, first_pause=None):
        refuse_mechanical_text(youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density, traction)
        if not isinstance(correction, bool):
            raise TypeError("correction must be True or False")
        self.preconditioner = preconditioner_option(preconditioner)
        self.pause = pause_option(first_pause)
        self.mesh = mesh
        self.direct_fallback = direct_fallback_option(direct_fallback)
        _anisotropic3d.require_one_material(youngs_modulus, poisson_ratio, elasticity_tensor)
        self.gradients, self.volumes = element_geometry(mesh)
        if elasticity_tensor is None:
            young, poisson, self.shear, self.lame = elastic_moduli(mesh, youngs_modulus, poisson_ratio)
            self.pressure_per_strain = young / (1 - 2 * poisson)
        else:
            self.tensor = _anisotropic3d.tensor_table(mesh, elasticity_tensor)
            self.shear = self.lame = None
        self.section_space = SectionSpace(mesh, self.gradients, self.shear, self.lame, tensor=self.tensor)
        self.applied = applied_load(mesh, self.volumes, body_force_density, traction)
        geometry = interface_geometry(mesh, bonded_interfaces, interface_normal_stiffness,
                                      interface_tangential_stiffness, traction)
        self.stiffness = stiffness_matrix(mesh, self.gradients, self.volumes, self.shear, self.lame, self.tensor)
        self._prepare(mesh, prescribed_displacement, geometry, refine_unbonded=correction)

    def _prepare(self, mesh, prescribed_displacement, geometry, *, refine_unbonded=False):
        """Condense ties, lift prescribed motions, and factor the supported system once."""
        self.refine_unbonded = refine_unbonded
        bonds, springs, interfaces, matched = geometry
        connections = bonds
        if springs is not None:
            connections = springs if bonds is None else bonds + springs
        fixed, components = _supported_components(mesh, prescribed_displacement, connections)
        # Every supported component has supports of rank 6; a component of several rigid parts (one
        # hanging on the rest by a node or along a line) is held only if the parts' motions are. Nodes
        # of a spring interface count as tied here: both its stiffnesses are positive, so a displacement
        # without energy is continuous across it.
        merged = None if connections is None else connected_components(connections, directed=False)[1]
        parts, part_of = rigid_parts(mesh, merged)
        if parts != components:
            check_parts_held(mesh, fixed, merged, solid_components(mesh, connections)[1], part_of)
        self.supports = np.array(sorted(fixed), dtype=int)
        reduced = self.stiffness
        self.dofs = np.arange(reduced.shape[0])
        self.tied_nodes = None
        self.bond_sides = None
        if bonds is not None:
            count, groups = connected_components(bonds, directed=False)
            self.tied_nodes = np.bincount(groups)[groups] > 1
            self.dofs = (3 * groups[:, None] + np.arange(3)).ravel()
            entries = self.stiffness.tocoo()
            reduced = sparse.coo_matrix((entries.data, (self.dofs[entries.row], self.dofs[entries.col])),
                                        shape=(3 * count, 3 * count)).tocsr()
        if connections is not None:
            side_groups = groups if springs is None else connected_components(connections, directed=False)[1]
            self.bond_sides = bond_sides(mesh, interfaces, side_groups)

        held = self.dofs[self.supports]
        if np.unique(held).size != held.size:
            raise ValueError("prescribe each bonded displacement component on only one node of its tied group; "
                             "multiple supports give conflicting data or an ambiguous bond force")
        self.free = np.setdiff1d(np.arange(reduced.shape[0]), held)
        self.prescribed = np.zeros(reduced.shape[0])
        self.prescribed[held] = [fixed[dof] for dof in self.supports]
        self.translation = None
        if matched or refine_unbonded:
            self.held_copies = np.flatnonzero(np.isin(self.dofs, held))
            self.held_values = self.prescribed[self.dofs[self.held_copies]]
            world_prescribed = self.prescribed.copy()
            self.translation, bodies = _reference_translations(mesh, fixed, bonds, springs)
            independent_bodies = np.empty(len(self.prescribed), dtype=int)
            independent_bodies[self.dofs] = np.repeat(bodies, 3)
            self.free_bodies = independent_bodies[self.free]
            self.num_bodies = int(bodies.max()) + 1
            self.prescribed[held] -= self.translation.ravel()[self.supports]
        self.fixed_load = (reduced @ self.prescribed)[self.free]       # prescribed is zero off the held rows
        if not np.all(np.isfinite(reduced.data)) or not np.all(np.isfinite(self.fixed_load)):
            raise ValueError("elastic stiffness or prescribed displacement load exceeds floating-point range")
        self.spring = None
        self.patches = None
        if matched:
            self.spring = ElasticInterface(mesh, matched, self.stiffness, self.dofs,
                                           self.free, self.prescribed, self.translation, world_prescribed)
            self.patches = ElasticPatches(self.bond_sides, interfaces[-len(matched):], matched)
            prescribed_scale = abs(self.stiffness) @ np.abs(self.prescribed[self.dofs])
            grouped_scale = np.bincount(self.dofs, weights=prescribed_scale, minlength=self.prescribed.size)
            self.prescribed_roundoff = 64 * np.finfo(float).eps * self._body_maximum(grouped_scale)
        operator = _free_block(reduced, self.free)
        if self.spring is not None and np.any(self.spring.unknown):
            operator = self.spring.matrix(operator.tocsc())
        dissected = of_components(self._node_places(reduced.shape[0] // 3), self.free, DEFINITE_COUPLINGS, definite=True)
        # Above the threshold a symmetric free block (no spring interface) that is positive definite by
        # what was checked (every supported component is one rigid body: no part hangs on a node or a
        # line; such an operator is refused above unless its parts are held), of a body that
        # does not reach far from its supports, is solved per right-hand side by the iteration of _spd_solve,
        # accepted by a correction of at most CORRECTION_LIMIT of the largest unknown; this
        # factorization is then built only when that is not accepted. A body that reaches further
        # than REACH_LIMIT converges slowly and its factorization is cheap: it is factored here.
        # A first solve still not converged at three fifths of the cap leaves too little for its correction
        # and goes to the factorization there (stop_early); without the factorization it runs to the cap.
        # preconditioner="amg" changes only the preconditioner of that iteration (_amg.elastic_preconditioner,
        # built once per operator); which systems are iterated, and everything that decides, is the same.
        # "diagonal_then_amg" iterates with the diagonal and, only where that does not converge, once more with AMG
        # before the factorization: what the diagonal solves keeps its bits.
        # first_pause (iterations, decide) asks decide once, at that iteration of the first right-hand side's first
        # run, whether to factor there (_spd_solve.Pause); answered otherwise, or never asked, nothing changes. It is
        # not asked with direct_fallback=False, whose iteration may not be factored.
        #
        # direct_fallback=False (above the threshold only; at or below it the argument changes nothing): the
        # iteration alone solves, whatever the reach, and nothing is ever factored. A right-hand side the
        # iteration does not accept, and an operator the iteration cannot be given, are refused.
        #
        # before_factorization (above the threshold, ten-node elements): asked with the unknowns right before a
        # factorization begins; False: nothing is factored, as with direct_fallback=False from there on. With it, a body
        # that reaches far whose Cholesky factor is refused (nearly singular) is iterated before the general factor,
        # which takes several times the memory; without it, that factor follows at once.
        unknowns = int(self.free.size)
        no_fallback = not self.direct_fallback and unknowns > _spd_solve.ITERATIVE_ABOVE
        asked = getattr(self, "before_factorization", None) if unknowns > _spd_solve.ITERATIVE_ABOVE else None

        def iterable():
            return (parts if springs is None    # the count on perfect ties alone, as before springs counted
                    else rigid_bodies(mesh, None if bonds is None else groups)) == components

        def not_factored():
            return refuse_factor(unknowns, getattr(self.factor, "stopped", None))

        def factored():
            block = operator.tocsc()
            return not_factored() if asked is not None and asked(unknowns) is False else _definite_factor(block, dissected)
        direct, at_once = not_factored if no_fallback else factored, None
        if (asked is not None and not no_fallback and self.spring is None
                and support_reach(mesh.nodes, self.supports) > REACH_LIMIT and iterable()):
            block = operator.tocsc()
            if asked(unknowns) is False:
                no_fallback, direct = True, not_factored
            else:
                at_once = dissected(_scipy_splu, block)
                if at_once is not None:
                    _note(at_once)
                elif not dissected.pays:         # too thin for dense fronts: the general factor is the cheap one
                    at_once = factor_operator(block)
                else:
                    dissected.release()
                    direct = lambda: factor_operator(operator.tocsc())                           # noqa: E731
            block = None
        if at_once is not None:
            self.factor = at_once
        elif (self.spring is None and unknowns > _spd_solve.ITERATIVE_ABOVE
                and (no_fallback or asked is not None or support_reach(mesh.nodes, self.supports) <= REACH_LIMIT)
                and iterable()):
            if getattr(self, "preconditioner", "diagonal") == "amg":
                build = _amg_builder(mesh, reduced, held, None if bonds is None else groups)
                self.factor = _spd_solve.RepeatedSolve(operator, direct, correction_limit=CORRECTION_LIMIT,
                                                       preconditioner=build, stop_early=not no_fallback,
                                                       cap=_spd_solve.amg_iteration_cap(unknowns),
                                                       pause=None if no_fallback else getattr(self, "pause", None))
            else:
                rescue = {}
                if getattr(self, "preconditioner", "diagonal") == "diagonal_then_amg":
                    rescue["rescue"] = (_amg_builder(mesh, reduced, held, None if bonds is None else groups),
                                        _spd_solve.amg_iteration_cap(unknowns))
                self.factor = _spd_solve.RepeatedSolve(operator, direct, correction_limit=CORRECTION_LIMIT,
                                                       stop_early=not no_fallback,
                                                       pause=None if no_fallback else getattr(self, "pause", None), **rescue)
        elif no_fallback:
            raise ValueError(_NO_FALLBACK.format(unknowns=unknowns, why="this system cannot be given to the "
                                                 "iteration (a spring interface, or parts joined by less than a face)"))
        else:
            self.factor = (None if not self.free.size else _definite_factor(operator.tocsc(), dissected) if self.spring is None
                           else factor_operator(operator.tocsc(), spd=False))

    def _node_places(self, count):
        """(count, 3) the places of the independent nodes: tied nodes share one."""
        places = np.empty((count, 3))
        places[self.dofs[::3] // 3] = self.mesh.nodes
        return places

    _similar = None

    def _correction_sizes(self, step, independent, displacement, free_strain):
        """``correction_sizes`` of a step of the free unknowns. Displacements are measured from the reference
        translation where there is one, but not below its rounding."""
        linear = getattr(self.mesh, "linear_mesh", self.mesh)
        if self._similar is None:
            # the straight elements with the same vertices: strains are compared, not integrated
            self._straight = (self.gradients, self.volumes) if linear is self.mesh else element_geometry(linear)
            volumes = self._straight[1]
            self._similar = similar_elements(volumes, linear.regions, solid_components(linear)[1][linear.tets[:, 0]])
        scale = np.max(np.abs(independent), initial=0.0)
        if self.translation is not None:
            scale = max(scale, 1e-12 * np.max(np.abs(self.translation), initial=0.0))
        change = np.zeros(len(self.prescribed))
        change[self.free] = step
        gradients = self._straight[0]
        return correction_sizes(change[self.dofs].reshape(-1, 3), displacement, scale, linear.tets, self._similar,
                                lambda part, values: np.einsum("tai,taj->tij", values[:, 1:], gradients[part, 1:]),
                                free_strain)

    def _body_maximum(self, grouped):
        """Free-equation infinity norm on each solid connected by perfect ties."""
        values = np.zeros(self.num_bodies)
        np.maximum.at(values, self.free_bodies, grouped[self.free])
        return values

    def _bonded_fields(self, independent, thermal_strain):
        displacement = independent[self.dofs].reshape(-1, 3)
        tets = self.mesh.tets
        strain, stress = strain_stress(self.mesh, displacement, self.gradients,
                                       self.shear, self.lame, thermal_strain, self.tensor)
        element_force = np.einsum("tij,taj,t->tai", stress, self.gradients, self.volumes)
        residual = -self.applied
        np.add.at(residual, tets, element_force)
        return displacement, strain, stress, residual, element_force

    def relaxed_strain(self, stress, rtol):
        """The strain (T, 3, 3) of the displacement that answers the initial ``stress`` (T, 3, 3) with every support at zero and no
        other load, solved with the operator this instance has: for linear cells without a bond. Where that operator iterates it
        stops at the relative residual ``rtol``: for a judgement, never for an answer."""
        force = np.zeros((self.mesh.num_nodes, 3))
        np.add.at(force, self.mesh.tets, -np.einsum("t,tij,taj->tai", self.volumes, stress, self.gradients))
        independent = np.zeros_like(self.prescribed)
        if self.factor is not None:
            load = np.bincount(self.dofs, weights=force.ravel(), minlength=independent.size)
            found = None
            if isinstance(self.factor, _spd_solve.RepeatedSolve):
                found = self.factor.rough(load[self.free], rtol)
                if found is None:
                    self.factor.restart()            # what a new instance would do: its iterations count from zero
            independent[self.free] = self.factor.solve(load[self.free]) if found is None else found
        if not np.all(np.isfinite(independent)):
            raise ValueError("elasticity result exceeds floating-point range")
        return strain_stress(self.mesh, independent[self.dofs].reshape(-1, 3), self.gradients, self.shear, self.lame)[0]

    def _load(self, thermal_strain):
        rhs = self.applied.copy()
        if thermal_strain is not None and self.tensor is not None:
            stress = _anisotropic3d.stress_tensor(self.tensor, thermal_strain)
            np.add.at(rhs, self.mesh.tets, np.einsum("t,tij,taj->tai", self.volumes, stress, self.gradients))
        elif thermal_strain is not None:
            pressure = self.pressure_per_strain * thermal_strain
            np.add.at(rhs, self.mesh.tets, (pressure * self.volumes)[:, None, None] * self.gradients)
        return rhs

    def _add_internal_magnitudes(self, force_scale, element_force):
        np.add.at(force_scale, self.mesh.tets, np.abs(element_force))

    def fields(self, thermal_strain=None, *, temperature_delta=None, expansion=None, swelling=None):
        """The result's fields, with ``_solver_path``: what this solve did (``solver_path``)."""
        out = self._accepted_fields(thermal_strain, temperature_delta=temperature_delta, expansion=expansion,
                                    swelling=swelling)
        out["_solver_path"] = self.solver_path()
        out["_refinement"] = self.refinement
        out["_rounding"] = self.rounding
        return out

    def solver_path(self):
        """``{preconditioner, iterations, factorized}`` of the last solve: the iteration's preconditioner ("diagonal"
        or "amg") and its iterations, 0 and None when nothing was iterated, and whether a factorization was used."""
        solver = self.factor
        if isinstance(solver, _spd_solve.RepeatedSolve):
            iterated = solver.iterations > 0
            used = getattr(self, "preconditioner", "diagonal")
            if used == "diagonal_then_amg":                                   # the one that solved, or was tried last
                used = "amg" if solver.rescued else "diagonal"
            return MappingProxyType({"preconditioner": used if iterated else None,
                                     "iterations": int(solver.iterations), "factorized": bool(solver.factorizations)})
        return MappingProxyType({"preconditioner": None, "iterations": 0, "factorized": solver is not None})

    def _accepted_fields(self, thermal_strain=None, *, temperature_delta=None, expansion=None, swelling=None):
        solver = self.factor
        if not isinstance(solver, _spd_solve.RepeatedSolve):
            return self._fields(thermal_strain, temperature_delta=temperature_delta, expansion=expansion,
                                swelling=swelling)
        before = solver.iterated
        try:
            return self._fields(thermal_strain, temperature_delta=temperature_delta, expansion=expansion,
                                swelling=swelling)
        except ValueError:
            if solver.iterated == before:           # nothing here came from the iteration: the refusal stands
                raise
        solver.use_direct()                         # a check failed on an iterated result: the direct solve decides
        return self._fields(thermal_strain, temperature_delta=temperature_delta, expansion=expansion,
                            swelling=swelling)

    def _fields(self, thermal_strain=None, *, temperature_delta=None, expansion=None, swelling=None):
        mesh = self.mesh
        self.refinement = None
        rhs = self._load(thermal_strain)
        independent = self.prescribed.copy()
        reduced_load = np.bincount(self.dofs, weights=rhs.ravel(), minlength=independent.size)
        spring = self.spring
        scaled_jump = spring.initial.copy() if spring is not None else None
        if self.factor is not None:
            free_load = reduced_load[self.free] - self.fixed_load
            solution = self.factor.solve(spring.load(free_load) if spring is not None else free_load)
            independent[self.free] = solution[:self.free.size]
            if spring is not None:
                scaled_jump[spring.unknown] += solution[self.free.size:]
        spring_force = None

        def evaluate():
            nonlocal displacement, strain, stress, residual, element_force, spring_force, face_loads
            displacement, strain, stress, residual, element_force = self._bonded_fields(independent, thermal_strain)
            if not checked and thermal_strain is not None:
                # against the load as it was assembled: a correction must not hide that the two differ
                residual = self._bonded_fields(independent, None)[3] + self.applied - rhs
            if spring is not None:
                spring_force, face_loads = spring.forces(scaled_jump)

        def correction():
            effective = residual if spring is None else residual - spring_force
            imbalance = np.bincount(self.dofs, weights=effective.ravel(), minlength=independent.size)[self.free]
            if spring is not None:
                imbalance = np.r_[imbalance, spring.compatibility_error(displacement, scaled_jump)]
            # On ten-node tetrahedra an imbalance no larger than what the load's own iteration may leave is not
            # solved: it would cost as much as the load. One check fewer: an error of the load's solve that moves a
            # loosely held body almost as a whole leaves so little force that it can stay unseen (to 3e-8 of the largest).
            if (self.refinement is None and self.refine_unbonded and isinstance(self.factor, _spd_solve.RepeatedSolve)
                    and self.factor.negligible(imbalance, free_load)):
                self.refinement = "skipped"
                return None, None
            step = self.factor.solve(imbalance)
            return step, self._correction_sizes(step[:self.free.size], independent, displacement, thermal_strain)

        def apply(step):
            independent[self.free] -= step[:self.free.size]
            if spring is not None:
                scaled_jump[spring.unknown] -= step[self.free.size:]
            evaluate()

        displacement = strain = stress = residual = element_force = face_loads = None
        checked = self.bond_sides is not None or self.refine_unbonded
        evaluate()
        sizes = np.zeros(2) if self.factor is None else None    # nothing solved: nothing rounded by a solve
        if checked and self.factor is not None:
            # A small interface resultant can be sensitive to cancellation in the assembled stiffness and thermal
            # load: one correction against the physical element stresses is always applied, reusing the same LU.
            step, sizes = correction()
            if step is not None:
                self.refinement = "solved"
                sizes = refine(step, sizes, apply, correction)
        elif not checked:
            refined = False
            if self.factor is not None and not isinstance(self.factor, _spd_solve.RepeatedSolve):
                step, sizes = correction()
                refined = not np.all(sizes <= ROUNDING_KEPT)
                if refined:
                    sizes = refine(step, sizes, apply, correction)
            if not refined:
                residual = (self.stiffness @ displacement.ravel() - rhs.ravel()).reshape(-1, 3)
        self.rounding = None if sizes is None else accepted_rounding(sizes)
        # Summing virtual work on equal displacements gives the external support
        # reaction. The remaining force on each original trace node is the net
        # force exerted on it by its neighbors, also at a multi-body junction.
        effective = residual if spring is None else residual - spring_force
        grouped = np.bincount(self.dofs, weights=effective.ravel(), minlength=independent.size)
        reaction = np.zeros_like(residual)
        reaction.ravel()[self.supports] = grouped[self.dofs[self.supports]]
        bond = spring_force
        if self.tied_nodes is not None:
            bond = np.zeros_like(residual)
            bond[self.tied_nodes] = effective[self.tied_nodes]
            # At a supported copy the bond balances its neighbors. Summing
            # their forces directly preserves a small bond force in the
            # presence of a much larger load applied at the support itself.
            bond.ravel()[self.supports] = 0.
            neighbors = np.bincount(self.dofs, weights=bond.ravel(), minlength=independent.size)
            bond.ravel()[self.supports] = -neighbors[self.dofs[self.supports]]
            if spring is not None:
                bond += spring_force
        if self.bond_sides is not None or self.refine_unbonded:
            row_scale = abs(self.stiffness) @ np.abs(displacement.ravel()) + np.abs(rhs.ravel())
            if spring is not None:
                row_scale += np.abs(spring_force.ravel())
            scale = np.bincount(self.dofs, weights=row_scale, minlength=independent.size)
            # Measure the free residual in the infinity norm. Individual
            # transverse equations can have zero physical load, while a
            # nonzero prescribed translation contributes stiffness roundoff.
            free_error = np.max(np.abs(grouped[self.free]), initial=0.)
            if (not np.all(np.isfinite(scale)) or (bond is not None and not np.all(np.isfinite(bond)))
                    or free_error > 1e-10 * np.max(scale[self.free], initial=0.)):
                raise ValueError("bonded elasticity failed the normalized free equilibrium check")
        if spring is not None:
            # Test physical loads: a very soft spring can allow nearly rigid
            # motion far larger than the strain-producing displacement. Using
            # |K| |u| alone could mask a materially inaccurate free equilibrium.
            force_scale = np.abs(self.applied) + np.abs(rhs - self.applied) + np.abs(spring_force)
            self._add_internal_magnitudes(force_scale, element_force)
            local_scale = np.bincount(self.dofs, weights=force_scale.ravel(), minlength=independent.size)
            limit = 1e-9 * self._body_maximum(local_scale) + self.prescribed_roundoff
            if (not np.all(np.isfinite(limit)) or np.any(self._body_maximum(np.abs(grouped)) > limit)
                    or not spring.compatible(displacement, scaled_jump)):
                raise ValueError("elastic interface stiffness contrast leaves force or displacement equilibrium unresolved")
        # Stress must retain the strain-producing displacement. Adding back a
        # large support translation can round away an entire thin layer's strain.
        section_u = displacement.copy() if self.translation is None else displacement
        section_u.flags.writeable = False
        section = SectionField(self.section_space, section_u, temperature_delta, expansion, swelling)
        if self.translation is not None:
            displacement = displacement + self.translation
            displacement.ravel()[self.held_copies] = self.held_values
        if not all(np.all(np.isfinite(value)) for value in (displacement, strain, stress, residual, grouped)):
            raise ValueError("elasticity solve produced nonfinite results")
        return {"displacement": displacement, "strain": strain, "stress": stress, "applied_force": self.applied.copy(),
                    "reaction_force": reaction, "residual_force": residual, "bond_force": bond,
                    "_section_field": section,
                    "_bond_sides": self.patches.bind(face_loads) if spring is not None else self.bond_sides}
