# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: lowest generalized eigenpairs of a supported structural pencil.

Shared by structural_modes3d, prestressed_modes3d and random_vibration3d. Columns are M-orthonormal.

A slender body's restoring forces are small differences of the large nodal forces |K| |v|. Rounding in those moves an
eigenvalue by up to eps |v|^T |K| |v| whatever the solver does; ``rounding`` turns that into an estimate for each frequency, not a strict bound.
"""
import warnings

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import LinearOperator, eigsh
from .core.solve import splu

from . import _elasticity3d, _pencil3d
from ._missing_modes import MARGIN, Skipped, Uncounted, complete, negative_eigenvalues
from ._pivot_check import clearly_regular
from .core.cholesky import Fronts, IndefiniteFactor, NotPositive
from .core.heap import give_back
from .core.dissection import cross_section, dissected_factor, layers_across, nested_dissection
from .core.eigen import arpack_rng, arpack_search
from .core.solve import arpack_inverse, spd_options
from .mesh3d import Mesh3D

#: the refusal of an eigenpair whose residual fails: rounding alone fails it on a slender solid that is well supported
#: (measured: solved up to 100 to 130 thicknesses long, refused from 160 to 300)
SLENDER = ("the solid may also be too slender or thin: rounding alone can cause this from a length of about 150 times the "
           "thickness")
RESIDUAL_REFUSAL = f"structural eigenpair residual exceeds 1e-6; check supports and mesh conditioning; {SLENDER}"
#: largest accepted estimate of the relative change of a frequency by rounding, and the estimate above which a result warns
ROUNDING_LIMIT, ROUNDING_NOTICE = 0.1, 0.01
#: a first search is kept with this residual relative to the elastic and inertial forces ...
FIRST_RESIDUAL = 1e-6
#: ... a repaired one needs this residual relative to |K| |v|
RESIDUAL = 1e-10
#: part of a mode's strain energy in the stress jumps of linear tetrahedra above which a result warns: a frequency about 8 % too high
LOCKING = 0.15
#: the same part for a static answer: about how much too small its motion is, within 0.09 in 12 of the 13 cases it was chosen on
STATIC_LOCKING = 0.1
#: ... and the same part with Poisson's ratio at most ``CAPPED``, which keeps the pressure jumps of nearly incompressible solids
PRESSURE_LOCKING, CAPPED = 0.5, 0.3
#: the same part of a buckling mode: its load factor is at least about that much too high
BUCKLING_LOCKING = 0.07
#: the estimated relative error of a harmonic response above which a frequency counts as wrong
RESPONSE_ERROR = 0.07
#: the same for a piezoelectric one, whose even strain hides part of the error
PIEZOELECTRIC_ERROR = 0.05
#: ... and the error of the rest alone
UNEVEN_ERROR = 0.17


#: from this distance below the highest mode on, relative to it, the modes are not counted (a rounding estimate of 3.1 %)
BLIND = 0.25
#: couplings in a section of the mesh (``core.dissection.cross_section``) from which that order saves more than it costs;
#: the value measured for the elastic block of ``piezoelectric3d``
DISSECTION_COUPLINGS = 6000


def modes_factor_count(graph, points, free=None):
    """``{"entries", "path", "blocks", "unknowns"}``: what ``lowest_modes`` will factor for the free nodes of an elastic
    solid, counted on their pattern alone before any matrix is made. graph: the square CSC pattern of the free nodes
    with the diagonal, both triangles; points: (N, 3) their positions; free: the free unknowns among their 3 N
    node-major components (None: all three at each node).

    As ``lowest_modes`` does, the uncoupled parts are taken one at a time, and the largest count is returned: ``entries``
    is the most numbers that the dense-front factor of K holds at once (``Fronts.numbers()[1]`` of the nodes, nine for
    each, which is that of the unknowns grouped by node, as ``solve_block`` makes it, where every node has its three
    components; a node held in one or two counts as free); ``unknowns`` its unknowns; ``blocks`` how many parts there
    are. ``path`` is how ``solve_block`` factors that part: ``"dissection"`` where the cross-section of its unknowns
    (``cross_section``, of K's pattern on the free components) reaches ``DISSECTION_COUPLINGS``, ``"superlu"`` where
    SuperLU orders it itself (small and slender parts; ``entries`` is then the count on the fronts, not SuperLU's),
    ``"dense"`` for at most 96 unknowns."""
    from .core.cholesky import Fronts
    graph = sparse.csc_matrix(graph)
    points = np.asarray(points, dtype=float)
    standing = np.ones((graph.shape[0], 3), bool)
    if free is not None:
        standing[:] = False
        standing.reshape(-1)[np.asarray(free, dtype=np.int64)] = True
    if graph.shape[0] == 0 or not standing.any():
        return dict(entries=0, path="dense", blocks=0, unknowns=0)
    blocks, labels = sparse.csgraph.connected_components(graph, directed=False)
    largest = None
    for block in range(blocks):
        members = np.flatnonzero(labels == block)
        part = graph[members][:, members].tocsc()
        part.sum_duplicates()
        part.sort_indices()
        size = int(standing[members].sum())
        entries = 9 * int(Fronts(part, points[members]).numbers()[1])
        path = "dense" if size <= 96 else (
            "dissection" if _unknowns_cross_section(part, points[members], standing[members]) >= DISSECTION_COUPLINGS
            else "superlu")
        if largest is None or entries > largest["entries"]:
            largest = dict(entries=entries, path=path, unknowns=size)
    return dict(largest, blocks=int(blocks))


def _unknowns_cross_section(graph, points, standing):
    """``cross_section(K, points of the unknowns)[1]`` from the pattern of the nodes (canonical CSC ``graph``), their
    ``points`` and their free components ``standing`` (N, 3): K couples every free component of two coupled nodes.
    ``layers_across`` reads up to 500 columns, so only those are made; the entries per unknown are counted."""
    per = standing.sum(axis=1)
    unknown_node = np.repeat(np.arange(len(per)), per)
    first = np.concatenate([[0], np.cumsum(per)])                       # the first unknown of each node
    size = int(first[-1])
    columns = np.unique(np.linspace(0, size - 1, 500).astype(int))
    rows = []
    for column in columns:
        near = graph.indices[graph.indptr[unknown_node[column]]:graph.indptr[unknown_node[column] + 1]]
        rows.append(np.concatenate([np.arange(first[n], first[n + 1]) for n in near]))
    counts = np.zeros(size, dtype=np.int64)
    counts[columns] = [len(r) for r in rows]
    sampled = sparse.csc_matrix((np.ones(int(counts.sum())), np.concatenate(rows), np.concatenate([[0], np.cumsum(counts)])),
                                shape=(size, size))
    layers = layers_across(sampled, points[unknown_node])
    pattern = sparse.csc_matrix((np.ones(graph.nnz), graph.indices, graph.indptr), shape=graph.shape)
    entries = int(per @ (pattern @ per))                                # over coupled nodes, their free products
    return float(layers[0] * layers[1] * entries / size)


def solve_block(stiffness, mass, count, points=None, node=None, static_load=None):
    """The lowest eigenpairs of one block; with ``static_load`` also the displacement under it, from the same factorization."""
    size = stiffness.shape[0]
    # Use a direct symmetric solver for tiny pencils or a requested full spectrum.
    if size <= 96 or count == size:
        values, vectors = linalg.eigh(stiffness.toarray(), mass.toarray(),
                                      subset_by_index=(0, count - 1))
        order = np.argsort(values)
        if static_load is None:
            return values[order], vectors[:, order]
        return values[order], vectors[:, order], linalg.solve(stiffness.toarray(), static_load, assume_a="sym")
    # ARPACK's convergence test has an absolute floor, eps^(2/3), on the transformed eigenvalue 1 / omega^2: in
    # s^2 a part of 1 um lies below it and stops too early. A power of two leaves the arithmetic unchanged.
    unit = 2.0 ** np.round(np.log2(np.max(np.abs(stiffness.diagonal())) / np.max(np.abs(mass.diagonal()))))
    stiffness = stiffness / unit
    order = fronts = None
    if points is not None and cross_section(stiffness.tocsc(), points)[1] >= DISSECTION_COUPLINGS:
        matrix = stiffness.tocsc()
        matrix.sum_duplicates()
        matrix.sort_indices()
        both = _with_transpose(matrix)                  # the fronts need both triangles of the pattern
        try:
            fronts = Fronts(both, points, node)         # its order is nested_dissection's: the same separator tree
            order = fronts.order
        except (NotPositive, ValueError) as exc:        # a diagonal entry missing, or a pattern refused: as before
            _pattern_or_raise(exc)
            fronts = None
            order = nested_dissection(stiffness, points, node)

    def dissected():
        """The factor in that order: K's Cholesky factor by dense fronts (one triangle, the arithmetic of dense products),
        else SuperLU's in the same order; None without an order and when both fail their checks: SuperLU then orders
        and pivots."""
        if order is None:
            return None
        try:
            if fronts is not None:
                lu = fronts.factor(both)
                # the old factor's test (clearly_regular): where it refuses, SuperLU orders and pivots, as it did after
                # refusing the old factor, whose condition and pivots in this order are these
                return lu if clearly_regular(matrix, _Pivots(lu)) else None
        except (NotPositive, ValueError) as exc:
            _pattern_or_raise(exc)
        return dissected_factor(splu, matrix, None, order=order, accepted=clearly_regular)

    factor = []
    pencil = []                                         # the fronts of K's and M's pattern, made at the first count

    def counted(cut):
        """How many eigenvalues lie below ``cut``: the inertia of K - cut M by dense fronts (``IndefiniteFactor``, one
        factor at a time, given back before the next), else, where that factor fails its checks or there are no fronts,
        SuperLU's in the dissection order as before; None when neither can tell."""
        if fronts is not None:
            try:
                if not pencil:
                    pencil.append(_pencil_fronts(both, mass, points, node, fronts))
                shape, places, pattern_fronts = pencil[0]
                values = np.zeros(shape.nnz)
                values[places[0]] = both.data                   # each place once: both matrices are canonical
                values[places[1]] -= cut * places[2]
                return IndefiniteFactor(sparse.csc_matrix((values, shape.indices, shape.indptr), shape=shape.shape),
                                        fronts=pattern_fronts).negative
            except (NotPositive, ValueError) as exc:
                _pattern_or_raise(exc)
            finally:
                give_back()
        return negative_eigenvalues(stiffness - cut * mass, order)

    def search():
        lu = dissected()                                     # freed before the modes are counted with another factor
        if static_load is not None:                          # kept: it gives the static displacement too
            factor.append(lu or splu(stiffness.tocsr().T))   # as eigsh factors it, so that the modes stay the same to the bit
            lu = factor[0]
        return arpack_search(eigsh, stiffness, k=count, M=mass, sigma=0.0, which="LM", v0=np.random.default_rng(0).standard_normal(size),
                             OPinv=(arpack_inverse(stiffness, M=mass, sigma=0.0, hermitian=True) if lu is None   # eigsh's own
                                    else LinearOperator((size, size), matvec=lu.solve, dtype=float)), **arpack_rng("eigsh"))
    values, vectors = search()
    if fronts is not None:
        # the dense fronts' factor is many medium-sized arrays: freed, the C library keeps them for its next requests,
        # and the count's factor, made of large ones, would be held beside them
        give_back()
    static = None if static_load is None else factor[0].solve(static_load) / unit
    rank = np.argsort(values)
    values, vectors = values[rank], vectors[:, rank]
    # The count is blind within rounding of its cut: on a slender body it is taken further below the highest mode, or not at all.
    margin = max(MARGIN, 8 * float(rounding((stiffness,), mass, values[-1], vectors[:, [-1]])[1][0]))
    if margin < BLIND:
        # on a mesh as symmetric as a square or a cube one start vector can miss a copy of a repeated frequency
        def inverse(x):
            if not factor:
                factor.append(dissected() or splu(stiffness.tocsc(), **spd_options()))
            return factor[0].solve(x)
        try:
            values, vectors = complete(values, vectors, mass=mass, shift=0.0, inverse=inverse, margin=margin,
                                       count_below=counted)
        except Uncounted as exc:
            raise Uncounted(f"{exc}, or check supports and mesh conditioning; {SLENDER}") from None
    return (values * unit, vectors) if static_load is None else (values * unit, vectors, static)


def _with_transpose(matrix):
    """``matrix`` (canonical CSC) with the entries of its transpose's pattern that it lacks stored as explicit zeros: an
    assembled K can keep an entry on one side that rounding made exactly 0, and so dropped, on the other."""
    size = matrix.shape[0]

    def keys(m):
        return np.repeat(np.arange(size, dtype=np.int64), np.diff(m.indptr)) * size + m.indices
    own = keys(matrix)
    mirrored = np.sort(np.divmod(own, size)[1] * size + np.divmod(own, size)[0])
    if np.array_equal(own, mirrored):
        return matrix
    known = np.union1d(own, mirrored)
    values = np.zeros(len(known))
    values[np.searchsorted(known, own)] = matrix.data
    column, row = np.divmod(known, size)
    return sparse.csc_matrix((values, row, np.searchsorted(column, np.arange(size + 1))), shape=matrix.shape)


class _Pivots:
    """A ``CholeskyFactor`` as ``clearly_regular`` reads a factor: its solve, and its pivots, those of L D L^T, as the
    diagonal of U, which they are in SuperLU's factor in the same order without pivoting."""

    def __init__(self, factor):
        self.solve, self.U = factor.solve, sparse.diags(factor.pivots)


def _pattern_or_raise(exc):
    """Return where ``exc`` is the dense fronts' refusal (NotPositive, or a ValueError about the pattern): the caller then
    takes the route it took before them; raise anything else."""
    if isinstance(exc, NotPositive) or (isinstance(exc, ValueError) and "pattern" in str(exc)):
        return
    raise exc


def _pencil_fronts(stiffness, mass, points, node, fronts):
    """``(pattern, (stiffness places, mass places, mass values), fronts)`` of K - cut M: the canonical CSC pattern of K and
    M together, where each entry of ``stiffness`` (canonical CSC) and of ``mass`` stands in it, and its fronts: those of
    K where M adds no entry (a mesh's K and M couple the same nodes), else their own."""
    mass = mass.tocsc()
    mass.sum_duplicates()
    mass.sort_indices()
    size = stiffness.shape[0]

    def keys(m):
        return np.repeat(np.arange(size, dtype=np.int64), np.diff(m.indptr)) * size + m.indices
    own, other = keys(stiffness), keys(mass)            # ascending: both matrices are canonical
    at = np.minimum(np.searchsorted(own, other), len(own) - 1)
    if np.array_equal(own[at], other):                  # M within K's pattern, as on a mesh: K's fronts
        return stiffness, (np.arange(len(own)), at, mass.data.copy()), fronts
    known = np.union1d(own, other)                      # every stored entry, an explicit zero too
    column, row = np.divmod(known, size)
    pattern = sparse.csc_matrix((np.ones(len(known)), row, np.searchsorted(column, np.arange(size + 1))),
                                shape=stiffness.shape)
    places = (np.searchsorted(known, own), np.searchsorted(known, other), mass.data.copy())
    return pattern, places, Fronts(pattern, points, node)


def lowest_modes(stiffness, mass, count, static_load=None, *, nodes=None, free=None):
    """(eigenvalues, M-orthonormal columns). ``nodes`` (N, 3) and the ``free`` ones of the 3 N node-major components, if
    given, place the unknowns: the modes of a large solid are then counted in a nested-dissection order. With ``static_load``
    also the displacement under it: ``(values, vectors, static)``."""
    points, node = (None, None) if nodes is None else (np.asarray(nodes)[free // 3], free // 3)
    # Separate uncoupled blocks before using Lanczos: a single starting vector
    # can miss copies of an exactly repeated eigenvalue on identical solids.
    graph = stiffness.astype(bool) + mass.astype(bool)
    blocks, labels = sparse.csgraph.connected_components(graph, directed=False)
    if blocks == 1:
        return solve_block(stiffness, mass, count, points, node, static_load)
    ordering = np.argsort(labels, kind="stable")
    groups = np.split(ordering, np.flatnonzero(np.diff(labels[ordering])) + 1)
    solutions = []
    candidates = []
    static = np.zeros(len(labels))
    for block, dofs in enumerate(groups):
        values, vectors, *moved = solve_block(stiffness[dofs][:, dofs], mass[dofs][:, dofs], min(count, len(dofs)),
                                              *((None, None) if points is None else (points[dofs], node[dofs])),
                                              None if static_load is None else static_load[dofs])
        if moved:
            static[dofs] = moved[0]
        solutions.append(vectors)
        candidates.extend((value, block, mode) for mode, value in enumerate(values))
    lowest = sorted(candidates)[:count]
    vectors = np.zeros((len(labels), count))
    for column, (_, block, mode) in enumerate(lowest):
        vectors[groups[block], column] = solutions[block][:, mode]
    values = np.array([value for value, _, _ in lowest])
    return (values, vectors) if static_load is None else (values, vectors, static)


class FrequencyRoundingWarning(RuntimeWarning):
    """Rounding may move a returned frequency of a slender body by more than 1 %."""


class LockingWarning(RuntimeWarning):
    """Linear tetrahedra are much too stiff in this body, so the frequencies are too high."""


def jump_energy(mesh, displacement, youngs_modulus, poisson_ratio, *, connected=None):
    """(2, count) part of the strain energy of each field (count, nodes, 3) on a linear mesh that lies in the difference between the stress of
    the elements and its volume-weighted nodal means, taken in each region on its own.

    It estimates how much too large the energy is: in bending modes of clamped bars it came within 0.1 of 1 - (true / computed frequency)^2 up
    to errors of 60 %, and stayed at 0.6 to 0.9 beyond. For other modes it can be lower.
    Towards incompressibility pressure jumps cost no energy although they block the motion: the first row falls to 0 there. The second
    takes both energies with Poisson's ratio at most 0.3 and overstates the error above that ratio.
    connected: the ``_connections3d.Connected`` of modes with links and springs and their eigenvalues; the parts are then of the whole energy,
    the springs' too.
    """
    if connected is None:
        gradients, volumes = _elasticity3d.element_geometry(mesh)
        _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    else:
        system, eigenvalues = connected
        gradients, volumes, shear, lame = system.gradients, system.volumes, system.shear, system.lame
    shear, lame = (np.broadcast_to(value, volumes.shape) for value in (shear, lame))
    ratios = [lame / (3 * lame + 2 * shear)]
    ratios.append(np.minimum(ratios[0], CAPPED / (1 + CAPPED)))
    regions = np.zeros(len(volumes), dtype=int) if mesh.regions is None else np.asarray(mesh.regions)
    place = mesh.tets + mesh.num_nodes * regions[:, None]
    size = mesh.num_nodes * (int(regions.max()) + 1)
    weight = np.bincount(place.ravel(), np.repeat(volumes, 4), size)
    weight[weight == 0] = 1.0

    def products(stress):
        """For each of ``ratios`` 2 mu times twice the energy density of a stress (T, ..., 3, 3)."""
        squares, trace = np.sum(stress ** 2, axis=(-2, -1)), np.trace(stress, axis1=-2, axis2=-1) ** 2
        return [squares - (ratio * trace.T).T for ratio in ratios]

    parts = []
    for mode, field in enumerate(displacement):
        _, stress = _elasticity3d.strain_stress(mesh, field, gradients, shear, lame)
        mean = np.zeros((size, 3, 3))
        np.add.at(mean, place, (volumes[:, None, None] * stress)[:, None])
        jump = (mean / weight[:, None, None])[place] - stress[:, None]
        # The exact integral of the square of a field that is linear in the tetrahedron.
        row, solid = [], []
        for own, summed, whole in zip(products(jump), products(jump.sum(axis=1)), products(stress)):
            error = (own.sum(axis=1) + summed) / 20
            total = np.sum(volumes / shear * whole)
            solid.append(total)
            row.append(np.sum(volumes / shear * error) / total if total > 0 else 0.0)
        if connected is not None:                    # half of the first total is u . K u of the solid alone, and the eigenvalue that of all
            row = [part * min(solid[0] / 2 / eigenvalues[mode], 1.0) for part in row]
        parts.extend(row)
    return np.reshape(parts, (-1, 2)).T


def warn_locking(mesh, displacement, youngs_modulus, poisson_ratio, stacklevel=3, *, loads=False, limit=None, connected=None):
    """Warn when modes (count, nodes, 3) on linear tetrahedra, or with ``loads`` static responses, are much too stiff. Quadratic meshes pass.
    ``limit``: the part above which responses warn, ``STATIC_LOCKING`` when None. ``connected``: that of
    ``jump_energy``; the advice is then a finer mesh, because these modes take linear tetrahedra only."""
    if not isinstance(mesh, Mesh3D) or not len(displacement):
        return
    what = "motions under a load may be several times too small" if loads else "frequencies may be several times too high"
    part, pressure = (float(row.max()) for row in jump_energy(mesh, displacement, youngs_modulus, poisson_ratio, connected=connected))
    advice = ("Use a QuadraticMesh3D (solve_prestressed_modes_3d without a load takes one) or more cells across the thickness" if connected is None else
              "Use smaller elements, at least 8 across the thickness of a part that bends: modes with connections take linear tetrahedra only")
    if pressure > PRESSURE_LOCKING and pressure > part + 0.1:
        warnings.warn(f"linear tetrahedra are too stiff for this nearly incompressible body: the pressure jumps between elements, so {what}, by an "
                      "amount that cannot be told here, and more cells " + (
                          "help little. Use a QuadraticMesh3D (solve_prestressed_modes_3d without a load takes one)" if connected is None else
                          "lower it only slowly. Modes with connections take linear tetrahedra only, so do not rely on these frequencies") +
                      "; the rounding estimate does not contain this error", LockingWarning, stacklevel=stacklevel)
    elif loads and part > (STATIC_LOCKING if limit is None else limit):
        warnings.warn(f"linear tetrahedra are about {part:.0%} too stiff for this body: a load moves it too little by at least roughly that "
                      "much (estimated from the stress jumps between elements). Use a QuadraticMesh3D, which removes this, or a finer mesh; the rounding estimate does not "
                      "contain this error", LockingWarning, stacklevel=stacklevel)
    elif not loads and part > LOCKING:
        warnings.warn(f"linear tetrahedra are too stiff for this body: stress jumps between elements hold {part:.0%} of the strain energy of a mode, so its "
                      f"frequency is too high, by roughly {1 / np.sqrt(1 - min(part, 0.99)) - 1:.0%}. {advice}; the rounding estimate does not contain this error",
                      LockingWarning, stacklevel=stacklevel)


def warn_buckling_locking(mesh, shapes, youngs_modulus, poisson_ratio, stacklevel=3):
    """Warn when buckling modes (count, nodes, 3) on linear tetrahedra are much too stiff. Quadratic meshes pass."""
    if not isinstance(mesh, Mesh3D):
        return
    part = jump_energy(mesh, shapes, youngs_modulus, poisson_ratio)[0]
    worst = int(np.argmax(part))
    if part[worst] > BUCKLING_LOCKING:
        warnings.warn(f"linear tetrahedra are too stiff for this body: stress jumps between elements hold {part[worst]:.0%} of the strain energy of "
                      f"buckling mode {worst + 1}, so its load factor is too high, by at least roughly {1/(1 - min(part[worst], 0.99)) - 1:.0%}: the "
                      "body buckles below the load computed. Use a QuadraticMesh3D or a finer mesh, at least 8 cells across the thickness that bends",
                      LockingWarning, stacklevel=stacklevel)


def warn_large_motion_locking(mesh, displacement, time, youngs_modulus, poisson_ratio, stacklevel=3):
    """Warn when linear tetrahedra are much too stiff at a displacement (N, 3) of any size: the stress of the Green strain does not turn
    with the body."""
    from .stress_recovery import linear_cell_stiffness
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    h = np.einsum("tai,taj->tij", displacement[mesh.tets], gradients)
    strain = (h + h.swapaxes(1, 2) + h.swapaxes(1, 2) @ h)/2
    shear, lame = (np.broadcast_to(value, volumes.shape)[:, None, None] for value in (shear, lame))
    stress = 2*shear*strain + lame*np.trace(strain, axis1=1, axis2=2)[:, None, None]*np.eye(3)
    bodies = linear_cell_stiffness(mesh, stress=stress, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, displacement=displacement)
    part = 1 - bodies[0].deflection_ratio
    if part > RESPONSE_ERROR:
        which = ""
        if len(bodies) > 1:
            cells = bodies[0].cells
            names = [] if mesh.regions is None or mesh.region_names is None else [
                repr(mesh.region_names[k]) for k in np.unique(np.asarray(mesh.regions)[cells])]
            centre = mesh.nodes[np.unique(mesh.tets[cells])].mean(axis=0)
            which = (f" in one of the {len(bodies)} separate bodies, {len(cells)} tetrahedra{' of ' if names else ''}{', '.join(names)} around "
                     f"({', '.join(f'{x:.4g}' for x in centre)}) m,")
        warnings.warn(f"linear tetrahedra{which} are about {part:.0%} too stiff for this motion (estimated from the stress jumps between elements at "
                      f"t = {time:.6g} s, the output with the most strain energy): it deforms too little by at least roughly that much, or its forces are too large. "
                      "Use smaller elements, at least 8 through a thickness that bends", LockingWarning, stacklevel=stacklevel)


def strain_jumps(mesh, displacement, elasticity_tensor, cell_tensor):
    """The ``LinearCellStiffness`` of the stiffest body for each of the real fields (count, N, 3), from c^E strain. The stress itself is not
    used: a voltage leaves little of it where the material is free to follow."""
    from .stress_recovery import linear_cell_stiffness
    gradients, _ = _elasticity3d.element_geometry(mesh)
    found = []
    for field in displacement:
        h = np.einsum("tai,taj->tij", field[mesh.tets], gradients)
        strain = np.stack([h[:, 0, 0], h[:, 1, 1], h[:, 2, 2], h[:, 1, 2] + h[:, 2, 1], h[:, 0, 2] + h[:, 2, 0], h[:, 0, 1] + h[:, 1, 0]], axis=1)
        s = np.einsum("tab,tb->ta", cell_tensor, strain)
        stress = s[:, [0, 5, 4, 5, 1, 3, 4, 3, 2]].reshape(-1, 3, 3)
        found.append(linear_cell_stiffness(mesh, stress=stress, elasticity_tensor=elasticity_tensor, displacement=field)[0])
    return found


def warn_piezoelectric_locking(part, stacklevel=3):
    """Warn when linear tetrahedra make a natural frequency of a piezoelectric solid about 5 % too high, from the parts of its modes."""
    k = int(np.argmax(part))
    if part[k] > STATIC_LOCKING:
        warnings.warn(f"linear tetrahedra are too stiff for this body: strain jumps between elements hold {part[k]:.0%} of the strain energy of mode "
                      f"{k + 1}, so its frequency is too high, by roughly {1/np.sqrt(1 - min(part[k], 0.99)) - 1:.0%}. Use element_order=2 or more "
                      "cells across the thickness, at least 8 where it bends", LockingWarning, stacklevel=stacklevel)


def response_error(parts, energy, work):
    """(part, error), each (F,), of complex harmonic responses on a linear mesh.

    ``parts`` (2F,) are the parts of the strain energy in the jumps between elements, of the real and then of the imaginary displacements,
    and ``part`` that of both. ``energy`` (F, 2) is u.K.u of the real and of the imaginary displacement and
    ``work`` (F,) the size of f.u. A stiffness too large by dK changes f.u by -u.dK.u to first order, so with u.dK.u the energy of the
    jumps the response is wrong by about error = part*energy/work. Near a resonance the energy is many times the work and a small part
    makes a large error, as it does over many wavelengths.
    """
    jumps = np.sum(parts.reshape(2, -1).T*energy, axis=1)
    whole = energy.sum(axis=1)
    return (np.divide(jumps, whole, out=np.zeros_like(jumps), where=whole > 0),
            np.divide(jumps, work, out=np.where(jumps > 0, np.inf, 0.0), where=work > 0))


def warn_piezoelectric_response(frequency, jumps, energy, inertia, work, stacklevel=3):
    """``warn_response_locking`` of a piezoelectric response, from the ``strain_jumps`` of its real and then its imaginary displacements.

    ``inertia`` (F, 2) is w^2 u.M.u of both, as ``energy``. A voltage strains a bonded layer evenly, with up to 99 % of the energy and of f.u,
    while the displacement is a bending. So the jumps are compared as well with the energy left without each layer's even strain, less
    the inertia, which stands for the work on the bending.
    """
    part, error = response_error(np.array([1 - one.deflection_ratio for one in jumps]), energy, work)
    hidden = np.zeros(len(frequency), dtype=bool)
    for j, larger in enumerate(np.argmax(energy, axis=1)):
        one = jumps[j + len(frequency)*larger]
        if one.uneven_ratio < 1:
            held = (1 - one.deflection_ratio)*energy[j, larger]
            hidden[j] = held > UNEVEN_ERROR*abs(held/(1 - one.uneven_ratio) - inertia[j, larger])
    wrong, k = np.count_nonzero((error > PIEZOELECTRIC_ERROR) | hidden), int(np.argmax(part))
    if 2*wrong < len(frequency):
        return
    worst = min((one.uneven_ratio for one in jumps), default=1.0)
    bending = f", or up to {1 - worst:.0%} without the even strain of each layer" if worst < 1 - part[k] else ""
    warnings.warn(f"linear tetrahedra are too stiff for this response at {wrong} of {len(frequency)} frequencies: the strain jumps between elements hold up "
                  f"to {part[k]:.0%} of the strain energy (at {frequency[k]:.6g} Hz){bending}. A layer bonded to a passive one can bend too little by that much or "
                  "more. Use element_order=2 or a finer mesh, at least 8 cells across a thickness that bends and 16 to a wavelength",
                  LockingWarning, stacklevel=stacklevel)


def warn_response_locking(frequency, part, error, stacklevel=3):
    """Warn when linear tetrahedra make a harmonic response wrong at half of its frequencies or more, or are much too stiff at one.

    A sweep crosses resonances, where any mesh is wrong at a given frequency because its resonance is slightly off: those few do not count.
    """
    wrong = np.count_nonzero(error > RESPONSE_ERROR)
    k = int(np.argmax(part))
    if 2*wrong < len(frequency) and part[k] <= STATIC_LOCKING:
        return
    j = int(np.argmin(np.abs(error - np.median(error))))
    about = "by 100% or more" if error[j] >= 1 else f"by about {error[j]:.0%}"
    warnings.warn(f"linear tetrahedra are too stiff for this response: the stress jumps between elements, which hold up to {part[k]:.0%} of the "
                  f"strain energy (at {frequency[k]:.6g} Hz). The displacement is wrong by roughly more than {RESPONSE_ERROR:.0%} at {wrong} of "
                  f"{len(frequency)} frequencies, {about} at {frequency[j]:.6g} Hz, and resonances lie up to roughly {1/np.sqrt(1 - min(part[k], 0.99)) - 1:.0%} too high. Use a "
                  "QuadraticMesh3D or a finer mesh, at least 8 cells across a thickness that bends and 16 to a wavelength",
                  LockingWarning, stacklevel=stacklevel)


class Inseparable(ValueError):
    """Rounding decides the lowest eigenvalue, or a part of the body moves without strain."""


def rounding(terms, mass, values, vectors):
    """(residual relative to |K| |v|, estimate of the relative change of each frequency by rounding).

    ``terms`` are the matrices whose sum is the stiffness. The estimate is |v|^T (eps |K| |v| + |r|) / (2 lambda), the relative
    error of the frequency and not of its square; it is infinite for an eigenvalue that is not positive.
    """
    size = np.abs(vectors)
    forces = sum(abs(term) @ size for term in terms)
    unbalanced = np.abs(sum(term @ vectors for term in terms) - (mass @ vectors) * values)
    moved = np.sum(size * (np.finfo(float).eps * forces + unbalanced), axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        estimate = np.where(values > 0, moved / (2 * values), np.inf)
        residual = np.linalg.norm(unbalanced, axis=0) / np.linalg.norm(forces, axis=0)
    return residual, estimate


def warn_rounding(estimate, stacklevel=3):
    """Warn when the largest estimate is above the notice level."""
    largest = float(np.max(estimate, initial=0.0))
    if largest > ROUNDING_NOTICE:
        warnings.warn(f"rounding may move a frequency of this slender body by an estimated {largest:.1%} (relative_rounding_estimate); in "
                      "measurements on slender bars the true error was about a tenth of this estimate", FrequencyRoundingWarning,
                      stacklevel=stacklevel)


def resolved_modes(terms, mass, count, points=None, node=None):
    """The ``count`` lowest eigenpairs of an ill-conditioned positive definite pencil, for bodies on which a plain search fails.

    ``points`` and ``node``, the positions and nodes of the unknowns, if given: a pencil whose cross-section reaches
    DISSECTION_COUPLINGS is factored on dense fronts in the nested-dissection order (K by Cholesky, K - cut M by
    ``IndefiniteFactor``, one factor at a time), as ``solve_block`` does; a factor they refuse, and every other pencil,
    take ``_pencil3d.factorize``'s reverse Cuthill-McKee order, which suits slender bodies.

    The count of missed modes is taken as far below the highest one as rounding requires, and not at all where the rounding estimate of that
    mode exceeds 3.1 %. The values are Rayleigh quotients. One inverse iteration at the end cleans copies of a repeated value.
    Refined solves or a Rayleigh-Ritz step brought nothing on bars 1000 to 2000 times longer than thick. Raises ``_pencil3d.Singular`` or ``_pencil3d.Unresolved``.
    """
    scale, scaled = _pencil3d.scaled(terms[0], (*terms, mass))
    k, m = sum(scaled[:-1]).tocsr(), scaled[-1]
    unit = float(np.max(m.diagonal()))
    m = m / unit
    size = k.shape[0]

    def finish(values, vectors):
        return values[:count] / unit, scale[:, None] * vectors[:, :count] / np.sqrt(unit)

    if size <= _pencil3d.DENSE or count + 2 >= size - 1:
        a, b = k.toarray(), m.toarray()
        return finish(*linalg.eigh((a + a.T) / 2, (b + b.T) / 2, subset_by_index=(0, count - 1)))
    fronts = matrix = pencil = None
    if points is not None and cross_section(k.tocsc(), points)[1] >= DISSECTION_COUPLINGS:
        matrix = k.tocsc()
        matrix.sum_duplicates()
        matrix.sort_indices()
        matrix = _with_transpose(matrix)
        try:
            fronts = Fronts(matrix, points, node)
            pencil = _pencil_fronts(matrix, m, points, node, fronts)
        except (NotPositive, ValueError) as exc:
            _pattern_or_raise(exc)
            fronts = None

    def factored():
        """``(solve, negative eigenvalues)`` of K: by dense fronts where their factor stands and passes the old factor's
        test (``clearly_regular``), else ``_pencil3d.factorize``, which then also counts, as it did before."""
        nonlocal fronts
        if fronts is not None:
            try:
                lu = fronts.factor(matrix)
                if clearly_regular(matrix, _Pivots(lu)):
                    return lu.solve, 0
            except (NotPositive, ValueError) as exc:
                _pattern_or_raise(exc)
            fronts = lu = None
            give_back()
        return _pencil3d.factorize(k)

    def below(cut):
        """How many eigenvalues of K x = l M x lie below ``cut``: the inertia of K - cut M on the dense fronts, the factor
        of K given back first so that one is held at a time; else ``_pencil3d.factorize``'s."""
        if fronts is not None:
            held[0] = None
            give_back()
            shape, places, pattern_fronts = pencil
            values = np.zeros(shape.nnz)
            values[places[0]] = matrix.data
            values[places[1]] -= cut * places[2]
            try:
                return IndefiniteFactor(sparse.csc_matrix((values, shape.indices, shape.indptr), shape=shape.shape),
                                        fronts=pattern_fronts).negative
            except (NotPositive, ValueError) as exc:
                _pattern_or_raise(exc)
            finally:
                give_back()
        return _pencil3d.factorize(k - cut * m)[1]

    held = list(factored())
    if held[1]:
        raise _pencil3d.Singular(f"{held[1]} negative eigenvalue(s)")

    def inverse(x):
        if held[0] is None:
            held[0] = factored()[0]
        return held[0](x)
    found, search, before = np.empty((size, 0)), count + 2, None
    rng = np.random.default_rng(0)

    def orthonormal(vectors):
        for _ in range(2):
            gram = vectors.T @ (m @ vectors)
            vectors = linalg.solve_triangular(np.linalg.cholesky((gram + gram.T) / 2), vectors.T, lower=True).T
        return vectors

    def cleaned(vectors):
        vectors = orthonormal(np.column_stack([inverse(column) for column in (m @ vectors[:, :count]).T]))
        values = np.einsum("ij,ij->j", vectors, k @ vectors)
        order = np.argsort(values)
        return finish(values[order], vectors[:, order])

    while True:
        def solve(x, basis=found, weighted=m @ found):
            y = inverse(np.ravel(x))
            return y - basis @ (weighted.T @ y)
        _, vectors = arpack_search(eigsh, k, k=min(search, size - 1), M=m, sigma=0.0, which="LM",
                                   OPinv=LinearOperator(k.shape, matvec=solve, dtype=float), v0=solve(rng.standard_normal(size)),
                                   **arpack_rng("eigsh"))
        found = np.column_stack([found, vectors])
        found = orthonormal(found)
        values = np.einsum("ij,ij->j", found, k @ found)
        order = np.argsort(values)
        values, found = values[order], found[:, order]
        top = values[count - 1]
        # The count is blind within rounding of its cut, so it is taken at two of them.
        margin = max(_pencil3d.COUNT_MARGIN, 8 * float(rounding(scaled[:-1], m, top, found[:, [count - 1]])[1][0]))
        if margin >= BLIND:
            return cleaned(found)
        missing = min(below(cut) - int(np.sum(values < cut)) for cut in (top * (1 - margin), top * (1 - 3 * margin)))
        if missing <= 0:
            return cleaned(found)
        if (before is not None and missing >= before) or found.shape[1] + missing >= size - 1:
            raise _pencil3d.Unresolved(f"{missing} mode(s) below the highest returned frequency were not found")
        before, search = missing, missing


def judged_modes(terms, mass, count, first, dilatation, points=None, node=None):
    """(values, vectors, residual, estimate) of the lowest modes, or ``Inseparable`` with both ratios.

    ``first()`` is the plain search. Its result is returned as it is when it passes; otherwise ``resolved_modes`` decides.
    ``points`` and ``node``: the positions and nodes of the unknowns, for ``resolved_modes``'s choice of factor.
    ``dilatation`` is a uniform dilatation on the same components, whose Rayleigh quotient sets the scale of the message.
    """
    try:
        values, vectors = first()
    except (RuntimeError, Skipped, _pencil3d.Singular, _pencil3d.Unresolved):
        values = None
    if values is not None and np.all(np.isfinite(values) & (values > 0)):
        inertial = (mass @ vectors) * values
        parts = [term @ vectors for term in terms]
        relative = np.linalg.norm(sum(parts) - inertial, axis=0) / (
            sum(np.linalg.norm(part, axis=0) for part in parts) + np.linalg.norm(inertial, axis=0))
        residual, estimate = rounding(terms, mass, values, vectors)
        if np.all(np.isfinite(relative) & (relative <= FIRST_RESIDUAL)) and np.all(estimate <= ROUNDING_LIMIT):
            return values, vectors, residual, estimate
    try:
        values, vectors = resolved_modes(terms, mass, count, points, node)
    except (RuntimeError, np.linalg.LinAlgError, _pencil3d.Singular, _pencil3d.Unresolved) as exc:
        raise Inseparable(f"the stiffness cannot be told from a singular one ({exc})") from None
    residual, estimate = rounding(terms, mass, values, vectors)
    worst = int(np.argmax(estimate))
    if not estimate[worst] <= ROUNDING_LIMIT:
        quotient = float(dilatation @ (terms[0] @ dilatation)) / float(dilatation @ (mass @ dilatation))
        moved = float(np.abs(vectors[:, worst]) @ sum(abs(term) @ np.abs(vectors[:, worst]) for term in terms)) * np.finfo(float).eps
        raise Inseparable(f"an eigenvalue is {values[worst] / quotient:.1e} of that of a uniform dilatation, where rounding alone gives "
                          f"up to {moved / quotient:.1e}")
    if not np.all(residual <= RESIDUAL):
        raise ValueError(f"structural eigenpair residual exceeds {RESIDUAL:g}; check supports and mesh conditioning")
    return values, vectors, residual, estimate


CAUSES = ("a mechanism, such as two parts that share only a line of nodes, or a body so slender that its lowest frequency cannot be "
          "separated from zero; very different stiffnesses in one body, or a Poisson ratio near 0.5, add to the rounding")
