# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A fill-reducing order of a sparse symmetric matrix from the positions of its unknowns.

Internal module, consistent units: not part of galerkin's public API. Geometric nested dissection: the unknowns
are split by a plane, those on one side that the matrix couples to the other side form a separator, and the two
halves are ordered before it, recursively. In three dimensions the factor fills less than with SuperLU's minimum
degree (second-order edge elements, 149,264 unknowns: 1.2e8 factor entries and 32 s against 162 s).
"""
import numpy as np
import scipy.sparse as sp
from scipy.spatial import ConvexHull, QhullError

#: Parts of at most this many groups are not split further.
LEAF = 20
#: The planes tried along each axis: these quantiles of the part's coordinates.
QUANTILES = (0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65)
#: Points are turned to the body's own axes when the box around them shrinks below this share of its volume.
TURNED = 0.8


def along_the_body(points):
    """``points`` (N, 3) along the body's own axes when these fit it better than x, y and z do, else as given.

    A bar or a plate that does not lie along the coordinate axes looks thick in them, and planes normal to them cut it
    slantwise. A body along the axes keeps its coordinates to the bit. A turned cube may not be recognized: it has no
    principal axes."""
    if len(points) < 2:
        return points
    centred = points - points.mean(axis=0)
    turned = centred @ np.linalg.eigh(centred.T @ centred)[1]
    for axis in range(3):                                      # a square section has no principal axes: use its sides
        plane = [k for k in range(3) if k != axis]
        turned[:, plane] = _along_the_sides(turned[:, plane])
    size, size_turned = np.ptp(points, axis=0), np.ptp(turned, axis=0)
    floor = max(1e-6 * float(size.max()), np.finfo(float).tiny)               # a flat body has no volume
    return turned if np.prod((size_turned + floor) / (size + floor)) < TURNED else points


def _along_the_sides(points):
    """``points`` (N, 2) in the axes of the smallest rectangle around them, one side of which lies on their hull."""
    try:
        corners = points[ConvexHull(points).vertices]
    except (QhullError, ValueError):                                          # on a line
        return points
    sides = np.roll(corners, -1, axis=0) - corners
    sides /= np.linalg.norm(sides, axis=1)[:, None]
    normals = np.stack([-sides[:, 1], sides[:, 0]], axis=1)
    areas = np.ptp(corners @ sides.T, axis=0) * np.ptp(corners @ normals.T, axis=0)
    best = int(np.argmin(areas))
    return points @ np.stack([sides[best], normals[best]], axis=1)


def nested_dissection(matrix, points, groups=None, last=None):
    """The order (N,) in which to eliminate the unknowns: ``matrix[order][:, order]`` is factored as it stands.

    matrix: square and sparse with a symmetric pattern; only the pattern is read. points: (N, 3) positions.
    groups: (N,) integers, equal for unknowns that sit at one point and are kept together (None: each alone).
    last: (N,) booleans, true for the unknowns eliminated after all others of their part (a separator, or a part that
    is not split further): the pressures of a saddle point, whose diagonal is zero until velocities beside them are gone.
    One with fewer than half of the others it is coupled to gone by then waits for the part where the last of them goes:
    a pressure cut off from its velocities by separators would have no pivot.
    The planes are normal to the coordinate axes, or to the body's own (``along_the_body``), and chosen in coordinates
    rounded to 1e-9 of the extent, so rounding does not move them."""
    order, ends, _ = separator_tree(matrix, points, groups)
    if last is None or not len(order):
        return order
    rank = np.empty(len(order), dtype=int)
    rank[order] = np.arange(len(order))
    part = np.searchsorted(ends, rank, side="right") - 1
    rows = matrix.tocsr()[last].tocoo()
    unknown, others = np.flatnonzero(last), ~last[rows.col]
    row, reached = rows.row[others], part[rows.col[others]]
    gone = np.bincount(row, weights=reached <= part[unknown[row]], minlength=len(unknown))
    waits = 2 * gone < np.bincount(row, minlength=len(unknown))
    final = part[unknown]
    np.maximum.at(final, row, reached)
    part[unknown[waits]] = final[waits]
    return np.lexsort((rank, last, part))


def separator_tree(matrix, points, groups=None):
    """``(order, ends, parent)``: the order of ``nested_dissection`` and the parts it is made of. Part i holds the
    places ``ends[i]`` to ``ends[i + 1]`` of the order; ``parent[i]``, a later part or -1, is the separator that cut it
    off. The matrix couples a part only to its own unknowns, those of the parts below it and those of the separators above it."""
    points = np.asarray(points, dtype=float)
    size = matrix.shape[0]
    if points.shape != (size, 3):
        raise ValueError(f"points must have shape ({size}, 3)")
    if not size:
        return np.zeros(0, dtype=int), np.zeros(1, dtype=int), np.zeros(0, dtype=int)
    points = along_the_body(points)
    _, first, group = np.unique(np.arange(size) if groups is None else groups, return_index=True, return_inverse=True)
    low = points.min(axis=0)
    extent = max(float(np.max(points.max(axis=0) - low)), np.finfo(float).tiny)
    position = np.round((points[first] - low) / extent * 1e9)
    entries = matrix.tocoo()
    count = len(first)
    graph = sp.csr_array((np.ones(entries.nnz), (group[entries.row], group[entries.col])), shape=(count, count))
    parts, above, stack = [], [], [(np.arange(count), -1)]
    # depth first, the separator eliminated last: the parts are collected in reverse
    while stack:
        part, cut_by = stack.pop()
        split = _split(graph, position, part) if len(part) > LEAF else None
        above.append(cut_by)
        if split is None:
            parts.append(part)
        else:
            separator, halves = split
            stack.extend((half, len(parts)) for half in halves)
            parts.append(separator)
    parts, above = parts[::-1], np.array(above[::-1])
    rank = np.empty(count, dtype=int)
    rank[np.concatenate(parts)] = np.arange(count)
    unknowns = np.bincount(group)
    ends = np.concatenate([[0], np.cumsum([unknowns[part].sum() for part in parts])])
    return np.argsort(rank[group], kind="stable"), ends, np.where(above < 0, -1, len(parts) - 1 - above)


def _split(graph, position, part):
    """(separator, (half, half)) of the groups ``part`` with the smallest separator, uneven halves counted worse;
    None when no plane leaves a fifth of the groups on each side."""
    size, best = len(part), None
    local = graph[part][:, part]
    ranks = [int(quantile * (size - 1)) for quantile in QUANTILES]
    for axis in range(position.shape[1]):
        value = position[part, axis]
        ordered = np.sort(value)
        planes = np.array(sorted(set(ordered[ranks].tolist())))
        count = np.searchsorted(ordered, planes)                              # the groups below each plane
        planes = planes[(count >= 0.2 * size) & (count <= 0.8 * size)]
        if not len(planes):
            continue
        below = value[:, None] < planes
        # both sides of every plane in one product: columns (below, above) in turn
        sides = np.stack([below, ~below], axis=2).reshape(size, -1)
        others = sides[:, [k ^ 1 for k in range(sides.shape[1])]]
        separators = sides & (local @ others.astype(float) > 0)
        cuts = separators.sum(axis=0).tolist()
        amounts = sides.sum(axis=0).tolist()
        for k, cut in enumerate(cuts):
            larger = max(amounts[k] - cut, amounts[k ^ 1])
            cost = cut * (1.0 + max(0.0, larger / (size - cut) - 0.5))
            if best is None or cost < best[0]:
                best = (cost, separators[:, k], sides[:, k])
    if best is None:
        return None
    _, separator, side = best
    return part[separator], (part[side & ~separator], part[~side])


def layers_across(matrix, points):
    """(3,) the layers of a mesh along each axis of its body (``along_the_body``), the fewest first, through its unknowns'
    ``points`` (N, 3) and the CSC ``matrix`` that couples them: the extent over the mean distance of coupled unknowns, so
    flat and long cells count as they are. A plane mesh has none along its normal. The distances are those of up to 500
    columns."""
    size = matrix.shape[0]
    if not size:
        return np.zeros(3)
    columns = np.unique(np.linspace(0, size - 1, 500).astype(int))
    starts, counts = matrix.indptr[columns], np.diff(matrix.indptr)[columns]
    column = np.repeat(columns, counts)
    entry = np.arange(counts.sum()) + np.repeat(starts - np.cumsum(counts) + counts, counts)
    row = matrix.indices[entry]
    apart = row != column
    if not apart.any():
        return np.zeros(3)
    points = along_the_body(points)
    distance = np.abs(points[row[apart]] - points[column[apart]]).mean(axis=0)
    return np.sort(np.ptp(points, axis=0) / np.where(distance > 0, distance, 1.0))


def cross_section(matrix, points):
    """(layers, couplings) of a mesh through its unknowns' ``points`` and the CSC ``matrix`` that couples them.

    layers: the fewest of the three axes (``layers_across``); couplings: the layers of the two shorter axes and the
    entries per unknown multiplied, a measure of the matrix entries that cross a section. What a dissection gains
    grows with both, while making the order costs a time per unknown, so callers keep small, thin and slender meshes
    on SuperLU's own ordering by limits measured for their matrices."""
    if not matrix.shape[0]:
        return 0.0, 0.0
    layers = layers_across(matrix, points)
    return float(layers[0]), float(layers[0] * layers[1] * matrix.nnz / matrix.shape[0])


class OrderedFactor:
    """SuperLU's factor of ``matrix[order][:, order]``, solving in the original order of the unknowns.

    refined: the matrix, when every solve of ``A x = b`` (trans "N") is to be followed by one step of
    iterative refinement: x + F(b - A x)."""

    def __init__(self, lu, order, refined=None):
        self.lu, self.order, self.refined = lu, order, refined

    @property
    def shape(self):
        return self.lu.shape

    @property
    def nnz(self):
        return self.lu.nnz

    @property
    def L(self):                                                            # noqa: E743 - SuperLU's own name
        return self.lu.L

    @property
    def U(self):
        """SuperLU's U, its rows and columns in the elimination order."""
        return self.lu.U

    def solve(self, b, trans="N"):
        x = self._solve(b, trans)
        if self.refined is None or trans != "N":
            return x
        return x + self._solve(b - self.refined @ x, trans)

    def _solve(self, b, trans):
        y = self.lu.solve(b[self.order], trans=trans)
        x = np.empty_like(y)                                 # complex for a real b and a complex matrix
        x[self.order] = y
        return x


def pivots_accepted(matrix, lu):
    """Whether no pivot of ``lu`` is at rounding level of its largest. SciPy shows them only in a copy of the whole
    factor; the engines pass ``galerkin._pivot_check.pivots_accepted``, which reads them only when the matrix may be
    singular."""
    pivots = np.abs(lu.U.diagonal())
    return bool(pivots.size) and bool(pivots.min() > 1e3 * np.finfo(float).eps * pivots.max())


def backward_error(matrix, lu):
    """Backward error of ``lu`` on A x = A v (max norms), v_k = exp(i k), or cos k for a real matrix, whose factor
    solves real right-hand sides only; inf for a non-finite x."""
    v = np.exp(1j * np.arange(matrix.shape[0]))
    if not np.iscomplexobj(matrix):
        v = v.real
    b = matrix @ v
    x = lu.solve(b)
    if not np.all(np.isfinite(x)):
        return np.inf
    scale = abs(matrix).sum(axis=1).max() * np.abs(x).max() + np.abs(b).max()
    return float(np.abs(matrix @ x - b).max() / scale)


def dissected_factor(factor, matrix, points, groups=None, tolerance=1e-10, refine=False, order=None,
                     accepted=pivots_accepted):
    """The factor of a symmetric (real or complex) CSC ``matrix`` in SuperLU's symmetric mode, diagonal pivots
    preferred (threshold 0.01), in the order of ``nested_dissection``; None when it cannot be trusted: an exact
    zero pivot, a pivot at rounding level, or a check solve with a backward error above ``tolerance``. The caller
    then factors with partial pivoting. ``factor`` is SciPy's ``splu``, as the calling module names it.

    refine: whether every solve takes one step of iterative refinement. At some frequencies small diagonal pivots
    cost a solve two or three digits with a backward error the check accepts; the step gives them back for the time
    of one more solve. The check solve is made without it, so that it does not hide a wrong factor.

    order: the order of an earlier matrix with the same pattern, used again instead of making it.
    accepted: (matrix, lu) -> whether the pivots pass."""
    order = nested_dissection(matrix, points, groups) if order is None else order
    try:
        lu = OrderedFactor(factor(matrix[order][:, order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.01,
                                  options={"SymmetricMode": True}), order)
    except RuntimeError:
        return None
    if not accepted(matrix, lu) or backward_error(matrix, lu) > tolerance:
        return None
    lu.refined = matrix if refine else None
    return lu
