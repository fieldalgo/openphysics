# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Derivatives of eigenpairs that a NumPy eigensolver has already found.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

An eigensolver returns numbers. ``refine`` attaches derivatives to one simple
eigenpair (lambda0, x0) of A x = lambda B x, normalized x0^T B x0 = 1, by one
Newton step on the eigenproblem bordered by that normalization,

    [x; lambda] = [x0; lambda0] - J^{-1} F,
    J = [[A - lambda0 B, -B x0], [-x0^T B, 0]],
    F = [(A - lambda0 B) x0, (1 - x0^T B x0) / 2],

solved with the live A and B through the adjoint sparse solve: the values stay
those of the eigensolver up to its residual, the derivatives are the exact
implicit ones. J is singular exactly when lambda0 is multiple, so
``neighbour_gap`` measures the distance to the nearest other eigenvalue of the
whole pencil, also one the eigensolver did not return.
"""
import functools
import inspect

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import solve as core_solve
from .backend import lift, to_numpy
from .sparse import CooMatrix
from .solve import splu

DEGENERATE_GAP = 1e-8
_DENSE_LIMIT = 300


class DegenerateModeWarning(RuntimeWarning):
    """A returned eigenvalue is multiple (to DEGENERATE_GAP): its derivatives are NaN."""


class StaticFamilyNearCutoffWarning(RuntimeWarning):
    """k0^2 is too near a TM cutoff of the PEC box to deflate the vector search's static family;
    the search ran undeflated, as before deflation (galerkin._waveguide_kernels)."""


#: SciPy's ARPACK drivers as imported, so a test that replaces ``spla.eigs`` does not change
#: the capability answer.
_ARPACK = {"eigs": spla.eigs, "eigsh": spla.eigsh}


@functools.cache
def _takes_rng(solver) -> bool:
    """Whether ``solver`` has an ``rng`` parameter (SciPy's eigs and eigsh from 1.17)."""
    return "rng" in inspect.signature(solver).parameters


def arpack_rng(solver="eigs") -> dict:
    """``{"rng": np.random.default_rng(0)}`` for an ARPACK call, or ``{}`` before SciPy 1.17.

    ARPACK asks for a random start vector when its Krylov space breaks down (a search that
    reaches an exactly degenerate cluster, such as the static family of the vector mode
    pencil); SciPy fills it from ``rng``, and with ``rng=None`` from operating-system entropy,
    so such a search differed from run to run. A new generator with seed 0 per call makes it
    reproducible on one build, whatever was called before; a call that draws no restart
    vector is unchanged. ``solver`` is ``"eigs"``, ``"eigsh"`` or a callable (tests).
    """
    function = _ARPACK[solver] if isinstance(solver, str) else solver
    return {"rng": np.random.default_rng(0)} if _takes_rng(function) else {}


class EigenSearchError(spla.ArpackNoConvergence, ValueError):
    """ARPACK did not find the wanted eigenvalues, in a wider search either. ``eigenvalues`` and ``eigenvectors`` hold
    those that the last search did find."""

    def __str__(self):
        return super().__str__().removeprefix("ARPACK error -1: ")

    def __reduce__(self):                                           # SciPy's error does not come back from a pickle
        return type(self), (str(self), self.eigenvalues, self.eigenvectors)


def stalled(error):
    """Whether an ``ArpackError`` says that a wider Krylov space may find what this one did not: no convergence, or
    error 3, a restart that no shift was left for. Hundreds of equal eigenvalues end in either, by rounding. SciPy
    gives the number in the text alone."""
    return isinstance(error, spla.ArpackNoConvergence) or str(error).startswith("ARPACK error 3:")


#: the Krylov spaces of the searches after one that did not converge: at least so many vectors, and so many times ``k``
WIDER = ((60, 4), (160, 8))
#: the restarts of each; a search that converges needs a few dozen
RESTARTS = 1000


def arpack_search(solver, operator, **options):
    """``solver(operator, **options)``, SciPy's eigs or eigsh, repeated in wider Krylov spaces when it stalls.

    One starting vector holds one direction of a repeated eigenvalue; the others enter by rounding, and a search among
    many equal ones can stall by chance. A search that converges at once is SciPy's to the bit. Raises
    ``EigenSearchError``, which is SciPy's ``ArpackNoConvergence`` and a ValueError, when the wider ones stall too."""
    try:
        return solver(operator, **options)
    except spla.ArpackError as exc:
        if not stalled(exc):
            raise
        failed = exc
    k, size, used = options["k"], operator.shape[0], options.get("ncv") or 0
    for least, times in WIDER:
        vectors = min(size, max(least, times * k, used + 1))
        try:
            return solver(operator, **{**options, "ncv": vectors, "maxiter": RESTARTS, **_fresh(options)})
        except spla.ArpackError as exc:
            if not stalled(exc):
                raise
            failed = exc
        used = vectors
    values = getattr(failed, "eigenvalues", np.empty(0))            # error 3 brings none
    found = getattr(failed, "eigenvectors", np.empty((size, 0)))
    raise EigenSearchError(
        f"the search for eigenvalues found only {len(values)} of {k}, in wider searches too. It stalls when many are "
        "equal or nearly so, as in a model of many identical parts or one that is symmetric in several directions. Ask "
        "for another number of modes (a few more, or fewer), or model one of the identical parts, or the symmetric part "
        f"({failed})", values, found) from failed


def _fresh(options):
    """The restart generator of ``arpack_rng`` anew: the search that stalled has drawn from the other."""
    return {"rng": np.random.default_rng(0)} if "rng" in options else {}


def dominant_eigenvalue(operator, tol):
    """The eigenvalue of largest modulus of ``operator`` (ARPACK, v0 = ones, seeded), or None when
    ARPACK does not converge. It calls SciPy's eigs as imported, so a test that replaces
    ``spla.eigs`` to record a mode search sees only that search."""
    try:
        values = _ARPACK["eigs"](operator, k=1, which="LM", v0=np.ones(operator.shape[0]), tol=tol,
                                 return_eigenvectors=False, **arpack_rng())
    except spla.ArpackError:
        return None
    return complex(values[0])


def scipy_matrix(matrix):
    """The numbers of a CooMatrix as a SciPy CSC matrix."""
    return sp.coo_matrix((to_numpy(matrix.values), (matrix.rows, matrix.cols)),
                         shape=matrix.shape).tocsc()


def neighbour_gap(a, b, lam0):
    """Relative distance from lam0 to the nearest other eigenvalue of a x = lam b x.

    a and b are SciPy sparse matrices of numbers. Small pencils are solved
    densely; larger ones by shift-invert Arnoldi next to lam0, which finds the
    two eigenvalues nearest to it whether or not a solver returned them. If the
    neighbour cannot be found, the gap is reported as 0 (not certified).
    """
    n = a.shape[0]
    scale = abs(lam0) if lam0 != 0 else 1.0
    if n <= _DENSE_LIMIT:
        values = la.eigvals(a.toarray(), b.toarray())
        distance = np.sort(np.abs(values - lam0))
        return float(distance[1] / scale) if len(distance) > 1 else np.inf
    sigma = lam0 + 1e-10 * scale
    dtype = np.result_type(a.dtype, b.dtype, np.complex128 if np.iscomplexobj(lam0) else np.float64)
    try:
        lu = splu((a - sigma * b).tocsc().astype(dtype))
        operator = spla.LinearOperator((n, n), matvec=lambda v: lu.solve(b @ v), dtype=dtype)
        nu = spla.eigs(operator, k=2, which="LM", v0=np.random.default_rng(0).standard_normal(n),
                       return_eigenvectors=False, tol=1e-12, **arpack_rng())
    except (RuntimeError, spla.ArpackError):
        return 0.0
    with np.errstate(divide="ignore"):
        values = sigma + 1.0 / nu
    distance = np.sort(np.abs(values - lam0))
    return float(distance[1] / scale)


def nearest_eigenvalues(a, b, lam, k):
    """The k eigenvalues of a x = lam b x nearest to ``lam``, or None if shift-invert Arnoldi fails.

    a and b are SciPy sparse matrices of numbers; small pencils are solved densely.
    """
    n = a.shape[0]
    if n <= _DENSE_LIMIT:
        values = la.eigvals(a.toarray(), b.toarray())
        return list(values[np.argsort(np.abs(values - lam))[:k]])
    scale = abs(lam) if lam != 0 else 1.0
    sigma = lam + 1e-10 * scale
    if not np.iscomplexobj(a) and not np.iscomplexobj(b) and sigma.imag == 0:
        sigma = sigma.real
    dtype = np.result_type(a.dtype, b.dtype, np.complex128 if np.iscomplexobj(sigma) else np.float64)
    try:
        lu = splu((a - sigma * b).tocsc().astype(dtype))
        operator = spla.LinearOperator((n, n), matvec=lambda v: lu.solve(b @ v), dtype=dtype)
        nu = spla.eigs(operator, k=min(k, n - 2), which="LM", v0=np.random.default_rng(0).standard_normal(n),
                       return_eigenvectors=False, tol=1e-12, **arpack_rng())
    except (RuntimeError, spla.ArpackError):
        return None
    with np.errstate(divide="ignore"):
        return list(sigma + 1.0 / nu)


def degenerate_modes(a, b, eigenvalues):
    """Indices of the returned eigenvalues that are multiple to DEGENERATE_GAP."""
    eigenvalues = np.asarray(eigenvalues)
    out = []
    for i, lam in enumerate(eigenvalues):
        scale = abs(lam) if lam != 0 else 1.0
        among_returned = any(j != i and abs(lam - other) <= DEGENERATE_GAP * max(scale, abs(other))
                             for j, other in enumerate(eigenvalues))
        if among_returned or neighbour_gap(a, b, lam) <= DEGENERATE_GAP:
            out.append(i)
    return out


def _two_product(a, b):
    """``a * b`` as rounded product and its exact rounding error (Dekker; no fused multiply-add needed)."""
    p = a * b
    c = 134217729.0 * a     # 2**27 + 1 splits a double in two halves
    a_hi = c - (c - a)
    c = 134217729.0 * b
    b_hi = c - (c - b)
    a_lo, b_lo = a - a_hi, b - b_hi
    return p, ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo


def _accurate_sum(terms, small):
    """The sum of ``terms`` and ``small``, the rounding errors of adding ``terms`` in pairs included."""
    small = float(np.sum(small))
    while len(terms) > 1:
        if len(terms) % 2:
            terms = np.append(terms, 0.0)
        a, b = terms[::2], terms[1::2]
        s = a + b
        t = s - a
        small += float(np.sum((a - (s - t)) + (b - t)))
        terms = s
    return float(terms[0]) + small if len(terms) else small


def _bilinear(matrix, x):
    """x^T M x (no conjugate) as if summed in about twice the working precision, rounded once.

    np.longdouble would do on Linux x86, but it is an ordinary double on Windows and on some ARM systems.
    """
    matrix = matrix.tocoo()
    left, right = x[matrix.row], x[matrix.col]
    entries = np.asarray(matrix.data, dtype=complex)
    parts = {"real": ([], []), "imag": ([], [])}
    for u, v, sign, kind in ((left.real, right.real, 1.0, "real"), (left.imag, right.imag, -1.0, "real"),
                             (left.real, right.imag, 1.0, "imag"), (left.imag, right.real, 1.0, "imag")):
        p, e = _two_product(u, v)
        # (entries.real + i entries.imag) times the real or the imaginary part of left * right
        turned = (("real", 1.0), ("imag", 1.0)) if kind == "real" else (("imag", 1.0), ("real", -1.0))
        for (target, turn), d in zip(turned, (entries.real, entries.imag)):
            q, f = _two_product(sign * turn * d, p)
            parts[target][0].append(q)
            parts[target][1].append(f + sign * turn * d * e)
    return complex(*(_accurate_sum(np.concatenate(terms), np.concatenate(small)) for terms, small in parts.values()))


def symmetric_rayleigh(a, b, x, lam):
    """The eigenvalue x^T A x / x^T B x that the vector ``x`` of a complex symmetric pencil gives.

    The left eigenvector of such a pencil is x itself, so the error of the quotient is the square of the
    error of x, over |x^T B x|. An eigensolver's own ``lam`` instead carries the rounding of its solves times
    the condition number |x|^T |B| |x| / |x^T B x|, which a strongly absorbed mode of a PML makes large
    (1e5 and more). The same factor multiplies the rounding of the quotient's sums, so they are carried in
    twice the working precision.

    ``lam`` is returned unchanged where x^T B x vanishes against its terms (below the square root of the
    rounding unit): a multiple eigenvalue has such vectors in its eigenspace, and the quotient says nothing.
    """
    size = np.abs(x)
    norm = _bilinear(b, x)
    if not abs(norm) > np.sqrt(np.finfo(float).eps) * float(size @ (abs(b) @ size)):
        return lam
    return _bilinear(a, x) / norm


def refine(xp, a, b, x0, lam0):
    """The eigenpair (x0, lam0) with derivatives: one bordered Newton step (module docstring).

    a and b are live CooMatrix; x0 holds numbers with x0^T B x0 = 1 (no
    conjugate). Returns live (x, lam).
    """
    n = a.shape[0]
    lam0 = complex(lam0) if np.iscomplexobj(lam0) else float(lam0)
    dtype = xp.complex128 if (np.iscomplexobj(x0) or np.iscomplexobj(lam0)
                              or "complex" in str(a.values.dtype) + str(b.values.dtype)) else xp.float64
    x0 = lift(xp, np.asarray(x0, dtype=complex if dtype == xp.complex128 else float))
    bx = b.matvec(x0)
    residual = xp.concat([a.matvec(x0) - lam0 * bx, xp.reshape(0.5 * (1 - x0 @ bx), (1,))])
    rows = np.concatenate([a.rows, b.rows, np.arange(n), np.full(n, n)])
    cols = np.concatenate([a.cols, b.cols, np.full(n, n), np.arange(n)])
    bordered = CooMatrix(rows, cols, xp.concat([xp.astype(a.values, dtype),
                                                xp.astype(-lam0 * b.values, dtype),
                                                xp.astype(-bx, dtype), xp.astype(-bx, dtype)]),
                         (n + 1, n + 1))
    step = core_solve.solve(bordered, xp.astype(residual, dtype))
    return x0 - step[:n], lam0 - step[n]
