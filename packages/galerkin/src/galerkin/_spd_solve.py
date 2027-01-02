# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Dirichlet solve of a large symmetric positive definite system by conjugate gradients, accepted by a correction.

Internal module, consistent units: not part of galerkin's public API. Two callers, both only
above ``ITERATIVE_ABOVE`` free unknowns: the steady 3D heat solve (``galerkin.thermal3d``, through
``iterate_dirichlet``) and the 3D elastic equilibrium (``galerkin._elasticity3d``, through
``RepeatedSolve``, one operator with several right-hand sides). At or below that number each keeps
its direct solve (SuperLU) and its results bit for bit.

``iterate_dirichlet`` returns a solution or ``None``. ``None`` means "not accepted": the caller
then makes the direct call it makes below the threshold, and that call's result or refusal is
final. The rule (docs/packages/galerkin/thermal3d.md):

- the iteration is entered only when every diagonal entry of the free block is at least
  ``DIAGONAL_FLOOR`` (2^-960) and finite. An entry of a positive definite block is at most
  ``sqrt(a_ii a_jj)`` in magnitude, so above the floor every entry that matters at rounding level
  (at least 2^-52 of that bound) is a normal number at or above 2^-1012. This is a statement about the
  stored matrix, not about underflow inside an element's own arithmetic before assembly;
- the free block and its right-hand side are scaled by powers of two (exact), so that no product
  of the recurrence underflows or overflows for a system whose entries are far from 1;
- conjugate gradients on the scaled block with its diagonal as preconditioner, from zero, until
  the recursively updated residual satisfies ``||r||_2 <= CG_RTOL ||b||_2``;
- then the residual ``b - K x`` is computed from K and x, the correction equation ``K e = r`` is
  solved by the same iteration, ``x`` becomes ``x + e``, and the result is accepted when
  ``max|e| <= correction_limit * max|x|`` (the caller's limit; x is the solver's own variable, the
  increment from the reference temperature). Up to ``CORRECTION_ROUNDS`` corrections. The elastic solve
  (``RepeatedSolve``) then takes up to ``ACCURATE_ROUNDS`` more, each from the residual computed as if in twice the
  working precision (``accurate_residual``), under the same test: in working precision the residual's own rounding,
  about eps (|K| |x|), bounds how small a correction can get, and on stiff order 2 systems that floor lies above the
  limit. A result an ordinary correction accepts is unchanged; the heat solve takes no such round;
- every solve of one call together takes at most ``iteration_cap(n)`` iterations;
- ``stop_early=True`` (the elastic solve, only while its direct factorization can follow) gives the
  first solve at most ``first_solve_limit(cap)``, three fifths of the cap. A result is accepted only
  after a correction (or with a residual of exactly zero), and a correction solves the same operator to
  the same relative tolerance: past that limit it would have to take less than two thirds of the
  iterations of the first solve. A first solve that converges within the limit is followed by the same
  operations as without it, so the result has the same bits;
- ``preconditioner="amg"`` (heat, opt-in) replaces the diagonal by one V-cycle of smoothed
  aggregation from the optional PyAMG dependency (``galerkin._amg``), built once per call on the
  scaled block; everything else above is unchanged. The elastic solve's ``preconditioner="amg"``
  gives ``RepeatedSolve`` a builder instead (``preconditioner=build``, ``build(matrix_exponent)``
  returning ``(apply, levels)`` for the block scaled by ``2^-matrix_exponent``), called once per
  operator. The default ``"diagonal"`` performs exactly the operations it did before the option existed.
  ``RepeatedSolve(cap=...)`` gives the iteration another cap; the elastic solve passes
  ``amg_iteration_cap(n)`` with its AMG builder (an AMG iteration costs far more than a diagonal one, so the
  diagonal's cap would let a system that is not accepted run for half an hour before saying so).

Not accepted: the cap reached (or, with ``stop_early``, the first solve's limit); a number that is not finite or a step of the recurrence that is
not a descent (``p . K p`` or ``r . z`` not positive); a diagonal entry below the floor or not finite;
the correction test not met; a solution that is zero after a correction; the max-norm residual of
the returned vector above ``RESIDUAL_LIMIT`` (a check on what is returned: it bounds no error).
"""
import contextlib
import math
import threading
import time
from types import MappingProxyType

import numpy as np
from .core import threads as _parallel

ITERATIVE_ABOVE = 10_000
#: where ``rough_solve`` stops
ROUGH = 1e-2
CG_RTOL = 1e-13
CORRECTION_ROUNDS = 3
#: corrections whose residual is computed in twice the working precision (``accurate_residual``), taken by the
#: elastic solve (``RepeatedSolve``) only after its ``CORRECTION_ROUNDS`` ordinary corrections did not meet the test
ACCURATE_ROUNDS = 3
RESIDUAL_LIMIT = 1e-12
DIAGONAL_FLOOR = 2.0 ** -960


def iteration_cap(n: int) -> int:
    """ceil(100 n^(1/3)) in integer arithmetic: the smallest m with m^3 >= 10^6 n."""
    target = 1_000_000 * int(n)
    m = max(round(target ** (1.0 / 3.0)), 1)
    while m ** 3 < target:
        m += 1
    while m > 1 and (m - 1) ** 3 >= target:
        m -= 1
    return m


#: The cap of the elastic solve's AMG iteration (``amg_iteration_cap``). Measured order 2 CAD solves accepted by
#: it took at most 701 iterations in all, over two right-hand sides (a thermo-structural NIST part of 629,364
#: unknowns, 701; 13 solves from 18,759 to 973,038 unknowns, 204 to 680; packages of about 210,000 unknowns 417 to
#: 419). The first solve's limit under ``stop_early``, three fifths of this, 1,500, is at least twice that largest
#: total (1,402).
AMG_ITERATION_CAP = 2_500


def amg_iteration_cap(n: int) -> int:
    """The elastic AMG iteration's cap: ``iteration_cap(n)``, at most ``AMG_ITERATION_CAP``."""
    return min(iteration_cap(n), AMG_ITERATION_CAP)


#: The time budget of an iteration started inside ``deadline`` (``TimeBudget``): each conjugate-gradient call
#: after the first is taken to need at least DEADLINE_SHARE of the first call's time, and the solve at least
#: DEADLINE_CALLS calls. Measured on order 2 CAD solves with AMG (12 models, 18,759 to 514,227 unknowns): every
#: later call took at least 0.89 of the first call's iterations, and with 0.6 the bound never exceeded the actual end
#: of any accepted solve at any checkpoint (0.85: 1.10 on small, fast solves). Order 2 solves two right-hand sides,
#: each a solve and at least one correction: four calls.
DEADLINE_SHARE = 0.6
DEADLINE_CALLS = 4
#: iterations between two checks of the budget
DEADLINE_CHECK_EVERY = 10
_deadline = threading.local()


@contextlib.contextmanager
def deadline(at):
    """Within it, an iteration of ``RepeatedSolve`` built in this thread stops once the earliest end of its solve,
    bounded from below by ``TimeBudget``, passes ``at`` (``time.monotonic()``): the iteration is then not accepted
    (the factorization follows where the caller allows one; otherwise the caller's refusal says why). ``at`` None:
    no deadline. Nothing changes outside it."""
    previous = getattr(_deadline, "at", None)
    _deadline.at = None if at is None else float(at)
    try:
        yield
    finally:
        _deadline.at = previous


class TimeBudget:
    """A lower bound on the end of an iterated solve against ``deadline`` (``time.monotonic()``): with D the time of
    the first conjugate-gradient call (so far, while it runs), the end is at least now, plus the rest of the current
    call (at least ``share`` D), plus ``share`` D for each call still owed of ``calls``. ``over()`` is True, and
    ``stopped`` holds ``{elapsed_s, at_least_s}`` (from the budget's start), once that bound passes the deadline."""

    def __init__(self, deadline, calls=DEADLINE_CALLS, share=DEADLINE_SHARE):
        self.deadline, self.calls, self.share = float(deadline), int(calls), float(share)
        self.started = time.monotonic()
        self.first = self.current = None
        self.done = 0
        self.stopped = None

    def begin(self):
        self.current = time.monotonic()

    def end(self):
        if self.current is not None:
            if self.first is None:
                self.first = time.monotonic() - self.current
            self.done += 1
            self.current = None

    def over(self):
        now = time.monotonic()
        running = 0.0 if self.current is None else now - self.current
        if self.first is None:
            first = running
            bound = now + (self.calls - 1) * self.share * first
        else:
            first = self.first
            owed = max(0, self.calls - self.done - (1 if self.current is not None else 0))
            bound = now + max(0.0, self.share * first - running) + owed * self.share * first
        if bound > self.deadline:
            self.stopped = dict(elapsed_s=now - self.started, at_least_s=bound - self.started)
            return True
        return False


def first_solve_limit(cap: int) -> int:
    """The iterations the first solve may take under ``stop_early``: three fifths of the cap, at least 1."""
    return max(3 * int(cap) // 5, 1)


def _with_values(K, data):
    """A matrix of K's class, shape and pattern with ``data``; it shares K's index arrays, so neither may be
    changed in place. (The SciPy constructors copy their arrays, hence the assignment.)"""
    out = type(K)(K.shape, dtype=data.dtype)
    out.data, out.indices, out.indptr = data, K.indices, K.indptr
    return out


def _absolute(K):
    """``abs(K)``; of a CSR or CSC matrix without a copy of its index arrays."""
    if K.format not in ("csr", "csc"):
        return abs(K)
    K.sum_duplicates()                            # as abs(K) does; nothing to do on an assembled matrix
    return _with_values(K, np.abs(K.data))


def _scaled(A, matrix_exponent, own):
    """The CSR matrix ``2^-matrix_exponent A``. It shares A's index arrays unless ``own`` (a caller that hands
    it to code that may change it in place) or A is not in canonical format."""
    data = np.ldexp(A.data, -matrix_exponent)
    if own or not A.has_canonical_format:
        A = A.copy()
        A.data = data
        return A
    return _with_values(A, data)


class Pause:
    """One question asked of an elastic system's first iteration (``RepeatedSolve(pause=...)``): at iteration ``at``
    of its first conjugate-gradient run, ``decide(norms, target)`` with the residual norms of iterations 1 to ``at``
    and the norm that run must reach. True: the iteration stops there and the system is factored (``factor`` is
    then True); anything else: it goes on from where it is, to the same iterations and bits as without the
    question. Asked at most once per solve (``fresh()`` before each: ``RepeatedSolve.restart`` starts a new one); never
    where that run converges or stops before ``at``."""

    def __init__(self, at, decide):
        if isinstance(at, bool) or not isinstance(at, (int, np.integer)) or at < 1:
            raise ValueError("a pause is at a positive whole number of iterations")
        if not callable(decide):
            raise TypeError("a pause's decide is callable")
        self.at, self.decide, self.asked, self.factor = int(at), decide, False, False

    def fresh(self):
        """Forget the last answer: the next solve is asked anew."""
        self.asked, self.factor = False, False

    def asks(self, norms, target):
        self.asked = True
        self.factor = self.decide(list(norms), float(target)) is True
        return self.factor


def residual_measure(K, V, f, free) -> float:
    """max |K V - f| on the free rows over max(|K| |V| + |f|) on all rows (the heat solve's gate)."""
    residual = (K @ V - f)[free]
    if not len(free):
        return 0.0
    scale = max(float(np.linalg.norm(_absolute(K) @ np.abs(V) + np.abs(f), np.inf)), np.finfo(float).tiny)
    return float(np.linalg.norm(residual, np.inf)) / scale


def exponent(value: float) -> int:
    """e with 2^e at or below a positive finite value (scaling by 2^-e with ldexp is exact, also for
    subnormal values, where 1 / 2^e would overflow)."""
    return math.frexp(value)[1] - 1


def enterable(diagonal) -> bool:
    """Every diagonal entry is finite and at least ``DIAGONAL_FLOOR`` (so also positive)."""
    return bool(np.all(np.isfinite(diagonal)) and np.all(diagonal >= DIAGONAL_FLOOR))


def pcg(A, diagonal, b, maxiter, apply=None, budget=None, pause=None, rtol=CG_RTOL):
    """``(x, converged, iterations)``: conjugate gradients with the diagonal as preconditioner, from zero.

    ``apply``, when given, is used as the preconditioner instead (``z = apply(r)``).

    Converged when the recursively updated residual has ``||r||_2 <= rtol ||b||_2``. Not converged
    when ``maxiter`` is reached, when a number is not finite, or when ``r . z`` or ``p . A p`` is not
    positive (the matrix is then not positive definite to working precision). With ``budget`` (``TimeBudget``),
    also not converged once ``budget.over()``, checked every ``DEADLINE_CHECK_EVERY`` iterations. With ``pause``
    (``Pause``), also not converged where its question, asked once at its iteration, answers to factor."""
    x = np.zeros(len(b))
    target = rtol * float(np.linalg.norm(b))
    r = b.copy()
    if not np.isfinite(target) or (target == 0.0 and np.any(b)):
        return x, False, 0                         # the norm overflowed, or underflowed to zero: not a solve
    if float(np.linalg.norm(r)) <= target:
        return x, True, 0
    with _parallel.RowSplitMatvec(A) as matvec:
        if budget is None:
            return _pcg_loop(matvec, diagonal, b, maxiter, apply, x, r, target, pause=pause)
        budget.begin()
        try:
            return _pcg_loop(matvec, diagonal, b, maxiter, apply, x, r, target, budget, pause=pause)
        finally:
            budget.end()


def _pcg_loop(matvec, diagonal, b, maxiter, apply, x, r, target, budget=None, pause=None):
    """The iterations of ``pcg``; ``matvec(p)`` is ``A @ p`` (row blocks on threads, the same bits). ``pause``
    reads the residual norms and changes nothing of the iteration while it goes on."""
    norms = [] if pause is not None and pause.at <= maxiter else None
    z = r / diagonal if apply is None else apply(r)
    p = z.copy()
    rz = float(r @ z)
    for iteration in range(1, maxiter + 1):
        if not (rz > 0.0 and np.isfinite(rz)):
            return x, False, iteration - 1
        Ap = matvec(p)
        curvature = float(p @ Ap)
        if not (curvature > 0.0 and np.isfinite(curvature)):
            return x, False, iteration - 1
        step = rz / curvature
        x += step * p
        r -= step * Ap
        norm = float(np.linalg.norm(r))
        if not np.isfinite(norm):
            return x, False, iteration
        if norm <= target:
            return x, True, iteration
        if budget is not None and iteration % DEADLINE_CHECK_EVERY == 0 and budget.over():
            return x, False, iteration
        if norms is not None:
            norms.append(norm)
            if iteration == pause.at:
                if pause.asks(norms, target):
                    return x, False, iteration
                norms = None
        z = r / diagonal if apply is None else apply(r)
        rz_next = float(r @ z)
        p *= rz_next / rz
        p += z
        rz = rz_next
    return x, False, maxiter


_SPLIT = 134217729.0                              # 2^27 + 1, Dekker's splitting of a double into two halves


def _two_product(a, b):
    """``(p, e)`` with ``p = fl(a b)`` and ``p + e = a b`` exactly (Dekker; no fused multiply-add, no long double),
    elementwise, for products that neither overflow nor underflow."""
    p = a * b
    t = _SPLIT * a
    a_high = t - (t - a)
    a_low = a - a_high
    t = _SPLIT * b
    b_high = t - (t - b)
    b_low = b - b_high
    return p, ((a_high * b_high - p) + a_high * b_low + a_low * b_high) + a_low * b_low


def accurate_residual(A, x, b):
    """``b - A x`` for a CSR matrix, as accurate as if computed in twice the working precision and rounded once:
    each product split exactly (``_two_product``) and each row summed by Sum2 (Ogita, Rump and Oishi 2005: a chain
    of error-free two-sums with the errors added in working precision). Same on every platform (only IEEE double
    operations, in a fixed order)."""
    indptr, indices = A.indptr, A.indices
    product, error = _two_product(A.data, x[indices])
    total = np.array(b, dtype=float, copy=True)
    lost = np.zeros_like(total)
    lengths = np.diff(indptr)
    order = np.argsort(-lengths, kind="stable")       # rows by length, longest first: the rows still summing
    longest = int(lengths[order[0]]) if len(order) else 0
    live = np.searchsorted(-lengths[order], -np.arange(longest), side="left")    # rows longer than j
    for j in range(longest):
        rows = order[:live[j]]
        k = indptr[rows] + j
        a, y = total[rows], -product[k]
        t = a + y
        z = t - a
        lost[rows] += ((a - (t - z)) + (y - z)) - error[k]
        total[rows] = t
    return total + lost


def _iterate(A, b, correction_limit, counts, preconditioner="diagonal", stop_early=False, cap=None, budget=None,
             accurate_rounds=0, last=None, pause=None):
    """The accepted solution of ``A x = b`` or None; ``counts`` receives what was done. ``cap``: the
    iterations of the call, ``iteration_cap(n)`` when None. ``budget`` (``TimeBudget``): stopped when it is over
    (``counts["stopped"]`` "time"). ``accurate_rounds``: after ``CORRECTION_ROUNDS`` ordinary corrections that did
    not meet the test, up to that many more whose residual is ``accurate_residual`` (``counts["accurate"]`` how
    many); a result accepted by an ordinary correction is the same as with 0. ``last``, a list, receives the latest
    iterate (unscaled) when the result is not accepted after an iteration ran (the 3D phase-change solve uses it as
    an inexact direction); it changes nothing else."""
    n = A.shape[0]
    cap = iteration_cap(n) if cap is None else int(cap)
    first = first_solve_limit(cap) if stop_early else cap
    counts.update(unknowns=n, cap=cap, iterations=0, corrections=0, last_correction=None)
    if preconditioner != "diagonal":
        counts.update(preconditioner="amg", levels=None)
    diagonal = A.diagonal()
    largest_load = float(np.max(np.abs(b)))
    if not (enterable(diagonal) and np.all(np.isfinite(A.data)) and np.isfinite(largest_load)):
        return None
    matrix_exponent, load_exponent = exponent(float(diagonal.max())), exponent(largest_load)
    back = load_exponent - matrix_exponent
    A = _scaled(A, matrix_exponent, own=preconditioner != "diagonal")
    diagonal = np.ldexp(diagonal, -matrix_exponent)
    b = np.ldexp(b, -load_exponent)
    apply = None
    if preconditioner == "amg":
        from . import _amg
        apply, counts["levels"] = _amg.preconditioner(A)
    elif callable(preconditioner):
        apply, counts["levels"] = preconditioner(matrix_exponent)
    # the default calls keep the exact form of earlier releases (no preconditioner argument)
    if budget is not None:
        x, converged, used = pcg(A, diagonal, b, first, apply, budget=budget, pause=pause)
    elif pause is not None:
        x, converged, used = pcg(A, diagonal, b, first, apply, pause=pause)
    else:
        x, converged, used = pcg(A, diagonal, b, first) if apply is None else pcg(A, diagonal, b, first, apply)
    counts["iterations"] = used
    if pause is not None and pause.factor:
        counts["paused"] = "factor"
        return None
    if not converged:
        if budget is not None and budget.stopped is not None:
            counts["stopped"] = "time"
        if last is not None:
            last.append(np.ldexp(x, back))
        return None
    for round_ in range(CORRECTION_ROUNDS + int(accurate_rounds)):
        if round_ < CORRECTION_ROUNDS:
            residual = b - A @ x
        else:                                     # the ordinary corrections stalled at the residual's rounding
            residual = accurate_residual(A, x, b)
            counts["accurate"] = counts.get("accurate", 0) + 1
        if not np.all(np.isfinite(residual)):
            return None
        if not np.any(residual):
            x = np.ldexp(x, back)                 # the residual is exactly zero: nothing to correct
            return x if np.all(np.isfinite(x)) else None
        left = cap - counts["iterations"]
        if budget is not None:
            correction, converged, used = pcg(A, diagonal, residual, left, apply, budget=budget)
        else:
            correction, converged, used = (pcg(A, diagonal, residual, left) if apply is None
                                           else pcg(A, diagonal, residual, left, apply))
        counts["iterations"] += used
        counts["corrections"] += 1
        if not converged:
            if budget is not None and budget.stopped is not None:
                counts["stopped"] = "time"
            if last is not None:
                last.append(np.ldexp(x + correction, back))
            return None
        x = x + correction
        largest = float(np.max(np.abs(x)))
        if not (np.isfinite(largest) and largest > 0.0):
            return None
        counts["last_correction"] = float(np.max(np.abs(correction))) / largest
        if counts["last_correction"] <= correction_limit:
            x = np.ldexp(x, back)
            return x if np.all(np.isfinite(x)) else None
    if last is not None:
        last.append(np.ldexp(x, back))
    return None


def iterate(A, b, *, correction_limit, counts, preconditioner="diagonal", last=None):
    """The accepted solution of ``A x = b`` (A a symmetric positive definite CSR block, b its right-hand side) by the
    module's rule, or None; ``counts`` receives what was done and ``last``, a list, the latest iterate when the result
    is not accepted. For a caller that forms its own block (the 3D phase-change Newton directions); the operations
    are those of ``iterate_dirichlet``'s iteration."""
    if preconditioner == "diagonal":
        return _iterate(A, b, correction_limit, counts, last=last)
    return _iterate(A, b, correction_limit, counts, preconditioner, last=last)


class SolverPath:
    """What the linear solves of one call did, for its result's ``solver_path``: give ``counts`` to ``iterate_dirichlet``, call
    ``iterated()`` after it, and set ``factorized`` before a factorization."""

    def __init__(self, preconditioner):
        self.preconditioner, self.counts, self.iterations, self.factorized = preconditioner, {}, 0, False

    def iterated(self):
        self.iterations += int(self.counts.get("iterations") or 0)
        self.counts.clear()

    def report(self):
        return MappingProxyType({"preconditioner": self.preconditioner if self.iterations else None, "iterations": self.iterations,
                                 "factorized": self.factorized})


def iterate_dirichlet(K, f, dirichlet, *, correction_limit, counts=None, preconditioner="diagonal"):
    """``V`` with ``K V = f`` on the free nodes and ``V = g`` on the keys of ``dirichlet``, or None.

    K: real symmetric (N, N) SciPy CSR whose free block is positive definite; f: (N,) real.
    dirichlet: {node index: value}; the split into free and fixed nodes is
    ``galerkin.solver.solve_dirichlet``'s. None when the iteration is not accepted (module docstring):
    the caller then solves directly. ``counts``, a dict, receives ``unknowns``, ``cap``,
    ``iterations``, ``corrections`` and ``last_correction`` (with ``preconditioner="amg"`` also
    ``preconditioner`` and ``levels``, the number of AMG levels). ``preconditioner`` is ``"diagonal"``
    (default) or ``"amg"`` (module docstring).
    """
    counts = {} if counts is None else counts
    n = K.shape[0]
    V = np.zeros(n)
    is_fixed = np.zeros(n, dtype=bool)
    if dirichlet:
        nodes = np.fromiter(dirichlet.keys(), dtype=int, count=len(dirichlet))
        V[nodes] = np.fromiter(dirichlet.values(), dtype=float, count=len(dirichlet))
        is_fixed[nodes] = True
    free = np.flatnonzero(~is_fixed)
    fixed = np.flatnonzero(is_fixed)
    if not len(free):
        return None
    rows = K[free]
    A = rows[:, free].tocsr()
    b = f[free] - rows[:, fixed] @ V[fixed]
    if not np.all(np.isfinite(b)):
        return None
    if not np.any(b):
        counts.update(unknowns=len(free), cap=iteration_cap(len(free)), iterations=0, corrections=0,
                      last_correction=None)
        return V if enterable(A.diagonal()) else None        # the solution of a definite block with b = 0
    x = (_iterate(A, b, correction_limit, counts) if preconditioner == "diagonal"
         else _iterate(A, b, correction_limit, counts, preconditioner))
    if x is None:
        return None
    V[free] = x
    if not residual_measure(K, V, f, free) <= RESIDUAL_LIMIT:
        return None
    return V


def rough_solve(matrix, right, *, like=None, tolerance=ROUGH):
    """``matrix x = right`` by conjugate gradients with the diagonal until the preconditioned residual is ``tolerance`` of the first:
    for an estimate, not for an answer. Symmetric positive definite; the best there is after as many steps as unknowns. ``like``: a
    vector that may resemble the answer; its best multiple is the start."""
    inverse = 1 / matrix.diagonal()
    x, residual = np.zeros(len(right)), np.array(right, dtype=float)
    end = tolerance**2 * (residual @ (inverse * residual))
    if like is not None and np.any(like):
        image = matrix @ like
        share = (residual @ like) / (like @ image)
        x, residual = share * like, residual - share * image
    z = inverse * residual
    direction, level = z.copy(), residual @ z
    for _ in range(len(right)):
        if not level > end:
            break
        image = matrix @ direction
        step = level / (direction @ image)
        x += step * direction
        residual -= step * image
        z = inverse * residual
        before, level = level, residual @ z
        direction = z + level / before * direction
    return x


class RepeatedSolve:
    """``solve(b)`` for one symmetric positive definite operator and several right-hand sides.

    Each right-hand side is solved by ``_iterate`` (module docstring) and its max-norm residual is
    checked against ``RESIDUAL_LIMIT``. The caller's direct factorization, ``direct()`` (an object with
    ``solve``), is built once, at the first of: a right-hand side whose iteration is not accepted;
    the iterations summed over the right-hand sides exceeding ``budget`` =
    ``cap * n // ITERATIVE_ABOVE`` (checked before a solve starts); ``use_direct()``. ``cap`` is each
    iteration's cap, ``iteration_cap(n)`` when None (the elastic AMG iteration: ``amg_iteration_cap(n)``).
    From then on every right-hand side is solved by that factorization and the iteration is not used
    again; if building it raises, every later solve raises the same exception without another attempt. ``factorizations`` (0 or 1), ``iterations`` and ``iterated`` (accepted iterative solves)
    say what was done; ``last`` holds the counts of the latest iteration.

    ``preconditioner``, when given, is a builder ``build(matrix_exponent) -> (apply, levels)`` (module
    docstring): it is called at the first iterated right-hand side and its result is used for every later
    one (``setups`` counts the calls, 0 or 1). Without it each iteration is the diagonal one, as before.

    ``stop_early`` ends a first solve at ``first_solve_limit`` (module docstring) and goes to ``direct()``
    there. A caller whose ``direct`` only refuses leaves it False: its iteration may use the whole cap.

    ``rescue`` ``(build, cap)``, a builder as ``preconditioner`` and its iteration's cap, is a second preconditioner tried
    before ``direct()``: a right-hand side whose iteration did not converge within its iterations is solved once more from
    zero with it, by the same rules, and so is every later one (``rescued``). A right-hand side whose iteration converges is
    not touched by it, to the last bit, nor one refused by the correction test or stopped by the time budget. ``iterations`` counts both.

    ``pause`` (``Pause``) is asked once, in the first right-hand side's first run, before ``rescue``: answered to factor,
    that right-hand side and every later one are solved by ``direct()`` (``last["paused"]``); otherwise nothing changes.
    After ``restart()`` it is asked again, in the next first run, and a factorization kept from before is used;
    after ``restart(at_once=True)`` a kept factorization solves at once, and nothing is asked.
    """

    def __init__(self, matrix, direct, *, correction_limit, preconditioner=None, stop_early=False, cap=None, rescue=None,
                 pause=None):
        # a solve built inside deadline: one time budget for all its right-hand sides
        at = getattr(_deadline, "at", None)
        self.time_budget = None if at is None else TimeBudget(at)
        self._build, self._built = preconditioner, None
        self._rescue, self.rescued = rescue, False
        self._first = (preconditioner, cap)
        self.setups = 0
        self.matrix = matrix.tocsr()
        self.unknowns = self.matrix.shape[0]
        self.cap = cap
        self._kept_rescue = None
        self.pause = pause
        self._set_budget()
        self.correction_limit = correction_limit
        self.stop_early = stop_early
        self._direct = direct
        self._factor = self._failure = None
        self._kept = (None, None)
        self.factorizations = self.iterations = self.iterated = 0
        self.last = {}

    def _setup(self, matrix_exponent):
        """The builder's ``(apply, levels)``, built at the first call and kept (one operator, one exponent)."""
        if self._built is None:
            self._built = self._build(matrix_exponent)
            self.setups += 1
        return self._built

    @property
    def stopped(self):
        """``{elapsed_s, at_least_s, iterations}`` when the time budget stopped the iteration, else None."""
        budget = self.time_budget
        if budget is None or budget.stopped is None:
            return None
        return dict(budget.stopped, iterations=self.iterations)

    def use_direct(self):
        """Build the direct factorization now, unless it exists; every later solve uses it.

        A factorization that raises is not attempted again: the same exception is raised each time."""
        if self.rescued and self._factor is None:
            self._built = None                        # the second preconditioner's memory, before the factorization's
        if self._failure is not None:
            raise self._failure
        if self._factor is None:
            kept, failed = self._kept
            if failed is not None:
                self._failure = failed
                raise failed
            if kept is not None:
                self._factor, self.factorizations = kept, 1
                return kept
            try:
                self._factor = self._direct()
            except Exception as failure:
                self._failure = failure
                raise
            self.factorizations = 1
        return self._factor

    def restart(self, at_once=False):
        """Solve the next right-hand sides as a new instance on the same operator would, to the last bit, while
        keeping what it would build again: the preconditioner and, once built, the direct factorization (or the
        exception building it raised). The counts start again from 0; ``factorizations`` is 1 again only when
        the factorization is used.

        ``at_once`` True: where a factorization is kept, the next right-hand sides are solved by it at once, without
        iterating first (``factorizations`` 1, ``iterations`` 0); where none is, or building it raised, as above."""
        if not isinstance(at_once, bool):
            raise TypeError("at_once is True or False")
        if self._factor is not None or self._failure is not None:
            self._kept = (self._factor, self._failure)
        self._factor = self._failure = None
        self.factorizations = self.iterations = self.iterated = 0
        self.last = {}
        if self.rescued:                              # the next one starts with the first preconditioner again
            self._kept_rescue, self._built, self.rescued = self._built, None, False
            self._build, self.cap = self._first
            self._set_budget()
        if at_once and self._kept[0] is not None:
            self._factor, self.factorizations = self._kept[0], 1

    def _set_budget(self):
        cap = iteration_cap(self.unknowns) if self.cap is None else int(self.cap)
        self.budget = cap * self.unknowns // ITERATIVE_ABOVE

    def _to_rescue(self):
        """Whether the right-hand side just refused is to be solved again with ``rescue``, which is then in place."""
        if self._rescue is None or self.rescued or self.stopped is not None:
            return False
        counts = self.last
        # not converged: no correction was begun, or the last one used the cap up. A refused correction is not that
        if not (counts.get("iterations") and (not counts["corrections"] or counts["iterations"] >= counts["cap"])):
            return False
        self._build, self.cap = self._rescue
        self._built, self.rescued = self._kept_rescue, True
        self._set_budget()
        self.budget += self.iterations                # what the first preconditioner spent is not the second's
        return True

    def negligible(self, b, load):
        """Whether ``b`` need not be solved beside the ``load`` this instance has solved: iterated, not factored, and its
        norm at most ``CG_RTOL`` times the load's, the residual that iteration was asked to leave in the load's own solve.
        A factorization solves it at once, so there the answer is False."""
        if self._factor is not None or self._failure is not None or not self.iterated:
            return False
        size = float(np.linalg.norm(load))
        return bool(np.isfinite(size) and size > 0.0 and float(np.linalg.norm(b)) <= CG_RTOL * size)

    def rough(self, b, rtol):
        """One iteration to the relative residual ``rtol``, without a correction, for a judgement that needs no more; None where this
        instance does not iterate, or when it does not get there. It leaves the counts as they are."""
        if self._factor is not None or self._failure is not None or not self.iterated:
            return None
        diagonal, largest = self.matrix.diagonal(), float(np.max(np.abs(b), initial=0.0))
        if not np.isfinite(largest):
            return None
        if largest == 0.0:
            return np.zeros(len(b))
        matrix_exponent, load_exponent = exponent(float(diagonal.max())), exponent(largest)
        A = self.matrix.copy()
        A.data = np.ldexp(A.data, -matrix_exponent)
        apply = None if self._build is None else self._setup(matrix_exponent)[0]
        x, converged, _used = pcg(A, np.ldexp(diagonal, -matrix_exponent), np.ldexp(b, -load_exponent),
                                  iteration_cap(self.unknowns) if self.cap is None else int(self.cap), apply, self.time_budget, rtol=rtol)
        return np.ldexp(x, load_exponent - matrix_exponent) if converged else None

    def solve(self, b):
        if self._factor is None and self._failure is None and self.iterations <= self.budget:
            self.last = {}
            options = () if self._build is None else (self._setup,)
            if self.stop_early:
                options = (options or ("diagonal",)) + (True,)
            extra = dict(accurate_rounds=ACCURATE_ROUNDS) if self.cap is None else dict(cap=self.cap,
                                                                                    accurate_rounds=ACCURATE_ROUNDS)
            if self.time_budget is not None:
                extra["budget"] = self.time_budget
            if self.pause is not None and not self.iterations and not self.rescued:
                self.pause.fresh()                    # asked anew after restart(): no answer carried over
                extra["pause"] = self.pause
            x = _iterate(self.matrix, b, self.correction_limit, self.last, *options, **extra)
            self.iterations += self.last.get("iterations", 0)
            if self.last.get("paused"):
                return self.use_direct().solve(b)
            if x is not None and residual_measure(self.matrix, x, b, np.arange(self.unknowns)) <= RESIDUAL_LIMIT:
                self.iterated += 1
                return x
            if x is None and self._to_rescue():
                return self.solve(b)
        return self.use_direct().solve(b)
