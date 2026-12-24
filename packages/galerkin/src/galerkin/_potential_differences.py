# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Potential problems ``-div(c grad V) = f`` whose coefficient c spans many decades: products of the stiffness and a
potential from potential differences, and a solve that keeps the potential as a sum of two arrays.

Package-private. Used by galerkin.electrostatics, electrostatics3d, electrostatics3d_open, electric and magnetostatics.
``K V`` as a product subtracts numbers of the size ``c |V|`` and loses as many digits as the ratio of the coefficients has.
"""
import sys
from itertools import combinations

import numpy as np

from .core import solve as core_solve
from .core.backend import Backend, backend_of, is_live, lift, namespace, scatter_add, to_numpy
from .core.sparse import CooMatrix


def edge_differences(K, potential):
    """``potential[j] - potential[i]`` for every stored entry (i, j) of the CSR matrix ``K``."""
    return potential[K.indices] - np.repeat(potential, np.diff(K.indptr))


def flux(K, differences):
    """``K V`` from ``edge_differences(K, V)``: ``sum_j K_ij (V_j - V_i)``, as every row of ``K`` sums to zero.

    ``K @ V`` subtracts two numbers of the size ``eps |V|`` where the permittivity is large, and keeps their
    rounding, ``eps`` times larger than that of the flux itself.
    """
    products = type(K)((K.data * differences, K.indices, K.indptr), shape=K.shape)
    return products @ np.ones(K.shape[1])


def exact_differences(parts, at, reference):
    """``sum(parts)`` at the nodes ``at`` less that at ``reference``.

    In a good conductor the parts cancel to far below their own rounding, and what the subtraction of two numbers of one part
    rounds off is then as large as the difference looked for. That is known exactly (Knuth's two-sum), and so is what each
    sum rounds off: the parts are summed as if in three times the precision."""
    if len(parts) == 1:
        return parts[0][at] - parts[0][reference]
    total = rest = tail = 0.0
    for part in parts:
        for term in _two_sum(part[at], -part[reference]):
            total, left = _two_sum(total, term)
            rest, left = _two_sum(rest, left)
            tail = tail + left
    return total + (rest + tail)


def _two_sum(a, b):
    """``a + b`` and what it rounds off."""
    total = a + b
    taken = total - a
    return total, (a - (total - taken)) + (b - taken)


class Stiffness:
    """``K = inner + outer``: the triangles' matrix, whose rows sum to zero, and a term whose rows do not, or None.

    Both are CooMatrix, live or not; ``numbers`` is K as a NumPy CSR array, ``what`` its name in a refusal. The products
    take a potential as a sum of arrays (``parts``) and form ``inner``'s share from potential differences."""

    def __init__(self, inner, outer=None, what="electrostatic"):
        self.what = what
        self.inner, self.outer = inner, outer
        self.total = inner if outer is None else inner + outer
        self.inner_numbers, self.outer_numbers = self._numbers(inner), None if outer is None else self._numbers(outer)
        self.numbers = self.inner_numbers if outer is None else self._numbers(self.total)

    def _numbers(self, matrix):
        numbers = CooMatrix(matrix.rows, matrix.cols, to_numpy(matrix.values), matrix.shape).to_scipy_array()
        if not np.all(np.isfinite(numbers.data)):
            raise ValueError(f"assembled {self.what} stiffness exceeds floating-point range")
        return numbers

    def product(self, parts):
        """``K sum(parts)`` of NumPy parts."""
        out = flux(self.inner_numbers, sum(edge_differences(self.inner_numbers, part) for part in parts))
        return out if self.outer is None else out + self.outer_numbers @ sum(parts)

    def magnitude(self, parts):
        """The sums of the magnitudes ``product`` adds, row by row."""
        differences = sum(edge_differences(self.inner_numbers, part) for part in parts)
        out = flux(abs(self.inner_numbers), abs(differences))
        return out if self.outer is None else out + abs(self.outer_numbers) @ abs(sum(parts))

    def balance(self, parts):
        """``(product(parts), magnitude(parts))`` from one set of differences."""
        differences = sum(edge_differences(self.inner_numbers, part) for part in parts)
        products = flux(self.inner_numbers, differences), flux(abs(self.inner_numbers), abs(differences))
        if self.outer is None:
            return products
        return products[0] + self.outer_numbers @ sum(parts), products[1] + abs(self.outer_numbers) @ abs(sum(parts))

    def live_product(self, xp, parts):
        """``product`` in the library ``xp``, with its derivative."""
        rows, cols = self.inner.rows, self.inner.cols
        parts = [lift(xp, part) for part in parts]
        differences = sum(part[cols] - part[rows] for part in parts)
        out = scatter_add(xp, self.inner.shape[0], rows, lift(xp, self.inner.values)*differences)
        return out if self.outer is None else out + self.outer.matvec(sum(parts))


def solve_in_numbers(stiffness, load, held, cache):
    """``(solution, correction)``, NumPy arrays whose sum solves ``K V = load`` with ``V = held`` ({node tuple: value}).

    One factor, kept in ``cache``: the solve, and one correction from the residual of the potential differences. The sum
    is kept in two arrays: next to a large coefficient its differences are smaller than the rounding of one."""
    solution = core_solve.scipy_solve_dirichlet(stiffness.numbers, load, held, factor=True, cache=cache)
    correction = core_solve.scipy_solve_dirichlet(stiffness.numbers, load - stiffness.product([solution]),
                                                  dict.fromkeys(held, 0.0), factor=True, cache=cache)
    return solution, correction


#: solve_refined corrects a solution whose largest net flux of a free node is above START of the fluxes it adds up, or
#: whose coefficients span more than CONTRAST: a thin layer of the smallest one then carries fluxes that the largest
#: residual does not show. A corrected solution is at SETTLED or not solved
START, SETTLED, CONTRAST = 1e-10, 1e-14, 1e8


def element_balance(cells, local, size, parts):
    """``Stiffness.balance`` from the matrices ``local`` (T, m, m) of the elements ``cells`` (T, m).

    An assembled entry has rounded what a small coefficient adds to it next to a large one, and the differences of two
    close numbers of one part are rounded too. Here neither is: the rounding of each difference is kept (Knuth's
    two-sum)."""
    product, magnitude = np.zeros(size), np.zeros(size)
    for i, j in combinations(range(cells.shape[1]), 2):
        difference = rest = 0.0
        for part in parts:
            a, b = part[cells[:, j]], part[cells[:, i]]
            change = a - b
            taken = a - change
            rest = rest + ((a - (change + taken)) + (taken - b))
            difference = difference + change
        flow = local[:, i, j]*(difference + rest)
        product += np.bincount(cells[:, i], flow, size) - np.bincount(cells[:, j], flow, size)
        flow = np.abs(flow)
        magnitude += np.bincount(cells[:, i], flow, size) + np.bincount(cells[:, j], flow, size)
    return product, magnitude


def solve_refined(stiffness, load, nodes, values, contrast, elements):
    """``parts``, arrays whose sum solves ``K V = load`` with ``V[nodes] = values``, corrected where it needs it, or None
    when the corrections do not settle. ``contrast`` is the ratio of the largest coefficient to the smallest, and
    ``elements()`` gives the ``(cells, local)`` of ``element_balance``.

    The residual is taken from potential differences: the largest on the free nodes over the largest sum of the
    magnitudes it adds up. At most START, with a contrast of at most CONTRAST, ``parts`` is the plain solve's array
    alone, bit for bit. Otherwise it is ``(solution, correction)`` as in ``solve_in_numbers``, with the residual element
    by element and as many corrections as the factor needs: each is added so that ``correction`` stays the rounding of
    ``solution``, and the next residual sees all of both. They end once a correction started from SETTLED, when two in a
    row did not halve the residual, or after 40."""
    free = np.ones(len(load), dtype=bool)
    free[nodes] = False
    held, cache = tuple(np.asarray(nodes).tolist()), {}

    def solve(rates, at_nodes):
        return core_solve.scipy_solve_dirichlet(stiffness.numbers, rates, {held: at_nodes}, factor=True, cache=cache)

    def imbalance(product, magnitude):
        left, scale = load - product, max(np.max(magnitude + np.abs(load)), np.finfo(float).tiny)
        return left, float(np.max(np.abs(left[free]), initial=0.0)/scale)

    solution = solve(load, values)
    if imbalance(*stiffness.balance([solution]))[1] <= START and contrast <= CONTRAST:
        return (solution,)
    cells, local = elements()
    correction, best, stalled = np.zeros_like(solution), np.inf, 0
    left, relative = imbalance(*element_balance(cells, local, len(load), [solution]))
    for _ in range(40):
        started, stalled = relative, 0 if relative <= 0.5*best else stalled + 1
        if not np.isfinite(relative) or stalled == 2:
            break
        best = min(best, relative)
        change = correction + solve(left, 0.0)
        total = solution + change                    # Knuth's two-sum: total + correction is solution + change exactly
        moved = total - solution
        solution, correction = total, (solution - (total - moved)) + (change - moved)
        left, relative = imbalance(*element_balance(cells, local, len(load), [solution, correction]))
        if started <= SETTLED:
            break
    return (solution, correction) if relative <= SETTLED else None


def solve_in_parts(stiffness, xp, load, held, cache):
    """``(parts, residual, numbers, prescribed)`` of ``K V = load``, ``V = held`` ({node tuple: value}), live or not.

    ``numbers`` are ``solve_in_numbers``'s arrays and ``parts`` the same in ``xp``; ``residual = K V - load``;
    ``prescribed`` is ``held`` in numbers. A live solve factors once here, as a NumPy one does, and once more in a
    backward pass (``_live_solve``)."""
    prescribed = {key: to_numpy(value) for key, value in held.items()}
    numbers = solve_in_numbers(stiffness, to_numpy(load), prescribed, cache)
    if backend_of(xp) is Backend.NUMPY:
        return numbers, stiffness.product(numbers) - load, numbers, prescribed
    n = stiffness.numbers.shape[0]
    nodes = np.array([node for (node,) in held], dtype=int)
    change = scatter_add(xp, n, nodes, xp.stack([lift(xp, held[(node,)], xp.float64) - prescribed[(node,)].item()
                                                 for node in nodes.tolist()]))
    zero, residual = _live_solve(stiffness, nodes, stiffness.live_product(xp, numbers) - load, change)
    return (lift(xp, numbers[0]), lift(xp, numbers[1]) + zero), residual, numbers, prescribed


# -- the derivative of a live solve ------------------------------------------------
#
# With the solution's numbers V as constants, s = K V - load and the change h of the held values, the solve moves by x:
# x = h on the held nodes and K x = -s on the free ones, and the residual moves by s + K x on the held rows and stays
# zero on the free ones. Both are zero-valued here and carry that derivative. The adjoint for cotangents (g, w) of
# (x, residual) is again a potential problem: K e = g on the free rows with e = -w on the held nodes. Then the
# cotangent of s is -e, and that of h is g - K e on the held nodes. e comes from solve_in_numbers and K V in s from
# potential differences, so a derivative keeps its digits as the solve does. K is real and symmetric.

def _adjoint(stiffness, nodes, g, w):
    g, w = np.asarray(g, dtype=float), np.asarray(w, dtype=float)
    parts = solve_in_numbers(stiffness, g, {(int(node),): -w[node] for node in nodes}, {})
    held = np.zeros_like(g)
    held[nodes] = (g - stiffness.product(parts))[nodes]
    return -(parts[0] + parts[1]), held


def _rebuilt(n, rows, cols, values, outer_rows, outer_cols, outer_values):
    """The Stiffness of ``_constants``'s arrays, in a backward pass."""
    inner = CooMatrix(np.asarray(rows), np.asarray(cols), np.asarray(values), (n, n))
    outer = CooMatrix(np.asarray(outer_rows), np.asarray(outer_cols), np.asarray(outer_values), (n, n))
    return Stiffness(inner, outer if len(outer.rows) else None)


def _constants(stiffness):
    empty = np.zeros(0, dtype=np.int32)
    outer = ((empty, empty, np.zeros(0)) if stiffness.outer is None else
             (stiffness.outer.rows, stiffness.outer.cols, to_numpy(stiffness.outer.values)))
    return stiffness.inner.rows, stiffness.inner.cols, to_numpy(stiffness.inner.values), *outer


def _live_solve(stiffness, nodes, s, h):
    """``(x, residual)``: zeros and ``s``, with the derivative above."""
    if "jax" in type(s).__module__:
        return _jax_live_solve()(tuple(map(sys.modules["jax"].numpy.asarray, _constants(stiffness))),
                                 sys.modules["jax"].numpy.asarray(nodes), s, h)
    return _torch_live_solve().apply(_constants(stiffness), nodes, s, h)


_SECOND = ("galerkin: second derivatives of an electrostatic or conduction solve are not supported (in PyTorch, "
           "create_graph=True); its adjoint solve gives first derivatives only")
_LIVE = {}                  # one function per library for the session: JAX caches what it traces by function identity


def _jax_live_solve():
    if "jax" not in _LIVE:
        jax = sys.modules["jax"]

        def host(constants, nodes, g, w, *live):
            return _adjoint(_rebuilt(len(g), *constants), np.asarray(nodes), g, w)

        @jax.custom_jvp
        def first_only(live):
            return live

        @first_only.defjvp
        def refuse(primals, tangents):
            raise ValueError(_SECOND)

        @jax.custom_vjp
        def solve(constants, nodes, s, h):
            return jax.numpy.zeros_like(h), s

        def backward(kept, cotangents):
            constants, nodes, live = kept
            shape = jax.ShapeDtypeStruct(cotangents[0].shape, cotangents[0].dtype)
            # The stiffness and the solution enter as numbers, so JAX would take the derivative of this pass as zero.
            # s and h depend on every live input of the solve: a second derivative reaches first_only through them.
            live, cotangents = first_only((live, cotangents))
            return None, None, *jax.pure_callback(host, (shape, shape), constants, nodes, *cotangents, *live,
                                                  vmap_method="sequential")
        solve.defvjp(lambda constants, nodes, s, h: (solve(constants, nodes, s, h), (constants, nodes, (s, h))),
                     backward)
        _LIVE["jax"] = solve
    return _LIVE["jax"]


def _torch_live_solve():
    if "torch" not in _LIVE:
        torch = sys.modules["torch"]

        class LiveSolve(torch.autograd.Function):
            @staticmethod
            def forward(ctx, constants, nodes, s, h):
                ctx.constants, ctx.nodes = constants, nodes
                return torch.zeros_like(h), s.clone()

            @staticmethod
            def backward(ctx, g, w):
                if torch.is_grad_enabled():
                    raise RuntimeError(_SECOND)
                g, w = (v.detach() for v in (g, w))
                out = _adjoint(_rebuilt(len(g), *ctx.constants), ctx.nodes, g.cpu().numpy(), w.cpu().numpy())
                return None, None, *(torch.as_tensor(v, device=g.device, dtype=g.dtype) for v in out)
        _LIVE["torch"] = LiveSolve
    return _LIVE["torch"]


def local_gradient(basis, cells, parts):
    """The gradient of ``sum(parts)`` from its differences in each triangle; ``basis``: (T, ..., m, 2), per point."""
    local = sum(part[cells] - part[cells[:, :1]] for part in parts)
    if is_live(local):
        xp = namespace(local)
        return xp.einsum("t...id,ti->t...d", xp.asarray(basis), local)
    return np.einsum("t...id,ti->t...d", basis, local)


def linear_basis_gradients(mesh):
    """(T, 3, 2) gradients of the P1 basis."""
    x, y = np.moveaxis(mesh.nodes[np.asarray(mesh.triangles)], 2, 0)
    twice = 2.0*mesh.areas()[:, None]
    return np.stack([np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], axis=1)/twice,
                     np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], axis=1)/twice], axis=2)
