# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Auxiliary-space preconditioned GMRES for the order-1 time-harmonic Maxwell system of galerkin.maxwell3d
(solver="gmres").

Internal module, consistent units: not part of galerkin's public API. PyAMG (the optional ``galerkin[amg]`` extra) is
imported only when a caller asks for solver="gmres".

A = K - k0^2 M_eps - i k0 B_abs - i beta B_ports on the free Whitney edges (complex symmetric, indefinite). The
preconditioner is the real auxiliary-space (Hiptmair-Xu) operator of ``galerkin._curl_iterate.eddy_preconditioner``,
applied to the real and imaginary parts, built on the positive definite A_+ = K + k0^2 M_|eps| (curl-curl plus the
edge mass with |eps_r|): one symmetric Gauss-Seidel sweep on A_+, the nodal vector interpolation Pi with
smoothed-aggregation V-cycles on Pi^T A_+ Pi, and the vertex gradients G of every vertex that touches a free edge with
V-cycles on G^T A_+ G, the gradient correction subtracted: on discrete gradients the system acts as -k0^2 M while
A_+ acts as +k0^2 M, so adding it (as for the definite eddy-current block) put a cluster of the preconditioned
spectrum at -1; with the system's sign it lies at +1 (iterations 157 / 269 / 930 at m = 6 / 12 / 24 before, see
docs/packages/galerkin/maxwell3d.md). Each auxiliary problem takes AUXILIARY_CYCLES V-cycles (the stationary
iteration of ``galerkin._curl_iterate.cycled``): with one, the iterations grew 1.77 times from m = 12 to 24; with
three, about 1.3 times. The iteration is the right-preconditioned restarted GMRES of
``galerkin._complex_gmres`` (restart RESTART, at most MAX_ITERATIONS iterations, zero start); a solve is accepted on
the recomputed relative residual.
"""
import numpy as np

from . import _complex_gmres

RESTART = 300
MAX_ITERATIONS = 3000
#: V-cycles on each auxiliary problem (nodal vector space and vertex gradients); the eddy-current solves keep one
AUXILIARY_CYCLES = 3

#: test hooks for the registered checks: drop the gradient correction (Gc = None); its sign (+1 is the form before the
#: fix); the V-cycles per auxiliary problem (1 is the form before 2026-12-20's second fix)
INJECT = {"gradient": True, "gradient_sign": -1.0, "cycles": AUXILIARY_CYCLES}
#: the last solve's iteration count, relative residual and AMG level counts (read by tests)
LAST = {}


class IterativeFactor:
    """Stands where the LU of the free block stands in galerkin.maxwell3d: ``solve(b)`` by preconditioned GMRES;
    refuses (ValueError) a solve whose recomputed relative residual is above ``tolerance``."""

    def __init__(self, system, positive, free, space, tolerance):
        from . import _amg
        from . import _curl_iterate
        _amg.require('solver="gmres"')
        self.matrix = system.tocsr()[free][:, free]
        positive = positive.tocsr()[free][:, free]
        Pi = _curl_iterate.nodal_interpolation(space, free)
        gradients = None
        if INJECT["gradient"]:
            vertices = np.unique(space.edges[free])
            gradients = _curl_iterate.vertex_gradients(space, free, vertices)
        self.apply, self.levels = _curl_iterate.eddy_preconditioner(positive, Pi, gradients,
                                                                    gradient_sign=INJECT["gradient_sign"],
                                                                    cycles=INJECT["cycles"])
        self.tolerance = tolerance

    def solve(self, b):
        b = np.asarray(b, dtype=complex)
        norm_b = float(np.linalg.norm(b))
        if norm_b == 0.0:
            LAST.clear()
            LAST.update(iterations=0, residual=0.0, levels=self.levels)
            return np.zeros_like(b)
        x, count = _complex_gmres.gmres(lambda v: self.matrix @ v, self.apply, b, self.tolerance, RESTART,
                                        MAX_ITERATIONS)
        residual = float(np.linalg.norm(b - self.matrix @ x))/norm_b
        LAST.clear()
        LAST.update(iterations=count, residual=residual, levels=self.levels)
        if not np.all(np.isfinite(x)) or residual > self.tolerance:
            raise ValueError(f"GMRES stopped after {count} iterations at a relative residual of {residual:.3e}, above "
                             f"relative_tolerance ({self.tolerance:.1e}); the frequency may be near a resonance of "
                             "the structure: use solver=\"direct\"")
        return x
