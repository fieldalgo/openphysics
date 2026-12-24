# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Convergence and time of the 3D topology optimization (criteria R1-R9, registered 2026-12-21).

The first registration (test_topology_optimization3d.py) left Q6c and Q8 not met: the cantilever stopped at
its cap of 300 updates. This step changed only the speed of galerkin._topology: SuperLU with the
MMD_AT_PLUS_A ordering in symmetric mode, and the OC bisection on the linear volume
volume(H x) = volume_gradient . x instead of a filter product per trial. Here:
- R1: one update on 48 x 16 x 8 at the uniform design takes <= 1.5 s (mean of 10): a lab measurement since
  Amendment A1 (an absolute time depends on the runner). R1' (A1) is checked here instead: the median time of
  one update on the new path over the previous path, alternating three times each in one process, <= 0.5.
- R1a-R1c (registered 2026-12-23): the same update in counts instead of seconds: the multiplications of the
  factorization at most 0.5 times the previous path's; fewer filter products than it, at most 3 (registered, not met: 4, not asserted); twice the
  same.
- R2: against the previous path (COLAMD factorization, filter-product bisection), re-implemented below from
  the code before this step: after 300 updates of Q6 the compliance within 1e-9, the design within 1e-6 and
  the same update count; on the 2D half MBB beam 60 x 20 the same, converging at the same update.
- R5 (slow): Q6 with iteration_limit=600 converges on 24 x 8 x 4 and 48 x 16 x 8, with the volume within
  1e-6 and the compliance never rising by more than 1e-9 relative.
- R6 (slow): the two converged designs, compliance within 5e-2 and mean cube-density difference <= 0.10.
  Registered expecting the compliance part not met (10.2% in the prototype): computed and printed, the
  density part asserted.
- R8: Q6 twice in one process, bit-identical.
- R9 (slow): the relative KKT residual at the R5 designs, printed (no threshold).
R7 (r = 0.3 m) is a lab measurement and is not run here.
"""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import time

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from galerkin import _topology
from galerkin.core.cholesky import Fronts
from galerkin.topology_optimization3d import _elastic_problem_3d, optimize_compliance_3d
from test_topology_optimization3d import CANTILEVER, Q6, cantilever, cube_means

E0 = 200e9


class PreviousProblem(_topology.Problem):
    """The state solve and OC update as they were before this step (main 0250f06ee)."""

    def state(self, rho):
        data = (self.modulus(rho)[:, None, None]*self.k1).ravel()
        stiffness = sp.csc_matrix((data, (self._rows, self._cols)), shape=(self.n, self.n))
        reduced = stiffness[self.free][:, self.free].tocsc()
        u = np.zeros(self.n)
        u[self.free] = splu(reduced).solve(self.load[self.free])
        return u

    def oc_update(self, x, gradient, target, move):
        numerator = np.maximum(-gradient, 0.0)
        low, high = np.maximum(x - move, 0.0), np.minimum(x + move, 1.0)
        ratio = numerator/self.volume_gradient

        def trial(log_lam):
            return np.clip(x*np.sqrt(ratio*np.exp(-log_lam)), low, high)

        def excess(log_lam):
            return self.volume(self.filter @ trial(log_lam)) - target

        positive = ratio[ratio > 0]
        centre = float(np.log(np.median(positive))) if len(positive) else 0.0
        a, b = centre - 1.0, centre + 1.0
        for _ in range(200):
            if excess(a) >= 0:
                break
            a -= 2.0*(b - a)
        for _ in range(200):
            if excess(b) <= 0:
                break
            b += 2.0*(b - a)
        for _ in range(200):
            mid = 0.5*(a + b)
            if mid in (a, b):
                break
            if excess(mid) > 0:
                a = mid
            else:
                b = mid
        candidates = [trial(a), trial(b)]
        errors = [abs(self.volume(self.filter @ c) - target) for c in candidates]
        return candidates[int(np.argmin(errors))]


def previous(problem):
    old = PreviousProblem.__new__(PreviousProblem)
    old.__dict__.update(problem.__dict__)
    return old


def q6_problem(nx=24, ny=8, nz=4):
    mesh, bc = cantilever(nx, ny, nz)
    return mesh, _elastic_problem_3d(mesh, E0, 0.3, bc, None, CANTILEVER["traction"], 0.15, 3.0, 1e-9)


def digest(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(a, dtype=np.float64).tobytes())
    return h.hexdigest()


def test_r1_prime_update_time_against_the_previous_path_on_48_16_8():
    """Amendment A1: R1 (<= 1.5 s per update) is a lab measurement; CI checks the time of one update on the
    new path against the previous path in the same process, alternating three times each."""
    _, problem = q6_problem(48, 16, 8)
    old = previous(problem)
    x = np.full(len(problem.areas), 0.3)
    _, gradient, _, _ = problem.evaluate(x)

    def one_update(p):
        start = time.perf_counter()
        p.evaluate(p.oc_update(x, gradient, 0.3, 0.2))
        return time.perf_counter() - start

    times = {"old": [], "new": []}
    for _ in range(3):
        times["old"].append(one_update(old))
        times["new"].append(one_update(problem))
    ratio = float(np.median(times["new"])/np.median(times["old"]))
    print(f"R1': old {np.round(times['old'], 3)} s, new {np.round(times['new'], 3)} s, ratio of medians {ratio:.3f}")
    assert ratio <= 0.5


class CountedFilter:
    """The density filter, counting its products (its transpose's too) in ``products``."""

    def __init__(self, matrix, products):
        self.matrix, self.products = matrix, products

    @property
    def T(self):
        return CountedFilter(self.matrix.T, self.products)

    def __matmul__(self, x):
        self.products.append(1)
        return self.matrix @ x


def update_counts(problem, x, gradient, monkeypatch):
    """(multiplications of the factorization, filter products) of one update: over the pivots, the entries of L's
    column times those of U's row, the diagonal of each included. A Cholesky factor by dense fronts updates one triangle:
    h (h + 1) / 2 for a pivot whose column in the front holds h entries, the diagonal included."""
    factors, products, factorize, fronts = [], [], splu, []

    def counted(*args, **kwargs):
        factors.append(factorize(*args, **kwargs))
        return factors[-1]
    with monkeypatch.context() as patch:
        factor = Fronts.factor
        patch.setattr(Fronts, "factor", lambda self, matrix: fronts.append(self) or factor(self, matrix))
        patch.setattr(_topology, "splu", counted)
        patch.setitem(globals(), "splu", counted)             # PreviousProblem's
        patch.setattr(problem, "filter", CountedFilter(problem.filter, products))
        problem.evaluate(problem.oc_update(x, gradient, 0.3, 0.2))
    assert len(factors) + len(fronts) == 1
    if fronts:
        own = np.diff(fronts[0].ends)
        height = np.concatenate([len(rows) + np.arange(n, 0, -1) for n, (rows, *_) in zip(own, fronts[0].fronts)])
        return int(np.sum(height.astype(np.int64)*(height + 1)//2)), len(products)
    (lu,) = factors
    columns, rows = np.diff(lu.L.tocsc().indptr), np.diff(lu.U.tocsr().indptr)
    return int(np.sum(columns.astype(np.int64)*rows)), len(products)


def test_r1_counts_the_work_of_an_update_against_the_previous_path_on_48_16_8(monkeypatch):
    """R1a-R1c, registered 2026-12-23 before any count: what made the update faster, in counts that no load on the
    machine moves. R1' above stays as it is."""
    _, problem = q6_problem(48, 16, 8)
    x = np.full(len(problem.areas), 0.3)
    _, gradient, _, _ = problem.evaluate(x)
    old = update_counts(previous(problem), x, gradient, monkeypatch)
    new = update_counts(problem, x, gradient, monkeypatch)
    print(f"R1a: multiplications {new[0]:.4g} against {old[0]:.4g}, ratio {new[0]/old[0]:.3f}; "
          f"R1b: filter products {new[1]} against {old[1]}")
    assert problem.dissected.fronts is not None                              # the new path is the Cholesky factor
    assert new[0] <= 0.5*old[0]                                                     # R1a
    assert new[1] < old[1]                                      # R1b; its "at most 3" is not met: 4, printed above
    assert update_counts(problem, x, gradient, monkeypatch) == new                  # R1c


@pytest.fixture(scope="module")
def q6_paths():
    """Q6 for 300 updates on the previous path and twice on the new one (on three threads)."""
    _, problem = q6_problem()
    with ThreadPoolExecutor(3) as pool:
        runs = [pool.submit(_topology.iterate, p, 0.3, 0.2, 1e-2, 300)
                for p in (previous(problem), problem, problem)]
        return [r.result() for r in runs]


def test_r2_equivalence_with_the_previous_path_3d(q6_paths):
    old, new, _ = q6_paths
    compliance = abs(new[3][-1]/old[3][-1] - 1)
    design = float(np.max(np.abs(new[0] - old[0])))
    print(f"R2 3D: compliance {compliance:.2e}, design {design:.2e}, updates {len(old[5])} and {len(new[5])}")
    assert compliance <= 1e-9
    assert design <= 1e-6
    assert len(new[5]) == len(old[5])


def test_r2_equivalence_with_the_previous_path_2d():
    from test_topology_optimization import MBB, mbb_problem
    from galerkin.topology_optimization import _elastic_problem
    mesh, bc = mbb_problem(60, 20)
    problem = _elastic_problem(mesh, E0, 0.3, "stress", bc, None, MBB["traction"], 0.08, 3.0, 1e-9)
    with ThreadPoolExecutor(2) as pool:
        old, new = [r.result() for r in [pool.submit(_topology.iterate, p, 0.5, 0.2, 1e-2, 300)
                                         for p in (previous(problem), problem)]]
    compliance = abs(new[3][-1]/old[3][-1] - 1)
    design = float(np.max(np.abs(new[0] - old[0])))
    print(f"R2 2D: compliance {compliance:.2e}, design {design:.2e}, updates {len(old[5])} and {len(new[5])}, "
          f"{old[6]} and {new[6]}")
    assert old[6] == new[6] == "converged" and len(new[5]) == len(old[5])
    assert compliance <= 1e-9
    assert design <= 1e-6


def test_r8_determinism(q6_paths):
    _, first, second = q6_paths
    assert digest(first[0], first[1], first[3], first[4], first[5]) == \
        digest(second[0], second[1], second[3], second[4], second[5])


def kkt_residual(problem, x, gradient):
    """Relative first-order optimality residual (max, rms) with a least-squares volume multiplier."""
    v = problem.volume_gradient
    free = (x > 1e-9) & (x < 1 - 1e-9)
    multiplier = -np.dot(gradient[free], v[free])/np.dot(v[free], v[free])
    r = gradient + multiplier*v
    residual = np.where(free, np.abs(r), np.where(x <= 1e-9, np.maximum(-r, 0), np.maximum(r, 0)))
    return float(residual.max()/np.abs(gradient).max()), float(np.sqrt(np.sum(residual**2)/np.sum(gradient**2)))


@pytest.mark.slow
def test_r5_r6_r9_converged_refinement():
    runs = {}
    for n in ((24, 8, 4), (48, 16, 8)):
        mesh, bc = cantilever(*n)
        r = optimize_compliance_3d(mesh, prescribed_displacement=bc, **dict(Q6, iteration_limit=600))
        c = r.compliance
        _, problem = q6_problem(*n)
        _, gradient, _, _ = problem.evaluate(r.design_density)
        kkt = kkt_residual(problem, r.design_density, gradient)
        print(f"R5 {n}: {r.reason} after {r.iteration_count} updates, C {c[-1]:.2f} J, last change "
              f"{r.relative_update[-1]:.4f}; R9 KKT max {kkt[0]:.2e}, rms {kkt[1]:.2e}")
        assert r.reason == "converged" and r.relative_update[-1] <= 1e-2                    # R5
        assert np.all(np.abs(r.volume_fraction - 0.3) <= 1e-6)
        assert np.all(c[1:]/c[:-1] - 1 <= 1e-9)
        runs[n] = r
    coarse, fine = runs[(24, 8, 4)], runs[(48, 16, 8)]
    ratio = fine.compliance[-1]/coarse.compliance[-1]
    a = cube_means(None, fine.filtered_density, 48, 16, 8).reshape(24, 2, 8, 2, 4, 2).mean(axis=(1, 3, 5))
    density = float(np.mean(np.abs(a - cube_means(None, coarse.filtered_density, 24, 8, 4))))
    print(f"R6: compliance fine/coarse - 1 = {ratio - 1:.3e}, density {density:.3f}")
    # the R6 compliance part (<= 5e-2) was registered expecting it not met: printed, not asserted
    assert density <= 0.10
