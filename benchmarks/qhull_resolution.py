# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How close scipy's Qhull (the Delaunay meshine re-runs every round) can place points apart.

Measured with scipy alone, no meshine code: the smallest separation at which
``scipy.spatial.Delaunay`` keeps every point (none in ``tri.coplanar``), found by bisection,

- for two isolated points among 400 random points in a box of side X, and
- for graded rings around one point (12 points per ring, radius growing 1.5 times per ring
  from the innermost radius s), as a size function graded toward a strip edge produces,
  among 300 random points in [-X, X]^2, at several positions of that point.

The second is the limit meshine meets (docs/packages/meshine/overview.md, Limits): about
2e-7 of the box wherever the point lies, against about 1e-13 for an isolated pair.
Run from the repository root:

    python benchmarks/qhull_resolution.py

It prints one line per measurement; it is a measurement, not a gate, and CI never runs it.
"""
import numpy as np
from scipy.spatial import Delaunay


def _bisect(dropped, lo, hi, steps=60):
    """The smallest value in [lo, hi] (log scale) at which ``dropped`` is False."""
    for _ in range(steps):
        mid = np.sqrt(lo*hi)
        lo, hi = (mid, hi) if dropped(mid) else (lo, mid)
    return hi


def isolated_pair(side, seed=0):
    rng = np.random.default_rng(seed)
    base = rng.random((400, 2))*side
    p0 = np.array([0.3*side, 0.5*side])

    def dropped(d):
        return len(Delaunay(np.vstack([base, p0, p0 + [d, 0.0]])).coplanar) > 0
    return _bisect(dropped, 1e-16*side, 1e-4*side)


def graded_cluster(center, side=1.0, seed=1):
    rng = np.random.default_rng(seed)
    background = rng.uniform(-side, side, (300, 2))
    center = np.asarray(center, dtype=float)

    def points(s):
        rings, r = [background, center[None]], s
        while r < 0.05*side:
            theta = np.linspace(0, 2*np.pi, 12, endpoint=False) + 0.37*len(rings)
            rings.append(center + r*np.column_stack([np.cos(theta), np.sin(theta)]))
            r *= 1.5
        return np.vstack(rings)

    def dropped(s):
        return len(Delaunay(points(s)).coplanar) > 0
    return _bisect(dropped, 1e-16*side, 1e-3*side)


def main():
    for side in (1e-3, 1.0, 1e3):
        print(f"isolated pair, box side {side:g}: resolved down to {isolated_pair(side)/side:.2e} of the side")
    for center in ((0.0, 0.0), (0.1, 0.0), (0.3, 0.2), (0.9, 0.0)):
        s = graded_cluster(center)
        print(f"graded rings at {center} in [-1, 1]^2: innermost ring resolved down to {s:.2e} "
              f"({s/2:.2e} of the box side)")


if __name__ == "__main__":
    main()
