# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The converged values of the CAD stage 6b corpus's bending cases (cad_structure_cases.json), from the
independent quadratic solver of cad_structure_reference.py on structured meshes.

P1 tetrahedra are stiff in bending, so the cantilever (EL3, EL4) and the bimaterial strip (TE4) are held to
the value their quadratic (P2) solutions converge to, extrapolated from a sequence of structured meshes
with the order the last three levels show; the beam theories they are compared with (Timoshenko's
cantilever with a shear correction, Timoshenko's bimetal strip) leave out three-dimensional effects at the
clamp and across the width, which these values keep.

Run ``python tests/simcase/cad_structure_values.py`` from the repository root to recompute them (several
minutes); the corpus test recomputes the coarse levels only."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import cad_structure_reference as R  # noqa: E402

# Cantilever: 100 x 10 x 10 mm (x, y, z), clamped at x = 0 (fixed), 100 N in -y spread over x = 100 mm.
CANTILEVER = {"E": 2e11, "nu": 0.3, "L": 0.1, "h": 0.01, "b": 0.01, "F": 100.0, "levels": [2, 4, 6, 8]}
# Bimetal: 60 x 10 mm, two 2 mm layers bonded at z = 2 mm, alpha 1e-5 below and 2e-5 above, heated
# uniformly by 100 K, clamped at x = 0 (fixed).
BIMETAL = {"E": 2e11, "nu": 0.3, "L": 0.06, "w": 0.01, "t": 0.002, "alpha": [1e-5, 2e-5], "dT": 100.0,
           "levels": [1, 2, 3, 4, 5]}


def cantilever(n, p=CANTILEVER):
    """The area-weighted mean y displacement of the loaded end (m) on the P2 box of 10n x n x n cells."""
    nodes, tets = R.box((p["L"], p["h"], p["b"]), (10 * n, n, n))
    tris = R.boundary_triangles(tets)
    end = R.faces_on(nodes, tris, 0, p["L"])
    r = R.solve(nodes, tets, p["E"], p["nu"], {}, [(end, np.array([0.0, -p["F"] / (p["h"] * p["b"]), 0.0]))],
                order=2, face_supports=[(R.faces_on(nodes, tris, 0, 0.0), {0: 0.0, 1: 0.0, 2: 0.0})])
    return float(R.face_mean(r, end, order=2)[1])


def bimetal(n, p=BIMETAL):
    """The area-weighted mean z displacement of the free end (m) on the P2 box of 15n x 2n x 2n cells."""
    nodes, tets = R.box((p["L"], p["w"], 2 * p["t"]), (15 * n, 2 * n, 2 * n))
    tris = R.boundary_triangles(tets)
    below = nodes[tets][:, :, 2].mean(axis=1) < p["t"]
    alpha = np.where(below, p["alpha"][0], p["alpha"][1])
    end = R.faces_on(nodes, tris, 0, p["L"])
    r = R.solve(nodes, tets, p["E"], p["nu"], {}, [], expansion=alpha, delta_t=p["dT"], order=2,
                face_supports=[(R.faces_on(nodes, tris, 0, 0.0), {0: 0.0, 1: 0.0, 2: 0.0})])
    return float(R.face_mean(r, end, order=2)[2])


def extrapolate(levels, values):
    """Richardson's limit of values at the cell counts levels (h ~ 1 / n), with the order p that the last
    three levels give: (u2 - u1) / (u3 - u2) = (n1^-p - n2^-p) / (n2^-p - n3^-p), solved by bisection on
    0.5 <= p <= 4. Returns (limit, p)."""
    (n1, n2, n3), (u1, u2, u3) = levels[-3:], values[-3:]
    ratio = (u2 - u1) / (u3 - u2)

    def f(p):
        return (n1 ** -p - n2 ** -p) / (n2 ** -p - n3 ** -p) - ratio

    lo, hi = 0.5, 4.0
    assert f(lo) * f(hi) < 0, (ratio, f(lo), f(hi))
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    p = 0.5 * (lo + hi)
    c = (u3 - u2) / (n3 ** -p - n2 ** -p)
    return u3 - c * n3 ** -p, p


def timoshenko_cantilever(p=CANTILEVER):
    """Euler-Bernoulli's F L^3 / (3 E I) plus the shear term F L / (kappa G A), kappa = 5/6 (m)."""
    inertia = p["b"] * p["h"] ** 3 / 12
    shear = p["E"] / (2 * (1 + p["nu"]))
    return p["F"] * p["L"] ** 3 / (3 * p["E"] * inertia) + p["F"] * p["L"] / (5 / 6 * shear * p["b"] * p["h"])


def timoshenko_bimetal(p=BIMETAL):
    """Timoshenko's bimetal strip, equal layers and moduli: curvature 3 (a2 - a1) dT / (2 h), h the total
    thickness; the free end of a strip clamped flat at x = 0 rises kappa L^2 / 2 (m, towards the layer of
    smaller expansion: negative z here)."""
    kappa = 3 * (p["alpha"][1] - p["alpha"][0]) * p["dT"] / (2 * 2 * p["t"])
    return -kappa * p["L"] ** 2 / 2


if __name__ == "__main__":
    for name, fn, p in (("cantilever", cantilever, CANTILEVER), ("bimetal", bimetal, BIMETAL)):
        values = []
        for n in p["levels"]:
            values.append(fn(n))
            print(name, n, repr(values[-1]), flush=True)
        limit, order = extrapolate(p["levels"], values)
        theory = timoshenko_cantilever() if name == "cantilever" else timoshenko_bimetal()
        print(name, "limit", repr(limit), "order", round(order, 3), "theory", repr(theory),
              "limit / theory", limit / theory, flush=True)
