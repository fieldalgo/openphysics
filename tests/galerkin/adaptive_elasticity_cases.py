# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Problems, meshers, true energy errors and runs for galerkin.adaptive_elasticity.

The exact fields are adaptive_elasticity_exact.py's closed forms. The true error is integrated from them and the
result's constant stress, independently of galerkin's estimator. ``python adaptive_elasticity_cases.py CASE
[adaptive|uniform] NODES [plane]`` prints one JSON line per solve.
"""
import json
import sys
import time

import numpy as np

import adaptive_elasticity_exact as exact
from adaptive2d_cases import duffy_rule, fit_slope, _corner_pieces  # noqa: F401  (fit_slope: used by the tests)

E, NU = 1.0, 0.3


# -- meshers -----------------------------------------------------------------------------------------

def _arc(radius, size, size_fn):
    """Points of the quarter circle from angle 0 to pi/2, stepped by the local target size."""
    def step(angle):
        h = size
        if size_fn is not None:
            h = min(h, float(size_fn(np.array([radius*np.cos(angle)]), np.array([radius*np.sin(angle)]))[0]))
        return h/radius
    angles = [0.0]
    while angles[-1] < np.pi/2:
        angles.append(angles[-1] + step(angles[-1]))
    angles = np.array(angles)*(np.pi/2/angles[-1])
    points = [(radius*np.cos(a), radius*np.sin(a)) for a in angles]
    points[0], points[-1] = (radius, 0.0), (0.0, radius)
    return points


def _polygons(name, size, size_fn):
    if name == "L":
        return {"body": [(-1, -1), (0, -1), (0, 0), (1, 0), (1, 1), (-1, 1)]}
    if name == "K":
        return {"body": _arc(1.0, size, size_fn)[::-1] + [(4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]}
    if name == "R":
        return {"body": _arc(1.0, size, size_fn)[::-1] + _arc(2.0, size, size_fn)}
    return {"left": [(0, 0), (0.5, 0), (0.5, 1), (0, 1)], "right": [(0.5, 0), (1, 0), (1, 1), (0.5, 1)]}


def _tag(name):
    def corner(p):
        return "corner" if (p[1] == 0 and p[0] > 0) or (p[0] == 0 and p[1] < 0) else "outer"

    def quarter(p):
        if p[1] == 0:
            return "bottom"
        if p[0] == 0:
            return "left"
        r = np.hypot(p[0], p[1])
        if name == "R":
            return "inner" if r < 1.5 else "free"
        return "hole" if r < 1 + 1e-9 else "far"

    def square(p):
        return "clamped" if p[0] == 0 else "loaded"
    return {"L": corner, "K": quarter, "R": quarter}.get(name, square)


SIZE = {"L": 0.25, "K": 0.5, "R": 0.25, "J": 0.125}


def mesher_for(name, size=None, max_points=400_000):
    from meshine import Domain, generate
    size = SIZE[name] if size is None else size

    def mesher(size_fn):
        domain = Domain(size=size)
        for region, polygon in _polygons(name, size, size_fn).items():
            domain.add_region(region, [tuple(map(float, p)) for p in polygon])
        return generate(domain, _tag(name), size_fn=size_fn, max_points=max_points)
    return mesher


# -- data --------------------------------------------------------------------------------------------

def field_of(name, plane="strain", nu=NU, contrast=1.0):
    return {"L": lambda: exact.CornerModeI(E, nu, plane), "K": lambda: exact.Kirsch(E, nu, plane),
            "R": lambda: exact.PressurizedRing(E, nu, plane),
            "J": lambda: exact.StiffnessJump(contrast, nu, plane)}[name]()


def data_for(name, field):
    """Keyword data of solve_elasticity_adaptive for a problem."""
    component = lambda c: (lambda p: field.u(p)[:, c])                                     # noqa: E731
    pull = lambda p, n: exact.traction(field, p, n)                                         # noqa: E731
    out = dict(youngs_modulus=E, poisson_ratio=field.nu, plane=field.plane)
    if name == "L":
        out["prescribed_displacement"] = {("outer", 0): component(0), ("outer", 1): component(1)}
    elif name in ("K", "R"):
        out["prescribed_displacement"] = {("bottom", 1): 0.0, ("left", 0): 0.0}
        out["traction"] = {"far": pull} if name == "K" else {"inner": lambda p, n: -field.p*n}
    else:
        out.update(youngs_modulus={"left": field.E1, "right": field.E1*field.c}, body_force_density=field.body,
                   prescribed_displacement={("clamped", 0): component(0), ("clamped", 1): component(1)},
                   traction={"loaded": pull})
    return out


# -- the true error ----------------------------------------------------------------------------------

def energy_error(field, result, young, corner=None, levels=8):
    """sqrt(integral (sigma - sigma_h) : C^-1 (sigma - sigma_h)); triangles at ``corner`` are split toward it."""
    nodes, triangles = result.mesh.nodes, np.asarray(result.mesh.triangles)
    p = nodes[triangles]
    a, b = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5*np.abs(a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0])
    lam, mu = exact.lame(1.0, field.nu, field.plane)

    def density(d):                                                        # for E = 1
        tr = d[..., 0] + d[..., 1]
        return (d[..., 0]**2 + d[..., 1]**2 + 2*d[..., 2]**2 - lam/(2*(lam + mu))*tr**2)/(2*mu)

    bary, w = duffy_rule(6)
    special = np.zeros(len(p), dtype=bool) if corner is None else np.any(np.all(p == np.asarray(corner), axis=2), axis=1)
    pts = np.einsum("qa,mad->mqd", bary, p[~special])
    d = field.stress(pts.reshape(-1, 2)).reshape(pts.shape[:2] + (3,)) - result.stress[~special][:, None]
    total = float(np.sum((density(d) @ w)*area[~special]/young[~special]))
    for m in np.flatnonzero(special):
        at = int(np.flatnonzero(np.all(p[m] == np.asarray(corner), axis=1))[0])
        turned = p[m][[at, (at + 1) % 3, (at + 2) % 3]]
        for piece in _corner_pieces(levels):
            points = bary @ piece @ turned
            total += float(density(field.stress(points) - result.stress[m]) @ w)*area[m]*abs(np.linalg.det(piece)) \
                / young[m]
    return np.sqrt(total)


def young_of(result, name, field):
    if name != "J":
        return np.full(len(result.mesh.triangles), E)
    return field.modulus(result.mesh.nodes[np.asarray(result.mesh.triangles)].mean(axis=1))


def energy_norm(result):
    p = result.mesh.nodes[np.asarray(result.mesh.triangles)]
    a, b = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    return float(np.sqrt(np.sum(np.sum(result.strain*result.stress, axis=1)*0.5*np.abs(a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0]))))


# -- runs --------------------------------------------------------------------------------------------

def run(name, node_count_limit, plane="strain", nu=NU, contrast=1.0, uniform=False, keep=None):
    """Rows {N, error, index, seconds, ...} of the registered adaptive or uniform sequence of a problem."""
    from galerkin.adaptive_elasticity import solve_elasticity_adaptive
    field, rows, start = field_of(name, plane, nu, contrast), [], time.perf_counter()
    data = data_for(name, field)

    def on_iteration(result):
        error = energy_error(field, result, young_of(result, name, field), (0.0, 0.0) if name == "L" else None)
        row = {"N": len(result.mesh.nodes), "error": error,
               "index": result.relative_error_estimate*energy_norm(result)/error,
               "seconds": time.perf_counter() - start}
        if name == "K":
            top = np.flatnonzero(np.all(result.mesh.nodes == (0.0, 1.0), axis=1))[0]
            row["peak"] = float(np.max(result.stress[np.any(np.asarray(result.mesh.triangles) == top, axis=1), 0]))
        rows.append(row)
        if keep is not None:
            keep.append(result)

    if uniform:
        size = SIZE[name]
        while not rows or rows[-1]["N"] < node_count_limit:
            on_iteration(solve_elasticity_adaptive(mesher_for(name, size), iteration_limit=1, **data))
            size /= 2
    else:
        solve_elasticity_adaptive(mesher_for(name), relative_tolerance=1e-6, node_count_limit=node_count_limit,
                                  iteration_limit=40, on_iteration=on_iteration, **data)
    return rows


if __name__ == "__main__":
    case, mode, nodes = sys.argv[1], sys.argv[2], int(sys.argv[3])
    for line in run(case, nodes, plane=(sys.argv[4:] or ["strain"])[0], uniform=mode == "uniform"):
        print(json.dumps(line), flush=True)
