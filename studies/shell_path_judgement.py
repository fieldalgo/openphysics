# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.shell_path: the registered runs too long for the tests (docs/packages/galerkin/shell_path.md#validation).

    python studies/shell_path_judgement.py stiffness 16    # A7: stiffness just after buckling, against formulas
    python studies/shell_path_judgement.py plate 16        # A8: a plate at 2 and 5 times its buckling shortening
    python studies/shell_path_judgement.py roof 16         # A9: snap-through and snap-back of a hinged roof
    python studies/shell_path_judgement.py whole 8         # A12: the whole roof tips to one side, its quarter does not
    python studies/shell_path_judgement.py count           # A12: counts of negative eigenvalues against dense ones
    python studies/shell_path_judgement.py steps           # A12: 48 paths with default steps against a quarter and an eighth
    python studies/shell_path_judgement.py nasa 32 [A1 ..] # A11: plates of NASA TP-3007
    python studies/shell_path_judgement.py heated 16       # H1: plates heated past buckling, against a series

The number is the count of cells along a side. ``stiffness``, ``plate``, ``steps`` and ``nasa`` take from some minutes to an hour.
The two series use no module of the solver."""
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize

from galerkin import _shell_path_steps
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly
from galerkin.mesh import ShellMesh, parametric_shell_mesh
from galerkin.plate_shell_buckling import solve_laminated_shell_buckling
from galerkin.shell_path import imperfect_mesh, solve_laminated_shell_path

H = 0.01                                                                    # thickness of the 1 m plates
HINGE = ("ux", "uy", "uz", "rx", "rz")


def follow(*args, **kwargs):
    with warnings.catch_warnings(record=True) as said:
        warnings.simplefilter("always")
        path = solve_laminated_shell_path(*args, **kwargs)
    return path, [str(w.message) for w in said]


def nearest(mesh, point):
    return int(np.argmin(np.linalg.norm(mesh.nodes - np.asarray(point, dtype=float), axis=1)))


def points(path):
    return [(p.kind, *(round(float(q), 5) for q in p.load_factors), p.negative_eigenvalue_counts) for p in path.critical_points]


# -- plates past buckling: A7 and A8 -----------------------------------------------------------------------------

def cell(n, waves, layers, shortening, widening, **options):
    """A quarter of one buckle, from its node lines to its crest: mesh, path, load per width, mean cross force per width."""
    lx, ly = 0.5 / waves, 0.5
    mesh = parametric_shell_mesh(
        lambda p: np.stack([p[:, 0], p[:, 1], 1e-4 * H * np.sin(np.pi * p[:, 0] / (2 * lx)) * np.sin(np.pi * p[:, 1] / (2 * ly))], 1),
        u_range=(0, lx), v_range=(0, ly), nx=n, ny=n)
    held = {"left": ("uz", "rx"), "right": ("ux", "ry", "rz"), "bottom": ("uz", "ry"), "top": ("uy", "rx", "rz")}
    prescribed = {"left": {"ux": shortening * lx}}
    if widening:
        prescribed["bottom"] = {"uy": -widening * ly}
    else:
        held["bottom"] = ("uy", "uz", "ry")
    path = solve_laminated_shell_path(mesh, layers=layers, material_axis=(1.0, 0, 0), held=held, prescribed=prescribed, **options)
    return mesh, path, -path.support_force["right"][:, 0] / ly, path.support_force["top"][:, 1] / lx


def straight_free_sides(n, waves, layers, shortening, ratio, guess, scale):
    """The same with the widening found by the secant method at which the mean cross force is zero."""
    def run(widening):
        run.out = cell(n, waves, layers, shortening, widening, first_load_factor_step=0.3 / ratio, largest_step=0.4 * H)
        return run.out[3][-1]
    a, b = guess, guess + scale
    fa, fb = run(a), run(b)
    for _ in range(8):
        a, fa, b = b, fb, b - fb * (b - a) / (fb - fa)
        fb = run(b)
        if abs(fb) < 1e-7 * run.out[2][-1]:
            break
    return run.out


def slope_at_buckling(strain, load, before):
    """A parabola through the buckled branch, its slope where it meets the straight line ``before``, over that line's."""
    mean = strain.mean()
    c = np.polyfit(strain / mean, load / (before * mean), 2)
    at = min(x.real for x in np.roots(c - [0, 1, 0]) if abs(x.imag) < 1e-9 and x.real > 0.8 * strain[0] / mean)
    return np.polyval(np.polyder(c), at)


def stiffness(n):
    e, nu, (e1, e2, g, v) = 70e9, 0.3, (127.55e9, 11.03e9, 5.736e9, 0.35)
    r = e1 / e2

    def buckling_strain(ex, ey, nux, m):
        d = 1 - nux ** 2 * ey / ex
        d11, d22, d12, d66 = (H ** 3 / 12 * x for x in (ex / d, ey / d, nux * ey / d, g))
        return np.pi ** 2 * (d11 * m * m + 2 * (d12 + 2 * d66) + d22 / m ** 2) / ex / H

    iso = [IsotropicPly(thickness=H, youngs_modulus=e, poisson_ratio=nu)]
    ply = lambda a: [OrthotropicPly(thickness=H, youngs_modulus=(e1, e2), poisson_ratio=v, shear_modulus=(g, g, g), rotation=a)]  # noqa: E731
    critical = np.pi ** 2 * H ** 2 / 3 / (1 - nu ** 2)
    for name, waves, layers, poisson, widen, first, modulus, exact in (
            ("isotropic, sides free to move", 1, iso, nu, 0.5, critical, e, 0.5),
            ("stiff along the load", 1, ply(0.0), v, 2 * r / (3 * r + 1), buckling_strain(e1, e2, v, 1), e1, (r + 1) / (3 * r + 1)),
            ("stiff across, two waves", 2, ply(np.pi / 2), v / r, 8 / (48 + r), buckling_strain(e2, e1, v / r, 2), e2, (16 + r) / (48 + r))):
        ratios = np.array([1.05, 1.1, 1.15, 1.2, 1.25, 1.3])
        loads = []
        for q in ratios:
            shrink = (q - 1) * first * widen
            guess = poisson * (q * first - waves ** 2 * shrink) - shrink
            loads.append(straight_free_sides(n, waves, layers, q * first, q, guess, 0.02 * first)[2][-1])
        found = slope_at_buckling(ratios * first, np.array(loads), modulus * H)
        print(f"A7 {n} {name}: {found:.5f}, formula {exact:.5f}, {100 * (found / exact - 1):+.2f} %", flush=True)
    first = critical * (1 - nu ** 2) / (1 + nu)
    path, load = cell(n, 1, iso, 1.35 * first, 0, load_factors=np.array([0.7, 0.8, 0.9, 1, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3]) / 1.35)[1:3]
    strain = path.load_factor * 1.35 * first
    use = (strain > 1.049 * first) & (strain < 1.301 * first)
    found = slope_at_buckling(strain[use], load[use], e * H / (1 - nu ** 2))
    print(f"A7 {n} isotropic, sides held: {found:.5f}, formula {1.4 / 2.7:.5f}, {100 * (found / (1.4 / 2.7) - 1):+.2f} %")


def karman(modes, width, length, thickness, e, nu, imperfection):
    """The von Karman plate, hinged, its edges straight and free of shear, in sine series: (energy per area of a deflection
    in units of the thickness, given mean strains; mean squares of its slopes)."""
    n, points_ = np.arange(1, 2 * modes, 2), 8 * modes
    g = (np.arange(points_) + 0.5) / points_
    kx, ky, m = n * np.pi / length, n * np.pi / width, np.arange(4 * modes)
    sx, cx, sy, cy = (f(np.outer(k, g * a)) for k, a in ((kx, length), (ky, width)) for f in (np.sin, np.cos))
    px, py = 2 * np.pi / length * m, 2 * np.pi / width * m
    wx, wy = np.cos(np.outer(px, g * length)), np.cos(np.outer(py, g * width))
    square = px[:, None] ** 2 + py[None] ** 2
    square[0, 0] = 1.0
    norm = np.where(m == 0, 1.0, 2.0)
    norm = norm[:, None] * norm[None]
    start = np.zeros((modes, modes))
    start[0, 0] = imperfection
    d = e * thickness ** 3 / 12 / (1 - nu ** 2)

    def shape(w):
        twist = cx.T @ (w * kx[:, None] * ky[None]) @ cy
        bend = (sx.T @ (w * kx[:, None] ** 2) @ sy) * (sx.T @ (w * ky[None] ** 2) @ sy)
        return ((cx.T @ (w * kx[:, None]) @ sy) ** 2).mean(), ((sx.T @ (w * ky[None]) @ cy) ** 2).mean(), twist ** 2 - bend

    x0, y0, g0 = shape(start)

    def energy(w):
        x, y, gauss = shape(w + start)
        stress = e * (wx @ (gauss - g0) @ wy.T) / points_ ** 2 * norm / square
        stress[0, 0] = 0.0
        return ((x - x0) / 2, (y - y0) / 2, thickness / 2 / e * (stress ** 2 / norm).sum()
                + d / 8 * ((w * (kx[:, None] ** 2 + ky[None] ** 2)) ** 2).sum())
    return energy, d


def series_minimum(total, modes, thickness, start):
    scale = abs(total(np.full((modes, modes), 0.1 * thickness)))
    z = minimize(lambda z: total(z.reshape(modes, modes) * thickness) / scale, start.ravel(), method="BFGS", options=dict(gtol=1e-9)).x
    sign = (-1.0) ** np.arange(modes)
    return z.reshape(modes, modes), float(sign @ z.reshape(modes, modes) @ sign)


def plate(n):
    e, nu, modes = 70e9, 0.3, 4
    layers = [IsotropicPly(thickness=H, youngs_modulus=e, poisson_ratio=nu)]
    first = np.pi ** 2 * H ** 2 / 3 / (1 - nu ** 2)
    parts, _ = karman(modes, 1.0, 1.0, H, e, nu, 1e-4 * H)
    z = np.zeros((modes, modes))
    z[0, 0] = 0.5
    for q in (1.2, 2, 3, 5):
        def total(w, q=q):                                                  # no mean cross force: the plate widens freely
            x, _, rest = parts(w)
            return H * e / 2 * (q * first - x) ** 2 + rest
        z, middle = series_minimum(total, modes, H, z)
        if q not in (2, 5):
            continue
        load = e * H * (q * first - parts(z * H)[0])
        mesh, path, found, _ = straight_free_sides(n, 1, layers, q * first, q, nu * q * first - (1 + nu) * (q - 1) * first / 2, 0.05 * first)
        w = abs(path.displacement[-1, nearest(mesh, (0.5, 0.5, 0)), 2]) / H
        print(f"A8 {n} at {q} times: load {found[-1] / (e * H * first):.4f}, series {load / (e * H * first):.4f}, "
              f"{100 * (found[-1] / load - 1):+.2f} %; deflection/h {w:.4f}, series {abs(middle):.4f}, {100 * (w / abs(middle) - 1):+.2f} %; "
              f"count {path.negative_eigenvalue_count.max()}", flush=True)


def heated(n):
    """Hinged square and 2 : 1 plates with edges fixed along their normals, heated to q times the buckling temperature."""
    e, nu, alpha, modes = 70e9, 0.3, 23e-6, 3
    for ratio, bend, q in ((1, 0.3, 2), (1, 0.5, 2), (1, 0.8, 3), (1, 1.2, 14), (1, 0.01, 2), (2, 0.02, 1.5), (2, -0.02, 1.5), (2, 0.4, 1.5),
                           (2, -0.4, 1.5), (2, 0.02, 4), (2, -0.02, 4), (2, 0.4, 4), (2, -0.4, 4)):
        parts, d = karman(modes, 1.0, ratio, H, e, nu, bend * H)
        critical = d * np.pi ** 2 * (1 + 1 / ratio ** 2) * (1 - nu) / (e * H * alpha)
        z = np.zeros((modes, modes))
        for t in np.linspace(0, q * critical, 41)[1:]:
            def total(w, t=t):
                x, y, rest = parts(w)
                x, y = x - alpha * t, y - alpha * t
                return H * e / 2 / (1 - nu ** 2) * (x * x + y * y + 2 * nu * x * y) + rest
            z, middle = series_minimum(total, modes, H, z)
        mesh = parametric_shell_mesh(
            lambda p: np.stack([p[:, 0], p[:, 1], bend * H * np.sin(np.pi * p[:, 0] / ratio) * np.sin(np.pi * p[:, 1])], 1),
            u_range=(0, ratio), v_range=(0, 1), nx=n if ratio == 1 else 3 * n // 2, ny=n if ratio == 1 else 3 * n // 4)
        middle_ = int(np.argmin(np.linalg.norm(mesh.nodes[:, :2] - [ratio / 2, 0.5], axis=1)))
        path, said = follow(mesh, layers=[IsotropicPly(thickness=H, youngs_modulus=e, poisson_ratio=nu, linear_expansion_coefficient=alpha)],
                            material_axis=(1.0, 0, 0), force={middle_: (0, 0, 1e-9)}, load_factors=[1.0], temperature_change=q * critical,
                            held={"left": ("ux", "uz", "rx"), "right": ("ux", "uz", "rx"), "bottom": ("uy", "uz", "ry"), "top": ("uy", "uz", "ry")})
        found = path.displacement[0, middle_, 2] / H
        print(f"H1 {n} {ratio}:1 imperfection {bend} h, {q} times the buckling temperature: w/h {found:.4f}, series {middle:.4f}, "
              f"{100 * (found / middle - 1):+.2f} %; count {path.negative_eigenvalue_count.max()}, warnings {len(said)}", flush=True)


# -- the hinged roof: A9 and A12 -----------------------------------------------------------------------------------

#: force (N) and deflection of the middle (mm): Sze, Liu and Lo (2004), as the COMSOL 6.4 tutorial quotes them
SZE = np.array([[155.1, 1.846], [574.2, 11.904], [485.1, 15.501], [24.9, 17.008], [-300.3, 14.520], [-381.3, 16.961], [-1.8, 24.824], [1469.4, 33.388]])
ROOF = dict(layers=[IsotropicPly(thickness=6.35e-3, youngs_modulus=3.10275e9, poisson_ratio=0.3)], material_axis=(0, 1.0, 0))


def roof_mesh(n):
    return parametric_shell_mesh(lambda p: 2.54 * np.stack([np.sin(p[:, 0]), p[:, 1] / 2.54, np.cos(p[:, 0])], 1),
                                 u_range=(0, 0.1), v_range=(0, 0.254), nx=n, ny=n)


def quarter_roof(n):
    mesh = roof_mesh(n)
    middle = nearest(mesh, (0, 0, 2.54))
    path, said = follow(mesh, force={middle: (0, 0, -375.0)}, first_load_factor_step=0.1, step_limit=200, **ROOF,
                        held={"right": HINGE, "left": ("ux", "ry", "rz"), "bottom": ("uy", "rx", "rz")})
    return path, middle, said


def roof(n):
    path, middle, said = quarter_roof(n)
    scale = np.array([574.2, 33.388])
    line = np.stack([1500 * path.load_factor, -1e3 * path.displacement[:, middle, 2]], 1) / scale
    along, far = np.diff(line, axis=0), []
    for at in SZE / scale:
        t = np.clip(((at - line[:-1]) * along).sum(1) / (along ** 2).sum(1), 0, 1)
        far.append(np.linalg.norm(line[:-1] + t[:, None] * along - at, axis=1).min())
    print(f"A9 roof {n}: distance of the eight points, % of the largest values: {np.round(100 * np.array(far), 2)}; {path.end}; {points(path)}")


def whole(n):
    mesh = roof_mesh(n)
    for axis, tag in ((0, "left"), (1, "bottom")):                          # mirrored twice, so its mesh is symmetric too
        x, image = mesh.nodes, mesh.nodes * np.where(np.arange(3) == axis, -1, 1)
        on = np.abs(x[:, axis]) < 1e-9
        new = np.where(on, np.arange(len(x)), len(x) + np.cumsum(~on) - 1)
        mesh = ShellMesh(np.concatenate([x, image[~on]]), np.concatenate([mesh.triangles, new[mesh.triangles][:, ::-1]]),
                         {k: np.concatenate([v, new[v]]) for k, v in mesh.boundary_edges.items() if k != tag})
    middle = nearest(mesh, (0, 0, 2.54))
    path, said = follow(mesh, force={middle: (0, 0, -1500.0)}, held={"right": HINGE}, first_load_factor_step=0.1, stop_load_factor=None,
                        stop_displacement=(middle, "uz", -0.0125), step_limit=60, **ROOF)
    print(f"A12 whole roof {n}: {points(path)[:3]} of 1500 N, {path.end}, {said[:1]}")
    print(f"A12 quarter roof {n}: {points(quarter_roof(n)[0])} of 1500 N")


def count():
    seen, sparse = [], _shell_path_steps.Factor.negative

    def both(self):
        found = sparse(self)
        seen.append((found, int((np.linalg.eigvalsh(self.scaled.toarray()) < 0).sum())))
        return found
    _shell_path_steps.Factor.negative = both
    try:
        quarter_roof(5)
        mesh = parametric_shell_mesh(lambda p: 2.54 * np.stack([np.sin(p[:, 0]), p[:, 1] / 2.54, np.cos(p[:, 0])], 1),
                                     u_range=(-0.1, 0.1), v_range=(-0.254, 0.254), nx=6, ny=6)
        follow(mesh, force={nearest(mesh, (0, 0, 2.54)): (0, 0, -1500.0)}, held={"left": HINGE, "right": HINGE},
               first_load_factor_step=0.1, **ROOF)
    finally:
        _shell_path_steps.Factor.negative = sparse
    print(f"A12 counts at {len(seen)} states: {sorted(set(seen))}; equal: {all(a == b for a, b in seen)}")


# -- default steps against short ones: A12 ----------------------------------------------------------------------------

def _arch(half_angle, sideways):
    mesh = parametric_shell_mesh(lambda p: np.stack([np.sin(p[:, 0]), p[:, 1], np.cos(p[:, 0])], 1),
                                 u_range=(-half_angle, half_angle), v_range=(0, 0.05), nx=16, ny=1)
    crown = np.flatnonzero(np.abs(mesh.nodes[:, 0]) < 1e-9)
    load = {0.16: 0.036, 0.2: 0.064, 0.24: 0.09}[half_angle] * 2.2 * 1e9 * H ** 3 / 12 * 20 / half_angle ** 2 * 0.025
    return mesh, int(crown[0]), 0.0, dict(force={int(v): (sideways * load, 0, -load) for v in crown}, held={"left": HINGE, "right": HINGE})


def _pushed_plate(imperfection, sideways):
    mesh = parametric_shell_mesh(
        lambda p: np.stack([p[:, 0], p[:, 1], imperfection * H * np.sin(np.pi * p[:, 0]) * np.sin(np.pi * p[:, 1])], 1),
        u_range=(0, 1.0), v_range=(0, 1.0), nx=6, ny=6)
    load, share = 4 * np.pi ** 2 * 1e9 * H ** 3 / 12 / 0.91 * 2, {}
    for a, b in mesh.boundary_edges["right"]:
        for v in (int(a), int(b)):
            share[v] = share.get(v, 0) + np.linalg.norm(mesh.nodes[a] - mesh.nodes[b]) / 2
    flat = mesh.nodes[:, :2]
    force = {v: (-load * s, 0, 0) for v, s in share.items()}
    force[int(np.argmin(np.linalg.norm(flat - [1 / 3, 0.5], axis=1)))] = (0, 0, 0.01 * sideways * load)
    return mesh, int(np.argmin(np.linalg.norm(flat - 0.5, axis=1))), 0.3, dict(force=force, held_vertices={0: ("uy",)},
                held={"left": ("ux", "uz", "rx"), "right": ("uz", "rx"), "bottom": ("uz", "ry"), "top": ("uz", "ry")})


def _one(case):
    kind, x, sideways, first, part = case
    mesh, middle, nu, load = (_arch if kind == "arch" else _pushed_plate)(x, sideways)
    largest = max(H, np.linalg.norm(np.ptp(mesh.nodes, axis=0)) / 200)
    steps = dict(first_load_factor_step=first, step_limit=1000) if part == 1 else \
        dict(first_load_factor_step=first / part, largest_step=largest / part, step_limit=600 * part)
    try:
        path, said = follow(mesh, layers=[IsotropicPly(thickness=H, youngs_modulus=1e9, poisson_ratio=nu)], material_axis=(1.0, 0, 0.1), **load, **steps)
    except ValueError as error:
        return case, None, repr(error)
    return case, path.displacement[-1, middle, 2] / H, (path.end, len(path.load_factor), points(path)[:4], [text[:70] for text in said])


def steps():
    base = [("arch", x, s, f) for x in (0.16, 0.2, 0.24) for s in (1e-3, 3e-2) for f in (0.02, 0.05, 0.1, 0.2)] \
        + [("plate", x, s, f) for x in (1e-3, 1e-2, 1e-1) for s in (0, 1e-1) for f in (0.02, 0.05, 0.1, 0.2)]
    fine = [b[:3] + (0.02, part) for b in base if b[3] == 0.02 for part in (4, 8)]
    with ProcessPoolExecutor(2) as pool:
        found = {case: (w, more) for case, w, more in pool.map(_one, [b + (1,) for b in base] + fine)}
    tally = {}
    for b in base:
        (w, more), quarter, eighth = found[b + (1,)], *(found[b[:3] + (0.02, part)][0] for part in (4, 8))
        if None in (w, quarter, eighth):
            verdict = "ERROR"
        else:
            close = max(0.01 * abs(eighth), 0.02)
            verdict = "follows" if abs(w - eighth) <= close else "leaves, warned" if more[3] else "SILENT"
            verdict += "" if abs(quarter - eighth) <= close else " (references differ)"
        tally[verdict] = tally.get(verdict, 0) + 1
        print("A12", b, verdict, "w/h", w, quarter, eighth, more, flush=True)
    print("A12 paths:", tally)


# -- NASA TP-3007: A11 ------------------------------------------------------------------------------------------------

INCH, PSI, POUND = 0.0254, 6894.757, 4.4482216


def nasa(n, *names):
    ply = lambda a, t: OrthotropicPly(thickness=t * INCH, youngs_modulus=(18.5e6 * PSI, 1.6e6 * PSI), poisson_ratio=0.35,   # noqa: E731
                                      shear_modulus=(0.832e6 * PSI,) * 3, rotation=np.radians(a))
    metal = lambda e: [IsotropicPly(thickness=0.0647 * INCH, youngs_modulus=e * PSI, poisson_ratio=0.33)]   # noqa: E731
    twice = lambda half: half + half[::-1]                                  # noqa: E731
    # layers, cells across per n/2, buckling load lb: test and the report's analysis; stiffness lb/in: before and after, test
    plates = {"A1": (metal(11e6), (2, 2), 1872, 1773, 541139, 329201), "A1, 10.0 Msi": (metal(10e6), (2, 2), 1872, 1773, 541139, 329201),
              "B1": ([ply(0, 0.11)], (1, 3), 9256, 9272, 2020460, 481792), "C1": ([ply(90, 0.11)], (3, 1), 2292, 2473, 133066, 63445),
              "D1": (twice([ply(a, 0.0055) for a in (0, 90) * 5]), (2, 2), 6950, 6544, 955427, 447631),
              "F1": (twice([ply(a, 0.13 / 24) for a in (45, -45) * 6]), (2, 2), 9651, 10962, 388964, 174152)}
    side = 9.5 * INCH
    held = {"left": ("ux", "uz", "rx", "ry", "rz"), "right": ("uz", "rx", "ry", "rz"), "bottom": ("uz", "ry"), "top": ("uz", "ry")}
    for name, (layers, (along, across), test, analysis, before, after) in plates.items():
        if names and name[:2] not in names:
            continue
        mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], p[:, 1], 0 * p[:, 0]], 1), u_range=(0, side), v_range=(0, side),
                                     nx=along * n // 2, ny=across * n // 2)
        common = dict(layers=layers, material_axis=(1.0, 0, 0), held_vertices={0: ("uy",)})
        mode = solve_laminated_shell_buckling(mesh, membrane_force_per_width=np.diag([-1e4, 0, 0.0]), mode_count=2,
                                              held={**held, "right": ("ux", *held["right"])}, **common)
        load = mode.load_factor[0] * 1e4 * side
        bent = imperfect_mesh(mesh, displacement=mode.buckling_displacement[0], imperfection_amplitude=1e-4 * sum(p.thickness for p in layers))
        small, _ = follow(bent, prescribed={"right": {"ux": -1e-5 * side}}, held=held, load_factors=[1.0], **common)
        stiff = small.support_force["left"][-1, 0] / (1e-5 * side)
        path, _ = follow(bent, prescribed={"right": {"ux": -1.3 * load / stiff}}, held=held, **common,
                         load_factors=np.array([0.6, 0.9, 0.98, 1.02, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3]) / 1.3)
        u, force = 1.3 * path.load_factor, path.support_force["left"][:, 0] / load
        slope = slope_at_buckling(u[u > 1.049], force[u > 1.049], 1.0)
        chord = np.polyfit(u[u > 1.049], force[u > 1.049], 1)[0]
        print(f"A11 {n} {name}: buckling {load / POUND:.0f} lb, analysis {analysis} ({100 * (load / POUND / analysis - 1):+.1f} %), test {test}; "
              f"stiffness {stiff * INCH / POUND:.0f} lb/in, after buckling {slope * stiff * INCH / POUND:.0f}, by a line {chord * stiff * INCH / POUND:.0f}, "
              f"test {after}; ratio {slope:.3f}, test {after / before:.3f} ({100 * (slope * before / after - 1):+.0f} %); "
              f"count {path.negative_eigenvalue_count.max()}", flush=True)


if __name__ == "__main__":
    runs = {f.__name__: f for f in (stiffness, plate, roof, whole, count, steps, nasa, heated)}
    if len(sys.argv) < 2 or sys.argv[1] not in runs:
        sys.exit(__doc__)
    began = time.time()
    runs[sys.argv[1]](*(int(a) if a.isdigit() else a for a in sys.argv[2:]))
    print(f"{time.time() - began:.0f} s")
