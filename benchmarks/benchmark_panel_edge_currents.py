# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Per-edge current Grams of the panel solvers against a volume (Laplace) solution.

The plan and the pass criterion are in ``benchmarks/panel_edge_currents_volume.md`` and were
committed before this script produced a number. For each cross-section this script

- solves the panel problem at 64, 128 and 256 panels per edge;
- solves the same Laplace problem with quadratic triangles (scikit-fem) on a tensor grid
  graded geometrically toward every conductor corner coordinate, at several grading levels, and
  estimates each face's integral of s_i s_j by the corner-tail fit F0 of F(rho);
- extrapolates F0 over the levels and forms the uncertainty U_vol of the plan;
- repeats the estimate on quadratic triangles graded with the algebraic corner law (cross-check);
- sums linear triangles directly over the boundary on grids uniform near the conductors (the P1
  question).

Run from the repository root, with scikit-fem and meshine importable:

    python benchmarks/benchmark_panel_edge_currents.py --output ../edge_currents.json \
        --markdown ../edge_currents.md

``--cases`` and ``--levels`` restrict the run. This is a measurement, not a gate; CI never runs it.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _harness  # noqa: E402

_harness.checkout_imports("galerkin")
from galerkin import panel_electrostatics as pe  # noqa: E402

MM = 1e-3
THICKNESS = 35e-6
#: smallest cell of the structured grid, relative to the strip thickness
R0 = 1e-6
#: fit windows (rho / face length) and number of terms after F0 of the corner-tail fit
WINDOWS = ((1e-4, 1e-1), (1e-3, 1e-1), (1e-4, 3e-2), (1e-3, 2e-1), (1e-5, 1e-1))
TERMS = (3, 4)
EXPONENTS = (1 / 3, 1.0, 5 / 3, 7 / 3)
FACES = ("bottom", "right", "top", "left")


def _rect(x0, y0, width, thickness=THICKNESS):
    return np.array([[x0, y0], [x0 + width, y0], [x0 + width, y0 + thickness], [x0, y0 + thickness]])


def cases():
    """name: polygons, box, grounded walls, panel solver call, signal and ground conductor indices."""
    out = {}
    box = (6 * MM, 3 * MM)
    single = [_rect(box[0] / 2 - 0.15 * MM, 0.2 * MM, 0.3 * MM)]
    out["microstrip"] = dict(polygons=single, box=box, walls=("bottom",), signals=(0,), grounds=(),
                             panel=lambda n: pe.solve_grounded_rectangle_edges(single, box_size=box, panels_per_edge=n))
    pair = [_rect(box[0] / 2 - 0.4 * MM, 0.2 * MM, 0.3 * MM), _rect(box[0] / 2 + 0.1 * MM, 0.2 * MM, 0.3 * MM)]
    out["coupled microstrip"] = dict(polygons=pair, box=box, walls=("bottom",), signals=(0, 1), grounds=(),
                                     panel=lambda n: pe.solve_grounded_rectangle_edges(pair, box_size=box,
                                                                                       panels_per_edge=n))
    obox = (4 * MM, 2 * MM)
    y = obox[1] / 2 - THICKNESS / 2
    cpw = [_rect(obox[0] / 2 - 0.1 * MM, y, 0.2 * MM), _rect(obox[0] / 2 - 0.6 * MM, y, 0.3 * MM),
           _rect(obox[0] / 2 + 0.3 * MM, y, 0.3 * MM)]
    out["coplanar, open box"] = dict(polygons=cpw, box=obox, walls=(), signals=(0,), grounds=(1, 2),
                                     panel=lambda n: pe.solve_open_rectangle_edges(cpw, box_size=obox,
                                                                                   ground_indices=(1, 2),
                                                                                   panels_per_edge=n))
    sbox = (6 * MM, 0.5 * MM)
    strip = [_rect(sbox[0] / 2 - 0.15 * MM, sbox[1] / 2 - THICKNESS / 2, 0.3 * MM)]
    out["stripline"] = dict(polygons=strip, box=sbox, walls=("bottom", "top"), signals=(0,), grounds=(),
                            panel=lambda n: pe.solve_two_ground_rectangle_edges(strip, box_size=sbox,
                                                                                panels_per_edge=n))
    return out


# -- grids ------------------------------------------------------------------------------------------

def _graded_interval(a, b, singular_a, singular_b, r0, per_octave, cap):
    """Points of [a, b]: offsets r0 q^k (q = 2^(1/per_octave)) from each singular end, steps <= cap."""
    length = b - a
    q = 2.0 ** (1.0 / per_octave)

    def offsets(limit):
        d, out = r0, [0.0]
        while d < limit:
            out.append(d)
            d = min(d * q, d + cap)
        return np.asarray(out)

    if singular_a and singular_b:
        half = offsets(length / 2)
        if length / 2 - half[-1] < 0.3 * (half[-1] - half[-2]):
            half = half[:-1]
        return np.concatenate((a + half, [a + length / 2], (b - half)[::-1]))
    if singular_a or singular_b:
        one = offsets(length)
        if length - one[-1] < 0.3 * (one[-1] - one[-2]):
            one = one[:-1]
        return np.concatenate((a + one, [b])) if singular_a else np.concatenate(([a], (b - one)[::-1]))
    return np.linspace(a, b, max(2, int(np.ceil(length / cap)) + 1))


def _axis(breaks, extent, r0, per_octave, cap):
    points = sorted({0.0, extent, *breaks})
    out = []
    for a, b in zip(points, points[1:]):
        out.append(_graded_interval(a, b, a in breaks, b in breaks, r0, per_octave, cap)[:-1])
    return np.concatenate((*out, [extent]))


def _uniform_axis(breaks, extent, h, margin, growth=1.2):
    """Cells of size about h within ``margin`` of a break, growing geometrically beyond (no corner grading)."""
    def side(length):
        d, step, points = 0.0, h, [0.0]
        while d + step < length:
            d += step
            points.append(d)
            if d > margin:
                step *= growth
        return np.asarray(points)

    points = sorted({0.0, extent, *breaks})
    out = [np.asarray([0.0, extent])]
    for a, b in zip(points, points[1:]):
        if a in breaks and b in breaks and b - a <= 2 * margin:
            out.append(np.linspace(a, b, max(1, int(round((b - a) / h))) + 1))
        elif a in breaks and b in breaks:
            half = side((b - a) / 2)
            out += [a + half, b - half]
        elif a in breaks:
            out.append(a + side(b - a))
        elif b in breaks:
            out.append(b - side(b - a))
    merged = np.unique(np.concatenate(out))
    keep = np.concatenate(([True], np.diff(merged) > 0.3 * h))        # drop slivers where two sides meet
    keep[-1] = True
    return merged[keep]


# -- volume solve -----------------------------------------------------------------------------------

def _inside(polygons, x, y, tol=0.0):
    hit = np.zeros(np.shape(x), dtype=bool)
    for p in polygons:
        hit |= (x > p[0, 0] + tol) & (x < p[1, 0] - tol) & (y > p[0, 1] + tol) & (y < p[2, 1] - tol)
    return hit


def _solve_volume(mesh, element, case):
    """Unit-voltage solutions, capacitance from the energy, and each face's boundary facets."""
    import skfem as sk
    from scipy.sparse.linalg import splu
    from skfem.helpers import dot, grad

    polygons, (width, height) = case["polygons"], case["box"]
    basis = sk.Basis(mesh, element)
    facets = mesh.boundary_facets()
    ends = mesh.p[:, mesh.facets[:, facets]]
    mid = ends.mean(axis=1).T
    tol = 1e-9 * max(width, height)
    faces = {}
    for k, p in enumerate(polygons):
        for e in range(4):
            a, b = p[e], p[(e + 1) % 4]
            t = (b - a) / np.linalg.norm(b - a)
            rel = mid - a
            off, along = np.abs(rel[:, 0] * t[1] - rel[:, 1] * t[0]), rel @ t
            faces[k, e] = facets[(off < tol) & (along > -tol) & (along < np.linalg.norm(b - a) + tol)]
    conductor = [basis.get_dofs(facets=np.concatenate([faces[k, e] for e in range(4)])).all()
                 for k in range(len(polygons))]
    held = [conductor[k] for k in case["grounds"]]
    if "bottom" in case["walls"]:
        held.append(basis.get_dofs(facets=facets[mid[:, 1] < tol]).all())
    if "top" in case["walls"]:
        held.append(basis.get_dofs(facets=facets[mid[:, 1] > height - tol]).all())
    fixed = np.unique(np.concatenate([conductor[k] for k in case["signals"]] + held))
    free = np.setdiff1d(np.arange(basis.N), fixed)

    @sk.BilinearForm
    def laplace(u, v, w):
        return dot(grad(u), grad(v))

    stiffness = laplace.assemble(basis).tocsr()
    factor = splu(stiffness[free][:, free].tocsc())
    solutions = np.zeros((basis.N, len(case["signals"])))
    for column, k in enumerate(case["signals"]):
        solutions[conductor[k], column] = 1.0
        solutions[free, column] = factor.solve(-(stiffness[free] @ solutions[:, column]))
    capacitance = solutions.T @ (stiffness @ solutions)
    return basis, solutions, capacitance, faces


def _face_samples(mesh, element, case, solutions, capacitance, faces, order=6):
    """Per face: distance along the face, weights and the unit-charge densities at the facet Gauss points."""
    import skfem as sk

    density = np.linalg.inv(capacitance)
    out = {}
    for (k, e), facets in faces.items():
        p = case["polygons"][k]
        a, b = p[e], p[(e + 1) % 4]
        t = (b - a) / np.linalg.norm(b - a)
        fb = sk.FacetBasis(mesh, element, facets=facets, intorder=order)
        x = fb.global_coordinates().value
        along = ((x[0] - a[0]) * t[0] + (x[1] - a[1]) * t[1]).ravel()
        sigma = []
        for column in range(solutions.shape[1]):
            g = fb.interpolate(solutions[:, column]).grad
            sigma.append((g[0] * fb.normals[0] + g[1] * fb.normals[1]).ravel())
        out[k, e] = (along, fb.dx.ravel(), np.asarray(sigma).T @ density, float(np.linalg.norm(b - a)))
    return out


def _tail_fit(along, weights, values, length, window, terms, cuts=None):
    """F0 of F(rho) = F0 - sum_m c_m rho^EXPONENTS[m] fitted over rho/length in ``window``.

    ``values`` is the integrand s_i s_j at the points. ``cuts`` are the admissible rho (grid lines of
    the structured grid, so that every cut falls between facets); by default 40 log-spaced values.
    """
    low, high = window[0] * length, window[1] * length
    if cuts is None:
        cuts = np.geomspace(low, high, 40)
    cuts = np.asarray([c for c in cuts if low <= c <= high])
    if len(cuts) < terms + 2:
        return np.nan
    distance = np.minimum(along, length - along)
    partial = np.asarray([np.sum((weights * values)[distance > c]) for c in cuts])
    design = np.column_stack([np.ones(len(cuts))] + [-(cuts / length) ** EXPONENTS[m] for m in range(terms)])
    return float(np.linalg.lstsq(design, partial, rcond=None)[0][0])


def _estimates(samples, cuts_of=None):
    """Per face and entry: the direct sum, F0 for every window and term count, and the signed integral."""
    out = {}
    for key, (along, weights, s, length) in samples.items():
        n = s.shape[1]
        entry = {}
        for i in range(n):
            for j in range(i, n):
                values = s[:, i] * s[:, j]
                fits = [_tail_fit(along, weights, values, length, w, t, None if cuts_of is None else cuts_of(key))
                        for w in WINDOWS for t in TERMS]
                entry[i, j] = dict(direct=float(weights @ values), fits=fits)
        out[key] = dict(entries=entry, integral=(weights @ s).tolist())
    return out


def structured(case, per_octave, element_order=2):
    import skfem as sk

    polygons, (width, height) = case["polygons"], case["box"]
    xs = {float(v) for p in polygons for v in (p[0, 0], p[1, 0])}
    ys = {float(v) for p in polygons for v in (p[0, 1], p[2, 1])}
    r0 = R0 * THICKNESS
    cap = min(width, height) / (8 * per_octave)
    x, y = _axis(xs, width, r0, per_octave, cap), _axis(ys, height, r0, per_octave, cap)
    start = time.perf_counter()
    # each grid cell as two triangles: their affine maps need no Newton inversion, which the
    # quadrilateral map fails to converge for cells of 1e-8 of the coordinate values
    mesh = sk.MeshTri.init_tensor(x, y)
    centre = mesh.p[:, mesh.t].mean(axis=1)
    mesh = mesh.remove_elements(np.flatnonzero(_inside(polygons, centre[0], centre[1])))
    element = sk.ElementTriP2() if element_order == 2 else sk.ElementTriP1()
    basis, solutions, capacitance, faces = _solve_volume(mesh, element, case)
    samples = _face_samples(mesh, element, case, solutions, capacitance, faces)

    result = _estimates(samples, lambda key: _grid_cuts(mesh, faces[key], case, key))
    return dict(unknowns=int(basis.N), capacitance=capacitance.tolist(), faces=result,
                seconds=time.perf_counter() - start)


def _grid_cuts(mesh, facets, case, key):
    """Distances of the face's grid nodes from its nearer end: cuts that fall between facets."""
    k, e = key
    p = case["polygons"][k]
    a, b = p[e], p[(e + 1) % 4]
    length = np.linalg.norm(b - a)
    nodes = mesh.p[:, np.unique(mesh.facets[:, facets])].T
    along = (nodes - a) @ ((b - a) / length)
    distance = np.minimum(along, length - along)
    return np.unique(distance[(distance > 0) & (distance < 0.45 * length)])


def triangles_graded(case, size, length=0.2 * MM, alpha=2 / 3):
    """Quadratic triangles on a meshine mesh graded toward the corners (cross-check)."""
    import skfem as sk
    from meshine import Domain, generate, rectangle

    polygons, (width, height) = case["polygons"], case["box"]
    corners = np.concatenate(polygons)
    domain = Domain(size=size)
    domain.add_region("air", rectangle(0.0, 0.0, width, height), holes=list(polygons))
    try:
        from meshine.shapes import corner_graded
        graded, law = corner_graded(size, corners, length=length, alpha=alpha, order=2, domain=domain), "meshine"
    except ImportError:                                   # the same law, before meshine.shapes offers it
        mu = 1 - alpha / 2
        floor = max(length * min(size / length, 1.0) ** (1 / (1 - mu)), 1e-6 * max(width, height))

        def graded(x, y):
            d = np.hypot(np.asarray(x, float)[..., None] - corners[:, 0], np.asarray(y, float)[..., None] - corners[:, 1])
            return np.clip(np.min(size * (np.maximum(d, floor) / length) ** mu, axis=-1), floor, size)
        graded.floor, law = floor, "inline"

    def size_fn(x, y):                                    # coarser away from the conductors
        x, y = np.asarray(x, float), np.asarray(y, float)
        d = np.min(np.hypot(x[..., None] - corners[:, 0], y[..., None] - corners[:, 1]), axis=-1)
        return np.minimum(graded(x, y) * np.maximum(1.0, d / length), min(width, height) / 8)

    start = time.perf_counter()
    made = generate(domain, size_fn=size_fn, smooth=0, candidate_order="stable", max_points=2_000_000)
    mesh = sk.MeshTri(made.nodes.T.copy(), made.triangles.T.copy())
    element = sk.ElementTriP2()
    basis, solutions, capacitance, faces = _solve_volume(mesh, element, case)
    samples = _face_samples(mesh, element, case, solutions, capacitance, faces)
    shortest = float(np.min(np.linalg.norm(mesh.p[:, mesh.facets[0]] - mesh.p[:, mesh.facets[1]], axis=0)))
    return dict(unknowns=int(basis.N), capacitance=capacitance.tolist(), faces=_estimates(samples),
                seconds=time.perf_counter() - start, grading=law, floor=float(graded.floor), shortest_edge=shortest)


def linear_uniform(case, size, margin=0.1 * MM):
    """Linear triangles, cells of ``size`` within ``margin`` of the conductors, direct boundary sum."""
    import skfem as sk

    polygons, (width, height) = case["polygons"], case["box"]
    xs = {float(v) for p in polygons for v in (p[0, 0], p[1, 0])}
    ys = {float(v) for p in polygons for v in (p[0, 1], p[2, 1])}
    x, y = _uniform_axis(xs, width, size, margin), _uniform_axis(ys, height, size, margin)
    start = time.perf_counter()
    mesh = sk.MeshTri.init_tensor(x, y)
    centre = mesh.p[:, mesh.t].mean(axis=1)
    mesh = mesh.remove_elements(np.flatnonzero(_inside(polygons, centre[0], centre[1])))
    element = sk.ElementTriP1()
    basis, solutions, capacitance, faces = _solve_volume(mesh, element, case)
    samples = _face_samples(mesh, element, case, solutions, capacitance, faces, order=2)
    direct = {key: float(w @ (s[:, 0] * s[:, 0])) for key, (_, w, s, _) in samples.items()}
    return dict(unknowns=int(basis.N), capacitance=capacitance.tolist(), direct=direct,
                seconds=time.perf_counter() - start)


# -- reduction --------------------------------------------------------------------------------------

def _central(fits):
    """The fit of the first window with the larger term count: the reported F0."""
    return fits[len(TERMS) - 1]


def extrapolate(values):
    """Plan step 3 on the last three levels: (limit or last value, observed order or None)."""
    v1, v2, v3 = values[-3:]
    first, second = v1 - v2, v2 - v3
    if second != 0 and first / second > 0:
        order = float(np.log2(first / second))
        if 0.5 <= order <= 6:
            return v3 + (v3 - v2) / (2.0 ** order - 1), order
    return v3, None


def reduce_case(name, case, levels, triangle_sizes, linear_sizes, log=print):
    panel = {}
    for n in (64, 128, 256):
        start = time.perf_counter()
        try:
            panel[n] = case["panel"](n)
        except ValueError as error:                       # 256 per edge passes the 2048-panel limit with three conductors
            if n != 256 or "panel count exceeds" not in str(error):
                raise
            log(f"  panel {n}: not admitted ({error})")
            continue
        log(f"  panel {n}: {time.perf_counter() - start:.1f} s")
    runs = []
    for level in levels:
        runs.append(structured(case, level))
        log(f"  structured {level}/octave: {runs[-1]['unknowns']} unknowns, {runs[-1]['seconds']:.1f} s")
    triangles = []
    for size in triangle_sizes:
        triangles.append(triangles_graded(case, size))
        log(f"  triangles h={size:.3g}: {triangles[-1]['unknowns']} unknowns, {triangles[-1]['seconds']:.1f} s")
    linear = []
    for size in linear_sizes:
        linear.append(linear_uniform(case, size))
        log(f"  linear h={size:.3g}: {linear[-1]['unknowns']} unknowns, {linear[-1]['seconds']:.1f} s")
    signals = list(case["signals"])
    rows = []
    for (k, e), data in runs[-1]["faces"].items():
        edge = 4 * k + e
        for (i, j) in data["entries"]:
            series = [_central(run["faces"][k, e]["entries"][i, j]["fits"]) for run in runs]
            value, order = extrapolate(series) if len(series) >= 3 else (series[-1], None)
            fits = np.asarray(data["entries"][i, j]["fits"])
            spread = float(np.nanmax(fits) - np.nanmin(fits))
            step = abs(value - series[-1]) if order is not None else abs(series[-1] - series[-2])
            uncertainty = step + spread
            g = {n: float(panel[n].edge_current_gram[edge, i, j]) for n in panel}
            change = abs(g[128] - g[64])
            panel_limit, panel_order = extrapolate([g[64], g[128], g[256]]) if 256 in g else (None, None)
            rows.append(dict(
                conductor=k, face=FACES[e], entry=[signals[i], signals[j]], levels=series,
                direct=[run["faces"][k, e]["entries"][i, j]["direct"] for run in runs],
                reference=value, order=order, level_step=step, fit_spread=spread, uncertainty=uncertainty,
                panel=g, panel_change=change, panel_limit=panel_limit, panel_order=panel_order, difference=abs(g[128] - value),
                passed=bool(abs(g[128] - value) <= uncertainty + change),
                triangles=[_central(t["faces"][k, e]["entries"][i, j]["fits"]) for t in triangles],
                triangles_direct=[t["faces"][k, e]["entries"][i, j]["direct"] for t in triangles],
                linear_direct=[l["direct"][k, e] for l in linear] if i == j == 0 else None))
    whole = panel[128].whole
    panel_c = np.asarray(whole.capacitance_per_permittivity)
    integrals = {f"{k}": np.sum([runs[-1]["faces"][k, e]["integral"] for e in range(4)], axis=0).tolist()
                 for k in range(len(case["polygons"]))}
    return dict(name=name, rows=rows,
                capacitance=dict(panel=panel_c.tolist(), structured=[r["capacitance"] for r in runs],
                                 triangles=[t["capacitance"] for t in triangles],
                                 linear=[l["capacitance"] for l in linear]),
                conductor_integrals=integrals,
                unknowns=dict(structured=[r["unknowns"] for r in runs], triangles=[t["unknowns"] for t in triangles],
                              linear=[l["unknowns"] for l in linear]),
                seconds=dict(structured=[r["seconds"] for r in runs], triangles=[t["seconds"] for t in triangles],
                             linear=[l["seconds"] for l in linear]),
                triangle_meshes=[dict(size=s, grading=t["grading"], floor=t["floor"], shortest_edge=t["shortest_edge"])
                                 for s, t in zip(triangle_sizes, triangles)],
                levels=list(levels), linear_sizes=list(linear_sizes))


# -- report -----------------------------------------------------------------------------------------

def _f(value, digits=5):
    return "—" if value is None else f"{value:.{digits}g}"


def markdown(results):
    lines = []
    for result in results:
        lines += [f"### {result['name']}", ""]
        c = result["capacitance"]
        lines += [f"Capacitance per permittivity: panel (128) {np.asarray(c['panel']).ravel()[0]:.8g}; structured levels "
                  + ", ".join(f"{np.asarray(v).ravel()[0]:.8g}" for v in c["structured"]) + ".",
                  f"Structured unknowns {result['unknowns']['structured']}, seconds "
                  + ", ".join(f"{s:.0f}" for s in result["seconds"]["structured"]) + ".", ""]
        lines += ["| Conductor, face, entry | Volume levels (F0) | Order | Reference v | U_vol (step + spread) | Panel 64 | 128 | 256 "
                  "| Panel limit (order) | abs(g128 − g64)/v | abs(g128 − v)/v | U_vol/v | Pass | abs(panel limit − v)/v "
                  "| Triangles (F0) |",
                  "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for row in result["rows"]:
            v = row["reference"]
            lines.append(
                f"| {row['conductor']} {row['face']} {tuple(row['entry'])} | "
                + ", ".join(_f(x, 6) for x in row["levels"]) + f" | {_f(row['order'], 3)} | {_f(v, 6)} | "
                f"{_f(row['uncertainty'], 2)} ({_f(row['level_step'], 2)} + {_f(row['fit_spread'], 2)}) | "
                f"{_f(row['panel'][64], 6)} | {_f(row['panel'][128], 6)} | {_f(row['panel'].get(256), 6)} | "
                f"{_f(row['panel_limit'], 6)} ({_f(row['panel_order'], 3)}) | "
                f"{row['panel_change'] / abs(v):.1e} | {row['difference'] / abs(v):.1e} | "
                f"{row['uncertainty'] / abs(v):.1e} | {'yes' if row['passed'] else 'NO'} | "
                + ("— | " if row["panel_limit"] is None else f"{abs(row['panel_limit'] - v) / abs(v):.1e} | ")
                + ", ".join(_f(x, 6) for x in row["triangles"]) + " |")
        lines.append("")
        own = [r for r in result["rows"] if r["linear_direct"] is not None and r["conductor"] == 0]
        if own and own[0]["linear_direct"]:
            total_ref = sum(r["reference"] for r in own)
            total_panel = sum(r["panel"][128] for r in own)
            lines += ["Shares of conductor 0's faces (face / sum of its four faces), direct boundary sums:", "",
                      "| Face | Reference | Panel 128 | " + " | ".join(f"P1 h = {s * 1e6:.3g} µm" for s in result["linear_sizes"])
                      + " | " + " | ".join(f"quadratic, level {n}" for n in result["levels"]) + " |",
                      "|---|---|---|" + "---|" * (len(result["linear_sizes"]) + len(result["levels"]))]
            for r in own:
                p1 = [r["linear_direct"][m] / sum(q["linear_direct"][m] for q in own)
                      for m in range(len(result["linear_sizes"]))]
                q2 = [r["direct"][m] / sum(q["direct"][m] for q in own) for m in range(len(result["levels"]))]
                lines.append(f"| {r['face']} | {r['reference'] / total_ref:.4f} | {r['panel'][128] / total_panel:.4f} | "
                             + " | ".join(f"{x:.4f}" for x in p1 + q2) + " |")
            lines.append("")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path)
    parser.add_argument("--markdown", type=Path)
    parser.add_argument("--cases", nargs="*")
    parser.add_argument("--levels", nargs="*", type=int, default=[1, 2, 4])
    parser.add_argument("--triangle-sizes", nargs="*", type=float, default=[5e-5, 2.5e-5])
    parser.add_argument("--linear-sizes", nargs="*", type=float, default=[THICKNESS / 2, THICKNESS / 4, THICKNESS / 8])
    args = parser.parse_args()
    results = []
    for name, case in cases().items():
        if args.cases and name not in args.cases:
            continue
        print(name, flush=True)
        results.append(reduce_case(name, case, args.levels, args.triangle_sizes, args.linear_sizes,
                                   log=lambda text: print(text, flush=True)))
        report = dict(source=_harness.source_identity(__file__), machine=_harness.machine_info(),
                      libraries=_harness.library_versions(), settings=dict(r0=R0, windows=WINDOWS, terms=TERMS),
                      results=results)
        text = markdown(results)
        if args.output:                                   # checkpoint after every case
            args.output.write_text(json.dumps(report, indent=1, default=float) + "\n")
        if args.markdown:
            args.markdown.write_text(text + "\n")
    print(markdown(results))


if __name__ == "__main__":
    main()
