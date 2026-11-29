# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P1 against P2 electrostatics on PCB line cross-sections with conductor corner singularities.

Each case is meshed with meshine and solved with galerkin.capacitance_matrix twice (the
dielectric C and the air C0) for element_order 1 and 2, on two mesh families:

- uniform: one target edge length h everywhere;
- graded: h far away, and h (d / L)^mu at distance d from each singular point (strip edges
  and corners), floored where that size equals d (and at 1e-4 L, meshine's limit). mu = 1 - alpha / p for a field that
  behaves as r^alpha there (alpha = 1/2 at a zero-thickness edge, 2/3 at a right-angled
  exterior corner) and the element degree p: the classical algebraic grading that restores
  the smooth order for a point singularity.

Z0 = 1/(c sqrt(C C0)) and eps_eff = C/C0 are compared with the closed form of the
zero-thickness stripline (eta0 = mu0 c exactly: the familiar 30 pi factor rounds eta0 to
120 pi, which alone is 6.9e-4 off) or, for the other cases, with the finest graded P2 mesh
(its difference to the next finest is reported as the reference's own uncertainty). The
coupled pair reports the even and odd modes. Wall times are of the capacitance_matrix calls
(assembly and solve, both C and C0) and of meshine's generate, on one process.

Run from the repository root in the pinned environment:

    python benchmarks/benchmark_line_sections.py --output ../line_sections.json --markdown ../line_sections.md

This is a measurement, not a gate; CI never runs it.
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.constants import c as C_LIGHT, mu_0
from scipy.special import ellipk

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _harness  # noqa: E402

_harness.checkout_imports("galerkin", "meshine")
from galerkin import capacitance_matrix, from_mesher  # noqa: E402
from meshine import Domain, generate  # noqa: E402

MM = 1e-3
FLOOR = 1e-4            # the smallest graded size, relative to the case's grading length L
ETA0 = mu_0*C_LIGHT


# -- cases ------------------------------------------------------------------------------------------

class Case:
    """A cross-section: build(size_fn, h) -> (galerkin Mesh, {conductor: node ids}, ground ids), the
    relative permittivity of each region, the singular points, alpha, and the length L of the grading."""


def _strip_nodes(mesh, y, x0, x1):
    p = mesh.nodes
    tol = 1e-9*MM
    return np.flatnonzero((np.abs(p[:, 1] - y) < tol) & (p[:, 0] >= x0 - tol) & (p[:, 0] <= x1 + tol))


def stripline():
    b, w, eps = 1.0*MM, 1.0*MM, 4.4
    half = w/2 + 6*b
    y = b/2

    def build(size_fn, h):
        d = Domain(size=h)
        d.add_region("lower", [(-half, 0), (half, 0), (half, y), (w/2, y), (-w/2, y), (-half, y)])
        d.add_region("upper", [(-half, y), (-w/2, y), (w/2, y), (half, y), (half, b), (-half, b)])
        mesh = from_mesher(generate(d, boundary_names="wall", size_fn=size_fn))
        return mesh, {"strip": _strip_nodes(mesh, y, -w/2, w/2)}, mesh.boundary["wall"]

    k = 1/math.cosh(math.pi*w/(2*b))
    kp = math.tanh(math.pi*w/(2*b))
    exact = ETA0/(4*math.sqrt(eps))*ellipk(k*k)/ellipk(kp*kp)
    return dict(name="stripline, zero thickness", build=build, eps={"lower": eps, "upper": eps},
                points=[(-w/2, y), (w/2, y)], alpha=0.5, length=b, exact={"Z0": exact, "eps_eff": eps},
                sizes=[0.4*MM, 0.2*MM, 0.1*MM, 0.05*MM], far=0.4*MM)


def _microstrip(thickness, pair):
    hs, w, s, eps = 0.2*MM, 0.36*MM, 0.2*MM, 4.4
    half, top = 1.5*MM, 1.2*MM
    strips = [(-s/2 - w, -s/2), (s/2, s/2 + w)] if pair else [(-w/2, w/2)]
    xs = sorted(x for strip in strips for x in strip)

    def build(size_fn, h):
        d = Domain(size=h)
        d.add_region("substrate", [(-half, 0), (half, 0), (half, hs)] + [(x, hs) for x in reversed(xs)] + [(-half, hs)])
        air = [(-half, hs)]
        for x0, x1 in strips:
            air += [(x0, hs), (x0, hs + thickness), (x1, hs + thickness), (x1, hs)] if thickness else [(x0, hs), (x1, hs)]
        air += [(half, hs), (half, top), (-half, top)]
        d.add_region("air", air)

        def name(p):
            x, yy = p
            for k, (x0, x1) in enumerate(strips):
                if x0 - 1e-12 <= x <= x1 + 1e-12 and hs - 1e-12 <= yy <= hs + thickness + 1e-12 and thickness:
                    return f"strip{k}"
            return "wall"
        mesh = from_mesher(generate(d, boundary_names=name, size_fn=size_fn))
        if thickness:
            conductors = {f"strip{k}": mesh.boundary[f"strip{k}"] for k in range(len(strips))}
        else:
            conductors = {f"strip{k}": _strip_nodes(mesh, hs, x0, x1) for k, (x0, x1) in enumerate(strips)}
        return mesh, conductors, mesh.boundary["wall"]

    points = [(x, hs) for x in xs] + ([(x, hs + thickness) for x in xs] if thickness else [])
    label = ("coupled microstrip pair" if pair else "microstrip") + (f", t = {thickness/MM*1e3:.0f} um" if thickness
                                                                     else ", zero thickness")
    return dict(name=label, build=build, eps={"substrate": eps, "air": 1.0}, points=points,
                alpha=2/3 if thickness else 0.5, length=hs, exact=None, pair=pair,
                sizes=[0.1*MM, 0.05*MM, 0.025*MM, 0.0125*MM], far=0.1*MM)


CASES = {"stripline": stripline, "microstrip": lambda: _microstrip(0.0, False),
         "microstrip_thick": lambda: _microstrip(35e-6, False), "coupled": lambda: _microstrip(0.0, True)}


# -- one solve ---------------------------------------------------------------------------------------

def _size_fn(case, h, order):
    mu = 1 - case["alpha"]/order
    L = case["length"]
    # where the graded size equals the distance; bounded at 1e-4 L, below which meshine cannot
    # separate the boundary points next to a strip edge (MeshingError at about 3 nm for L = 0.2 mm)
    floor = max(L*(h/L)**(1/(1 - mu)), FLOOR*L)
    pts = np.array(case["points"])

    def size(x, y):
        d = np.min(np.hypot(x[..., None] - pts[:, 0], y[..., None] - pts[:, 1]), axis=-1)
        return np.clip(h*(np.maximum(d, floor)/L)**mu, floor, h)
    return size


def _quantities(case, C, C0):
    if case.get("pair"):
        out = {}
        for mode, sign in (("even", 1), ("odd", -1)):
            c, c0 = C[0, 0] + sign*C[0, 1], C0[0, 0] + sign*C0[0, 1]
            out[f"Z0_{mode}"] = 1/(C_LIGHT*math.sqrt(c*c0))
            out[f"eps_eff_{mode}"] = c/c0
        return out
    return {"Z0": 1/(C_LIGHT*math.sqrt(C[0, 0]*C0[0, 0])), "eps_eff": C[0, 0]/C0[0, 0]}


def run(case, family, h, order):
    size_fn = _size_fn(case, h, order) if family == "graded" else None
    start = time.perf_counter()
    try:
        mesh, conductors, ground = case["build"](size_fn, h)
    except RuntimeError as exc:                         # meshine.MeshingError: reported, not fatal
        print(f"skipped {case['name']} {family} P{order} h={h}: {exc}".split("\n")[0], flush=True)
        return None
    t_mesh = time.perf_counter() - start
    air = {name: 1.0 for name in case["eps"]}
    start = time.perf_counter()
    C = capacitance_matrix(mesh, relative_permittivity=case["eps"], conductors=conductors, ground=ground,
                           element_order=order)
    C0 = capacitance_matrix(mesh, relative_permittivity=air, conductors=conductors, ground=ground,
                            element_order=order)
    t_solve = time.perf_counter() - start
    edges = np.unique(np.sort(np.concatenate([mesh.triangles[:, [0, 1]], mesh.triangles[:, [1, 2]],
                                              mesh.triangles[:, [2, 0]]]), axis=1), axis=0)
    dofs = len(mesh.nodes) + (len(edges) if order == 2 else 0)
    return dict(family=family, h=h, order=order, nodes=len(mesh.nodes), dofs=dofs, mesh_s=t_mesh,
                solve_s=t_solve, values=_quantities(case, np.asarray(C), np.asarray(C0)))


# -- study -------------------------------------------------------------------------------------------

def study(key, quick=False):
    case = CASES[key]()
    sizes = case["sizes"][:3] if quick else case["sizes"]
    rows = [run(case, family, h, order) for family in ("uniform", "graded") for order in (1, 2) for h in sizes]
    rows = [r for r in rows if r is not None]
    reference, uncertainty = case["exact"], None
    if reference is None:
        finer = run(case, "graded", sizes[-1]/2, 2)
        rows.append({**finer, "reference": True})
        reference = finer["values"]
        last = [r for r in rows if r["family"] == "graded" and r["order"] == 2 and r["h"] == sizes[-1]][0]
        uncertainty = {k: abs(last["values"][k]/v - 1) for k, v in reference.items()}
    for r in rows:
        r["error"] = {k: r["values"][k]/v - 1 for k, v in reference.items()}
    return dict(case=key, name=case["name"], reference=reference, reference_uncertainty=uncertainty,
                exact=case["exact"] is not None, rows=rows)


def _time_to(rows, quantity, target):
    """Solve seconds to reach |error| <= target, interpolated log-log between consecutive meshes."""
    pts = sorted((r["dofs"], abs(r["error"][quantity]), r["solve_s"]) for r in rows)
    for (n0, e0, t0), (n1, e1, t1) in zip(pts, pts[1:]):
        if e0 <= target:
            return t0
        if e1 <= target < e0 and e0 > 0 and e1 > 0:
            f = math.log(e0/target)/math.log(e0/e1)
            return math.exp(math.log(t0) + f*(math.log(t1) - math.log(t0)))
    return pts[0][2] if pts and pts[0][1] <= target else None


def _rate(rows, quantity):
    """-d log|error| / d log dofs over the last two meshes (twice it is the order in h)."""
    pts = sorted((r["dofs"], abs(r["error"][quantity])) for r in rows)[-2:]
    (n0, e0), (n1, e1) = pts
    return math.log(e0/e1)/math.log(n1/n0) if e0 > 0 and e1 > 0 else float("nan")


def markdown(report):
    machine, versions = report["machine"], report["libraries"]
    lines = [f"Commit `{report['source']['revision'][:12]}`"
             f"{' (dirty checkout)' if report['source']['checkout_dirty'] else ''}; {machine['cpu_model']}, "
             f"{machine['affinity_cpus']} CPUs; Python {machine['python'].split()[0]}; NumPy {versions['numpy']}, "
             f"SciPy {versions['scipy']}. Times are single runs.", ""]
    for result in report["results"]:
        quantity = "Z0_odd" if result["case"] == "coupled" else "Z0"
        lines += [f"### {result['name']}", ""]
        ref = result["reference"]
        source = "closed form" if result["exact"] else "finest graded P2 mesh"
        lines.append(f"Reference ({source}): " + ", ".join(f"{k} = {v:.6g}" for k, v in ref.items()) +
                     ("" if not result["reference_uncertainty"] else
                      "; its difference to the next finest graded P2 mesh: " +
                      ", ".join(f"{k} {v:.1e}" for k, v in result["reference_uncertainty"].items())) + ".")
        lines += ["", "| family | order | h (mm) | nodes | unknowns | mesh s | solve s | " +
                  " | ".join(f"{k} error" for k in ref) + " |",
                  "|---|---|---|---|---|---|---|" + "---|"*len(ref)]
        for r in result["rows"]:
            if r.get("reference"):
                continue
            lines.append(f"| {r['family']} | P{r['order']} | {r['h']/MM:.4g} | {r['nodes']} | {r['dofs']} | "
                         f"{r['mesh_s']:.2f} | {r['solve_s']:.2f} | " +
                         " | ".join(f"{r['error'][k]:+.2e}" for k in ref) + " |")
        lines += ["", f"| family | order | {quantity} rate in unknowns (h order = 2x) | solve s to 1e-3 | solve s to 1e-4 |",
                  "|---|---|---|---|---|"]
        for family in ("uniform", "graded"):
            for order in (1, 2):
                rows = [r for r in result["rows"] if r["family"] == family and r["order"] == order
                        and not r.get("reference")]
                t3, t4 = (_time_to(rows, quantity, t) for t in (1e-3, 1e-4))
                lines.append(f"| {family} | P{order} | {_rate(rows, quantity):.2f} | "
                             f"{'—' if t3 is None else f'{t3:.2f}'} | {'—' if t4 is None else f'{t4:.2f}'} |")
        lines.append("")
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cases", nargs="*", default=list(CASES), choices=list(CASES))
    parser.add_argument("--quick", action="store_true", help="three meshes per family (a smoke run)")
    parser.add_argument("--output", type=Path, help="JSON report")
    parser.add_argument("--markdown", type=Path, help="Markdown tables")
    args = parser.parse_args(argv)
    report = dict(source=_harness.source_identity(Path(__file__)), machine=_harness.machine_info(),
                  libraries=_harness.library_versions()[0], results=[])
    for key in args.cases:
        report["results"].append(study(key, args.quick))
        print(f"done {key}", flush=True)
        if args.output:
            args.output.write_text(json.dumps(report, indent=1, default=float))
    text = markdown(report)
    if args.markdown:
        args.markdown.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
