# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P2 with corner-graded meshes on the reference line sections, judged as pre-registered.

The registration (candidates, levels, alpha of each corner, criteria) is
benchmarks/p2_graded_sections_preregistration.md; the sections and their references are in
benchmarks/_reference_sections.py. The default mesh is sipi's ``CrossSection.mesh()`` solved
with ``line_parameters()``; a candidate keeps that mesh's domain, regions and conductor node
sets and replaces only its size function (by wrapping sipi.crosssection.generate for the
duration of one call; no library change), and is solved with galerkin.capacitance_matrix.

    python benchmarks/benchmark_p2_graded_sections.py --output ../p2_graded.json --markdown ../p2_graded.md

Options: --sections KEY ... (default all), --candidates NAME ... (default all), --speed-up PATH
(prefix a meshine checkout's src to time mesh generation with it, read only). A measurement,
not a gate; CI never runs it.
"""
import argparse
import contextlib
import json
import math
import statistics
import sys
import time
from pathlib import Path

import numpy as np
from scipy.constants import epsilon_0, mu_0

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
if "--speed-up" in sys.argv:                                  # before meshine is imported
    sys.path.insert(0, sys.argv[sys.argv.index("--speed-up") + 1])
import _harness  # noqa: E402

if "--speed-up" not in sys.argv:
    _harness.checkout_imports("galerkin", "meshine", "sipi")
import sipi.crosssection as crosssection  # noqa: E402
from galerkin import capacitance_matrix  # noqa: E402
from meshine import shapes  # noqa: E402

if not hasattr(shapes, "corner_graded"):
    # --speed-up with a meshine that predates the helper: take this checkout's corner_graded (pure NumPy;
    # it uses the domain only for its extent), so the sizes are the same and only meshing differs.
    import ast
    import types
    source = (HERE.parent/"packages/meshine/src/meshine/shapes.py").read_text()
    tree = ast.parse(source)
    keep = [n for n in tree.body if (isinstance(n, ast.FunctionDef) and n.name == "corner_graded")
            or (isinstance(n, ast.Assign) and any(getattr(t, "id", "") == "QHULL_SAFE_FRACTION" for t in n.targets))]
    namespace = {"np": np, "Domain": object}
    exec(compile(ast.Module(body=keep, type_ignores=[]), "shapes.py", "exec"), namespace)
    shapes = types.SimpleNamespace(corner_graded=namespace["corner_graded"],
                                   QHULL_SAFE_FRACTION=namespace["QHULL_SAFE_FRACTION"])
from sipi.quasistatic import LineParameters  # noqa: E402

from _reference_sections import SECTIONS, impedances  # noqa: E402

GRADE = 0.15
LEVELS = (4, 8, 16, 32)                       # h = f / level
DEFAULT_SCALES = (4, 2, 1)                    # P2-default: edge_size x scale
CANDIDATES = ("P2-graded", "P1-graded", "P2-default")


# -- geometry of a section -------------------------------------------------------------------

def smallest_feature(cs):
    """sipi's smallest feature (CrossSection._sizes before its / 100), for rectangular traces."""
    features = [lay.thickness for lay in cs.layers]
    features += [min(t.width, t.top_width or t.width) for t in cs.traces]
    for i, a in enumerate(cs.traces):
        for b in cs.traces[i + 1:]:
            features.append(max(a.x0 - b.x1, b.x0 - a.x1, a.y - b.y1, b.y - a.y1))
    return min(features)


def corners_and_alpha(cs):
    """Every trace corner with its registered alpha: 1/2 at a zero-thickness end and at a corner on a
    dielectric interface, 2/3 at a 90-degree metal corner inside one dielectric."""
    interfaces = np.asarray(cs.interfaces())
    eps = {lay.name: lay.eps_r for lay in cs.materials}
    points, alphas = [], []
    for t in cs.traces:
        for x, y in t.corners():
            if t.thickness == 0:
                alpha = 0.5
            else:
                on_interface = np.any(np.abs(interfaces - y) <= 1e-12*cs.height) and 0 < y < cs.height
                below, above = cs._layer_at(y - 1e-9*cs.height), cs._layer_at(y + 1e-9*cs.height)
                alpha = 0.5 if on_interface and eps[below.name] != eps[above.name] else 2/3
            points.append((x, y))
            alphas.append(alpha)
    return np.array(points), np.array(alphas)


@contextlib.contextmanager
def sized(size_for_domain):
    """Within the block, CrossSection.mesh() meshes with size_for_domain(domain) as its size_fn."""
    original = crosssection.generate

    def generate(domain, *args, size_fn=None, **kwargs):
        return original(domain, *args, size_fn=size_for_domain(domain), **kwargs)
    crosssection.generate = generate
    try:
        yield
    finally:
        crosssection.generate = original


def graded_size(cs, h, order, record):
    f = smallest_feature(cs)
    _, F = cs._sizes(None, None)
    points, alphas = corners_and_alpha(cs)
    mu_min = float(np.min(1 - alphas/order))
    length = f*(F/h)**(1/mu_min)

    def for_domain(domain):
        corner = shapes.corner_graded(F, points, length=length, alpha=alphas, order=order, domain=domain)
        # the helper's floors (its formula; this base has no .floor attribute yet)
        free = float(np.min(length*min(F/length, 1.0)**(1/np.maximum(alphas/order, 1e-12))))
        record.update(floor=max(free, shapes.QHULL_SAFE_FRACTION*domain.extent()), floor_without_bound=free,
                      extent=domain.extent())

        def size(x, y):
            x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
            d_trace = np.min(np.stack([t.distance(x, y) for t in cs.traces]), axis=0)
            return np.minimum(np.minimum(F, h + GRADE*d_trace), corner(x, y))
        return size
    return for_domain


# -- solves ------------------------------------------------------------------------------------

def solve(cs, meshed, order):
    by_name = {lay.name: lay.eps_r for lay in cs.materials}
    names = meshed.mesh.region_names
    table = {n: by_name[n] for n in names}
    air = {n: 1.0 for n in names}
    signals = {k: v for k, v in meshed.signals.items()}
    C = capacitance_matrix(meshed.mesh, relative_permittivity=table, conductors=signals, ground=meshed.ground,
                           element_order=order)
    C0 = capacitance_matrix(meshed.mesh, relative_permittivity=air, conductors=signals, ground=meshed.ground,
                            element_order=order)
    C, C0 = np.asarray(C), np.asarray(C0)
    params = LineParameters(names=tuple(signals), C=C, C0=C0, L=mu_0*epsilon_0*np.linalg.inv(C0),
                            C_loss=np.zeros_like(C0))
    return impedances(params)


def unknowns(mesh, order):
    if order == 1:
        return len(mesh.nodes)
    t = mesh.triangles
    edges = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    return len(mesh.nodes) + len(edges)


def min_edge(mesh):
    p, t = mesh.nodes, mesh.triangles
    return float(min(np.linalg.norm(p[t[:, i]] - p[t[:, j]], axis=1).min() for i, j in ((0, 1), (1, 2), (2, 0))))


def baseline(key):
    build, quantities, nodes, _ = SECTIONS[key]
    best = None
    for _ in range(2):
        cs = build()
        start = time.perf_counter()
        meshed = cs.mesh()
        t_mesh = time.perf_counter() - start
        start = time.perf_counter()
        values = impedances(meshed.line_parameters())
        t_solve = time.perf_counter() - start
        if best is None or t_mesh + t_solve < best["mesh_s"] + best["solve_s"]:
            best = dict(nodes=len(meshed.mesh.nodes), unknowns=len(meshed.mesh.nodes), mesh_s=t_mesh,
                        solve_s=t_solve, values=values)
    best["error_pct"] = {q: 100*(best["values"][q]/ref - 1) for q, (ref, _) in quantities.items()}
    best["section_check"] = (all(abs(best["error_pct"][q] - d) <= 0.005 for q, (_, d) in quantities.items())
                             and (nodes is None or best["nodes"] == nodes))
    return best


def candidate(key, name, level):
    build, quantities, _, _ = SECTIONS[key]
    cs = build()
    record = {}
    try:
        start = time.perf_counter()
        if name == "P2-default":
            edge, _ = cs._sizes(None, None)
            meshed, order = cs.mesh(edge_size=edge*level), 2
        else:
            order = 2 if name == "P2-graded" else 1
            with sized(graded_size(cs, smallest_feature(cs)/level, order, record)):
                meshed = cs.mesh()
        t_mesh = time.perf_counter() - start
        start = time.perf_counter()
        values = solve(cs, meshed, order)
        t_solve = time.perf_counter() - start
    except Exception as exc:                                         # criterion 4 counts it
        return dict(candidate=name, level=level, failed=f"{type(exc).__name__}: {str(exc)[:300]}")
    return dict(candidate=name, level=level, nodes=len(meshed.mesh.nodes), unknowns=unknowns(meshed.mesh, order),
                mesh_s=t_mesh, solve_s=t_solve, values=values, min_edge=min_edge(meshed.mesh), **record,
                error_pct={q: 100*(values[q]/ref - 1) for q, (ref, _) in quantities.items()})


def _child(key, name, level, connection):
    connection.send(candidate(key, name, level))
    connection.close()


def isolated_candidate(key, name, level):
    """candidate() in a child process: a child the system kills (out of memory) is a failed run."""
    import multiprocessing
    context = multiprocessing.get_context("fork")
    receive, send = context.Pipe(duplex=False)
    process = context.Process(target=_child, args=(key, name, level, send))
    process.start()
    send.close()
    try:
        result = receive.recv()
    except EOFError:
        result = None
    process.join()
    if result is None:
        return dict(candidate=name, level=level,
                    failed=f"process ended with exit code {process.exitcode} (signal 9: killed, out of memory)")
    return result


# -- verdict -----------------------------------------------------------------------------------

def judge(report, name, level):
    rows, checks = [], {}
    for key, entry in report["sections"].items():
        base = entry["baseline"]
        if not base["section_check"]:
            continue
        row = next((r for r in entry["candidates"] if r["candidate"] == name and r["level"] == level), None)
        if row is None:
            continue
        rows.append((key, base, row))
    failed = [k for k, _, r in rows if "failed" in r]
    ok = [(k, b, r) for k, b, r in rows if "failed" not in r]
    c1 = all(abs(e) <= 0.10 for k, b, r in ok if SECTIONS[k][3] for e in r["error_pct"].values())
    c2 = all(abs(r["error_pct"][q]) <= abs(b["error_pct"][q]) + 0.02 for k, b, r in ok for q in r["error_pct"])
    unknown_ratio = [r["unknowns"]/b["unknowns"] for k, b, r in ok]
    node_ratio = [r["nodes"]/b["nodes"] for k, b, r in ok]
    time_ratio = [(r["mesh_s"] + r["solve_s"])/(b["mesh_s"] + b["solve_s"]) for k, b, r in ok]
    c3 = bool(ok) and (statistics.median(unknown_ratio) <= 1.6 and max(unknown_ratio) <= 2.0
                       and statistics.median(time_ratio) <= 1.5 and max(time_ratio) <= 2.0)
    c4 = not failed
    worst_thick = max((abs(e) for k, b, r in ok if SECTIONS[k][3] for e in r["error_pct"].values()), default=float("nan"))
    worst_thin = max((abs(e) for k, b, r in ok if not SECTIONS[k][3] for e in r["error_pct"].values()), default=float("nan"))
    return dict(candidate=name, level=level, sections=len(rows), failed=failed, c1=c1, c2=c2, c3=c3, c4=c4,
                passes=c1 and c2 and c3 and c4 and len(rows) > 0, worst_finite_pct=worst_thick,
                worst_zero_pct=worst_thin,
                unknowns_median=statistics.median(unknown_ratio) if ok else None,
                unknowns_max=max(unknown_ratio) if ok else None,
                nodes_median=statistics.median(node_ratio) if ok else None,
                time_median=statistics.median(time_ratio) if ok else None,
                time_max=max(time_ratio) if ok else None)


def settings():
    for name in CANDIDATES:
        for level in (DEFAULT_SCALES if name == "P2-default" else LEVELS):
            yield name, level


def markdown(report):
    src, machine = report["source"], report["machine"]
    out = [f"Run of commit `{src['revision'][:12]}`{' (dirty checkout)' if src['checkout_dirty'] else ''}; "
           f"{machine['cpu_model']}, {machine['affinity_cpus']} CPUs; Python {machine['python'].split()[0]}; "
           f"NumPy {report['libraries']['numpy']}, SciPy {report['libraries']['scipy']}"
           + (f"; meshine from `{report['speed_up']}`" if report.get("speed_up") else "") + ".", "",
           "### Section check (default mesh against the independent study)", "",
           "| section | nodes | study nodes | quantity: default error % (study) | check | mesh s | solve s |",
           "|---|---|---|---|---|---|---|"]
    for key, entry in report["sections"].items():
        b = entry["baseline"]
        study_nodes = SECTIONS[key][2]
        q = "; ".join(f"{k} {v:+.4f} ({SECTIONS[key][1][k][1]:+.3f})" for k, v in b["error_pct"].items())
        out.append(f"| {key} | {b['nodes']} | {study_nodes or '—'} | {q} | {'pass' if b['section_check'] else 'FAIL'} | "
                   f"{b['mesh_s']:.2f} | {b['solve_s']:.2f} |")
    out += ["", "### Verdict per setting", "",
            "| candidate | level | sections | worst finite % | worst zero % | (1) ≤ 0.10 % | (2) ≤ default + 0.02 | "
            "unknowns median / max | nodes median | time median / max | (3) cost | (4) no failure | passes |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for v in report["verdicts"]:
        def f(x, p=2):
            return "—" if x is None else f"{x:.{p}f}"
        out.append(f"| {v['candidate']} | {v['level']} | {v['sections']} | {f(v['worst_finite_pct'], 3)} | "
                   f"{f(v['worst_zero_pct'], 3)} | {'yes' if v['c1'] else 'no'} | {'yes' if v['c2'] else 'no'} | "
                   f"{f(v['unknowns_median'])} / {f(v['unknowns_max'])} | {f(v['nodes_median'])} | "
                   f"{f(v['time_median'])} / {f(v['time_max'])} | {'yes' if v['c3'] else 'no'} | "
                   f"{'yes' if v['c4'] else 'no: ' + ', '.join(v['failed'])} | {'**yes**' if v['passes'] else 'no'} |")
    out += ["", "### Every run", "",
            "| section | candidate | level | nodes | unknowns | mesh s | solve s | errors % | min edge m | floor m (unbounded) |",
            "|---|---|---|---|---|---|---|---|---|---|"]
    for key, entry in report["sections"].items():
        for r in entry["candidates"]:
            if "failed" in r:
                out.append(f"| {key} | {r['candidate']} | {r['level']} | failed: {r['failed']} |||||||")
                continue
            errs = "; ".join(f"{k} {v:+.4f}" for k, v in r["error_pct"].items())
            floor = (f"{r['floor']:.3g} ({r['floor_without_bound']:.3g})" if "floor" in r else "—")
            out.append(f"| {key} | {r['candidate']} | {r['level']} | {r['nodes']} | {r['unknowns']} | {r['mesh_s']:.2f} | "
                       f"{r['solve_s']:.2f} | {errs} | {r['min_edge']:.3g} | {floor} |")
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--sections", nargs="*", default=list(SECTIONS), choices=list(SECTIONS))
    parser.add_argument("--candidates", nargs="*", default=list(CANDIDATES), choices=list(CANDIDATES))
    parser.add_argument("--speed-up", help="a meshine src directory to import first (read only)")
    parser.add_argument("--levels", nargs="*", type=int, help="only these levels (or edge_size scales)")
    parser.add_argument("--isolate", action="store_true", help="each candidate run in a child process")
    parser.add_argument("--merge", nargs="*", type=Path,
                        help="judge the union of these JSON reports (in section order) instead of running")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--markdown", type=Path)
    args = parser.parse_args()
    if args.merge:
        parts = [json.loads(p.read_text()) for p in args.merge]
        report = dict(parts[0], sections={}, verdicts=[], merged=[str(p) for p in args.merge],
                      runs=[dict(source=p["source"], sections=list(p["sections"])) for p in parts])
        found = {k: v for p in parts for k, v in p["sections"].items()}
        report["sections"] = {k: found[k] for k in SECTIONS if k in found}
        args.sections = []
    else:
        report = dict(source=_harness.source_identity(Path(__file__)), machine=_harness.machine_info(),
                      libraries=_harness.library_versions()[0], speed_up=args.speed_up, sections={}, verdicts=[])
    for key in args.sections:
        entry = dict(baseline=baseline(key), candidates=[])
        for name, level in settings():
            if name in args.candidates and (not args.levels or level in args.levels):
                run = isolated_candidate if args.isolate else candidate
                entry["candidates"].append(run(key, name, level))
        report["sections"][key] = entry
        print(f"done {key}", flush=True)
        if args.output:
            args.output.write_text(json.dumps(report, indent=1, default=float))
    report["verdicts"] = [judge(report, name, level) for name, level in settings()
                          if name in args.candidates and (not args.levels or level in args.levels)]
    if args.output:
        args.output.write_text(json.dumps(report, indent=1, default=float))
    text = markdown(report)
    if args.markdown:
        args.markdown.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
