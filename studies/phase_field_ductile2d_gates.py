# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered brittle-ductile phase-field runs that are too long for CI (docs/packages/galerkin/phase_field_ductile2d.md).

Each case appends one JSON line to --out with the command, the date, the versions, the wall time and its numbers;
it asserts nothing (the gates and their verdicts are on the docs page). Run from the repository root, one thread:

    OPENBLAS_NUM_THREADS=1 python studies/phase_field_ductile2d_gates.py cost --out runs.jsonl
        one step of the edge-cracked plate (G4 mesh, l/a = 0.05) to --factor U_c from zero, brittle and ductile;
        --profile prints each one's cProfile (cumulative)
    ... d4 [--model AT1] [--brittle-factor 0.968] [--cells 4]   ductile delay of initiation (D4, D7)
    ... d5 precheck|brittle|ductile|brittle-branch [--model AT1] [--sigma-y PA]   the double-edge-notched plate (D5)
    ... d6 [--model AT1] [--cells 2 4 8] [--ell-over-a 0.05] [--brittle-factor F]   the load-displacement curve of D4
        per mesh (D6); amendment 2 runs --cells 4 8 16 --ell-over-a 0.2 --brittle-factor 1
"""
import argparse
import cProfile
import io
import json
import pstats
import platform
import sys
import time
import warnings

import numpy as np
import scipy

sys.path[:0] = ["tests/galerkin", "tests/_support"]

import phase_field_cases as cases  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402
from galerkin.phase_field_ductile2d import solve_phase_field_ductile_2d  # noqa: E402
from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d  # noqa: E402
from phase_field_meshes import E, GC, NU, crack_tip_x, graded, nodes_on, tensor_mesh  # noqa: E402

E_PRIME = E / (1 - NU ** 2)
HARD = E / 100
#: the brittle onsets of G4 at l/a = 0.05, no split, the same scheme (docs/packages/galerkin/phase_field_fracture2d.md)
BRITTLE_ONSET = {"AT1": 0.968, "AT2": 0.966}


def _solve(mesh, ell, **kw):
    base = dict(youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC, length_scale=ell,
                **cases.GATE_SCHEME)
    base.update(kw)
    if base.get("yield_stress", "brittle") == "brittle":
        base.pop("yield_stress", None)
        base.pop("isotropic_hardening_modulus", None)
        return solve_phase_field_fracture_2d(mesh, plane="strain", **base)
    return solve_phase_field_ductile_2d(mesh, **base)


class DuctilePath:
    """Load steps of a path, one solve per step, chained through the damage and the plastic state; the energies
    (elastic, plastic, fracture) and the external work by the trapezoidal rule over the steps."""

    def __init__(self, mesh, ell, held_damage, **kw):
        self.mesh, self.ell, self.held, self.kw = mesh, ell, held_damage, kw
        start = _solve(mesh, ell, prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0}, load_factors=[0.0],
                       prescribed_damage=held_damage, **{k: v for k, v in kw.items()
                                                         if k not in ("yield_stress", "isotropic_hardening_modulus")})
        self.damage = start.damage.copy()
        self.u = np.zeros((len(mesh.nodes), 2))
        self.force = np.zeros((len(mesh.nodes), 2))
        self.eps_p = np.zeros((len(mesh.triangles), 3, 3))
        self.p = np.zeros(len(mesh.triangles))
        self.fracture0 = float(start.fracture_energy_per_depth[-1])
        self.work, self.history = 0.0, []
        self.ductile = kw.get("yield_stress", "brittle") != "brittle"

    def save(self):
        return (self.damage.copy(), self.u.copy(), self.force.copy(), self.eps_p.copy(), self.p.copy(), self.work,
                len(self.history))

    def restore(self, saved):
        self.damage, self.u, self.force, self.eps_p, self.p, self.work = saved[:6]
        del self.history[saved[6]:]

    def step(self, prescribed):
        extra = dict(initial_plastic_strain=self.eps_p, initial_equivalent_plastic_strain=self.p,
                     initial_displacement=self.u) if self.ductile else {}
        start = time.perf_counter()
        r = _solve(self.mesh, self.ell, prescribed_displacement=prescribed, load_factors=[1.0],
                   prescribed_damage=self.held, initial_damage=self.damage, **self.kw, **extra)
        wall = time.perf_counter() - start
        force = r.reaction_force_per_depth_history[-1]
        self.work += 0.5 * float(np.sum((force + self.force) * (r.displacement - self.u)))
        self.u, self.force, self.damage = r.displacement.copy(), force.copy(), r.damage.copy()
        plastic = 0.0
        if self.ductile:
            self.eps_p, self.p = r.plastic_strain.copy(), r.accumulated_plastic_strain.copy()
            plastic = float(r.plastic_energy_per_depth[-1])
        entry = dict(elastic=float(r.strain_energy_per_depth[-1]), plastic=plastic,
                     fracture=float(r.fracture_energy_per_depth[-1]), work=self.work, damage=self.damage, force=force,
                     iterations=int(r.staggered_iterations[-1]), damage_change=float(r.staggered_damage_change[-1]),
                     wall=wall, p=self.p.copy())
        self.history.append(entry)
        return entry

    def balance(self, entry):
        return abs(entry["elastic"] + entry["plastic"] + entry["fracture"] - self.fracture0 - entry["work"]) / max(
            entry["work"], 1e-300)


# ------------------------------------------------------------------------------------------------ the G4 plate
def plate(ell, cells=4):
    c = ell / cells
    xs = graded(0.0, 1.0, 0.0, 1.0, c, c)
    ys = graded(-1.0, 1.0, -6 * ell, 6 * ell + c, c, 0.05)
    mesh = tensor_mesh(xs, ys)
    crack = np.concatenate([nodes_on(mesh, 1, 0.0, hi=cases.PLATE_A, scale=ell),
                            nodes_on(mesh, 1, c, hi=cases.PLATE_A, scale=ell)])
    return mesh, c, {int(n): 1.0 for n in crack}


def irwin_yield_stress(toughness, onset):
    """sigma_y with the plane-strain Irwin plastic zone r_p = (K / sigma_y)^2 / (6 pi) = a / 10 at the brittle onset,
    K = onset sqrt(E' Gc_eff)."""
    k_one = onset * np.sqrt(E_PRIME * GC * toughness)
    return float(k_one / np.sqrt(6 * np.pi * cases.PLATE_A / 10)), float(k_one)


def plastic_zone(mesh, p, c):
    """The plastic zone at the tip (a, c/2): the largest distance from it of a yielded triangle's centroid, and its
    extent ahead of the tip along the crack line (|y - c/2| <= 2 c)."""
    centre = mesh.nodes[mesh.triangles].mean(axis=1)
    rel = centre - [cases.PLATE_A, c / 2]
    yielded = p > 0
    if not yielded.any():
        return 0.0, 0.0
    ahead = yielded & (np.abs(rel[:, 1]) <= 2 * c) & (rel[:, 0] > 0)
    return float(np.hypot(*rel[yielded].T).max()), float(rel[ahead, 0].max()) if ahead.any() else 0.0


def _initiation(path, ell, c, u_c, mesh, on_step=None, top=4.0, extra=()):
    def load(s):
        return {("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): s * u_c}

    def grown(entry):
        return crack_tip_x(mesh, entry["damage"], (0.0, c), scale=ell) >= cases.PLATE_A + 2 * ell

    probes, balance = [], []
    low, high = 0.0, None
    for s in sorted(set(np.round(list(np.arange(0.1, 0.81, 0.1)) + list(np.arange(0.82, top, 0.02)), 12)) | set(extra)):
        saved = path.save()
        entry = path.step(load(s))
        probes.append((float(s), entry["iterations"], entry["damage_change"], bool(grown(entry)), entry["wall"]))
        print(probes[-1], flush=True)
        if grown(entry):
            high = s
            path.restore(saved)
            break
        if on_step:
            on_step(s, entry)
        low = s
        balance.append(path.balance(entry))
    if high is None:
        return None, np.array(balance), probes
    while (high - low) > 1e-3 * high:
        mid = (low + high) / 2
        saved = path.save()
        entry = path.step(load(mid))
        probes.append((float(mid), entry["iterations"], entry["damage_change"], bool(grown(entry)), entry["wall"]))
        print(probes[-1], flush=True)
        if grown(entry):
            high = mid
            path.restore(saved)
        else:
            low = mid
            balance.append(path.balance(entry))
    return high, np.array(balance), probes


def d4(args):
    ell = 0.05 * cases.PLATE_A
    tough = 1 + cases.g2b_run(args.model, 4)["excess"]
    u_c, j = cases.griffith_displacement(ell, tough)
    brittle = args.brittle_factor or BRITTLE_ONSET[args.model]
    sigma_y, k_one = irwin_yield_stress(tough, brittle)
    mesh, c, held = plate(ell, args.cells)
    path = DuctilePath(mesh, ell, held, model=args.model, yield_stress=sigma_y, isotropic_hardening_modulus=HARD,
                       staggered_iteration_limit=20000)
    zone = {}

    def on_step(s, entry):
        if not zone and abs(s - brittle) <= 1e-12:
            zone.update(factor=float(s), radius=plastic_zone(mesh, entry["p"], c)[0],
                        ahead=plastic_zone(mesh, entry["p"], c)[1])

    factor, balance, probes = _initiation(path, ell, c, u_c, mesh, on_step, extra=(brittle,))
    return dict(toughness=tough, griffith_displacement=u_c, yield_stress=sigma_y, k_at_brittle_onset=k_one,
                irwin_zone=cases.PLATE_A / 10, brittle_factor=brittle, initiation_factor=factor,
                delay_ratio=None if factor is None else factor / brittle, plastic_zone_at_brittle_onset=zone,
                balance_max=float(balance.max()) if len(balance) else None, probes=probes,
                triangles=len(mesh.triangles), iterations=int(sum(p[1] for p in probes)),
                wall=float(sum(p[4] for p in probes)))


def d6(args):
    ell = args.ell_over_a * cases.PLATE_A
    tough = 1 + cases.g2b_run(args.model, 4)["excess"]
    u_c, _ = cases.griffith_displacement(ell, tough)
    sigma_y, _ = irwin_yield_stress(tough, args.brittle_factor or BRITTLE_ONSET[args.model])
    out = {}
    for cells in args.cells:
        mesh, c, held = plate(ell, cells)
        path = DuctilePath(mesh, ell, held, model=args.model, yield_stress=sigma_y, isotropic_hardening_modulus=HARD,
                           staggered_iteration_limit=20000)
        top = mesh.boundary["top"]
        curve = []
        for s in list(np.arange(0.1, 0.81, 0.1)) + list(np.arange(0.85, 4.0, 0.05)):
            entry = path.step({("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): s * u_c})
            curve.append((float(s), float(entry["force"][top, 1].sum()), entry["iterations"], entry["wall"]))
            print(cells, curve[-1], flush=True)
            peak = max(f for _, f, _, _ in curve)
            if curve[-1][1] < 0.5 * peak:
                break
        k = int(np.argmax([f for _, f, _, _ in curve]))
        out[cells] = dict(triangles=len(mesh.triangles), peak=curve[k][1], peak_factor=curve[k][0], curve=curve,
                          iterations=int(sum(c[2] for c in curve)), wall=float(sum(c[3] for c in curve)))
    peaks = [out[cells]["peak"] for cells in args.cells]
    diffs = np.abs(np.diff(peaks))
    return dict(yield_stress=sigma_y, griffith_displacement=u_c, toughness=tough, runs=out, peaks=peaks, differences=diffs.tolist(),
                ratio=float(diffs[0] / diffs[1]) if len(diffs) == 2 and diffs[1] > 0 else None)


# ------------------------------------------------------------------------------------------------ D5
def _graded_axis(fine_end, end, fine, coarse, ratio=1.15):
    pts = list(np.arange(0.0, fine_end + fine / 2, fine))
    h, x = fine, pts[-1]
    while x < end - 1e-12 * end:
        h = min(h * ratio, coarse)
        x = end if end - (x + h) < 0.5 * h else x + h
        pts.append(x)
    return np.array(pts)


def crossed_mesh(xs, ys):
    """Four triangles per cell of the grid xs x ys, the diagonals crossing at a centre node (Nagtegaal, Parks and
    Rice 1974); tags left, right, bottom, top."""
    nx, ny = len(xs) - 1, len(ys) - 1
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    corners = np.column_stack([X.ravel(), Y.ravel()])
    cx, cy = np.meshgrid((xs[:-1] + xs[1:]) / 2, (ys[:-1] + ys[1:]) / 2, indexing="xy")
    nodes = np.vstack([corners, np.column_stack([cx.ravel(), cy.ravel()])])
    base = len(corners)

    def nid(i, j):
        return j * (nx + 1) + i

    tris = []
    for j in range(ny):
        for i in range(nx):
            a, b, cc, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            m = base + j * nx + i
            tris += [[a, b, m], [b, cc, m], [cc, d, m], [d, a, m]]
    sides = {"left": [nid(0, j) for j in range(ny + 1)], "right": [nid(nx, j) for j in range(ny + 1)],
             "bottom": [nid(i, 0) for i in range(nx + 1)], "top": [nid(i, ny) for i in range(nx + 1)]}
    return Mesh(nodes, np.array(tris), {k: np.array(v) for k, v in sides.items()},
                {k: np.array([[v[m], v[m + 1]] for m in range(len(v) - 1)]) for k, v in sides.items()})


def dent_case(ell=1e-3, b_over_l=40, w_over_b=6, ratio=1.15):
    """A quarter of the double-edge-notched plate (symmetric about x = 0 and y = 0): ligament b, width W = 6 b,
    height W; the notch on y = 0 from x = b/2 to W/2. Cells l/4 on x <= b/2 + 4 l, y <= 4 l, graded outside."""
    b = b_over_l * ell
    w = w_over_b * b
    fine = ell / 4
    xs = _graded_axis(b / 2 + 4 * ell, w / 2, fine, w / 40, ratio)
    ys = _graded_axis(4 * ell, w / 2, fine, w / 40, ratio)
    mesh = crossed_mesh(xs, ys)
    p = mesh.nodes
    on_line = np.isclose(p[:, 1], 0.0, atol=1e-9 * ell)
    ligament = np.flatnonzero(on_line & (p[:, 0] <= b / 2 + 1e-9 * ell))
    notch = np.flatnonzero(on_line & (p[:, 0] >= b / 2 - 1e-9 * ell))
    return mesh, b, w, ligament, notch


def limit_load(sigma_y, b):
    """The plane-strain Prandtl limit load of deep sharp double edge notches, per metre of depth: 2 k b (1 + pi/2),
    k = sigma_y / sqrt(3)."""
    return 2 / np.sqrt(3) * (1 + np.pi / 2) * sigma_y * b


def _dent_run(mode, model, sigma_y, steps, total, held=True, ell=1e-3, stop_below=None, gc=GC):
    mesh, b, w, ligament, notch = dent_case(ell)
    supports = {(int(n), 0): 0.0 for n in mesh.boundary["left"]}
    supports.update({(int(n), 1): 0.0 for n in ligament})
    supports[("top", 1)] = total
    kw = dict(model=model, critical_energy_release_rate=gc, staggered_iteration_limit=20000)
    if mode != "brittle":
        kw.update(yield_stress=sigma_y, isotropic_hardening_modulus=0.0)
    damage = {int(n): 1.0 for n in notch} if held else None
    top = mesh.boundary["top"]
    factors = np.arange(1, steps + 1) / steps
    curve, d, eps_p, p, u, wall, iterations = [], None, None, None, None, 0.0, 0
    chunk = 5
    for first in range(0, steps, chunk):
        part = list(factors[first:first + chunk])
        extra = {}
        if mode != "brittle" and eps_p is not None:
            extra = dict(initial_plastic_strain=eps_p, initial_equivalent_plastic_strain=p, initial_displacement=u)
        start = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            r = _solve(mesh, ell, prescribed_displacement=supports, load_factors=part, prescribed_damage=damage,
                       initial_damage=d, **kw, **extra)
        wall += time.perf_counter() - start
        iterations += int(r.staggered_iterations.sum())
        d, u = r.damage.copy(), r.displacement.copy()
        if mode != "brittle":
            eps_p, p = r.plastic_strain.copy(), r.accumulated_plastic_strain.copy()
        for k, s in enumerate(part):
            curve.append((float(s * total), 2 * float(r.reaction_force_per_depth_history[k][top, 1].sum()),
                          int(r.staggered_iterations[k]), float(r.damage_history[k].max())))
        print(curve[-1], round(wall), flush=True)
        peak = max(c[1] for c in curve)
        if stop_below is not None and curve[-1][1] < stop_below * peak:
            break
    forces = np.array([c[1] for c in curve])
    k = int(np.argmax(forces))
    return dict(triangles=len(mesh.triangles), ligament=b, width=w, peak=float(forces[k]),
                peak_displacement=curve[k][0], last_over_peak=float(forces[-1] / forces[k]), curve=curve, wall=wall,
                iterations=iterations, steps=len(curve))


def d5(args):
    ell = 1e-3
    mesh, b, w, _, _ = dent_case(ell)
    height = w / 2
    if args.stage == "precheck":
        sigma_y = args.sigma_y or 1e8
        total = (args.total or 60) * sigma_y / E_PRIME * height
        run = _dent_run("ductile", "AT1", sigma_y, args.steps or 240, total, held=False, gc=1e12)
        return dict(sigma_y=sigma_y, limit_load=limit_load(sigma_y, b), peak_over_limit=run["peak"] / limit_load(
            sigma_y, b), run=run)
    if args.stage == "brittle":
        total = 3 * 1.25e8 / E_PRIME * height
        run = _dent_run("brittle", args.model, None, 120, total, stop_below=0.3)
        return dict(run=run, peak=run["peak"], sigma_y_ductile=0.6 * run["peak"] / limit_load(1.0, b),
                    sigma_y_brittle=2.0 * run["peak"] / limit_load(1.0, b))
    sigma_y = args.sigma_y
    total = (args.total or 12) * sigma_y / E_PRIME * height
    mode = "ductile"
    run = _dent_run(mode, args.model, sigma_y, args.steps or 120, total, stop_below=0.3)
    return dict(sigma_y=sigma_y, limit_load=limit_load(sigma_y, b), peak_over_limit=run["peak"] / limit_load(
        sigma_y, b), run=run)


def cost(args):
    ell = 0.05 * cases.PLATE_A
    tough = 1 + cases.g2b_run(args.model, 4)["excess"]
    u_c, _ = cases.griffith_displacement(ell, tough)
    sigma_y, _ = irwin_yield_stress(tough, BRITTLE_ONSET[args.model])
    mesh, c, held = plate(ell, 4)
    out = {}
    for name, extra in (("brittle", {}), ("ductile", dict(yield_stress=sigma_y, isotropic_hardening_modulus=HARD))):
        profile = cProfile.Profile() if args.profile else None
        if profile:
            profile.enable()
        start = time.perf_counter()
        r = _solve(mesh, ell, model=args.model, prescribed_displacement={
            ("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): args.factor * u_c}, load_factors=[1.0],
            prescribed_damage=held, staggered_iteration_limit=20000, **extra)
        wall = time.perf_counter() - start
        if profile:
            profile.disable()
            text = io.StringIO()
            pstats.Stats(profile, stream=text).sort_stats("cumulative").print_stats(40)
            print(text.getvalue(), flush=True)
        out[name] = dict(triangles=len(mesh.triangles), iterations=int(r.staggered_iterations[-1]), wall=wall,
                         per_iteration=wall / int(r.staggered_iterations[-1]))
        print(name, out[name], flush=True)
    out["ratio_per_iteration"] = out["ductile"]["per_iteration"] / out["brittle"]["per_iteration"]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("case", choices=["cost", "d4", "d5", "d6"])
    parser.add_argument("stage", nargs="?", default=None)
    parser.add_argument("--out", required=True)
    parser.add_argument("--model", default="AT1")
    parser.add_argument("--cells", type=int, nargs="+", default=None)
    parser.add_argument("--brittle-factor", type=float, default=None)
    parser.add_argument("--sigma-y", type=float, default=None)
    parser.add_argument("--total", type=float, default=None)
    parser.add_argument("--steps", type=int, default=None)
    parser.add_argument("--factor", type=float, default=0.5)
    parser.add_argument("--ell-over-a", type=float, default=0.05)
    parser.add_argument("--profile", action="store_true")
    args = parser.parse_args()
    if args.cells is None:
        args.cells = [2, 4, 8] if args.case == "d6" else 4
    if args.case == "d4" and isinstance(args.cells, list):
        args.cells = args.cells[0]
    start = time.time()
    numbers = {"cost": cost, "d4": d4, "d5": d5, "d6": d6}[args.case](args)
    record = dict(case=args.case, stage=args.stage, command=" ".join(sys.argv),
                  date=time.strftime("%Y-%m-%d", time.gmtime()), python=platform.python_version(),
                  numpy=np.__version__, scipy=scipy.__version__, wall_time_s=round(time.time() - start, 1),
                  numbers=numbers)
    with open(args.out, "a", encoding="utf-8") as f:
        f.write(json.dumps(record, default=float) + "\n")


if __name__ == "__main__":
    main()
