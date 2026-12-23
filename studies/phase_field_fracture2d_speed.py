# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Staggered schemes of galerkin.phase_field_fracture2d against a tight reference (docs/packages/galerkin/
phase_field_fracture2d.md, "Cost and practical size").

Each case solves the same problem with plain alternate minimisation at the previous default tolerances
(damage_tolerance 1e-4, energy_tolerance 1e-8), with the same
scheme at damage_tolerance 1e-7 and energy_tolerance 1e-12 (the reference), and with each faster scheme at those
tolerances; it records the staggered iterations, displacement solves, wall time and, against the
reference, the energy, the reaction, the crack tip and the damage (L2, lumped mass). One JSON line per case to
--out; it asserts nothing. Run from the repository root, one thread:

    OPENBLAS_NUM_THREADS=1 python studies/phase_field_fracture2d_speed.py plate --cells 112 --out speed.jsonl
    ... g2b [--cells 4] [--model AT2]          the opening bar, 200 load steps (stable growth)
    ... plate [--cells 112] [--displacement 4e-4]   one load step of the edge-cracked plate (uniform mesh)
    ... onset [--ell-over-a 0.1] [--factor 0.9]     the G4 plate in one step to factor * U_c
    ... tolerances [--target g2b|onset] [--schemes alternate over-relaxed]
        the previous stopping rule against damage_tolerance 1e-4, 1e-5, 1e-6 (energy_tolerance 1e-8 and scaled)
    ... defaults [--target g2b|onset]   the previous default (alternate, 1e-4) against alternate and over-relaxed
        at damage_tolerance 1e-5 (the default)
"""
import argparse
import json
import platform
import sys
import time
import warnings

import numpy as np
import scipy

sys.path[:0] = ["tests/galerkin", "tests/_support"]

import phase_field_cases as cases  # noqa: E402
from galerkin import phase_field_fracture2d as pf  # noqa: E402
from phase_field_meshes import E, GC, NU, crack_tip_x, nodes_on, tensor_mesh  # noqa: E402

REFERENCE = dict(damage_tolerance=1e-7, energy_tolerance=1e-12)
#: the stopping rule before over-relaxation became the default (damage_tolerance 1e-4, energy_tolerance 1e-8)
PREVIOUS = dict(damage_tolerance=1e-4, energy_tolerance=1e-8)
#: the default pairs compared by the "defaults" case: (row name, scheme, tolerances)
DEFAULT_ROWS = [("alternate 1e-4 (previous default)", "alternate", PREVIOUS),
                ("alternate 1e-5", "alternate", dict(damage_tolerance=1e-5, energy_tolerance=1e-8)),
                ("over-relaxed 1e-5 (default)", "over-relaxed", dict(damage_tolerance=1e-5, energy_tolerance=1e-8))]
LIMIT = 200_000


def _lumped(mesh):
    q = mesh.nodes[mesh.triangles]
    area = 0.5 * np.abs((q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1])
                        - (q[:, 2, 0] - q[:, 0, 0]) * (q[:, 1, 1] - q[:, 0, 1]))
    w = np.zeros(len(mesh.nodes))
    np.add.at(w, mesh.triangles.ravel(), np.repeat(area / 3, 3))
    return w


def _run(mesh, kw, scheme, tolerances):
    start = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", pf.PhaseFieldResolutionWarning)
        r = pf.solve_phase_field_fracture_2d(mesh, staggered_scheme=scheme, staggered_iteration_limit=LIMIT,
                                             **tolerances, **kw)
    return r, time.perf_counter() - start, dict(pf._SCHEME_STATS)


TOLERANCES = [(1e-4, 1e-8), (1e-5, 1e-8), (1e-6, 1e-8), (1e-5, 1e-10), (1e-6, 1e-12)]


def _compare(mesh, kw, top, tip_rows, ell, schemes, sweep=False):
    weight = _lumped(mesh)
    runs = {"reference": _run(mesh, kw, "alternate", REFERENCE)}
    if sweep:
        for scheme in schemes:
            for dtol, etol in TOLERANCES:
                runs[f"{scheme} {dtol:g} {etol:g}"] = _run(mesh, kw, scheme, dict(damage_tolerance=dtol,
                                                                                  energy_tolerance=etol))
            # exploratory: the default tolerances with the stop on the estimated remaining error
            pf._STOP_RULE = "estimate"
            try:
                runs[f"{scheme} estimate 0.0001 1e-08"] = _run(mesh, kw, scheme, PREVIOUS)
            finally:
                pf._STOP_RULE = "change"
    elif schemes == "defaults":
        for name, scheme, tolerances in DEFAULT_ROWS:
            runs[name] = _run(mesh, kw, scheme, tolerances)
    else:
        runs["alternate"] = _run(mesh, kw, "alternate", PREVIOUS)
        for scheme in schemes:
            runs[scheme] = _run(mesh, kw, scheme, PREVIOUS)
    ref = runs["reference"][0]

    def series(r):
        energy = r.strain_energy_per_depth + r.fracture_energy_per_depth
        reaction = np.array([h[top, 1].sum() for h in r.reaction_force_per_depth_history])
        tips = np.array([crack_tip_x(mesh, d, tip_rows, scale=ell) for d in r.damage_history])
        return energy, reaction, tips

    e0, f0, t0 = series(ref)
    out = {}
    for name, (r, wall, stats) in runs.items():
        e, f, t = series(r)
        l2 = [np.sqrt(weight @ (d - dr) ** 2) / max(np.sqrt(weight @ dr ** 2), 1e-300)
              for d, dr in zip(r.damage_history, ref.damage_history)]
        out[name] = dict(wall_s=wall, staggered_iterations=int(r.staggered_iterations.sum()),
                         largest_step_iterations=int(r.staggered_iterations.max()), stats=stats,
                         energy_rel=float(np.max(np.abs(e - e0) / np.maximum(np.abs(e0), 1e-300))),
                         final_energy_signed_rel=float((e[-1] - e0[-1]) / max(abs(e0[-1]), 1e-300)),
                         final_tip_over_l=float(t[-1] / ell) if np.isfinite(t[-1]) else None,
                         reaction_rel=float(np.max(np.abs(f - f0)) / max(np.abs(f0).max(), 1e-300)),
                         tip_difference_over_l=float(np.max(np.abs(np.where(np.isfinite(t - t0), t - t0, 0.0))) / ell),
                         damage_l2_rel=float(np.max(l2)))
    return out


def plate(args):
    n = args.cells
    mesh = tensor_mesh(np.linspace(0, 1, n + 1), np.linspace(-1, 1, 2 * n + 1))
    ell = 2.5 * np.hypot(1 / n, 1 / n)
    held = {int(k): 1.0 for k in nodes_on(mesh, 1, 0.0, hi=0.3, scale=ell)}
    kw = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ell,
              prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): args.displacement},
              load_factors=[1.0], model=args.model, split=args.split, prescribed_damage=held)
    return dict(triangles=len(mesh.triangles), ell=ell,
                runs=_compare(mesh, kw, mesh.boundary["top"], (0.0,), ell, args.schemes))


def g2b(args):
    ell, cells = cases.G2B_ELL, args.cells
    mesh = tensor_mesh(np.linspace(0, 8 * ell, 8 * cells + 1), np.linspace(-10 * ell, 10 * ell, 20 * cells + 1))
    seed = nodes_on(mesh, 1, 0.0, scale=ell)
    ec = np.sqrt(3 * GC / (8 * E * ell))
    corner = int(np.argmin(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1] + 10 * ell)))
    kw = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ell,
              prescribed_displacement={("bottom", 1): 0.0, (corner, 0): 0.0, ("top", 1): 20 * ec * 20 * ell},
              load_factors=list(np.linspace(0, 1, 201)[1:]), prescribed_damage={int(k): 1.0 for k in seed},
              model=args.model)
    return dict(triangles=len(mesh.triangles), runs=_compare(mesh, kw, mesh.boundary["top"], (), ell, args.schemes))


def onset(args):
    ell = args.ell_over_a * cases.PLATE_A
    tough = 1 + cases.g2b_run(args.model, 4)["excess"]
    u_c, _ = cases.griffith_displacement(ell, tough)
    mesh, c, held = cases.plate_case(ell)
    kw = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ell,
              prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): args.factor * u_c},
              load_factors=[1.0], model=args.model, split=args.split, prescribed_damage=held)
    return dict(triangles=len(mesh.triangles), griffith_displacement=u_c, factor=args.factor,
                runs=_compare(mesh, kw, mesh.boundary["top"], (0.0, c), ell, args.schemes))


def _plate_problem(args):
    n = args.cells
    mesh = tensor_mesh(np.linspace(0, 1, n + 1), np.linspace(-1, 1, 2 * n + 1))
    ell = 2.5 * np.hypot(1 / n, 1 / n)
    held = {int(k): 1.0 for k in nodes_on(mesh, 1, 0.0, hi=0.3, scale=ell)}
    kw = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ell,
              prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): args.displacement},
              load_factors=[1.0], model=args.model, split=args.split, prescribed_damage=held)
    return mesh, kw, mesh.boundary["top"], (0.0,), ell


def _g2b_problem(args):
    ell, cells = cases.G2B_ELL, args.cells
    mesh = tensor_mesh(np.linspace(0, 8 * ell, 8 * cells + 1), np.linspace(-10 * ell, 10 * ell, 20 * cells + 1))
    seed = nodes_on(mesh, 1, 0.0, scale=ell)
    ec = np.sqrt(3 * GC / (8 * E * ell))
    corner = int(np.argmin(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1] + 10 * ell)))
    kw = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ell,
              prescribed_displacement={("bottom", 1): 0.0, (corner, 0): 0.0, ("top", 1): 20 * ec * 20 * ell},
              load_factors=list(np.linspace(0, 1, 201)[1:]), prescribed_damage={int(k): 1.0 for k in seed},
              model=args.model)
    return mesh, kw, mesh.boundary["top"], (), ell


def _onset_problem(args):
    ell = args.ell_over_a * cases.PLATE_A
    tough = 1 + cases.g2b_run(args.model, 4)["excess"]
    u_c, _ = cases.griffith_displacement(ell, tough)
    mesh, c, held = cases.plate_case(ell)
    kw = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ell,
              prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): args.factor * u_c},
              load_factors=[1.0], model=args.model, split=args.split, prescribed_damage=held)
    return mesh, kw, mesh.boundary["top"], (0.0, c), ell


def defaults(args):
    target = {"g2b": _g2b_problem, "onset": _onset_problem, "plate": _plate_problem}
    mesh, kw, top, rows, ell = target[args.target](args)
    return dict(target=args.target, triangles=len(mesh.triangles),
                runs=_compare(mesh, kw, top, rows, ell, "defaults"))


def tolerances(args):
    mesh, kw, top, rows, ell = (_g2b_problem if args.target == "g2b" else _onset_problem)(args)
    return dict(target=args.target, triangles=len(mesh.triangles),
                runs=_compare(mesh, kw, top, rows, ell, args.schemes, sweep=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("case", choices=["plate", "g2b", "onset", "tolerances", "defaults"])
    parser.add_argument("--out", required=True)
    parser.add_argument("--cells", type=int, default=None)
    parser.add_argument("--displacement", type=float, default=4e-4)
    parser.add_argument("--model", default="AT2")
    parser.add_argument("--split", default="none")
    parser.add_argument("--ell-over-a", type=float, default=0.1)
    parser.add_argument("--factor", type=float, default=0.9)
    parser.add_argument("--schemes", nargs="+", default=None)
    parser.add_argument("--target", default="g2b", choices=["g2b", "onset", "plate"])
    args = parser.parse_args()
    if args.schemes is None:
        args.schemes = ["alternate", "over-relaxed"] if args.case == "tolerances" else ["over-relaxed"]
    if args.cells is None:
        args.cells = 112 if "plate" in (args.case, args.target) else 4
    start = time.time()
    numbers = {"plate": plate, "g2b": g2b, "onset": onset, "tolerances": tolerances,
               "defaults": defaults}[args.case](args)
    record = dict(case=args.case, command=" ".join(sys.argv), date=time.strftime("%Y-%m-%d", time.gmtime()),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  wall_time_s=round(time.time() - start, 1), numbers=numbers)
    with open(args.out, "a", encoding="utf-8") as f:
        f.write(json.dumps(record) + "\n")


if __name__ == "__main__":
    main()
