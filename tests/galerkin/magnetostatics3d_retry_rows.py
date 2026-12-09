# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Rows of the retried checks of the 3D magnetostatics derivatives (live fields and derivative pairs).

Each row is {row, error, threshold, rho, converged, decidable, passed}: a row is decidable when the
refinements converged and rho <= 1e-11; it passes when also error <= threshold (10 rho, or 1e-10 L/I for
the exactly-zero dL/dI).
"""
import numpy as np
from magnetostatics3d_cases import BOX_WALLS

import magnetostatics3d_refined as c
from galerkin.magnetostatics3d import solve_magnetostatics_3d
from test_magnetostatics3d_derivatives import gradient, library, where

BACKENDS = ("jax", "torch")
_RECORDS = []


def converged_ok(*recs):
    return all(r is None or r["converged_r3"] for r in recs)


def records(*recs):
    _RECORDS[:] = list(recs)


def row(name, error, threshold, rho, converged, scale_note=""):
    decidable = bool(converged and rho <= c.CAP)
    return {"row": name, "error": float(error), "threshold": float(threshold), "rho": float(rho),
            "converged": bool(converged), "decidable": decidable, "passed": bool(decidable and error <= threshold),
            "note": scale_note}


def core_case():
    return c.retry_case()


def _core_live(name, case, mc, mr, current):
    _, const = library(name)
    return solve_magnetostatics_3d(case["mesh"], current_density=current * const(case["J"]),
                                   relative_permeability=where(name, case["core"], mc, mr), flux_walls=BOX_WALLS)


def r3(inject=None):
    case = core_case()
    ref = c.reference(case)
    res = ref["res"]
    conv = converged_ok(ref["record"])
    records(ref["record"])
    B64, BL = np.asarray(res.magnetic_flux_density, dtype=float), c.flux(res, ref["a_ref"])
    K = ref["K"]
    WL = 0.5 * ref["a_ref"] @ (K.astype(c.LD) @ ref["a_ref"])
    b = np.asarray(res.load, dtype=float)
    workL = b.astype(c.LD) @ ref["a_ref"]
    refs = {"vector_potential": (ref["a"], ref["a_ref"]), "magnetic_flux_density": (B64, BL),
            "magnetic_energy": (float(res.magnetic_energy), WL), "source_work": (float(res.source_work), workL),
            "load": (b, b.astype(c.LD))}
    rows = []
    for n in BACKENDS:
        _, const = library(n)
        live = _core_live(n, case, const(case["values"][0]), const(case["values"][1]), const(case["current"]))
        for field, (v64, vL) in refs.items():
            got = getattr(live, field)
            got = np.asarray(got.detach() if hasattr(got, "detach") else got, dtype=float)
            if inject and field == "magnetic_flux_density":
                got = inject(("R3", n), got)
            r_ = c.rho(c.rel(v64, vL))
            rows.append(row(f"R3 {n} {field}", c.rel(got, vL), 10 * r_, r_, conv))
    return rows


def r4(inject=None):
    case = core_case()
    ref = c.reference(case)
    direct, records_, W64, WL = c.toroid_direct(case, ref)
    conv = converged_ok(ref["record"], *records_.values())
    records(ref["record"], *records_.values())
    point = [case["values"][0], case["values"][1], case["current"]]
    names = ("mu_core", "mu_rest", "I")
    grads = {}
    for n in BACKENDS:
        for objective in ("W", "L", "wB"):
            def f(nn, mc, mr, cur, objective=objective):
                live = _core_live(nn, case, mc, mr, cur)
                if objective == "W":
                    return live.magnetic_energy
                if objective == "L":
                    return 2 * live.magnetic_energy / cur ** 2
                xp, const = library(nn)
                return xp.sum(live.magnetic_flux_density * const(case["weights"]))
            _, g = gradient(n, f, point)
            g = [float(x) for x in g]
            if inject:
                g = [inject(("R4", n, objective, names[i]), x) for i, x in enumerate(g)]
            grads[(n, objective)] = g
    rows = []
    L = 2 * WL / c.LD(case["current"]) ** 2
    for objective in ("W", "L", "wB"):
        for i, name in enumerate(names):
            if objective == "L" and name == "I":
                scale = float(L / c.LD(case["current"]))
                for n in BACKENDS:
                    rows.append(row(f"R4 {n} dL/dI (Z)", abs(grads[(n, "L")][2]) / scale, 1e-10, 4 * c.EPS, conv,
                                    "scale L/I"))
                rows.append(row("R4 JAX-PyTorch dL/dI (Z)", abs(grads[("jax", "L")][2] - grads[("torch", "L")][2])
                                / scale, 1e-10, 4 * c.EPS, conv, "scale L/I"))
                continue
            d64, dL = direct[objective][name]
            r_ = c.rho(abs(c.LD(d64) - dL) / abs(dL))
            for n in BACKENDS:
                rows.append(row(f"R4 {n} d{objective}/d{name}", abs(c.LD(grads[(n, objective)][i]) - dL) / abs(dL),
                                10 * r_, r_, conv))
            rows.append(row(f"R4 JAX-PyTorch d{objective}/d{name}",
                            abs(grads[("jax", objective)][i] - grads[("torch", objective)][i]) / abs(dL), 10 * r_, r_,
                            conv))
    return rows
