# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and independent references of the saturable-iron gates N1-N8 of the 3D transient eddy-current engine.

- slab: steel |x| < d filling a 2h x 2h cross-section, walls x0, x1, y0, y1 stepped to A = (0, B0 x, 0); the
  reference is a 1D finite-volume solve written here, sigma dA/dt = d/dx H(dA/dx), A(+-d) = +-B0 d, by SciPy's BDF.
  It takes 40 s, so its flux density is stored in saturable_slab_reference.json; run this file to write it again. A slow
  test solves it again and compares.
- inrush: magnetostatics3d's S1 solenoid (z-invariant, uniform core field H = n i) with a Frohlich core, a coil driven
  by V through R; the reference is lambda(i) in closed form and the scalar ODE d lambda/dt = V - R i(lambda) by SciPy.
"""
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from galerkin.eddy_current3d import StrandedCoil
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d
from scipy.constants import mu_0
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

MUI, BS = 1000.0, 1.6
CURVE = FrohlichBH(initial_relative_permeability=MUI, saturation_flux_density=BS)
STEEL = 2e6
SLAB = {"d": 0.005, "b0": 1.0, "t_end": 1e-4}
SLAB_CELLS = 4000
SLAB_STORED = Path(__file__).with_name("saturable_slab_reference.json")


def frohlich_h(B):
    """H(|B|) of the curve, from B = mu0 H + H/(a + b H) (a = 1/(mu0 (mui - 1)), b = 1/Bs), written here."""
    a, b = 1 / (mu_0 * (MUI - 1)), 1 / BS
    B = np.abs(np.asarray(B, dtype=float))
    # mu0 b H^2 + (mu0 a + 1 - b B) H - a B = 0, the positive root
    qa, qb, qc = mu_0 * b, mu_0 * a + 1 - b * B, -a * B
    return (-qb + np.sqrt(qb * qb - 4 * qa * qc)) / (2 * qa)


def frohlich_b(H):
    a, b = 1 / (mu_0 * (MUI - 1)), 1 / BS
    return mu_0 * H + H / (a + b * np.abs(H))


# ----------------------------------------------------------------------------------------------- slab

def slab_mesh(nx, d=SLAB["d"]):
    h = 2 * d / nx
    m = box_mesh(2 * d, 2 * h, 2 * h, nx, 2, 2)
    m.nodes[:, 0] -= d
    return Mesh3D(m.nodes, m.tets, regions=np.zeros(m.num_tets, dtype=int), region_names=["steel"],
                  tagged_faces=m.tagged_faces), h


def slab_run(nx, steps, scheme="bdf2", d=SLAB["d"], b0=SLAB["b0"], t_end=SLAB["t_end"], **kw):
    mesh, h = slab_mesh(nx, d)
    t = np.linspace(0, t_end, steps + 1)
    r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=STEEL,
                                        flux_walls=["x0", "x1", "y0", "y1"],
                                        wall_vector_potential=lambda p, s: np.stack(
                                            [0 * p[:, 0], b0 * p[:, 0], 0 * p[:, 0]], axis=1),
                                        magnetic_material={"steel": CURVE}, time_integration=scheme, **kw)
    return r, mesh, h


def slab_reference(d=SLAB["d"], b0=SLAB["b0"], t_end=SLAB["t_end"], n=SLAB_CELLS):
    """(cell centres, B) of the 1D finite-volume solution at t_end."""
    x = np.linspace(-d, d, n + 1)
    dx = x[1] - x[0]

    def rhs(_t, ai):
        a = np.concatenate([[-b0 * d], ai, [b0 * d]])
        Bf = np.diff(a) / dx
        return np.diff(np.sign(Bf) * frohlich_h(Bf)) / dx / STEEL

    def jac(_t, ai):
        a = np.concatenate([[-b0 * d], ai, [b0 * d]])
        Bf = np.abs(np.diff(a) / dx)
        eps = 1e-7 * np.maximum(Bf, 1e-3)
        dH = (frohlich_h(Bf + eps) - frohlich_h(np.maximum(Bf - eps, 0.0))) / (Bf + eps - np.maximum(Bf - eps, 0.0))
        dH = dH / dx
        return sp.diags([dH[1:-1], -(dH[:-1] + dH[1:]), dH[1:-1]], [-1, 0, 1], shape=(n - 1, n - 1)) / dx / STEEL
    sol = solve_ivp(rhs, (0, t_end), np.zeros(n - 1), method="BDF", jac=jac, rtol=1e-10, atol=1e-14, t_eval=[t_end])
    a = np.concatenate([[-b0 * d], sol.y[:, -1], [b0 * d]])
    return 0.5 * (x[1:] + x[:-1]), np.diff(a) / dx


def slab_inputs():
    """What the stored reference depends on."""
    return {"half_width_m": SLAB["d"], "wall_flux_density_T": SLAB["b0"], "end_time_s": SLAB["t_end"], "cells": SLAB_CELLS,
            "electrical_conductivity_S_per_m": STEEL, "initial_relative_permeability": MUI, "saturation_flux_density_T": BS}


def slab_stored():
    """``slab_reference()`` as it was stored: (cell centres, B), read-only."""
    record = json.loads(SLAB_STORED.read_text(encoding="utf-8"))
    assert record["inputs"] == slab_inputs(), "the stored slab reference is of another problem: run this file"
    x = np.linspace(-SLAB["d"], SLAB["d"], SLAB_CELLS + 1)
    out = 0.5 * (x[1:] + x[:-1]), np.array(record["flux_density_T"])
    for array in out:
        array.flags.writeable = False
    return out


def slab_error(r, mesh, ref, k=-1, b0=SLAB["b0"]):
    xc = mesh.nodes[mesh.tets].mean(axis=1)[:, 0]
    vol = _volumes(mesh)
    Bfd = np.interp(xc, ref[0], ref[1])
    Bz = r.magnetic_flux_density[k][:, 2]
    return float(np.sqrt(np.sum(vol * (Bz - Bfd) ** 2) / vol.sum()) / b0)


def _volumes(mesh):
    p = mesh.nodes[mesh.tets]
    return np.abs(np.einsum("ti,ti->t", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])) / 6


def slab_middle(r, mesh, h, k=-1):
    xc = mesh.nodes[mesh.tets].mean(axis=1)[:, 0]
    return float(np.max(np.abs(r.magnetic_flux_density[k][np.abs(xc) < h, 2])))


# ----------------------------------------------------------------------------------------------- inrush

def inrush_geometry(s):
    from magnetostatics3d_cases import SOLENOID, solenoid_mesh, solenoid_winding_field
    mesh = solenoid_mesh(s)
    w = curl_current_density(mesh, solenoid_winding_field)
    return mesh, w, SOLENOID


def flux_linkage(i, h, g):
    """lambda(i) = n h [pi a^2 B(n i) + mu0 n i (pi (a_c^2 - a^2) + int tau^2)], the S1 winding, written here."""
    n, a, a_c, b_c = g["n"], g["a"], g["a_c"], g["b_c"]
    ramp = quad(lambda r: ((b_c - r) / (b_c - a_c)) ** 2 * 2 * np.pi * r, a_c, b_c, epsabs=0, epsrel=1e-13)[0]
    H = n * np.asarray(i, dtype=float)
    return n * h * (np.pi * a * a * frohlich_b(H) + mu_0 * H * (np.pi * (a_c ** 2 - a * a) + ramp))


def inrush_run(s, steps, V=10.0, R=0.5, sigma_core=0.0, scheme="bdf2", tend_tau=3.0, **kw):
    mesh, w, g = inrush_geometry(s)
    h = float(np.ptp(mesh.nodes[:, 2]))
    L0 = float((flux_linkage(1e-6, h, g) - flux_linkage(-1e-6, h, g)) / 2e-6)
    t = np.linspace(0, tend_tau * L0 / R, steps + 1)
    sigma = np.where(np.asarray(mesh.regions) == list(mesh.region_names).index("core"), sigma_core, 0.0)
    r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=sigma,
                                        stranded_coils=[StrandedCoil(w, R)], coil_voltage={0: V},
                                        magnetic_material={"core": CURVE}, time_integration=scheme, **kw)
    return r, mesh, h, g, L0


def inrush_reference(t, V, R, h, g):
    """i(t), lambda(t) of d lambda/dt = V - R i(lambda), lambda(0) = 0, by SciPy's LSODA."""
    def i_of(lv):
        return brentq(lambda i: flux_linkage(i, h, g) - lv, -1e6, 1e6, xtol=1e-14)
    sol = solve_ivp(lambda _t, y: [V - R * i_of(y[0])], (0, t[-1]), [0.0], method="LSODA", rtol=1e-11, atol=1e-16,
                    t_eval=t, max_step=t[1] - t[0])
    return np.array([i_of(v) for v in sol.y[0]]), sol.y[0]


def energy_residual(r):
    supply = np.einsum("sk,sk->s", r.conductor_voltage, r.conductor_current) \
        + np.einsum("sk,sk->s", r.coil_voltage, r.coil_current)
    work = np.trapezoid(supply, r.time)
    return float((work - r.magnetic_energy[-1] - np.trapezoid(r.joule_power, r.time)) / work)


def _store_slab():
    import datetime
    import platform

    import scipy
    record = {
        "what": "flux density in the cells of the 1D finite-volume solve of the saturable slab at the end time, rounded to 1e-12 T",
        "method": "transient_eddy_current3d_nonlinear_cases.slab_reference: scipy solve_ivp, BDF, rtol 1e-10, atol 1e-14",
        "command": "python tests/galerkin/transient_eddy_current3d_nonlinear_cases.py (OPENBLAS_NUM_THREADS=1)",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d"),
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
        "inputs": slab_inputs(), "flux_density_T": np.round(slab_reference()[1], 12).tolist()}
    SLAB_STORED.write_text(json.dumps(record, indent=1).replace(",\n  ", ", ") + "\n", encoding="utf-8")


if __name__ == "__main__":
    _store_slab()
