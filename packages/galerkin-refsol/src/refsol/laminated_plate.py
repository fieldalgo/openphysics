# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Laminated plates: stiffness matrices and exact first-order shear deformation fields; no engine imports.

Layers are listed from the bottom (z = -h/2) to the top; the reference surface is the geometric middle.
A layer is ``layer(thickness=..., youngs_modulus=(E1, E2), poisson_ratio=nu12, shear_modulus=(G12, G13,
G23), linear_expansion_coefficient=(alpha1, alpha2), rotation=theta)``: an orthotropic lamina whose fibre
axis 1 makes the angle theta (rad) with x. An isotropic layer is E1 = E2 = E, nu12 = nu,
G12 = G13 = G23 = E / (2 (1 + nu)), alpha1 = alpha2.

Kinematics (first-order shear deformation, FSDT): in-plane displacement u_a(z) = u_a - z beta_a, so the
in-plane strain is eps0 - z kappa with eps0 = sym grad u and kappa = sym grad beta (both in Voigt form
[xx, yy, engineering xy]); transverse shear gamma = grad w - beta. Stress resultants

    N = A eps0 - B kappa - N_T,   M = B eps0 - D kappa - M_T,   Q = A_s gamma,

with A = sum Qbar (z_{k+1} - z_k), B = 1/2 sum Qbar (z_{k+1}^2 - z_k^2) (the usual coupling matrix of
J. N. Reddy, Mechanics of Laminated Composite Plates and Shells, 2nd ed., CRC 2004, eq. 3.3.17),
D = 1/3 sum Qbar (z_{k+1}^3 - z_k^3), A_s = k sum Qbar_s (z_{k+1} - z_k) (Qbar_s: (G13, G23) rotated to
x, y; k = ``shear_correction_factor``). For a temperature change dT(z) = dT0 + g z, N_T and M_T are the
exact layer integrals of Qbar alpha dT and Qbar alpha dT z (alpha rotated, engineering shear). M is
int z sigma dz, so a single isotropic layer has M = -D kappa.

Exact solutions:

- ``cross_ply_navier``: a simply supported cross-ply rectangle [0, a] x [0, b] (every layer at 0 or 90 deg,
  so A16 = A26 = B16 = B26 = D16 = D26 = 0 and A_s is diagonal) with the "SS-1" supports: on x = 0, a:
  w = 0, beta_y = 0, u_y = 0, N_xx = M_xx = 0; on y = 0, b the same with x and y exchanged. The modes
  u_x = U cos(alpha x) sin(gamma y), u_y = V sin cos, w = W sin sin, beta_x = X cos sin, beta_y = Y sin cos
  (alpha = m pi/a, gamma = n pi/b) decouple, and each amplitude vector solves the 5 x 5 system obtained
  from the energy of one mode. Loads: a pressure p on the top face (q = -p along +z) and a temperature
  change, each either sinusoidal (one mode, m = n = 1) or uniform (odd modes up to ``terms``).
  ``kirchhoff=True`` gives classical lamination theory (beta = grad w, no shear energy).
- ``free_plate_thermal``: a laminate free of supports under a uniform temperature change: constant eps0
  and kappa with N = M = 0, from [A, -B; B, -D] [eps0; kappa] = [N_T; M_T].

SI units: m, Pa, 1/K, K, K/m. A str for a quantity raises TypeError.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ._checks import refuse_text

__all__ = ["layer", "isotropic_layer", "Laminate", "laminate", "LaminateFields", "cross_ply_navier",
           "free_plate_thermal"]


def _real(value, name, positive=True):
    v = float(value)
    if not np.isfinite(v) or (positive and v <= 0):
        raise ValueError(f"{name} must be a finite number{' above zero' if positive else ''}")
    return v


def layer(*, thickness, youngs_modulus, poisson_ratio, shear_modulus, linear_expansion_coefficient=None,
          rotation=None) -> dict:
    """One orthotropic layer (see the module docstring); returns a plain record (dict)."""
    refuse_text(thickness=thickness, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                shear_modulus=shear_modulus, linear_expansion_coefficient=linear_expansion_coefficient,
                rotation=rotation)
    linear_expansion_coefficient = (0.0, 0.0) if linear_expansion_coefficient is None else linear_expansion_coefficient
    rotation = 0.0 if rotation is None else rotation
    e1, e2 = (_real(v, "youngs_modulus") for v in np.asarray(youngs_modulus, dtype=float).reshape(2))
    g12, g13, g23 = (_real(v, "shear_modulus") for v in np.asarray(shear_modulus, dtype=float).reshape(3))
    a1, a2 = (_real(v, "linear_expansion_coefficient", False)
              for v in np.asarray(linear_expansion_coefficient, dtype=float).reshape(2))
    nu12 = _real(poisson_ratio, "poisson_ratio", False)
    if nu12**2 * e2 / e1 >= 1.0:
        raise ValueError("the layer's compliance is not positive definite (nu12^2 E2/E1 >= 1)")
    return dict(t=_real(thickness, "thickness"), e1=e1, e2=e2, nu12=nu12, g12=g12, g13=g13, g23=g23,
                a1=a1, a2=a2, theta=_real(rotation, "rotation", False))


def isotropic_layer(*, thickness, youngs_modulus, poisson_ratio, linear_expansion_coefficient=None) -> dict:
    refuse_text(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                linear_expansion_coefficient=linear_expansion_coefficient)
    a = 0.0 if linear_expansion_coefficient is None else float(linear_expansion_coefficient)
    e, nu = float(youngs_modulus), float(poisson_ratio)
    g = e / (2 * (1 + nu))
    return layer(thickness=thickness, youngs_modulus=(e, e), poisson_ratio=nu, shear_modulus=(g, g, g),
                 linear_expansion_coefficient=(a, a))


def _qbar(ly):
    """Rotated plane-stress stiffness (3 x 3, engineering shear), shear (2 x 2) and thermal strain (3,)."""
    nu21 = ly["nu12"] * ly["e2"] / ly["e1"]
    den = 1.0 - ly["nu12"] * nu21
    q = np.array([[ly["e1"] / den, ly["nu12"] * ly["e2"] / den, 0.0],
                  [ly["nu12"] * ly["e2"] / den, ly["e2"] / den, 0.0],
                  [0.0, 0.0, ly["g12"]]])
    c, s = np.cos(ly["theta"]), np.sin(ly["theta"])
    # strain transformation (engineering shear) from x, y to material axes: eps_1 = T eps_x
    t = np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])
    qbar = t.T @ q @ t
    r = np.array([[c, s], [-s, c]])                      # (xz, yz) -> (1z, 2z)
    qs = r.T @ np.diag([ly["g13"], ly["g23"]]) @ r
    alpha = np.linalg.solve(t, np.array([ly["a1"], ly["a2"], 0.0]))
    return qbar, qs, alpha


@dataclass(frozen=True)
class Laminate:
    extensional_stiffness: np.ndarray        # A (3, 3) N/m
    coupling_stiffness: np.ndarray           # B (3, 3) N
    bending_stiffness: np.ndarray            # D (3, 3) N m
    transverse_shear_stiffness: np.ndarray   # A_s (2, 2) N/m


@dataclass(frozen=True)
class _Section:
    extensional_stiffness: np.ndarray
    coupling_stiffness: np.ndarray
    bending_stiffness: np.ndarray
    transverse_shear_stiffness: np.ndarray
    thickness: float
    thermal: tuple                           # (N_T per K of dT0, M_T per K, N_T per K/m of g, M_T per K/m)


def laminate(layers, *, shear_correction_factor) -> Laminate:
    """A, B, D and A_s of the section."""
    sec = _section(layers, shear_correction_factor)
    return Laminate(sec.extensional_stiffness, sec.coupling_stiffness, sec.bending_stiffness,
                    sec.transverse_shear_stiffness)


def _section(layers, shear_correction_factor) -> _Section:
    """A, B, D, A_s and the thermal resultants per unit dT0 and per unit gradient g."""
    refuse_text(shear_correction_factor=shear_correction_factor)
    if not layers:
        raise ValueError("at least one layer is needed")
    k = _real(shear_correction_factor, "shear_correction_factor")
    h = sum(ly["t"] for ly in layers)
    z = -h / 2 + np.concatenate([[0.0], np.cumsum([ly["t"] for ly in layers])])
    a, b, d, s = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((2, 2))
    n0, m0, ng, mg = np.zeros(3), np.zeros(3), np.zeros(3), np.zeros(3)
    for ly, z0, z1 in zip(layers, z[:-1], z[1:]):
        qbar, qs, alpha = _qbar(ly)
        p1, p2, p3 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
        a += qbar * p1
        b += qbar * p2
        d += qbar * p3
        s += qs * p1
        qa = qbar @ alpha
        n0 += qa * p1
        m0 += qa * p2
        ng += qa * p2
        mg += qa * p3
    return _Section(a, b, d, k * s, h, (n0, m0, ng, mg))


@dataclass(frozen=True)
class LaminateFields:
    deflection: np.ndarray               # (n,) m
    rotation: np.ndarray                 # (n, 2) beta
    displacement: np.ndarray             # (n, 2) m, in-plane
    curvature: np.ndarray                # (n, 3) [k_xx, k_yy, k_xy] tensor, 1/m
    strain: np.ndarray                   # (n, 3) [e_xx, e_yy, e_xy] tensor of the reference surface
    membrane_force_per_width: np.ndarray  # (n, 3) [N_xx, N_yy, N_xy], N/m
    moment_per_width: np.ndarray         # (n, 3) [M_xx, M_yy, M_xy], N m/m
    shear_force_per_width: np.ndarray    # (n, 2) [Q_x, Q_y], N/m


def _mode_matrix(lam, al, ga, kirchhoff):
    """Linear maps from [U, V, W, X, Y] to the mode's strain amplitudes, and the 5 x 5 stiffness."""
    es = np.array([[-al, 0, 0, 0, 0], [0, -ga, 0, 0, 0]], float)      # [e_xx, e_yy] (sin sin)
    ks = np.array([[0, 0, 0, -al, 0], [0, 0, 0, 0, -ga]], float)      # [k_xx, k_yy] (sin sin)
    e6 = np.array([[ga, al, 0, 0, 0]], float)                          # gamma_xy (cos cos)
    k6 = np.array([[0, 0, 0, ga, al]], float)                          # 2 k_xy (cos cos)
    g1 = np.array([[0, 0, al, -1, 0]], float)                          # gamma_xz (cos sin)
    g2 = np.array([[0, 0, ga, 0, -1]], float)                          # gamma_yz (sin cos)
    a, b, d, s = (lam.extensional_stiffness, lam.coupling_stiffness, lam.bending_stiffness,
                  lam.transverse_shear_stiffness)
    a2, b2, d2 = a[:2, :2], b[:2, :2], d[:2, :2]
    k = (es.T @ a2 @ es - es.T @ b2 @ ks - ks.T @ b2 @ es + ks.T @ d2 @ ks
         + a[2, 2] * e6.T @ e6 - b[2, 2] * (e6.T @ k6 + k6.T @ e6) + d[2, 2] * k6.T @ k6)
    if kirchhoff:
        # beta = grad w: X = alpha W, Y = gamma W; reduce to [U, V, W]
        p = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, al], [0, 0, ga]], float)
        return k, es, ks, p
    k = k + s[0, 0] * g1.T @ g1 + s[1, 1] * g2.T @ g2
    return k, es, ks, np.eye(5)


def _check_cross_ply(lam):
    a, b, d, s = (lam.extensional_stiffness, lam.coupling_stiffness, lam.bending_stiffness,
                  lam.transverse_shear_stiffness)
    off = max(abs(a[0, 2]), abs(a[1, 2]), abs(b[0, 2]), abs(b[1, 2]), abs(d[0, 2]), abs(d[1, 2]))
    scale = max(np.max(np.abs(a)), np.max(np.abs(b)) / lam.thickness, np.max(np.abs(d)) / lam.thickness**2)
    if off > 1e-12 * scale or abs(s[0, 1]) > 1e-12 * np.max(np.abs(s)):
        raise ValueError("cross_ply_navier needs a cross-ply laminate (A16 = A26 = B16 = B26 = D16 = D26 = 0)")


def cross_ply_navier(points, *, layers, length, shear_correction_factor, gauge_pressure=None,
                     temperature_change=None, temperature_gradient=None, distribution="sinusoidal", terms=199,
                     kirchhoff=False) -> LaminateFields:
    """Exact SS-1 fields of a cross-ply rectangle; ``distribution`` "sinusoidal" (amplitudes p, dT0, g of
    sin(pi x/a) sin(pi y/b)) or "uniform" (constants, summed over odd m, n <= ``terms``)."""
    refuse_text(length=length, gauge_pressure=gauge_pressure, temperature_change=temperature_change,
                temperature_gradient=temperature_gradient)
    if distribution not in ("sinusoidal", "uniform"):
        raise ValueError("distribution must be 'sinusoidal' or 'uniform'")
    a_len, b_len = (_real(v, "length") for v in np.asarray(length, dtype=float).reshape(2))
    lam = _section(layers, shear_correction_factor)
    _check_cross_ply(lam)
    p = np.asarray(points, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2:
        raise ValueError("points must be (n, 2)")
    q0 = 0.0 if gauge_pressure is None else -float(gauge_pressure)
    t0 = 0.0 if temperature_change is None else float(temperature_change)
    g0 = 0.0 if temperature_gradient is None else float(temperature_gradient)
    n0, m0, ng, mg = lam.thermal
    if distribution == "sinusoidal":
        modes = [(1, 1, 1.0)]
    else:
        odd = range(1, int(terms) + 1, 2)
        modes = [(m, n, 16.0 / (np.pi**2 * m * n)) for m in odd for n in odd]
    x, y = p[:, 0], p[:, 1]
    acc = {k: np.zeros(len(p)) for k in ("u", "v", "w", "X", "Y", "ux", "uy", "vx", "vy", "wx", "wy",
                                         "Xx", "Xy", "Yx", "Yy", "ss")}
    for m, n, c in modes:
        al, ga = m * np.pi / a_len, n * np.pi / b_len
        k, es, ks, proj = _mode_matrix(lam, al, ga, kirchhoff)
        nts = c * (n0[:2] * t0 + ng[:2] * g0)       # thermal resultant amplitudes (sin sin)
        mts = c * (m0[:2] * t0 + mg[:2] * g0)
        f = np.zeros(5)
        f[2] = c * q0
        f += es.T @ nts - ks.T @ mts
        kr = proj.T @ k @ proj
        v = proj @ np.linalg.solve(kr, proj.T @ f)
        uu, vv, ww, xx, yy = v
        sx, cx, sy, cy = np.sin(al * x), np.cos(al * x), np.sin(ga * y), np.cos(ga * y)
        acc["u"] += uu * cx * sy
        acc["v"] += vv * sx * cy
        acc["w"] += ww * sx * sy
        acc["X"] += xx * cx * sy
        acc["Y"] += yy * sx * cy
        acc["ux"] += -al * uu * sx * sy
        acc["uy"] += ga * uu * cx * cy
        acc["vx"] += al * vv * cx * cy
        acc["vy"] += -ga * vv * sx * sy
        acc["wx"] += al * ww * cx * sy
        acc["wy"] += ga * ww * sx * cy
        acc["Xx"] += -al * xx * sx * sy
        acc["Xy"] += ga * xx * cx * cy
        acc["Yx"] += al * yy * cx * cy
        acc["Yy"] += -ga * yy * sx * sy
        acc["ss"] += c * sx * sy                    # the load's own distribution (1 for sinusoidal at the peak)
    eps = np.stack([acc["ux"], acc["vy"], acc["uy"] + acc["vx"]], 1)          # Voigt
    kap = np.stack([acc["Xx"], acc["Yy"], acc["Xy"] + acc["Yx"]], 1)
    dt0, dg = t0 * acc["ss"], g0 * acc["ss"]
    nt = np.outer(dt0, n0) + np.outer(dg, ng)
    mt = np.outer(dt0, m0) + np.outer(dg, mg)
    a, b, d = lam.extensional_stiffness, lam.coupling_stiffness, lam.bending_stiffness
    nres = eps @ a.T - kap @ b.T - nt
    mres = eps @ b.T - kap @ d.T - mt
    if kirchhoff:
        rot = np.stack([acc["wx"], acc["wy"]], 1)
        shear = np.full((len(p), 2), np.nan)
    else:
        rot = np.stack([acc["X"], acc["Y"]], 1)
        gam = np.stack([acc["wx"] - acc["X"], acc["wy"] - acc["Y"]], 1)
        shear = gam @ lam.transverse_shear_stiffness.T
    return LaminateFields(acc["w"], rot, np.stack([acc["u"], acc["v"]], 1), kap * [1, 1, 0.5], eps * [1, 1, 0.5],
                          nres, mres, shear)


def free_plate_thermal(*, layers, temperature_change, temperature_gradient=None, shear_correction_factor=5 / 6):
    """(strain, curvature) tensor components [xx, yy, xy] of a free laminate under a uniform dT0 + g z."""
    refuse_text(temperature_change=temperature_change, temperature_gradient=temperature_gradient)
    lam = _section(layers, shear_correction_factor)
    n0, m0, ng, mg = lam.thermal
    t0 = float(temperature_change)
    g0 = 0.0 if temperature_gradient is None else float(temperature_gradient)
    a, b, d = lam.extensional_stiffness, lam.coupling_stiffness, lam.bending_stiffness
    big = np.block([[a, -b], [b, -d]])
    sol = np.linalg.solve(big, np.concatenate([n0 * t0 + ng * g0, m0 * t0 + mg * g0]))
    return sol[:3] * [1, 1, 0.5], sol[3:] * [1, 1, 0.5]
