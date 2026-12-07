# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form magnetostatic forces and torques: line currents with images, permanent magnets (linear recoil),
magnets above an infinitely permeable plane.

Magnet model: B = mu0 mu_rec H + B_r inside a magnet (``remanent_flux_density`` B_r fixed in direction,
``recoil_relative_permeability`` mu_rec), B = mu0 H outside. Energy W = 1/2 integral nu |B - B_r|^2 (nu = 1/mu).
Planar fields are per metre of depth (A_z, B = (dA/dy, -dA/dx)); axisymmetric fields are (r, z) with A_phi.

Line current I (along +z) at q: A = -(mu0 I/2 pi) ln|r - q|; its force on a parallel current I' at p is
-(mu0 I I'/2 pi)(p - q)/|p - q|^2 per metre (parallel currents attract). A round conductor of uniform current
feels the force I z x B_ext(centre) exactly (B_ext is harmonic on the disc: mean-value property).

wire_*                  round conductors inside a circle of radius R with A = 0 (a flux wall): each current I at
                        p (|p| = rho < R) has the image -I at p* = R^2 p/rho^2 and the constant (mu0 I/2 pi) ln(rho/R),
                        so A = 0 on r = R.
wire_near_cylinder_*    a line current I at p outside a cylinder of radius a and relative permeability mu_r (no net
                        current): outside, images kappa I at p* = a^2 p/|p|^2 and -kappa I at the centre,
                        kappa = (mu_r - 1)/(mu_r + 1); inside, the current (1 + kappa) I at p (plus a constant). A and H_t
                        are continuous because d ln|r - p|/dr + d ln|r - p*|/dr = 1/a on r = a.
magnet_cylinder_*       a cylinder of radius a with B_r in the plane, optional uniform applied field B0:
                        H_in = (2 mu0 H0 - B_r)/(mu0 (1 + mu_rec)) uniform, outside B0 plus the 2D dipole
                        mu0 (2 (m.r^) r^ - m)/(2 pi r^2), m = 2 pi a^2 (H0 - H_in) per metre (A m);
                        torque per metre m x B0 (the induced isotropic part adds none).
magnet_cylinder_above_iron  the same magnet (mu_rec = 1) at height h above the mu = infinity plane y = 0: image dipole
                        (-m_x, m_y) at (0, -h); force per metre = grad(m . B_img) at the centre (rigid magnetization).
magnet_sphere_*         a sphere of radius a, B_r along z: H_in = -B_r/(mu0 (2 + mu_rec)), m = 4 pi a^3 B_r/(mu0 (2 + mu_rec)).
magnet_sphere_above_iron    mu_rec = 1 sphere at height h above the plane z = 0: image m z at -h,
                        F_z = -3 mu0 m^2/(2 pi (2h)^4).
*_energy                the energy 1/2 integral nu |B - B_r|^2 inside radius R for a magnet at the centre, with the outer
                        boundary ``kind``: "open" (free-space field cut at R), "flux_wall" (A = 0: B_n = 0 at R) or
                        "natural" (H_t = 0 at R, an infinitely permeable wall). Outside the magnet the field is the
                        cos(theta) mode phi = (-C rho + D rho^(1-n)) cos(theta) (n = 2 or 3), matched at a and R.

For mu_rec != 1 a magnet above the mu = infinity plane is magnetized again by its image (an infinite image
series); refsol keeps only exact results, so those calls raise ValueError.

All quantities SI, keyword-only registry names after ``points``; a str for a quantity raises TypeError.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import mu_0

from ._checks import pair, refuse_text
from .magnetostatics import MagnetostaticFields

__all__ = ["MagnetResponse", "wire_fields", "wire_forces", "wire_near_cylinder_fields", "wire_near_cylinder_force",
           "magnet_cylinder_fields", "magnet_cylinder_response", "magnet_cylinder_energy",
           "magnet_cylinder_above_iron_fields", "magnet_cylinder_above_iron_force",
           "magnet_sphere_fields", "magnet_sphere_energy", "magnet_sphere_above_iron_force"]


@dataclass
class MagnetResponse:
    magnetic_dipole_moment_per_depth: np.ndarray   # (2,) A m, per metre of depth
    moment_per_depth: float                        # N m / m: torque per metre about the magnet's axis (z)


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _vec(value, name, size):
    a = np.asarray(value)
    if a.shape != (size,) or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be {size} finite real components")
    return a.astype(float)


def _mu_rec(value):
    if np.asarray(value).dtype.kind == "c":
        raise ValueError("recoil_relative_permeability must be real")
    return _real(value, "recoil_relative_permeability")


def _points(points, size=2):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != size or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError(f"points must be finite real (Q,{size}) metre coordinates")
    return p.astype(float)


def _line(p, q, current):
    """A_z and B of line currents (Q points p, sources q (S,2), currents (S,))."""
    d = p[:, None, :] - q[None, :, :]
    r2 = np.sum(d * d, axis=2)
    a = -(mu_0 / (2 * np.pi)) * np.sum(current[None, :] * 0.5 * np.log(r2), axis=1)
    b = mu_0 / (2 * np.pi) * np.stack([np.sum(current * -d[:, :, 1] / r2, axis=1),
                                        np.sum(current * d[:, :, 0] / r2, axis=1)], axis=1)
    return a, b


def _force_from(p, current, q, iq):
    """Force per metre on the current ``current`` at p from line currents iq at q."""
    d = p[None, :] - q
    return -(mu_0 * current / (2 * np.pi)) * np.sum(iq[:, None] * d / np.sum(d * d, axis=1)[:, None], axis=0)


# ---- F1: wires in a flux-wall circle ------------------------------------------------------------------------------

def _wires(position, current, radius):
    p = np.asarray(position)
    if p.ndim != 2 or p.shape[1] != 2 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)) or len(p) < 1:
        raise ValueError("position must be (S,2) finite conductor centres")
    i = np.atleast_1d(np.asarray(current))
    if i.shape != (len(p),) or i.dtype.kind not in "iuf" or not np.all(np.isfinite(i)):
        raise ValueError("current must give one finite real value per conductor")
    r0, big_r = pair(radius, "radius")
    r0, big_r = _real(r0, "radius[0]"), _real(big_r, "radius[1]")
    p = p.astype(float)
    rho = np.hypot(p[:, 0], p[:, 1])
    if np.any(rho + r0 >= big_r):
        raise ValueError("every conductor must lie inside the wall: |p| + r0 < R")
    d = np.hypot(*(p[:, None, :] - p[None, :, :]).transpose(2, 0, 1))
    if np.any(d[~np.eye(len(p), dtype=bool)] <= 2 * r0):
        raise ValueError("conductors overlap")
    return p, i.astype(float), r0, big_r, rho


def _images(p, i, big_r, rho):
    """Image positions, currents and the constant A terms of the flux-wall circle (wires at the centre have none)."""
    off = rho > 0
    img = p[off] * (big_r ** 2 / rho[off] ** 2)[:, None]
    # off-centre wire: +(mu0 I/2 pi) ln(rho/R); centre wire, A = -(mu0 I/2 pi) ln(r/R): +(mu0 I/2 pi) ln R
    const = mu_0 * i / (2 * np.pi) * np.where(off, np.log(np.where(off, rho, 1.0) / big_r), np.log(big_r))
    return img, -i[off], np.sum(const)


def wire_fields(points, *, position, current, radius):
    """A_z and B at points for round conductors of uniform current inside the flux wall (A = 0 on r = R).

    position: (S,2) centres; current: (S,) amperes along +z; radius: (r0, R), the conductor radius and the wall radius.
    """
    refuse_text(position=position, current=current, radius=radius)
    p, i, r0, big_r, rho = _wires(position, current, radius)
    x = _points(points)
    img, i_img, const = _images(p, i, big_r, rho)
    a_img, b_img = _line(x, img, i_img) if len(img) else (np.zeros(len(x)), np.zeros((len(x), 2)))
    pot = a_img + const
    bvec = b_img.copy()
    # each conductor: a line current outside its disc, the uniform-disc field inside
    for k in range(len(p)):
        d = x - p[k]
        s2 = np.sum(d * d, axis=1)
        inside = s2 < r0 ** 2
        safe = np.where(inside, r0 ** 2, s2)
        line_a = -(mu_0 * i[k] / (4 * np.pi)) * np.log(safe)
        disc_a = -(mu_0 * i[k] / (2 * np.pi)) * np.log(r0) + mu_0 * i[k] / (4 * np.pi) * (1 - s2 / r0 ** 2)
        pot = pot + np.where(inside, disc_a, line_a)
        perp = np.column_stack([-d[:, 1], d[:, 0]])
        bvec = bvec + mu_0 * i[k] / (2 * np.pi) * perp / np.where(inside, r0 ** 2, s2)[:, None]
    jz = np.zeros(len(x))
    for k in range(len(p)):
        jz = np.where(np.sum((x - p[k]) ** 2, axis=1) < r0 ** 2, i[k] / (np.pi * r0 ** 2), jz)
    return MagnetostaticFields(pot, bvec, bvec / mu_0, jz, np.ones(len(x)))


def wire_forces(*, position, current, radius):
    """(S,2) force per metre (N/m) on each conductor: I z x B_ext at its centre (other wires and every image)."""
    refuse_text(position=position, current=current, radius=radius)
    p, i, r0, big_r, rho = _wires(position, current, radius)
    img, i_img, _ = _images(p, i, big_r, rho)
    out = np.zeros_like(p)
    for k in range(len(p)):
        others = np.arange(len(p)) != k
        q = np.vstack([p[others], img]) if len(img) else p[others]
        iq = np.concatenate([i[others], i_img]) if len(img) else i[others]
        out[k] = _force_from(p[k], i[k], q, iq) if len(q) else 0.0
    return out


def _wire_coenergy(p, i, r0, big_r):
    """W' per metre = 1/2 sum_k I_k <A>_k (disc mean of A on conductor k); used by the tests' virtual work."""
    rho = np.hypot(p[:, 0], p[:, 1])
    img, i_img, const = _images(p, i, big_r, rho)
    total = 0.0
    for k in range(len(p)):
        others = np.arange(len(p)) != k
        a_o = _line(p[k][None, :], p[others], i[others])[0][0] if np.any(others) else 0.0
        a_i = _line(p[k][None, :], img, i_img)[0][0] if len(img) else 0.0
        self_mean = -(mu_0 * i[k] / (2 * np.pi)) * np.log(r0) + mu_0 * i[k] / (8 * np.pi)
        total += 0.5 * i[k] * (a_o + a_i + const + self_mean)
    return float(total)


# ---- F1': wire near a permeable cylinder --------------------------------------------------------------------------

def _near(position, current, radius, relative_permeability):
    p = _vec(position, "position", 2)
    cur = _real(current, "current", positive=False)
    a = _real(radius, "radius")
    if np.asarray(relative_permeability).dtype.kind == "c":
        raise ValueError("relative_permeability must be real")
    mu_r = _real(relative_permeability, "relative_permeability")
    d = float(np.hypot(*p))
    if not d > a:
        raise ValueError("the line current must lie outside the cylinder")
    return p, cur, a, mu_r, d, (mu_r - 1) / (mu_r + 1)


def wire_near_cylinder_fields(points, *, position, current, radius, relative_permeability):
    """A_z and B for a line current at ``position`` outside a cylinder of ``radius`` and mu_r centred at the origin."""
    refuse_text(position=position, current=current, radius=radius, relative_permeability=relative_permeability)
    p, cur, a, mu_r, d, kappa = _near(position, current, radius, relative_permeability)
    x = _points(points)
    inside = np.hypot(x[:, 0], x[:, 1]) < a
    ps = a * a * p / d ** 2
    a_out, b_out = _line(x, np.array([p, ps, [0.0, 0.0]]), cur * np.array([1.0, kappa, -kappa]))
    a_in, b_in = _line(x, p[None, :], np.array([cur * (1 + kappa)]))
    a_in = a_in + mu_0 * cur * kappa / (2 * np.pi) * np.log(d)
    pot = np.where(inside, a_in, a_out)
    bvec = np.where(inside[:, None], b_in, b_out)
    mur = np.where(inside, mu_r, 1.0)
    return MagnetostaticFields(pot, bvec, bvec / (mu_0 * mur)[:, None], np.zeros(len(x)), mur)


def wire_near_cylinder_force(*, position, current, radius, relative_permeability):
    """(2,) force per metre (N/m) on the line current: from the images kappa I at p* and -kappa I at the centre."""
    refuse_text(position=position, current=current, radius=radius, relative_permeability=relative_permeability)
    p, cur, a, mu_r, d, kappa = _near(position, current, radius, relative_permeability)
    return _force_from(p, cur, np.array([a * a * p / d ** 2, [0.0, 0.0]]), cur * np.array([kappa, -kappa]))


# ---- F2, T1: magnet cylinder --------------------------------------------------------------------------------------

def _magnet2(radius, remanent_flux_density, recoil_relative_permeability, magnetic_flux_density):
    a = _real(radius, "radius")
    br = _vec(remanent_flux_density, "remanent_flux_density", 2)
    mu_rec = _mu_rec(recoil_relative_permeability)
    b0 = np.zeros(2) if magnetic_flux_density is None else _vec(magnetic_flux_density, "magnetic_flux_density", 2)
    h0 = b0 / mu_0
    h_in = (2 * mu_0 * h0 - br) / (mu_0 * (1 + mu_rec))
    m = 2 * np.pi * a ** 2 * (h0 - h_in)
    return a, br, mu_rec, b0, h_in, m


def _dipole2(x, m, centre):
    """A_z and B of the 2D dipole m (A m per metre) at ``centre``."""
    d = x - centre
    r2 = np.sum(d * d, axis=1)
    a = mu_0 * (m[0] * d[:, 1] - m[1] * d[:, 0]) / (2 * np.pi * r2)
    md = d @ m
    b = mu_0 * (2 * md[:, None] * d / r2[:, None] - m[None, :]) / (2 * np.pi * r2[:, None])
    return a, b


def magnet_cylinder_fields(points, *, radius, remanent_flux_density, recoil_relative_permeability=1.0,
                           magnetic_flux_density=None):
    """A_z, B, H of a magnet cylinder at the origin (B_r in the plane), optionally in a uniform applied field B0."""
    refuse_text(radius=radius, remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability, magnetic_flux_density=magnetic_flux_density)
    a, br, mu_rec, b0, h_in, m = _magnet2(radius, remanent_flux_density, recoil_relative_permeability,
                                          magnetic_flux_density)
    x = _points(points)
    inside = np.sum(x * x, axis=1) < a * a
    b_in = mu_0 * mu_rec * h_in + br
    a_dip, b_dip = _dipole2(np.where(inside[:, None], a, x), m, np.zeros(2))
    pot = np.where(inside, b_in[0] * x[:, 1] - b_in[1] * x[:, 0], b0[0] * x[:, 1] - b0[1] * x[:, 0] + a_dip)
    bvec = np.where(inside[:, None], b_in[None, :], b0[None, :] + b_dip)
    hvec = np.where(inside[:, None], h_in[None, :], bvec / mu_0)
    return MagnetostaticFields(pot, bvec, hvec, np.zeros(len(x)), np.where(inside, mu_rec, 1.0))


def magnet_cylinder_response(*, radius, remanent_flux_density, recoil_relative_permeability=1.0,
                             magnetic_flux_density=None):
    """Dipole moment per metre m = 2 pi a^2 (H0 - H_in) and the torque per metre (m x B0)_z about the axis."""
    refuse_text(radius=radius, remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability, magnetic_flux_density=magnetic_flux_density)
    a, br, mu_rec, b0, h_in, m = _magnet2(radius, remanent_flux_density, recoil_relative_permeability,
                                          magnetic_flux_density)
    return MagnetResponse(m, float(m[0] * b0[1] - m[1] * b0[0]))


def _shell(n, a, big_r, br, mu_rec, kind):
    """H_in, C, D of the cos(theta) mode around a centred magnet (2D n = 2, sphere n = 3) and the energy within R."""
    if not big_r > a:
        raise ValueError("the outer radius R must exceed the magnet radius")
    # unknowns (H_in, C, D); phi = (-C rho + D rho^(1-n)) cos(theta) outside, -H_in rho cos(theta) inside
    rows = [[-a, a, -a ** (1 - n)],                                      # phi continuous at a
            [mu_0 * mu_rec, -mu_0, -mu_0 * (n - 1) * a ** (-n)]]          # B_n continuous at a (B_r moved right)
    rhs = [0.0, -br]
    if kind == "open":
        rows.append([0.0, 1.0, 0.0])
    elif kind == "flux_wall":
        rows.append([0.0, 1.0, (n - 1) * big_r ** (-n)])
    elif kind == "natural":
        rows.append([0.0, -big_r, big_r ** (1 - n)])
    else:
        raise ValueError('kind must be "open", "flux_wall" or "natural"')
    rhs.append(0.0)
    h_in, c, d = np.linalg.solve(np.array(rows), np.array(rhs))
    if n == 2:
        v_in = np.pi * a ** 2
        shell = np.pi * (c * c * (big_r ** 2 - a ** 2) + d * d * (1 / a ** 2 - 1 / big_r ** 2))
    else:
        v_in = 4 * np.pi * a ** 3 / 3
        shell = np.pi * (4 / 3 * c * c * (big_r ** 3 - a ** 3) + 8 / 3 * d * d * (1 / a ** 3 - 1 / big_r ** 3))
    return h_in, c, d, 0.5 * mu_0 * mu_rec * h_in ** 2 * v_in + 0.5 * mu_0 * shell


def magnet_cylinder_energy(*, position, remanent_flux_density, recoil_relative_permeability=1.0, kind="open"):
    """Energy per metre (J/m) 1/2 integral nu |B - B_r|^2 within radius R of a centred magnet cylinder.

    position: (a, R), the magnet radius and the outer radius; kind: the boundary at R ("open", "flux_wall", "natural").
    """
    refuse_text(position=position, remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability)
    a, big_r = pair(position, "position")
    a, big_r = _real(a, "position[0]"), _real(big_r, "position[1]")
    br = _vec(remanent_flux_density, "remanent_flux_density", 2)
    return float(_shell(2, a, big_r, float(np.hypot(*br)), _mu_rec(recoil_relative_permeability), kind)[3])


# ---- F3: magnet cylinder above iron --------------------------------------------------------------------------------

def _rigid(recoil_relative_permeability):
    mu_rec = _mu_rec(recoil_relative_permeability)
    if mu_rec != 1.0:
        raise ValueError("a magnet with recoil_relative_permeability != 1 above an infinitely permeable plane has no "
                         "closed form (its image re-magnetizes it); refsol provides only mu_rec = 1")
    return mu_rec


def magnet_cylinder_above_iron_fields(points, *, radius, remanent_flux_density, position,
                                      recoil_relative_permeability=1.0):
    """Fields for y >= 0 of the rigid magnet cylinder centred at (0, h) (``position`` = h) above the mu = inf plane y = 0."""
    refuse_text(radius=radius, remanent_flux_density=remanent_flux_density, position=position,
                recoil_relative_permeability=recoil_relative_permeability)
    _rigid(recoil_relative_permeability)
    a = _real(radius, "radius")
    h = _real(position, "position")
    if not h > a:
        raise ValueError("the magnet must lie above the plane: h > a")
    x = _points(points)
    if np.any(x[:, 1] < 0):
        raise ValueError("points must lie in y >= 0")
    own = magnet_cylinder_fields(x - np.array([0.0, h]), radius=a, remanent_flux_density=remanent_flux_density)
    m = magnet_cylinder_response(radius=a, remanent_flux_density=remanent_flux_density).magnetic_dipole_moment_per_depth
    a_img, b_img = _dipole2(x, np.array([-m[0], m[1]]), np.array([0.0, -h]))
    bvec = own.magnetic_flux_density + b_img
    br = _vec(remanent_flux_density, "remanent_flux_density", 2)
    inside = np.sum((x - np.array([0.0, h])) ** 2, axis=1) < a * a
    hvec = np.where(inside[:, None], (bvec - br) / mu_0, bvec / mu_0)
    return MagnetostaticFields(own.magnetic_vector_potential + a_img, bvec, hvec, np.zeros(len(x)), np.ones(len(x)))


def _grad_m_dot_dipole2(m, mi, r):
    """grad_r of m . B(r) for the 2D dipole mi at the origin: mu0/(2 pi) grad[2 (mi.r)(m.r)/r^4 - (m.mi)/r^2]."""
    r2 = r @ r
    mr, mir = m @ r, mi @ r
    return mu_0 / (2 * np.pi) * (2 * (mi * mr + m * mir) / r2 ** 2 - 8 * mir * mr * r / r2 ** 3
                                 + 2 * (m @ mi) * r / r2 ** 2)


def magnet_cylinder_above_iron_force(*, radius, remanent_flux_density, position, recoil_relative_permeability=1.0):
    """(2,) force per metre (N/m) on the rigid magnet at height h: grad(m . B_img) at its centre.

    For B_r along y: F_y = -mu0 m^2/(pi (2h)^3) with m = pi a^2 B_r/mu0 (attraction).
    """
    refuse_text(radius=radius, remanent_flux_density=remanent_flux_density, position=position,
                recoil_relative_permeability=recoil_relative_permeability)
    _rigid(recoil_relative_permeability)
    a = _real(radius, "radius")
    h = _real(position, "position")
    if not h > a:
        raise ValueError("the magnet must lie above the plane: h > a")
    m = magnet_cylinder_response(radius=a, remanent_flux_density=remanent_flux_density).magnetic_dipole_moment_per_depth
    return _grad_m_dot_dipole2(m, np.array([-m[0], m[1]]), np.array([0.0, 2 * h]))


# ---- A1, A2: magnet sphere ------------------------------------------------------------------------------------------

def _sphere(radius, remanent_flux_density, recoil_relative_permeability):
    a = _real(radius, "radius")
    br = _real(remanent_flux_density, "remanent_flux_density", positive=False)
    mu_rec = _mu_rec(recoil_relative_permeability)
    h_in = -br / (mu_0 * (2 + mu_rec))
    return a, br, mu_rec, h_in, 4 * np.pi * a ** 3 * br / (mu_0 * (2 + mu_rec))


def magnet_sphere_fields(points, *, radius, remanent_flux_density, recoil_relative_permeability=1.0):
    """A_phi, B and H at (r, z) points of a sphere at the origin magnetized along z (``remanent_flux_density`` = B_r_z)."""
    refuse_text(radius=radius, remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability)
    a, br, mu_rec, h_in, m = _sphere(radius, remanent_flux_density, recoil_relative_permeability)
    x = _points(points)
    if np.any(x[:, 0] < 0):
        raise ValueError("points are (r, z) with r >= 0")
    r, z = x[:, 0], x[:, 1]
    rho2 = r * r + z * z
    inside = rho2 < a * a
    b_in = mu_0 * mu_rec * h_in + br
    rho = np.sqrt(np.where(inside, a * a, rho2))
    k = mu_0 * m / (4 * np.pi * rho ** 5)
    b_out = np.column_stack([3 * k * r * z, k * (3 * z * z - rho ** 2)])
    pot = np.where(inside, b_in * r / 2, mu_0 * m * r / (4 * np.pi * rho ** 3))
    bvec = np.where(inside[:, None], np.column_stack([0 * r, 0 * r + b_in]), b_out)
    hvec = np.where(inside[:, None], np.column_stack([0 * r, 0 * r + h_in]), bvec / mu_0)
    return MagnetostaticFields(pot, bvec, hvec, np.zeros(len(r)), np.where(inside, mu_rec, 1.0))


def magnet_sphere_energy(*, position, remanent_flux_density, recoil_relative_permeability=1.0, kind="open"):
    """Energy (J) 1/2 integral nu |B - B_r|^2 within the sphere of radius R of a centred magnet sphere; position = (a, R)."""
    refuse_text(position=position, remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability)
    a, big_r = pair(position, "position")
    a, big_r = _real(a, "position[0]"), _real(big_r, "position[1]")
    br = _real(remanent_flux_density, "remanent_flux_density", positive=False)
    return float(_shell(3, a, big_r, br, _mu_rec(recoil_relative_permeability), kind)[3])


def magnet_sphere_above_iron_force(*, radius, remanent_flux_density, position, recoil_relative_permeability=1.0):
    """F_z (N) on the rigid magnet sphere centred at height h above the mu = inf plane z = 0: -3 mu0 m^2/(2 pi (2h)^4)."""
    refuse_text(radius=radius, remanent_flux_density=remanent_flux_density, position=position,
                recoil_relative_permeability=recoil_relative_permeability)
    _rigid(recoil_relative_permeability)
    a, br, mu_rec, h_in, m = _sphere(radius, remanent_flux_density, 1.0)
    h = _real(position, "position")
    if not h > a:
        raise ValueError("the magnet must lie above the plane: h > a")
    return float(-3 * mu_0 * m * m / (2 * np.pi * (2 * h) ** 4))
