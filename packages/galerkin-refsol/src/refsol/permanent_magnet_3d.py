# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form 3D magnetostatics of uniformly magnetized spheres: fields, forces, torques and energy.

Magnet model: B = mu0 mu_rec H + B_r inside a magnet (``remanent_flux_density`` B_r, uniform, any direction;
``recoil_relative_permeability`` mu_rec > 0), B = mu0 H outside; no currents. mu0 = scipy.constants.mu_0.
A dipole m at c has the field B = mu0 (3 (m.u) u - m)/(4 pi |x - c|^3), u = (x - c)/|x - c|.

sphere                  a sphere of radius a at c, optionally in a uniform applied field B0 = mu0 H0
                        (``magnetic_flux_density``): H_in = (3 H0 - B_r/mu0)/(mu_rec + 2) uniform,
                        B_in = mu0 mu_rec H_in + B_r; outside B = B0 + the dipole field of
                        m = 4 pi a^3 (H0 - H_in). Points with |x - c| < a are inside.
sphere_energy           the energy W = 1/2 int nu |B - B_r|^2 over all space (nu = 1/mu), B0 = 0:
                        W = 1/2 mu0 mu_rec H_in^2 (4 pi a^3/3) + mu0 |m|^2/(12 pi a^3).
sphere_in_flux_wall     the same magnet (B0 = 0) at the centre of a spherical wall r = R with B.n = 0 (a flux
                        wall): between a and R the potential is phi = (C r + D/r^2) cos(theta) (theta from B_r),
                        C = 2 D/R^3, D = |B_r|/(mu0 (2/a^3 - 2/R^3 + mu_rec (2/R^3 + 1/a^3))),
                        H_in = -D (2/R^3 + 1/a^3) along B_r; W = 1/2 mu0 mu_rec H_in^2 (4 pi a^3/3)
                        + (2 pi mu0/3) (C^2 (R^3 - a^3) + 2 D^2 (1/a^3 - 1/R^3)). R -> infinity gives sphere.
two_spheres             two spheres with mu_rec = 1 (rigid magnetization): the field of each is exactly its dipole
                        field outside it and harmonic inside the other, so (mean value) the force and torque on
                        sphere 2 are F2 = grad(m2.B1)(c2) and tau2 = m2 x B1(c2) (about c2), exactly:
                        F2 = 3 mu0/(4 pi d^4) [(m1.u) m2 + (m2.u) m1 + (m1.m2) u - 5 (m1.u)(m2.u) u], u = (c2 - c1)/d.
two_spheres_fields      the superposed B and H of two_spheres' magnets, everywhere (rigid magnetization).
sphere_above_iron       a sphere with mu_rec = 1 above the mu = infinity half-space z < 0 (centre height h > a):
                        image dipole (-m_x, -m_y, m_z) at (c_x, c_y, -h); F = grad(m.B_img)(c), tau = m x B_img(c);
                        for m along z, F_z = -3 mu0 m^2/(2 pi (2 h)^4). Fields for z >= 0 (sphere plus image).
sphere_in_uniform_field the torque m x B0 on a sphere in a uniform B0 (the induced part of m is parallel to B0
                        and adds none); the net force is zero.

mu_rec != 1 is refused for two_spheres and sphere_above_iron: there each magnet is magnetized again by the other
(or by its image), an infinite series that refsol does not truncate.

Package-private helpers for the self-consistency tests (no registry names): _vector_potential (the Coulomb-gauge
A of sphere: B_in x (x - c)/2 inside, B0 x (x - c)/2 + mu0 m x (x - c)/(4 pi |x - c|^3) outside), and the
co-energies whose position or angle derivatives give the forces and torques at fixed magnetization:
_coenergy_two_spheres = m2.B1(c2), _coenergy_above_iron = m.B_img(c)/2, _coenergy_uniform_field = m_r.B0 with
m_r = 4 pi a^3 B_r/(mu0 (2 + mu_rec)); and _coenergy_sphere = -W, the co-energy
int (int_0^H B dH') dV of an isolated sphere (it is -W because int B.H dV = 0 without currents).

All quantities SI, keyword-only registry names after ``points``; a str for a quantity raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.constants import mu_0 as MU0

from ._checks import pair, refuse_text

__all__ = ["SphereMagnet", "MagnetFields", "FluxWallSphere", "TwoSpheres", "SphereAboveIron", "UniformFieldTorque",
           "CuboidMagnet", "TwoCuboids", "sphere", "sphere_energy", "sphere_in_flux_wall", "two_spheres",
           "two_spheres_fields", "sphere_above_iron", "sphere_in_uniform_field", "cuboid", "two_cuboids",
           "two_cuboids_fields", "CylinderMagnet", "cylinder"]


@dataclass
class SphereMagnet:
    magnetic_flux_density: np.ndarray       # (N, 3) T
    magnetic_field: np.ndarray              # (N, 3) A/m
    magnetic_moment: np.ndarray             # (3,) A m^2, m = 4 pi a^3 (H0 - H_in)


@dataclass
class MagnetFields:
    magnetic_flux_density: np.ndarray       # (N, 3) T
    magnetic_field: np.ndarray              # (N, 3) A/m


@dataclass
class FluxWallSphere:
    magnetic_flux_density: np.ndarray       # (N, 3) T, points with |x - c| <= R
    magnetic_field: np.ndarray              # (N, 3) A/m
    magnetic_energy: float                  # J inside the wall


@dataclass
class TwoSpheres:
    force: np.ndarray                       # (2, 3) N on sphere 1 and on sphere 2
    moment: np.ndarray                      # (2, 3) N m about each centre (or moment_origin)
    magnetic_moment: np.ndarray             # (2, 3) A m^2


@dataclass
class SphereAboveIron:
    magnetic_flux_density: np.ndarray       # (N, 3) T for z >= 0
    magnetic_field: np.ndarray              # (N, 3) A/m
    force: np.ndarray                       # (3,) N
    moment: np.ndarray                      # (3,) N m about the centre
    magnetic_moment: np.ndarray             # (3,) A m^2


@dataclass
class UniformFieldTorque:
    force: np.ndarray                       # (3,) N, zero
    moment: np.ndarray                      # (3,) N m about the centre
    magnetic_moment: np.ndarray             # (3,) A m^2, the total moment (remanent and induced)


# ---- checks --------------------------------------------------------------------------------------------------------

def _real(value, name, positive=False):
    if isinstance(value, bool) or np.ndim(value) != 0 or np.iscomplexobj(value):
        raise ValueError(f"{name} must be a real scalar")
    value = float(value)
    if not math.isfinite(value) or (positive and value <= 0.0):
        raise ValueError(f"{name} must be finite" + (" and > 0" if positive else ""))
    return value


def _vector(value, name, shape=(3,)):
    if np.iscomplexobj(value):
        raise ValueError(f"{name} must be real")
    array = np.asarray(value, dtype=float)
    if array.shape != shape or not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must be finite with shape {shape}")
    return array


def _points(points):
    array = np.asarray(points, dtype=float)
    if array.ndim != 2 or array.shape[1] != 3 or not np.all(np.isfinite(array)):
        raise ValueError("points must be a finite (N, 3) array")
    return array


def _rigid(value):
    mu = _real(value, "recoil_relative_permeability", positive=True)
    if mu != 1.0:
        raise ValueError("recoil_relative_permeability must be 1 here: with mu_rec != 1 each magnet is magnetized "
                         "again by the other (or its image), an infinite series refsol does not truncate")


# ---- the dipole ----------------------------------------------------------------------------------------------------

def _dipole_b(x, c, m):
    """(N, 3) B of a dipole m at c."""
    r = x - c
    d = np.linalg.norm(r, axis=1)[:, None]
    u = r / d
    return MU0 * (3 * (u @ m)[:, None] * u - m) / (4 * math.pi * d ** 3)


def _dipole_force(c1, m1, c2, m2):
    """Force on dipole 2 from dipole 1: grad(m2 . B1) at c2."""
    r = c2 - c1
    d = float(np.linalg.norm(r))
    u = r / d
    a, b = float(m1 @ u), float(m2 @ u)
    return 3 * MU0 / (4 * math.pi * d ** 4) * (a * m2 + b * m1 + float(m1 @ m2) * u - 5 * a * b * u)


def _sphere_state(radius, remanent, mu_rec, applied):
    """(H_in, B_in, m) of a sphere in a uniform applied B0."""
    h0 = applied / MU0
    h_in = (3 * h0 - remanent / MU0) / (mu_rec + 2)
    b_in = MU0 * mu_rec * h_in + remanent
    m = 4 * math.pi * radius ** 3 * (h0 - h_in)
    return h_in, b_in, m


def _check_sphere(radius, position, remanent_flux_density, recoil_relative_permeability, magnetic_flux_density):
    refuse_text(radius=radius, position=position, remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability,
                magnetic_flux_density=magnetic_flux_density)
    return (_real(radius, "radius", positive=True), _vector(position, "position"),
            _vector(remanent_flux_density, "remanent_flux_density"),
            _real(recoil_relative_permeability, "recoil_relative_permeability", positive=True),
            _vector(magnetic_flux_density, "magnetic_flux_density"))


# ---- public ----------------------------------------------------------------------------------------------------------

def sphere(points, *, radius, position, remanent_flux_density, recoil_relative_permeability=1.0,
           magnetic_flux_density=None) -> SphereMagnet:
    """Fields of a uniformly magnetized sphere, optionally in a uniform applied B0 (``magnetic_flux_density``;
    None: no applied field)."""
    refuse_text(points=points, magnetic_flux_density=magnetic_flux_density)
    if magnetic_flux_density is None:
        magnetic_flux_density = (0.0, 0.0, 0.0)
    a, c, br, mu, b0 = _check_sphere(radius, position, remanent_flux_density, recoil_relative_permeability,
                                     magnetic_flux_density)
    x = _points(points)
    h_in, b_in, m = _sphere_state(a, br, mu, b0)
    inside = np.linalg.norm(x - c, axis=1) < a
    b = np.empty_like(x)
    h = np.empty_like(x)
    b[inside], h[inside] = b_in, h_in
    out = ~inside
    if out.any():
        b[out] = b0 + _dipole_b(x[out], c, m)
        h[out] = b[out] / MU0
    return SphereMagnet(b, h, m)


def sphere_energy(*, radius, remanent_flux_density, recoil_relative_permeability=1.0) -> float:
    """``magnetic_energy`` W = 1/2 int nu |B - B_r|^2 over all space of an isolated sphere (J)."""
    a, _, br, mu, _ = _check_sphere(radius, (0.0, 0.0, 0.0), remanent_flux_density, recoil_relative_permeability,
                                    (0.0, 0.0, 0.0))
    h_in, _, m = _sphere_state(a, br, mu, np.zeros(3))
    return float(0.5 * MU0 * mu * (h_in @ h_in) * 4 * math.pi * a ** 3 / 3 + MU0 * (m @ m) / (12 * math.pi * a ** 3))


def _flux_wall_coefficients(a, wall, br, mu):
    norm = float(np.linalg.norm(br))
    d = norm / (MU0 * (2 / a ** 3 - 2 / wall ** 3 + mu * (2 / wall ** 3 + 1 / a ** 3)))
    return 2 * d / wall ** 3, d, -d * (2 / wall ** 3 + 1 / a ** 3)


def sphere_in_flux_wall(points, *, radius, position, remanent_flux_density,
                        recoil_relative_permeability=1.0) -> FluxWallSphere:
    """A sphere (``radius`` = (a, R)) centred in a spherical flux wall r = R (B.n = 0 there); B0 = 0."""
    refuse_text(points=points, radius=radius)
    a, wall = (_real(r, "radius", positive=True) for r in pair(radius, "radius"))
    if not a < wall:
        raise ValueError("radius must be (magnet, wall) with magnet < wall")
    _, c, br, mu, _ = _check_sphere(a, position, remanent_flux_density, recoil_relative_permeability,
                                    (0.0, 0.0, 0.0))
    x = _points(points)
    r = np.linalg.norm(x - c, axis=1)
    if np.any(r > wall * (1 + 1e-12)):
        raise ValueError("points must lie inside the wall: |x - position| <= radius[1]")
    norm = float(np.linalg.norm(br))
    if norm == 0.0:
        return FluxWallSphere(np.zeros_like(x), np.zeros_like(x), 0.0)
    e = br / norm
    cc, dd, hi = _flux_wall_coefficients(a, wall, br, mu)
    inside = r < a
    h = np.empty_like(x)
    h[inside] = hi * e
    out = ~inside
    if out.any():
        rel = x[out] - c
        rr = r[out][:, None]
        u = rel / rr
        h[out] = -cc * e + dd * (3 * (u @ e)[:, None] * u - e) / rr ** 3
    b = MU0 * h
    b[inside] = MU0 * mu * h[inside] + br                          # B_in = mu0 mu_rec H_in + B_r
    energy = (0.5 * MU0 * mu * hi ** 2 * 4 * math.pi * a ** 3 / 3
              + 2 * math.pi * MU0 / 3 * (cc ** 2 * (wall ** 3 - a ** 3) + 2 * dd ** 2 * (1 / a ** 3 - 1 / wall ** 3)))
    return FluxWallSphere(b, h, float(energy))


def _two(radius, position, remanent_flux_density, recoil_relative_permeability):
    refuse_text(radius=radius, position=position, remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability)
    _rigid(recoil_relative_permeability)
    radii = [_real(r, "radius", positive=True) for r in pair(radius, "radius")]
    c = _vector(position, "position", (2, 3))
    br = _vector(remanent_flux_density, "remanent_flux_density", (2, 3))
    if not np.linalg.norm(c[1] - c[0]) > radii[0] + radii[1]:
        raise ValueError("the spheres must not touch or overlap: |position[1] - position[0]| > radius[0] + radius[1]")
    m = np.array([4 * math.pi * a ** 3 * b / (3 * MU0) for a, b in zip(radii, br)])
    return radii, c, br, m


def two_spheres(*, radius, position, remanent_flux_density, recoil_relative_permeability=1.0,
                moment_origin=None) -> TwoSpheres:
    """Forces and torques between two rigidly magnetized spheres (mu_rec = 1)."""
    refuse_text(moment_origin=moment_origin)
    _, c, _, m = _two(radius, position, remanent_flux_density, recoil_relative_permeability)
    f2 = _dipole_force(c[0], m[0], c[1], m[1])
    force = np.array([-f2, f2])
    b_at = [_dipole_b(c[1:2], c[0], m[0])[0], _dipole_b(c[0:1], c[1], m[1])[0]]   # B1 at c2, B2 at c1
    moment = np.array([np.cross(m[0], b_at[1]), np.cross(m[1], b_at[0])])
    if moment_origin is not None:
        origin = _vector(moment_origin, "moment_origin")
        moment = moment + np.cross(c - origin, force)
    return TwoSpheres(force, moment, m)


def two_spheres_fields(points, *, radius, position, remanent_flux_density,
                       recoil_relative_permeability=1.0) -> MagnetFields:
    """B and H of two rigidly magnetized spheres (mu_rec = 1), superposed, everywhere."""
    refuse_text(points=points)
    radii, c, br, _ = _two(radius, position, remanent_flux_density, recoil_relative_permeability)
    b = np.zeros((len(_points(points)), 3))
    h = np.zeros_like(b)
    for a, ci, bri in zip(radii, c, br):
        part = sphere(points, radius=a, position=ci, remanent_flux_density=bri)
        b += part.magnetic_flux_density
        h += part.magnetic_field
    return MagnetFields(b, h)


def sphere_above_iron(points, *, radius, position, remanent_flux_density,
                      recoil_relative_permeability=1.0) -> SphereAboveIron:
    """A rigid sphere (mu_rec = 1) above the mu = infinity half-space z < 0; fields for z >= 0."""
    refuse_text(points=points)
    a, c, br, mu, _ = _check_sphere(radius, position, remanent_flux_density, recoil_relative_permeability,
                                    (0.0, 0.0, 0.0))
    _rigid(mu)
    if not c[2] > a:
        raise ValueError("the sphere must lie above the plane: position[2] > radius")
    x = _points(points)
    if np.any(x[:, 2] < 0):
        raise ValueError("points must satisfy z >= 0 (z < 0 is the mu = infinity half-space)")
    m = 4 * math.pi * a ** 3 * br / (3 * MU0)
    mi = np.array([-m[0], -m[1], m[2]])
    ci = np.array([c[0], c[1], -c[2]])
    own = sphere(x, radius=a, position=c, remanent_flux_density=br)
    b_img = _dipole_b(x, ci, mi)
    force = _dipole_force(ci, mi, c, m)
    moment = np.cross(m, _dipole_b(c[None, :], ci, mi)[0])
    return SphereAboveIron(own.magnetic_flux_density + b_img, own.magnetic_field + b_img / MU0, force, moment, m)


def sphere_in_uniform_field(*, radius, remanent_flux_density, magnetic_flux_density,
                            recoil_relative_permeability=1.0) -> UniformFieldTorque:
    """Torque m x B0 on a sphere in a uniform B0 (``magnetic_flux_density``); the net force is zero."""
    a, _, br, mu, b0 = _check_sphere(radius, (0.0, 0.0, 0.0), remanent_flux_density, recoil_relative_permeability,
                                     magnetic_flux_density)
    _, _, m = _sphere_state(a, br, mu, b0)
    return UniformFieldTorque(np.zeros(3), np.cross(m, b0), m)


# ---- package-private: the Coulomb-gauge potential and the co-energies of the self-consistency tests ---------------

def _vector_potential(points, *, radius, position, remanent_flux_density, recoil_relative_permeability=1.0,
                      magnetic_flux_density=None):
    """(N, 3) A in T m, div A = 0, of ``sphere``; continuous at r = a."""
    if magnetic_flux_density is None:
        magnetic_flux_density = (0.0, 0.0, 0.0)
    a, c, br, mu, b0 = _check_sphere(radius, position, remanent_flux_density, recoil_relative_permeability,
                                     magnetic_flux_density)
    x = _points(points)
    _, b_in, m = _sphere_state(a, br, mu, b0)
    rel = x - c
    r = np.linalg.norm(rel, axis=1)[:, None]
    inside = (r < a)[:, 0]
    out = np.cross(b0, rel) / 2 + MU0 * np.cross(m, rel) / (4 * math.pi * np.where(r > 0, r, 1.0) ** 3)
    return np.where(inside[:, None], np.cross(b_in, rel) / 2, out)


def _coenergy_sphere(*, radius, remanent_flux_density, recoil_relative_permeability=1.0):
    return -sphere_energy(radius=radius, remanent_flux_density=remanent_flux_density,
                          recoil_relative_permeability=recoil_relative_permeability)


def _coenergy_two_spheres(*, radius, position, remanent_flux_density):
    _, c, _, m = _two(radius, position, remanent_flux_density, 1.0)
    return float(m[1] @ _dipole_b(c[1:2], c[0], m[0])[0])


def _coenergy_above_iron(*, radius, position, remanent_flux_density):
    a, c, br, _, _ = _check_sphere(radius, position, remanent_flux_density, 1.0, (0.0, 0.0, 0.0))
    m = 4 * math.pi * a ** 3 * br / (3 * MU0)
    mi = np.array([-m[0], -m[1], m[2]])
    return float(m @ _dipole_b(c[None, :], np.array([c[0], c[1], -c[2]]), mi)[0]) / 2


def _coenergy_uniform_field(*, radius, remanent_flux_density, magnetic_flux_density, recoil_relative_permeability=1.0):
    a, _, br, mu, b0 = _check_sphere(radius, (0.0, 0.0, 0.0), remanent_flux_density, recoil_relative_permeability,
                                     magnetic_flux_density)
    return float(4 * math.pi * a ** 3 * br / (MU0 * (2 + mu)) @ b0)


# ---- rectangular blocks (axis-aligned cuboids, rigid magnetization) ------------------------------------------------
#
# A block with magnetization M = B_r/mu0 carries the face charge sigma = M.n on its faces (charge model). A face with
# normal along axis k at coordinate z spanning the other two axes (p, q) = (k + 1, k + 2) mod 3 has the potential
# phi = sigma/(4 pi) int 1/|x - x'| dS', and H = -grad phi:
#   H_p = -sigma/(4 pi) S[ln(b + R)], H_q = -sigma/(4 pi) S[ln(a + R)], H_k = sigma/(4 pi) S[atan(a b/(c R))],
# a = x_p - p', b = x_q - q', c = x_k - z, R = |(a, b, c)|, S[f] = sum over the face's corners of s_a s_b f with
# s = +1 at the lower bound p' = p_lo and -1 at p_hi. Two faces interact with the energy U = mu0 sigma1 sigma2/(4 pi)
# K, K = int int 1/|x - x'| dS dS', and the force on face 2 is -dU/d(position of face 2). K is a signed sum over the
# corners of the difference coordinates of antiderivatives of 1/R:
#   parallel faces (both normal to k; a, b in the face, c = z2 - z1):
#     d2/da2 d2/db2 Psi_par = 1/R, Psi_par = a (b^2 - c^2)/2 ln(a + R) + b (a^2 - c^2)/2 ln(b + R)
#                                            - a b c atan(a b/(c R)) + (2 c^2 - a^2 - b^2) R/6,
#   perpendicular faces (normals k1 != k2; s1 along k1, s2 along k2, b along the third axis):
#     d/ds1 d/ds2 d2/db2 Psi_perp = 1/R, Psi_perp(s1, b, s2) = (s1 b^2/2 - s1^3/6) ln(s2 + R)
#         + (s2 b^2/2 - s2^3/6) ln(s1 + R) + s1 b s2 ln(b + R) - (s1^2 b/2) atan(b s2/(s1 R))
#         - (b^3/6) atan(s1 s2/(b R)) - (b s2^2/2) atan(s1 b/(s2 R)) - s1 s2 R/3,
# and the force uses their derivatives (each equal to the exact derivative up to terms the corner sum removes):
#   dPsi_par/da = (b^2 - c^2)/2 ln(a + R) + a b ln(b + R) - b c atan(a b/(c R)) - a R/2,
#   dPsi_par/dc = -a c ln(a + R) - b c ln(b + R) - a b atan(a b/(c R)) + c R,
#   dPsi_perp/ds1 = (b^2 - s1^2)/2 ln(s2 + R) + b s2 ln(b + R) - s1 b atan(b s2/(s1 R)) - s2 R/2,
#   dPsi_perp/db = s1 b ln(s2 + R) + b s2 ln(s1 + R) + s1 s2 ln(b + R) - (s1^2/2) atan(b s2/(s1 R))
#                  - (b^2/2) atan(s1 s2/(b R)) - (s2^2/2) atan(s1 b/(s2 R))   (Nagy's prism kernel).
# Stable forms: ln(x + R) = ln(y^2 + z^2) - ln(R - x) for x < 0; a term whose coefficient vanishes where its
# logarithm or arctangent is singular is taken as 0 there (c ln c -> 0 and the like).

_DPS = 32           # working precision of the block corner sums (mpmath); see the module text


def _mpmath():
    try:
        import mpmath
    except ImportError as exc:                       # pragma: no cover - depends on the environment
        raise ImportError("refsol.permanent_magnet_3d's blocks need mpmath (an optional dependency): their corner "
                          "sums cancel to about (distance/size)^3 of their terms and are evaluated with "
                          f"{_DPS} digits") from exc
    return mpmath


_M = None          # mpmath, bound on first use


def _lnp(x, y, z):
    """ln(x + R), R = |(x, y, z)|, without cancellation for x < 0 (0 where it is singular: y = z = 0, x <= 0)."""
    r = _M.sqrt(x * x + y * y + z * z)
    if x >= 0:
        return _M.log(x + r) if x + r > 0 else 0
    rho2 = y * y + z * z
    return (_M.log(rho2) if rho2 > 0 else 0) - _M.log(r - x)


def _at(num, den):
    """atan(num/den), 0 where den = 0 (every caller's coefficient vanishes there)."""
    return _M.atan(num / den) if den != 0 else 0


def _psi_par(a, b, c):
    r = _M.sqrt(a * a + b * b + c * c)
    return (a * (b * b - c * c) / 2 * _lnp(a, b, c) + b * (a * a - c * c) / 2 * _lnp(b, a, c)
            - a * b * c * _at(a * b, c * r) + (2 * c * c - a * a - b * b) * r / 6)


def _dpsi_par_da(a, b, c):
    r = _M.sqrt(a * a + b * b + c * c)
    return (b * b - c * c) / 2 * _lnp(a, b, c) + a * b * _lnp(b, a, c) - b * c * _at(a * b, c * r) - a * r / 2


def _dpsi_par_dc(a, b, c):
    r = _M.sqrt(a * a + b * b + c * c)
    return -a * c * _lnp(a, b, c) - b * c * _lnp(b, a, c) - a * b * _at(a * b, c * r) + c * r


def _psi_perp(s1, b, s2):
    r = _M.sqrt(s1 * s1 + b * b + s2 * s2)
    return ((s1 * b * b / 2 - s1 ** 3 / 6) * _lnp(s2, s1, b) + (s2 * b * b / 2 - s2 ** 3 / 6) * _lnp(s1, b, s2)
            + s1 * b * s2 * _lnp(b, s1, s2) - s1 * s1 * b / 2 * _at(b * s2, s1 * r) - b ** 3 / 6 * _at(s1 * s2, b * r)
            - b * s2 * s2 / 2 * _at(s1 * b, s2 * r) - s1 * s2 * r / 3)


def _dpsi_perp_ds1(s1, b, s2):
    r = _M.sqrt(s1 * s1 + b * b + s2 * s2)
    return ((b * b - s1 * s1) / 2 * _lnp(s2, s1, b) + b * s2 * _lnp(b, s1, s2) - s1 * b * _at(b * s2, s1 * r)
            - s2 * r / 2)


def _dpsi_perp_db(s1, b, s2):
    r = _M.sqrt(s1 * s1 + b * b + s2 * s2)
    return (s1 * b * _lnp(s2, s1, b) + b * s2 * _lnp(s1, b, s2) + s1 * s2 * _lnp(b, s1, s2)
            - s1 * s1 / 2 * _at(b * s2, s1 * r) - b * b / 2 * _at(s1 * s2, b * r) - s2 * s2 / 2 * _at(s1 * b, s2 * r))


def _faces(lo, hi, m):
    """Charged faces of a block: (axis k, coordinate z, sigma) for sigma = +-M_k on the faces normal to k."""
    return [(k, z, s * m[k]) for k in range(3) if m[k] != 0.0 for z, s in ((hi[k], 1.0), (lo[k], -1.0))]


def _lnp_v(x, y, z):
    """Vectorized _lnp."""
    r = np.sqrt(x * x + y * y + z * z)
    rho2 = y * y + z * z
    with np.errstate(divide="ignore", invalid="ignore"):
        pos = np.where(x + r > 0, np.log(np.where(x >= 0, x + r, 1.0)), 0.0)
        neg = np.where(rho2 > 0, np.log(np.where(rho2 > 0, rho2, 1.0)), 0.0) - np.log(np.where(x < 0, r - x, 1.0))
    return np.where(x >= 0, pos, neg)


def _block_h_fast(x, lo, hi, m):
    """Double-precision H at the points x (N, 3) of a block (vectorized; private, for quadrature in tests only:
    its corner sums lose about (distance/size)^3 of the 16 digits)."""
    x = np.atleast_2d(x)
    h = np.zeros((len(x), 3))
    for k, z, sigma in _faces(lo, hi, m):
        p, q = (k + 1) % 3, (k + 2) % 3
        c = x[:, k] - z
        for pp, sa in ((lo[p], 1.0), (hi[p], -1.0)):
            a = x[:, p] - pp
            for qq, sb in ((lo[q], 1.0), (hi[q], -1.0)):
                b = x[:, q] - qq
                s = sa * sb * sigma / (4 * math.pi)
                r = np.sqrt(a * a + b * b + c * c)
                h[:, p] -= s * _lnp_v(b, a, c)
                h[:, q] -= s * _lnp_v(a, b, c)
                den = c * r
                with np.errstate(divide="ignore", invalid="ignore"):
                    h[:, k] += s * np.where(den != 0, np.arctan(a * b / np.where(den != 0, den, 1.0)), 0.0)
    return h


def _double(lo2, hi2, lo1, hi1):
    """Difference coordinates x2 - x1 at the corner pairs of two intervals, with the signs of a double integral."""
    return [(x2 - x1, s2 * s1) for x2, s2 in ((hi2, 1), (lo2, -1)) for x1, s1 in ((hi1, -1), (lo1, 1))]


def _pair(face1, face2, lo1, hi1, lo2, hi2):
    """(K, dK/d(shift of face 2) as a list of 3) of two charged faces (without sigma); mpmath numbers."""
    k1, z1, _ = face1
    k2, z2, _ = face2
    grad = [0, 0, 0]
    total = 0
    if k1 == k2:
        k = k1
        p, q = (k + 1) % 3, (k + 2) % 3
        c = z2 - z1
        for a, sa in _double(lo2[p], hi2[p], lo1[p], hi1[p]):
            for b, sb in _double(lo2[q], hi2[q], lo1[q], hi1[q]):
                s = sa * sb
                total += s * _psi_par(a, b, c)
                grad[p] += s * _dpsi_par_da(a, b, c)
                grad[q] += s * _dpsi_par_da(b, a, c)
                grad[k] += s * _dpsi_par_dc(a, b, c)
        return total, grad
    m = 3 - k1 - k2
    for s1, t1 in ((hi2[k1] - z1, 1), (lo2[k1] - z1, -1)):              # face 2 spans axis k1, face 1 sits at z1
        for s2, t2 in ((z2 - lo1[k2], 1), (z2 - hi1[k2], -1)):          # face 1 spans axis k2, face 2 sits at z2
            for b, tb in _double(lo2[m], hi2[m], lo1[m], hi1[m]):
                s = t1 * t2 * tb
                total += s * _psi_perp(s1, b, s2)
                grad[k1] += s * _dpsi_perp_ds1(s1, b, s2)
                grad[k2] += s * _dpsi_perp_ds1(s2, b, s1)
                grad[m] += s * _dpsi_perp_db(s1, b, s2)
    return total, grad


def _up(values):
    return [_M.mpf(float(v)) for v in values]


def _block_interaction(lo1, hi1, m1, lo2, hi2, m2):
    """(U, force on block 2) as doubles: U = mu0/(4 pi) sum sigma1 sigma2 K, F2 = -grad U; sums at _DPS digits."""
    global _M
    _M = _M or _mpmath()
    with _M.workdps(_DPS):
        lo1, hi1, m1, lo2, hi2, m2 = (_up(v) for v in (lo1, hi1, m1, lo2, hi2, m2))
        mu0 = _M.mpf(MU0)
        u, f = 0, [0, 0, 0]
        for face1 in _faces(lo1, hi1, m1):
            for face2 in _faces(lo2, hi2, m2):
                k, g = _pair(face1, face2, lo1, hi1, lo2, hi2)
                w = mu0 * face1[2] * face2[2] / (4 * _M.pi)
                u += w * k
                f = [f[i] - w * g[i] for i in range(3)]
        return float(u), np.array([float(v) for v in f])


# Torque (registration R2-3). The moment of the force density over a face of block 2 that spans axis j follows by
# parts from an antiderivative Psi^{+j} of Psi in its j-coordinate (d Psi^{+j}/dj = Psi):
#   int int (x_j - c_j) f_k dS = w sum over corners of s [-(x_j - c_j) dPsi/dk + dPsi^{+j}/dk], w = mu0 s1 s2/(4 pi),
# with x_j the corner's coordinate of face 2 and c a reference point; across the face (j along its normal) x_j is the
# face's coordinate and the moment is (x_j - c_j) F_k. The identity needs the exact derivatives (the cleaned ones above
# differ from them by terms that the x_j weight no longer removes), here generated by computer algebra and checked
# against numerical derivatives at 50 digits (2e-50):
#   Psi_par^{+a} = a^3 b/6 ln(b + R) - a^3 b/18 - a^3 R/24 + a^2 b^2/4 ln(a + R) - a^2 b c/2 atan(a b/(c R))
#       - a^2 c^2/4 ln(a + R) - 7 a b^2 R/48 - a b c^2/2 ln(b + R) + 2 a b c^2/3 + 13 a c^2 R/48 - b^4/48 ln(a + R)
#       - b^2 c^2/8 ln(a + R) - 2 b c^3/3 atan(a/c) + b c^3/6 atan(a b/(c R)) + c^4/16 ln(a + R),
#   Psi_perp^{+s1} (a = s1, c = s2) = -a^4/24 ln(c + R) + a^4/96 - a^3 b/6 atan(b c/(a R)) + a^2 b^2/4 ln(c + R)
#       - 7 a^2 b^2/48 + a^2 b c/2 ln(b + R) - a^2 b c/4 - a^2 c R/8 - a b^3/6 atan(a c/(b R)) + a b^2 c/2 ln(a + R)
#       - a b c^2/2 atan(a b/(c R)) - a c^3/6 ln(a + R) + b^4/6 ln(a^2 + b^2) - b^4/24 ln(c + R) - b^2 c R/8
#       + b c^3/3 ln(a^2 + c^2) - b c^3/6 ln(b + R) + c^3 R/12,
#   Psi_perp^{+b} (a = s1, c = s2) = -a^4/3 atan(b/a) + a^4/24 atan(b c/(a R)) - a^3 b/6 ln(c + R) + a^3 b/3
#       - a^3 c/12 ln(b + R) - a^2 b^2/4 atan(b c/(a R)) + a b^3/6 ln(c + R) - a b^3/18 + a b^2 c/2 ln(b + R)
#       - 7 a b c R/24 - a c^3/12 ln(b + R) - b^4/24 atan(a c/(b R)) + b^3 c/6 ln(a + R) - b^3 c/18
#       - b^2 c^2/4 atan(a b/(c R)) - b c^3/6 ln(a + R) + b c^3/3 - c^4/3 atan(b/c) + c^4/24 atan(a b/(c R)),
# Psi_par^{+b}(a, b, c) = Psi_par^{+a}(b, a, c) and Psi_perp^{+s2}(s1, b, s2) = Psi_perp^{+s1}(s2, b, s1). The exact
# derivatives carry rational terms whose denominators vanish where two coordinates do; every one of these functions is
# continuous, and a coordinate that is exactly 0 is evaluated at _EPS_TORQUE times the longest side instead (the
# change is of order _EPS_TORQUE ln _EPS_TORQUE of the terms). The rational terms then cancel by up to _EPS_TORQUE^2,
# so the moment sums run at _DPS_TORQUE digits.

_DPS_TORQUE = 120
_EPS_TORQUE = "1e-40"


def _grad_psi_par(a, b, c, s):
    """Exact gradient of Psi_par."""
    r, La, Lb, Lc, Tab, Tbc, Tac, Qab, Qac, Qbc, Aac, Abc, Aba = s
    da = (
        ((_M.mpf(1) / 2) * (b - c) * (b + c)) * La
        + (a * b) * Lb
        + (-b * c) * Tab
        + (
            -_M.mpf(1)
            / 2
            * a
            * (a**4 + a**2 * b**2 - a**2 * b * r + 2 * a**2 * c**2 + b**2 * c**2 + b * c**2 * r + c**4)
            / (r * (a**2 + c**2))
        )
    )
    db = (
        (a * b) * La
        + ((_M.mpf(1) / 2) * (a - c) * (a + c)) * Lb
        + (-a * c) * Tab
        + (
            -_M.mpf(1)
            / 2
            * b
            * (a**2 * b**2 + a**2 * c**2 - a * b**2 * r + a * c**2 * r + b**4 + 2 * b**2 * c**2 + c**4)
            / (r * (b**2 + c**2))
        )
    )
    dc = (
        (-a * c) * La
        + (-b * c) * Lb
        + (-a * b) * Tab
        + (
            (_M.mpf(1) / 2)
            * c
            * (
                2 * a**4 * b**2
                + 2 * a**4 * c**2
                + a**3 * b**2 * r
                - a**3 * c**2 * r
                + 2 * a**2 * b**4
                + a**2 * b**3 * r
                + 6 * a**2 * b**2 * c**2
                + a**2 * b * c**2 * r
                + 4 * a**2 * c**4
                + a * b**2 * c**2 * r
                - a * c**4 * r
                + 2 * b**4 * c**2
                - b**3 * c**2 * r
                + 4 * b**2 * c**4
                - b * c**4 * r
                + 2 * c**6
            )
            / (r * (a**2 + c**2) * (b**2 + c**2))
        )
    )
    return da, db, dc


def _grad_psi_perp(a, b, c, s):
    """Exact gradient of Psi_perp (s1, b, s2) = (a, b, c)."""
    r, La, Lb, Lc, Tab, Tbc, Tac, Qab, Qac, Qbc, Aac, Abc, Aba = s
    da = (
        (-_M.mpf(1) / 2 * (a - b) * (a + b)) * Lc
        + (-a * b) * Tbc
        + (b * c) * Lb
        + (
            -_M.mpf(1)
            / 6
            * (
                3 * a**6 * c
                + a**6 * r
                + 6 * a**4 * b**2 * c
                - 3 * a**4 * b**2 * r
                - 6 * a**4 * b * c * r
                + 6 * a**4 * c**3
                + a**4 * c**2 * r
                + 3 * a**2 * b**4 * c
                - 6 * a**2 * b**3 * c * r
                + 9 * a**2 * b**2 * c**3
                - 3 * a**2 * b**2 * c**2 * r
                + 3 * a**2 * c**5
                + 3 * b**4 * c**3
                + 3 * b**2 * c**5
            )
            / (r * (a**2 + b**2) * (a**2 + c**2))
        )
    )
    db = (
        (a * b) * Lc
        + (-_M.mpf(1) / 2 * b**2) * Tac
        + (b * c) * La
        + (-_M.mpf(1) / 2 * a**2) * Tbc
        + (-_M.mpf(1) / 2 * c**2) * Tab
        + (a * c) * Lb
        + (
            -_M.mpf(1)
            / 6
            * b
            * (a + c)
            * (a**2 * b**2 + a**2 * c**2 - 4 * a * b**2 * c - 3 * b**4 + b**2 * c**2)
            / ((a**2 + b**2) * (b**2 + c**2))
        )
    )
    dc = (
        ((_M.mpf(1) / 2) * (b - c) * (b + c)) * La
        + (-b * c) * Tab
        + (a * b) * Lb
        + (
            -_M.mpf(1)
            / 6
            * (
                3 * a**5 * b**2
                + 3 * a**5 * c**2
                + 3 * a**3 * b**4
                + 9 * a**3 * b**2 * c**2
                + 6 * a**3 * c**4
                - 3 * a**2 * b**2 * c**2 * r
                + a**2 * c**4 * r
                + 3 * a * b**4 * c**2
                - 6 * a * b**3 * c**2 * r
                + 6 * a * b**2 * c**4
                - 6 * a * b * c**4 * r
                + 3 * a * c**6
                - 3 * b**2 * c**4 * r
                + c**6 * r
            )
            / (r * (a**2 + c**2) * (b**2 + c**2))
        )
    )
    return da, db, dc


def _grad_plus_par_a(a, b, c, s):
    """Gradient of Psi_par^{+a}."""
    r, La, Lb, Lc, Tab, Tbc, Tac, Qab, Qac, Qbc, Aac, Abc, Aba = s
    da = (
        ((_M.mpf(1) / 2) * a * (b - c) * (b + c)) * La
        + ((_M.mpf(1) / 2) * b * (a - c) * (a + c)) * Lb
        + (-a * b * c) * Tab
        + (-_M.mpf(1) / 6 * r * (a**2 + b**2 - 2 * c**2))
    )
    db = (
        ((_M.mpf(1) / 12) * b * (6 * a**2 - b**2 - 3 * c**2)) * La
        + (-_M.mpf(2) / 3 * c**3) * Aac
        + ((_M.mpf(1) / 6) * a * (a**2 - 3 * c**2)) * Lb
        + (-_M.mpf(1) / 6 * c * (3 * a**2 - c**2)) * Tab
        + (
            -_M.mpf(1)
            / 144
            * (
                60 * a**3 * b**3
                + 8 * a**3 * b**2 * r
                + 60 * a**3 * b * c**2
                + 8 * a**3 * c**2 * r
                - 36 * a**2 * b**3 * r
                + 36 * a**2 * b * c**2 * r
                + 60 * a * b**5
                + 120 * a * b**3 * c**2
                - 96 * a * b**2 * c**2 * r
                + 60 * a * b * c**4
                - 96 * a * c**4 * r
                + 3 * b**5 * r
                + 18 * b**3 * c**2 * r
                - 9 * b * c**4 * r
            )
            / (r * (b**2 + c**2))
        )
    )
    dc = (
        (-_M.mpf(1) / 4 * c * (2 * a**2 + b**2 - c**2)) * La
        + (-2 * b * c**2) * Aac
        + (-a * b * c) * Lb
        + (-_M.mpf(1) / 2 * b * (a - c) * (a + c)) * Tab
        + (
            (_M.mpf(1) / 48)
            * c
            * (
                36 * a**3 * b**2
                + 36 * a**3 * c**2
                + 12 * a**2 * b**2 * r
                - 12 * a**2 * c**2 * r
                + 36 * a * b**4
                + 72 * a * b**3 * r
                + 72 * a * b**2 * c**2
                + 72 * a * b * c**2 * r
                + 36 * a * c**4
                - b**4 * r
                - 6 * b**2 * c**2 * r
                + 3 * c**4 * r
            )
            / (r * (b**2 + c**2))
        )
    )
    return da, db, dc


def _grad_plus_perp_s1(a, b, c, s):
    """Gradient of Psi_perp^{+s1} (s1, b, s2) = (a, b, c)."""
    r, La, Lb, Lc, Tab, Tbc, Tac, Qab, Qac, Qbc, Aac, Abc, Aba = s
    da = (
        (-_M.mpf(1) / 6 * a * (a**2 - 3 * b**2)) * Lc
        + (-_M.mpf(1) / 6 * b**3) * Tac
        + ((_M.mpf(1) / 6) * c * (3 * b**2 - c**2)) * La
        + (-_M.mpf(1) / 2 * a**2 * b) * Tbc
        + (a * b * c) * Lb
        + (-_M.mpf(1) / 2 * b * c**2) * Tab
        + (-_M.mpf(1) / 3 * a * c * r)
    )
    db = (
        ((_M.mpf(1) / 6) * b * (3 * a**2 - b**2)) * Lc
        + ((_M.mpf(2) / 3) * b**3) * Qab
        + (-_M.mpf(1) / 2 * a * b**2) * Tac
        + (a * b * c) * La
        + (-_M.mpf(1) / 6 * a**3) * Tbc
        + ((_M.mpf(1) / 6) * c * (3 * a**2 - c**2)) * Lb
        + ((_M.mpf(1) / 3) * c**3) * Qac
        + (-_M.mpf(1) / 2 * a * c**2) * Tab
        + (
            -_M.mpf(1)
            / 24
            * (
                8 * a**2 * b**3 * c
                + 8 * a**2 * b**3 * r
                + 6 * a**2 * b**2 * c * r
                + 8 * a**2 * b * c**3
                + 8 * a**2 * b * c**2 * r
                + 6 * a**2 * c**3 * r
                - 12 * a * b**3 * c * r
                + 4 * a * b * c**3 * r
                + 8 * b**5 * c
                - 7 * b**5 * r
                + 16 * b**3 * c**3
                - 7 * b**3 * c**2 * r
                + 8 * b * c**5
            )
            / (r * (b**2 + c**2))
        )
    )
    dc = (
        ((_M.mpf(1) / 2) * a * (b - c) * (b + c)) * La
        + ((_M.mpf(1) / 2) * b * (a - c) * (a + c)) * Lb
        + (b * c**2) * Qac
        + (-a * b * c) * Tab
        + (
            -_M.mpf(1)
            / 12
            * (
                2 * a**4 * b**2
                + 2 * a**4 * c**2
                + 4 * a**2 * b**4
                + 3 * a**2 * b**3 * r
                + 2 * a**2 * b**2 * c**2
                + 3 * a**2 * b * c**2 * r
                - 2 * a**2 * c**4
                - 6 * a * b**2 * c**2 * r
                + 2 * a * c**4 * r
                + 2 * b**6
                - 6 * b**3 * c**2 * r
                - 6 * b**2 * c**4
                - 6 * b * c**4 * r
                - 4 * c**6
            )
            / (r * (b**2 + c**2))
        )
    )
    return da, db, dc


def _grad_plus_perp_b(a, b, c, s):
    """Gradient of Psi_perp^{+b} (s1, b, s2) = (a, b, c)."""
    r, La, Lb, Lc, Tab, Tbc, Tac, Qab, Qac, Qbc, Aac, Abc, Aba = s
    da = (
        (-_M.mpf(4) / 3 * a**3) * Aba
        + ((_M.mpf(1) / 6) * a * (a**2 - 3 * b**2)) * Tbc
        + (-_M.mpf(1) / 6 * b * (3 * a**2 - b**2)) * Lc
        + (-_M.mpf(1) / 12 * c * (3 * a**2 - 6 * b**2 + c**2)) * Lb
        + (
            -_M.mpf(1)
            / 36
            * (
                15 * a**4 * b * c
                - 42 * a**4 * b * r
                + 3 * a**4 * c * r
                + 15 * a**2 * b**3 * c
                + 2 * a**2 * b**3 * r
                - 18 * a**2 * b**2 * c * r
                + 30 * a**2 * b * c**3
                - 42 * a**2 * b * c**2 * r
                + 3 * a**2 * c**3 * r
                + 15 * b**3 * c**3
                + 2 * b**3 * c**2 * r
                + 15 * b * c**5
            )
            / (r * (a**2 + c**2))
        )
    )
    db = (
        (-_M.mpf(1) / 6 * b**3) * Tac
        + (-_M.mpf(1) / 2 * a**2 * b) * Tbc
        + (-_M.mpf(1) / 2 * b * c**2) * Tab
        + (-_M.mpf(1) / 6 * a * (a**2 - 3 * b**2)) * Lc
        + ((_M.mpf(1) / 6) * c * (3 * b**2 - c**2)) * La
        + (a * b * c) * Lb
        + (-_M.mpf(1) / 3 * a * c * r)
    )
    dc = (
        (-_M.mpf(4) / 3 * c**3) * Abc
        + (-_M.mpf(1) / 6 * c * (3 * b**2 - c**2)) * Tab
        + ((_M.mpf(1) / 6) * b * (b**2 - 3 * c**2)) * La
        + (-_M.mpf(1) / 12 * a * (a**2 - 6 * b**2 + 3 * c**2)) * Lb
        + (
            -_M.mpf(1)
            / 36
            * (
                15 * a**5 * b
                + 15 * a**3 * b**3
                + 30 * a**3 * b * c**2
                + 3 * a**3 * c**2 * r
                + 2 * a**2 * b**3 * r
                - 42 * a**2 * b * c**2 * r
                + 15 * a * b**3 * c**2
                - 18 * a * b**2 * c**2 * r
                + 15 * a * b * c**4
                + 3 * a * c**4 * r
                + 2 * b**3 * c**2 * r
                - 42 * b * c**4 * r
            )
            / (r * (a**2 + c**2))
        )
    )
    return da, db, dc


def _specials(a, b, c):
    r = _M.sqrt(a * a + b * b + c * c)
    return (r, _lnp(a, b, c), _lnp(b, a, c), _lnp(c, a, b), _M.atan(a * b / (c * r)), _M.atan(b * c / (a * r)),
            _M.atan(a * c / (b * r)), _M.log(a * a + b * b), _M.log(a * a + c * c), _M.log(b * b + c * c),
            _M.atan(a / c), _M.atan(b / c), _M.atan(b / a))


def _double_x(lo2, hi2, lo1, hi1):
    """_double with the corner's coordinate of face 2."""
    return [(x2 - x1, s2 * s1, x2) for x2, s2 in ((hi2, 1), (lo2, -1)) for x1, s1 in ((hi1, -1), (lo1, 1))]


def _moment_pair(face1, face2, lo1, hi1, lo2, hi2, centre, eps):
    """(mom, grad) of two charged faces without w: mom[j][k] = int int (x_j - centre_j) f_k dS / w, grad = -F/w."""
    k1, z1, _ = face1
    k2, z2, _ = face2
    nz = lambda v: v if v != 0 else eps                                               # noqa: E731
    grad = [0, 0, 0]
    mom = [[0, 0, 0] for _ in range(3)]
    if k1 == k2:
        k = k1
        p, q = (k + 1) % 3, (k + 2) % 3
        c = nz(z2 - z1)
        for a, sa, xa in _double_x(lo2[p], hi2[p], lo1[p], hi1[p]):
            for b, sb, xb in _double_x(lo2[q], hi2[q], lo1[q], hi1[q]):
                s = sa * sb
                a_, b_ = nz(a), nz(b)
                spec = _specials(a_, b_, c)
                g = _grad_psi_par(a_, b_, c, spec)
                gp = _grad_plus_par_a(a_, b_, c, spec)
                gq = _grad_plus_par_a(b_, a_, c, _specials(b_, a_, c))
                for i, ax in enumerate((p, q, k)):
                    grad[ax] += s * g[i]
                    mom[p][ax] -= s * (xa - centre[p]) * g[i]
                    mom[q][ax] -= s * (xb - centre[q]) * g[i]
                for i, ax in enumerate((p, q, k)):
                    mom[p][ax] += s * gp[i]
                for i, ax in enumerate((q, p, k)):
                    mom[q][ax] += s * gq[i]
        mom[k] = [-(z2 - centre[k]) * v for v in grad]
        return mom, grad
    m = 3 - k1 - k2
    for s1, t1, x1 in ((hi2[k1] - z1, 1, hi2[k1]), (lo2[k1] - z1, -1, lo2[k1])):
        for s2, t2 in ((z2 - lo1[k2], 1), (z2 - hi1[k2], -1)):
            for b, tb, xb in _double_x(lo2[m], hi2[m], lo1[m], hi1[m]):
                s = t1 * t2 * tb
                a_, b_, c_ = nz(s1), nz(b), nz(s2)
                spec = _specials(a_, b_, c_)
                g = _grad_psi_perp(a_, b_, c_, spec)
                g1 = _grad_plus_perp_s1(a_, b_, c_, spec)
                gb = _grad_plus_perp_b(a_, b_, c_, spec)
                for i, ax in enumerate((k1, m, k2)):
                    grad[ax] += s * g[i]
                    mom[k1][ax] += s * (g1[i] - (x1 - centre[k1]) * g[i])
                    mom[m][ax] += s * (gb[i] - (xb - centre[m]) * g[i])
    mom[k2] = [-(z2 - centre[k2]) * v for v in grad]
    return mom, grad


def _block_torque(lo1, hi1, m1, lo2, hi2, m2, centre):
    """(torque on block 2 about centre, force on block 2 from the exact derivatives) as doubles; _DPS_TORQUE digits."""
    global _M
    _M = _M or _mpmath()
    with _M.workdps(_DPS_TORQUE):
        lo1, hi1, m1, lo2, hi2, m2, centre = (_up(v) for v in (lo1, hi1, m1, lo2, hi2, m2, centre))
        eps = _M.mpf(_EPS_TORQUE) * max(max(h - g for h, g in zip(hi1, lo1)), max(h - g for h, g in zip(hi2, lo2)))
        mu0 = _M.mpf(MU0)
        tau, f = [0, 0, 0], [0, 0, 0]
        for face1 in _faces(lo1, hi1, m1):
            for face2 in _faces(lo2, hi2, m2):
                mom, grad = _moment_pair(face1, face2, lo1, hi1, lo2, hi2, centre, eps)
                w = mu0 * face1[2] * face2[2] / (4 * _M.pi)
                for i in range(3):
                    j, k = (i + 1) % 3, (i + 2) % 3
                    tau[i] += w * (mom[j][k] - mom[k][j])
                    f[i] -= w * grad[i]
        return np.array([float(v) for v in tau]), np.array([float(v) for v in f])


def _block_h(x, lo, hi, m):
    """H at the points x (N, 3) of a block [lo, hi] with magnetization m (A/m); corner sums at _DPS digits."""
    global _M
    _M = _M or _mpmath()
    x = np.atleast_2d(x)
    out = np.zeros((len(x), 3))
    with _M.workdps(_DPS):
        lo, hi, m = _up(lo), _up(hi), _up(m)
        faces = _faces(lo, hi, m)
        four_pi = 4 * _M.pi
        for n, point in enumerate(x):
            xp = _up(point)
            h = [0, 0, 0]
            for k, z, sigma in faces:
                p, q = (k + 1) % 3, (k + 2) % 3
                c = xp[k] - z
                for pp, sa in ((lo[p], 1), (hi[p], -1)):
                    a = xp[p] - pp
                    for qq, sb in ((lo[q], 1), (hi[q], -1)):
                        b = xp[q] - qq
                        s = sa * sb * sigma / four_pi
                        r = _M.sqrt(a * a + b * b + c * c)
                        h[p] -= s * _lnp(b, a, c)
                        h[q] -= s * _lnp(a, b, c)
                        h[k] += s * _at(a * b, c * r)
            out[n] = [float(v) for v in h]
    return out


@dataclass
class CuboidMagnet:
    magnetic_flux_density: np.ndarray       # (N, 3) T
    magnetic_field: np.ndarray              # (N, 3) A/m
    magnetic_moment: np.ndarray             # (3,) A m^2, M V


@dataclass
class TwoCuboids:
    force: np.ndarray                       # (2, 3) N on block 1 and on block 2
    torque: np.ndarray                      # (2, 3) N m on block 1 about its centre and on block 2 about its centre
    magnetic_moment: np.ndarray             # (2, 3) A m^2


def _check_block(box_size, position, remanent_flux_density, recoil_relative_permeability, shape=(3,)):
    refuse_text(box_size=box_size, position=position, remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability)
    _rigid_block(recoil_relative_permeability)
    size = _vector(box_size, "box_size", shape)
    if not np.all(size > 0):
        raise ValueError("box_size must be > 0 along every axis")
    return size, _vector(position, "position", shape), _vector(remanent_flux_density, "remanent_flux_density", shape)


def _rigid_block(value):
    mu = _real(value, "recoil_relative_permeability", positive=True)
    if mu != 1.0:
        raise ValueError("recoil_relative_permeability must be 1 for a block: with mu_rec != 1 the magnetization of a "
                         "block is not uniform and has no closed form")


def _on_surface(x, lo, hi, tol):
    inside_box = np.all((x >= lo - tol) & (x <= hi + tol), axis=1)
    near_face = np.any((np.abs(x - lo) <= tol) | (np.abs(x - hi) <= tol), axis=1)
    return inside_box & near_face


def _block_fields(x, lo, hi, m, tol, what):
    if np.any(_on_surface(x, lo, hi, tol)):
        raise ValueError(f"points must not lie on the surface of {what} (the field jumps there or diverges at an "
                         "edge): keep them more than 1e-12 of the longest side away")
    h = _block_h(x, lo, hi, m)
    inside = np.all((x > lo) & (x < hi), axis=1)
    b = MU0 * h
    b[inside] += MU0 * m
    return b, h


def cuboid(points, *, box_size, position, remanent_flux_density, recoil_relative_permeability=1.0) -> CuboidMagnet:
    """Fields of a uniformly (rigidly) magnetized axis-aligned block, centre ``position``, edges ``box_size``."""
    refuse_text(points=points)
    size, c, br = _check_block(box_size, position, remanent_flux_density, recoil_relative_permeability)
    x = _points(points)
    lo, hi = c - size / 2, c + size / 2
    m = br / MU0
    b, h = _block_fields(x, lo, hi, m, 1e-12 * float(size.max()), "the block")
    return CuboidMagnet(b, h, m * float(np.prod(size)))


def _two_blocks(box_size, position, remanent_flux_density, recoil_relative_permeability):
    size, c, br = _check_block(box_size, position, remanent_flux_density, recoil_relative_permeability, (2, 3))
    lo, hi = c - size / 2, c + size / 2
    gap = float(np.max(np.maximum(lo[1] - hi[0], lo[0] - hi[1])))
    if not gap > 1e-12 * float(size.max()):
        raise ValueError("the blocks must not touch or overlap: they must be separated along at least one axis by "
                         "more than 1e-12 of the longest side")
    return size, lo, hi, br / MU0


def two_cuboids(*, box_size, position, remanent_flux_density, recoil_relative_permeability=1.0) -> TwoCuboids:
    """Forces and torques between two rigidly magnetized axis-aligned blocks (``box_size``, ``position``: (2, 3)).

    The torque on each block is about its own centre; the one on block 1 follows from the closed form for block 2
    because the face charges interact by central forces (tau1 + tau2 = 0 about any common point)."""
    size, lo, hi, m = _two_blocks(box_size, position, remanent_flux_density, recoil_relative_permeability)
    c = (lo + hi) / 2
    _, f2 = _block_interaction(lo[0], hi[0], m[0], lo[1], hi[1], m[1])
    tau2, _ = _block_torque(lo[0], hi[0], m[0], lo[1], hi[1], m[1], c[1])
    tau1 = -tau2 + np.cross(c[1] - c[0], -f2)
    return TwoCuboids(np.array([-f2, f2]), np.array([tau1, tau2]), m * np.prod(size, axis=1)[:, None])


def two_cuboids_fields(points, *, box_size, position, remanent_flux_density,
                       recoil_relative_permeability=1.0) -> MagnetFields:
    """B and H of two rigidly magnetized blocks, superposed."""
    refuse_text(points=points)
    size, lo, hi, m = _two_blocks(box_size, position, remanent_flux_density, recoil_relative_permeability)
    x = _points(points)
    tol = 1e-12 * float(size.max())
    b = np.zeros((len(x), 3))
    h = np.zeros_like(b)
    for i in range(2):
        bi, hi_ = _block_fields(x, lo[i], hi[i], m[i], tol, f"block {i + 1}")
        b += bi
        h += hi_
    return MagnetFields(b, h)


def _coenergy_two_cuboids(*, box_size, position, remanent_flux_density):
    """W' = -U, the interaction co-energy of two blocks: the force on block 2 is its gradient in block 2's position."""
    _, lo, hi, m = _two_blocks(box_size, position, remanent_flux_density, 1.0)
    return -_block_interaction(lo[0], hi[0], m[0], lo[1], hi[1], m[1])[0]


# ---- axially magnetized cylinder -------------------------------------------------------------------------------------
#
# A cylinder of radius a and half-length b on the z axis, centred at the origin, with uniform axial magnetization
# M = B_r/mu0 (mu_rec = 1), carries the surface current M on its side (equivalently the face charges +-M on its end
# discs). Integrating the loop field over the side gives (N. Derby and S. Olbert, Am. J. Phys. 78, 229 (2010)), with
# z(+-) = z +- b, q(+-) = sqrt(z(+-)^2 + (a + rho)^2), kc(+-) = sqrt(z(+-)^2 + (a - rho)^2)/q(+-),
# alpha(+-) = a/q(+-), beta(+-) = z(+-)/q(+-), gamma = (a - rho)/(a + rho):
#   B_rho = (B_r/pi) [alpha(+) C(kc(+), 1, 1, -1) - alpha(-) C(kc(-), 1, 1, -1)],
#   B_z = (B_r/pi) a/(a + rho) [beta(+) C(kc(+), gamma^2, 1, gamma) - beta(-) C(kc(-), gamma^2, 1, gamma)],
# where C(kc, p, c, s) = int_0^{pi/2} (c cos^2 t + s sin^2 t)/((cos^2 t + p sin^2 t) sqrt(cos^2 t + kc^2 sin^2 t)) dt
# is Bulirsch's generalized complete elliptic integral (R. Bulirsch, Numer. Math. 13, 305 (1969)), evaluated by his
# iteration, which has no cancellation near the axis (C(kc, 1, 1, -1) ~ -pi (1 - kc^2)/16 as kc -> 1). On the axis
# (kc = 1, gamma = 1) B_rho = 0 and B_z = (B_r/2) [z(+)/sqrt(z(+)^2 + a^2) - z(-)/sqrt(z(-)^2 + a^2)]. Inside the
# magnet H = B/mu0 - M.

_CYLINDER_DPS = 32      # working precision (mpmath digits), fixed by the precision diagnostic (double: 3.4e-13 off)


def _cel(kc, p, c, s, sqrt, tol):
    """Bulirsch's C(kc, p, c, s), kc != 0; ``sqrt`` and ``tol`` from the working arithmetic."""
    k = abs(kc)
    em = 1
    if p > 0:
        pp = sqrt(p)
        ss = s / pp
        cc = c
    else:
        f = kc * kc
        q = 1 - f
        g = 1 - p
        f = f - p
        q = q * (s - c * p)
        pp = sqrt(f / g)
        cc = (c - s) / g
        ss = -q / (g * g * pp) + cc * pp
    f = cc
    cc = cc + ss / pp
    g = k / pp
    ss = 2 * (ss + f * g)
    pp = g + pp
    g = em
    em = k + em
    kk = k
    while abs(g - k) > g * tol:
        k = 2 * sqrt(kk)
        kk = k * em
        f = cc
        cc = cc + ss / pp
        g = kk / pp
        ss = 2 * (ss + f * g)
        pp = g + pp
        g = em
        em = k + em
    return (ss + cc * em) / (em * (em + pp))          # times pi/2


def _cylinder_rz(rho, z, a, b, br, sqrt, pi, tol):
    """(B_rho, B_z) at (rho, z) of the cylinder (radius a, half-length b, remanence br along +z)."""
    gamma = (a - rho) / (a + rho)
    sr = sz = 0
    for zz, sign in ((z + b, 1), (z - b, -1)):
        q = sqrt(zz * zz + (a + rho) ** 2)
        kc = sqrt(zz * zz + (a - rho) ** 2) / q
        sr += sign * a / q * _cel(kc, 1, 1, -1, sqrt, tol)
        sz += sign * zz / q * _cel(kc, gamma * gamma, 1, gamma, sqrt, tol)
    return br / 2 * sr, br / 2 * a / (a + rho) * sz        # (B_r/pi) (pi/2) C


def _cylinder_b(x, a, b, br, dps):
    """B (N, 3) of the cylinder at points x relative to its centre; dps None = double, else mpmath digits."""
    out = np.zeros((len(x), 3))
    if dps is None:
        for n, (px, py, pz) in enumerate(x):
            rho = math.hypot(px, py)
            b_rho, b_z = _cylinder_rz(rho, pz, a, b, br, math.sqrt, math.pi, 1e-8)
            out[n] = (b_rho * px / rho if rho > 0 else 0.0, b_rho * py / rho if rho > 0 else 0.0, b_z)
        return out
    global _M
    _M = _M or _mpmath()
    with _M.workdps(dps):
        tol = _M.mpf(10) ** (-(dps // 2 + 2))
        am, bm, brm = _M.mpf(float(a)), _M.mpf(float(b)), _M.mpf(float(br))
        for n, point in enumerate(x):
            px, py, pz = (_M.mpf(float(v)) for v in point)
            rho = _M.sqrt(px * px + py * py)
            b_rho, b_z = _cylinder_rz(rho, pz, am, bm, brm, _M.sqrt, _M.pi, tol)
            out[n] = (float(b_rho * px / rho) if rho > 0 else 0.0, float(b_rho * py / rho) if rho > 0 else 0.0,
                      float(b_z))
    return out


@dataclass
class CylinderMagnet:
    magnetic_flux_density: np.ndarray       # (N, 3) T
    magnetic_field: np.ndarray              # (N, 3) A/m
    magnetic_moment: np.ndarray             # (3,) A m^2, M V


def cylinder(points, *, radius, length, position, remanent_flux_density,
             recoil_relative_permeability=1.0) -> CylinderMagnet:
    """Fields of a uniformly (rigidly) magnetized cylinder with its axis along z, centre ``position``, magnetized
    along its axis (``remanent_flux_density`` = (0, 0, B_r)); ``length`` is the full length along the axis."""
    refuse_text(points=points, radius=radius, length=length, position=position,
                remanent_flux_density=remanent_flux_density,
                recoil_relative_permeability=recoil_relative_permeability)
    _rigid_cylinder(recoil_relative_permeability)
    a = _real(radius, "radius", positive=True)
    b = _real(length, "length", positive=True) / 2
    c = _vector(position, "position")
    br = _vector(remanent_flux_density, "remanent_flux_density")
    if br[0] != 0.0 or br[1] != 0.0:
        raise ValueError("remanent_flux_density must be along the cylinder's axis (z): transverse magnetization is "
                         "out of scope")
    x = _points(points) - c
    tol = 1e-12 * max(2 * a, 2 * b)
    rho = np.hypot(x[:, 0], x[:, 1])
    side = (np.abs(rho - a) <= tol) & (np.abs(x[:, 2]) <= b + tol)
    ends = (np.abs(np.abs(x[:, 2]) - b) <= tol) & (rho <= a + tol)
    if np.any(side | ends):
        raise ValueError("points must not lie on the surface of the cylinder (the field jumps there or diverges at an "
                         "edge): keep them more than 1e-12 of the longest dimension away")
    bfield = _cylinder_b(x, a, b, float(br[2]), _CYLINDER_DPS)
    m = br / MU0
    h = bfield / MU0
    inside = (rho < a) & (np.abs(x[:, 2]) < b)
    h[inside] -= m
    return CylinderMagnet(bfield, h, m * math.pi * a * a * 2 * b)


def _rigid_cylinder(value):
    mu = _real(value, "recoil_relative_permeability", positive=True)
    if mu != 1.0:
        raise ValueError("recoil_relative_permeability must be 1 for a cylinder: with mu_rec != 1 the magnetization is "
                         "not uniform and has no closed form")
