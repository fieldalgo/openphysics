# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form 2D magnetostatics: planar A_z(x, y) per metre of depth and axisymmetric A_phi(r, z).

Planar:        -div((1/mu) grad A_z) = J_z,  B = (dA/dy, -dA/dx),  energy in J/m of depth.
Axisymmetric:  curl((1/mu) curl(A_phi e_phi)) = J_phi e_phi,  B = (-dA/dz, (1/r) d(r A)/dr),
               energy in J over the full revolution, A_phi(0, z) = 0 on the axis.

mu = mu_0 mu_r with ``scipy.constants.mu_0`` and a real ``relative_permeability`` > 0, constant
per region. Each ``*_fields`` function returns a ``MagnetostaticFields`` at (Q, 2) ``points``
((x, y) planar, (r, z) axisymmetric), the vector components in the same order. The cases:

coax                planar coaxial line: inner conductor r < a with uniform +I, A = 0 at r = b,
                    mu_r (core, dielectric); L' = mu0/(2 pi) [mu_c/4 + mu_d ln(b/a)]
thick_coax          planar coaxial line with a thick outer conductor b < r < c carrying -I;
                    natural boundary at r = c (net current 0), gauge A(c) = 0
layered_slab        planar slab of layers along x with uniform J_z per layer, A = 0 at x_0 and
                    a natural boundary everywhere else; exact 1D field, H_y(x_n) = 0
sine                planar manufactured A = sin(pi x) sin(pi y) on the unit square (A = 0 on it)
uniform_patch       axisymmetric uniform B_z = B0: A = B0 r / 2, J = 0
solenoid            axisymmetric long thick-wound solenoid: winding a < r < b with uniform J_phi,
                    core r < a of mu_r, vacuum elsewhere; B_z = mu_r mu0 J (b-a), mu0 J (b-r), 0
axisymmetric_sine   axisymmetric manufactured A = r (1-r) sin(pi z) on [0, 1] x [0, 1] m

All quantities are SI (m, A, A/m^2, T, Wb/m, J/m, J, H/m, H), keyword-only registry names after
the leading positional ``points``; a str for a quantity raises TypeError. Points outside a case's
domain raise ValueError. The derivations are summarised in the package documentation
(docs/packages/galerkin-refsol/magnetostatics.md).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.constants import mu_0

from ._checks import pair, refuse_text

__all__ = ["MagnetostaticFields",
           "coax_fields", "coax_inductance_per_depth", "coax_energy_per_depth",
           "thick_coax_fields", "thick_coax_inductance_per_depth", "thick_coax_energy_per_depth",
           "layered_slab_fields", "layered_slab_energy_per_depth",
           "sine_fields", "sine_energy_per_depth",
           "uniform_patch_fields", "uniform_patch_energy",
           "solenoid_fields", "solenoid_energy", "solenoid_inductance",
           "axisymmetric_sine_fields", "axisymmetric_sine_energy"]


@dataclass
class MagnetostaticFields:
    """Fields at Q points. Planar: A_z (Wb/m), B and H as (x, y), J_z. Axisymmetric: A_phi, (r, z), J_phi."""

    magnetic_vector_potential: np.ndarray   # (Q,) Wb/m
    magnetic_flux_density: np.ndarray       # (Q, 2) T
    magnetic_field: np.ndarray              # (Q, 2) A/m
    current_density: np.ndarray             # (Q,) A/m^2
    relative_permeability: np.ndarray       # (Q,)


# ---- checks -----------------------------------------------------------------------------------------------------

def _points(points, axisymmetric=False):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 2 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be finite real (Q,2) metre coordinates")
    p = p.astype(float)
    if axisymmetric and np.any(p[:, 0] < 0):
        raise ValueError("axisymmetric points are (r, z) with r >= 0")
    return p


def _real(value, name, positive=False):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _mu_r(value, name="relative_permeability"):
    a = np.asarray(value)
    if a.dtype.kind == "c":
        raise ValueError(f"{name} must be real: complex permeability is outside this module")
    return _real(value, name, positive=True)


def _mu_pair(value):
    c, d = pair(value, "relative_permeability")
    return _mu_r(c, "relative_permeability[0]"), _mu_r(d, "relative_permeability[1]")


def _radii(position, count):
    r = np.asarray(position)
    if r.shape != (count,) or r.dtype.kind not in "iuf" or not np.all(np.isfinite(r)):
        raise ValueError(f"position must be {count} finite real radii")
    r = r.astype(float)
    if not (r[0] > 0 and np.all(np.diff(r) > 0)):
        raise ValueError(f"position must be {count} radii with 0 < " + " < ".join("r" * count))
    return tuple(r)


def _inside(value, upper, label):
    if np.any(value > upper * (1 + 1e-12)):
        raise ValueError(f"points lie outside the {label}")


def _planar_from_radial(p, a_r, b_phi, mu_abs, j, mu_r):
    """Fields of a radially symmetric planar A_z(r) with B = B_phi e_phi."""
    r = np.hypot(p[:, 0], p[:, 1])
    with np.errstate(invalid="ignore", divide="ignore"):
        ephi = np.where(r[:, None] > 0, np.column_stack([-p[:, 1], p[:, 0]]) / r[:, None], 0.0)
    b = b_phi[:, None] * ephi
    return MagnetostaticFields(a_r, b, b / mu_abs[:, None], j, mu_r)


# ---- P1: coaxial line, A = 0 at r = b ---------------------------------------------------------------------------

def coax_fields(points, *, position, current, relative_permeability=(1.0, 1.0)):
    """P1 fields: inner conductor r < a with uniform J = I/(pi a^2), A_z = 0 at r = b.

    position: radii (a, b), 0 < a < b (m); current: I (A) along +z in the inner conductor
    (the return current sits on r = b); relative_permeability: (core, dielectric).
    A = mu_d I/(2 pi) ln(b/a) + mu_c I/(4 pi) (1 - r^2/a^2) for r < a,
    A = mu_d I/(2 pi) ln(b/r) for a <= r <= b; B_phi = mu H_phi, H_phi = I r/(2 pi a^2) or I/(2 pi r).
    """
    refuse_text(position=position, current=current, relative_permeability=relative_permeability)
    p = _points(points)
    a, b = _radii(position, 2)
    current = _real(current, "current")
    mr_c, mr_d = _mu_pair(relative_permeability)
    mu_c, mu_d = mu_0 * mr_c, mu_0 * mr_d
    r = np.hypot(p[:, 0], p[:, 1])
    _inside(r, b, "coax (r > b)")
    core = r < a
    rr = np.where(core, r, a)
    ro = np.where(core, a, np.maximum(r, a))
    pot = np.where(core, mu_d * current / (2 * np.pi) * np.log(b / a)
                   + mu_c * current / (4 * np.pi) * (1 - rr ** 2 / a ** 2),
                   mu_d * current / (2 * np.pi) * np.log(b / ro))
    h_phi = np.where(core, current * rr / (2 * np.pi * a ** 2), current / (2 * np.pi * ro))
    mu_abs = np.where(core, mu_c, mu_d)
    j = np.where(core, current / (np.pi * a ** 2), 0.0)
    return _planar_from_radial(p, pot, mu_abs * h_phi, mu_abs, j, np.where(core, mr_c, mr_d))


def coax_inductance_per_depth(*, position, relative_permeability=(1.0, 1.0)):
    """P1 inductance per metre of depth (H/m): L' = mu0/(2 pi) [mu_c/4 + mu_d ln(b/a)] (mu_* relative)."""
    refuse_text(position=position, relative_permeability=relative_permeability)
    a, b = _radii(position, 2)
    mr_c, mr_d = _mu_pair(relative_permeability)
    return mu_0 / (2 * np.pi) * (mr_c / 4 + mr_d * np.log(b / a))


def coax_energy_per_depth(*, position, current, relative_permeability=(1.0, 1.0)):
    """P1 stored energy per metre of depth (J/m) inside r <= b: W' = L' I^2 / 2."""
    refuse_text(position=position, current=current, relative_permeability=relative_permeability)
    current = _real(current, "current")
    return 0.5 * coax_inductance_per_depth(position=position, relative_permeability=relative_permeability) * current ** 2


# ---- P2: thick outer conductor, natural boundary at r = c, gauge A(c) = 0 ---------------------------------------

def thick_coax_fields(points, *, position, current, relative_permeability=1.0):
    """P2 fields: +I uniform in r < a, -I uniform in b < r < c, natural boundary at r = c, A_z(c) = 0.

    position: radii (a, b, c), 0 < a < b < c (m); one ``relative_permeability`` everywhere.
    H_phi = I r/(2 pi a^2), I/(2 pi r), I (c^2 - r^2)/(2 pi r (c^2 - b^2)) and 0 beyond c; A_z = 0
    at r = c is the gauge (A is fixed up to a constant by the natural boundary).
    """
    refuse_text(position=position, current=current, relative_permeability=relative_permeability)
    p = _points(points)
    a, b, c = _radii(position, 3)
    current = _real(current, "current")
    mr = _mu_r(relative_permeability)
    mu = mu_0 * mr
    r = np.hypot(p[:, 0], p[:, 1])
    _inside(r, c, "thick coax (r > c)")
    k = mu * current / (2 * np.pi)
    d2 = c ** 2 - b ** 2

    def outer(s):   # b <= s <= c
        return k / d2 * (c ** 2 * np.log(c / s) - (c ** 2 - s ** 2) / 2)

    a_b = outer(b)
    a_a = a_b + k * np.log(b / a)
    rs = np.clip(r, a, b)
    ro = np.clip(r, b, c)
    pot = np.select([r < a, r <= b], [a_a + k * (1 - r ** 2 / a ** 2) / 2, a_b + k * np.log(b / rs)], outer(ro))
    h_phi = np.select([r < a, r <= b],
                      [current * r / (2 * np.pi * a ** 2), current / (2 * np.pi * rs)],
                      current * (c ** 2 - ro ** 2) / (2 * np.pi * ro * d2))
    j = np.select([r < a, r <= b], [current / (np.pi * a ** 2), 0.0], -current / (np.pi * d2))
    return _planar_from_radial(p, pot, mu * h_phi, np.full(len(r), mu), j, np.full(len(r), mr))


def thick_coax_inductance_per_depth(*, position, relative_permeability=1.0):
    """P2 inductance per metre of depth (H/m), the pre-registered closed form times mu_r:

    L' = mu/(2 pi) [1/4 + ln(b/a) + c^4 ln(c/b)/(c^2-b^2)^2 - (3c^2-b^2)/(4(c^2-b^2))].
    """
    refuse_text(position=position, relative_permeability=relative_permeability)
    a, b, c = _radii(position, 3)
    mu = mu_0 * _mu_r(relative_permeability)
    d2 = c ** 2 - b ** 2
    return mu / (2 * np.pi) * (0.25 + np.log(b / a) + c ** 4 * np.log(c / b) / d2 ** 2
                               - (3 * c ** 2 - b ** 2) / (4 * d2))


def thick_coax_energy_per_depth(*, position, current, relative_permeability=1.0):
    """P2 stored energy per metre of depth (J/m): W' = L' I^2 / 2."""
    refuse_text(position=position, current=current, relative_permeability=relative_permeability)
    current = _real(current, "current")
    return 0.5 * thick_coax_inductance_per_depth(position=position,
                                                 relative_permeability=relative_permeability) * current ** 2


# ---- P3: layered slab along x -----------------------------------------------------------------------------------

def _slab_layers(position, relative_permeability, current_density):
    edges = np.asarray(position)
    if (edges.ndim != 1 or len(edges) < 2 or edges.dtype.kind not in "iuf"
            or not np.all(np.isfinite(edges)) or np.any(np.diff(edges) <= 0)):
        raise ValueError("position must be at least two strictly increasing finite layer boundaries x_0 < ... < x_n")
    n = len(edges) - 1
    mr = np.atleast_1d(np.asarray(relative_permeability))
    if mr.dtype.kind == "c":
        raise ValueError("relative_permeability must be real: complex permeability is outside this module")
    if mr.shape != (n,) or mr.dtype.kind not in "iuf" or not np.all(np.isfinite(mr)) or np.any(mr <= 0):
        raise ValueError("relative_permeability must be one finite real value > 0 per layer")
    j = np.broadcast_to(np.asarray(current_density), (n,)) if np.ndim(current_density) == 0 \
        else np.asarray(current_density)
    if j.shape != (n,) or j.dtype.kind not in "iuf" or not np.all(np.isfinite(j)):
        raise ValueError("current_density must be one finite real value, or one per layer")
    edges = edges.astype(float)
    w = np.diff(edges)
    j = j.astype(float)
    s = np.concatenate([np.cumsum((j * w)[::-1])[::-1], [0.0]])   # S(x_i) = integral of J from x_i to x_n
    mu = mu_0 * mr.astype(float)
    # A' = mu S(x), S(x) = S_{i+1} + J_i (x_{i+1} - x) in layer i
    rise = mu * (s[1:] * w + j * w ** 2 / 2)
    a_edge = np.concatenate([[0.0], np.cumsum(rise)])
    return edges, w, mr.astype(float), mu, j, s, a_edge


def layered_slab_fields(points, *, position, relative_permeability, current_density):
    """P3 fields of a slab layered along x: A_z = 0 at x_0, natural boundary elsewhere.

    position: x_0 < x_1 < ... < x_n (m), the faces and interfaces; relative_permeability: one
    per layer; current_density: J_z (A/m^2), one value or one per layer. The field is 1D:
    H_y(x) = -integral_x^{x_n} J ds (so H_y(x_n) = 0, |H_y| = J (x_n - x) for uniform J),
    A' = -mu H_y, A(x_0) = 0, piecewise quadratic; B = (0, -A').
    """
    refuse_text(position=position, relative_permeability=relative_permeability, current_density=current_density)
    p = _points(points)
    edges, w, mr, mu, j, s, a_edge = _slab_layers(position, relative_permeability, current_density)
    x = p[:, 0]
    span = edges[-1] - edges[0]
    if np.any(x < edges[0] - 1e-12 * span) or np.any(x > edges[-1] + 1e-12 * span):
        raise ValueError("points lie outside the layered slab")
    i = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(w) - 1)
    t = x - edges[i]
    u = edges[i + 1] - x
    sx = s[i + 1] + j[i] * u
    pot = a_edge[i] + mu[i] * (s[i + 1] * t + j[i] * (w[i] ** 2 - u ** 2) / 2)
    h = np.column_stack([np.zeros(len(x)), -sx])
    return MagnetostaticFields(pot, mu[i][:, None] * h, h, j[i], mr[i])


def layered_slab_energy_per_depth(*, position, relative_permeability, current_density, length):
    """P3 stored energy per metre of depth (J/m) of the slab of height ``length`` (m) along y.

    W' = length * sum_i mu_i/2 * integral S^2 dx, S linear in each layer.
    """
    refuse_text(position=position, relative_permeability=relative_permeability, current_density=current_density,
                length=length)
    height = _real(length, "length", positive=True)
    edges, w, mr, mu, j, s, a_edge = _slab_layers(position, relative_permeability, current_density)
    return height * float(np.sum(mu / 2 * w * (s[:-1] ** 2 + s[:-1] * s[1:] + s[1:] ** 2) / 3))


# ---- P4: planar manufactured sine -------------------------------------------------------------------------------

def sine_fields(points, *, relative_permeability=1.0):
    """P4 fields on the unit square [0, 1]^2 m: A_z = sin(pi x) sin(pi y) Wb/m, J_z = 2 pi^2 A / mu."""
    refuse_text(relative_permeability=relative_permeability)
    p = _points(points)
    mr = _mu_r(relative_permeability)
    mu = mu_0 * mr
    if np.any(p < -1e-12) or np.any(p > 1 + 1e-12):
        raise ValueError("points lie outside the unit square")
    sx, sy = np.sin(np.pi * p[:, 0]), np.sin(np.pi * p[:, 1])
    cx, cy = np.cos(np.pi * p[:, 0]), np.cos(np.pi * p[:, 1])
    pot = sx * sy
    b = np.pi * np.column_stack([sx * cy, -cx * sy])
    q = len(p)
    return MagnetostaticFields(pot, b, b / mu, 2 * np.pi ** 2 * pot / mu, np.full(q, mr))


def sine_energy_per_depth(*, relative_permeability=1.0):
    """P4 stored energy per metre of depth (J/m) on the unit square: W' = pi^2 / (4 mu)."""
    refuse_text(relative_permeability=relative_permeability)
    return np.pi ** 2 / (4 * mu_0 * _mu_r(relative_permeability))


# ---- X1: axisymmetric uniform B patch ---------------------------------------------------------------------------

def uniform_patch_fields(points, *, magnetic_flux_density, relative_permeability=1.0):
    """X1 fields: A_phi = B0 r / 2, B = (0, B0), J_phi = 0; magnetic_flux_density is B0 (T)."""
    refuse_text(magnetic_flux_density=magnetic_flux_density, relative_permeability=relative_permeability)
    p = _points(points, axisymmetric=True)
    b0 = _real(magnetic_flux_density, "magnetic_flux_density")
    mr = _mu_r(relative_permeability)
    q = len(p)
    b = np.column_stack([np.zeros(q), np.full(q, b0)])
    return MagnetostaticFields(b0 * p[:, 0] / 2, b, b / (mu_0 * mr), np.zeros(q), np.full(q, mr))


def uniform_patch_energy(*, magnetic_flux_density, length, relative_permeability=1.0):
    """X1 stored energy (J) in the cylinder r <= R, z of extent Z, ``length`` = (R, Z) in m:

    W = B0^2 / (2 mu) * pi R^2 Z. The field is driven by the boundary values, so W is not
    1/2 integral(A J) (which is 0 here).
    """
    refuse_text(magnetic_flux_density=magnetic_flux_density, length=length,
                relative_permeability=relative_permeability)
    b0 = _real(magnetic_flux_density, "magnetic_flux_density")
    rad, ext = pair(length, "length")
    rad, ext = _real(rad, "length[0]", positive=True), _real(ext, "length[1]", positive=True)
    return b0 ** 2 / (2 * mu_0 * _mu_r(relative_permeability)) * np.pi * rad ** 2 * ext


# ---- X2: long thick-wound solenoid ------------------------------------------------------------------------------

def _solenoid(position, current_density, relative_permeability):
    a, b = _radii(position, 2)
    j = _real(current_density, "current_density")
    mr = _mu_r(relative_permeability)
    return a, b, j, mr, mr * mu_0 * j * (b - a)


def solenoid_fields(points, *, position, current_density, relative_permeability=1.0):
    """X2 fields of an infinitely long solenoid with a thick winding a < r < b of uniform J_phi.

    position: (a, b), 0 < a < b (m); relative_permeability: the core r < a (winding and
    outside are vacuum). B_z = mu_r mu0 J (b-a) in the core, mu0 J (b-r) in the winding, 0
    outside; r A_phi = integral_0^r B_z s ds, so A_phi = Phi(r) / (2 pi r).
    """
    refuse_text(position=position, current_density=current_density, relative_permeability=relative_permeability)
    p = _points(points, axisymmetric=True)
    a, b, j, mr, b1 = _solenoid(position, current_density, relative_permeability)
    r = p[:, 0]
    core, wind = r < a, (r >= a) & (r <= b)
    rw = np.clip(r, a, b)
    flux_w = b1 * a ** 2 / 2 + mu_0 * j * (b * (rw ** 2 - a ** 2) / 2 - (rw ** 3 - a ** 3) / 3)   # r A at r in [a, b]
    with np.errstate(divide="ignore", invalid="ignore"):
        pot = np.where(core, b1 * r / 2, flux_w / np.where(core, 1.0, r))
    bz = np.select([core, wind], [b1, mu_0 * j * (b - rw)], 0.0)
    mrq = np.where(core, mr, 1.0)
    bvec = np.column_stack([np.zeros(len(r)), bz])
    return MagnetostaticFields(pot, bvec, bvec / (mu_0 * mrq)[:, None], np.where(wind, j, 0.0), mrq)


def solenoid_energy(*, position, current_density, length, relative_permeability=1.0):
    """X2 stored energy (J) of a section of height ``length`` (m):

    W = length * [pi a^2 mu_r mu0 J^2 d^2 / 2 + pi mu0 J^2 (b d^3/3 - d^4/4)], d = b - a.
    """
    refuse_text(position=position, current_density=current_density, length=length,
                relative_permeability=relative_permeability)
    height = _real(length, "length", positive=True)
    a, b, j, mr, b1 = _solenoid(position, current_density, relative_permeability)
    d = b - a
    return height * (np.pi * a ** 2 * b1 ** 2 / (2 * mr * mu_0) + np.pi * mu_0 * j ** 2 * (b * d ** 3 / 3 - d ** 4 / 4))


def solenoid_inductance(*, position, length, relative_permeability=1.0):
    """X2 one-turn inductance (H) of a section of height ``length``: L = 2 W / I^2, I = J (b - a) length.

    L = pi mu0 / length * [mu_r a^2 + 2 (b d/3 - d^2/4)], d = b - a (independent of J).
    """
    refuse_text(position=position, length=length, relative_permeability=relative_permeability)
    height = _real(length, "length", positive=True)
    a, b = _radii(position, 2)
    mr = _mu_r(relative_permeability)
    d = b - a
    return np.pi * mu_0 / height * (mr * a ** 2 + 2 * (b * d / 3 - d ** 2 / 4))


# ---- X3: axisymmetric manufactured ------------------------------------------------------------------------------

def axisymmetric_sine_fields(points, *, relative_permeability=1.0):
    """X3 fields on [0, 1] x [0, 1] m in (r, z): A_phi = r (1-r) sin(pi z) Wb/m.

    B = (-pi r (1-r) cos(pi z), (2 - 3 r) sin(pi z)), J_phi = (3 + pi^2 r (1-r)) sin(pi z) / mu.
    """
    refuse_text(relative_permeability=relative_permeability)
    p = _points(points, axisymmetric=True)
    if np.any(p > 1 + 1e-12) or np.any(p[:, 1] < -1e-12):
        raise ValueError("points lie outside [0, 1] x [0, 1]")
    mr = _mu_r(relative_permeability)
    mu = mu_0 * mr
    r, z = p[:, 0], p[:, 1]
    f, s, c = r * (1 - r), np.sin(np.pi * z), np.cos(np.pi * z)
    b = np.column_stack([-np.pi * f * c, (2 - 3 * r) * s])
    return MagnetostaticFields(f * s, b, b / mu, (3 + np.pi ** 2 * f) * s / mu, np.full(len(r), mr))


def axisymmetric_sine_energy(*, relative_permeability=1.0):
    """X3 stored energy (J) in [0, 1] x [0, 1] m over the full revolution: W = pi/(2 mu) (1/4 + pi^2/60)."""
    refuse_text(relative_permeability=relative_permeability)
    return np.pi / (2 * mu_0 * _mu_r(relative_permeability)) * (0.25 + np.pi ** 2 / 60)
