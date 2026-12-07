# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form linear piezoelectric statics: thickness-mode plates, plane-strain patches and a manufactured
plane-strain solution, plus the thickness-mode resonance (report only).

Constitutive law (e-form): sigma = c^E S - e^T E, D = e S + epsilon^S E. S is the Voigt strain with engineering
shear (gamma = 2 eps_ij), order 1 = xx, 2 = yy, 3 = zz, 4 = yz, 5 = xz, 6 = xy, in the material axes; the poling
axis is material axis 3. Inputs: ``elasticity_tensor`` c^E (6 x 6, Pa), ``piezoelectric_stress_coefficient`` e
(3 x 6, C/m^2), ``relative_permittivity`` epsilon^S/epsilon_0 (3 x 3). ``strain_charge_to_e_form`` converts the
datasheet (strain-charge) form s^E, d, epsilon^T: c^E = (s^E)^-1, e = d c^E, epsilon^S = epsilon^T - d c^E d^T.

Electrode charge: surface_charge_density = -D . n, n the outward normal of the piezoelectric, positive when the
electrode carries positive charge (the sign of the conductor charges of galerkin's electrostatics).

thickness_mode      a plate of ``thickness`` t poled along z (material 3), laterally clamped (S1 = S2 = 0), u = 0
                    and phi = 0 at z = 0. With no body force and no free charge sigma_3 and D_3 are constant, so the
                    fields are uniform. ``kind``:
                    "open"     D_3 = 0, top traction T (``traction``, z component, tension positive):
                               S = T/c33^D, c33^D = c33^E + e33^2/eps33^S, E = -(e33/eps33^S) S, top potential -E t;
                    "short"    top potential 0: S = T/c33^E, D_3 = e33 S, top charge -D_3;
                    "voltage"  top potential V (``electric_potential``), traction 0: E = -V/t, S = (e33/c33^E) E,
                               D_3 = (e33^2/c33^E + eps33^S) E, top charge -D_3.
                    electromechanical_coupling_squared k_t^2 = e33^2/(c33^D eps33^S) = 1 - c33^E/c33^D: under the
                    same traction, the work 1/2 T u(t) at short circuit (T^2 t/(2 c^E)) exceeds the open-circuit
                    work (T^2 t/(2 c^D)) by the fraction k_t^2. (The other common figure, k^2/(1 - k^2) =
                    e33^2/(c33^E eps33^S), is not returned.)
thickness_mode_resonance  free faces, report only: antiresonance f_a = sqrt(c33^D/rho)/(2 t); resonance f_r the
                    root of k_t^2 = (pi f_r/(2 f_a)) tan(pi (f_a - f_r)/(2 f_a)) in (0, f_a).
plane strain        the plane (x, y) is the material plane (1, 3) (y along the poling), the out-of-plane axis z is
                    material 2 with S2 = 0 (plane strain) and E2 = 0. The fields follow from the full 3D e-form with
                    those two constraints; the in-plane stress (sigma_xx, sigma_yy, sigma_xy) = (sigma_1, sigma_3,
                    sigma_5) and D = (D_1, D_3) then use c11, c13, c33, c55, e15, e31, e33, eps11^S, eps33^S only,
                    and sigma_zz = sigma_2 = c12 S1 + c13 S3 - e31 E3 is returned in the stress tensor.
uniform_plane_strain   u = G x (``displacement_gradient`` G), phi = -E . x (``electric_field`` E): uniform fields,
                    equilibrium and Gauss hold with no body force and no free charge.
manufactured_plane_strain   on [0, Lx] x [0, Ly] (``length``), a = pi/Lx, b = pi/Ly:
                    u_x = U0 sin(a x + 0.3) cos(b y + 0.2), u_y = U0 cos(a x + 0.5) sin(b y + 0.1),
                    phi = PHI0 sin(a x + 0.4) cos(b y + 0.7), U0 = 1e-9 m, PHI0 = 10 V; the body force
                    f = -div sigma and the free charge density rho_f = div D are returned in closed form.
*_boundary          traction sigma . n and surface charge -D . n at points on the edges of the rectangle (outward
                    normal; corners are refused).

Out of scope: poling tilted in the plane, dynamic 2D, poling out of the plane (the 1-2 plane), nonlinearity, losses.

Material data: ``PZT_5H`` and ``PZT_4`` hold the strain-charge constants published on eFunda's piezoelectric
material pages (https://www.efunda.com/materials/piezo/material_data/matdata_output.cfm?Material_ID=PZT-5H and
...=PZT-4, read 2026-12-07; a secondary compilation that names no original source; three significant digits). Use
``strain_charge_to_e_form(**PZT_5H)`` for the e-form.

All quantities SI, keyword-only registry names; a str for a quantity raises TypeError.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.constants import epsilon_0
from scipy.optimize import brentq

from ._checks import pair, refuse_text

__all__ = ["PZT_5H", "PZT_4", "PiezoelectricMaterial", "ThicknessModeFields", "ThicknessModeResonance",
           "PlaneStrainFields", "PlaneStrainBoundary", "strain_charge_to_e_form", "thickness_mode",
           "thickness_mode_resonance", "uniform_plane_strain", "uniform_plane_strain_boundary",
           "manufactured_plane_strain", "manufactured_plane_strain_boundary"]

U0, PHI0 = 1e-9, 10.0
PHASES = (0.3, 0.2, 0.5, 0.1, 0.4, 0.7)


def _voigt_6mm(s11, s12, s13, s33, s44, s66):
    s = np.zeros((6, 6))
    s[0, 0] = s[1, 1] = s11
    s[0, 1] = s[1, 0] = s12
    s[0, 2] = s[2, 0] = s[1, 2] = s[2, 1] = s13
    s[2, 2] = s33
    s[3, 3] = s[4, 4] = s44
    s[5, 5] = s66
    return s


def _d_6mm(d15, d31, d33):
    d = np.zeros((3, 6))
    d[0, 4] = d[1, 3] = d15
    d[2, 0] = d[2, 1] = d31
    d[2, 2] = d33
    return d


#: eFunda strain-charge data (s^E in m^2/N, d in C/N, epsilon^T/epsilon_0), poling along material axis 3
PZT_5H = dict(elastic_compliance=_voigt_6mm(16.5e-12, -4.78e-12, -8.45e-12, 20.7e-12, 43.5e-12, 42.6e-12),
              piezoelectric_strain_coefficient=_d_6mm(741e-12, -274e-12, 593e-12),
              relative_permittivity=np.diag([3130.0, 3130.0, 3400.0]))
PZT_4 = dict(elastic_compliance=_voigt_6mm(12.3e-12, -4.05e-12, -5.31e-12, 15.5e-12, 39.0e-12, 32.7e-12),
             piezoelectric_strain_coefficient=_d_6mm(496e-12, -123e-12, 289e-12),
             relative_permittivity=np.diag([1475.0, 1475.0, 1300.0]))
#: eFunda density of both, kg/m^3
PZT_DENSITY = 7500.0


@dataclass
class PiezoelectricMaterial:
    elasticity_tensor: np.ndarray                 # c^E (6, 6) Pa
    piezoelectric_stress_coefficient: np.ndarray  # e (3, 6) C/m^2
    relative_permittivity: np.ndarray             # epsilon^S/epsilon_0 (3, 3)


@dataclass
class ThicknessModeFields:
    displacement: np.ndarray                      # (N,) m along z
    electric_potential: np.ndarray                # (N,) V
    strain: float                                 # S_3
    stress: float                                 # sigma_3, Pa
    electric_field: float                         # E_3, V/m
    electric_flux_density: float                  # D_3, C/m^2
    surface_charge_density: float                 # top electrode, -D_3, C/m^2
    electromechanical_coupling_squared: float     # k_t^2


@dataclass
class ThicknessModeResonance:
    antiresonant_frequency: float                 # Hz
    resonant_frequency: float                     # Hz
    electromechanical_coupling_squared: float


@dataclass
class PlaneStrainFields:
    displacement: np.ndarray                      # (N, 2) m
    electric_potential: np.ndarray                # (N,) V
    strain: np.ndarray                            # (N, 3, 3) tensor components (shear eps_ij = gamma/2), (x, y, z)
    stress: np.ndarray                            # (N, 3, 3) Pa, (x, y, z), z out of plane
    electric_field: np.ndarray                    # (N, 2) V/m
    electric_flux_density: np.ndarray             # (N, 2) C/m^2
    body_force_density: np.ndarray                # (N, 2) N/m^3, -div sigma
    free_charge_density: np.ndarray               # (N,) C/m^3, div D


@dataclass
class PlaneStrainBoundary:
    traction: np.ndarray                          # (N, 2) Pa, sigma . n
    surface_charge_density: np.ndarray            # (N,) C/m^2, -D . n


# ---- checks -----------------------------------------------------------------------------------------------------

def _real(value, name, positive=True):
    a = np.asarray(value)
    if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
        raise ValueError(f"{name} must be a finite real scalar")
    if positive and not a > 0:
        raise ValueError(f"{name} must be > 0")
    return float(a)


def _matrix(value, name, shape):
    a = np.asarray(value)
    if a.shape != shape or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be a finite real {shape[0]} x {shape[1]} array")
    return a.astype(float)


def _spd(a, name):
    if np.max(np.abs(a - a.T)) > 1e-12 * np.max(np.abs(a)):
        raise ValueError(f"{name} must be symmetric")
    try:
        np.linalg.cholesky(0.5 * (a + a.T))
    except np.linalg.LinAlgError:
        raise ValueError(f"{name} must be positive definite") from None
    return 0.5 * (a + a.T)


def _material(elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity):
    refuse_text(elasticity_tensor=elasticity_tensor, piezoelectric_stress_coefficient=piezoelectric_stress_coefficient,
                relative_permittivity=relative_permittivity)
    c = _spd(_matrix(elasticity_tensor, "elasticity_tensor", (6, 6)), "elasticity_tensor")
    e = _matrix(piezoelectric_stress_coefficient, "piezoelectric_stress_coefficient", (3, 6))
    eps = _spd(_matrix(relative_permittivity, "relative_permittivity", (3, 3)), "relative_permittivity") * epsilon_0
    return c, e, eps


# ---- conversion -------------------------------------------------------------------------------------------------

def strain_charge_to_e_form(*, elastic_compliance, piezoelectric_strain_coefficient,
                            relative_permittivity) -> PiezoelectricMaterial:
    """s^E, d, epsilon^T/epsilon_0 (strain-charge form) -> c^E, e, epsilon^S/epsilon_0 (e-form)."""
    refuse_text(elastic_compliance=elastic_compliance, piezoelectric_strain_coefficient=piezoelectric_strain_coefficient,
                relative_permittivity=relative_permittivity)
    s = _spd(_matrix(elastic_compliance, "elastic_compliance", (6, 6)), "elastic_compliance")
    d = _matrix(piezoelectric_strain_coefficient, "piezoelectric_strain_coefficient", (3, 6))
    eps_t = _spd(_matrix(relative_permittivity, "relative_permittivity", (3, 3)), "relative_permittivity")
    c = np.linalg.inv(s)
    c = 0.5 * (c + c.T)
    e = d @ c
    eps_s = eps_t - (d @ c @ d.T) / epsilon_0
    eps_s = 0.5 * (eps_s + eps_s.T)
    try:
        np.linalg.cholesky(eps_s)
    except np.linalg.LinAlgError:
        raise ValueError("the clamped permittivity epsilon^S is not positive definite") from None
    return PiezoelectricMaterial(c, e, eps_s)


# ---- thickness mode ---------------------------------------------------------------------------------------------

def _thickness_constants(c, e, eps):
    c33, e33, eps33 = c[2, 2], e[2, 2], eps[2, 2]
    c33d = c33 + e33 * e33 / eps33
    return c33, e33, eps33, c33d, e33 * e33 / (c33d * eps33)


def thickness_mode(points, *, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity, thickness,
                   kind, traction=None, electric_potential=None) -> ThicknessModeFields:
    """Static thickness mode of a laterally clamped plate (see the module docstring); points are z in [0, t].
    "open" and "short" take ``traction`` (and no potential); "voltage" takes ``electric_potential`` (and no
    traction: the top face is traction-free)."""
    refuse_text(points=points, thickness=thickness, traction=traction, electric_potential=electric_potential)
    c, e, eps = _material(elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity)
    t = _real(thickness, "thickness")
    if not isinstance(kind, str) or kind not in ("open", "short", "voltage"):
        raise ValueError('kind must be "open", "short" or "voltage"')
    if kind == "voltage":
        if traction is not None or electric_potential is None:
            raise ValueError('kind "voltage" takes electric_potential (top electrode) and no traction')
        T, V = 0.0, _real(electric_potential, "electric_potential", positive=False)
    else:
        if traction is None or electric_potential is not None:
            raise ValueError(f'kind "{kind}" takes traction (top face, z component) and no electric_potential')
        T, V = _real(traction, "traction", positive=False), 0.0
    z = np.asarray(points)
    if z.ndim != 1 or z.dtype.kind not in "iuf" or not np.all(np.isfinite(z)) or np.any(z < 0) or np.any(z > t):
        raise ValueError("points must be a 1D array of z in [0, thickness]")
    c33, e33, eps33, c33d, k2 = _thickness_constants(c, e, eps)
    if kind == "open":
        S = T / c33d
        E = -e33 / eps33 * S
        D = 0.0
    elif kind == "short":
        S = T / c33
        E = 0.0
        D = e33 * S
    else:
        E = -V / t
        S = e33 / c33 * E
        D = (e33 * e33 / c33 + eps33) * E
    sigma = c33 * S - e33 * E
    z = z.astype(float)
    return ThicknessModeFields(S * z, -E * z, S, sigma, E, D, -D, k2)


def thickness_mode_resonance(*, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity,
                             thickness, mass_density) -> ThicknessModeResonance:
    """Thickness-extensional resonance of a free plate (report only; see the module docstring)."""
    refuse_text(thickness=thickness, mass_density=mass_density)
    c, e, eps = _material(elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity)
    t = _real(thickness, "thickness")
    rho = _real(mass_density, "mass_density")
    c33, e33, eps33, c33d, k2 = _thickness_constants(c, e, eps)
    fa = math.sqrt(c33d / rho) / (2.0 * t)
    if k2 == 0.0:
        return ThicknessModeResonance(fa, fa, 0.0)
    g = lambda x: math.pi * x / 2.0 * math.tan(math.pi * (1.0 - x) / 2.0) - k2
    x = brentq(g, 1e-15, 1.0, xtol=1e-16, rtol=4.0 * np.finfo(float).eps)
    return ThicknessModeResonance(fa, x * fa, k2)


# ---- plane strain -----------------------------------------------------------------------------------------------

def _constitutive(c, e, eps, grad_u, grad_phi):
    """Full 3D e-form with S2 = E2 = 0. grad_u (..., 2, 2) = du_i/dx_j in (x, y); grad_phi (..., 2).
    Returns stress (..., 3, 3) and D (..., 2) in (x, y, z), z = material 2 out of plane."""
    shape = grad_u.shape[:-2]
    S = np.zeros(shape + (6,))
    S[..., 0] = grad_u[..., 0, 0]                    # S1 = du_x/dx
    S[..., 2] = grad_u[..., 1, 1]                    # S3 = du_y/dy (material 3 = y)
    S[..., 4] = grad_u[..., 0, 1] + grad_u[..., 1, 0]  # S5 = gamma_13 = gamma_xy
    E = np.zeros(shape + (3,))
    E[..., 0] = -grad_phi[..., 0]                    # E1 = E_x
    E[..., 2] = -grad_phi[..., 1]                    # E3 = E_y
    sig = S @ c.T - E @ e                            # sigma = c S - e^T E
    D = S @ e.T + E @ eps.T                          # D = e S + eps E
    # material (1, 2, 3) = global (x, z, y): Voigt 4 = (2,3) = (z,y), 5 = (1,3) = (x,y), 6 = (1,2) = (x,z)
    stress = np.zeros(shape + (3, 3))
    stress[..., 0, 0], stress[..., 1, 1], stress[..., 2, 2] = sig[..., 0], sig[..., 2], sig[..., 1]
    stress[..., 0, 1] = stress[..., 1, 0] = sig[..., 4]
    stress[..., 1, 2] = stress[..., 2, 1] = sig[..., 3]
    stress[..., 0, 2] = stress[..., 2, 0] = sig[..., 5]
    return stress, np.stack([D[..., 0], D[..., 2]], -1)


def _strain_tensor(grad_u):
    eps = np.zeros(grad_u.shape[:-2] + (3, 3))
    eps[..., :2, :2] = 0.5 * (grad_u + np.swapaxes(grad_u, -1, -2))
    return eps


def _points2(points):
    p = np.asarray(points)
    if p.ndim != 2 or p.shape[1] != 2 or p.dtype.kind not in "iuf" or not np.all(np.isfinite(p)):
        raise ValueError("points must be an (N, 2) array of finite coordinates")
    return p.astype(float)


def _uniform_inputs(displacement_gradient, electric_field):
    refuse_text(displacement_gradient=displacement_gradient, electric_field=electric_field)
    G = _matrix(displacement_gradient, "displacement_gradient", (2, 2))
    a = np.asarray(electric_field)
    if a.shape != (2,) or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)):
        raise ValueError("electric_field must be two finite real components (E_x, E_y)")
    return G, a.astype(float)


def uniform_plane_strain(points, *, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity,
                         displacement_gradient, electric_field) -> PlaneStrainFields:
    """u = G x, phi = -E . x (zero at the origin): uniform plane-strain fields."""
    refuse_text(points=points)
    c, e, eps = _material(elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity)
    G, Ef = _uniform_inputs(displacement_gradient, electric_field)
    p = _points2(points)
    n = len(p)
    grad_u = np.broadcast_to(G, (n, 2, 2))
    grad_phi = np.broadcast_to(-Ef, (n, 2))
    stress, D = _constitutive(c, e, eps, grad_u, grad_phi)
    return PlaneStrainFields(p @ G.T, -(p @ Ef), _strain_tensor(grad_u), stress, np.broadcast_to(Ef, (n, 2)).copy(),
                             D, np.zeros((n, 2)), np.zeros(n))


def _rectangle_normals(p, lo, hi):
    tol = 1e-12 * max(hi[0] - lo[0], hi[1] - lo[1])
    on = np.stack([np.abs(p[:, 0] - lo[0]) <= tol, np.abs(p[:, 0] - hi[0]) <= tol,
                   np.abs(p[:, 1] - lo[1]) <= tol, np.abs(p[:, 1] - hi[1]) <= tol], -1)
    inside = ((p[:, 0] >= lo[0] - tol) & (p[:, 0] <= hi[0] + tol) & (p[:, 1] >= lo[1] - tol)
              & (p[:, 1] <= hi[1] + tol))
    if not np.all(inside) or not np.all(on.sum(axis=1) == 1):
        raise ValueError("boundary points must lie on exactly one edge of the rectangle (corners are refused)")
    normals = np.array([[-1.0, 0.0], [1.0, 0.0], [0.0, -1.0], [0.0, 1.0]])
    return normals[np.argmax(on, axis=1)]


def _corners(lower_corner_position, upper_corner_position):
    refuse_text(lower_corner_position=lower_corner_position, upper_corner_position=upper_corner_position)
    lo = [_real(v, "lower_corner_position", positive=False) for v in pair(lower_corner_position,
                                                                           "lower_corner_position")]
    hi = [_real(v, "upper_corner_position", positive=False) for v in pair(upper_corner_position,
                                                                           "upper_corner_position")]
    if not (lo[0] < hi[0] and lo[1] < hi[1]):
        raise ValueError("lower_corner_position must be below and left of upper_corner_position")
    return lo, hi


def _boundary(fields, normals):
    traction = np.einsum("nij,nj->ni", fields.stress[:, :2, :2], normals)
    charge = -np.einsum("ni,ni->n", fields.electric_flux_density, normals)
    return PlaneStrainBoundary(traction, charge)


def uniform_plane_strain_boundary(points, *, elasticity_tensor, piezoelectric_stress_coefficient,
                                  relative_permittivity, displacement_gradient, electric_field, lower_corner_position,
                                  upper_corner_position) -> PlaneStrainBoundary:
    """Traction sigma . n and surface charge -D . n of ``uniform_plane_strain`` on the rectangle's edges."""
    lo, hi = _corners(lower_corner_position, upper_corner_position)
    p = _points2(points)
    normals = _rectangle_normals(p, lo, hi)
    f = uniform_plane_strain(p, elasticity_tensor=elasticity_tensor,
                             piezoelectric_stress_coefficient=piezoelectric_stress_coefficient,
                             relative_permittivity=relative_permittivity, displacement_gradient=displacement_gradient,
                             electric_field=electric_field)
    return _boundary(f, normals)


def _manufactured_derivatives(p, Lx, Ly):
    """u, phi, grad u (N,2,2), grad phi (N,2), and d/dx_k of grad u (N,2,2,2) and of grad phi (N,2,2)."""
    a, b = math.pi / Lx, math.pi / Ly
    p1, p2, p3, p4, p5, p6 = PHASES
    x, y = p[:, 0], p[:, 1]
    sx1, cx1 = np.sin(a * x + p1), np.cos(a * x + p1)
    sy2, cy2 = np.sin(b * y + p2), np.cos(b * y + p2)
    sx3, cx3 = np.sin(a * x + p3), np.cos(a * x + p3)
    sy4, cy4 = np.sin(b * y + p4), np.cos(b * y + p4)
    sx5, cx5 = np.sin(a * x + p5), np.cos(a * x + p5)
    sy6, cy6 = np.sin(b * y + p6), np.cos(b * y + p6)
    ux = U0 * sx1 * cy2
    uy = U0 * cx3 * sy4
    phi = PHI0 * sx5 * cy6
    n = len(p)
    g = np.zeros((n, 2, 2))
    g[:, 0, 0] = U0 * a * cx1 * cy2
    g[:, 0, 1] = -U0 * b * sx1 * sy2
    g[:, 1, 0] = -U0 * a * sx3 * sy4
    g[:, 1, 1] = U0 * b * cx3 * cy4
    gp = np.stack([PHI0 * a * cx5 * cy6, -PHI0 * b * sx5 * sy6], -1)
    h = np.zeros((n, 2, 2, 2))                       # h[:, i, j, k] = d^2 u_i/dx_j dx_k
    h[:, 0, 0, 0] = -U0 * a * a * sx1 * cy2
    h[:, 0, 0, 1] = h[:, 0, 1, 0] = -U0 * a * b * cx1 * sy2
    h[:, 0, 1, 1] = -U0 * b * b * sx1 * cy2
    h[:, 1, 0, 0] = -U0 * a * a * cx3 * sy4
    h[:, 1, 0, 1] = h[:, 1, 1, 0] = -U0 * a * b * sx3 * cy4
    h[:, 1, 1, 1] = -U0 * b * b * cx3 * sy4
    hp = np.zeros((n, 2, 2))                         # hp[:, j, k] = d^2 phi/dx_j dx_k
    hp[:, 0, 0] = -PHI0 * a * a * sx5 * cy6
    hp[:, 0, 1] = hp[:, 1, 0] = -PHI0 * a * b * cx5 * sy6
    hp[:, 1, 1] = -PHI0 * b * b * sx5 * cy6
    return np.stack([ux, uy], -1), phi, g, gp, h, hp


def _length(length):
    refuse_text(length=length)
    return tuple(_real(v, "length") for v in pair(length, "length"))


def manufactured_plane_strain(points, *, elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity,
                              length) -> PlaneStrainFields:
    """The manufactured plane-strain solution on [0, Lx] x [0, Ly] (``length = (Lx, Ly)``) with its body force and
    free charge density (see the module docstring)."""
    refuse_text(points=points)
    c, e, eps = _material(elasticity_tensor, piezoelectric_stress_coefficient, relative_permittivity)
    Lx, Ly = _length(length)
    p = _points2(points)
    tol = 1e-12 * max(Lx, Ly)
    if np.any(p[:, 0] < -tol) or np.any(p[:, 0] > Lx + tol) or np.any(p[:, 1] < -tol) or np.any(p[:, 1] > Ly + tol):
        raise ValueError("points must lie in [0, Lx] x [0, Ly]")
    u, phi, g, gp, h, hp = _manufactured_derivatives(p, Lx, Ly)
    stress, D = _constitutive(c, e, eps, g, gp)
    # div: the constitutive map is linear, so d/dx_k of (stress, D) is the map applied to the k-derivatives
    div_sigma = np.zeros((len(p), 2))
    div_d = np.zeros(len(p))
    for k in range(2):
        sk, dk = _constitutive(c, e, eps, h[:, :, :, k], hp[:, :, k])
        div_sigma += sk[:, :2, k]
        div_d += dk[:, k]
    return PlaneStrainFields(u, phi, _strain_tensor(g), stress, -gp, D, -div_sigma, div_d)


def manufactured_plane_strain_boundary(points, *, elasticity_tensor, piezoelectric_stress_coefficient,
                                       relative_permittivity, length) -> PlaneStrainBoundary:
    """Traction sigma . n and surface charge -D . n of ``manufactured_plane_strain`` on the edges of [0, Lx] x [0, Ly]."""
    Lx, Ly = _length(length)
    p = _points2(points)
    normals = _rectangle_normals(p, (0.0, 0.0), (Lx, Ly))
    f = manufactured_plane_strain(p, elasticity_tensor=elasticity_tensor,
                                  piezoelectric_stress_coefficient=piezoelectric_stress_coefficient,
                                  relative_permittivity=relative_permittivity, length=(Lx, Ly))
    return _boundary(f, normals)
