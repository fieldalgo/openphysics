# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Viscous and thermal boundary-layer losses of narrow tubes and slits: the low-reduced-frequency model.

Package-private, SI units: the closed forms behind ``galerkin.acoustics3d.NarrowDuct``. Time dependence
exp(-i omega t), galerkin's public convention.

Across the cross-section of a duct narrow compared with the wavelength, the axial velocity v and the
temperature fluctuation T obey diffusion equations driven by the axial pressure gradient p' and by the
pressure p:

    eta lap v + i omega rho v = p',        kappa lap T + i omega rho c_p T = i omega p,

with v = 0 and T = 0 on the wall. Writing both with the profile w of ``lap w + beta^2 w = 1`` (w = 0 on the
wall), beta^2 = i omega rho / eta for the velocity and Pr beta^2 for the temperature (Pr = eta c_p /
kappa), the cross-section averages give the effective density and bulk modulus of the equivalent fluid:

    rho_eff = eta / (i omega <w>),        1/K_eff = 1/P0 - i omega <w_t> / (kappa T0).

The averages have closed forms:

- circular tube of radius r: <w> = (1 - 2 J1(beta r) / (beta r J0(beta r))) / beta^2;
- slit of half-gap h: <w> = (1 - tan(beta h) / (beta h)) / beta^2.

The gas is ideal: P0 = rho c^2 / gamma with gamma = 1 + c^2 / (c_p T0). These are the forms of Zwikker and
Kosten (1949) and Stinson (J. Acoust. Soc. Am. 89, 550, 1991), derived here as above. As the boundary layers
thin, <w> tends to 1/beta^2 and the fluid to the lossless rho and rho c^2 = gamma P0. As the frequency
falls, the flow tends to Poiseuille flow and the compression to the isothermal P0.
"""
import numpy as np
from scipy.special import jve

SHAPES = ("circle", "slit")


#: below this |beta size| the averages are summed from their power series: the closed forms subtract two
#: numbers close to 1 there and lose the digits of the inertial (real) part of rho_eff
SERIES_BELOW = 2.0
_TERMS = 40


def _series_numerator(shape, z):
    """z J0(z) - 2 J1(z) (circle) or z cos z - sin z (slit), summed without the cancelling first terms."""
    k = np.arange(1, _TERMS + 1)
    if shape == "circle":
        # (-1)^k z^(2k+1) k / (4^k (k!)^2 (k + 1))
        log_coef = np.log(k) - k * np.log(4.0) - 2.0 * np.cumsum(np.log(k)) - np.log(k + 1.0)
    else:
        # (-1)^k z^(2k+1) 2k / (2k + 1)!
        log_coef = np.log(2.0 * k) - np.cumsum(np.log(2.0 * k) + np.log(2.0 * k + 1.0))
    return np.sum((-1.0) ** k * np.exp(log_coef) * z ** (2 * k + 1))


def mean_profile(shape, beta, size):
    """<w> for ``beta`` (complex) over a circle of radius ``size`` or a slit of half-gap ``size``.

    J1/J0 is taken as the ratio of the exponentially scaled Bessel functions, which does not overflow when
    the boundary layer is thin (|beta size| large). Below ``SERIES_BELOW`` the numerator of
    1 - 2 J1/(z J0) = (z J0 - 2 J1)/(z J0), or of 1 - tan z / z = (z cos z - sin z)/(z cos z), is summed from
    its power series, whose leading terms cancel exactly.
    """
    if shape not in SHAPES:
        raise ValueError(f"cross_section must be one of {SHAPES}, not {shape!r}")
    z = beta * size
    if abs(z) < SERIES_BELOW:
        denominator = z * (jve(0, z) * np.exp(abs(z.imag)) if shape == "circle" else np.cos(z))
        return _series_numerator(shape, z) / denominator / beta ** 2
    if shape == "circle":
        return (1.0 - 2.0 * (jve(1, z) / jve(0, z)) / z) / beta ** 2
    return (1.0 - np.tan(z) / z) / beta ** 2


def effective_fluid(shape, size, *, omega, rho, c, eta, kappa, cp, t0):
    """(rho_eff, K_eff), complex, of the equivalent fluid of a duct of ``shape`` and ``size`` (radius or
    half-gap)."""
    gamma = 1.0 + c * c / (cp * t0)
    p0 = rho * c * c / gamma
    beta = np.sqrt(1j * omega * rho / eta)
    prandtl = eta * cp / kappa
    w = mean_profile(shape, beta, size)
    w_t = mean_profile(shape, beta * np.sqrt(prandtl), size)
    rho_eff = eta / (1j * omega * w)
    k_eff = 1.0 / (1.0 / p0 - 1j * omega * w_t / (kappa * t0))
    return complex(rho_eff), complex(k_eff)
