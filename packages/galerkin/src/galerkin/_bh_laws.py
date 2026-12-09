# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The B-H laws behind galerkin.magnetostatics.FrohlichBH and BHCurve.

Package-private. A law holds what a curve fixes when it is built (Froehlich's a and b, the table's
PCHIP interpolant and its integrals); what a curve reads from its public attributes at each
evaluation (Froehlich's initial reluctivity, the table's last point) comes in as an argument, so a
law evaluates exactly as the curve's own methods did. ``BHLaw`` bundles one curve's evaluations:
h(B) = H (A/m), dh(B) = dH/dB, w(B) = int_0^B H dB' (J/m^3), coenergy(B, H) = int_0^H B dH' (J/m^3)
and nu0() = dH/dB at 0. Moved unchanged from galerkin.magnetostatics.

A curve registers its law when it is built (and again when it is copied or unpickled), keyed by the
curve object itself, so the 2D and 3D solves take the law through ``material_law`` and read no
private member of a curve.
"""
import weakref
from functools import partial
from typing import Callable, NamedTuple

import numpy as np
from scipy.constants import mu_0


class BHLaw(NamedTuple):
    h: Callable
    dh: Callable
    w: Callable
    coenergy: Callable
    nu0: Callable


_LAWS = weakref.WeakKeyDictionary()


def register(curve, law):
    """Record the law a curve fixed when it was built."""
    _LAWS[curve] = law


def material_law(curve):
    """The law a curve registered when it was built, bound to the curve's current public attributes
    (as its own methods read them)."""
    return _LAWS[curve].bind_to(curve)


class FrohlichLaw:
    """``B = mu0 H + H / (a + b H)``: a and b as the curve computed them when it was built."""

    def __init__(self, a, b):
        self._a, self._b = a, b

    def h(self, B):
        B = np.asarray(B, dtype=float)
        a, b = self._a, self._b
        c2, c1, c0 = mu_0*b, mu_0*a + 1.0 - b*B, a*B
        disc = np.sqrt(c1*c1 + 4.0*c2*c0)
        safe = np.where(c1 > 0, c1 + disc, 1.0)
        return np.where(c1 > 0, 2.0*c0/safe, (disc - c1)/(2.0*c2))

    def dh(self, B):
        H = self.h(B)
        return 1.0/(mu_0 + self._a/(self._a + self._b*H)**2)

    def w(self, B):
        # int_0^B H dB' = int_0^H h B'(h) dh with B'(h) = mu0 + a/(a + b h)^2: a closed form found
        # independently of the coenergy's (their sum H B is checked):
        # mu0 H^2/2 + (a/b^2) [ln(1 + x) - x/(1 + x)], x = b H / a (a series for x < 0.1).
        a, b = self._a, self._b
        H = self.h(B)
        x = b*H/a
        k = np.arange(2, 40)
        series = np.sum(((-1.0)**k*(k - 1)/k)*np.minimum(x, 0.1)[..., None]**k, axis=-1)
        bracket = np.where(x < 0.1, series, np.log1p(x) - x/(1.0 + x))
        return 0.5*mu_0*H*H + a/(b*b)*bracket

    def coenergy(self, B, H):
        a, b = self._a, self._b
        H = np.asarray(H, dtype=float)
        # mu0 H^2/2 + H/b - (a/b^2) ln(1 + x) = mu0 H^2/2 + (a/b^2) [x - ln(1 + x)], x = b H / a
        x = b*H/a
        k = np.arange(2, 40)
        series = np.sum(((-1.0)**k/k)*np.minimum(x, 0.1)[..., None]**k, axis=-1)
        return 0.5*mu_0*H*H + a/(b*b)*np.where(x < 0.1, series, x - np.log1p(x))

    def bind(self, initial_relative_permeability):
        nu0 = 1.0/(mu_0*initial_relative_permeability)
        return BHLaw(self.h, self.dh, self.w, self.coenergy, lambda: nu0)

    def bind_to(self, curve):
        return self.bind(curve.initial_relative_permeability)


class TableLaw:
    """H(B) the PCHIP interpolant of the table the curve was built from, continued beyond the
    curve's current last point (top, end) with the vacuum slope."""

    def __init__(self, magnetic_flux_density, magnetic_field):
        from scipy.interpolate import PchipInterpolator
        self._H = PchipInterpolator(magnetic_flux_density, magnetic_field, extrapolate=False)
        self._dH = self._H.derivative()
        self._W = self._H.antiderivative()

    def h(self, B, top, end):
        B = np.asarray(B, dtype=float)
        return np.where(B > top, end + (B - top)/mu_0, self._H(np.minimum(B, top)))

    def dh(self, B, top):
        B = np.asarray(B, dtype=float)
        return np.where(B > top, 1.0/mu_0, self._dH(np.minimum(B, top)))

    def w(self, B, top, end):
        B = np.asarray(B, dtype=float)
        d = B - top
        return np.where(B > top, float(self._W(top)) + end*d + d*d/(2*mu_0), self._W(np.minimum(B, top)))

    def nu0(self):
        return float(self._dH(0.0))

    def bind(self, magnetic_flux_density, magnetic_field):
        top, end = magnetic_flux_density[-1], magnetic_field[-1]
        w = partial(self.w, top=top, end=end)

        def coenergy(B, H):
            return np.asarray(H)*np.asarray(B) - w(B)     # the Legendre transform (no independent form)
        return BHLaw(partial(self.h, top=top, end=end), partial(self.dh, top=top), w, coenergy, self.nu0)

    def bind_to(self, curve):
        return self.bind(curve.magnetic_flux_density, curve.magnetic_field)
