# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""J2 finite-strain plasticity for explicit dynamics: the law, the hardening rules and the point update.

F = Fe Fp with zero plastic spin and Hencky elasticity, tau = K ln J I + 2 mu dev eps_e, eps_e = 1/2 ln be. The
deviatoric part is returned in the principal logarithmic strains of the isochoric trial be = Fh Cp^-1 Fh^T,
Fh = J^(-1/3) F (the backward exponential map; det Cp^-1 = 1 is kept because the flow is deviatoric). The
volumetric part is not touched by the return: it is K ln J per element or, with nodal_volume, the derivative of a
nodal energy (galerkin.explicit_dynamics3d). The flow stress sigma_f(ep) hardens isotropically.
"""
from dataclasses import dataclass
from typing import Any

import numpy as np

from .core.checks import finite_scalar, real_array

__all__ = ["J2Plasticity", "LinearHardening", "TabularHardening", "VoceHardening"]

_SQ23 = np.sqrt(2.0/3.0)
#: Voce return: Newton iterations allowed, and the relative tolerance on the plastic multiplier
_NEWTON_LIMIT = 60
_NEWTON_TOL = 1e-14


def _nonnegative(value, name):
    x = finite_scalar(value, name)
    if not x >= 0:
        raise ValueError(f"{name} must be a finite number >= 0")
    return float(x)


@dataclass(frozen=True)
class LinearHardening:
    """sigma_f = sigma_y + modulus ep (modulus in Pa, >= 0; 0 is perfect plasticity)."""
    modulus: Any = 0.0

    def __post_init__(self):
        object.__setattr__(self, "modulus", _nonnegative(self.modulus, "LinearHardening modulus"))


@dataclass(frozen=True)
class VoceHardening:
    """sigma_f = sigma_y + saturation (1 - exp(-rate ep)) + modulus ep (saturation and modulus in Pa, rate
    dimensionless; all >= 0)."""
    saturation: Any
    rate: Any
    modulus: Any = 0.0

    def __post_init__(self):
        for name in ("saturation", "rate", "modulus"):
            object.__setattr__(self, name, _nonnegative(getattr(self, name), f"VoceHardening {name}"))


@dataclass(frozen=True)
class TabularHardening:
    """sigma_f piecewise linear through (plastic_strains[i], stresses[i]) in Pa, constant after the last point.

    plastic_strains starts at 0 and increases strictly; stresses do not decrease, and stresses[0] is the yield
    stress (J2Plasticity's yield_stress must equal it).
    """
    plastic_strains: Any
    stresses: Any

    def __post_init__(self):
        e = real_array(self.plastic_strains, "TabularHardening plastic_strains")
        s = real_array(self.stresses, "TabularHardening stresses")
        if e.ndim != 1 or s.shape != e.shape or e.size < 2:
            raise ValueError("TabularHardening needs two 1D arrays of equal length >= 2")
        if not (np.all(np.isfinite(e)) and np.all(np.isfinite(s))):
            raise ValueError("TabularHardening values must be finite")
        if e[0] != 0 or not np.all(np.diff(e) > 0):
            raise ValueError("TabularHardening plastic_strains must start at 0 and increase strictly")
        if not s[0] > 0 or not np.all(np.diff(s) >= 0):
            raise ValueError("TabularHardening stresses must be > 0 and must not decrease (no softening)")
        object.__setattr__(self, "plastic_strains", e.copy())
        object.__setattr__(self, "stresses", s.copy())


@dataclass(frozen=True)
class J2Plasticity:
    """Finite-strain J2 plasticity with isotropic hardening for solve_explicit_dynamics_3d(model=...).

    yield_stress (Pa, > 0, a scalar); hardening is a LinearHardening (default: perfect plasticity),
    VoceHardening or TabularHardening. nodal_volume (default True) takes the volumetric energy at the nodes
    (average nodal pressure), which keeps isochoric plastic flow from locking linear tetrahedra; False uses the
    element volume ratio.
    """
    yield_stress: Any
    hardening: Any = None
    nodal_volume: bool = True

    def __post_init__(self):
        y = finite_scalar(self.yield_stress, "yield_stress")
        if not y > 0:
            raise ValueError("yield_stress must be a finite number > 0")
        object.__setattr__(self, "yield_stress", float(y))
        h = LinearHardening() if self.hardening is None else self.hardening
        if not isinstance(h, (LinearHardening, VoceHardening, TabularHardening)):
            raise TypeError("hardening must be LinearHardening, VoceHardening or TabularHardening")
        if isinstance(h, TabularHardening) and h.stresses[0] != y:
            raise ValueError(f"TabularHardening stresses[0] ({h.stresses[0]:.6g} Pa) must equal yield_stress "
                             f"({y:.6g} Pa)")
        object.__setattr__(self, "hardening", h)
        if not isinstance(self.nodal_volume, (bool, np.bool_)):
            raise TypeError("nodal_volume must be True or False")
        object.__setattr__(self, "nodal_volume", bool(self.nodal_volume))


class FlowStress:
    """sigma_f, its integral and the radial return of one J2Plasticity."""

    def __init__(self, law):
        self.y = law.yield_stress
        self.h = law.hardening
        if isinstance(self.h, TabularHardening):
            e, s = self.h.plastic_strains, self.h.stresses
            self.e, self.s = e, s
            self.slope = np.diff(s)/np.diff(e)
            # the integral of sigma_f from 0 to each point
            self.area = np.concatenate([[0.0], np.cumsum(0.5*(s[1:] + s[:-1])*np.diff(e))])

    def value(self, ep):
        h = self.h
        if isinstance(h, LinearHardening):
            return self.y + h.modulus*ep
        if isinstance(h, VoceHardening):
            return self.y + h.saturation*(-np.expm1(-h.rate*ep)) + h.modulus*ep
        return np.interp(ep, self.e, self.s)

    def slope_at(self, ep):
        h = self.h
        if isinstance(h, LinearHardening):
            return np.full_like(ep, h.modulus)
        if isinstance(h, VoceHardening):
            return h.saturation*h.rate*np.exp(-h.rate*ep) + h.modulus
        k = np.clip(np.searchsorted(self.e, ep, side="right") - 1, 0, len(self.e) - 1)
        return np.where(k < len(self.slope), self.slope[np.minimum(k, len(self.slope) - 1)], 0.0)

    def integral(self, ep):
        """int_0^ep sigma_f."""
        h = self.h
        if isinstance(h, LinearHardening):
            return self.y*ep + 0.5*h.modulus*ep*ep
        if isinstance(h, VoceHardening):
            r = h.rate
            sat = h.saturation*(ep + np.expm1(-r*ep)/r) if r > 0 else 0.0*ep
            return self.y*ep + sat + 0.5*h.modulus*ep*ep
        k = np.clip(np.searchsorted(self.e, ep, side="right") - 1, 0, len(self.e) - 1)
        base = self.area[k] + self.s[k]*(ep - self.e[k])
        inside = k < len(self.slope)
        extra = np.where(inside, 0.5*self.slope[np.minimum(k, len(self.slope) - 1)]*(ep - self.e[k])**2, 0.0)
        return base + extra

    def work(self, ep0, ep1):
        """int_ep0^ep1 sigma_f, exact for each rule."""
        return self.integral(ep1) - self.integral(ep0)

    def multiplier(self, q, ep, mu):
        """The plastic multiplier dgamma >= 0 of |s| - 2 mu dgamma - sqrt(2/3) sigma_f(ep + sqrt(2/3) dgamma) = 0
        for trial norms q > sqrt(2/3) sigma_f(ep) (1D arrays)."""
        h = self.h
        if isinstance(h, LinearHardening):
            return (q - _SQ23*(self.y + h.modulus*ep))/(2*mu + 2.0/3.0*h.modulus)
        if isinstance(h, VoceHardening):
            # g is convex and decreasing in dgamma, so Newton from 0 rises monotonically to the root
            g0 = np.zeros_like(q)
            for _ in range(_NEWTON_LIMIT):
                e1 = ep + _SQ23*g0
                g = q - 2*mu*g0 - _SQ23*self.value(e1)
                dg = g/(2*mu + 2.0/3.0*self.slope_at(e1))
                g0 = g0 + dg
                if np.all(np.abs(dg) <= _NEWTON_TOL*np.maximum(np.abs(g0), np.finfo(float).tiny)):
                    break
            return g0
        # table: g is piecewise linear and decreasing; find the segment of the root, then solve on it exactly
        e, s = self.e, self.s
        out = np.empty_like(q)
        for i in range(len(q)):
            gamma_at = (e[e > ep[i]] - ep[i])/_SQ23          # multipliers at the breakpoints ahead
            g_at = q[i] - 2*mu[i]*gamma_at - _SQ23*s[e > ep[i]]
            hit = np.flatnonzero(g_at <= 0)
            if hit.size:
                j = hit[0]
                lo = 0.0 if j == 0 else gamma_at[j - 1]
            else:
                lo = gamma_at[-1] if gamma_at.size else 0.0
            # on the segment starting at lo the flow stress is linear: sigma_f(e0) + H (sqrt(2/3)(dgamma - lo))
            e0 = ep[i] + _SQ23*lo
            slope = float(self.slope_at(np.array([e0]))[0])
            sig0 = float(self.value(np.array([e0]))[0])
            g_lo = q[i] - 2*mu[i]*lo - _SQ23*sig0
            out[i] = lo + g_lo/(2*mu[i] + 2.0/3.0*slope)
        return out


def _jacobian_excess(h):
    """det(I + h) - 1 without cancellation."""
    trace = np.trace(h, axis1=-2, axis2=-1)
    second = (trace**2 - np.einsum("...ij,...ji->...", h, h))/2
    return trace + second + np.linalg.det(h)


def point_update(h, deviation, ep, mu, flow):
    """The deviatoric return at the elements (T,): h = F - I (T, 3, 3), deviation = Cp^-1 - I (T, 3, 3),
    ep (T,), mu (T,). The excesses keep the digits of nearly unit stretches.

    Returns the deviatoric Kirchhoff stress (T, 3, 3), the new Cp^-1 - I, the new ep, J - 1, the deviatoric elastic
    energy per reference volume mu |dev eps_e|^2 and the plastic mask. J <= 0 is the caller's to refuse.
    """
    j_excess = _jacobian_excess(h)
    # Fh - I = c I + (1 + c) h with c = J^(-1/3) - 1
    c = np.expm1(-np.log1p(j_excess)/3.0)
    hh = c[:, None, None]*np.eye(3) + (1.0 + c)[:, None, None]*h
    hd = hh @ deviation
    hht = np.swapaxes(hh, 1, 2)
    # be - I = (I + hh)(I + d)(I + hh)^T - I
    excess = hh + hht + deviation + hd + np.swapaxes(hd, 1, 2) + hh @ hht + hd @ hht
    excess = 0.5*(excess + np.swapaxes(excess, 1, 2))
    mu_b, vec = np.linalg.eigh(excess)
    e = 0.5*np.log1p(mu_b)
    e_dev = e - e.mean(axis=1, keepdims=True)
    s = 2*mu[:, None]*e_dev
    q = np.sqrt(np.einsum("ta,ta->t", s, s))
    radius = _SQ23*flow.value(ep)
    plastic = q > radius
    ep_new = ep.copy()
    deviation_new = deviation
    if np.any(plastic):
        k = np.flatnonzero(plastic)
        dgamma = flow.multiplier(q[k], ep[k], mu[k])
        s[k] *= (1.0 - 2*mu[k]*dgamma/q[k])[:, None]
        ep_new[k] = ep[k] + _SQ23*dgamma
        e_el = s[k]/(2*mu[k][:, None])
        b_excess = np.einsum("ta,tia,tja->tij", np.expm1(2*e_el), vec[k], vec[k])
        fhi = np.linalg.inv(np.eye(3) + hh[k])
        # Cp^-1 - I = Fh^-1 (be - I) Fh^-T + (Fh^-1 Fh^-T - I), the last as -Ch^-1 (Ch - I)
        ch_inv = fhi @ np.swapaxes(fhi, 1, 2)
        hk = hh[k]
        new = fhi @ b_excess @ np.swapaxes(fhi, 1, 2) - ch_inv @ (hk + np.swapaxes(hk, 1, 2)
                                                                   + np.swapaxes(hk, 1, 2) @ hk)
        deviation_new = deviation.copy()
        deviation_new[k] = 0.5*(new + np.swapaxes(new, 1, 2))
    tau = np.einsum("ta,tia,tja->tij", s, vec, vec)
    energy = np.einsum("ta,ta->t", s, s)/(4*mu)
    return tau, deviation_new, ep_new, j_excess, energy, plastic
