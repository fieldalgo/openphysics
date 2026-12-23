# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Fully developed flow of a liquid metal in a transverse magnetic field: a channel and a rectangular duct.

Low magnetic Reynolds number, laminar, uniform field along y, uniform properties. With lengths in half the extent
H along the field, U = w mu/(G H^2) and b the scaled current stream function (the induced field),

    lap U + Ha db/dy = -1,    lap b + Ha dU/dy = 0,    Ha = B H sqrt(sigma/mu),

U = 0 on every wall and db/dn + b/c = 0 on a thin wall of conductance ratio c = S/(sigma H), S = sigma_wall t_wall:
b = 0 on an insulating wall, db/dn = 0 on a perfect conductor.

- ``hartmann_channel``: walls y = -H, H only, closed form (Hartmann's flow for insulating walls).
- ``mhd_duct``: a rectangle, as a series in x where the side walls (along the field) insulate (Shercliff's duct
  and Hunt's duct with conducting Hartmann walls), or in y where the Hartmann walls are perfect conductors.
  There is no such series for thin conducting walls on both pairs: refused.

Checked in tests/refsol/test_mhd_duct_exact.py against Table I of Smolentsev et al. (2015), against each other where
both series apply and against the Poiseuille flow of a square.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from ._checks import pair, refuse_text

__all__ = ["MhdFlow", "hartmann_channel", "mhd_duct"]


@dataclass(frozen=True)
class MhdFlow:
    """``axial_velocity`` (P,) m/s at the points and the flow rate: m^3/s, or m^2/s per metre of a channel's width.

    ``potential_difference`` in V, of a duct, is the potential at the middle of the wall x = Lx/2 minus that at the
    middle of x = -Lx/2: negative where the field and the flow (along z = x cross y) are positive.
    """

    axial_velocity: np.ndarray
    volumetric_flow_rate: float
    potential_difference: float | None = None


def _real(value, name, least=None, infinite=False):
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"{name} must be a real number")
    value = float(value)
    if math.isnan(value) or (math.isinf(value) and not infinite):
        raise ValueError(f"{name} must be finite")
    if least is not None and (value < least or (least == 0 and value == 0 and not infinite)):
        raise ValueError(f"{name} must be {'>= 0' if infinite else '> 0'}")
    return value


def _scales(dynamic_viscosity, electrical_conductivity, magnetic_flux_density, pressure_gradient, half):
    mu = _real(dynamic_viscosity, "dynamic_viscosity", 0)
    sigma = _real(electrical_conductivity, "electrical_conductivity", 0)
    ha = abs(_real(magnetic_flux_density, "magnetic_flux_density"))*half*math.sqrt(sigma/mu)
    return max(ha, 1e-6), sigma, _real(pressure_gradient, "pressure_gradient")*half**2/mu


def hartmann_channel(*, position, length, dynamic_viscosity, electrical_conductivity, magnetic_flux_density,
                     pressure_gradient, wall_sheet_conductance) -> MhdFlow:
    """Flow between y = -length/2 and length/2 at the ``position`` (P,) in y, both walls alike, no net current across
    the channel; ``wall_sheet_conductance`` in S, 0 insulating, math.inf perfectly conducting."""
    refuse_text(position=position, length=length, dynamic_viscosity=dynamic_viscosity,
                electrical_conductivity=electrical_conductivity, magnetic_flux_density=magnetic_flux_density,
                pressure_gradient=pressure_gradient, wall_sheet_conductance=wall_sheet_conductance)
    half = _real(length, "length", 0)/2
    ha, sigma, scale = _scales(dynamic_viscosity, electrical_conductivity, magnetic_flux_density, pressure_gradient,
                               half)
    c = _real(wall_sheet_conductance, "wall_sheet_conductance", 0, infinite=True)/(sigma*half)
    y = np.atleast_1d(np.asarray(position, dtype=float))/half
    if np.any(np.abs(y) > 1+1e-12):
        raise ValueError("position must lie between the walls")
    # U = K (1 - cosh(Ha y)/cosh(Ha)), with K from the current that returns through the walls
    core = (1+c)/(ha*(math.tanh(ha)+c*ha)) if math.isfinite(c) else 1/ha**2
    shape = np.exp(ha*(np.abs(y)-1))*(1+np.exp(-2*ha*np.abs(y)))/(1+math.exp(-2*ha))
    return MhdFlow(scale*core*(1-shape), 2*half*scale*core*(1-math.tanh(ha)/ha))


def _insulating_sides(x, y, ha, c, ratio, terms):
    k = np.arange(terms)
    a = (k+0.5)*np.pi/ratio
    sign = np.where(k % 2 == 0, 1.0, -1.0)
    s = 2*sign/((k+0.5)*np.pi)
    r = np.sqrt(ha*ha+4*a*a)
    slow, fast = 2*a*a/(ha+r), (ha+r)/2                 # U + b = s/a^2 + P e^{slow (y-1)} + R e^{-fast (y+1)}
    es, ef = np.exp(-2*slow), np.exp(-2*fast)
    if math.isinf(c):
        p_term, r_term = slow*(1+es), -fast*(1+ef)
    else:
        p_term, r_term = c*slow*(1+es)+(1-es), -c*fast*(1+ef)-(1-ef)
    right = -2*s/a**2
    det = (1+es)*r_term-(1+ef)*p_term
    p, q = right*r_term/det, -right*p_term/det
    flow = float(np.sum(((2*s/a**2+p*(1-es)/slow+q*(1-ef)/fast)*2*ratio*sign/((k+0.5)*np.pi))[::-1]))
    velocity = np.empty(len(x))
    for i, (xi, yi) in enumerate(zip(x, y)):
        mode = s/a**2+(p*(np.exp(slow*(yi-1))+np.exp(slow*(-yi-1)))+q*(np.exp(-fast*(yi+1))+np.exp(-fast*(1-yi))))/2
        velocity[i] = np.sum((mode*np.cos(a*xi))[::-1])
    width = 2*ratio*sign/((k+0.5)*np.pi)                 # int cos(a x) dx
    middle = s/a**2+p*np.exp(-slow)+q*np.exp(-fast)
    slope = p*slow*np.exp(-slow)-q*fast*np.exp(-fast)    # db/dy at y = 0
    return velocity, flow, float(np.sum((width*middle)[::-1])), float(np.sum((width*slope)[::-1]))


def _perfect_hartmann(x, y, ha, c, ratio, terms):
    k = np.arange(terms)
    a = (k+0.5)*np.pi
    s = 2*np.where(k % 2 == 0, 1.0, -1.0)/a
    g = np.sqrt(a*a+1j*ha*a)            # F = U + i b: F'' - g^2 F = -s, F = s/g^2 + D cosh(g x)/cosh(g A)
    rate = g*np.tanh(g*ratio)
    f0 = s/g**2
    real = -f0.real
    imag = (-real*rate.imag/rate.real if math.isinf(c) else
            -(f0.imag+c*real*rate.imag)/(1+c*rate.real))
    d = real+1j*imag
    flow = float(np.sum(((2*ratio*f0+2*d*np.tanh(g*ratio)/g).real*s)[::-1]))
    velocity = np.empty(len(x))
    for i, (xi, yi) in enumerate(zip(np.abs(x), y)):
        shape = np.exp(g*(xi-ratio))*(1+np.exp(-2*g*xi))/(1+np.exp(-2*g*ratio))
        velocity[i] = np.sum(((f0+d*shape).real*np.cos(a*yi))[::-1])
    middle = 2*ratio*f0+2*d*np.tanh(g*ratio)/g
    return velocity, flow, float(np.sum(middle.real[::-1])), float(np.sum((a*middle.imag)[::-1]))


def mhd_duct(points, *, length, dynamic_viscosity, electrical_conductivity, magnetic_flux_density,
             pressure_gradient, wall_sheet_conductance, terms=20000) -> MhdFlow:
    """Flow in |x| <= Lx/2, |y| <= Ly/2 (``length = (Lx, Ly)``, full sides) at the ``points`` (P, 2),
    the field along y.

    wall_sheet_conductance: (Hartmann walls y = const, side walls x = const) in S; 0 insulates, math.inf conducts
        perfectly. The side walls must insulate or the Hartmann walls conduct perfectly.
    terms: of the series.
    """
    refuse_text(points=points, length=length, dynamic_viscosity=dynamic_viscosity,
                electrical_conductivity=electrical_conductivity, magnetic_flux_density=magnetic_flux_density,
                pressure_gradient=pressure_gradient, wall_sheet_conductance=wall_sheet_conductance)
    width, height = (_real(v, "length", 0) for v in pair(length, "length"))
    half, ratio = height/2, width/height
    ha, sigma, scale = _scales(dynamic_viscosity, electrical_conductivity, magnetic_flux_density, pressure_gradient,
                               half)
    hartmann, side = (_real(v, "wall_sheet_conductance", 0, infinite=True)/(sigma*half)
                      for v in pair(wall_sheet_conductance, "wall_sheet_conductance"))
    if isinstance(terms, bool) or not isinstance(terms, (int, np.integer)) or terms < 1:
        raise ValueError("terms must be an integer >= 1")
    p = np.asarray(points, dtype=float).reshape(-1, 2)/half
    if np.any(np.abs(p[:, 0]) > ratio*(1+1e-12)) or np.any(np.abs(p[:, 1]) > 1+1e-12):
        raise ValueError("points must lie in the duct")
    if side == 0:
        velocity, flow, line, slope = _insulating_sides(p[:, 0], p[:, 1], ha, hartmann, ratio, terms)
    elif math.isinf(hartmann):
        velocity, flow, line, slope = _perfect_hartmann(p[:, 0], p[:, 1], ha, side, ratio, terms)
    else:
        raise ValueError("no series: the side walls must insulate or the Hartmann walls conduct perfectly")
    # E = J/sigma - u x B on the line y = 0, with J_x = G Ha (db/dy)/B from the axial force and (u x B)_x = -w B
    field = float(magnetic_flux_density)
    volts = -(field*scale*line+(float(pressure_gradient)*ha*slope/(field*sigma) if field else 0.0))*half
    return MhdFlow(scale*velocity, scale*half**2*flow, volts)
