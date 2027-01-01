# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Grey radiation in an absorbing, emitting and isotropically scattering slab or square, refractive index 1.

Every function is keyword-only. The slab solutions rest on the exponential integrals E_n; its integral equation
is discretized by product integration: the source is piecewise linear on nodes graded toward the walls and its
products with E_1 and E_2 are integrated exactly, so the error falls as the square of the node spacing. Against
the ten-figure table of Rutily, Chevallier and Pelkowski (2006, arXiv astro-ph/0601340) for black walls it is
2.5e-9 to 6.7e-7 at optical thickness 0.1 to 10 with 400 intervals.

isothermal_slab_flux       flux an isothermal slab sends to a cold black wall, over sigma T^4.
isothermal_square_flux     the same at a point of a wall of an infinitely long square duct.
EquilibriumSlab            radiative equilibrium between two walls: flux and emissive power.
ConductionRadiationSlab    conduction and radiation between two walls at given temperatures.
"""
from dataclasses import dataclass

import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.special import expn

from ._checks import refuse_text

__all__ = ["ConductionRadiationSlab", "EquilibriumSlab", "conduction_radiation_slab", "equilibrium_slab",
           "isothermal_slab_flux", "isothermal_square_flux"]


def _positive(**values):
    for name, value in values.items():
        refuse_text(**{name: value})
        if not (np.isfinite(value) and value > 0):
            raise ValueError(f"{name} must be finite and > 0")


def _pair(**values):
    for name, value in values.items():
        refuse_text(**{name: value})
        if len(value) != 2:
            raise ValueError(f"{name} must be a pair, one value per wall")
        _positive(**{name: value[0]})
        _positive(**{name: value[1]})
    if "emissivity" in values and max(values["emissivity"]) > 1:
        raise ValueError("emissivity must lie in (0, 1]")


def isothermal_slab_flux(*, optical_thickness):
    """1 - 2 E_3(tau)."""
    _positive(optical_thickness=optical_thickness)
    return float(1-2*expn(3, optical_thickness))


def isothermal_square_flux(*, optical_side, position):
    """Flux over sigma T^4 at the fraction ``position`` (0 to 1) along a cold black wall of a square duct.

    integral over the in-plane angle of cos(phi) (1/2 - (2/pi) Ki_3(chord)), Ki_3 the Bickley function.
    """
    refuse_text(position=position)
    _positive(optical_side=optical_side)
    x = float(position)
    if not 0 <= x <= 1:
        raise ValueError("position must lie in [0, 1]")
    g, wg = np.polynomial.legendre.leggauss(80)
    th, wt = np.polynomial.legendre.leggauss(160)
    sin = np.sin((th+1)*np.pi/4)
    breaks = [-np.pi/2, np.arctan(-x), np.arctan(1-x), np.pi/2]
    total = 0.0
    for a, b in zip(breaks[:-1], breaks[1:]):
        phi = (a+b)/2+(b-a)/2*g
        s, c = np.sin(phi), np.cos(phi)
        with np.errstate(divide="ignore", invalid="ignore"):
            side = np.where(s > 0, (1-x)/s, np.where(s < 0, x/-s, np.inf))
        chord = optical_side*np.minimum(1/c, side)
        bickley = (np.exp(-chord[:, None]/sin)*sin**2)@wt*np.pi/4
        total += float(np.sum(wg*(b-a)/2*c*(0.5-2/np.pi*bickley)))
    return total


def _nodes(tau, intervals):
    u = np.linspace(0, 1, intervals+1)
    return tau*np.where(u < 0.5, 0.5*(2*u)**2.5, 1-0.5*(2-2*u)**2.5)


def _moments(order, t, at):
    """Weights of the nodal values of a piecewise linear f in the integral of f E_order(|t - at|), per side."""
    def zeroth(u):
        return -expn(order+1, u)

    def first(u):
        return -u*expn(order+1, u)-expn(order+2, u)
    lo, hi = t[:-1], t[1:]
    right = lo >= at
    a, b = np.where(right, lo-at, at-hi), np.where(right, hi-at, at-lo)
    whole = zeroth(b)-zeroth(a)
    far = (first(b)-first(a)-a*whole)/(hi-lo)
    near = whole-far
    out = np.zeros((2, len(t)))
    for side, mask in enumerate((~right, right)):
        np.add.at(out[side], np.flatnonzero(mask), np.where(right, near, far)[mask])
        np.add.at(out[side], np.flatnonzero(mask)+1, np.where(right, far, near)[mask])
    return out


def _kernels(t):
    """Matrices of the integrals of S E_1, and of S E_2 below minus above, at every node."""
    one, two = np.zeros((len(t), len(t))), np.zeros((len(t), len(t)))
    for i, at in enumerate(t):
        one[i] = _moments(1, t, at).sum(axis=0)
        below, above = _moments(2, t, at)
        two[i] = below-above
    return one, two


@dataclass(frozen=True)
class EquilibriumSlab:
    """``flux`` over E_1 - E_2 and ``emissive_power`` (E - E_2)/(E_1 - E_2) at the optical depths ``depth``."""

    depth: np.ndarray
    emissive_power: np.ndarray
    flux: float


def equilibrium_slab(*, optical_thickness, emissivity=(1.0, 1.0), intervals=300):
    """Radiative equilibrium between diffuse grey walls; absorption and scattering act alike."""
    _positive(optical_thickness=optical_thickness)
    _pair(emissivity=emissivity)
    t = _nodes(optical_thickness, intervals)
    one, two = _kernels(t)
    black = np.linalg.solve(np.eye(len(t))-one/2, expn(2, t)/2)
    flux = 1+2*float(two[0]@black)
    resistance = (1-emissivity[0])/emissivity[0], (1-emissivity[1])/emissivity[1]
    grey = flux/(1+flux*sum(resistance))
    # the radiosities of grey walls replace the black walls' emissive powers
    return EquilibriumSlab(t, grey*resistance[1]+black*(1-grey*sum(resistance)), grey)


@dataclass(frozen=True)
class ConductionRadiationSlab:
    """``temperature`` in K at the optical depths ``depth``, and the total ``heat_flux`` in W/m^2."""

    depth: np.ndarray
    temperature: np.ndarray
    heat_flux: float


def conduction_radiation_slab(*, length, absorption_coefficient, scattering_coefficient, thermal_conductivity,
                              temperature, emissivity=(1.0, 1.0), intervals=300):
    """Conduction and radiation in a slab whose walls are held at ``temperature`` = (T_1, T_2) K.

    k (T_1 - T) + (integral of the radiative flux from the wall) = q x at every node, solved by Newton's method
    with the source, the radiosities and the radiative flux eliminated (they are linear in sigma T^4).
    RuntimeError when it does not converge: seen when the conduction-radiation parameter
    k beta/(4 sigma T_1^3) is about 1e-5 or less, where the temperature jumps at the walls.
    """
    refuse_text(scattering_coefficient=scattering_coefficient)
    _positive(length=length, absorption_coefficient=absorption_coefficient, thermal_conductivity=thermal_conductivity)
    _pair(temperature=temperature, emissivity=emissivity)
    if not (np.isfinite(scattering_coefficient) and scattering_coefficient >= 0):
        raise ValueError("scattering_coefficient must be finite and >= 0")
    extinction = absorption_coefficient+scattering_coefficient
    t = _nodes(extinction*length, intervals)
    n, w = len(t), scattering_coefficient/extinction
    one, two = _kernels(t)
    (e1, e2), eye = emissivity, np.eye(n)
    # unknowns (S, J_1, J_2) of S = (1-w) E + w G/4, J = e E_w + (1-e) G_w; right-hand side linear in E
    system, right = np.eye(n+2), np.zeros((n+2, n))
    system[:n, :n] -= w/2*one
    system[:n, n], system[:n, n+1] = -w/2*expn(2, t), -w/2*expn(2, t[-1]-t)
    system[n, :n], system[n, n+1] = (1-e1)*2*two[0], -(1-e1)*2*expn(3, t[-1])
    system[n+1, :n], system[n+1, n] = -(1-e2)*2*two[-1], -(1-e2)*2*expn(3, t[-1])
    right[:n] = (1-w)*eye
    right[n, 0], right[n+1, -1] = e1, e2
    solved = np.linalg.solve(system, right)
    flux = 2*(np.outer(expn(3, t), solved[n])-np.outer(expn(3, t[-1]-t), solved[n+1])+two@solved[:n])
    x, h = t/extinction, np.diff(t)/extinction
    integral = np.vstack([np.zeros(n), np.cumsum((flux[1:]+flux[:-1])/2*h[:, None], axis=0)])
    k = thermal_conductivity
    T = temperature[0]+(temperature[1]-temperature[0])*x/x[-1]
    q = k*(temperature[0]-temperature[1])/x[-1]
    previous = np.inf
    for _ in range(60):
        residual = (k*(T[0]-T)+integral@(SIGMA*T**4)-q*x)[1:]
        jacobian = np.zeros((n-1, n-1))
        full = -k*eye+integral*(4*SIGMA*T**3)
        jacobian[:, :-1], jacobian[:, -1] = full[1:, 1:-1], -x[1:]
        step = np.linalg.solve(jacobian, -residual)
        size = 1.0
        while np.any(T[1:-1]+size*step[:-1] <= 0):
            size /= 2
        T[1:-1] += size*step[:-1]
        q += size*step[-1]
        largest = np.max(np.abs(step[:-1]))
        # converged, or at the residual's rounding floor: quadratic convergence ends at steps of 2e-12 to 6e-12 of
        # the largest temperature that no longer shrink (the strict bound alone failed at k = 3e-3 to 1e-2 on Linux
        # and at the test's k = 1e-2 on macOS)
        if largest < 1e-12*np.max(T) or (largest < 1e-10*np.max(T) and largest >= previous/2):
            return ConductionRadiationSlab(t, T, float(q))
        previous = largest
    raise RuntimeError("the conduction-radiation slab did not converge")
