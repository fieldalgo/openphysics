# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and closed forms of the registered transient eddy-current criteria (shared by the test files).

S: planar slab |x| < d with a flux step A(+-d) = -+B0 d; H: the same deep slab stepped on one face (erfc);
C: axisymmetric cylinder r < a with A_phi(a) = B0 a/2; F: two copper bars in a flux-wall box, I1 = -I2 = cos(w t);
G: a 20-turn coil over a copper plate (axisymmetric), I = cos(w t); R: the coil of G in air driven by a 1 V step
through 0.1 Ohm. Copper sigma = 5.8e7 S/m, mu_r = 1.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.special import erfc, j0, j1, jn_zeros

from galerkin.eddy_current import solve_eddy_current
from galerkin.eddy_current_axisymmetric import coil_impedance_matrix, solve_axisymmetric_eddy_current
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.transient_eddy_current import (solve_transient_axisymmetric_eddy_current,
                                             solve_transient_eddy_current)

SIGMA, B0, D_SLAB = 5.8e7, 1.0, 0.01
DIFFUSIVITY = 1.0/(mu_0*SIGMA)
TERMS = np.arange(1, 4001)


def shifted(mesh, dx=0.0, dy=0.0, regions=None, names=None):
    return Mesh(mesh.nodes + np.array([dx, dy]), mesh.triangles, mesh.boundary, mesh.boundary_edges,
                regions=regions, region_names=names)


# -- S and H: planar slab --------------------------------------------------------------------------------------------

def tau(d=D_SLAB):
    return d*d/DIFFUSIVITY


def slab(nx, steps, *, T=None, scheme="bdf2", d=D_SLAB, left=None, right=None, free_field=False):
    """S (net current 0) or, with free_field, H: the longitudinal field held at 0 (no net-current constraint), so
    that a one-sided step diffuses as in a half-space."""
    mesh = shifted(rectangle_mesh(2*d, D_SLAB/8, nx, 2), dx=-d)
    T = 0.2*tau(d) if T is None else T
    walls = {"left": B0*d if left is None else left, "right": -B0*d if right is None else right}
    result = solve_transient_eddy_current(mesh, time=np.linspace(0.0, T, steps + 1), electrical_conductivity=SIGMA,
                                          conductors={"slab": np.arange(len(mesh.triangles))},
                                          **({"electric_field": {"slab": 0.0}} if free_field
                                             else {"current": {"slab": 0.0}}),
                                          prescribed_magnetic_vector_potential=walls, time_integration=scheme)
    return mesh, result


def slab_exact(x, t, d=D_SLAB):
    lam = TERMS*np.pi/d
    b = 2*B0*d*(-1.0)**(TERMS + 1)/(TERMS*np.pi)
    return -B0*x + np.sum(b*np.sin(np.outer(x, lam))*np.exp(-lam**2*DIFFUSIVITY*t), axis=1)


def slab_loss_exact(t, height=D_SLAB/8, d=D_SLAB):
    lam = TERMS*np.pi/d
    b = 2*B0*d*(-1.0)**(TERMS + 1)/(TERMS*np.pi)
    return SIGMA*height*d*np.sum((b*lam**2*DIFFUSIVITY)**2*np.exp(-2*lam**2*DIFFUSIVITY*t))


def halfspace_exact(x, t, d, a0):
    return a0*erfc((x + d)/(2*np.sqrt(DIFFUSIVITY*t)))


# -- C: axisymmetric cylinder ------------------------------------------------------------------------------------------

ZEROS = jn_zeros(1, 2000)


def cylinder(n_r, steps, *, a=D_SLAB, T=None):
    base = rectangle_mesh(a, a/8, n_r, 2)
    mesh = shifted(base, regions=np.zeros(len(base.triangles), dtype=int), names=["copper"])
    T = 0.2*tau(a) if T is None else T
    result = solve_transient_axisymmetric_eddy_current(
        mesh, time=np.linspace(0.0, T, steps + 1), electrical_conductivity={"copper": SIGMA}, coils={},
        prescribed_magnetic_vector_potential={"right": B0*a/2})
    return mesh, result


def cylinder_exact(r, t, a=D_SLAB):
    c = B0*a/(ZEROS*j0(ZEROS))
    return B0*r/2 + np.sum(c*j1(np.outer(r, ZEROS)/a)*np.exp(-ZEROS**2*DIFFUSIVITY*t/a**2), axis=1)


# -- F: planar bars ----------------------------------------------------------------------------------------------------

F_FREQUENCY = 2000.0
WALLS = {tag: 0.0 for tag in ("left", "right", "bottom", "top")}


def bars_mesh(n=80):
    mesh = shifted(rectangle_mesh(0.04, 0.04, n, n), dx=-0.02, dy=-0.02)
    c = mesh.nodes[mesh.triangles].mean(axis=1)
    inside = (np.abs(c[:, 1]) < 0.002)
    first = np.flatnonzero(inside & (c[:, 0] > -0.005) & (c[:, 0] < -0.001))
    second = np.flatnonzero(inside & (c[:, 0] > 0.001) & (c[:, 0] < 0.005))
    return mesh, {"a": first, "b": second}


def bars(steps_per_period=200, periods=10, n=80, scheme="bdf2", drive=None):
    mesh, conductors = bars_mesh(n)
    w = 2*np.pi*F_FREQUENCY
    t = np.linspace(0.0, periods/F_FREQUENCY, periods*steps_per_period + 1)
    if drive is None:
        drive = dict(current={"a": lambda s: np.cos(w*s), "b": lambda s: -np.cos(w*s)})
    result = solve_transient_eddy_current(mesh, time=t, electrical_conductivity=SIGMA, conductors=conductors,
                                          prescribed_magnetic_vector_potential=WALLS, time_integration=scheme,
                                          **drive)
    return mesh, conductors, result


def bars_phasor(mesh, conductors, frequency=F_FREQUENCY):
    return solve_eddy_current(mesh, frequency=frequency, electrical_conductivity=SIGMA, conductors=conductors,
                              current={"a": 1.0, "b": -1.0}, prescribed_magnetic_vector_potential=WALLS)


def last_period(values, t, frequency, steps_per_period):
    """First Fourier coefficient X (exp(-i w t): x = Re(X e^{-i w t})) and the mean over the last full period."""
    v = np.asarray(values)[-steps_per_period:]
    s = np.asarray(t)[-steps_per_period:]
    phase = np.exp(1j*2*np.pi*frequency*s)
    shape = (-1,) + (1,)*(v.ndim - 1)
    return 2*np.mean(v*phase.reshape(shape), axis=0), np.mean(v, axis=0)


# -- G and R: axisymmetric coil ----------------------------------------------------------------------------------------

G_FREQUENCY = 1000.0
TURNS = 20.0


def coil_mesh(plate=True, n=60):
    base = rectangle_mesh(0.06, 0.06, n, n)
    nodes = base.nodes + np.array([0.0, -0.03])
    c = nodes[base.triangles].mean(axis=1)
    regions = np.zeros(len(base.triangles), dtype=int)
    regions[(c[:, 0] > 0.010) & (c[:, 0] < 0.014) & (c[:, 1] > 0.002) & (c[:, 1] < 0.006)] = 1
    if plate:
        regions[(c[:, 0] < 0.030) & (c[:, 1] > -0.003) & (c[:, 1] < 0.0)] = 2
    mesh = Mesh(nodes, base.triangles, base.boundary, base.boundary_edges, regions=regions,
                region_names=["air", "coil", "plate"])
    sigma = {"air": 0.0, "coil": 0.0, "plate": SIGMA if plate else 0.0}
    return mesh, sigma, {"coil": (np.flatnonzero(regions == 1), TURNS)}


AXIS_WALLS = {tag: 0.0 for tag in ("right", "bottom", "top")}


def coil(steps_per_period=200, periods=10, scheme="bdf2"):
    mesh, sigma, coils = coil_mesh(True)
    w = 2*np.pi*G_FREQUENCY
    t = np.linspace(0.0, periods/G_FREQUENCY, periods*steps_per_period + 1)
    result = solve_transient_axisymmetric_eddy_current(
        mesh, time=t, electrical_conductivity=sigma, coils=coils, current={"coil": lambda s: np.cos(w*s)},
        prescribed_magnetic_vector_potential=AXIS_WALLS, time_integration=scheme)
    return mesh, sigma, coils, result


def coil_phasor(mesh, sigma, coils, frequency=G_FREQUENCY):
    field = solve_axisymmetric_eddy_current(mesh, frequency=frequency, electrical_conductivity=sigma, coils=coils,
                                            current={"coil": 1.0}, prescribed_magnetic_vector_potential=AXIS_WALLS)
    z = coil_impedance_matrix(mesh, frequency=frequency, electrical_conductivity=sigma, coils=coils,
                              prescribed_magnetic_vector_potential=AXIS_WALLS)
    return field, z


def rl(steps_per_tau=200, taus=5.0, resistance=0.1, volts=1.0):
    mesh, sigma, coils = coil_mesh(False)
    z = coil_impedance_matrix(mesh, frequency=0.0, electrical_conductivity=sigma, coils=coils,
                              prescribed_magnetic_vector_potential=AXIS_WALLS)
    inductance = float(np.asarray(z.inductance)[0, 0, 0])
    time_constant = inductance/resistance
    t = np.linspace(0.0, taus*time_constant, int(round(taus*steps_per_tau)) + 1)
    result = solve_transient_axisymmetric_eddy_current(
        mesh, time=t, electrical_conductivity=sigma, coils=coils, electric_potential={"coil": volts},
        resistance={"coil": resistance}, prescribed_magnetic_vector_potential=AXIS_WALLS)
    exact = volts/resistance*(1 - np.exp(-t/time_constant))
    return result, exact, time_constant
