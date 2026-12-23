# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and measured errors of the participating-media radiation gates (used by the tests, holds no gate)."""
from functools import lru_cache
import warnings

import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA

from galerkin.mesh import Mesh
from galerkin.participating_radiation import (AngularQuadrature, ParticipatingRadiationWarning,
                                              solve_conduction_radiation, solve_radiative_transfer)
from refsol import participating_radiation as exact

HOT, COLD = 1000.0, 1.0
SIDES = ("left", "right", "bottom", "top")


def rectangle(nx, ny, width=1.0, height=1.0, move=None):
    """Triangles of a grid whose diagonals alternate; with even counts the square mesh has its symmetry."""
    x, y = np.linspace(0, width, nx+1), np.linspace(0, height, ny+1)
    p = np.array([(a, b) for b in y for a in x])
    t, w = [], nx+1
    for r in range(ny):
        for c in range(nx):
            i = r*w+c
            t += ([(i, i+1, i+w+1), (i, i+w+1, i+w)] if (r+c) % 2 == 0
                  else [(i, i+1, i+w), (i+1, i+w+1, i+w)])
    kx, ky = np.arange(nx), np.arange(ny)
    edges = {"bottom": np.column_stack([kx, kx+1]), "top": np.column_stack([kx, kx+1])+ny*w,
             "left": np.column_stack([ky, ky+1])*w, "right": np.column_stack([ky, ky+1])*w+nx}
    if move is not None:
        p = move(p)
    return Mesh(p, np.array(t), {k: np.unique(v) for k, v in edges.items()}, boundary_edges=edges)


def strip(cells):
    """A slab 0 < x < 1 m: one row of square cells between two symmetry lines."""
    return rectangle(cells, 1, 1.0, 1.0/cells)


def options(quadrature):
    return ({"method": "p1"} if quadrature is None else
            {"method": "discrete-ordinates", "quadrature": AngularQuadrature(polar=quadrature[0],
                                                                             azimuthal=quadrature[1])})


def quiet(solve, *args, **kwargs):
    """The result without this module's own warnings, which have their own tests."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ParticipatingRadiationWarning)
        return solve(*args, **kwargs)


def _imbalance(result, lengths):
    medium = result.radiative_heat_source_density*lengths
    wall = result.wall_radiative_heat_rate_per_depth
    return abs(medium.sum()-wall.sum())/(abs(medium).sum()+abs(wall).sum())


def areas(mesh):
    a, b, c = (mesh.nodes[mesh.triangles[:, i]] for i in range(3))
    return ((b-a)[:, 0]*(c-a)[:, 1]-(b-a)[:, 1]*(c-a)[:, 0])/2


def imbalance(mesh, result):
    """|medium loss - wall gains| over the sum of magnitudes."""
    return _imbalance(result, areas(mesh))


@lru_cache(maxsize=None)
def isothermal_slab(cells, tau, quadrature, emissivity=(1.0, 1.0)):
    """(net flux into the left wall over sigma T^4, energy imbalance) of a hot slab between cold walls."""
    mesh = strip(cells)
    r = quiet(solve_radiative_transfer, mesh, absorption_coefficient=tau, temperature=HOT,
              wall_radiation={"left": (emissivity[0], COLD), "right": (emissivity[1], COLD)},
              symmetry=("top", "bottom"), **options(quadrature))
    return r.wall_rate("left")*cells/(SIGMA*HOT**4), imbalance(mesh, r)


@lru_cache(maxsize=None)
def equilibrium_slab(cells, tau, quadrature, emissivity=(1.0, 1.0), albedo=0.0):
    """(flux, x, emissive power along the slab, iterations, imbalance over the exchanged heat), over E1 - E2."""
    mesh = strip(cells)
    low = 300.0
    r = quiet(solve_radiative_transfer, mesh, absorption_coefficient=tau*(1-albedo),
              scattering_coefficient=tau*albedo, radiative_heat_source_density=0.0,
              wall_radiation={"left": (emissivity[0], HOT), "right": (emissivity[1], low)}, symmetry=("top", "bottom"),
              **options(quadrature))
    span = SIGMA*(HOT**4-low**4)
    rates = r.wall_rate("left"), r.wall_rate("right")
    x = mesh.nodes[:cells+1, 0]
    power = (r.emissive_power.reshape(2, -1).mean(axis=0)-SIGMA*low**4)/span
    return -rates[0]*cells/span, x, power, r.gmres_iterations, abs(sum(rates))/sum(map(abs, rates))


@lru_cache(maxsize=None)
def isothermal_square(cells, side, quadrature):
    """(mean flux of each wall, flux at the ends of the bottom wall's edges, imbalance, result) over sigma T^4."""
    mesh = rectangle(cells, cells)
    r = quiet(solve_radiative_transfer, mesh, absorption_coefficient=side, temperature=HOT,
              wall_radiation={k: (1.0, COLD) for k in SIDES}, **options(quadrature))
    scale = SIGMA*HOT**4
    rows = [i for i, tag in enumerate(r.wall_tags) if tag == "bottom"]
    x = mesh.nodes[r.wall_edges[rows], 0]
    return (np.array([r.wall_rate(k) for k in SIDES])/scale, x, r.wall_radiative_heat_flux[rows]/scale,
            imbalance(mesh, r), float(areas(mesh)@r.radiative_heat_source_density)/scale)


@lru_cache(maxsize=None)
def equilibrium_square(cells, quadrature, tau=1.0, temperatures=(300.0, 300.0, HOT, 300.0)):
    """(E at the centre over the mean of the walls' E, hot-wall flux over E1 - E2, imbalance, iterations)."""
    mesh = rectangle(cells, cells)
    r = quiet(solve_radiative_transfer, mesh, absorption_coefficient=tau, radiative_heat_source_density=0.0,
              wall_radiation={k: (1.0, T) for k, T in zip(SIDES, temperatures)}, **options(quadrature))
    centre = int(np.argmin(np.hypot(*(mesh.nodes-0.5).T)))
    walls = SIGMA*np.array(temperatures)**4
    rates = np.array([r.wall_rate(k) for k in SIDES])
    return (r.emissive_power[centre]/walls.mean(), -rates[2]/(walls[2]-walls[0]),
            abs(rates.sum())/abs(rates).sum(), r.gmres_iterations)


@lru_cache(maxsize=None)
def coupled_slab(cells, tau, quadrature, conductivity, emissivity=1.0, albedo=0.0, temperatures=(1000.0, 500.0)):
    """(total flux in W/m^2, mid temperature, Newton residuals, reaction and radiation imbalances, iterations)."""
    mesh = strip(cells)
    r = quiet(solve_conduction_radiation, mesh, thermal_conductivity=conductivity,
              absorption_coefficient=tau*(1-albedo), scattering_coefficient=tau*albedo,
              prescribed_temperature={"left": temperatures[0], "right": temperatures[1]},
              wall_radiation={"left": emissivity, "right": emissivity}, symmetry=("top", "bottom"),
              **options(quadrature))
    reaction = r.reaction_heat_rate_per_depth
    hot = reaction[mesh.nodes[:, 0] == 0].sum()*cells
    middle = r.temperature[mesh.nodes[:, 0] == 0.5].mean()
    return (hot, middle, r.newton_residuals, abs(reaction.sum())/abs(reaction).sum(), imbalance(mesh, r),
            r.gmres_iterations)


def coupled_reference(tau, conductivity, emissivity=1.0, albedo=0.0, temperatures=(1000.0, 500.0)):
    out = []
    for intervals in (100, 200):
        s = exact.conduction_radiation_slab(
            length=1.0, absorption_coefficient=tau*(1-albedo), scattering_coefficient=tau*albedo,
            thermal_conductivity=conductivity, temperature=temperatures, emissivity=(emissivity, emissivity),
            intervals=intervals)
        out.append((s.heat_flux, float(np.interp(tau/2, s.depth, s.temperature))))
    coarse, fine = map(np.array, out)
    return fine+(fine-coarse)/3, float(np.max(abs(fine-coarse)/fine))
