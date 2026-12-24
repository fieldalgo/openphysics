# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The warning where an axisymmetric magnetic mesh makes up field energy beside material of a large permeability.

A long solenoid with an iron rod: L in closed form, H = I/height in the rod and the air, falling to zero through the winding. The criteria
were registered before the code (docs/packages/galerkin/magnetostatics.md#flux-beside-a-large-permeability).
"""
import warnings

import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin import _axisymmetric_flux as flux
from galerkin.eddy_current_axisymmetric import coil_impedance_matrix, solve_axisymmetric_eddy_current
from galerkin.magnetostatics import (AxisymmetricFluxWarning, FrohlichBH, incremental_inductance_matrix, inductance_matrix,
                                     solve_magnetostatics)
from galerkin.mesh import Mesh
from galerkin.transient_eddy_current import solve_transient_axisymmetric_eddy_current

A, B, C, HEIGHT = 5e-3, 6e-3, 8e-3, 4e-3                                # rod, winding from B to C, height (m)
RADII = np.array([0, A, B, C, 9.6e-3])


def solenoid(cells):
    """``cells`` per mm, crossed diagonals; the regions rod, air (the gap and outside) and winding."""
    r = np.unique(np.concatenate([np.linspace(a, b, max(1, round((b - a)*1e3*cells)) + 1) for a, b in zip(RADII, RADII[1:])]))
    z = np.linspace(0, HEIGHT, round(4*cells) + 1)
    nodes = np.stack(np.meshgrid(r, z, indexing="ij"), -1).reshape(-1, 2)
    n = np.arange(len(nodes)).reshape(len(r), len(z))
    a, b, c, d = n[:-1, :-1].ravel(), n[1:, :-1].ravel(), n[1:, 1:].ravel(), n[:-1, 1:].ravel()
    triangles = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    at = nodes[triangles].mean(axis=1)[:, 0]
    regions = np.where(at < A, 0, np.where((at > B) & (at < C), 2, 1))
    return Mesh(nodes, triangles, {}, {}, regions, ("rod", "air", "winding"))


def inductance(mu):
    r = np.linspace(B, C, 20001)
    winding = np.trapezoid(2*np.pi*r*((C - r)/(C - B))**2, r)
    return mu_0/HEIGHT*(np.pi*(mu*A**2 + B**2 - A**2) + winding)


def table(mu):
    return {"rod": mu, "air": 1.0, "winding": 1.0}


@pytest.mark.parametrize("mu, cells", [(1000, 1), (1000, 2), (1000, 4), (1e4, 2), (1e4, 4), (1e5, 4)])
def test_the_share_is_the_error_of_the_inductance(mu, cells):
    mesh = solenoid(cells)
    with pytest.warns(AxisymmetricFluxWarning, match="too coarse for the magnetic flux") as raised:
        L = inductance_matrix(mesh, relative_permeability=table(mu), conductors={"w": "winding"}, coordinate_system="axisymmetric")[0, 0]
    error, warned = 1 - L/inductance(mu), raised[0].message
    assert len(raised) == 1 and warned.region == "air" and warned.share > flux.LIMIT
    assert warned.share == pytest.approx(error, rel=0.05)
    assert raised[0].filename == __file__


def test_the_refinement_it_names_is_enough():
    with pytest.warns(AxisymmetricFluxWarning) as raised:
        solve_magnetostatics(solenoid(2), relative_permeability=table(1000), conductors={"w": ("winding", 1.0)}, coordinate_system="axisymmetric")
    n = raised[0].message.refinement
    assert n == pytest.approx(4.29, abs=0.05)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", AxisymmetricFluxWarning)
        L = inductance_matrix(solenoid(2*n), relative_permeability=table(1000), conductors={"w": "winding"}, coordinate_system="axisymmetric")
    assert abs(L[0, 0]/inductance(1000) - 1) < 0.025                                     # 0.28 before


@pytest.mark.parametrize("mu, cells", [(1, 1), (10, 1), (100, 4), (1000, 16)])
def test_a_field_the_mesh_holds_is_not_warned_of(mu, cells):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        L = inductance_matrix(solenoid(cells), relative_permeability=table(mu), conductors={"w": "winding"}, coordinate_system="axisymmetric")
    assert abs(L[0, 0]/inductance(mu) - 1) < 0.02


def test_every_axisymmetric_solve_says_it_once():
    mesh, sigma = solenoid(1), {"rod": 1e3, "air": 0.0, "winding": 0.0}
    curve = {"rod": FrohlichBH(initial_relative_permeability=1000, saturation_flux_density=2.0)}
    iron = dict(relative_permeability={"air": 1.0, "winding": 1.0}, magnetic_material=curve, conductors={"w": ("winding", 1.0)},
                coordinate_system="axisymmetric")
    ac = dict(electrical_conductivity=sigma, coils={"w": ("winding", 5)}, relative_permeability=table(1000))
    time = np.linspace(0, 1e-3, 21)
    for call in (lambda: solve_magnetostatics(mesh, **iron), lambda: incremental_inductance_matrix(mesh, **iron),
                 lambda: coil_impedance_matrix(mesh, frequency=[0, 50.0], **ac),
                 lambda: solve_axisymmetric_eddy_current(mesh, frequency=50.0, current={"w": 1.0}, **ac),
                 lambda: solve_transient_axisymmetric_eddy_current(mesh, time=time, current={"w": lambda t: np.sin(6283*t)}, **ac)):
        with pytest.warns(AxisymmetricFluxWarning) as raised:
            call()
        assert len(raised) == 1 and raised[0].message.share == pytest.approx(0.555, abs=0.02)


def test_a_saturated_core_counts_with_its_own_permeability():
    """At 200 kA the iron is saturated (mu_r near 1): nothing is lost, although the curve starts at 1000."""
    curve = {"rod": FrohlichBH(initial_relative_permeability=1000, saturation_flux_density=2.0)}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = solve_magnetostatics(solenoid(2), relative_permeability={"air": 1.0, "winding": 1.0}, magnetic_material=curve,
                                      conductors={"w": ("winding", 2e5)}, coordinate_system="axisymmetric")
    assert result.relative_permeability[:1] < 2


def test_planar_and_quadratic_solves_are_left_alone():
    mesh = solenoid(1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        L = inductance_matrix(mesh, relative_permeability=table(1000), conductors={"w": "winding"}, coordinate_system="axisymmetric",
                              element_order=2)
    assert abs(L[0, 0]/inductance(1000) - 1) < 0.01                                          # 0.58 with linear elements
