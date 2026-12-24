# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The linear axisymmetric magnetic element holds a tube of flux and a uniform field: L around an iron core does not depend on how large its
permeability is. Registered before the element (docs/packages/galerkin/magnetostatics.md#the-element-against-the-one-before)."""
import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin import magnetostatics as ms
from galerkin.magnetostatics import inductance_matrix, solve_magnetostatics
from galerkin.mesh import Mesh

A, B, C, HEIGHT = 5e-3, 6e-3, 8e-3, 4e-3                                # rod, winding from B to C, height (m)
RADII = np.array([0, A, B, C, 9.6e-3])


def solenoid(cells, moved=0.0):
    """``cells`` per mm; the regions rod, air and winding. ``moved``: nodes off the lines and the border by up to that part of a cell."""
    r = np.unique(np.concatenate([np.linspace(a, b, max(1, round((b - a)*1e3*cells)) + 1) for a, b in zip(RADII, RADII[1:])]))
    z = np.linspace(0, HEIGHT, 4*cells + 1)
    nodes = np.stack(np.meshgrid(r, z, indexing="ij"), -1).reshape(-1, 2)
    n = np.arange(len(nodes)).reshape(len(r), len(z))
    a, b, c, d = n[:-1, :-1].ravel(), n[1:, :-1].ravel(), n[1:, 1:].ravel(), n[:-1, 1:].ravel()
    triangles = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    at = nodes[triangles].mean(axis=1)[:, 0]
    regions = np.where(at < A, 0, np.where((at > B) & (at < C), 2, 1))
    free = (nodes[:, 1] > 0) & (nodes[:, 1] < HEIGHT) & ~np.isclose(nodes[:, :1], RADII, rtol=0, atol=1e-12).any(axis=1)
    nodes[free] += moved*1e-3/cells*np.random.default_rng(2).uniform(-1, 1, (free.sum(), 2))
    return Mesh(nodes, triangles, {"outer": np.flatnonzero(nodes[:, 0] == RADII[-1])}, {}, regions, ("rod", "air", "winding"))


def inductance(mu):
    winding = 2*np.pi/(C - B)**2*(C**2*(C**2 - B**2)/2 - 2*C*(C**3 - B**3)/3 + (C**4 - B**4)/4)
    return mu_0/HEIGHT*(np.pi*(mu*A**2 + B**2 - A**2) + winding)


def error(mesh, mu):
    L = inductance_matrix(mesh, relative_permeability={"rod": mu, "air": 1.0, "winding": 1.0}, conductors={"w": "winding"},
                          coordinate_system="axisymmetric")[0, 0]
    return L/inductance(mu) - 1


@pytest.mark.parametrize("moved", [0.0, 0.25])
def test_x1_x3_the_inductance_around_iron_whatever_its_permeability(moved):
    """Ten elements over the radius: within 1 % (A_phi linear in the triangle: 28 % too low at 1000, 97 % at 1e5), at second order."""
    coarse, fine, finest = (solenoid(cells, moved) for cells in (2, 4, 8))
    for mu in (1.0, 100.0, 1e3, 1e5, 1e6):
        errors = [abs(error(mesh, mu)) for mesh in (coarse, fine, finest)]
        assert errors[0] <= 1e-2 and errors[2] <= errors[0]/2**(2*1.8), (mu, errors)
    assert abs(error(coarse, 1e6) - error(coarse, 1e3)) < 1e-4


@pytest.mark.parametrize("cells", [1, 3])
def test_x2_a_tube_of_flux_and_a_uniform_field_are_exact_on_a_distorted_mesh(cells):
    mesh = solenoid(cells, 0.3)
    r = mesh.nodes[:, 0]
    off_axis = mesh.nodes[mesh.triangles, 0].min(axis=1) > 0
    G, volume = ms.element_operator(mesh.nodes, mesh.triangles, True)
    tube = np.divide(1.0, r, out=np.zeros_like(r), where=r > 0)                    # psi = 1: no field
    assert np.max(np.abs(np.einsum("tdi,ti->td", G, tube[mesh.triangles]))[off_axis]) <= 1e-9/RADII[-1]**2
    uniform = np.einsum("tdi,ti->td", G, r[mesh.triangles]/2)                       # psi = r^2/2: B_z = 1
    assert np.max(np.abs(uniform - [0, 1])) <= 1e-12
    assert volume.sum() == pytest.approx(np.pi*RADII[-1]**2*HEIGHT, rel=1e-13)
    solved = solve_magnetostatics(mesh, relative_permeability=1.0, coordinate_system="axisymmetric", current_density=0.0,
                                  prescribed_magnetic_vector_potential={"outer": RADII[-1]/2})
    assert np.max(np.abs(solved.magnetic_flux_density - [0, 1])) <= 1e-10          # the field passes from element to element


def test_the_energy_is_that_of_the_flux_density_it_gives():
    mesh = solenoid(2, 0.25)
    result = solve_magnetostatics(mesh, relative_permeability={"rod": 1e4, "air": 1.0, "winding": 1.0}, conductors={"w": ("winding", 3.0)},
                                  coordinate_system="axisymmetric")
    r = mesh.nodes[mesh.triangles]
    area = 0.5*np.abs(np.linalg.det(r[:, 1:] - r[:, :1]))
    density = 0.5*np.sum(result.magnetic_field*result.magnetic_flux_density, axis=1)
    assert np.sum(density*2*np.pi*area*r[:, :, 0].mean(axis=1)) == pytest.approx(result.magnetic_energy, rel=1e-13)
    assert result.magnetic_energy == pytest.approx(0.5*3.0*result.flux_linkage["w"], rel=1e-10)
