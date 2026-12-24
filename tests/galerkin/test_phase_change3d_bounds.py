# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The bound warning of galerkin.phase_change3d (W1-W7): a nodal temperature outside the range of the start,
prescribed and ambient temperatures, on a side where no heat is added or removed, is reported with the causes that
apply to the run (obtuse dihedral angles, convection with h dx/k > 1, the consistent mass).

The bar is 40 x 8 x 8 mm in 2 mm cells, water-like (k 0.55 W/(m K), c 4e6 J/(m^3 K), L 3e8 J/m^3, melting at
273.15 K), the hot wall 20 K above melting and the solid 1 mK below. W4 (the other default-tier 3D cases raise no
bound warning) is the filter on tests/galerkin/test_phase_change3d.py.
"""
import warnings

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.phase_change3d import PhaseChange3DBoundWarning, solve_phase_change_heat_3d

MELT = 273.15
WATER = {"thermal_conductivity": 0.55, "volumetric_heat_capacity": 4e6, "volumetric_latent_heat": 3e8,
         "solidus_temperature": MELT, "liquidus_temperature": MELT}
INERT = {"thermal_conductivity": 0.55, "volumetric_heat_capacity": 4e6}


def bar(amplitude=0.0):
    """box_mesh(0.04, 0.008, 0.008, 20, 4, 4); with amplitude > 0 every node not on an exterior face is moved by a
    uniform random vector with components up to amplitude times the 2 mm cell (seed 0)."""
    base = box_mesh(0.04, 0.008, 0.008, 20, 4, 4)
    if not amplitude:
        return base
    inner = np.setdiff1d(np.arange(base.num_nodes), np.unique(base.boundary_faces()))
    nodes = base.nodes.copy()
    rng = np.random.default_rng(0)
    nodes[inner] += rng.uniform(-amplitude * 0.002, amplitude * 0.002, size=(len(inner), 3))
    return Mesh3D(nodes, base.tets, base.boundary, regions=base.regions, region_names=base.region_names,
                  tagged_faces=base.tagged_faces)


def melting(mesh, steps=20, dt=5.0, **options):
    """One-phase melting from x0 (W1, W2, W5): Δt = 5 s."""
    start = np.full(mesh.num_nodes, MELT - 1e-3)
    wall = {int(i): MELT + 20.0 for i in mesh.boundary["x0"]}
    start[list(wall)] = MELT + 20.0
    return solve_phase_change_heat_3d(mesh, regions={"domain": WATER}, time=dt * np.arange(steps + 1),
                                      initial_temperature=start, prescribed_temperature=wall, **options)


def caught(run):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always", PhaseChange3DBoundWarning)
        result = run()
    return result, [w for w in seen if issubclass(w.category, PhaseChange3DBoundWarning)]


def test_w1_moved_nodes_warn_on_the_lower_side_and_name_obtuse_angles():
    result, seen = caught(lambda: melting(bar(0.3)))
    bounds = result.temperature_bounds
    assert len(seen) == 1, bounds
    text = str(seen[0].message)
    assert text.startswith("temperature outside the given bounds: lower side")
    assert "obtuse" in bounds["causes"] and "obtuse" in text
    assert bounds["lower_checked"] and bounds["upper_checked"]
    assert bounds["minimum"] < bounds["lower"]
    print(f"W1: minimum {bounds['minimum'] - bounds['lower']:.3g} K below the lower bound; causes {bounds['causes']}")


@pytest.mark.filterwarnings("error::galerkin.phase_change3d.PhaseChange3DBoundWarning")
def test_w2_the_box_mesh_stays_within_its_bounds():
    bounds = melting(bar()).temperature_bounds
    assert bounds["causes"] == ()
    assert bounds["lower"] == MELT - 1e-3 and bounds["upper"] == MELT + 20.0
    print(f"W2: minimum {bounds['minimum'] - bounds['lower']:.3g} K, maximum {bounds['maximum'] - bounds['upper']:.3g} "
          "K from the bounds")


@pytest.mark.filterwarnings("error::galerkin.phase_change3d.PhaseChange3DBoundWarning")
def test_w3_a_positive_source_switches_the_upper_side_off():
    mesh = box_mesh(0.01, 0.005, 0.005, 4, 2, 2)
    result = solve_phase_change_heat_3d(mesh, regions={"domain": WATER}, time=np.linspace(0.0, 200.0, 5),
                                        initial_temperature=np.full(mesh.num_nodes, MELT - 10.0),
                                        prescribed_temperature={}, heat_source_density=1e6)
    bounds = result.temperature_bounds
    assert not bounds["upper_checked"] and bounds["lower_checked"]
    assert bounds["maximum"] > bounds["upper"]                # heated above every given temperature
    assert np.all(np.diff(result.temperature.max(axis=1)) >= 0)


@pytest.mark.filterwarnings("error::galerkin.phase_change3d.PhaseChange3DBoundWarning")
def test_w5_a_negative_inward_flux_switches_the_lower_side_off():
    bounds = melting(bar(0.3), inward_heat_flux={"x1": -100.0}).temperature_bounds
    assert not bounds["lower_checked"] and bounds["upper_checked"]


def test_w6_strong_convection_warns_on_the_upper_side():
    mesh = bar()
    wall = {int(i): 293.15 for i in mesh.boundary["x0"]}
    result, seen = caught(lambda: solve_phase_change_heat_3d(
        mesh, regions={"domain": INERT}, time=np.arange(11.0), initial_temperature=np.full(mesh.num_nodes, 293.15),
        prescribed_temperature=wall, convection={"y1": (5000.0, 393.15)}))
    bounds = result.temperature_bounds
    assert len(seen) == 1, bounds
    text = str(seen[0].message)
    assert text.startswith("temperature outside the given bounds: upper side")
    assert "convection" in bounds["causes"] and "'y1'" in text
    assert bounds["maximum"] > bounds["upper"] == 393.15
    print(f"W6: maximum {bounds['maximum'] - bounds['upper']:.3g} K above the ambient; {text.split('causes in this run: ')[1]}")


def test_w7_the_consistent_mass_warns_on_the_lower_side():
    mesh = bar()
    wall = {int(i): 313.15 for i in mesh.boundary["x0"]}
    start = np.full(mesh.num_nodes, 293.15)
    start[list(wall)] = 313.15
    result, seen = caught(lambda: solve_phase_change_heat_3d(
        mesh, regions={"domain": INERT}, time=0.5 * np.arange(6), initial_temperature=start,
        prescribed_temperature=wall, lumped_mass=False))
    bounds = result.temperature_bounds
    assert len(seen) == 1, bounds
    assert str(seen[0].message).startswith("temperature outside the given bounds: lower side")
    assert bounds["causes"] == ("consistent mass",)
    print(f"W7: minimum {bounds['minimum'] - bounds['lower']:.3g} K below the start")
