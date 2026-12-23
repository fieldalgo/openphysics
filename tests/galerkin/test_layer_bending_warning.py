# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._creep3d and _viscoelastic3d say when linear tetrahedra make a bent part too stiff.

A clamped bar ten times as long as thick, loaded across at its end, deflects 1/(1 + 2.4 h^1.7 + 1.15 l^2) of beam theory,
with h and l the cell size through the thickness and along the bar over the thickness (fitted to 32 meshes).
"""
import re
import warnings

import numpy as np
import pytest

import viscoelastic3d_warpage_cases as wc
from galerkin import _viscoelastic3d as ve
from galerkin._creep3d import CreepLayerWarning, solve_creep_history_3d
from galerkin._viscoelastic3d import ViscoelasticLayerWarning
from galerkin.mesh3d import Mesh3D, box_mesh

E, NU = 1e4, 0.3
MATERIAL = ve.ViscoelasticMaterial(E/(2*(1 + NU)), E/(3*(1 - 2*NU)), linear_expansion_coefficient=0.0,
                                   stress_free_temperature=300.0)


def bar(cells, engine="creep", length=10.0, load=(0.0, 0.0, 1.0), turned=0.0):
    """Tip deflection over beam theory (Timoshenko, shear factor 5/6) of a clamped bar of section 1 x 1, turned about y by
    ``turned`` degrees with its load; cells (along, across, through)."""
    straight = box_mesh(length, 1.0, 1.0, *cells)
    x = straight.nodes
    c, s = np.cos(np.radians(turned)), np.sin(np.radians(turned))
    turn = np.array([[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]])
    mesh = Mesh3D(x @ turn.T, straight.tets, tagged_faces=straight.tagged_faces)
    common = dict(time=[0.0, 1.0], temperature=np.full((2, mesh.num_nodes), 300.0),
                  traction={"x1": tuple(turn @ np.array(load))},
                  prescribed_displacement={(int(n), k): 0.0 for n in np.flatnonzero(x[:, 0] == 0.0) for k in range(3)})
    if engine == "creep":
        result = solve_creep_history_3d(mesh, youngs_modulus=E, poisson_ratio=NU, linear_expansion_coefficient=0.0,
                                        stress_free_temperature=300.0, law=None, **common)
    else:
        result = ve.solve_viscoelastic_history_3d(mesh, material=MATERIAL, **common)
    tip = (result.displacement[0][x[:, 0] == length] @ turn[:, 2]).mean()
    return tip/(length**3/(3*E/12)*(1 + 0.6*(1 + NU)/length**2))


def named(caught):
    """(times as long as thick, cells through, their length, deflection) of the one warning."""
    assert len(caught) == 1 and caught[0].filename == __file__
    return [float(v) for v in re.search(r"is ([\d.]+) times as long as thick, .* about ([\d.]+) linear .* about ([\d.]+) "
                                        r"thicknesses long.* about ([\d.]+) of beam", str(caught[0].message)).groups()]


@pytest.mark.parametrize("cells, engine, category", [
    ((10, 1, 1), "creep", CreepLayerWarning), ((20, 1, 2), "viscoelastic", ViscoelasticLayerWarning),
    ((10, 1, 8), "creep", CreepLayerWarning),                          # enough cells through, each as long as thick
    ((2, 1, 8), "creep", CreepLayerWarning)])
def test_a_bent_bar_names_its_cells_and_the_deflection_it_has(cells, engine, category):
    with pytest.warns(category) as caught:
        deflection = bar(cells, engine)
    slenderness, through, extent, expected = named(caught)
    assert (slenderness, through, extent) == (10.0, cells[2], 10/cells[0])
    assert deflection == pytest.approx(expected, abs=0.04)


@pytest.mark.parametrize("turned", [5.0, 45.0, 77.0])
def test_a_turned_bar_is_measured_like_a_straight_one(turned):
    with pytest.warns(CreepLayerWarning) as caught:
        bar((20, 1, 2), turned=turned)
    assert named(caught) == [10.0, 2.0, 0.5, 0.49]


def test_a_bar_four_times_as_long_as_thick_is_judged():
    with pytest.warns(CreepLayerWarning) as caught:
        deflection = bar((4, 1, 1), length=4.0)
    assert named(caught)[0] == 4.0 and deflection < 0.3


def test_the_recommended_cells_are_silent():
    with warnings.catch_warnings():
        warnings.simplefilter("error", CreepLayerWarning)
        assert bar((40, 1, 8)) > 0.86


@pytest.mark.parametrize("engine", ["creep", "viscoelastic"])
def test_a_thin_bar_that_is_only_stretched_is_silent(engine):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        bar((10, 1, 1), engine, load=(1.0, 0.0, 0.0))


def stack(film_cells, substrate_cells, film=0.1):
    """A film on a substrate of two thirds of its stiffness, 3 x 3 x 1, cooled and free to bend (a quarter plate)."""
    layers = substrate_cells + film_cells
    mesh = box_mesh(3.0, 3.0, 1.0, 12, 12, layers)
    heights = np.concatenate([np.linspace(0, 1 - film, substrate_cells + 1), np.linspace(1 - film, 1, film_cells + 1)[1:]])
    nodes = mesh.nodes.copy()
    nodes[:, 2] = heights[np.rint(nodes[:, 2]*layers).astype(int)]
    mesh = Mesh3D(nodes, mesh.tets)
    materials = [ve.ViscoelasticMaterial(g, 2*g, linear_expansion_coefficient=a, stress_free_temperature=400.0)
                 for g, a in ((E, 3e-6), (1.5*E, 2e-5))]
    held = {(int(i), k): 0.0 for k in (0, 1) for i in np.flatnonzero(nodes[:, k] == 0)} | {(0, 2): 0.0}
    ve.solve_viscoelastic_history_3d(
        mesh, time=[0.0, 1.0], temperature=np.full((2, len(nodes)), 300.0), material=materials,
        element_material=(nodes[mesh.tets, 2].mean(axis=1) > 1 - film).astype(int), prescribed_displacement=held)


def test_a_film_of_one_cell_on_a_resolved_substrate_is_silent_and_on_a_coarse_one_the_substrate_is_named():
    with warnings.catch_warnings():
        warnings.simplefilter("error", ViscoelasticLayerWarning)
        stack(1, 8)
    with pytest.warns(ViscoelasticLayerWarning, match="the stiffest of a bonded stack, is 3.33 times .* about 2 linear"):
        stack(1, 2)


def test_the_bilayer_of_the_warpage_tests_names_its_stiff_substrate():
    with pytest.warns(ViscoelasticLayerWarning, match=r"stiffest of a bonded stack, is 10 times .* about 2 linear"):
        wc.elastic("L1", wc.MOLD_GLASSY)


@pytest.mark.parametrize("cells", [2, 4])
def test_a_quarter_ring_bent_out_of_its_plane_is_reported_without_the_numbers_of_a_straight_bar(cells):
    straight = box_mesh(np.pi/2, 1.0, 1.0, 8*cells, cells, cells)
    angle, y, radius = straight.nodes[:, 0], straight.nodes[:, 1], 9.0 + straight.nodes[:, 2]
    mesh = Mesh3D(np.stack([radius*np.sin(angle), y, radius*np.cos(angle)], axis=1), straight.tets,
                  tagged_faces=straight.tagged_faces)
    held = {(int(n), k): 0.0 for n in np.flatnonzero(angle == 0.0) for k in range(3)}
    with pytest.warns(CreepLayerWarning, match="not one straight bar or plate") as caught:
        solve_creep_history_3d(mesh, time=[0.0, 1.0], temperature=np.full((2, mesh.num_nodes), 300.0), youngs_modulus=E,
                               poisson_ratio=NU, linear_expansion_coefficient=0.0, stress_free_temperature=300.0, law=None,
                               prescribed_displacement=held, traction={"x1": (0.0, 1.0, 0.0)})
    assert not re.search(r"about [\d.]+", str(caught[0].message))
