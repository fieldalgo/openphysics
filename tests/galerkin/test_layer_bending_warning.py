# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin._creep3d and _viscoelastic3d say when a thin layer that bends has too few cells through its thickness.

A cantilever ten times as long as thick, of cube-shaped cells, under a shear load at its end: linear tetrahedra give
0.219, 0.504, 0.787 and 0.903 of the deflection of beam theory with 1, 2, 4 and 8 cells through the thickness.
"""
import warnings

import numpy as np
import pytest

import viscoelastic3d_warpage_cases as wc
from galerkin import _viscoelastic3d as ve
from galerkin._creep3d import CreepLayerWarning, solve_creep_history_3d
from galerkin._viscoelastic3d import ViscoelasticLayerWarning
from galerkin.mesh3d import box_mesh

E, NU, T, L = 1e9, 0.3, 1e-3, 1e-2                                 # Pa, 1, thickness and length in m
MATERIAL = ve.ViscoelasticMaterial(E/(2*(1 + NU)), E/(3*(1 - 2*NU)), linear_expansion_coefficient=0.0,
                                   stress_free_temperature=300.0)


def bar(cells, engine, load=(0.0, 0.0, 1e3)):
    """Tip deflection over beam theory (Timoshenko, shear factor 5/6) of the clamped bar at the first instant."""
    mesh = box_mesh(L, T, T, 10*cells, min(cells, 2), cells)
    common = dict(time=[0.0, 1.0], temperature=np.full((2, mesh.num_nodes), 300.0), traction={"x1": load},
                  prescribed_displacement={(int(n), k): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0.0)
                                           for k in range(3)})
    if engine == "creep":
        result = solve_creep_history_3d(mesh, youngs_modulus=E, poisson_ratio=NU, linear_expansion_coefficient=0.0,
                                        stress_free_temperature=300.0, law=None, **common)
    else:
        result = ve.solve_viscoelastic_history_3d(mesh, material=MATERIAL, **common)
    tip = result.displacement[0][mesh.nodes[:, 0] == L, 2].mean()
    return tip/(1e3*T*T*L**3/(3*E*T**4/12)*(1 + 0.6*(1 + NU)*(T/L)**2))


@pytest.mark.parametrize("engine, category", [("creep", CreepLayerWarning),
                                              ("viscoelastic", ViscoelasticLayerWarning)])
def test_a_bent_bar_names_its_cells_and_the_expected_stiffness(engine, category):
    for cells, expected in ((1, 0.22), (2, 0.50)):
        with pytest.warns(category, match=f"10 times as long as thick, bends, and has about {cells} linear") as caught:
            deflection = bar(cells, engine)
        assert len(caught) == 1 and caught[0].filename == __file__
        assert f"about {expected:.2f} of beam theory" in str(caught[0].message)
        assert deflection == pytest.approx(expected, abs=0.02)


def test_eight_cells_are_silent():
    with warnings.catch_warnings():
        warnings.simplefilter("error", CreepLayerWarning)
        assert bar(8, "creep") > 0.88


@pytest.mark.parametrize("engine", ["creep", "viscoelastic"])
def test_a_thin_bar_that_is_only_stretched_is_silent(engine):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        bar(1, engine, load=(1e3, 0.0, 0.0))


def test_a_bonded_layer_is_judged_by_itself():
    """The bilayer of the warpage tests on L1: two cells through each layer."""
    with pytest.warns(ViscoelasticLayerWarning, match=r"the layer of material 0 is 10 times .* about 2 linear"):
        wc.elastic("L1", wc.MOLD_GLASSY)
