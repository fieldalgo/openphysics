# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Quadratic (P2) steady 3D heat across solids whose conductivities differ by up to 1e8.

The two-solid cube of test_thermal3d_high_contrast.py (k = 1 and r on the halves of a 1 m cube,
300 K on x0 and 340 K on x1) on the 10-node space of ``galerkin._thermal3d_p2.solve_steady_heat``,
and a stiff middle layer touching no fixed face (k = 1 | r | 1 on x quarters, halves, quarters).
The series solution is piecewise linear, in the P2 space, so every error is rounding.

Before: one reference per component; r = 1e8 was refused at the heat balance with 2 and 4
elements per edge, and r = 1e4 (4) had a hot-face rate 5.0e-11 of Q off. Now the regions of equal
conductivity take their own references as in the linear solver (a dof takes the largest
conductivity of its tetrahedra), and a region without a prescribed dof is estimated from a refused
first solve.

Checks (the linear solver's criteria): every dof's temperature <= 1e-10 x 40 K; each face reaction
(summed over its vertex and mid-edge dofs) within 1e-10 Q of +Q and -Q, their sum within 1e-10 x 2Q;
the centroid flux within 1e-8 Q; 320 K on both faces gives zero; a hidden sink of 1e-6 of the
stiffness diagonal is still refused; convection on y0 across the interface (faces with two
references, the straddle term) agrees with the single-reference solve to 1e-11 at r = 10, where that
one is accurate.

The straddle term at high contrast: T = 300 + 40 y on both halves (k = 1 | r), fixed on x0 and x1
dof by dof (the left half's in ascending y, the right half's in descending y, so the two regions'
references are 300 K and 340 K), with convection h = k on y0 (260 K) and y1 (380 K) of each half:
the heat flows along y only, 20 (1 + r) W, and the field is in the P2 space. Every dof within
1e-10 x 40 K, each of y0 and y1 within 1e-10 Q, the reactions on x0 and x1 (zero) within 1e-10 Q,
for r = 10, 1e4 and 1e8 with 2 and 4 elements per edge. Without the straddle term the solve still
passes its heat-balance gate (1.3e-14) with temperatures 0.45 to 1.1 K off.
"""

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin import _thermal3d_p2 as p2
from galerkin import box_mesh
from galerkin.mesh3d import Mesh3D

TEMPERATURE = 1e-10 * 40.0          # K
RATE = 1e-10                        # relative to Q
FLUX = 1e-8                         # relative to Q


def layered(n, conductivities, bounds):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    names = [f"layer{i}" for i in range(len(conductivities))]
    mesh.region_names = names
    mesh.regions = np.searchsorted(bounds[1:-1], mesh.nodes[mesh.tets, 0].mean(axis=1))
    return mesh, dict(zip(names, conductivities))


def solve(mesh, k, cold=300.0, hot=340.0):
    return p2.solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature={"x0": cold, "x1": hot})


TWO_SOLIDS = ([0.0, 0.5, 1.0], [1.0, "r"])
MIDDLE_LAYER = ([0.0, 0.25, 0.75, 1.0], [1.0, "r", 1.0])         # needs 4 elements per edge
CASES = [pytest.param(*case, n, id=f"{name}-{n}") for name, case, sizes in
         (("two solids", TWO_SOLIDS, (2, 4)), ("middle layer", MIDDLE_LAYER, (4,))) for n in sizes]


@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
@pytest.mark.parametrize("bounds,layers,n", CASES)
def test_layers_match_the_series_resistance(bounds, layers, n, ratio):
    conductivities = [ratio if value == "r" else value for value in layers]
    mesh, k = layered(n, conductivities, bounds)
    heat = solve(mesh, k)
    x = heat.space.nodes[:, 0]
    resistance = sum(np.clip(x - lo, 0.0, hi - lo) / c for c, lo, hi in zip(conductivities, bounds[:-1], bounds[1:]))
    Q = 40.0 / sum((hi - lo) / c for c, lo, hi in zip(conductivities, bounds[:-1], bounds[1:]))
    assert np.max(np.abs(heat.full_temperature - (300.0 + Q * resistance))) <= TEMPERATURE
    hot = heat.full_reaction_heat_rate[np.isclose(x, 1.0)].sum()
    cold = heat.full_reaction_heat_rate[np.isclose(x, 0.0)].sum()
    assert hot > 0 > cold
    assert abs(hot - Q) <= RATE * Q and abs(cold + Q) <= RATE * Q
    assert abs(hot + cold) <= RATE * 2 * Q
    assert np.max(np.abs(heat.heat_flux[:, 0] + Q)) <= FLUX * Q
    assert heat.relative_conservation_residual <= 1e-10


@pytest.mark.parametrize("ratio", [1e4, 1e8])
def test_equal_face_temperatures_carry_no_heat(ratio):
    mesh, k = layered(4, [1.0, ratio], [0.0, 0.5, 1.0])
    heat = solve(mesh, k, 320.0, 320.0)
    assert np.max(np.abs(heat.full_temperature - 320.0)) <= 1e-12
    assert np.max(np.abs(heat.full_reaction_heat_rate)) <= 1e-12
    assert np.max(np.abs(heat.heat_flux)) <= 1e-12


def test_a_non_conservative_system_is_still_refused(monkeypatch):
    assemble = p2.assemble

    def leaky(quad, local):
        stiffness = assemble(quad, local)
        return stiffness + sp.diags(1e-6 * stiffness.diagonal())     # a hidden heat sink

    monkeypatch.setattr(p2, "assemble", leaky)
    mesh, k = layered(4, [1.0, 1e8], [0.0, 0.5, 1.0])
    with pytest.raises(ValueError, match="heat balance"):
        solve(mesh, k)


def test_convection_across_the_interface_agrees_with_one_reference(monkeypatch):
    # y0 is cooled across both regions, so its faces carry two references and need the straddle
    # term; at r = 10 the single-reference solve is accurate and is the comparison.
    mesh, k = layered(4, [1.0, 10.0], [0.0, 0.5, 1.0])
    inputs = dict(thermal_conductivity=k, prescribed_temperature={"x0": 300.0, "x1": 340.0},
                  convection={"y0": (10.0, 350.0)})
    regional = p2.solve_steady_heat(mesh, **inputs)
    monkeypatch.setattr(p2, "_regional_references", lambda *args: None)
    single = p2.solve_steady_heat(mesh, **inputs)
    assert np.max(np.abs(regional.full_temperature - single.full_temperature)) <= 1e-11 * 50.0
    rate = np.abs(single.full_outward_convective_heat_rate).sum()
    assert np.max(np.abs(regional.full_outward_convective_heat_rate - single.full_outward_convective_heat_rate)) <= 1e-11 * rate
    assert np.max(np.abs(regional.full_reaction_heat_rate - single.full_reaction_heat_rate)) <= 1e-11 * rate
    assert regional.relative_conservation_residual <= 1e-12


def straddling(n, ratio, low=300.0, rise=40.0):
    """The y-flow case of the docstring: mesh, quadratic space and solver inputs."""
    mesh, k = layered(n, [1.0, ratio], [0.0, 0.5, 1.0])
    faces = dict(mesh.tagged_faces)
    for tag in ("y0", "y1"):
        tris = faces.pop(tag)
        right = mesh.nodes[tris, 0].mean(axis=1) > 0.5
        faces[tag + "_left"], faces[tag + "_right"] = tris[~right], tris[right]
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=faces)
    quad = p2.QuadraticMesh3D(mesh)
    x, y = quad.nodes[:, 0], quad.nodes[:, 1]
    left, right = np.flatnonzero(np.abs(x) < 1e-12), np.flatnonzero(np.abs(x - 1.0) < 1e-12)
    fixed = {int(i): low + rise * y[i] for i in left[np.argsort(y[left], kind="stable")]}
    fixed.update({int(i): low + rise * y[i] for i in right[np.argsort(-y[right], kind="stable")]})
    convection = {"y0_left": (1.0, low - rise), "y0_right": (ratio, low - rise),
                  "y1_left": (1.0, low + 2 * rise), "y1_right": (ratio, low + 2 * rise)}
    return mesh, quad, dict(thermal_conductivity=k, prescribed_temperature=fixed, convection=convection)


@pytest.mark.parametrize("ratio", [10.0, 1e4, 1e8])
@pytest.mark.parametrize("n", [2, 4])
def test_convection_across_the_interface_matches_a_flow_along_it(n, ratio):
    mesh, quad, inputs = straddling(n, ratio)
    heat = p2.solve_steady_heat(mesh, **inputs)
    Q = 20.0 * (1.0 + ratio)
    assert np.max(np.abs(heat.full_temperature - (300.0 + 40.0 * quad.nodes[:, 1]))) <= TEMPERATURE
    convective = heat.full_outward_convective_heat_rate
    for face, exact in (("y0", Q), ("y1", -Q)):
        tris = np.vstack([mesh.tagged_faces[face + "_left"], mesh.tagged_faces[face + "_right"]])
        assert abs(convective[np.unique(quad.lift_faces(tris))].sum() - exact) <= RATE * Q
    assert np.abs(heat.full_reaction_heat_rate).sum() <= RATE * Q
    assert heat.relative_conservation_residual <= 1e-12
