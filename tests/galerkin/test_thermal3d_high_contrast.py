# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat across two solids whose conductivities differ by up to 1e8.

A 1 m cube, k = 1 W/(m K) for x < 0.5 and k = r for x > 0.5, 300 K on x0 and 340 K on x1,
other faces insulated, no source. The series resistance gives Q = 40 / (0.5 + 0.5 / r) W and
T* = 300 + Q x on the left, 340 - Q (1 - x) / r on the right. The mesh follows the interface,
so T* lies in the P1 space and every error is rounding.

With one reference temperature per component the solve stored the stiff side as a 40 K
increment over a variation of Q h / r (1e-7 K at r = 1e8, n = 8): the reaction K u - f lost
the difference (relative 2e-7 at the hot face) and the heat balance (1e-10) refused r = 1e6
and 1e8 at n = 4 and 8; n = 8, r = 1e4 was accepted with a hot-face error of 1.6e-10. Each
region of equal conductivity now has its own reference.

Checks (pre-registered before the change):

- nodal temperature max|T - T*| <= 1e-10 x 40 K;
- each face reaction within 1e-10 Q of +Q (hot face, into the body) and -Q (cold face), their
  sum within 1e-10 x 2Q, and every element's x flux within 1e-8 Q of -Q (heat flows to -x);
- the same with materials and temperatures mirrored, which reports the same |Q| with the
  opposite direction, and with 320 K on both faces: T = 320 K, zero reaction and flux (<= 1e-12);
- a stiff middle layer touching no fixed face (k = 1 | r | 1 on quarters, halves, quarters),
  which takes its reference from a first solve: Q = 40 / (0.5 + 0.5 / r), same tolerances;
- convection: x1 at (h, 350 K) on the stiff side, and convection on y0 across the interface,
  which must agree with the single-reference solve where that one is accurate (r = 10);
- the iteration above 10,000 free unknowns (n = 22): the two solids and the stiff middle layer at
  r = 1e8, same tolerances (main refused both, and r = 1e4, at the heat balance);
- one prescribed value on a two-material body (300 K on x0, convection on x1, r = 1e3) gives the
  same bits as the single-reference solve: a region without its own prescribed value keeps the
  component's reference, and is re-estimated only after a refused first solve or one whose
  rounding bound reaches 1e-12 of the heat rates;
- a hidden non-conservative sink of 1e-6 of the stiffness diagonal is still refused at r = 1e8.
"""

import numpy as np
import pytest
import scipy.sparse as sp

import galerkin.thermal3d as thermal3d
from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.thermal3d import solve_steady_heat_3d

RATIOS = [1.0, 1e4, 1e6, 1e8]
TEMPERATURE = 1e-10 * 40.0          # K
RATE = 1e-10                        # relative to Q
FLUX = 1e-8                         # relative to Q


def layered(n, conductivities, bounds):
    """Unit cube with ``conductivities[i]`` for centroid x in ``(bounds[i], bounds[i + 1])``."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    names = [f"layer{i}" for i in range(len(conductivities))]
    mesh.region_names = names
    mesh.regions = np.searchsorted(bounds[1:-1], mesh.nodes[mesh.tets, 0].mean(axis=1))
    return mesh, dict(zip(names, conductivities))


def series_resistance(x, conductivities, bounds):
    """Integral of 1/k from 0 to x over the layers (unit cross-section)."""
    return sum(np.clip(x - lo, 0.0, hi - lo) / k for k, lo, hi in zip(conductivities, bounds[:-1], bounds[1:]))


def face_rates(mesh, heat):
    return (heat.reaction_heat_rate[mesh.boundary["x0"]].sum(), heat.reaction_heat_rate[mesh.boundary["x1"]].sum())


def assert_series(mesh, heat, Q, T, hot, cold, direction):
    assert np.max(np.abs(heat.temperature - T)) <= TEMPERATURE
    assert hot > 0 > cold
    assert abs(hot - Q) <= RATE * Q and abs(cold + Q) <= RATE * Q
    assert abs(hot + cold) <= RATE * 2 * Q
    assert np.max(np.abs(heat.heat_flux[:, 0] - direction * Q)) <= FLUX * Q
    assert heat.relative_conservation_residual <= 1e-10


@pytest.mark.parametrize("ratio", RATIOS)
@pytest.mark.parametrize("n", [4, 8])
def test_two_solids_match_the_series_resistance(n, ratio):
    mesh, k = layered(n, [1.0, ratio], [0.0, 0.5, 1.0])
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=k,
                                prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0}))
    x = mesh.nodes[:, 0]
    Q = 40.0 / (0.5 + 0.5 / ratio)
    T = np.where(x <= 0.5, 300.0 + Q * x, 340.0 - Q * (1 - x) / ratio)
    cold, hot = face_rates(mesh, heat)
    assert_series(mesh, heat, Q, T, hot, cold, -1.0)


@pytest.mark.parametrize("ratio", RATIOS)
@pytest.mark.parametrize("n", [4, 8])
def test_mirrored_solids_carry_the_same_heat_the_other_way(n, ratio):
    mesh, k = layered(n, [ratio, 1.0], [0.0, 0.5, 1.0])
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=k,
                                prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 340.0, "x1": 300.0}))
    x = mesh.nodes[:, 0]
    Q = 40.0 / (0.5 + 0.5 / ratio)
    T = np.where(x <= 0.5, 340.0 - Q * x / ratio, 300.0 + Q * (1 - x))
    hot, cold = face_rates(mesh, heat)
    assert_series(mesh, heat, Q, T, hot, cold, +1.0)


@pytest.mark.parametrize("ratio", RATIOS)
@pytest.mark.parametrize("n", [4, 8])
def test_equal_face_temperatures_carry_no_heat(n, ratio):
    mesh, k = layered(n, [1.0, ratio], [0.0, 0.5, 1.0])
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=k,
                                prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 320.0, "x1": 320.0}))
    assert np.max(np.abs(heat.temperature - 320.0)) <= 1e-12
    assert np.max(np.abs(heat.reaction_heat_rate)) <= 1e-12
    assert np.max(np.abs(heat.heat_flux)) <= 1e-12


@pytest.mark.parametrize("ratio", [1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
def test_a_stiff_layer_without_a_fixed_face(n, ratio):
    mesh, k = layered(n, [1.0, ratio, 1.0], [0.0, 0.25, 0.75, 1.0])
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=k,
                                prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0}))
    x = mesh.nodes[:, 0]
    Q = 40.0 / (0.5 + 0.5 / ratio)
    T = np.select([x <= 0.25, x <= 0.75], [300.0 + Q * x, 300.0 + 0.25 * Q + Q * (x - 0.25) / ratio],
                  340.0 - Q * (1 - x))
    cold, hot = face_rates(mesh, heat)
    assert_series(mesh, heat, Q, T, hot, cold, -1.0)


@pytest.mark.parametrize("bounds,conductivities", [([0.0, 0.5, 1.0], [1.0, 1e8]),
                                                   ([0.0, 5 / 22, 17 / 22, 1.0], [1.0, 1e8, 1.0])])
def test_high_contrast_above_the_iteration_threshold(bounds, conductivities):
    mesh, k = layered(22, conductivities, bounds)
    fixed = dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0})
    assert mesh.num_nodes - len(fixed) > 10_000
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=fixed)
    resistance = series_resistance(mesh.nodes[:, 0], conductivities, bounds)   # m^2 K/W from x = 0
    Q = 40.0 / series_resistance(np.array([1.0]), conductivities, bounds)[0]
    T = 300.0 + Q * resistance
    cold, hot = face_rates(mesh, heat)
    assert_series(mesh, heat, Q, T, hot, cold, -1.0)


def test_one_prescribed_value_and_a_passing_first_solve_change_nothing(monkeypatch):
    mesh, k = layered(6, [1.0, 1e3], [0.0, 0.5, 1.0])
    inputs = dict(thermal_conductivity=k, convection={"x1": (10.0, 350.0)}, heat_source_density=1.0,
                  prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0}))
    regional = solve_steady_heat_3d(mesh, **inputs)
    monkeypatch.setattr(thermal3d, "_regional_references", lambda *args: None)
    single = solve_steady_heat_3d(mesh, **inputs)
    for name in ("temperature", "reaction_heat_rate", "heat_flux", "outward_convective_heat_rate",
                 "relative_conservation_residual"):
        assert np.array_equal(getattr(regional, name), getattr(single, name)), name


@pytest.mark.parametrize("ratio", [1.0, 1e8])
def test_convection_on_the_stiff_face(ratio):
    h, ambient = 10.0, 350.0
    mesh, k = layered(4, [1.0, ratio], [0.0, 0.5, 1.0])
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=k, convection={"x1": (h, ambient)},
                                prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0}))
    x = mesh.nodes[:, 0]
    Q = (ambient - 300.0) / (0.5 + 0.5 / ratio + 1.0 / h)
    T = np.where(x <= 0.5, 300.0 + Q * x, 300.0 + 0.5 * Q + Q * (x - 0.5) / ratio)
    assert np.max(np.abs(heat.temperature - T)) <= 1e-10 * 50.0
    cold = heat.reaction_heat_rate.sum()
    convective = heat.outward_convective_heat_rate.sum()
    assert abs(cold + Q) <= RATE * Q and abs(convective + Q) <= RATE * Q
    assert np.max(np.abs(heat.heat_flux[:, 0] + Q)) <= FLUX * Q
    assert heat.relative_conservation_residual <= 1e-10


def test_convection_across_the_interface_matches_one_reference(monkeypatch):
    mesh, k = layered(8, [1.0, 10.0], [0.0, 0.5, 1.0])
    inputs = dict(thermal_conductivity=k, convection={"y0": (25.0, 290.0)}, heat_source_density=1e3,
                  prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0}))
    regional = solve_steady_heat_3d(mesh, **inputs)
    monkeypatch.setattr(thermal3d, "_regional_references", lambda *args: None)
    single = solve_steady_heat_3d(mesh, **inputs)
    np.testing.assert_allclose(regional.temperature, single.temperature, rtol=0, atol=1e-12 * 340.0)
    for name in ("reaction_heat_rate", "outward_convective_heat_rate", "heat_flux"):
        a, b = getattr(regional, name), getattr(single, name)
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-11 * np.max(np.abs(b)))
    assert regional.relative_conservation_residual <= 1e-12


@pytest.mark.parametrize("bounds,conductivities", [([0.0, 0.5, 1.0], [1.0, 1e8]),
                                                   ([0.0, 0.25, 0.75, 1.0], [1.0, 1e8, 1.0])])
def test_a_non_conservative_high_contrast_system_is_still_refused(monkeypatch, bounds, conductivities):
    assemble = thermal3d._assemble_stiffness_3d

    def leaky(mesh, k):
        stiffness = assemble(mesh, k).tocsr()
        return stiffness + sp.diags(1e-6 * stiffness.diagonal())     # a hidden heat sink

    monkeypatch.setattr(thermal3d, "_assemble_stiffness_3d", leaky)
    mesh, k = layered(4, conductivities, bounds)
    with pytest.raises(ValueError, match="heat balance"):
        solve_steady_heat_3d(mesh, thermal_conductivity=k,
                             prescribed_temperature=dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0}))
