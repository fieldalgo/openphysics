# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tetrahedron volumes below the smallest normal float are refused by name (docs/packages/galerkin/mesh3d_format.md).

A volume below ``np.finfo(float).tiny`` (2.2250738585072014e-308 m^3) has lost significant digits. Every
entry of one element is scaled by the same rounded volume, so no residual or balance check sees the error:
before this refusal, an unstructured extruded box scaled to L = 1e-105 m was solved 6.1e-7 K off the same
model at L = 1 m (amplitude 1 K), and at L = 1e-106 m 5.3e-4 K off, both accepted. Each solver that
assembles a tetrahedral operator refuses such a mesh before it assembles; the box just above the limit
(L = 5.2e-102 m, smallest volume 4.3e-308 m^3) is solved as at L = 1 m.
"""
import re

import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, from_mesher
from galerkin import _spd_solve as spd
from galerkin import _thermal3d_p2 as p2
from galerkin.electric3d import solve_steady_electric_3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.kernels import dirichlet_from_faces
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.structural_modes3d import solve_structural_modes_3d
from galerkin.temperature_joule_heating import ConductivityModel
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from galerkin.transient_heat3d import solve_transient_heat_3d
from galerkin.transient_joule_heat3d import solve_transient_joule_heat_3d

meshine = pytest.importorskip("meshine")
refsol = pytest.importorskip("refsol")
from refsol import thermal3d as exact  # noqa: E402

LENGTHS = (1.0, 0.8, 0.6)
SUBNORMAL = 1e-105                       # every volume subnormal: 3.0e-319 m^3 and up
NEAR = 5.2e-102                          # every volume normal: the smallest 4.3e-308 m^3
SENTENCE = (r"\d+ of \d+ tetrahedron volumes are below the smallest normal floating-point number, "
            r"2\.2250738585072014e-308 m\^3 \(the smallest is \S+ m\^3\), and have lost precision; "
            r"the mesh is too small to solve in metres")


def _box():
    from meshine import Domain, box_sides, extrude, generate, rectangle
    d = Domain(size=0.2)
    d.add_region("box", rectangle(0, 0, LENGTHS[0], LENGTHS[1]))
    return from_mesher(extrude(generate(d, box_sides(0, LENGTHS[0], 0, LENGTHS[1])), [0.0, LENGTHS[2]], size=0.2))


BOX = _box()


def scaled(length):
    """The 756-tetrahedron box (h = 0.2 of its unit size) with every coordinate multiplied by ``length`` (m)."""
    return Mesh3D(BOX.nodes * length, BOX.tets, tagged_faces=BOX.tagged_faces)


def refused(call):
    with pytest.raises(ValueError) as refusal:
        call()
    assert re.fullmatch(SENTENCE, str(refusal.value)), str(refusal.value)
    return str(refusal.value)


def heat(length, *, iterate=False, monkeypatch=None):
    """Steady heat of the sine-product source on the box at ``length``, the same nondimensional problem at
    every scale; ``iterate`` lowers the iteration threshold so that the iterative path is taken."""
    mesh = scaled(length)
    if iterate:
        monkeypatch.setattr(spd, "ITERATIVE_ABOVE", 10)
    source = lambda c: exact.sine_product(c / length, length=LENGTHS, thermal_conductivity=1.0, reference_temperature=300.0,
                                          temperature_difference=1.0).heat_source_density / length ** 2
    return solve_steady_heat_3d(mesh, thermal_conductivity=1.0, heat_source_density=source,
                                prescribed_temperature=dirichlet_from_faces(mesh, dict.fromkeys(mesh.tagged_faces, 300.0)))


def elastic(length, quadratic):
    """The box clamped on z = 0, its top pulled by 1e-3 of its size, under a body force; displacement / length."""
    mesh = scaled(length)
    solid = QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh
    nodes = solid.nodes
    held = {(int(i), c): 0.0 for i in np.flatnonzero(nodes[:, 2] == 0) for c in range(3)}
    held.update({(int(i), 2): 1e-3 * length for i in np.flatnonzero(nodes[:, 2] == LENGTHS[2] * length)})
    result = solve_elasticity_3d(solid, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=held,
                                 body_force_density=[0.0, 0.0, -1e6 / length])
    return result.displacement / length


def _clamped(mesh):
    return {(int(i), c): 0.0 for i in np.unique(mesh.tagged_faces["z0"]) for c in range(3)}


@pytest.mark.parametrize("path", ["direct", "iterative"])
def test_steady_heat_refuses_subnormal_volumes_on_both_paths(path, monkeypatch):
    refused(lambda: heat(SUBNORMAL, iterate=path == "iterative", monkeypatch=monkeypatch))


@pytest.mark.parametrize("path", ["direct", "iterative"])
def test_steady_heat_just_above_the_limit_is_solved_as_at_one_metre(path, monkeypatch):
    assert scaled(NEAR).volumes().min() >= np.finfo(float).tiny
    reference = heat(1.0).temperature
    with monkeypatch.context() as patch:
        near = heat(NEAR, iterate=path == "iterative", monkeypatch=patch).temperature
    error = float(np.abs(near - reference).max())
    print(f"steady heat at L = {NEAR:g} m, {path}: {error:.3g} K from L = 1 m")
    assert error <= 6e-13                   # K, amplitude 1 K: 10x the 5.68e-14 K measured on both paths


def test_transient_heat_refuses_subnormal_volumes():
    mesh = scaled(SUBNORMAL)
    refused(lambda: solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6,
                                            time=[0.0, 5e-206, 1e-205], initial_temperature=np.full(mesh.num_nodes, 300.0),
                                            prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                                            heat_source_density=1e211))


def test_the_electric_solve_refuses_subnormal_volumes():
    mesh = scaled(SUBNORMAL)
    refused(lambda: solve_steady_electric_3d(mesh, electrical_conductivity=1e6,
                                             prescribed_electric_potential={"z0": 0.0, "z1": 1.0}))


def test_the_transient_joule_solve_refuses_subnormal_volumes():
    mesh = scaled(SUBNORMAL)
    model = ConductivityModel(lambda t: 1e6 / (1 + 0.004 * (t - 300)), (250.0, 450.0))
    refused(lambda: solve_transient_joule_heat_3d(
        mesh, time=[0.0, 1e-210, 2e-210], initial_temperature=np.full(mesh.num_nodes, 300.0),
        electrical_conductivity=model, thermal_conductivity=1.0, volumetric_heat_capacity=1e6,
        prescribed_electric_potential={"z0": 0.0, "z1": 1.0}, temperature_tolerance=1e-10))


@pytest.mark.parametrize("quadratic", [False, True], ids=["linear", "ten-node"])
def test_elasticity_refuses_subnormal_volumes(quadratic):
    refused(lambda: elastic(SUBNORMAL, quadratic))


@pytest.mark.parametrize("quadratic", [False, True], ids=["linear", "ten-node"])
def test_elasticity_just_above_the_limit_is_solved_as_at_one_metre(quadratic):
    reference = elastic(1.0, quadratic)
    error = float(np.abs(elastic(NEAR, quadratic) - reference).max() / np.abs(reference).max())
    print(f"elasticity at L = {NEAR:g} m, {'ten-node' if quadratic else 'linear'}: {error:.3g} of the largest")
    assert error <= (1.5e-14 if quadratic else 2e-14)      # 10x the 1.42e-15 (ten-node), 1.84e-15 (linear) measured


def test_thermoelasticity_refuses_subnormal_volumes():
    mesh = scaled(SUBNORMAL)
    refused(lambda: solve_thermoelasticity_3d(mesh, temperature=np.full(mesh.num_nodes, 350.0), stress_free_temperature=300.0,
                                              linear_expansion_coefficient=1e-5, youngs_modulus=1e9, poisson_ratio=0.3,
                                              prescribed_displacement=_clamped(mesh)))


def _structural():
    mesh = scaled(SUBNORMAL)
    return mesh, dict(youngs_modulus=1e9, poisson_ratio=0.3, mass_density=1e3, prescribed_displacement=_clamped(mesh))


def test_the_structural_modes_solve_refuses_subnormal_volumes():
    mesh, options = _structural()
    refused(lambda: solve_structural_modes_3d(mesh, mode_count=2, **options))


def test_the_structural_harmonic_solve_refuses_subnormal_volumes():
    mesh, options = _structural()
    refused(lambda: solve_structural_harmonic_3d(mesh, frequency=[1e100], body_force_density=[0.0, 0.0, 1e105],
                                                         **options))


def test_the_ten_node_heat_solve_refuses_subnormal_volumes():
    mesh = scaled(SUBNORMAL)
    refused(lambda: p2.solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature={"z0": 300.0, "z1": 310.0}))


def test_zero_and_negative_volumes_keep_their_own_refusals():
    """The new sentence is for positive volumes below the limit; a volume rounded to zero keeps the solver's
    own refusal, as before."""
    mesh = scaled(1e-108)
    assert np.all(mesh.volumes() == 0)
    with pytest.raises(ValueError, match="^elasticity needs finite tetrahedra with positive volumes$"):
        solve_elasticity_3d(mesh, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=_clamped(mesh))
    with pytest.raises(ValueError, match="^electric mesh must have positive finite tetrahedron volumes$"):
        solve_steady_electric_3d(mesh, electrical_conductivity=1e6, prescribed_electric_potential={"z0": 0.0, "z1": 1.0})
