# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Rounding of static 3D elasticity on slender bodies: corrected against the element stresses, reported, refused.

The deflection of a bar of one mesh topology under its own weight follows q L^4 as it gets longer, so the ratio to
beam theory settles; before the correction ten-node tetrahedra were 6 % off at length/thickness 5000 and 27-node
hexahedra 50 %. Poisson ratio 0 removes the constraint of the clamped end from the comparison.
"""
import itertools

import numpy as np
import pytest

from galerkin import _elasticity3d
from galerkin.curved_mesh3d import CurvedMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.hexahedra import QuadraticHexMesh3D, box_hex_mesh, solve_elasticity_hex_3d
from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

CELLS = 40


def column(stations, sides, regions=None):
    """Six tetrahedra a cell along x, with square sections of the given side at each station."""
    square = np.array([(b, c) for b in (-0.5, 0.5) for c in (-0.5, 0.5)])
    nodes = np.array([(x, *(side * corner)) for x, side in zip(stations, sides) for corner in square])
    tets = []
    for i in range(len(stations) - 1):
        for order in itertools.permutations(range(3)):
            step, tet = [0, 0, 0], [4 * i]
            for axis in order:
                step[axis] = 1
                tet.append(4 * (i + step[0]) + 2 * step[1] + step[2])
            if np.linalg.det(nodes[tet[1:]] - nodes[tet[0]]) < 0:
                tet[1], tet[2] = tet[2], tet[1]
            tets.append(tet)
    named = {} if regions is None else dict(regions=np.repeat(regions, 6), region_names={"soft": 0, "stiff": 1})
    return Mesh3D(nodes=nodes, tets=np.array(tets), **named)


def clamped(mesh):
    return {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0) for c in range(3)}


def bar(ratio, kind, scale=1.0):
    if kind.startswith("hex"):
        mesh = box_hex_mesh(np.linspace(0, ratio * scale, CELLS + 1), [0, scale], [0, scale])
        return QuadraticHexMesh3D.from_mesh(mesh) if kind == "hex27" else mesh
    mesh = column(np.linspace(0, ratio * scale, CELLS + 1), np.full(CELLS + 1, scale))
    return QuadraticMesh3D(mesh) if kind == "tet10" else mesh


def sag(ratio, kind, scale=1.0):
    """(deflection over beam theory, result) of a cantilever of side ``scale`` under unit weight density."""
    mesh = bar(ratio, kind, scale)
    solve = solve_elasticity_hex_3d if kind.startswith("hex") else solve_elasticity_3d
    result = solve(mesh, youngs_modulus=1.0, poisson_ratio=0.0, prescribed_displacement=clamped(mesh),
                   body_force_density=[0, 0, 1.0])
    return np.abs(result.displacement).max() / (1.5 * (ratio * scale) ** 4 / scale ** 2), result


@pytest.mark.parametrize("kind", ["tet10", "hex8", "hex27"])            # tet4 locks: no fixed ratio to beam theory
def test_a_longer_bar_keeps_its_ratio_to_beam_theory(kind):
    ratios = [sag(ratio, kind)[0] for ratio in (1000, 2000, 3000)]      # shear changes it by (thickness / length)^2
    assert np.ptp(ratios) <= 2e-5 * ratios[0]


@pytest.mark.parametrize("kind", ["tet4", "tet10", "hex8", "hex27"])
def test_without_the_correction_the_same_bar_is_wrong(kind, monkeypatch):
    # Lengths that every OpenBLAS kernel tried solves: second-order cells are refused from 4000 on, depending on rounding.
    longest = {"tet4": 10000, "tet10": 3000, "hex8": 5000, "hex27": 3000}[kind]
    good, result = sag(longest, kind)
    assert result.relative_rounding_estimate <= 1e-7
    monkeypatch.setattr(_elasticity3d, "ROUNDING_KEPT", np.full(2, np.inf))
    monkeypatch.setattr("galerkin.hexahedra.ROUNDING_KEPT", np.full(2, np.inf))
    monkeypatch.setattr(_elasticity3d, "ROUNDING_REFUSED", np.full(2, np.inf))
    wrong, result = sag(longest, kind)
    assert abs(wrong / good - 1) >= (1e-6 if kind == "tet4" else 1e-3)
    if kind != "tet10":                                  # which always applies one correction: its first is the estimate
        assert 1 / 3 <= result.relative_rounding_estimate / abs(wrong / good - 1) <= 3


@pytest.mark.parametrize("scale", [1.0, 1e-3])
def test_a_bar_beyond_double_precision_is_refused_by_name(scale):
    with pytest.raises(ValueError, match="rounding leaves the displacement unresolved.*too slender"):
        sag(50000, "tet10", scale)


def test_an_ordinary_body_keeps_its_answer_to_the_bit(monkeypatch):
    mesh = bar(3, "tet4")
    inputs = dict(youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=clamped(mesh),
                  body_force_density=[0, 0, -7e4])
    result = solve_elasticity_3d(mesh, **inputs)
    assert result.relative_rounding_estimate <= 1e-10 and result.relative_strain_rounding_estimate <= 1e-10
    applied = []
    monkeypatch.setattr(_elasticity3d, "refine", lambda *a: applied.append(a))
    again = solve_elasticity_3d(mesh, **inputs)
    assert not applied and again.displacement.tobytes() == result.displacement.tobytes()


def test_a_small_part_is_judged_by_its_own_strain(monkeypatch):
    # A whisker 1e-4 of the size of the soft block it stands on: the block's motion hides the whisker's rounding from
    # the displacement estimate, not from the strain estimate.
    taper = np.geomspace(1, 1e-4, 14)
    stations = np.cumsum(np.r_[0, 1.0, taper[1:] / 2, np.full(CELLS, 0.03 / CELLS)])
    sides = np.r_[1.0, taper, np.full(CELLS, 1e-4)]
    mesh = column(stations, sides, regions=np.r_[0, np.ones(len(stations) - 2, dtype=int)])
    inputs = dict(youngs_modulus={"soft": 1e-6, "stiff": 1.0}, poisson_ratio=0.3, prescribed_displacement=clamped(mesh),
                  body_force_density=[0, 0, 1.0])
    result = solve_elasticity_3d(mesh, **inputs)
    assert result.relative_strain_rounding_estimate <= 1e-4
    monkeypatch.setattr(_elasticity3d, "ROUNDING_KEPT", np.full(2, np.inf))
    monkeypatch.setattr(_elasticity3d, "ROUNDING_REFUSED", np.full(2, np.inf))
    wrong = solve_elasticity_3d(mesh, **inputs)
    whisker = mesh.nodes[mesh.tets, 0].min(axis=1) >= stations[-CELLS - 1]
    error = np.abs(wrong.strain - result.strain)[whisker].max() / np.abs(result.strain)[whisker].max()
    assert error >= 1e-2 and wrong.relative_rounding_estimate <= 1e-6
    assert 1 / 3 <= wrong.relative_strain_rounding_estimate / error <= 3


def test_a_lightly_loaded_bar_is_judged_apart_from_a_strained_block():
    # Same material and element size: only the connected body tells the bar's strain, 1e-12 of the block's, from it.
    alone, block = bar(1000, "tet4"), column(np.linspace(0, 9, 4), np.full(4, 3.0))
    nodes = np.r_[alone.nodes, block.nodes + [0, 50, 0]]
    both = Mesh3D(nodes=nodes, tets=np.r_[alone.tets, block.tets + alone.num_nodes])
    pulled = {(int(i), 0): 1.0 for i in np.flatnonzero((both.nodes[:, 0] == 9) & (both.nodes[:, 1] > 40))}
    inputs = dict(youngs_modulus=1.0, poisson_ratio=0.3, body_force_density=[0, 0, 1e-19])
    expected = solve_elasticity_3d(alone, prescribed_displacement=clamped(alone), **inputs).displacement
    result = solve_elasticity_3d(both, prescribed_displacement=clamped(both) | pulled, **inputs)
    error = np.abs(result.displacement[:alone.num_nodes] - expected).max() / np.abs(expected).max()
    assert 1e-8 <= error <= 1e-6 and result.relative_rounding_estimate <= 1e-3 * error
    assert 1 / 3 <= result.relative_strain_rounding_estimate / error <= 3


@pytest.mark.parametrize("rate", [0.9, 0.5, 0.1, -0.9])
def test_the_estimate_covers_the_corrections_still_to_come(rate):
    # An iteration whose error shrinks by ``rate`` a step, cut after ROUNDING_STEPS or once it is settled.
    error = np.array([1e-3, -2e-4])

    def correction():
        step = (1 - rate) * error
        return step, np.full(2, np.abs(step).max())

    def apply(step):
        error[:] -= step

    left = _elasticity3d.refine(*correction(), apply, correction)[0]
    assert np.abs(error).max() * (1 - 1e-6) <= left <= 20 * np.abs(error).max()


def test_a_curved_mesh_is_corrected_as_the_straight_one():
    straight = bar(3000, "tet10")
    edge = np.arange(straight.linear_mesh.num_nodes, straight.num_nodes)
    curved = CurvedMesh3D(straight, straight.nodes[edge])
    inputs = dict(youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=clamped(straight), body_force_density=[0, 0, 1.0])
    expected = solve_elasticity_3d(straight, **inputs).displacement
    result = solve_elasticity_3d(curved, **inputs)
    assert np.abs(result.displacement - expected).max() <= 1e-9 * np.abs(expected).max()
    assert result.relative_rounding_estimate <= 1e-8


def test_heat_without_displacement_is_not_called_rounding():
    mesh = column(np.linspace(0, 1, 4), np.ones(4))
    held = {(i, c): 0.0 for i in range(mesh.num_nodes) for c in range(3) if (i, c) != (5, 0)}
    result = solve_thermoelasticity_3d(mesh, temperature=np.full(mesh.num_nodes, 400.0), stress_free_temperature=300.0,
                                       linear_expansion_coefficient=1e-5, youngs_modulus=2e11, poisson_ratio=0.3,
                                       prescribed_displacement=held)
    assert result.relative_rounding_estimate <= 1e-8


def test_an_iterated_solve_says_that_rounding_was_not_checked(monkeypatch):
    from galerkin import _spd_solve
    mesh = bar(2, "tet4")
    monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 100)
    result = solve_elasticity_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=clamped(mesh),
                                 body_force_density=[0, 0, 1.0])
    assert result.solver_path["iterations"] > 0
    assert result.relative_rounding_estimate is None and result.relative_strain_rounding_estimate is None
