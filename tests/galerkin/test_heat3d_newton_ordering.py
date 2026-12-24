# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The orderings in which the Newton solves of 3D heat with radiation, natural convection or k(T) are factored
(galerkin._radiation3d, _conductivity_model3d), against SciPy's default ordering."""
import dataclasses

import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import _conductivity_model3d, _radiation3d, _transient_model3d
from galerkin._conductivity_law import ThermalConductivityModel
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d

MODULES = (_radiation3d, _conductivity_model3d, _transient_model3d)
STEEP = ThermalConductivityModel(lambda t: 0.1*np.exp(8e-3*(t - 300)), (200.0, 900.0),
                                 derivative=lambda t: 8e-4*np.exp(8e-3*(t - 300)))
RADIATION = {"x1": (0.8, 300.0), "y0": (0.3, 350.0)}


def _hot(mesh, value=700.0):
    return {int(i): value for i in np.flatnonzero(mesh.nodes[:, 0] == 0.0)}


def _steady(conductivity, **faces):
    mesh = box_mesh(1.0, 0.9, 0.8, 8, 7, 6)
    return solve_steady_heat_3d(mesh, thermal_conductivity=conductivity, prescribed_temperature=_hot(mesh), **faces)


def _transient(conductivity):
    mesh = box_mesh(1.0, 0.9, 0.8, 8, 7, 6)
    start = np.full(mesh.num_nodes, 300.0)
    start[list(_hot(mesh))] = 700.0
    return solve_transient_heat_3d(mesh, thermal_conductivity=conductivity, volumetric_heat_capacity=100.0,
                                   time=[0.0, 1.0, 5.0], initial_temperature=start, prescribed_temperature=_hot(mesh),
                                   radiation=RADIATION)


SPD = {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 0.0, "options": {"SymmetricMode": True}}
PIVOTED = {**SPD, "diag_pivot_thresh": 0.1}
CASES = {"radiation": (lambda: _steady(2.0, radiation=RADIATION), SPD),
         "natural convection": (lambda: _steady(2.0, natural_convection={"x1": (3.0, 300.0)}), SPD),
         "transient radiation": (lambda: _transient(2.0), SPD),
         "k(T)": (lambda: _steady(STEEP, radiation=RADIATION), PIVOTED)}


def _iterations(result):
    record = result.newton_residuals
    return [len(h) for h in record] if isinstance(record[0], tuple) else len(record)


def _watch(monkeypatch, answer=lambda options: options):
    """Record the options of every factorization; ``answer(options)`` are those it is made with."""
    seen = []

    def factor(matrix, **options):
        seen.append(options)
        return splu(matrix, **answer(options))
    for module in MODULES:
        monkeypatch.setattr(module, "splu", factor)
    return seen


@pytest.mark.parametrize("name", CASES)
def test_the_symmetric_ordering_gives_the_default_orderings_answer(name, monkeypatch):
    solve, expected = CASES[name]
    seen = _watch(monkeypatch, lambda options: {})
    before = solve()
    assert len(seen) > 2 and all(options == expected for options in seen)
    monkeypatch.undo()
    after = solve()
    for field in dataclasses.fields(after):
        new, old = getattr(after, field.name), getattr(before, field.name)
        if isinstance(old, np.ndarray) and old.dtype.kind == "f" and "residual" not in field.name:
            assert np.max(np.abs(new - old)) <= 1e-10*max(np.max(np.abs(old)), 1e-300), field.name
    assert _iterations(after) == _iterations(before)


@pytest.mark.parametrize("name", CASES)
def test_an_exactly_singular_factor_goes_back_to_the_default_ordering(name, monkeypatch):
    solve, _expected = CASES[name]
    _watch(monkeypatch, lambda options: {})
    before = solve()
    monkeypatch.undo()

    def singular(options):
        if "options" in options:
            raise RuntimeError("Factor is exactly singular")
        return options
    seen = _watch(monkeypatch, singular)
    assert np.array_equal(solve().temperature, before.temperature)
    assert ["options" in options for options in seen] == [True, False]*(len(seen)//2)


def test_a_transient_conductivity_model_keeps_the_default_ordering(monkeypatch):
    seen = _watch(monkeypatch)
    _transient(STEEP)
    assert len(seen) > 2 and all(options == {} for options in seen)


@pytest.mark.parametrize("conductivity", [2.0, STEEP])
def test_an_enclosure_keeps_the_default_ordering(conductivity, monkeypatch):
    """The exchange couples all faces of the cavity: the tangent is not symmetric and its pattern not the mesh's."""
    box = box_mesh(3.0, 3.0, 3.0, 3, 3, 3)
    centre = box.nodes[box.tets].mean(axis=1)
    mesh = Mesh3D(box.nodes, box.tets[~np.all(np.abs(centre - 1.5) < 0.5, axis=1)])
    faces = mesh.boundary_faces()
    mesh = Mesh3D(mesh.nodes, mesh.tets,
                  tagged_faces={"cavity": faces[np.all(np.abs(mesh.nodes[faces] - 1.5) < 0.6, axis=(1, 2))]})
    seen = _watch(monkeypatch)
    solve_steady_heat_3d(mesh, thermal_conductivity=conductivity, prescribed_temperature=_hot(mesh),
                         enclosure_radiation={"cavity": (0.5, 300.0)})
    assert len(seen) > 1 and all(options == {} for options in seen)
