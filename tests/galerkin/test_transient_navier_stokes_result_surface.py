# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check P3-11 of the galerkin step for the transient Navier–Stokes result: the result surface.

TransientNavierStokesResult: every field is a registry name with a ``result`` place or a structural name;
``.units`` maps exactly the registry-named fields to their canonical units; the result is planar; the pressure
has one row fewer than the time (pressure[k] belongs to time[k+1]); the result is frozen and its arrays are
read-only.
"""
import dataclasses

import numpy as np
import pytest

import api_scan
import stokes_cases as cases
from galerkin.transient_navier_stokes import TransientNavierStokesResult, solve_transient_navier_stokes


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.fixture(scope="module")
def result():
    mesh = cases.box_mesh(1.0, 1.0, 4, 4)
    lid = lambda x, y, t: np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)   # noqa: E731
    return solve_transient_navier_stokes(
        mesh, mass_density=1.0, dynamic_viscosity=0.05, time=np.linspace(0.0, 0.2, 5),
        initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)),
        prescribed_velocity={"left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": (0.0, 0.0), "top": lid})


def test_fields_are_registry_or_structural_names_and_units_are_canonical(rules):
    names = [f.name for f in dataclasses.fields(TransientNavierStokesResult)]
    registry = []
    for name in names:
        structural = api_scan.structural_entry(name, TransientNavierStokesResult.__module__, rules)
        quantity = rules.registry.get(name)
        assert structural is not None or quantity is not None, name
        if structural is None:
            assert "result" in quantity[0], f"{name} has no result place"
            registry.append(name)
    assert {n for n in names if n not in registry} == {"mesh", "edges", "newton_residuals", "mesh_velocity",
                                                                 "rounding_level"}
    assert set(TransientNavierStokesResult.UNITS) == set(registry)
    for name, unit in TransientNavierStokesResult.UNITS.items():
        assert unit == rules.registry[name][1], (name, unit)
    assert TransientNavierStokesResult.BASIS == "planar"


def test_the_solver_returns_the_class_and_the_pressure_belongs_to_time_1_on(result):
    assert type(result) is TransientNavierStokesResult and dict(result.units) == dict(TransientNavierStokesResult.UNITS)
    steps = len(result.time) - 1
    assert result.velocity.shape[0] == steps + 1 and result.pressure.shape[0] == steps
    assert len(result.newton_residuals) == steps and result.iteration_count >= steps
    for value in (result.time, result.velocity, result.pressure, result.edges):
        assert isinstance(value, np.ndarray) and not value.flags.writeable
    for field in dataclasses.fields(result):
        with pytest.raises(dataclasses.FrozenInstanceError):
            setattr(result, field.name, getattr(result, field.name))
