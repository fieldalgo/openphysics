# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check P3-11 of the galerkin step for the Stokes result: the result surface.

StokesResult: every field is a registry name with a ``result`` place or a structural name;
``.units`` maps exactly the registry-named fields to their canonical units; the result is
planar, so the flow rates and the dissipation are ``_per_depth`` and asking for the total's name
raises AttributeError that says why; the result is frozen.
"""
import dataclasses

import numpy as np
import pytest

import api_scan
import stokes_cases as cases
from galerkin.stokes import StokesResult, solve_stokes


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.fixture(scope="module")
def result():
    mesh = cases.box_mesh(2.0, 1.0, 4, 2)
    velocity, _p = cases.poiseuille(5.0, 1e-3, 1.0)
    return solve_stokes(mesh, dynamic_viscosity=1e-3, prescribed_velocity={t: velocity for t in ("left", "bottom", "top")})


def test_fields_are_registry_or_structural_names_and_units_are_canonical(rules):
    names = [f.name for f in dataclasses.fields(StokesResult)]
    registry = []
    for name in names:
        structural = api_scan.structural_entry(name, StokesResult.__module__, rules)
        quantity = rules.registry.get(name)
        assert structural is not None or quantity is not None, name
        if structural is None:
            assert "result" in quantity[0], f"{name} has no result place"
            registry.append(name)
    assert {n for n in names if n not in registry} == {"mesh", "edges"}
    assert set(StokesResult.UNITS) == set(registry)
    for name, unit in StokesResult.UNITS.items():
        assert unit == rules.registry[name][1], (name, unit)
    assert StokesResult.BASIS == "planar"


def test_the_solver_returns_the_class_and_names_the_per_depth_fields(result):
    assert type(result) is StokesResult and dict(result.units) == dict(StokesResult.UNITS)
    for total, unit in (("volumetric_flow_rate", "m^2/s"), ("viscous_dissipation", "W/m")):
        with pytest.raises(AttributeError, match="per metre of depth") as info:
            getattr(result, total)
        assert f"'{total}_per_depth', in {unit}" in str(info.value)
    for value in (result.velocity, result.pressure, result.edges):
        assert isinstance(value, np.ndarray) and not value.flags.writeable
    for field in dataclasses.fields(result):
        with pytest.raises(dataclasses.FrozenInstanceError):
            setattr(result, field.name, getattr(result, field.name))
