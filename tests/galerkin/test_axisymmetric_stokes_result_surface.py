# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check P3-11 of the galerkin step for the axisymmetric Stokes and Navier–Stokes results: the result surface.

Every field is a registry name with a ``result`` place or a structural name; ``.units`` maps exactly the
registry-named fields to their canonical units; the results are axisymmetric, so their flow rates, powers and
forces are totals over the revolution and asking for a ``_per_depth`` name raises AttributeError that says why;
the results are frozen and their arrays read-only.
"""
import dataclasses

import numpy as np
import pytest

import api_scan
import axisymmetric_stokes_cases as ac
from galerkin.navier_stokes import AxisymmetricNavierStokesResult, solve_navier_stokes
from galerkin.stokes import AxisymmetricStokesResult, solve_stokes

CLASSES = {AxisymmetricStokesResult: {"mesh", "edges"}, AxisymmetricNavierStokesResult: {"mesh", "edges", "newton_residuals",
                                                                                         "rounding_level"}}


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.fixture(scope="module")
def results():
    mesh = ac.grid(1.0, 2.0, 2, 4)
    pipe = lambda r, z: np.stack([0 * r, 1.0 - r ** 2], axis=-1)                     # noqa: E731
    walls = {t: pipe for t in ("right", "bottom", "top")}
    return (solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=walls, coordinate_system="axisymmetric"),
            solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=walls,
                                coordinate_system="axisymmetric"))


@pytest.mark.parametrize("cls", list(CLASSES), ids=lambda c: c.__name__)
def test_fields_are_registry_or_structural_names_and_units_are_canonical(cls, rules):
    names = [f.name for f in dataclasses.fields(cls)]
    registry = []
    for name in names:
        structural = api_scan.structural_entry(name, cls.__module__, rules)
        quantity = rules.registry.get(name)
        assert structural is not None or quantity is not None, name
        if structural is None:
            assert "result" in quantity[0], f"{name} has no result place"
            registry.append(name)
    assert {n for n in names if n not in registry} == CLASSES[cls]
    assert set(cls.UNITS) == set(registry)
    for name, unit in cls.UNITS.items():
        assert unit == rules.registry[name][1], (name, unit)
    assert cls.BASIS == "axisymmetric" and cls.coordinate_system == "axisymmetric"


def test_the_solvers_return_the_classes_and_refuse_per_depth_names(results):
    for result, cls in zip(results, CLASSES):
        assert type(result) is cls and dict(result.units) == dict(cls.UNITS)
        for name in ("volumetric_flow_rate_per_depth", "viscous_dissipation_per_depth"):
            with pytest.raises(AttributeError, match="full revolution"):
                getattr(result, name)
        for value in (result.velocity, result.pressure, result.edges):
            assert isinstance(value, np.ndarray) and not value.flags.writeable
        for field in dataclasses.fields(result):
            with pytest.raises(dataclasses.FrozenInstanceError):
                setattr(result, field.name, getattr(result, field.name))
