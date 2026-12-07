# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check P3-11 of the galerkin step for the piezoelectric result: the result surface.

PiezoelectricResult: every field is a registry name with a ``result`` place or a structural name;
``.units`` maps exactly the registry-named fields to their canonical units; the result is
planar, so charges, forces and the energy are ``_per_depth`` and asking for the total's name
raises AttributeError that says why; the result is frozen and its arrays are read-only.
"""
import dataclasses

import numpy as np
import pytest

import api_scan
import piezoelectric_cases as cases
from galerkin.piezoelectric import PiezoelectricResult, solve_piezoelectric


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.fixture(scope="module")
def result():
    mesh = cases.box_mesh(0.02, 0.002, 4, 2)
    return solve_piezoelectric(mesh, **cases.material(), prescribed_displacement={"bottom": (0.0, 0.0)},
                               electrodes={"ground": ("bottom", 0.0), "top": ("top", None)},
                               traction={"top": (0.0, -1e6)}, element_order=2)


def test_fields_are_registry_or_structural_names_and_units_are_canonical(rules):
    names = [f.name for f in dataclasses.fields(PiezoelectricResult)]
    registry = []
    for name in names:
        structural = api_scan.structural_entry(name, PiezoelectricResult.__module__, rules)
        quantity = rules.registry.get(name)
        assert structural is not None or quantity is not None, name
        if structural is None:
            assert "result" in quantity[0], f"{name} has no result place"
            registry.append(name)
    assert {n for n in names if n not in registry} == {"mesh", "edges"}
    assert set(PiezoelectricResult.UNITS) == set(registry)
    for name, unit in PiezoelectricResult.UNITS.items():
        assert unit == rules.registry[name][1], (name, unit)
    assert PiezoelectricResult.BASIS == "planar"


def test_the_solver_returns_the_class_and_names_the_per_depth_fields(result):
    assert type(result) is PiezoelectricResult and dict(result.units) == dict(PiezoelectricResult.UNITS)
    for total, unit in (("charge", "C/m"), ("reaction_force", "N/m"), ("stored_energy", "J/m")):
        with pytest.raises(AttributeError, match="per metre of depth") as info:
            getattr(result, total)
        assert f"'{total}_per_depth', in {unit}" in str(info.value)
    for value in (result.displacement, result.electric_potential, result.edges, result.stress, result.stress_zz,
                  result.electric_flux_density, result.reaction_force_per_depth):
        assert isinstance(value, np.ndarray) and not value.flags.writeable
    for field in dataclasses.fields(result):
        with pytest.raises(dataclasses.FrozenInstanceError):
            setattr(result, field.name, getattr(result, field.name))
