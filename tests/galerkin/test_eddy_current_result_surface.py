# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check P3-11 of the galerkin step for the eddy-current results: the result surface.

EddyCurrentResult and ImpedanceMatrix: every field is a registry name with a ``result``
place or a structural name (Appendix A); ``.units`` maps exactly the registry-named fields to
the registry's canonical units; the results are planar, so the loss and energy are
``_per_depth`` and asking for the total's name raises AttributeError that says why; both
are frozen.
"""
import dataclasses

import numpy as np
import pytest

import api_scan
import eddy_current_cases as cases
from galerkin.eddy_current import EddyCurrentResult, ImpedanceMatrix, impedance_matrix, solve_eddy_current

STRUCTURAL = {EddyCurrentResult: {"mesh"}, ImpedanceMatrix: {"conductors"}}


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.fixture(scope="module")
def setup():
    mesh = cases.coax_mesh(1e-3, 3e-3, 3.5e-3, 1e-3, 0)
    return mesh, dict(frequency=cases.frequency_for(1e-3), electrical_conductivity=cases.SIGMA,
                      conductors={"inner": "inner", "outer": "outer_conductor"}, ground="outer")


@pytest.mark.parametrize("cls", [EddyCurrentResult, ImpedanceMatrix])
def test_fields_are_registry_or_structural_names_and_units_are_canonical(rules, cls):
    names = [f.name for f in dataclasses.fields(cls)]
    registry = []
    for name in names:
        structural = api_scan.structural_entry(name, cls.__module__, rules)
        quantity = rules.registry.get(name)
        assert structural is not None or quantity is not None, name
        if structural is None:
            assert "result" in quantity[0], f"{name} has no result place"
            registry.append(name)
    assert {n for n in names if n not in registry} == STRUCTURAL[cls]
    assert set(cls.UNITS) == set(registry)
    for name, unit in cls.UNITS.items():
        assert unit == rules.registry[name][1], (name, unit)
    assert cls.BASIS == "planar"


def test_the_solvers_return_the_classes_with_units(setup):
    mesh, arguments = setup
    result = solve_eddy_current(mesh, current={"inner": 1.0}, **arguments)
    matrix = impedance_matrix(mesh, **arguments)
    assert type(result) is EddyCurrentResult and type(matrix) is ImpedanceMatrix
    assert dict(result.units) == dict(EddyCurrentResult.UNITS)
    assert dict(matrix.units) == dict(ImpedanceMatrix.UNITS)
    assert matrix.conductors == ("inner",)
    for total, unit in (("joule_power", "W/m"), ("magnetic_energy", "J/m")):
        with pytest.raises(AttributeError, match="per metre of depth") as info:
            getattr(result, total)
        assert f"'{total}_per_depth', in {unit}" in str(info.value)
    for value in (result.magnetic_vector_potential, result.current_density, matrix.impedance_per_length,
                  matrix.resistance_per_length, matrix.frequency):
        assert isinstance(value, np.ndarray) and not value.flags.writeable
    for obj in (result, matrix):
        for field in dataclasses.fields(obj):
            with pytest.raises(dataclasses.FrozenInstanceError):
                setattr(obj, field.name, getattr(obj, field.name))
