# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check P3-11 of the galerkin step for the axisymmetric eddy-current results: the result surface.

AxisymmetricEddyCurrentResult and CoilImpedanceMatrix: every field is a registry name with a
``result`` place or a structural name; ``.units`` maps exactly the registry-named fields to the
canonical units; the results are axisymmetric totals, so asking for a ``_per_depth`` name raises
AttributeError that says why; both are frozen.
"""
import dataclasses

import numpy as np
import pytest

import api_scan
import eddy_current_axisymmetric_cases as cases
from galerkin.eddy_current_axisymmetric import (AxisymmetricEddyCurrentResult, CoilImpedanceMatrix,
                                                coil_impedance_matrix, solve_axisymmetric_eddy_current)

STRUCTURAL = {AxisymmetricEddyCurrentResult: {"mesh"}, CoilImpedanceMatrix: {"coils"}}


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.mark.parametrize("cls", [AxisymmetricEddyCurrentResult, CoilImpedanceMatrix])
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
    assert cls.BASIS == "axisymmetric"


def test_the_solvers_return_the_classes_with_units():
    mesh = cases.plate_mesh(1e-3, 0, thickness=1e-3, box=40e-3)
    arguments = dict(frequency=3e3, electrical_conductivity={"coil": 0.0, "plate": 3.5e7, "air": 0.0},
                     coils={"coil": ("coil", 100)}, prescribed_magnetic_vector_potential={"box": 0.0})
    result = solve_axisymmetric_eddy_current(mesh, current={"coil": 1.0}, **arguments)
    matrix = coil_impedance_matrix(mesh, **arguments)
    assert type(result) is AxisymmetricEddyCurrentResult and type(matrix) is CoilImpedanceMatrix
    assert dict(result.units) == dict(AxisymmetricEddyCurrentResult.UNITS)
    assert dict(matrix.units) == dict(CoilImpedanceMatrix.UNITS)
    assert matrix.coils == ("coil",)
    for total in ("joule_power", "magnetic_energy"):
        with pytest.raises(AttributeError, match="full revolution"):
            getattr(result, total + "_per_depth")
    for value in (result.magnetic_vector_potential, result.current_density, matrix.impedance, matrix.frequency):
        assert isinstance(value, np.ndarray) and not value.flags.writeable
    for obj in (result, matrix):
        for field in dataclasses.fields(obj):
            with pytest.raises(dataclasses.FrozenInstanceError):
                setattr(obj, field.name, getattr(obj, field.name))
