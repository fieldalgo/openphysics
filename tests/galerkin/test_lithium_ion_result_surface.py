# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check P3-11 for galerkin.lithium_ion's result: every field is a registry name with a ``result`` place or a
structural name; ``.units`` maps exactly the registry-named fields to their canonical units; the result is frozen and
its arrays are read-only."""
import dataclasses
import warnings

import numpy as np
import pytest

import api_scan
import lithium_ion_cases as lc
from galerkin.lithium_ion import LithiumIonDischargeResult


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.fixture(scope="module")
def result():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return lc.run(times=[0.0, 1.0, 2.0])


def test_fields_are_registry_or_structural_names_and_units_are_canonical(rules):
    names = [f.name for f in dataclasses.fields(LithiumIonDischargeResult)]
    registry = []
    for name in names:
        structural = api_scan.structural_entry(name, LithiumIonDischargeResult.__module__, rules)
        quantity = rules.registry.get(name)
        assert structural is not None or quantity is not None, name
        if structural is None:
            assert "result" in quantity[0], f"{name} has no result place"
            registry.append(name)
    assert set(LithiumIonDischargeResult.UNITS) == set(registry)
    for name, unit in LithiumIonDischargeResult.UNITS.items():
        assert unit == rules.registry[name][1], (name, unit)


def test_the_result_is_frozen_and_read_only(result):
    assert type(result) is LithiumIonDischargeResult and dict(result.units) == dict(LithiumIonDischargeResult.UNITS)
    for value in (result.time, result.cell_voltage, result.concentration, result.electrode_potential,
                  result.particle_concentration["positive"], result.lithium_amount_per_area["total"]):
        assert isinstance(value, np.ndarray) and not value.flags.writeable
    for field in dataclasses.fields(result):
        with pytest.raises(dataclasses.FrozenInstanceError):
            setattr(result, field.name, getattr(result, field.name))
