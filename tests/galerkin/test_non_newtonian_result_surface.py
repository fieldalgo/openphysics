# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Check P3-11 of the galerkin step for galerkin.non_newtonian's result: the result surface.

Every field is a registry name with a ``result`` place or a structural name; ``.units`` maps exactly the
registry-named fields to their canonical units; the result is planar (per metre of depth); it is frozen and its
arrays are read-only. Also: the shapes of the point fields and their consistency (equivalent_stress = mu gamma).
"""
import dataclasses

import numpy as np
import pytest

import api_scan
import non_newtonian_cases as nc
from galerkin.non_newtonian import Bingham, NonNewtonianFlowResult, solve_non_newtonian_flow

STRUCTURAL = {"mesh", "edges", "quadrature_points", "yielded", "newton_residuals", "continuation", "rounding_level"}


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.fixture(scope="module")
def result():
    mesh = nc.channel_mesh(8)
    prescribed, traction = nc.channel_conditions()
    return solve_non_newtonian_flow(mesh, viscosity_model=Bingham(plastic_viscosity=1.0, yield_stress=1.0,
                                                                  regularization_time=100.0),
                                    mass_density=0.0, prescribed_velocity=prescribed, traction=traction)


def test_fields_are_registry_or_structural_names_and_units_are_canonical(rules):
    names = [f.name for f in dataclasses.fields(NonNewtonianFlowResult)]
    registry = []
    for name in names:
        structural = api_scan.structural_entry(name, NonNewtonianFlowResult.__module__, rules)
        quantity = rules.registry.get(name)
        assert structural is not None or quantity is not None, name
        if structural is None:
            assert "result" in quantity[0], f"{name} has no result place"
            registry.append(name)
    assert {n for n in names if n not in registry} == STRUCTURAL
    assert set(NonNewtonianFlowResult.UNITS) == set(registry)
    for name, unit in NonNewtonianFlowResult.UNITS.items():
        assert unit == rules.registry[name][1], (name, unit)
    assert NonNewtonianFlowResult.BASIS == "planar" and NonNewtonianFlowResult.coordinate_system == "cartesian"


def test_the_result_is_frozen_read_only_and_consistent(result):
    t = len(result.mesh.triangles)
    assert result.quadrature_points.shape == (t, 36, 2)
    for name in ("shear_rate", "dynamic_viscosity", "equivalent_stress", "yielded"):
        assert getattr(result, name).shape == (t, 36), name
    for name in ("velocity", "pressure", "quadrature_points", "shear_rate", "dynamic_viscosity", "equivalent_stress",
                 "yielded"):
        assert not getattr(result, name).flags.writeable, name
    with pytest.raises(dataclasses.FrozenInstanceError):
        result.pressure = None
    assert np.allclose(result.equivalent_stress, result.dynamic_viscosity * result.shear_rate, rtol=1e-15, atol=0.0)
    assert result.yielded.dtype == bool and result.yielded.any() and not result.yielded.all()
    assert result.iteration_count == len(result.newton_residuals) and result.continuation
    assert dict(result.units) == dict(NonNewtonianFlowResult.UNITS)
