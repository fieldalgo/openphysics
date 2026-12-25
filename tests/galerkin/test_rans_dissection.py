# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elimination order of the RANS Newton systems (galerkin._saddle_point.Elimination) against partial pivoting. The
bound of 1e-8 on the agreement, the solver's own stopping residual, was registered before any answer was compared.
"""
import warnings

import numpy as np
import pytest

import rans_cases
import stokes_cases
from galerkin import _rans_common, _saddle_point, rans

FIELDS = ("velocity", "pressure", "spalart_allmaras_working_variable")
NEVER = 10**9


def _enclosed():
    """The manufactured flow with the velocity held on every wall: the mean pressure is set by the gauge."""
    return rans_cases.solve_mms("a", 6)[0]


def _outlet():
    """A channel whose natural outlet fixes the pressure."""
    inflow = {"left": lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)}
    return rans.solve_rans_spalart_allmaras_2d(
        stokes_cases.box_mesh(4.0, 1.0, 10, 8), mass_density=1.0, dynamic_viscosity=1e-2, wall_tags=("bottom", "top"),
        prescribed_velocity=inflow, prescribed_spalart_allmaras_working_variable={"left": lambda x, y: 0.12 * y * (1 - y)},
        initial_velocity=(1.0, 0.0))


def _from(monkeypatch, unknowns):
    monkeypatch.setattr(_saddle_point, "REPEATED", unknowns)
    monkeypatch.setattr(_saddle_point, "ALWAYS", unknowns)


def _solve(case):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", rans.RansExperimentalWarning)
        warnings.simplefilter("ignore", rans.RansResolutionWarning)
        return case()


@pytest.mark.parametrize("case", [_enclosed, _outlet])
def test_the_flow_agrees_with_partial_pivoting(case, monkeypatch):
    made, order = [], _saddle_point.nested_dissection
    monkeypatch.setattr(_saddle_point, "nested_dissection", lambda *a, **k: made.append(1) or order(*a, **k))
    _from(monkeypatch, NEVER)
    old = _solve(case)
    _from(monkeypatch, 0)
    new = _solve(case)
    assert made == [1]                                                 # one order for all steps
    assert new.iteration_count == old.iteration_count
    for field in FIELDS:
        value = getattr(old, field)
        assert np.max(np.abs(getattr(new, field) - value)) <= 1e-8 * np.max(np.abs(value)), field


@pytest.mark.parametrize("failure", ["singular", "wrong"])
def test_a_failed_factor_leaves_the_solve_to_partial_pivoting(failure, monkeypatch, caplog):
    _from(monkeypatch, NEVER)
    old = _solve(_enclosed)
    tried, real = [], _rans_common.splu

    def splu(matrix, **options):
        if options.get("permc_spec") != "NATURAL":
            return real(matrix, **options)
        tried.append(1)
        if failure == "singular":
            raise RuntimeError("Factor is exactly singular")
        return real(3.0 * matrix, **options)
    monkeypatch.setattr(_rans_common, "splu", splu)
    _from(monkeypatch, 0)
    caplog.clear()
    with warnings.catch_warnings(), caplog.at_level("INFO", logger="galerkin"):
        warnings.filterwarnings("error", "(?s).*partial pivoting")            # a right answer is not warned of
        new = _solve(_enclosed)
    assert sum("partial pivoting" in r.getMessage() for r in caplog.records) == 1 and tried == [1]
    for field in FIELDS:
        assert np.array_equal(getattr(new, field), getattr(old, field)), field
