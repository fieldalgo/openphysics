# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elimination order of the 2D flow and buoyant-flow solves (galerkin._saddle_point.Elimination) against partial
pivoting. The bound of 1e-10 on the agreement was registered before any answer was compared.
"""
import warnings

import numpy as np
import pytest

import buoyant_flow_cases
import buoyant_low_mach_cases
import stokes_cases
from galerkin import _saddle_point, buoyant_flow, low_mach_buoyant_flow
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.stokes import solve_stokes

AGREEMENT = 1e-10
NEVER = 10**9


def _lid(x, y):
    return np.stack([4 * x * (1 - x), 0 * x], axis=-1)


def _flow(enclosed, density=None, n=12):
    walls = {"bottom": (0.0, 0.0), "left": (0.0, 0.0), "top": _lid, **({"right": (0.0, 0.0)} if enclosed else {})}
    case = dict(dynamic_viscosity=1.0, prescribed_velocity=walls,
                body_force_density=lambda x, y: np.stack([np.sin(3 * y), x * x], axis=-1))
    mesh = stokes_cases.box_mesh(1.0, 1.0, n, n)
    return solve_stokes(mesh, **case) if density is None else solve_navier_stokes(mesh, mass_density=density, **case)


CASES = {"open": lambda: _flow(False), "enclosed": lambda: _flow(True), "inertia": lambda: _flow(False, 50.0),
         "enclosed inertia": lambda: _flow(True, 50.0), "buoyant": lambda: buoyant_flow_cases.cavity(12, 1e5)[1],
         "buoyant beside a solid": lambda: buoyant_flow_cases.glazing(1e4)[1],
         "low Mach": lambda: buoyant_low_mach_cases.benchmark(8, 1e4)[1],
         "low Mach, two parts": lambda: _two_gas_parts()}


def _two_gas_parts():
    """Two enclosed gases beside a solid, each with its own absolute pressure as an unknown."""
    mesh, data = buoyant_low_mach_cases.glazing()
    return low_mach_buoyant_flow.solve_low_mach_buoyant_flow(mesh, **data)


def _from(monkeypatch, unknowns):
    monkeypatch.setattr(_saddle_point, "REPEATED", unknowns)
    monkeypatch.setattr(_saddle_point, "ALWAYS", unknowns)


def _fields(result):
    return {name: getattr(result, name) for name in ("velocity", "pressure", "temperature") if hasattr(result, name)}


@pytest.mark.parametrize("name", list(CASES))
def test_the_flow_agrees_with_partial_pivoting(name, monkeypatch):
    made, order = [], _saddle_point.nested_dissection
    monkeypatch.setattr(_saddle_point, "nested_dissection", lambda *a, **k: made.append(1) or order(*a, **k))
    _from(monkeypatch, NEVER)
    old = _fields(CASES[name]())
    assert not made
    _from(monkeypatch, 0)
    new = _fields(CASES[name]())
    assert made == [1]                                                 # one order for all systems of a solve
    for field, value in old.items():
        assert np.nanmax(np.abs(new[field] - value)) <= AGREEMENT * np.nanmax(np.abs(value)), field


@pytest.mark.parametrize("failure", ["singular", "wrong"])
@pytest.mark.parametrize("name", list(CASES))
def test_a_failed_factor_leaves_the_solve_to_partial_pivoting(name, failure, monkeypatch, caplog):
    _from(monkeypatch, NEVER)
    old = _fields(CASES[name]())
    tried = []
    for module in (_saddle_point, buoyant_flow, low_mach_buoyant_flow):
        def splu(matrix, _real=module.splu, **options):
            if options.get("permc_spec") != "NATURAL":
                return _real(matrix, **options)
            tried.append(1)
            if failure == "singular":
                raise RuntimeError("Factor is exactly singular")
            return _real(3.0 * matrix, **options)
        monkeypatch.setattr(module, "splu", splu)
    _from(monkeypatch, 0)
    caplog.clear()
    with warnings.catch_warnings(), caplog.at_level("INFO", logger="galerkin"):
        warnings.filterwarnings("error", "(?s).*partial pivoting")            # a right answer is not warned of
        new = _fields(CASES[name]())
    assert sum("partial pivoting" in r.getMessage() for r in caplog.records) == 1
    assert tried == [1]                                                # it is not tried again
    for field, value in old.items():
        assert np.array_equal(new[field], value, equal_nan=True), field


def _grid(across, along):
    """(the matrix that couples the neighbours of a grid, the places of its points)"""
    from scipy.sparse import eye_array, kron, diags_array
    line = lambda n: diags_array([1.0, 1.0, 1.0], offsets=[-1, 0, 1], shape=(n, n))                    # noqa: E731
    x, y = np.meshgrid(np.arange(along), np.arange(across), indexing="ij")
    return ((kron(line(along), eye_array(across)) + kron(eye_array(along), line(across))).tocsc(),
            np.column_stack([x.ravel(), y.ravel()]).astype(float))


def test_small_slender_and_single_systems_keep_their_factor():
    """The order costs more than it saves below 7,000 unknowns, below 12,000 when it is used once, and with few layers
    across."""
    def pays(across, along, solves):
        matrix, places = _grid(across, along)
        unknowns = across * along
        elimination = _saddle_point.Elimination(places, np.arange(unknowns), np.zeros(unknowns, bool))
        return [bool(elimination.pays(matrix)) for _ in range(solves)]
    assert pays(80, 87, 3) == [False, False, False]
    assert pays(80, 88, 3) == [False, True, True]
    assert pays(110, 110, 2) == [True, True]
    assert pays(30, 500, 3) == [False, True, True]
    assert pays(15, 1000, 3) == [False, False, False]
    matrix, places = _grid(110, 110)
    failed = _saddle_point.Elimination(places, np.arange(12_100), np.zeros(12_100, bool))
    failed.failed = True
    assert not failed.pays(matrix)


def test_every_block_of_a_solution_is_judged_against_its_own_terms():
    matrix = np.diag([1e12, 1e12, 1.0])
    b = np.array([1e12, 1e12, 1.0])
    from scipy.sparse import csc_array
    matrix = csc_array(matrix)
    assert _saddle_point.balanced(matrix, np.ones(3), b, (2, 1))
    wrong = np.array([1.0, 1.0, 2.0])                                  # invisible beside the first block's terms
    assert _saddle_point.balanced(matrix, wrong, b, (3,)) and not _saddle_point.balanced(matrix, wrong, b, (2, 1))
    assert not _saddle_point.balanced(matrix, np.array([1.0, np.nan, 1.0]), b, (2, 1))
