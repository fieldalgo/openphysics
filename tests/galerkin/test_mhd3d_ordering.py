"""The direct solve of galerkin.mhd3d without pivoting: against the one with pivoting, its residual test and refusal.

Lab study openphysics-galerkin-mhd3d-large: its scripts ran every registered case, Hartmann number 100 there only.
"""
import warnings

import mhd_cases as cases
import numpy as np
import pytest

from galerkin import _mhd_common, _mhd_ordering
from galerkin.mhd3d import MhdFactorizationWarning, MhdLayerWarning, solve_mhd_flow_3d

STILL = (0.0, 0.0, 0.0)


def lid(p):
    return np.column_stack([256*np.prod((p[:, :2]*(1-p[:, :2]))**2, axis=1), 0*p[:, 0], 0*p[:, 0]])


def cavity(cells=2, **change):
    arguments = {**dict(mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
                        magnetic_flux_density=(6.0, 8.0, 10.0),
                        prescribed_velocity={**dict.fromkeys(cases.FACES, STILL), "z1": lid}), **change}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", MhdLayerWarning)
        return solve_mhd_flow_3d(cases.cube(cells), **arguments)


def pivoting(monkeypatch):
    real = _mhd_ordering.Ordering.__init__

    def start(self, nodes):
        real(self, nodes)
        self.used = _mhd_ordering.PIVOTING
    monkeypatch.setattr(_mhd_ordering.Ordering, "__init__", start)


def assert_same(one, two):
    for name in ("velocity", "pressure", "current_density", "electric_potential"):
        a, b = getattr(one, name), getattr(two, name)
        assert np.abs(a-b).max() <= 1e-10*np.abs(b).max(), name
    assert one.wall_joule_power == pytest.approx(two.wall_joule_power, rel=1e-9, abs=1e-12)


@pytest.mark.parametrize("change", [
    dict(cells=3), dict(mass_density=100.0), dict(floating_electrodes=(("x0",), ("x1",)), wall_sheet_conductance={"y0": 1.0}),
    dict(prescribed_electric_potential={"x0": 1.0, "x1": 0.0})])
def test_g1_the_order_changes_nothing(monkeypatch, change):
    with warnings.catch_warnings():
        warnings.simplefilter("error", MhdFactorizationWarning)
        flow = cavity(**change)
        pivoting(monkeypatch)
        other = cavity(**change)
    assert (flow.factorization, other.factorization) == ("nested dissection", "partial pivoting")
    assert_same(flow, other)


def bad_pivot(monkeypatch, fault):
    """Factor another matrix: one pivot nearly zero, or exactly zero."""
    real = _mhd_ordering.splu

    def splu(matrix, **options):
        matrix = matrix.tolil()
        if fault == "zero":
            matrix[0, :], matrix[:, 0] = 0.0, 0.0
        else:
            matrix[0, 0] = 1e-14
        return real(matrix.tocsc(), **options)
    monkeypatch.setattr(_mhd_ordering, "splu", splu)


@pytest.mark.parametrize("fault", ["tiny", "zero"])
def test_a_bad_pivot_is_seen_and_the_pivoting_solve_answers(monkeypatch, fault):
    exact = cavity(mass_density=1.0)
    bad_pivot(monkeypatch, fault)
    with pytest.warns(MhdFactorizationWarning, match="partial pivoting gave this result") as seen:
        flow = cavity(mass_density=1.0)
    residual = [w.message.residual for w in seen if isinstance(w.message, MhdFactorizationWarning)]
    assert len(residual) == 1 and (residual[0] is None if fault == "zero" else residual[0] > _mhd_ordering.RESIDUAL)
    assert flow.factorization == "partial pivoting"
    assert_same(flow, exact)


def test_a_bad_pivot_above_the_size_of_the_pivoting_solve_is_refused(monkeypatch):
    bad_pivot(monkeypatch, "tiny")
    monkeypatch.setattr(_mhd_common, "PIVOTING_LIMIT", 100)
    with pytest.raises(ValueError, match=r"limit 1e-13.*more than 100"):
        cavity()


def test_one_order_serves_all_steps_and_has_every_unknown_once(monkeypatch):
    orders = []
    real = _mhd_ordering.elimination_order
    monkeypatch.setattr(_mhd_ordering, "elimination_order", lambda *a: orders.append(real(*a)) or orders[-1])
    assert cavity(mass_density=1.0).iteration_count > 1
    (order,) = orders
    assert np.array_equal(np.sort(order), np.arange(len(order)))


@pytest.mark.parametrize("fault", ["pressures not last", "order not undone"])
def test_a_wrong_order_does_not_pass_the_residual_test(monkeypatch, fault):
    exact = cavity()
    if fault == "pressures not last":
        real = _mhd_ordering.elimination_order
        monkeypatch.setattr(_mhd_ordering, "elimination_order", lambda system, places, pressure: real(
            system, places, np.zeros_like(pressure)))
    else:
        real = _mhd_ordering.Ordering.factor

        def factor(self, *a):
            solve = real(self, *a)
            return lambda right: solve(right)[self._order]
        monkeypatch.setattr(_mhd_ordering.Ordering, "factor", factor)
    with pytest.warns(MhdFactorizationWarning):
        flow = cavity()
    assert flow.factorization == "partial pivoting"
    assert_same(flow, exact)


def test_dissection_fills_less_than_the_order_of_superlu(monkeypatch):
    fills = {}
    for module, name in ((_mhd_ordering, "dissection"), (_mhd_common, "superlu")):
        def splu(*a, real=module.splu, name=name, **k):
            factor = real(*a, **k)
            fills[name] = factor.nnz
            return factor
        monkeypatch.setattr(module, "splu", splu)
    cavity(3)
    pivoting(monkeypatch)
    cavity(3)
    assert fills["dissection"] < 0.7*fills["superlu"]
