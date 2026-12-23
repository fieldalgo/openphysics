# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The partial-pivoting fallback of the symmetric-mode factor (galerkin._maxwell3d_pml.symmetric_factor).

Registered before the change (2026-12-19). maxwell3d (order 2, or a PML) and radiation3d (a PML) factor in
SuperLU's symmetric mode with diagonal pivots preferred. The factor is accepted when SuperLU raises nothing,
no pivot is at rounding level of the largest, and the backward error of a check solve is <= 1e-10 (measured
8e-16 to 6e-15); otherwise the matrix is factored again with partial pivoting. The platform failure (an exact
zero pivot on macOS on a similar path) is not reproducible on Linux, so it is injected: P2 no fallback on the
cases below, P3 an exact zero pivot, P4 a failed check solve, P5 both factors failing. P3 and P4 agree with
the uninjected run to 1e-10 relative. The fallbacks of the second-order and radiation cases are slow.
"""
import numpy as np
import pytest

from galerkin import _maxwell3d_pml
from galerkin.maxwell3d import solve_time_harmonic_electric_field_3d

import test_maxwell3d_pml as waveguide
import test_radiation3d_pml as radiation

_REAL_SPLU = _maxwell3d_pml._splu


def _symmetric(kwargs):
    return bool(kwargs.get("options", {}).get("SymmetricMode"))


class _Spy:
    """Records each factor call as "symmetric" or "pivoting"; ``fail`` maps a kind to an injected failure."""

    def __init__(self, fail=()):
        self.calls, self.fail = [], dict(fail)

    def __call__(self, matrix, **kwargs):
        kind = "symmetric" if _symmetric(kwargs) else "pivoting"
        self.calls.append(kind)
        action = self.fail.get(kind)
        if action == "zero pivot":
            raise RuntimeError("Factor is exactly singular")
        lu = _REAL_SPLU(matrix, **kwargs)
        return _Perturbed(lu) if action == "residual" else lu


class _Perturbed:
    """A factor whose solves are wrong by a relative 1e-6 (pivots unchanged)."""

    def __init__(self, lu):
        self.lu, self.U = lu, lu.U

    def solve(self, b, trans="N"):
        return self.lu.solve(b, trans=trans) * (1.0 + 1e-6)


def _s11(order, m):
    res = solve_time_harmonic_electric_field_3d(waveguide.mesh(m), frequency=waveguide.F, relative_permittivity=1.0,
                                                port_faces=["z0"], driven_port="z0", pml=waveguide.layer(1e-3),
                                                element_order=order)
    return complex(res.scattering_parameter[0])


def _input_power():
    # uncached: an injected run must not reach the cache test_radiation3d_pml reads
    return float(radiation.solve.__wrapped__(0.8, 0.1)[1].input_power)


CASES = {"maxwell3d P1+PML m=6": lambda: _s11(1, 6), "maxwell3d P2+PML m=3": lambda: _s11(2, 3),
         "radiation3d PML 0.8 m": _input_power}


@pytest.fixture(scope="module")
def reference():
    return {name: run() for name, run in CASES.items()}


@pytest.mark.parametrize("name", CASES)
def test_p2_no_fallback_without_a_failure(name, reference, monkeypatch):
    spy = _Spy()
    monkeypatch.setattr(_maxwell3d_pml, "_splu", spy)
    assert CASES[name]() == reference[name]
    assert spy.calls == ["symmetric"]


# the second-order and radiation fallbacks factor with partial pivoting for 18 to 53 s each: slow tier
SLOW = {"maxwell3d P2+PML m=3", "radiation3d PML 0.8 m"}


@pytest.mark.parametrize("failure", ["zero pivot", "residual"])
@pytest.mark.parametrize("name", [pytest.param(n, marks=pytest.mark.slow) if n in SLOW else n for n in CASES])
def test_p3_p4_an_injected_failure_falls_back_to_partial_pivoting(name, failure, reference, monkeypatch):
    spy = _Spy({"symmetric": failure})
    monkeypatch.setattr(_maxwell3d_pml, "_splu", spy)
    value = CASES[name]()
    assert spy.calls == ["symmetric", "pivoting"]
    error = abs(value - reference[name]) / abs(reference[name])
    print(f"{name}, {failure}: relative difference {error:.1e}")
    assert error <= 1e-10


def test_an_accepted_second_order_factor_refines_its_solves_once():
    """A step of refinement squares the relative error of a wrong factor; the factor itself keeps its error."""
    import scipy.sparse as sp
    from galerkin.core.dissection import OrderedFactor
    n = 60
    a = sp.random(n, n, density=0.1, random_state=1) + sp.random(n, n, density=0.1, random_state=2) * 1j
    a = (a + a.T + 10 * sp.eye(n)).tocsc()
    points = np.random.default_rng(3).random((n, 3))
    assert _maxwell3d_pml.symmetric_factor(a, points).refined is None                   # first order: as it was
    assert _maxwell3d_pml.symmetric_factor(a, points, np.arange(n) // 2).refined is a
    order, x = np.arange(n)[::-1], np.exp(1j * np.arange(n))
    wrong = _Perturbed(_REAL_SPLU(a[order][:, order].tocsc()))
    for trans, matrix in (("N", a), ("T", a.T), ("H", a.conj().T)):
        plain, refined = (OrderedFactor(wrong, order, m).solve(matrix @ x, trans) for m in (None, a))
        assert 0.9e-6 < np.abs(plain - x).max() < 1.1e-6
        assert np.abs(refined - x).max() < 1e-11
    both = OrderedFactor(wrong, order, a).solve(a @ np.stack([x, 2 * x], axis=1))
    assert np.abs(both - np.stack([x, 2 * x], axis=1)).max() < 1e-11


def test_p5_both_factors_failing_is_the_resonance_refusal(monkeypatch):
    spy = _Spy({"symmetric": "zero pivot", "pivoting": "zero pivot"})
    monkeypatch.setattr(_maxwell3d_pml, "_splu", spy)
    with pytest.raises(ValueError, match="singular Maxwell system"):
        _s11(1, 6)
    with pytest.raises(ValueError, match="singular Maxwell system"):
        _input_power()


def test_the_check_solve_measures_a_backward_error():
    """The check reads ~1e-6 on a factor wrong by 1e-6 and rounding level on the exact factor."""
    import scipy.sparse as sp
    a = sp.random(60, 60, density=0.1, random_state=1) + sp.random(60, 60, density=0.1, random_state=2) * 1j
    a = (a + a.T + 10 * sp.eye(60)).tocsc()
    lu = _REAL_SPLU(a)
    assert _maxwell3d_pml._backward_error(a, lu) < 1e-14
    assert 1e-7 < _maxwell3d_pml._backward_error(a, _Perturbed(lu)) < 1e-5
