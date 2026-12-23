# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor small-signal analysis: the refusals of its inputs (gate S14 of its pre-registration).

The gates and thresholds were registered before the code; they are not changed here. Complex values are published
in exp(-i omega t), so the admittance is Y = G - i omega C and a capacitance is positive when Im Y_kk < 0.
"""
import numpy as np
import pytest
from scipy.constants import e

from galerkin.mesh import rectangle_mesh
from galerkin.semiconductor import solve_drift_diffusion

T = 300.0
SILICON_LIKE = dict(relative_permittivity=11.7, temperature=T, electron_mobility=0.14, hole_mobility=0.045)


@pytest.fixture
def bar():
    return rectangle_mesh(1e-6, 0.5e-6, 4, 2)


def _solve(mesh, **overrides):
    inputs = dict(intrinsic_carrier_concentration=1e16, donor_concentration=1e22,
                  ohmic_contacts={"left": 0.0, "right": 0.0}, **SILICON_LIKE)
    inputs.update(overrides)
    return solve_drift_diffusion(mesh, **inputs)


# ---- S14: refusals ----------------------------------------------------------------------------------------

@pytest.mark.parametrize("frequencies, pattern", [
    (0.0, "frequencies must be positive"),
    (-1e6, "frequencies must be positive"),
    ([1e6, 0.0], "frequencies must be positive"),
    (np.nan, "finite real scalar"),
    (np.inf, "finite real scalar"),
    ([1e6, np.inf], "finite real scalar"),
    ([], "nonempty 1D sequence"),
    ([[1e6]], "nonempty 1D sequence"),
])
def test_s14_frequencies_must_be_positive_and_finite(bar, frequencies, pattern):
    with pytest.raises(ValueError, match=pattern):
        _solve(bar, frequencies=frequencies)


@pytest.mark.parametrize("contacts, pattern", [
    (["nowhere"], r"\['nowhere'\] are not contacts; the contacts are \['left', 'right'\]"),
    (["left", "left"], "listed twice"),
    ([], "nonempty sequence of contact tags"),
    ("left", "nonempty sequence of contact tags"),
])
def test_s14_unknown_or_repeated_small_signal_contacts_are_refused(bar, contacts, pattern):
    with pytest.raises(ValueError, match=pattern):
        _solve(bar, frequencies=1e6, small_signal_contacts=contacts)


def test_s14_small_signal_contacts_need_frequencies(bar):
    with pytest.raises(ValueError, match="small_signal_contacts needs frequencies"):
        _solve(bar, small_signal_contacts=["left"])


def test_s14_text_frequencies_raise_type_error(bar):
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(bar, frequencies="1 MHz")
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(bar, frequencies=[1e6, "2 MHz"])


def test_s14_live_frequencies_raise_type_error(bar):
    import torch
    with pytest.raises(TypeError, match="would cut the derivative"):
        _solve(bar, frequencies=torch.tensor(1e6, dtype=torch.float64, requires_grad=True))


def test_without_frequencies_the_steady_solve_is_unchanged(bar):
    """No frequencies: the same steady result as before the small-signal inputs existed (no analysis runs)."""
    result = _solve(bar, ohmic_contacts={"left": 0.1, "right": 0.0})[0]
    n0 = 1e22 / 2 + np.hypot(1e22 / 2, 1e16)
    expected = e * (0.14 * n0 + 0.045 * 1e32 / n0) * 0.1 * 0.5e-6 / 1e-6
    assert result.inward_current_per_depth["left"] == pytest.approx(expected, rel=1e-10, abs=0.0)
