# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol.beams: the closed forms, and the two routes to the Timoshenko frequencies against each other and against
Euler-Bernoulli in the slender limit."""
import math

import numpy as np
import pytest

from refsol.beams import cantilever_tip, frequencies, simply_supported_midspan

E, NU, RHO = 210e9, 0.3, 7850.0
G = E / (2 * (1 + NU))
B, H = 0.1, 0.2
A, I = B * H, B * H ** 3 / 12
K = 10 * (1 + NU) / (12 + 11 * NU)
SEC = dict(youngs_modulus=E, shear_modulus=G, second_moment_of_area=I, cross_section_area=A, shear_correction_factor=K)


def test_cantilever_and_simple_span_formulas():
    d, r = cantilever_tip(length=2.0, force=1e3, **SEC)
    assert d == pytest.approx(1e3 * 8 / (3 * E * I) + 1e3 * 2 / (K * G * A), rel=1e-15)
    assert r == pytest.approx(1e3 * 4 / (2 * E * I), rel=1e-15)
    m = simply_supported_midspan(length=2.0, line_force_density=1e3, **SEC)
    assert m == pytest.approx(5 * 1e3 * 16 / (384 * E * I) + 1e3 * 4 / (8 * K * G * A), rel=1e-15)


@pytest.mark.parametrize("slenderness", [3.0, 5.0, 20.0])
def test_pinned_pinned_determinant_route_equals_the_closed_form(slenderness):
    kw = dict(SEC, mass_density=RHO, length=slenderness * H, kind="pinned-pinned", mode_count=3)
    closed = frequencies(method="closed", **kw)
    det = frequencies(method="determinant", **kw)
    assert np.max(np.abs(det / closed - 1)) <= 1e-12


@pytest.mark.parametrize("kind, beta", [("pinned-pinned", np.pi * np.arange(1, 4)),
                                        ("clamped-free", np.array([1.875104068711961, 4.694091132974175,
                                                                   7.854757438237613]))])
def test_slender_limit_is_euler_bernoulli(kind, beta):
    length = 5000 * H
    f = frequencies(mass_density=RHO, length=length, kind=kind, mode_count=3,
                    method="closed" if kind == "pinned-pinned" else "determinant", **SEC)
    eb = beta ** 2 / (2 * math.pi) * math.sqrt(E * I / (RHO * A * length ** 4))
    assert np.max(np.abs(f / eb - 1)) <= 1e-6


def test_the_determinant_route_refuses_modes_beyond_the_shear_cutoff():
    """At L/h = 2 the third bending mode (9.96 kHz by the closed form) lies above the cutoff sqrt(κGA/(ρI)) of the
    second spectrum (8.15 kHz), which the determinant route does not follow."""
    kw = dict(SEC, mass_density=RHO, length=2 * H, kind="pinned-pinned", mode_count=3)
    assert frequencies(method="closed", **kw)[2] > math.sqrt(K * G * A / (RHO * I)) / (2 * math.pi)
    with pytest.raises(ValueError, match="second"):
        frequencies(method="determinant", **kw)


def test_refusals():
    with pytest.raises(ValueError, match="kind"):
        frequencies(mass_density=RHO, length=1.0, kind="clamped-clamped", mode_count=1, **SEC)
    with pytest.raises(ValueError, match="pinned-pinned only"):
        frequencies(mass_density=RHO, length=1.0, kind="clamped-free", mode_count=1, **SEC)
    with pytest.raises(ValueError, match="mode_count"):
        frequencies(mass_density=RHO, length=1.0, kind="pinned-pinned", mode_count=0, **SEC)
    with pytest.raises(TypeError):
        cantilever_tip(length="1 m", force=1.0, **SEC)
