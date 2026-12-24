# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Circle vertices and projections are the same bits on every platform.

libm's sin, cos and hypot differ in the last bit between C libraries: Windows gave
sin(pi/4) one ulp above Linux, the vertex of a 32-gon hole moved by one ulp and the
plane mesh around it differed from the eleventh node on. Circle now computes them with
integer arithmetic and rounds once, correctly, to binary64. The references here come
from the decimal module and fractions (pure Python, the same on every platform), so these
tests pass on a platform only if its Circle gives the correctly rounded bits.
"""
from decimal import Decimal, localcontext
from fractions import Fraction
import math

import numpy as np
import pytest

from meshine import Circle
from meshine.geometry import _distance, _sin_cos


def _reference_sin_cos(angle: float) -> tuple[float, float]:
    """Correctly rounded (sin, cos) of a double, from 90-digit Taylor sums."""
    with localcontext() as ctx:
        ctx.prec = 90
        x = Decimal(angle)
        sums = []
        for start, k0 in ((x, 1), (Decimal(1), 0)):
            total, term, k = Decimal(0), start, k0
            while abs(term) > Decimal(10) ** -85:
                total += term
                term = -term * x * x / ((k + 1) * (k + 2))
                k += 2
            sums.append(total)
    return float(Fraction(sums[0])), float(Fraction(sums[1]))


def _reference_distance(dx: float, dy: float) -> float:
    with localcontext() as ctx:
        ctx.prec = 90
        return float(Fraction((Decimal(dx) ** 2 + Decimal(dy) ** 2).sqrt()))


@pytest.mark.parametrize("n", [8, 12, 16, 24, 31, 32, 39, 40, 48, 64, 100, 128, 360])
def test_vertex_sines_and_cosines_are_correctly_rounded(n):
    for t in np.linspace(0, 2 * np.pi, n, endpoint=False):
        assert _sin_cos(float(t)) == _reference_sin_cos(float(t))


def test_the_vertex_that_differed_on_windows():
    """The 32-gon hole of SIPI's plane-pair driver: vertex 4, at the double nearest pi/4,
    has the correctly rounded sine (Windows' libm gave 0x1.6a09e667f3bcdp-1)."""
    vertices = Circle((0.075, 0.02), 0.005, n=32).vertices()
    assert float(np.sin(np.linspace(0, 2 * np.pi, 32, endpoint=False)[4])).hex() in (
        "0x1.6a09e667f3bccp-1", "0x1.6a09e667f3bcdp-1")          # libm: either, by platform
    assert _sin_cos(np.pi / 4)[0].hex() == "0x1.6a09e667f3bccp-1"
    assert vertices[4, 1].hex() == (0.02 + 0.005 * float.fromhex("0x1.6a09e667f3bccp-1")).hex()
    assert vertices[0].tolist() == [0.08, 0.02]


def test_vertices_are_the_circle_points_at_the_linspace_angles():
    circle = Circle((1.5, -2.0), 0.25, n=24)
    theta = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    unit = np.array([_reference_sin_cos(float(t))[::-1] for t in theta])
    assert np.array_equal(circle.vertices(), circle.center + circle.radius * unit)


def test_angles_outside_the_first_turn_and_negative_ones():
    for t in (-0.1, -3.0, 7.0, 100.0, 1e-9, -1e-9, 0.0):
        assert _sin_cos(t) == _reference_sin_cos(t)


def test_distances_are_correctly_rounded():
    rng = np.random.default_rng(7)
    for _ in range(3000):
        dx, dy = rng.normal(size=2) * 10.0 ** rng.integers(-12, 4)
        assert _distance(float(dx), float(dy)) == _reference_distance(float(dx), float(dy))
    assert _distance(3.0, -4.0) == 5.0 and _distance(0.0, -2.0) == 2.0 and _distance(0.0, 0.0) == 0.0
    assert _distance(3e-310, 4e-310) == 5e-310          # no underflow, as with hypot
    assert _distance(3e300, 4e300) == 5e300             # no overflow


def test_projection_lands_on_the_circle():
    circle = Circle((0.075, 0.02), 0.005, n=32)
    rng = np.random.default_rng(3)
    for _ in range(500):
        p = circle.center + rng.normal(size=2) * 0.006
        q = circle.project(p)
        assert math.isclose(math.hypot(*(q - circle.center)), circle.radius, rel_tol=1e-14)   # center + d rounds at the scale of the center
        d = p - circle.center
        assert np.array_equal(q, circle.center + d * (circle.radius / _reference_distance(*d)))
    assert circle.project(circle.center).tolist() == [0.08, 0.02]


#: SHA-256 of Circle((0, 0), 1, n).vertices() as little-endian float64, fixed on 2026-12-24
#: from this implementation, whose values the decimal references above check. A platform
#: whose vertices differ in one bit fails here.
FIXED_VERTEX_SHA256 = {
    8: "f3283f3333c01cf66c037e1298acb3625f35f1ff66b126a9823bf16ac0df5ece",
    12: "355a9e4d7665fb6783f800d254f8103bc6e77c13bc3b7b867ea7646b79a581d5",
    32: "41ce81b48cc6f27a96112c808a1eaf809ae50a03d0a4725ed4be3cf9e45e1c5d",
    39: "dce6484e443705b2ce41d6b8dbf9d9ba3c338aa8c35af51c9d7a95c6cdb840fc",
    64: "197483b9448cf442a0412e967124f197ce7a03c56dcd1d6334f3b9a7df17035b",
    128: "7d6b66e8e8077bec941d31085b6302b8276d10ebd5986a657f4c725d642fde99",
}


@pytest.mark.parametrize("n", sorted(FIXED_VERTEX_SHA256))
def test_vertices_have_fixed_bits(n):
    import hashlib
    vertices = np.ascontiguousarray(Circle((0.0, 0.0), 1.0, n=n).vertices(), dtype="<f8")
    assert hashlib.sha256(vertices.tobytes()).hexdigest() == FIXED_VERTEX_SHA256[n]


def test_the_octagon_bit_for_bit():
    expected = [("0x1.0000000000000p+0", "0x0.0p+0"), ("0x1.6a09e667f3bcdp-1", "0x1.6a09e667f3bccp-1"),
                ("0x1.1a62633145c07p-54", "0x1.0000000000000p+0"), ("-0x1.6a09e667f3bccp-1", "0x1.6a09e667f3bcdp-1"),
                ("-0x1.0000000000000p+0", "0x1.1a62633145c07p-53"), ("-0x1.6a09e667f3bcep-1", "-0x1.6a09e667f3bccp-1"),
                ("-0x1.a79394c9e8a0ap-53", "-0x1.0000000000000p+0"), ("0x1.6a09e667f3bcbp-1", "-0x1.6a09e667f3bcep-1")]
    vertices = Circle((0.0, 0.0), 1.0, n=8).vertices()
    assert [(float(x).hex(), float(y).hex()) for x, y in vertices] == expected
