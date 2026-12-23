# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The static plate solves through the symmetric factorization: the same answers as the pivoted one, at any length, and the
balance of forces."""
from __future__ import annotations

import numpy as np
import pytest
from galerkin import _plate_common as common
from galerkin.laminated_plate import OrthotropicPly, solve_laminated_plate
from galerkin.mesh import rectangle_mesh
from galerkin.mindlin_plate import solve_mindlin_plate

KINDS = ("mindlin", "laminated")
SIDES = ("left", "right", "bottom", "top")


def solve(kind, length=1.0, ratio=1e-2, n=8, clamped=("left",)):
    """A square plate under a pressure and one vertex force; the laminate [0/90] couples bending and stretching."""
    mesh = rectangle_mesh(length, length, n, n)
    case = dict(gauge_pressure=1e3, force={(n // 2) * (n + 2): 40.0 * length ** 2}, supports={side: "clamped" for side in clamped})
    if kind == "mindlin":
        return mesh, solve_mindlin_plate(mesh, youngs_modulus=2e11, poisson_ratio=0.3, thickness=ratio * length, **case)
    ply = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9),
               thickness=ratio * length / 2)
    layers = [OrthotropicPly(rotation=0.0, **ply), OrthotropicPly(rotation=np.pi / 2, **ply)]
    return mesh, solve_laminated_plate(mesh, layers=layers, membrane_supports={side: "fixed" for side in clamped}, **case)


def shapes(result, length=1.0):
    out = [result.deflection / length, result.rotation]
    return out + ([result.displacement / length] if hasattr(result, "displacement") else [])


def differ(a, b):
    return max(np.abs(x - y).max() / np.abs(y).max() for x, y in zip(a, b))


@pytest.fixture
def pivoted(monkeypatch):
    """Counts the solves that needed pivoting."""
    original, calls = common.solve_pivoted, []

    def spy(*args):
        calls.append(args[-1])
        return original(*args)

    monkeypatch.setattr(common, "solve_pivoted", spy)
    return calls


@pytest.mark.parametrize("kind", KINDS)
def test_untrusted_or_negative_pivots_are_solved_with_pivoting(kind, pivoted, monkeypatch):
    original = common.symmetric_factor
    _, expected = solve(kind)
    assert not pivoted
    for number, replacement in enumerate((lambda *a: None, lambda *a: (original(*a)[0], 1)), start=1):
        with monkeypatch.context() as m:
            m.setattr(common, "symmetric_factor", replacement)
            _, r = solve(kind)
        assert len(pivoted) == number
        assert differ(shapes(r), shapes(expected)) <= 1e-12
        assert differ([r.reaction_force], [expected.reaction_force]) <= 1e-12


@pytest.mark.parametrize("kind", KINDS)
def test_a_fine_mesh_at_a_nanometre(kind):
    """The cases that were wrong: deflections 4 and 30 times off."""
    ratio, bound = (1e-4, 1e-4) if kind == "mindlin" else (1e-3, 1e-6)
    unit = shapes(solve(kind, ratio=ratio, n=32)[1])
    assert differ(shapes(solve(kind, 1e-9, ratio, n=32)[1], 1e-9), unit) <= bound


@pytest.mark.parametrize("ratio, bound", [(1e-2, 1e-9), (1e-3, 1e-7), (1e-4, 1e-5)])
@pytest.mark.parametrize("kind", KINDS)
def test_any_length_gives_the_same_shape(kind, ratio, bound, pivoted, monkeypatch):
    """Before the scaling, 32 x 32 cells at 1 nm were wrong by large factors without a warning, the laminate from a thickness of
    1/1000 of the length. The bounds are the rounding of the element stiffness."""
    unit = shapes(solve(kind, ratio=ratio)[1])
    for length in (1e-9, 1e-6, 1e3):
        assert differ(shapes(solve(kind, length, ratio)[1], length), unit) <= bound
    assert not pivoted
    monkeypatch.setattr(common, "symmetric_factor", lambda *a: None)
    for length in (1e-9, 1e3):
        assert differ(shapes(solve(kind, length, ratio)[1], length), unit) <= bound


@pytest.mark.parametrize("length", [1e-9, 1.0])
@pytest.mark.parametrize("kind", KINDS)
def test_a_plate_too_thin_for_double_precision_is_refused(kind, length):
    with pytest.raises(ValueError, match="plate equations are too ill-conditioned to solve in double precision"):
        solve(kind, length, ratio=1e-8)


@pytest.mark.parametrize("ratio", [1e-2, 1e-3])
@pytest.mark.parametrize("kind", KINDS)
def test_supports_balance_the_loads(kind, ratio):
    """All sides held in the deflection: every support force is at a vertex and is reported."""
    mesh, r = solve(kind, ratio=ratio, n=16, clamped=SIDES)
    scale = np.abs(r.applied_force).sum()
    assert abs(r.applied_force.sum() + r.reaction_force.sum()) <= 1e-9 * scale
    assert r.applied_force.sum() == pytest.approx(40.0 - 1e3, rel=1e-12)       # the pressure pushes towards -z
