# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Very thin plates and shells: rounding does not move the answer, or the solve is refused.

The reference needs no extended precision. Once the shear deformation is negligible the deflection under one load goes with
1/h^3, so h^3 w of a very thin plate must be that of a moderately thin one on the same mesh, to about (h/L)^2 of the latter."""
from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest
from galerkin import _plate_common as common
from galerkin import laminated_plate, mindlin_plate, shell
from galerkin.laminated_plate import OrthotropicPly, solve_laminated_plate
from galerkin.mesh import parametric_shell_mesh, rectangle_mesh
from galerkin.mindlin_plate import solve_mindlin_plate
from galerkin.shell import planar_shell_mesh, solve_laminated_shell, solve_shell

SIDES = ("left", "right", "bottom", "top")
#: axes of a tilted plane: along the plate, across it, its normal
TURN = np.array([[2.0, -1.0, 2.0], [2.0, 2.0, -1.0], [-1.0, 2.0, 2.0]]) / 3.0
STEEL = dict(youngs_modulus=2e11, poisson_ratio=0.3)


def plies(h):
    ply = dict(thickness=h / 2, youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9))
    return [OrthotropicPly(rotation=0.0, **ply), OrthotropicPly(rotation=np.pi / 2, **ply)]


def solve(kind, length, ratio, n):
    h, mesh = ratio * length, rectangle_mesh(length, length, n, n)
    clamped = {"left": "clamped"}
    if kind == "cantilever plate":
        return solve_mindlin_plate(mesh, thickness=h, gauge_pressure=-1e3, supports=clamped, **STEEL)
    if kind == "simply supported [0/90]":
        return solve_laminated_plate(mesh, layers=plies(h), gauge_pressure=-1e3, supports=dict.fromkeys(SIDES, "simply_supported"),
                                     membrane_supports=dict.fromkeys(SIDES, "tangential"))
    tilted = planar_shell_mesh(mesh, orientation=TURN)
    load = dict(traction=tuple(1e3 * TURN[:, 2]), held=clamped)
    if kind == "tilted shell":
        return solve_shell(tilted, thickness=h, **load, **STEEL)
    return solve_laminated_shell(tilted, layers=plies(h), material_axis=tuple(TURN[:, 0]), **load)


def scaled(kind, length, ratio, n):
    """(h^3 w / L^4 up to a constant, the result)."""
    r = solve(kind, length, ratio, n)
    w = r.deflection if hasattr(r, "deflection") else r.displacement[:(n + 1) ** 2] @ TURN[:, 2]
    return w / length * ratio ** 3, r


def differ(a, b):
    return np.abs(a - b).max() / np.abs(b).max()


# the first five are those of the independent review: 12 % and 13 % wrong, 9 % wrong, right to 7e-5, and refused
@pytest.mark.parametrize("kind, length, ratio, n", [
    ("cantilever plate", 1e-6, 5e-7, 32), ("cantilever plate", 1e-6, 4e-7, 16), ("cantilever plate", 1e-6, 3e-7, 16),
    ("simply supported [0/90]", 1.0, 1e-7, 16), ("cantilever plate", 1.0, 2e-6, 16), ("cantilever plate", 1.7, 1e-6, 32),
    ("tilted shell", 1.0, 1e-6, 16), ("tilted shell", 1e-3, 1e-6, 16), ("tilted laminated shell", 1.0, 1e-6, 16)])
def test_very_thin_plates_deflect_as_thin_ones_do(kind, length, ratio, n):
    moderate, _ = scaled(kind, 1.0, 1e-4, n)
    thin, r = scaled(kind, length, ratio, n)
    assert differ(thin, moderate) <= 1e-6
    assert 0.0 <= r.rounding_error_estimate <= 1e-10


def test_the_deflection_of_a_square_cantilever_plate():
    """w D / (q L^4) at the free edge is about 0.13 under a uniform load (Poisson's ratio 0.3); it came out as 0.144."""
    thin, _ = scaled("cantilever plate", 1e-6, 5e-7, 32)
    assert np.abs(thin).max() * 2e11 / (12 * (1 - 0.3 ** 2)) / 1e3 == pytest.approx(0.13, abs=1.5e-3)


@pytest.mark.parametrize("module, name, kind", [(mindlin_plate, "_settle", "cantilever plate"),
                                               (laminated_plate, "settle", "simply supported [0/90]"),
                                               (shell, "settle", "tilted shell")])
def test_the_first_correction_is_the_error_of_the_plain_solve(module, name, kind, monkeypatch):
    seen = {}

    def spy(solve_, rhs, residual, weight, what):
        first = solve_(rhs)
        correction = solve_(residual(first, np.zeros_like(first)))
        x, low, estimate = common.settle(solve_, rhs, residual, weight, what)
        size = np.linalg.norm(weight * x)
        seen.update(guess=np.linalg.norm(weight * correction) / size, error=np.linalg.norm(weight * (first - x)) / size)
        return x, low, estimate

    monkeypatch.setattr(module, name, spy)
    for ratio in (1e-3, 1e-4, 1e-5, 1e-6):
        solve(kind, 1.0, ratio, 8)
        assert 1e-12 < seen["error"] < 0.1
        assert 0.5 <= seen["guess"] / seen["error"] <= 2.0


@pytest.mark.parametrize("kind", ["cantilever plate", "tilted shell"])
def test_shear_forces_of_thin_plates(kind):
    """They are the difference of the rotation and the slope, about (h/L)^2 of either, and keep fewer digits."""
    one, other = (solve(kind, length, 1e-5, 16).shear_force_per_width for length in (1.0, 1e-6))
    assert differ(other * 1e6, one) <= 1e-4                                  # N/m under one pressure goes with the length


@pytest.mark.parametrize("kind, part", [("plate", 27), ("shell", 33)])
def test_forces_through_the_strains_are_those_of_the_stiffness(kind, part):
    """Every term, the drilling penalty and the coupling included, against the element stiffness that is factorized."""
    mesh = parametric_shell_mesh(lambda q: np.stack([np.cos(q[:, 1]), np.sin(q[:, 1]), q[:, 0]], 1),
                                 u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=3, ny=3)
    geo = shell.ShellGeometry(mesh)
    c, s = shell.material_rotation(geo, (0.0, 0.0, 1.0))
    a, b, d, t, _ = shell.facet_section(c, s, shell.layer_section(plies(0.1), 5 / 6))
    ke, tmap, _ = shell.laminate_element_stiffness(geo, a, b, d, t)
    u = np.random.default_rng(0).standard_normal((len(geo.tri), 33))
    if part == 27:
        u[:, 27:] = 0.0
    forces = common.strain_forces(geo, d, t, membrane=a, coupling=b, drilling=a[:, 2, 2])(u)
    turned = np.linalg.pinv(tmap)                                             # global unknowns with these local ones
    expected = np.einsum("tij,tj->ti", ke, np.einsum("tij,tj->ti", turned, u))
    assert differ(np.einsum("tai,ta->ti", tmap, forces), expected) <= 1e-12


def test_the_answer_keeps_what_does_not_fit_into_its_digits():
    """3 x = 1 with factors that are off by 1e-6 and residuals without rounding: x + low is closer to 1/3 than any double."""
    third = Fraction(1, 3)

    def residual(x, low):
        return np.array([float(1 - 3 * (Fraction(x[0]) + Fraction(low[0])))])

    x, low, _ = common.settle(lambda b: b / 3 * (1 + 1e-6), np.ones(1), residual, np.ones(1), "plate")
    assert abs(Fraction(x[0]) - third) > 1e-17
    assert abs(Fraction(x[0]) + Fraction(low[0]) - third) < 1e-18


@pytest.mark.parametrize("module, name, kind", [(mindlin_plate, "_settle", "cantilever plate"),
                                               (laminated_plate, "settle", "simply supported [0/90]"),
                                               (shell, "settle", "tilted shell")])
def test_the_solvers_use_both_parts_of_the_answer(module, name, kind, monkeypatch):
    """Moments and shear forces are small differences of the unknowns: they are lost when one part is left out."""
    whole = solve(kind, 1.0, 1e-3, 8)

    def split_answer(*args):
        x, low, estimate = common.settle(*args)
        part = 1e-6 * np.random.default_rng(0).uniform(-1.0, 1.0, x.shape) * x
        return x - part, part + low, estimate

    monkeypatch.setattr(module, name, split_answer)
    split = solve(kind, 1.0, 1e-3, 8)
    for field in ("moment_per_width", "shear_force_per_width"):
        assert differ(getattr(split, field), getattr(whole, field)) <= 1e-6, field
