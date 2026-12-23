# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies and buckling loads of very thin plates and shells: right, or refused.

The reference needs no extended precision. Once the shear deformation is negligible, the frequencies of a flat structure go
with its thickness h and its buckling loads with h^3, so those of a very thin one must be those of a moderately thin one on
the same mesh, to about (h/L)^2 of the latter. Curved ones are compared where the plain solve still holds."""
from __future__ import annotations

import numpy as np
import pytest
import scipy.linalg as la
import scipy.sparse as sp
from galerkin import _plate_shell_pencil as pencil
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import parametric_shell_mesh, rectangle_mesh
from galerkin.plate_shell_buckling import (
    solve_laminated_plate_buckling,
    solve_plate_buckling,
    solve_shell_buckling,
)
from galerkin.plate_shell_modes import (
    solve_laminated_plate_modes,
    solve_plate_modes,
    solve_shell_modes,
)
from galerkin.shell import planar_shell_mesh

SIDES = ("left", "right", "bottom", "top")
#: axes of a tilted plane: along the plate, across it, its normal
TURN = np.array([[2.0, -1.0, 2.0], [2.0, 2.0, -1.0], [-1.0, 2.0, 2.0]]) / 3.0
ALUMINIUM = dict(youngs_modulus=70e9, poisson_ratio=0.3)
DENSITY = 2700.0
FORCES = {"compression": (-1.0, 0.0, 0.0), "shear": (0.0, 0.0, 1.0)}


def plies(h):
    ply = dict(thickness=h / 2, youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9))
    return [OrthotropicPly(rotation=0.0, **ply), OrthotropicPly(rotation=np.pi / 2, **ply)]


def solve(kind, what, ratio, *, length=1.0, n=16):
    """The result, and its frequencies times L^2/h or its load factors times L^2/h^3."""
    h, mesh = ratio * length, rectangle_mesh(length, length, n, n)
    modes = dict(mass_density=DENSITY, mode_count=6)
    if kind == "laminate":
        common = dict(layers=plies(h), supports=dict.fromkeys(SIDES, "simply_supported"),
                      membrane_supports=dict.fromkeys(SIDES, "tangential"))
        solvers = solve_laminated_plate_modes, solve_laminated_plate_buckling
    elif kind == "tilted shell":
        common = dict(thickness=h, held={"left": "clamped"}, **ALUMINIUM)
        solvers = solve_shell_modes, solve_shell_buckling
        mesh = planar_shell_mesh(mesh, orientation=TURN)
    else:
        sides = ("left",) if kind == "cantilever" else SIDES
        common = dict(thickness=h, supports=dict.fromkeys(sides, "clamped"), **ALUMINIUM)
        solvers = solve_plate_modes, solve_plate_buckling
    if what == "frequency":
        r = solvers[0](mesh, **modes, **common)
        return r, r.frequency * length ** 2 / h
    x, y, xy = FORCES[what]
    force = np.array([[x, xy, 0.0], [xy, y, 0.0], [0.0, 0.0, 0.0]])
    force = TURN @ force @ TURN.T if kind == "tilted shell" else (x, y, xy)
    r = solvers[1](mesh, membrane_force_per_width=force, mode_count=4, **common)
    return r, r.load_factor * length ** 2 / h ** 3


def differ(a, b):
    return np.abs(a / b - 1).max()


@pytest.mark.parametrize("what", ["frequency", "compression", "shear"])
@pytest.mark.parametrize("kind", ["cantilever", "clamped", "laminate", "tilted shell"])
def test_very_thin_structures_vibrate_and_buckle_as_thin_ones_do(kind, what):
    n = 12 if what == "shear" else 8                                           # shear settles slowly
    _, moderate = solve(kind, what, 1e-4, n=n)
    for ratio in (1e-5, 1e-6) if kind == "cantilever" else (1e-6,):
        r, thin = solve(kind, what, ratio, n=n)
        assert differ(thin, moderate) <= 2e-6                                  # the shear deformation of the latter
        assert np.all(r.rounding_error_estimate <= 1e-6)


def test_aluminium_foil():
    """A clamped foil of 100 mm x 100 mm x 10 um. The plate's exact coefficient is 35.985 (Leissa)."""
    r, _ = solve("clamped", "frequency", 1e-4, length=0.1, n=24)
    h, density = 1e-5, DENSITY
    rigidity = ALUMINIUM["youngs_modulus"] * h ** 3 / (12 * (1 - 0.3 ** 2))
    coefficient = 2 * np.pi * r.frequency[0] * 0.1 ** 2 * np.sqrt(density * h / rigidity)
    assert coefficient == pytest.approx(35.985, rel=1e-2)


@pytest.mark.parametrize("kind", ["cantilever", "tilted shell"])
@pytest.mark.parametrize("what", ["frequency", "compression"])
def test_lengths(kind, what):
    one = solve(kind, what, 1e-6, n=8)[1]
    for length in (1e-9, 1e3):
        assert differ(solve(kind, what, 1e-6, length=length, n=8)[1], one) <= 1e-9


def refuse(*_):
    raise pencil.RoundingError("rounding")


def curved(what, h=2e-3, n=12):
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                                 u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=n, ny=n)
    common = dict(thickness=h, held={"left": "clamped"}, **ALUMINIUM)
    if what == "frequency":
        r = solve_shell_modes(mesh, mass_density=DENSITY, mode_count=6, **common)
        return r, r.frequency, r.mode_displacement
    r = solve_shell_buckling(mesh, membrane_force_per_width=np.diag([-1.0, 0.0, 0.0]), mode_count=4, **common)
    return r, r.load_factor, r.buckling_displacement


@pytest.mark.parametrize("what, plain", [("frequency", "lowest_frequencies"), ("compression", "lowest_load_factors")])
def test_both_ways_agree_on_a_curved_shell(what, plain, monkeypatch):
    first, value, shape = curved(what)
    monkeypatch.setattr(pencil, plain, refuse)
    second, corrected, corrected_shape = curved(what)
    assert not np.array_equal(value, corrected)
    assert differ(corrected, value) <= 1e-8
    for a, b in zip(shape, corrected_shape):
        assert min(np.abs(a - b).max(), np.abs(a + b).max()) <= 1e-6
    assert np.array_equal(first.relative_residual <= 1e-6, second.relative_residual <= 1e-6)


def test_ordinary_thickness_is_solved_as_before(monkeypatch):
    monkeypatch.setattr(pencil, "_through_strains", None)
    for what in ("frequency", "compression"):
        r, _ = solve("cantilever", what, 1e-2, n=12)
        assert np.all(r.rounding_error_estimate <= 1e-9)
        assert np.all(r.relative_residual <= 1e-6)


def test_the_strains_are_needed(monkeypatch):
    """The same iteration with the stored stiffness gives values that are wrong by more than 1e-6, or none."""
    right = [solve("cantilever", what, 3e-6)[1] for what in ("frequency", "compression")]
    monkeypatch.setattr(pencil.Model, "strain_stiffness", lambda self: lambda x: self.stiffness @ x)
    for value, what in zip(right, ("frequency", "compression")):
        try:
            assert differ(solve("cantilever", what, 3e-6)[1], value) > 1e-6
        except ValueError:
            pass


@pytest.mark.parametrize("what", ["frequency", "compression"])
def test_a_missing_pair_is_noticed(what, monkeypatch):
    """The second pair is taken out of the first answer: the count notices, and a wider block has it."""
    right = solve("cantilever", what, 1e-6)[1]
    search, calls = pencil._block, []

    def without_the_second(*args):
        value, x, bound, backward = search(*args)
        calls.append(len(value))
        if len(calls) == 1:
            value, x, bound = np.delete(value, 1), np.delete(x, 1, axis=1), np.delete(bound, 1)
        return value, x, bound, backward

    monkeypatch.setattr(pencil, "_block", without_the_second)
    assert differ(solve("cantilever", what, 1e-6)[1], right) <= 1e-9
    assert len(calls) > 1 and calls[1] > calls[0]


@pytest.mark.parametrize("what", ["frequency", "compression"])
def test_no_answer_without_a_count(what, monkeypatch):
    monkeypatch.setattr(pencil, "_count_below", lambda *_: None)
    with pytest.raises(ValueError, match="residual|cannot be confirmed"):
        solve("cantilever", what, 1e-6, n=6)


@pytest.mark.parametrize("ratio", [1e-2, 1e-4, 1e-6])
def test_wrong_pairs_do_not_pass(ratio):
    model, t = pencil.plate_model(rectangle_mesh(1.0, 1.0, 8, 8), supports={"left": "clamped"}, thickness=ratio,
                                  shear_correction_factor=5 / 6, **ALUMINIUM)
    t = float(np.mean(t))
    m = pencil.reduced(model, pencil.mass_matrix(model, t, 0.0, t ** 3 / 12))
    k = pencil.reduced(model, model.stiffness)
    scale = 1 / np.sqrt(k.diagonal())
    factor = pencil._symmetric_factor((k.multiply(scale[:, None]).multiply(scale)).tocsr(), pencil.THIN_GUIDE)[0]
    forces = model.strain_stiffness()

    def stiffness(x):
        return model.basis.T @ forces(model.basis @ x)

    def bound(x, value):
        x = x / np.sqrt(np.sum(x * stiffness(x), axis=0))
        return pencil._errors(stiffness, lambda b: scale[:, None] * factor.solve(scale[:, None] * b), stiffness(x), m @ x,
                              1.0 / value)[1]

    square, x, _, _ = pencil.frequencies(model, pencil.mass_matrix(model, t, 0.0, t ** 3 / 12), 6)
    x = np.linalg.lstsq(model.basis.toarray(), x.T, rcond=None)[0]
    assert np.all(bound(x, square) <= pencil.THIN_ACCEPTED)
    assert np.all(bound(x, 1.1 * square) > 1e-2)
    assert np.all(bound(x, 2.0 * square) > 1e-2)
    assert np.all(bound(x[:, :5] + 0.01 * x[:, 1:], square[:5]) > 1e-4)


def test_a_wrong_count_that_happens_to_agree_is_not_accepted():
    """One of the lowest pairs is left out of the list, and the stiffness that is counted with is disturbed so much that its
    pivots agree with the short list. The disturbance shows on the other pairs."""
    model, t = pencil.plate_model(rectangle_mesh(1.0, 1.0, 4, 4), supports={"left": "clamped"}, thickness=1e-2,
                                  shear_correction_factor=5 / 6, **ALUMINIUM)
    t = float(np.mean(t))
    k = pencil.reduced(model, model.stiffness).toarray()
    m = pencil.reduced(model, pencil.mass_matrix(model, t, 0.0, t ** 3 / 12)).toarray()
    scale = 1 / np.sqrt(k.diagonal())
    k, m = k * scale * scale[:, None], m * scale * scale[:, None]
    theta, x = la.eigh(m, k)
    value, x, count = 1 / theta[::-1][:12], x[:, ::-1][:, :12], 4
    assert pencil._complete(sp.csr_matrix(m), sp.csr_matrix(k), value, np.zeros(12), count)
    deceived = 0
    for seed in range(60):
        noise = np.triu(np.random.default_rng(seed).uniform(-1.0, 1.0, k.shape)) * np.abs(k)
        noise = noise + np.triu(noise, 1).T
        change = np.abs(np.sum(x[:, :8] * (noise @ x[:, :8]), axis=0)).max()
        for size in (3.0, 10.0, 100.0):
            disturbed = k + size / (2 * change) * noise
            spread = np.abs(np.sum(x * (disturbed @ x), axis=0) - 1)
            for hidden in (0, 1, count - 1):
                found, seen = np.delete(value, hidden), np.delete(spread, hidden)
                middle = found[count - 1:count + 1].mean()
                if np.count_nonzero(np.linalg.eigvalsh(disturbed - middle * m) < 0) == count:
                    deceived += 1
                    assert not pencil._complete(sp.csr_matrix(m), sp.csr_matrix(disturbed), found, seen, count)
    assert deceived >= 5


def test_the_plain_answer_is_kept_only_when_rounding_hardly_moved_it():
    """At 1e-5 the plain solve of this plate is accepted by its residual with values that rounding moved by 5e-8."""
    r, _ = solve("clamped", "shear", 1e-5, n=12)
    assert np.all(r.rounding_error_estimate <= pencil.THIN_PLAIN)


@pytest.mark.parametrize("what", ["frequency", "compression"])
def test_a_refusal_names_the_thickness(what):
    with pytest.raises(ValueError, match=r"the thickness is 1\.0e-08 of the length, beyond the limit of double precision"):
        solve("cantilever", what, 1e-8, n=12)
    with pytest.raises(ValueError, match=r"the thickness is \S+ of the length, beyond the limit"):
        solve("tilted shell", what, 1e-8, n=6)


def test_an_unsupported_structure_is_still_refused():
    with pytest.raises(ValueError):
        solve_plate_modes(rectangle_mesh(1.0, 1.0, 6, 6), thickness=1e-6, mass_density=DENSITY, supports={}, **ALUMINIUM)
