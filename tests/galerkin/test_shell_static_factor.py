# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The static shell solve through the tied, positive definite factorization: the same answers as the whole matrix with
pivoting, at any length, with every kind of support, and the global balance of forces and moments."""
from __future__ import annotations

import numpy as np
import pytest
from galerkin import shell
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import parametric_shell_mesh
from galerkin.shell import constraint_rows, solve_laminated_shell, solve_shell, stiffness_matrix

STEEL = dict(youngs_modulus=2e11, poisson_ratio=0.3)
#: N/m, of the sections of ``solve`` at a length of 1 m and a thickness of 1e-2: 5/6 G h, for layers with their larger G
SHEAR_STIFFNESS = {False: 5 / 6 * 2e11 / 2.6 * 1e-2, True: 5 / 6 * 5e9 * 1e-2}


def cap(n, length=1.0):
    return parametric_shell_mesh(
        lambda q: length * np.stack([np.cos(q[:, 1]) * np.cos(q[:, 0]), np.sin(q[:, 1]) * np.cos(q[:, 0]),
                                     np.sin(q[:, 0])], 1),
        u_range=(0.0, 1.2), v_range=(0.0, np.pi / 2), nx=n, ny=n)


def moved_edge(length):
    return {"left": (lambda p: np.stack([0 * p[:, 0], 0.01 * p[:, 2], 1e-3 * length + 0.02 * p[:, 0]], 1),
                     lambda p: np.stack([0 * p[:, 0], 0 * p[:, 0] + 0.01, 0 * p[:, 0]], 1))}


def loads(case, length):
    if case == "clamped":
        return dict(traction=(0.0, 0.0, -1e3), held={"left": "clamped"})
    if case == "partly held":
        return dict(traction=(200.0, 0.0, -1e3), held={"left": ("uz", "rx"), "bottom": ("uy",), "top": ("ux", "rz")})
    return dict(force={5: (10.0 * length ** 2, 0.0, 3.0 * length ** 2)}, prescribed=moved_edge(length))


def solve(case, n=8, length=1.0, ratio=1e-2, laminated=False):
    mesh = cap(n, length)
    if laminated:
        ply = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9),
                   thickness=ratio * length / 2)
        layers = [OrthotropicPly(rotation=0.0, **ply), OrthotropicPly(rotation=np.pi / 2, **ply)]
        return mesh, solve_laminated_shell(mesh, layers=layers, material_axis=(0.0, 0.0, 1.0), **loads(case, length))
    return mesh, solve_shell(mesh, thickness=ratio * length, **STEEL, **loads(case, length))


def largest(a, b):
    return np.abs(a - b).max() / np.abs(b).max()


@pytest.fixture
def tied(monkeypatch):
    """Counts the solves by path."""
    original, paths = shell._tied_solver, []

    def spy(*args):
        out = original(*args)
        paths.append("whole" if out is None else "tied")
        return out

    monkeypatch.setattr(shell, "_tied_solver", spy)
    return paths


@pytest.mark.parametrize("laminated", [False, True])
@pytest.mark.parametrize("case", ["clamped", "partly held", "moved edge"])
def test_the_answer_is_that_of_the_whole_matrix(case, laminated, tied, monkeypatch):
    _, new = solve(case, laminated=laminated)
    assert tied == ["tied"]
    monkeypatch.setattr(shell, "_tied_solver", lambda *args: None)
    _, old = solve(case, laminated=laminated)
    for name in ("displacement", "rotation", "membrane_force_per_width", "moment_per_width", "reaction_force", "strain_energy"):
        assert largest(np.asarray(getattr(new, name)), np.asarray(getattr(old, name))) <= 1e-12, name
    # The registered 1e-12 is not met by the shear force on some processors (docs/packages/galerkin/shell.md, Validation). The shear
    # strain is what is left of rotations up to a thousand times as large: along an edge 14 terms of about the rotation times the edge
    # are added, each rounded by at most eps/2 of that, in each of the two answers.
    shear = 14 * np.finfo(float).eps * SHEAR_STIFFNESS[laminated] * np.abs(old.rotation).max()
    assert np.abs(new.shear_force_per_width - old.shear_force_per_width).max() <= shear


@pytest.mark.parametrize("laminated", [False, True])
@pytest.mark.parametrize("case", ["clamped", "moved edge"])
def test_any_length_takes_the_same_path_and_gives_the_same_shape(case, laminated, tied):
    _, unit = solve(case, laminated=laminated)
    for length in (1e-9, 1e-6, 1e3):
        _, other = solve(case, length=length, laminated=laminated)
        assert largest(other.displacement / length, unit.displacement) <= 1e-9
        assert largest(other.rotation, unit.rotation) <= 1e-9
    assert tied == ["tied"] * 4


@pytest.mark.parametrize("case", ["clamped", "partly held", "moved edge"])
def test_midpoints_follow_their_edges_and_supports_hold(case):
    mesh, r = solve(case)
    geo = shell.ShellGeometry(mesh)
    n = len(mesh.nodes)
    mean = 0.5 * (r.displacement[geo.edges[:, 0]] + r.displacement[geo.edges[:, 1]])
    gap = np.einsum("ec,ec->e", r.displacement[n:] - mean, geo.edge_normal)
    given = loads(case, 1.0)
    _, fixed, _ = constraint_rows(mesh, geo, given.get("held"), given.get("prescribed"), None)
    tied = [any(6 * (n + i) + c not in fixed for c in range(3)) for i in range(len(geo.edges))]    # not given outright
    assert np.abs(gap[tied]).max() <= 1e-12 * np.abs(r.displacement).max()
    x = np.concatenate([r.displacement, r.rotation], 1).ravel()
    assert np.array_equal(x[list(fixed)], np.fromiter(fixed.values(), float))


def support_forces(mesh, r, thickness, given):
    """Forces and moments of the supports on every held component, midpoints included, without the ties' share: from
    the public stiffness and the answer alone."""
    geo = shell.ShellGeometry(mesh)
    n = len(mesh.nodes)
    k, _ = stiffness_matrix(mesh, thickness=thickness, **STEEL)
    x = np.concatenate([r.displacement, r.rotation], 1)
    residual = np.asarray(k @ x.ravel()).reshape(-1, 6)
    residual[:n, :3] -= r.applied_force
    _, fixed, _ = constraint_rows(mesh, geo, given.get("held"), given.get("prescribed"), None)
    held = np.zeros(residual.shape, dtype=bool)
    held.ravel()[list(fixed)] = True
    for i, (a, b) in enumerate(geo.edges):                       # the tie pulls along the edge's normal
        normal, free = geo.edge_normal[i], ~held[n + i, :3]
        size = normal[free] @ normal[free]
        if size > 1e-20:
            pull = (normal[free] @ residual[n + i, :3][free]) / size * normal
            residual[n + i, :3] -= pull
            residual[a, :3] += 0.5 * pull
            residual[b, :3] += 0.5 * pull
    return geo.p2_points(), residual, held


@pytest.mark.parametrize("ratio", [1e-2, 1e-3])
@pytest.mark.parametrize("case", ["clamped", "partly held", "moved edge"])
def test_supports_balance_the_loads(case, ratio):
    mesh, r = solve(case, ratio=ratio, n=16)
    points, forces, held = support_forces(mesh, r, ratio, loads(case, 1.0))
    supports = np.where(held, forces, 0.0)
    loaded = mesh.nodes
    scale = np.abs(r.applied_force).sum()
    if case == "moved edge":                                     # the supports load the shell far more than the force
        scale = np.abs(supports[:, :3]).sum()
    total = supports[:, :3].sum(0) + r.applied_force.sum(0)
    moment = (np.cross(points, supports[:, :3]) + supports[:, 3:]).sum(0) + np.cross(loaded, r.applied_force).sum(0)
    assert np.abs(total).max() <= 1e-9 * scale
    assert np.abs(moment).max() <= 1e-9 * scale


def test_untrusted_or_negative_pivots_fall_back_to_the_whole_matrix(tied, monkeypatch):
    original = shell.symmetric_factor
    _, expected = solve("clamped")

    def negative(matrix, trusted):
        lu, _ = original(matrix, trusted)
        return lu, 1

    for name, value in (("symmetric_factor", lambda *a: None), ("symmetric_factor", negative), ("SOUND", 1e-30)):
        with monkeypatch.context() as m:
            m.setattr(shell, name, value)
            _, r = solve("clamped")
        assert tied[-1] == "whole"
        assert largest(r.displacement, expected.displacement) <= 1e-12
        assert largest(r.rotation, expected.rotation) <= 1e-12
        assert largest(r.reaction_force, expected.reaction_force) <= 1e-12


def flat_plate(length, ratio):
    mesh = parametric_shell_mesh(lambda q: length * np.stack([q[:, 0], q[:, 1], 0 * q[:, 0]], 1),
                                 u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=8, ny=8)
    r = solve_shell(mesh, thickness=ratio * length, traction=(0.0, 0.0, -1e3), held={"left": "clamped"}, **STEEL)
    return r.displacement / length


@pytest.mark.parametrize("ratio, bound", [(1e-4, 1e-5), (1e-5, 1e-3)])
def test_the_whole_matrix_is_right_at_a_nanometre_too(ratio, bound, tied, monkeypatch):
    """Without the scaling the answers at 1 nm were wrong by 80 % and by 340 %. The bounds are the rounding of the element
    stiffness of so thin a plate, which grows like (length/thickness)^2."""
    monkeypatch.setattr(shell, "_tied_solver", lambda *args: None)
    unit = flat_plate(1.0, ratio)
    for length in (1e-9, 1e-6, 1e3):
        assert largest(flat_plate(length, ratio), unit) <= bound


@pytest.mark.parametrize("length", [1e-9, 1.0])
def test_a_plate_too_thin_for_double_precision_is_refused(length):
    with pytest.raises(ValueError, match="too ill-conditioned to solve in double precision"):
        flat_plate(length, 1e-8)
