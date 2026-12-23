# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The total force and moment of each support of a shell balance its loads; the vertices alone do not."""
import numpy as np
import pytest

from galerkin import shell
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import parametric_shell_mesh
from galerkin.shell import solve_laminated_shell, solve_shell

STEEL = dict(youngs_modulus=70e9, poisson_ratio=0.3, thickness=2e-3)
LAMINATED = dict(layers=[OrthotropicPly(thickness=5e-4, rotation=np.deg2rad(a), youngs_modulus=(171.42e9, 9.08e9),
                                        poisson_ratio=0.32, shear_modulus=(5.29e9, 5.29e9, 3e9),
                                        linear_expansion_coefficient=(-5.5e-6, 25.8e-6)) for a in (0.0, 35.0)],
                 material_axis=(0.3, 0.2, 1.0))


def tube(nx=8, ny=16, radius=0.1, length=0.2):
    return parametric_shell_mesh(lambda q: np.column_stack([radius * np.cos(q[:, 1]), radius * np.sin(q[:, 1]), q[:, 0]]),
                                 u_range=(0.0, length), v_range=(0.0, np.pi / 2), nx=nx, ny=ny)


def moved(points):
    return 1e-4 * np.column_stack([points[:, 2], points[:, 0], 1.0 + points[:, 1]])


CASES = {
    "pressure": lambda m: solve_shell(m, **STEEL, gauge_pressure=2e5, held={"left": "clamped", "bottom": ("uy", "rx", "rz")}),
    "point force": lambda m: solve_shell(m, **STEEL, force={70: (30.0, -20.0, 50.0)}, held={"left": ("ux", "uy", "uz")},
                                         held_vertices={8: ("ux", "uy")}),
    "moved edge": lambda m: solve_laminated_shell(m, **LAMINATED, held={"left": "clamped"},
                                                  prescribed={"right": (moved, np.zeros_like)}),
    "heated": lambda m: solve_laminated_shell(m, **LAMINATED, held={"left": "clamped", "right": ("uz",)},
                                              temperature_change=80.0, temperature_gradient=1e4)}


@pytest.mark.parametrize("name", CASES)
def test_supports_and_loads_balance_in_force_and_moment(name):
    mesh = tube()
    r = CASES[name](mesh)
    for supports, loads in ((r.support_force, r.applied_force), (r.support_moment, np.cross(mesh.nodes, r.applied_force))):
        terms = [*supports.values(), *loads]
        largest = max(np.linalg.norm(v) for v in terms)
        assert largest > 0.1 and np.abs(np.sum(terms, axis=0)).max() <= 1e-9 * largest
    # what the sum over the vertices misses, the reason for the totals
    largest = max(np.linalg.norm(v) for v in [*r.support_force.values(), *r.applied_force])
    missing = np.abs(r.reaction_force.sum(axis=0) + r.applied_force.sum(axis=0)).max() / largest
    print(f"{name}: the vertices alone miss {missing:.3g} of the largest force")
    assert missing > 5e-3


@pytest.mark.parametrize("name", CASES)
def test_the_totals_do_not_depend_on_the_factorization(name, monkeypatch):
    """Both solves pass on the forces of the midpoint ties, so the supports carry the same totals."""
    tied = CASES[name](tube())
    monkeypatch.setattr(shell, "_tied_solver", lambda *args: None)
    whole = CASES[name](tube())
    for a, b in ((tied.support_force, whole.support_force), (tied.support_moment, whole.support_moment)):
        largest = max(np.linalg.norm(v) for v in b.values())
        assert a.keys() == b.keys() and all(np.linalg.norm(a[k] - b[k]) <= 1e-9 * largest for k in b)


def test_a_shared_corner_counts_once_and_a_held_vertex_has_its_own_total():
    mesh = tube()
    r = solve_shell(mesh, **STEEL, gauge_pressure=2e5, held={"left": "clamped", "bottom": "clamped"},
                    held_vertices={0: "clamped", 40: ("ux",)})
    assert list(r.support_force) == ["left", "bottom", 40]               # vertex 0 belongs to both edges already
    assert np.all(r.support_force[40][1:] == 0) and r.support_force[40][0] != 0
    assert np.abs(np.sum(list(r.support_force.values()), axis=0) + r.applied_force.sum(axis=0)).max() <= 1e-9 * np.abs(
        r.applied_force.sum(axis=0)).max()


def roof(n):
    return parametric_shell_mesh(lambda p: np.column_stack([np.sin(p[:, 0]), p[:, 1], np.cos(p[:, 0])]), u_range=(0.0, 0.8),
                                 v_range=(0.0, 1.0), nx=n, ny=n)


def inclined(n, degrees):
    a = np.deg2rad(degrees)
    return parametric_shell_mesh(lambda p: np.column_stack([p[:, 0] * np.cos(a), p[:, 1], p[:, 0] * np.sin(a)]),
                                 u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=n, ny=n)


def loaded(mesh, held):
    r = solve_shell(mesh, youngs_modulus=1e9, poisson_ratio=0.3, thickness=0.01, held=held, traction=(1e-5, 2e-5, -1e-5))
    points = mesh.nodes
    for supports, loads in ((r.support_force, r.applied_force), (r.support_moment, np.cross(points, r.applied_force))):
        assert np.abs(np.sum([*supports.values(), *loads], axis=0)).max() <= 1e-9 * np.linalg.norm(loads, axis=1).sum()
    return r


def test_the_share_of_a_side_inclined_to_its_held_direction_settles_as_the_mesh_is_refined():
    # uz held on the curved side of a clamped roof. Half of a tie's force at the corner used to count for the clamped side:
    # 6.32, 8.23 and 11.6 uN on 6, 12 and 24 cells. The large-deflection solver, which has no ties, gives 3.5589 and 3.4904
    share = [loaded(roof(n), {"left": "clamped", "bottom": ("uz",)}).support_force["bottom"] for n in (6, 12, 24)]
    print("uz share of the curved side (uN):", [round(1e6 * s[2], 4) for s in share])
    assert all(np.all(s[:2] == 0) for s in share)                        # it holds uz alone
    assert np.allclose([1e6 * s[2] for s in share[:2]], [3.5589, 3.4904], rtol=0, atol=1e-4)
    assert abs(share[2][2] - share[1][2]) < 0.05 * share[1][2]


@pytest.mark.parametrize("sides", [{"left": "clamped", "right": ("uz",), "top": ("uz",)},
                                   {"left": "clamped", "right": ("uz",), "top": ("ux", "uz")}])
def test_a_slight_tilt_of_the_plate_changes_the_shares_slightly(sides):
    flat, tilted = (loaded(inclined(6, d), sides).support_force for d in (0.0, 0.01))
    largest = max(np.linalg.norm(v) for v in flat.values())
    change = max(np.abs(flat[k] - tilted[k]).max() for k in flat) / largest
    print(f"largest change of a share: {change:.2g} of the largest support force")
    assert change < 2e-3


def test_sides_held_in_a_direction_the_edge_does_not_tie_keep_the_whole_force():
    # a level plate: uz lies along the normal, ux and uy within the plane
    r = loaded(inclined(6, 0.0), {"left": ("ux", "uy", "uz"), "right": ("uz",)})
    assert np.all(r.support_force["right"][:2] == 0) and r.support_force["right"][2] > 0
