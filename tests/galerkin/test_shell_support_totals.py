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
