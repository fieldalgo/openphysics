# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether the supports of a shell stop every rigid motion does not depend on its size or on where it stands."""
import numpy as np
import pytest

from galerkin.mesh import ShellMesh, parametric_shell_mesh
from galerkin.shell import solve_shell

PIN = ("ux", "uy", "uz")
CORNERS = {0: PIN, 4: PIN, 20: PIN}                                            # three of the four corners
PLACES = [(1.0, 0.0), (1e-9, 0.0), (1e-12, 0.0), (1e6, 0.0), (1.0, 1e6), (1e-6, 1e6), (1e3, 1e3)]


def solve(length, away, held_vertices):
    """A shallow panel of ``length``, its corner ``away`` lengths from the origin, under a pressure."""
    panel = parametric_shell_mesh(lambda q: np.column_stack([q[:, 0], q[:, 1], 0.2 * q[:, 0] * (1 - q[:, 1])]),
                                  u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=4, ny=4)
    mesh = ShellMesh((panel.nodes + away * np.array([0.3, -0.8, 0.5])) * length, panel.triangles, panel.boundary_edges)
    return solve_shell(mesh, youngs_modulus=2e11, poisson_ratio=0.3, thickness=0.02 * length, gauge_pressure=1e3,
                       held_vertices=held_vertices)


@pytest.mark.parametrize("length, away", PLACES)
def test_enough_supports_are_accepted(length, away):
    one = solve(1.0, 0.0, CORNERS).displacement
    assert np.abs(solve(length, away, CORNERS).displacement / length - one).max() <= 1e-6 * np.abs(one).max()
    solve(length, away, {0: "clamped"})


@pytest.mark.parametrize("length, away", PLACES)
@pytest.mark.parametrize("held", [{0: PIN}, {0: PIN, 4: PIN}, {0: ("rx", "ry", "rz")},
                                  {v: ("uy", "uz") for v in CORNERS}], ids=["one point", "a hinge", "turning only", "sliding"])
def test_too_few_supports_are_refused(length, away, held):
    with pytest.raises(ValueError, match="rigid motion"):
        solve(length, away, held)
