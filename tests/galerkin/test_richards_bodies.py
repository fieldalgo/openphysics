# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards and galerkin.richards3d: a steady solve on a mesh of separate bodies (post hoc, the code review of
the 3D engine).

- BD1: a body that no level-setting condition touches is refused, naming it; the solve returned the level of Newton's
  path there, with balance 0 and no warning (2D h + z = -0.13 m, 3D 0.51 m in the review's case).
- BD2: a second body with an inflow and free drainage is well posed; from the default guess (made for the whole mesh)
  it may fail, and the refusal then names the bodies and advises initial_pressure_head; from -1 m it solves.
"""
import numpy as np
import pytest

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.richards import RichardsConvergenceError, VanGenuchtenMualem, solve_steady_richards
from galerkin.richards3d import solve_steady_richards_3d

LOAM = VanGenuchtenMualem(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                          van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=2.89e-6)


def two_squares():
    a, b = rectangle_mesh(1.0, 1.0, 4, 4), rectangle_mesh(1.0, 1.0, 4, 4)
    n = len(a.nodes)
    nodes = np.vstack([a.nodes, b.nodes + [3.0, 0.0]])
    tris = np.vstack([a.triangles, b.triangles + n])
    edges = {k: np.asarray(v) for k, v in a.boundary_edges.items()}
    edges.update({f"{k}2": np.asarray(v) + n for k, v in b.boundary_edges.items()})
    return Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges)


def two_cubes():
    a, b = box_mesh(1.0, 1.0, 1.0, 2, 2, 2), box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    n = a.num_nodes
    nodes = np.vstack([a.nodes, b.nodes + [3.0, 0.0, 0.0]])
    tets = np.vstack([a.tets, b.tets + n])
    faces = {k: np.asarray(v) for k, v in a.tagged_faces.items()}
    faces.update({f"{k}2": np.asarray(v) + n for k, v in b.tagged_faces.items()})
    return Mesh3D(nodes, tets, tagged_faces=faces)


CASES = {"2d": (two_squares, solve_steady_richards, (0.0, -1.0), "bottom", "top"),
         "3d": (two_cubes, solve_steady_richards_3d, (0.0, 0.0, -1.0), "z0", "z1")}


@pytest.mark.parametrize("dim", sorted(CASES))
def test_bd1_a_body_without_a_level_is_refused(dim):
    make, solve, g, bottom, _top = CASES[dim]
    with pytest.raises(ValueError) as info:
        solve(make(), soil=LOAM, gravity_direction=g, prescribed_pressure_head={bottom: 0.0})
    text = str(info.value)
    assert "2 separate bodies and 1 of them have no" in text and "node" in text, text


@pytest.mark.parametrize("dim", sorted(CASES))
def test_bd2_a_well_posed_second_body(dim):
    make, solve, g, bottom, top = CASES[dim]
    kw = dict(soil=LOAM, gravity_direction=g, prescribed_pressure_head={bottom: 0.0},
              inward_volumetric_flux={f"{top}2": 0.1 * 2.89e-6}, free_drainage=(f"{bottom}2",))
    try:
        solve(make(), **kw)
    except RichardsConvergenceError as e:
        assert "separate bodies" in str(e) and "initial_pressure_head" in str(e), str(e)
    r = solve(make(), initial_pressure_head=-1.0, **kw)
    assert abs(r.balance_residual) <= 1e-9
