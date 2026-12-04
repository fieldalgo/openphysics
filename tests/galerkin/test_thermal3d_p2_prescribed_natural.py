# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The quadratic (P2) steady 3D heat entry refuses a natural tag only when every face of it is
prescribed, as the linear solver does (test_thermal3d_prescribed_natural.py).

A face counts as prescribed in this entry when its six nodes are all fixed. Such a face in a tag that
has other faces loads prescribed rows only: it is assembled, enters the reactions and the heat-rate
ledger, and changes no free temperature (test_thermal3d_p2_boundaries.py, P). A tag whose every face is
prescribed would change nothing and is refused in the linear solver's words.

- Accepted: z0 fixed, and the six nodes of one x0 triangle fixed; a flux, and a convection, on x0.
  The heat entering through x0 is positive (the flux's q A), and the run's conservation residual
  passes its gate (<= 1e-10).
- Refused, in the linear solver's words: a flux and a convection on z0 with z0 fixed.
"""
import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin import _thermal3d_p2 as p2
from galerkin.thermal3d import solve_steady_heat_3d

from test_thermal3d_p2_boundaries import AMBIENT, FLUX, H, solve
from test_thermal3d_p2_solve import K1, fixed_on, slab


def corner_case():
    """z0 at 320 K and the six nodes of x0's highest triangle at 320 K: that triangle of x0 is
    prescribed, x0's other faces are not."""
    mesh = slab()
    space = QuadraticMesh3D(mesh)
    faces = mesh.tagged_faces["x0"]
    fixed = {"z0": 320.0}
    highest = faces[[np.argmax(mesh.nodes[faces][:, :, 2].min(axis=1))]]
    fixed.update(dict.fromkeys(space.lift_faces(highest)[0].tolist(), 320.0))
    named = set(np.unique(space.tagged_faces["z0"]).tolist()) | {k for k in fixed if k != "z0"}
    prescribed = np.array([all(int(v) in named for v in face) for face in space.lift_faces(faces)])
    assert 0 < prescribed.sum() < len(faces)
    return mesh, faces, fixed


def area(mesh, faces):
    points = mesh.nodes[faces]
    return float(0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1).sum())


def test_a_flux_on_a_tag_with_a_prescribed_face_is_accepted():
    mesh, faces, fixed = corner_case()
    heat = solve(mesh, prescribed_temperature=fixed, inward_heat_flux={"x0": FLUX})
    lifted = np.unique(heat.space.lift_faces(faces))
    entering = -float(heat.full_outward_prescribed_heat_rate[lifted].sum())
    assert entering > 0
    assert abs(entering - FLUX * area(mesh, faces)) <= 1e-10 * entering        # q A, the whole tag
    assert heat.relative_conservation_residual <= 1e-10


def test_a_convection_on_a_tag_with_a_prescribed_face_is_accepted():
    mesh, faces, fixed = corner_case()
    heat = solve(mesh, prescribed_temperature=fixed, convection={"x0": (H, AMBIENT)})
    lifted = np.unique(heat.space.lift_faces(faces))
    assert float(heat.full_outward_convective_heat_rate[lifted].sum()) > 0   # 320 K and above, ambient 290 K
    assert heat.relative_conservation_residual <= 1e-10


@pytest.mark.parametrize("kind", ["inward_heat_flux", "convection"])
def test_a_tag_whose_every_face_is_prescribed_is_refused_in_the_linear_words(kind):
    mesh = slab()
    value = FLUX if kind == "inward_heat_flux" else (H, AMBIENT)
    words = (f"{kind} on 'z0' lies entirely on prescribed-temperature nodes (every face fully prescribed), so it "
             "changes no temperature; it needs a face with at least one node that is not fixed")
    with pytest.raises(ValueError) as quadratic:
        solve(mesh, prescribed_temperature={"z0": 300.0}, **{kind: {"z0": value}})
    with pytest.raises(ValueError) as linear:
        solve_steady_heat_3d(mesh, thermal_conductivity=K1, prescribed_temperature=fixed_on(mesh, {"z0": 300.0}),
                             **{kind: {"z0": value}})
    assert str(quadratic.value) == str(linear.value) == words
