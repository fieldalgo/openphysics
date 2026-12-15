# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.electrostatics3d_open over a plane (a half space), criteria fixed before the first engine run.

Meshes: meshloom half balls z > 0 inside a hemisphere centred on the plane z = 0 (tests/_support/open3d_meshes.py).
- H0a: conductor + ground + free + infinity charges sum to zero to 1e-10, every solve.
- H0b: the image half ball is a valid mesh whose exterior faces are the hemisphere's plus its plane faces, all its
  plane nodes on the plane to 1e-12 R.
- H1: on the mirrored full mesh (tests/_support/open3d_meshes.mirrored), the insulated-plane C of the half mesh is
  half the full-space C, and the grounded-plane charge equals the full-space charge with the mirror conductor at
  -1 V, to 1e-10 (the same discrete problem by symmetry).
- H2, H3: a sphere a = 0.5 at height 0.75 over a grounded (insulated) plane, hemisphere R = 1.5, h = 0.2, 0.1, against
  refsol (the image series; the two-sphere series C_aa + C_ab): within 1.5e-2 at h = 0.1 and decreasing.
- H5: the same meshes with the hemisphere grounded as well (galerkin.electrostatics3d): the open error is below 0.1 of
  the truncated one at every h.
- H8: a complex permittivity 2 (1 + 0.1 i) scales C exactly (1e-12), Im C >= 0.
- H10: refusals.
Heavier rows (H2 order at h = 0.07, H4, H6, H7) are in test_electrostatics3d_halfspace_heavy.py.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

pytest.importorskip("meshloom")

from open3d_meshes import dome_mesh, mirrored, tag_nodes  # noqa: E402
from galerkin import Mesh3D  # noqa: E402
from galerkin.electrostatics3d import capacitance_matrix_3d  # noqa: E402
from galerkin.electrostatics3d_open import (capacitance_matrix_3d_open, kelvin_image_mesh,  # noqa: E402
                                            solve_electrostatics_3d_open)
from refsol import electrostatics as ref  # noqa: E402

GROUNDED = ref.sphere_over_ground_plane_capacitance(position=(0.5, 0.75))
_PAIR = ref.two_sphere_capacitance_matrix(position=(0.5, 0.5), length=1.5)
INSULATED = _PAIR[0, 0] + _PAIR[0, 1]


def _balance(result):
    return abs(sum(result.charge.values()) + result.free_charge) / (
        sum(abs(v) for v in result.charge.values()) + abs(result.free_charge))


def _single(mesh, nodes, condition, **kwargs):
    return solve_electrostatics_3d_open(mesh, conductors={"s": (nodes, 1.0)}, open_boundary="outer", plane="plane",
                                        plane_condition=condition, **{"relative_permittivity": 1.0, **kwargs})


@pytest.fixture(scope="module")
def spheres():
    out = {}
    for h in (0.2, 0.1):
        mesh, raw = dome_mesh(h, R=1.5, balls=[((0.0, 0.0, 0.75), 0.5)])
        s = tag_nodes(raw, "ball0")
        walls = np.union1d(np.unique(mesh.tagged_faces["plane"]), np.unique(mesh.tagged_faces["outer"]))
        boxed = capacitance_matrix_3d(mesh, relative_permittivity=1.0, conductors={"s": s}, ground=walls)[0, 0]
        out[h] = (mesh, s, _single(mesh, s, "ground"), _single(mesh, s, "insulated"), boxed)
    return out


def test_h0_balance_and_the_image_half_ball(spheres):
    for mesh, _, grounded, insulated, _ in spheres.values():
        assert _balance(grounded) < 1e-10 and _balance(insulated) < 1e-10
        assert set(grounded.charge) == {"s", "ground", "infinity"} and set(insulated.charge) == {"s", "infinity"}
        image = kelvin_image_mesh(mesh, "outer", plane="plane")
        m = image.mesh
        m.check()
        p = m.nodes[m.tets]
        assert np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0])).min() > 0
        faces = np.sort(m.tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3), axis=1)
        unique, counts = np.unique(faces, axis=0, return_counts=True)
        assert counts.max() == 2
        exterior = {tuple(f) for f in unique[counts == 1].tolist()}
        tagged = {tuple(sorted(f)) for f in np.vstack([m.tagged_faces["sphere"], m.tagged_faces["plane"]]).tolist()}
        assert exterior == tagged
        assert np.abs(m.nodes[image.plane_nodes, 2]).max() <= 1e-12 * image.radius
        assert np.allclose(image.plane_normal, [0.0, 0.0, 1.0])


def test_h1_the_half_space_is_the_mirrored_full_space(spheres):
    mesh, s, _, _, _ = spheres[0.2]
    layers = kelvin_image_mesh(mesh, "outer", plane="plane").layers
    full, _, _, sets = mirrored(mesh, {"s": s})
    upper, lower = sets["s"]
    half_i = _single(mesh, s, "insulated", image_layers=layers)
    half_g = _single(mesh, s, "ground", image_layers=layers)
    even = solve_electrostatics_3d_open(full, relative_permittivity=1.0, open_boundary="outer", image_layers=layers,
                                        conductors={"s": (np.union1d(upper, lower), 1.0)})
    odd = solve_electrostatics_3d_open(full, relative_permittivity=1.0, open_boundary="outer", image_layers=layers,
                                       conductors={"s": (upper, 1.0), "m": (lower, -1.0)})
    assert abs(half_i.charge["s"] / (0.5 * even.charge["s"]) - 1) < 1e-10
    assert abs(half_g.charge["s"] / odd.charge["s"] - 1) < 1e-10


def test_h2_h3_sphere_over_a_plane(spheres):
    errors = {h: (abs(g.charge["s"] / GROUNDED - 1), abs(i.charge["s"] / INSULATED - 1))
              for h, (_, _, g, i, _) in spheres.items()}
    for k in (0, 1):
        assert errors[0.1][k] < 1.5e-2 and errors[0.1][k] < errors[0.2][k], errors


def test_h5_the_open_error_is_a_small_fraction_of_the_truncated_one(spheres):
    for h, (_, _, grounded, _, boxed) in spheres.items():
        assert abs(grounded.charge["s"] / GROUNDED - 1) < 0.1 * abs(boxed / GROUNDED - 1), h


def test_h8_complex_permittivity_scales_exactly(spheres):
    mesh, s, _, _, _ = spheres[0.2]
    eps = 2 * (1 + 0.1j)
    common = dict(conductors={"s": s}, open_boundary="outer", plane="plane", plane_condition="ground")
    c1 = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, **common)[0, 0]
    ce = capacitance_matrix_3d_open(mesh, relative_permittivity=eps, **common)[0, 0]
    assert abs(ce / c1 / eps - 1) < 1e-12 and np.imag(ce) >= 0


def test_h10_refusals(spheres):
    mesh, s, _, _, _ = spheres[0.2]
    plane = np.unique(mesh.tagged_faces["plane"])
    good = dict(relative_permittivity=1.0, conductors={"s": (s, 1.0)}, open_boundary="outer", plane="plane",
                plane_condition="ground")
    with pytest.raises(ValueError, match="plane_condition"):
        solve_electrostatics_3d_open(mesh, **{**good, "plane_condition": "mirror"})
    with pytest.raises(ValueError, match="needs a plane"):
        solve_electrostatics_3d_open(mesh, **{**good, "plane": None})
    with pytest.raises(ValueError, match="not a tagged boundary"):
        solve_electrostatics_3d_open(mesh, **{**good, "plane": "floor"})
    with pytest.raises(ValueError, match="grounded plane"):
        solve_electrostatics_3d_open(mesh, **{**good, "conductors": {"s": (s, 1.0), "t": (plane[:1], 2.0)}})
    inner = np.setdiff1d(plane, np.unique(mesh.tagged_faces["outer"]))
    bent = mesh.nodes.copy()
    bent[inner[0], 2] = 0.01                          # one plane node off the plane
    with pytest.raises(ValueError, match="one plane"):
        solve_electrostatics_3d_open(Mesh3D(bent, mesh.tets, tagged_faces=mesh.tagged_faces), **good)
    with pytest.raises(ValueError, match="closed sphere|hemisphere"):
        solve_electrostatics_3d_open(mesh, relative_permittivity=1.0, conductors={"s": (s, 1.0)},
                                     open_boundary="outer")
