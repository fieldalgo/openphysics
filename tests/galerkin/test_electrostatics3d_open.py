# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.electrostatics3d_open: 3D electrostatics in open space through a Kelvin-transformed exterior.

Structured concentric shells (tests/_support/open3d_meshes.py), criteria fixed before the first engine run:

- K0b: conductor, free and infinity charges sum to zero to 1e-10 of their magnitudes, every solve.
- K0c: the image ball is a valid mesh (Mesh3D.check, positive volumes, each interior face in two
  tetrahedra, its boundary exactly the sphere's faces), largest dihedral angle below 170 degrees.
- K2: an isolated sphere a = 0.5, eps_r = 2, shells to R = 0.75, 1.0, 1.5 at frequencies n = 4, 8: the open
  error against 4 pi eps0 eps_r a is below 0.05 of the error of the same mesh with the sphere grounded
  (galerkin.electrostatics3d). n = 16 and the K1 order and level gates are in
  test_electrostatics3d_open_heavy.py.
- K3 (structural part): an inner sphere a = 0.5, gap eps 3 to b = 0.75, a conducting shell b..c = 1.0,
  exterior eps 2 to R = 1.5: C12 = -C11 to 1e-10 of max at n = 4, 8 (the accuracy gates at n = 16: heavy).
- K9: a homogeneous complex permittivity 2 (1 + 0.1 i) scales C exactly (1e-12) with Im C >= 0.
- Energy route: twice the stored energy of one excitation is C11; the energy of both conductors at 1 V is
  (C11 + 2 C12 + C22)/2, each to 1e-10.
- Refusals.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

pytest.importorskip("meshloom")

from open3d_meshes import region_nodes, shell_mesh  # noqa: E402
from galerkin import Mesh3D  # noqa: E402
from galerkin.electrostatics3d import capacitance_matrix_3d  # noqa: E402
from galerkin.electrostatics3d_open import (capacitance_matrix_3d_open, kelvin_image_mesh,  # noqa: E402
                                            solve_electrostatics_3d_open)

FOUR_PI_E = 4 * np.pi * epsilon_0
A, EPS = 0.5, 2.0
RADII = (0.75, 1.0, 1.5)
FREQUENCIES = (4, 8)


def _balance(result):
    total = sum(result.charge.values()) + result.free_charge
    scale = sum(abs(v) for v in result.charge.values()) + abs(result.free_charge)
    return abs(total) / scale


def _sphere(R, n):
    mesh, _ = shell_mesh([A, R], n, ["air"])
    inner = np.unique(mesh.tagged_faces["inner"])
    result = solve_electrostatics_3d_open(mesh, relative_permittivity=EPS, conductors={"s": (inner, 1.0)},
                                          open_boundary="outer")
    grounded = capacitance_matrix_3d(mesh, relative_permittivity=EPS, conductors={"s": inner},
                                     ground=np.unique(mesh.tagged_faces["outer"]))[0, 0]
    return mesh, result, grounded


@pytest.fixture(scope="module")
def spheres():
    return {(R, n): _sphere(R, n) for R in RADII for n in FREQUENCIES}


def test_k0c_the_image_ball_is_a_valid_mesh_bounded_by_the_sphere(spheres):
    for (R, n), (mesh, _, _) in spheres.items():
        image = kelvin_image_mesh(mesh, "outer")
        m = image.mesh
        m.check()
        p = m.nodes[m.tets]
        volume = np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))
        assert volume.min() > 0
        faces = np.sort(m.tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3), axis=1)
        unique, counts = np.unique(faces, axis=0, return_counts=True)
        assert counts.max() == 2
        exterior = {tuple(sorted(f)) for f in image.node_ids[unique[counts == 1]].tolist()}
        assert exterior == {tuple(sorted(f)) for f in image.faces.tolist()}
        assert image.max_dihedral_angle < 170.0
        assert abs(image.radius - R) < 1e-12 and np.allclose(image.center, 0.0, atol=1e-12)


def test_k0b_charges_balance_with_infinity(spheres):
    for _, result, _ in spheres.values():
        assert _balance(result) < 1e-10
        assert set(result.charge) == {"s", "infinity"}


def test_k2_the_open_error_is_a_small_fraction_of_the_grounded_truncation(spheres):
    exact = FOUR_PI_E * EPS * A
    for key, (_, result, grounded) in spheres.items():
        assert abs(result.charge["s"] / exact - 1) < 0.05 * abs(grounded / exact - 1), key


@pytest.fixture(scope="module")
def concentric():
    out = {}
    for n in FREQUENCIES:
        mesh, _ = shell_mesh([0.5, 0.75, 1.0, 1.5], n, ["gap", "shell", "out"])
        eps = mesh.by_region(np.array([{"gap": 3.0, "shell": 2.0, "out": 2.0}[k] for k in mesh.region_names]))
        conductors = {"inner": np.unique(mesh.tagged_faces["inner"]), "shell": region_nodes(mesh, "shell")}
        out[n] = (mesh, eps, conductors,
                  capacitance_matrix_3d_open(mesh, relative_permittivity=eps, conductors=conductors,
                                             open_boundary="outer"))
    return out


def test_k3_the_inner_charge_is_all_on_the_shell(concentric):
    for _, _, _, C in concentric.values():
        assert abs(C[0, 1] + C[0, 0]) <= 1e-10 * np.max(np.abs(C))


def test_energy_route_agrees_with_the_matrix(concentric):
    mesh, eps, conductors, C = concentric[4]
    one = solve_electrostatics_3d_open(mesh, relative_permittivity=eps, open_boundary="outer",
                                       conductors={"inner": (conductors["inner"], 1.0),
                                                   "shell": (conductors["shell"], 0.0)})
    both = solve_electrostatics_3d_open(mesh, relative_permittivity=eps, open_boundary="outer",
                                        conductors={"inner": (conductors["inner"], 1.0),
                                                    "shell": (conductors["shell"], 1.0)})
    scale = np.max(np.abs(C))
    assert abs(2 * one.stored_energy - C[0, 0]) <= 1e-10 * scale
    assert abs(2 * both.stored_energy - np.sum(C)) <= 1e-10 * scale
    assert _balance(one) < 1e-10 and _balance(both) < 1e-10
    # the inner excitation leaves no charge at infinity: the shell screens it
    assert abs(one.charge["infinity"]) <= 1e-10 * scale


def test_k9_complex_permittivity_scales_exactly():
    mesh, _ = shell_mesh([A, 1.0], 8, ["air"])
    inner = np.unique(mesh.tagged_faces["inner"])
    eps = 2 * (1 + 0.1j)
    c1 = capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, conductors={"s": inner},
                                    open_boundary="outer")[0, 0]
    ce = capacitance_matrix_3d_open(mesh, relative_permittivity=eps, conductors={"s": inner},
                                    open_boundary="outer")[0, 0]
    assert abs(ce / c1 / eps - 1) < 1e-12
    assert np.imag(ce) >= 0


def test_refusals():
    mesh, _ = shell_mesh([A, 1.0], 3, ["air"])
    inner = np.unique(mesh.tagged_faces["inner"])
    outer = np.unique(mesh.tagged_faces["outer"])
    good = dict(relative_permittivity=1.0, conductors={"s": (inner, 1.0)}, open_boundary="outer")
    with pytest.raises(ValueError, match="not a tagged boundary"):
        solve_electrostatics_3d_open(mesh, **{**good, "open_boundary": "nope"})
    with pytest.raises(TypeError):
        solve_electrostatics_3d_open(mesh, **{**good, "open_boundary": 3})
    with pytest.raises(ValueError, match="one sphere"):
        bent = Mesh3D(mesh.nodes * np.array([1.0, 1.0, 1.01]), mesh.tets, tagged_faces=mesh.tagged_faces)
        solve_electrostatics_3d_open(bent, **good)
    with pytest.raises(ValueError, match="open boundary"):
        solve_electrostatics_3d_open(mesh, **{**good, "conductors": {"s": (inner, 1.0), "t": (outer[:1], 0.0)}})
    with pytest.raises(ValueError, match="homogeneous"):
        eps = np.ones(mesh.num_tets)
        eps[np.any(np.isin(mesh.tets, outer), axis=1).nonzero()[0][0]] = 2.0
        solve_electrostatics_3d_open(mesh, **{**good, "relative_permittivity": eps})
    with pytest.raises(ValueError, match="infinity"):
        capacitance_matrix_3d_open(mesh, relative_permittivity=1.0, conductors={"infinity": inner},
                                   open_boundary="outer")
    with pytest.raises(ValueError, match="image_layers"):
        solve_electrostatics_3d_open(mesh, **good, image_layers=0)
    with pytest.raises(TypeError):
        solve_electrostatics_3d_open(mesh, **{**good, "relative_permittivity": "2"})


def test_image_layers_is_honoured():
    mesh, _ = shell_mesh([A, 1.0], 4, ["air"])
    for layers in (1, 3, 7):
        image = kelvin_image_mesh(mesh, "outer", image_layers=layers)
        assert image.layers == layers
        assert image.mesh.num_nodes == layers * len(np.unique(image.faces)) + 1
        assert image.mesh.num_tets == (3 * (layers - 1) + 1) * len(image.faces)
