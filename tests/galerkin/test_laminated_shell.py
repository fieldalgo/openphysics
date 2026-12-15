# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.shell.solve_laminated_shell: laminated sections and temperature loads on flat-facet shells.

Criteria fixed before results (docs/packages/galerkin/shell.md, "Laminated shells"). Only the criteria met in
the first run are asserted; the rows registered and not met (flat [0/90] against the laminated plate under
simple support, free thermal expansion, the symmetric laminate's free expansion, the bimetal's twist
curvature, the cross-ply cylinder, the constant-callable temperature) are in the document with their numbers.
The test marked "post hoc" was written after the first results.
"""
import numpy as np
import pytest
from scipy.linalg import subspace_angles
from scipy.spatial.transform import Rotation

from galerkin import _laminate_common
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, solve_laminated_plate
from galerkin.mesh import ShellMesh, parametric_shell_mesh, rectangle_mesh
from galerkin.shell import (_facet_section, laminate_stiffness_matrix, planar_shell_mesh, solve_laminated_shell,
                            solve_shell, tied_basis)

E2 = 1.0e6
M1 = dict(youngs_modulus=(25 * E2, E2), poisson_ratio=0.25, shear_modulus=(0.5 * E2, 0.5 * E2, 0.2 * E2),
          linear_expansion_coefficient=(1e-6, 3e-6))
ROT = Rotation.random(random_state=0).as_matrix()
OFFSET = np.array([0.3, -1.2, 2.0])
ALL5 = ("deflection", "rotation_x", "rotation_y", "displacement_x", "displacement_y")


def plies(angles, h, shift=0.0):
    return [OrthotropicPly(thickness=h / len(angles), rotation=np.deg2rad(a) + shift, **M1) for a in angles]


def bimetal(h):
    return [IsotropicPly(thickness=0.6 * h, youngs_modulus=200e9, poisson_ratio=0.3, linear_expansion_coefficient=12e-6),
            IsotropicPly(thickness=0.4 * h, youngs_modulus=70e9, poisson_ratio=0.3, linear_expansion_coefficient=23e-6)]


def rel(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))) / np.max(np.abs(b)))


def cylinder(nx, nt):
    return parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                                 u_range=(0.0, 1.0), v_range=(0.0, np.pi / 2), nx=nx, ny=nt)


# ---------------------------------------------------------------- flat: the laminated plate (free bimetal)
@pytest.mark.parametrize("frame, bound", [("z=0", 1e-9), ("rotated", 1e-8)])
def test_free_bimetal_on_a_plane_is_the_laminated_plate(frame, bound):
    h = 0.01
    m = rectangle_mesh(1.0, 1.0, 16, 16)
    c = int(np.argmin(np.hypot(m.nodes[:, 0] - 0.5, m.nodes[:, 1] - 0.5)))
    o = int(np.argmin(np.hypot(m.nodes[:, 0] - 0.875, m.nodes[:, 1] - 0.5)))
    rot = ROT if frame == "rotated" else np.eye(3)
    mesh = planar_shell_mesh(m, orientation=rot, offset=OFFSET) if frame == "rotated" else planar_shell_mesh(m)
    held = {c: "clamped"} if frame == "rotated" else {c: ("ux", "uy", "uz", "rx", "ry"), o: ("uy",)}
    plate = solve_laminated_plate(m, layers=bimetal(h), temperature_change=100.0, held={c: ALL5, o: ("displacement_y",)})
    shell = solve_laminated_shell(mesh, layers=bimetal(h), material_axis=rot[:, 0], temperature_change=100.0,
                                  held_vertices=held)
    n = rot[:, 2]
    w = shell.displacement[:len(m.nodes)] @ n
    beta = np.cross(n, shell.rotation) @ rot[:, :2]
    u = shell.displacement @ rot[:, :2]
    assert rel(w, plate.deflection) <= bound
    assert rel(beta, plate.rotation) <= bound
    assert rel(u, plate.displacement) <= bound


# ---------------------------------------------------------------- one isotropic ply: the isotropic shell
def _scordelis_lo():
    rr, ll, ph = 25.0, 50.0, np.deg2rad(40.0)
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], rr * np.sin(p[:, 1]), rr * np.cos(p[:, 1])], 1),
                                 u_range=(0.0, ll / 2), v_range=(0.0, ph), nx=8, ny=8)
    return mesh, dict(youngs_modulus=4.32e8, poisson_ratio=0.0, thickness=0.25), dict(
        traction=(0.0, 0.0, -90.0), held={"left": ("uy", "uz"), "right": ("ux", "ry", "rz"), "bottom": ("uy", "rx", "rz")})


def _clamped_cylinder():
    return cylinder(16, 8), dict(youngs_modulus=1e6, poisson_ratio=0.3, thickness=0.01), dict(
        gauge_pressure=lambda q: 1.0 + q[:, 0], held={"left": "clamped", "right": ("ux", "ry", "rz"),
                                                      "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")})


@pytest.mark.parametrize("case", [_scordelis_lo, _clamped_cylinder])
def test_one_isotropic_ply_is_the_isotropic_shell(case):
    mesh, mat, load = case()
    iso = solve_shell(mesh, **mat, **load)
    ply = IsotropicPly(thickness=mat["thickness"], youngs_modulus=mat["youngs_modulus"],
                       poisson_ratio=mat["poisson_ratio"], linear_expansion_coefficient=1.7e-5)
    lam = solve_laminated_shell(mesh, layers=[ply], material_axis=(1.0, 0.3, 0.2), **load)
    for field in ("displacement", "rotation", "membrane_force_per_width", "moment_per_width", "shear_force_per_width"):
        assert rel(getattr(lam, field), getattr(iso, field)) <= 1e-10, field


# ---------------------------------------------------------------- rigid motions
def rigid_modes(points):
    r = np.zeros((6 * len(points), 6))
    for c in range(3):
        r[c::6, c] = 1.0
    for k in range(3):
        axis = np.zeros(3)
        axis[k] = 1.0
        r[0::6, 3 + k], r[1::6, 3 + k], r[2::6, 3 + k] = np.cross(axis, points).T
        r[3 + k::6, 3 + k] = 1.0
    return r


SHAPES = {
    "cylinder": (lambda: cylinder(4, 4), (1.0, 0.0, 0.0)),
    "sphere": (lambda: parametric_shell_mesh(
        lambda p: np.stack([np.sin(p[:, 0]) * np.cos(p[:, 1]), np.sin(p[:, 0]) * np.sin(p[:, 1]), np.cos(p[:, 0])], 1),
        u_range=(np.pi / 4, np.pi / 2), v_range=(0.0, np.pi / 4), nx=4, ny=4), (0.0, 0.0, 1.0)),
}
LAYUPS = {"[0/90]": lambda h: plies((0, 90), h), "[30/-60/15]": lambda h: plies((30, -60, 15), h), "bimetal": bimetal}


@pytest.mark.parametrize("layup", sorted(LAYUPS))
@pytest.mark.parametrize("thickness", [0.1, 0.01])
@pytest.mark.parametrize("shape", sorted(SHAPES))
def test_unsymmetric_laminates_have_exactly_six_rigid_modes(shape, thickness, layup):
    make, axis = SHAPES[shape]
    k, geo = laminate_stiffness_matrix(make(), layers=LAYUPS[layup](thickness), material_axis=axis)
    q, _ = np.linalg.qr(tied_basis(geo).toarray())
    lam, vec = np.linalg.eigh(q.T @ k.toarray() @ q)
    zero = np.abs(lam) <= 1e-9 * np.max(np.abs(lam))
    assert zero.sum() == 6
    assert np.max(subspace_angles(q @ vec[:, zero], rigid_modes(geo.p2_points()))) <= 1e-6


# ---------------------------------------------------------------- post hoc: the facet rotation of a section
def test_facet_rotation_equals_rotating_every_ply_post_hoc():
    """Post hoc: A, B, D, A_s and the thermal resultants turned into a facet frame at angle phi from the
    material axis equal the section of the same plies each rotated by phi."""
    phi = 0.7
    turned = _facet_section(np.array([np.cos(phi)]), np.array([np.sin(phi)]),
                            _laminate_common.section(plies((30, -60, 15), 0.009), 5 / 6))
    direct = _laminate_common.section(plies((30, -60, 15), 0.009, shift=phi), 5 / 6)
    for ours, ref in zip(turned[:4], direct[:4]):
        assert rel(ours[0], ref) <= 1e-14
    for ours, ref in zip(turned[4], direct[5]):
        assert rel(ours[0], ref) <= 1e-14


# ---------------------------------------------------------------- input checks
CYL = cylinder(2, 2)
BASE = dict(layers=plies((0, 90), 0.01), material_axis=(1.0, 0.0, 0.0), held={"left": "clamped"})


@pytest.mark.parametrize("change, error, text", [
    (dict(material_axis=(0.0, 0.0, 0.0)), ValueError, "nonzero"),
    (dict(material_axis="x"), TypeError, "direction"),
    (dict(layers=[]), ValueError, "non-empty"),
    (dict(layers=[{"thickness": 0.01}]), ValueError, "IsotropicPly or OrthotropicPly"),
    (dict(held={"nope": "clamped"}), ValueError, "unknown boundary_edges tag"),
    (dict(held={"left": ("uw",)}), ValueError, "unknown component"),
    (dict(temperature_change=lambda q: np.zeros((len(q), 2))), ValueError, "shape (Q,)"),
    (dict(temperature_gradient=float("nan")), ValueError, "finite"),
    (dict(temperature_change="10 K"), TypeError, "SI numbers only"),
    (dict(gauge_pressure="1 Pa"), TypeError, "SI numbers only"),
])
def test_inputs_are_refused_with_a_reason(change, error, text):
    with pytest.raises(error) as info:
        solve_laminated_shell(CYL, **{**BASE, **change})
    assert text in str(info.value)


def test_material_axis_along_a_facet_normal_is_refused():
    with pytest.raises(ValueError, match="normal to a facet"):
        solve_laminated_shell(planar_shell_mesh(rectangle_mesh(1.0, 1.0, 2, 2)), layers=plies((0, 90), 0.01),
                              material_axis=(0.0, 0.0, 1.0), held={"left": "clamped"})


def test_pressure_needs_consistent_orientation():
    flipped = np.r_[CYL.triangles[:1, ::-1], CYL.triangles[1:]]
    with pytest.raises(ValueError, match="consistently oriented"):
        solve_laminated_shell(ShellMesh(CYL.nodes, flipped, CYL.boundary_edges), gauge_pressure=1.0, **BASE)


@pytest.mark.parametrize("backend", ["jax", "torch"])
def test_array_library_values_are_refused(backend):
    if backend == "jax":
        value = pytest.importorskip("jax.numpy").asarray(10.0)
    else:
        value = pytest.importorskip("torch").tensor(10.0)
    with pytest.raises(TypeError, match="NumPy or Python numbers"):
        solve_laminated_shell(CYL, temperature_change=value, **BASE)
