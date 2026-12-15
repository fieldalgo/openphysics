# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.shell: flat-facet shell triangles in space, against the Mindlin plate and benchmark values.

Criteria fixed before results (docs/packages/galerkin/shell.md, "Validation"). Every row runs by default
(about 20 s). Registered clauses that were not met (the patch test's interior midpoint displacement, the
clamped cylinder under pressure, the pressurized sphere) are recorded in the document with their numbers and
are not asserted here. Every other assertion is a criterion met in the first run, on the registered mesh
(one diagonal direction per cell); it runs here on the current mesh (alternating diagonals, a post hoc
change), where it is met as well. Tests marked "post hoc" were written after the first results.
"""
import numpy as np
import pytest
from scipy.linalg import subspace_angles
from scipy.spatial.transform import Rotation

from galerkin.mesh import Mesh, ShellMesh, parametric_shell_mesh, rectangle_mesh
from galerkin.mindlin_plate import solve_mindlin_plate
from galerkin.shell import COMPONENTS, planar_shell_mesh, solve_shell, stiffness_matrix, tied_basis

SIDES = ("left", "right", "bottom", "top")
STEEL_LIKE = dict(youngs_modulus=1e6, poisson_ratio=0.3)


def nearest(mesh, point):
    return int(np.argmin(np.linalg.norm(mesh.nodes - np.asarray(point, dtype=float), axis=1)))


def cylinder(nx, nt, radius=1.0, length=1.0, arc=np.pi / 2):
    return parametric_shell_mesh(lambda p: np.stack([p[:, 0], radius * np.cos(p[:, 1]), radius * np.sin(p[:, 1])], 1),
                                 u_range=(0.0, length), v_range=(0.0, arc), nx=nx, ny=nt)


# ---------------------------------------------------------------- a flat shell is the Mindlin plate
@pytest.mark.parametrize("thickness, bound", [(0.1, 1e-10), (1e-3, 1e-7)])
def test_flat_shell_in_its_plane_is_the_mindlin_plate(thickness, bound):
    m = rectangle_mesh(1.0, 1.0, 16, 16)
    plate = solve_mindlin_plate(m, thickness=thickness, gauge_pressure=1.0,
                                supports={s: "simply_supported" for s in SIDES}, **STEEL_LIKE)
    held = {"left": ("uz", "rx", "ux", "uy"), "right": ("uz", "rx", "ux", "uy"),
            "bottom": ("uz", "ry", "ux", "uy"), "top": ("uz", "ry", "ux", "uy")}
    shell = solve_shell(planar_shell_mesh(m), thickness=thickness, gauge_pressure=1.0, held=held, **STEEL_LIKE)
    w = shell.displacement[:len(m.nodes), 2]
    beta = np.stack([-shell.rotation[:, 1], shell.rotation[:, 0]], 1)
    assert np.max(np.abs(w - plate.deflection)) <= bound * np.max(np.abs(plate.deflection))
    assert np.max(np.abs(beta - plate.rotation)) <= bound * np.max(np.abs(plate.rotation))
    assert np.max(np.abs(shell.displacement[:, :2])) <= 1e-14 * np.max(np.abs(w))


@pytest.mark.parametrize("thickness, bound", [(0.1, 1e-10), (1e-3, 1e-7)])
def test_rotated_and_shifted_plate_is_the_same_plate(thickness, bound):
    m = rectangle_mesh(1.0, 1.0, 16, 16)
    rot = Rotation.random(random_state=0).as_matrix()
    plate = solve_mindlin_plate(m, thickness=thickness, gauge_pressure=1.0, supports={s: "clamped" for s in SIDES},
                                **STEEL_LIKE)
    shell = solve_shell(planar_shell_mesh(m, orientation=rot, offset=(0.3, -1.2, 2.0)), thickness=thickness,
                        gauge_pressure=1.0, held={s: "clamped" for s in SIDES}, **STEEL_LIKE)
    n = rot[:, 2]
    w = shell.displacement[:len(m.nodes)] @ n
    beta = np.cross(n, shell.rotation) @ rot[:, :2]
    assert np.max(np.abs(w - plate.deflection)) <= bound * np.max(np.abs(plate.deflection))
    assert np.max(np.abs(beta - plate.rotation)) <= bound * np.max(np.abs(plate.rotation))


# ---------------------------------------------------------------- exactly six rigid motions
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
    "flat": lambda: planar_shell_mesh(rectangle_mesh(1.0, 1.0, 4, 4)),
    "cylinder": lambda: cylinder(4, 4),
    "sphere": lambda: parametric_shell_mesh(
        lambda p: np.stack([np.sin(p[:, 0]) * np.cos(p[:, 1]), np.sin(p[:, 0]) * np.sin(p[:, 1]), np.cos(p[:, 0])], 1),
        u_range=(np.pi / 4, np.pi / 2), v_range=(0.0, np.pi / 4), nx=4, ny=4),
}


@pytest.mark.parametrize("thickness", [0.1, 0.01])
@pytest.mark.parametrize("shape", sorted(SHAPES))
def test_exactly_six_zero_energy_modes_and_they_are_rigid(shape, thickness):
    k, geo = stiffness_matrix(SHAPES[shape](), thickness=thickness, **STEEL_LIKE)
    q, _ = np.linalg.qr(tied_basis(geo).toarray())
    lam, vec = np.linalg.eigh(q.T @ k.toarray() @ q)
    zero = np.abs(lam) <= 1e-9 * np.max(np.abs(lam))
    assert zero.sum() == 6
    assert np.max(subspace_angles(q @ vec[:, zero], rigid_modes(geo.p2_points()))) <= 1e-6


# ---------------------------------------------------------------- patch (post hoc part)
def test_patch_fields_at_vertices_rotations_and_resultants_post_hoc():
    """Post hoc: the registered patch test also asked the interior midpoint displacement to be exact; the
    midpoint normal displacement is by construction the mean of its vertices' (registered, not met: 2.0e-2,
    see the document). This row checks the parts that are exact: vertex displacement, midpoint in-plane
    displacement, rotations and the element resultants."""
    m = rectangle_mesh(1.0, 1.0, 4, 4)
    p = m.nodes.copy()
    inner = (p[:, 0] > 1e-12) & (p[:, 0] < 1 - 1e-12) & (p[:, 1] > 1e-12) & (p[:, 1] < 1 - 1e-12)
    p[inner] += 0.05 * np.random.default_rng(0).uniform(-1, 1, (inner.sum(), 2))
    sm = planar_shell_mesh(Mesh(p, m.triangles, m.boundary, m.boundary_edges))
    exx, eyy, exy, r = 1e-3, -5e-4, 3e-4, 2e-4
    kxx, kxy, kyy, c1, c2 = 1.0, 0.4, -0.7, 0.2, -0.3

    def disp(q):
        x, y = q[:, 0], q[:, 1]
        w = 0.1 + c1 * x + c2 * y + 0.5 * (kxx * x * x + 2 * kxy * x * y + kyy * y * y)
        return np.stack([exx * x + (exy - r) * y, (exy + r) * x + eyy * y, w], 1)

    def rot(q):
        x, y = q[:, 0], q[:, 1]
        return np.stack([c2 + kxy * x + kyy * y, -(c1 + kxx * x + kxy * y), np.full_like(x, r)], 1)

    e, nu, t = 1e6, 0.3, 0.1
    res = solve_shell(sm, youngs_modulus=e, poisson_ratio=nu, thickness=t, prescribed={s: (disp, rot) for s in SIDES})
    nn = len(sm.nodes)
    p2 = np.concatenate([sm.nodes, 0.5 * (sm.nodes[res.edges[:, 0]] + sm.nodes[res.edges[:, 1]])])
    exact = disp(p2)
    scale = np.max(np.abs(exact))
    assert np.max(np.abs(res.displacement[:nn] - exact[:nn])) <= 1e-10 * scale
    assert np.max(np.abs(res.displacement[nn:, :2] - exact[nn:, :2])) <= 1e-10 * scale
    on_boundary = {tuple(sorted(map(int, e))) for s in SIDES for e in sm.boundary_edges[s]}
    interior = np.array([tuple(map(int, e)) not in on_boundary for e in res.edges])
    mid_w = 0.5 * (res.displacement[res.edges[:, 0], 2] + res.displacement[res.edges[:, 1], 2])
    assert np.max(np.abs(res.displacement[nn:, 2] - mid_w)[interior]) <= 1e-12 * scale
    assert np.max(np.abs(res.rotation - rot(p2))) <= 1e-10 * np.max(np.abs(rot(p2)))
    c = np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
    n_ex = e * t / (1 - nu**2) * c @ np.array([exx, eyy, 2 * exy])
    m_ex = -e * t**3 / (12 * (1 - nu**2)) * c @ np.array([kxx, kyy, 2 * kxy])
    for fr, nl, ml in zip(res.frame, res.membrane_force_per_width, res.moment_per_width):
        r2 = fr[:2, :2]
        gn = r2.T @ np.array([[nl[0], nl[2]], [nl[2], nl[1]]]) @ r2
        gm = r2.T @ np.array([[ml[0], ml[2]], [ml[2], ml[1]]]) @ r2
        assert np.max(np.abs([gn[0, 0], gn[1, 1], gn[0, 1]] - n_ex)) <= 1e-9 * np.max(np.abs(n_ex))
        assert np.max(np.abs([gm[0, 0], gm[1, 1], gm[0, 1]] - m_ex)) <= 1e-9 * np.max(np.abs(m_ex))


# ---------------------------------------------------------------- benchmark values (n = 32 per quarter side)
def test_scordelis_lo_roof():
    radius, length, half_angle = 25.0, 50.0, np.deg2rad(40.0)
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], radius * np.sin(p[:, 1]), radius * np.cos(p[:, 1])], 1),
                                 u_range=(0.0, length / 2), v_range=(0.0, half_angle), nx=32, ny=32)
    res = solve_shell(mesh, youngs_modulus=4.32e8, poisson_ratio=0.0, thickness=0.25, traction=(0.0, 0.0, -90.0),
                      held={"left": ("uy", "uz"), "right": ("ux", "ry", "rz"), "bottom": ("uy", "rx", "rz")})
    pt = nearest(mesh, (length / 2, radius * np.sin(half_angle), radius * np.cos(half_angle)))
    assert abs(-res.displacement[pt, 2] - 0.3024) <= 2e-2 * 0.3024


def test_pinched_cylinder_with_diaphragms():
    radius, half = 300.0, 300.0
    mesh = cylinder(32, 32, radius=radius, length=half)
    pt = nearest(mesh, (half, 0.0, radius))
    res = solve_shell(mesh, youngs_modulus=3e6, poisson_ratio=0.3, thickness=3.0, force={pt: (0.0, 0.0, -0.25)},
                      held={"left": ("uy", "uz"), "right": ("ux", "ry", "rz"), "bottom": ("uz", "rx", "ry"),
                            "top": ("uy", "rx", "rz")})
    assert abs(-res.displacement[pt, 2] - 1.8248e-5) <= 5e-2 * 1.8248e-5


def test_pinched_hemisphere_with_a_hole():
    radius = 10.0
    mesh = parametric_shell_mesh(
        lambda p: radius * np.stack([np.sin(p[:, 0]) * np.cos(p[:, 1]), np.sin(p[:, 0]) * np.sin(p[:, 1]),
                                     np.cos(p[:, 0])], 1),
        u_range=(np.deg2rad(18.0), np.pi / 2), v_range=(0.0, np.pi / 2), nx=32, ny=32)
    a, b = nearest(mesh, (radius, 0, 0)), nearest(mesh, (0, radius, 0))
    top = nearest(mesh, (radius * np.sin(np.deg2rad(18.0)), 0, radius * np.cos(np.deg2rad(18.0))))
    res = solve_shell(mesh, youngs_modulus=6.825e7, poisson_ratio=0.3, thickness=0.04,
                      force={a: (1.0, 0.0, 0.0), b: (0.0, -1.0, 0.0)},
                      held={"bottom": ("uy", "rx", "rz"), "top": ("ux", "ry", "rz")}, held_vertices={top: ("uz",)})
    assert abs(res.displacement[a, 0] - 0.094) <= 3e-2 * 0.094


# ---------------------------------------------------------------- post hoc: alternating cell diagonals
def test_uniform_stretch_of_a_thin_cylinder_stays_uniform_post_hoc():
    """Post hoc: with one diagonal direction in every cell, internal pressure on a thin cylinder with
    symmetric ends gave w / w_inf between 0.75 and 1.24 (exact: 1 everywhere). parametric_shell_mesh now
    alternates the diagonals (measured 0.993-0.997, the rest is facet geometry)."""
    e, nu, h, p = 1e6, 0.3, 0.01, 1.0
    w_inf = (1 - nu**2) * p / (e * h)
    mesh = cylinder(32, 8)
    res = solve_shell(mesh, youngs_modulus=e, poisson_ratio=nu, thickness=h, gauge_pressure=p,
                      held={"left": ("ux", "ry", "rz"), "right": ("ux", "ry", "rz"), "bottom": ("uz", "rx", "ry"),
                            "top": ("uy", "rx", "rz")})
    radial = np.c_[np.zeros(len(mesh.nodes)), mesh.nodes[:, 1:]]
    w = np.einsum("nc,nc->n", res.displacement[:len(mesh.nodes)], radial) / w_inf
    assert np.max(np.abs(w - 1.0)) <= 1e-2


# ---------------------------------------------------------------- meshes
def test_parametric_mesh_merges_a_pole_and_alternates_diagonals():
    mesh = parametric_shell_mesh(
        lambda p: np.stack([np.sin(p[:, 0]) * np.cos(p[:, 1]), np.sin(p[:, 0]) * np.sin(p[:, 1]), np.cos(p[:, 0])], 1),
        u_range=(0.0, np.pi / 2), v_range=(0.0, np.pi / 2), nx=4, ny=4)
    assert len(mesh.nodes) == 5 * 5 - 4
    assert len(mesh.triangles) == 2 * 16 - 4
    assert np.all(np.abs(np.linalg.norm(mesh.nodes, axis=1) - 1.0) <= 1e-15)
    assert "left" not in mesh.boundary_edges or len(mesh.boundary_edges["left"]) == 0
    flat = parametric_shell_mesh(lambda p: np.c_[p, np.zeros(len(p))], u_range=(0, 1), v_range=(0, 1), nx=2, ny=2)
    x = flat.nodes[flat.triangles]
    ab, ac = x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]
    assert np.all(np.cross(ab, ac)[:, 2] > 0)
    diagonals = {tuple(sorted(e)) for tri in flat.triangles for e in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0]))
                 if np.all(np.abs(flat.nodes[e[0]] - flat.nodes[e[1]])[:2] > 1e-12)}
    slopes = {np.sign(np.prod(flat.nodes[b, :2] - flat.nodes[a, :2])) for a, b in diagonals}
    assert slopes == {-1.0, 1.0}


def test_mixed_triangle_orientation_is_taken_without_pressure():
    m = planar_shell_mesh(rectangle_mesh(1.0, 1.0, 4, 4))
    flipped = m.triangles.copy()
    flipped[3] = flipped[3][::-1]
    args = dict(thickness=0.01, force={12: (0.0, 0.0, 1.0)}, held={"left": "clamped"}, **STEEL_LIKE)
    a = solve_shell(m, **args)
    b = solve_shell(ShellMesh(m.nodes, flipped, m.boundary_edges), **args)
    assert np.max(np.abs(a.displacement - b.displacement)) <= 1e-10 * np.max(np.abs(a.displacement))


# ---------------------------------------------------------------- input checks
FLAT = planar_shell_mesh(rectangle_mesh(1.0, 1.0, 2, 2))
BASE = dict(thickness=0.01, **STEEL_LIKE)


@pytest.mark.parametrize("call, error, text", [
    (lambda: solve_shell(ShellMesh(np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0.0]]), np.array([[0, 1, 2]])),
                         held_vertices={0: COMPONENTS}, **BASE), ValueError, "degenerate"),
    (lambda: solve_shell(ShellMesh(np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1.0]]),
                                   np.array([[0, 1, 2], [1, 0, 3], [0, 1, 4]])),
                         held_vertices={0: COMPONENTS}, **BASE), ValueError, "more than two triangles"),
    (lambda: solve_shell(FLAT, held={"nope": "clamped"}, **BASE), ValueError, "unknown boundary_edges tag"),
    (lambda: solve_shell(FLAT, held={"left": ("uw",)}, **BASE), ValueError, "unknown component"),
    (lambda: solve_shell(FLAT, held_vertices={0: ("rw",)}, **BASE), ValueError, "unknown component"),
    (lambda: solve_shell(FLAT, gauge_pressure=1.0, held={"left": ("uz",)}, **BASE), ValueError, "rigid motion"),
    (lambda: solve_shell(ShellMesh(FLAT.nodes, np.r_[FLAT.triangles[:1, ::-1], FLAT.triangles[1:]],
                                   FLAT.boundary_edges), gauge_pressure=1.0, held={"left": "clamped"}, **BASE),
     ValueError, "consistently oriented"),
    (lambda: solve_shell(FLAT, force={99: (0, 0, 1.0)}, held={"left": "clamped"}, **BASE), ValueError, "vertex index"),
    (lambda: solve_shell(FLAT, prescribed={"left": (lambda q: np.zeros((len(q), 2)), lambda q: np.zeros((len(q), 3)))},
                         **BASE), ValueError, "shape (n, 3)"),
    (lambda: solve_shell(FLAT, youngs_modulus="1e6", poisson_ratio=0.3, thickness=0.01, held={"left": "clamped"}),
     TypeError, "SI numbers only"),
    (lambda: solve_shell(FLAT, gauge_pressure="1 Pa", held={"left": "clamped"}, **BASE), TypeError, "SI numbers only"),
    (lambda: solve_shell(rectangle_mesh(1.0, 1.0, 2, 2), held={"left": "clamped"}, **BASE), ValueError, "ShellMesh"),
    (lambda: planar_shell_mesh(rectangle_mesh(1.0, 1.0, 2, 2), orientation=np.diag([1.0, 1.0, -1.0])),
     ValueError, "proper"),
    (lambda: parametric_shell_mesh(lambda q: q, u_range=(0, 1), v_range=(0, 1), nx=2, ny=2), ValueError, "(n, 3)"),
    (lambda: parametric_shell_mesh(lambda q: np.c_[q, 0 * q[:, 0]], u_range=(0, 1), v_range=(0, 1), nx=0, ny=2),
     ValueError, "positive integer"),
])
def test_inputs_are_refused_with_a_reason(call, error, text):
    with pytest.raises(error, match=None) as info:
        call()
    assert text in str(info.value)


@pytest.mark.parametrize("backend", ["jax", "torch"])
def test_array_library_values_are_refused(backend):
    if backend == "jax":
        jnp = pytest.importorskip("jax.numpy")
        value = jnp.asarray(1e6)
    else:
        torch = pytest.importorskip("torch")
        value = torch.tensor(1e6)
    with pytest.raises(TypeError, match="NumPy or Python numbers"):
        solve_shell(FLAT, youngs_modulus=value, poisson_ratio=0.3, thickness=0.01, held={"left": "clamped"})
