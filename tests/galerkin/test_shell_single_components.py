# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shell edges that prescribe single components: the registered checks P2 to P8 and P11 of the engine."""
import warnings

import numpy as np
import pytest

from galerkin.laminate_crack_band import PlyFractureEnergy, solve_crack_band_shell
from galerkin.laminate_failure import PlyStrength
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import Mesh, ShellMesh, parametric_shell_mesh, rectangle_mesh
from galerkin.shell import planar_shell_mesh, solve_laminated_shell, solve_shell

E, NU, H = 70e9, 0.3, 2e-3
STEEL = dict(youngs_modulus=E, poisson_ratio=NU, thickness=H)
T = 0.131e-3


def ply(angle, thickness=T, **change):
    return OrthotropicPly(thickness=thickness, rotation=np.deg2rad(angle), **{**dict(
        youngs_modulus=(171.42e9, 9.08e9), poisson_ratio=0.32, shear_modulus=(5.29e9, 5.29e9, 3e9),
        linear_expansion_coefficient=(-5.5e-6, 25.8e-6)), **change})


def flat(width, height, nx, ny, seed=None):
    m = rectangle_mesh(width, height, nx, ny)
    p = np.array(m.nodes)
    if seed is not None:                                                 # move the inner nodes by up to 0.2 of a cell
        inside = (p[:, 0] > 0) & (p[:, 0] < width) & (p[:, 1] > 0) & (p[:, 1] < height)
        step = np.array([width / nx, height / ny])
        p[inside] += 0.4 * step * (np.random.default_rng(seed).random((int(inside.sum()), 2)) - 0.5)
    m = planar_shell_mesh(Mesh(p, m.triangles, m.boundary_edges))
    t = m.triangles
    every = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    x, y = (m.nodes[every][..., c] for c in (0, 1))
    sides = {"left": x == 0, "right": x == width, "bottom": y == 0, "top": y == height}
    return ShellMesh(m.nodes, t, {**{k: every[v.all(axis=1)] for k, v in sides.items()}, "all": every})


def tube(nx=8, ny=16, radius=0.1, length=0.2):
    return parametric_shell_mesh(lambda q: np.column_stack([radius * np.cos(q[:, 1]), radius * np.sin(q[:, 1]), q[:, 0]]),
                                 u_range=(0.0, length), v_range=(0.0, np.pi / 2), nx=nx, ny=ny)


# -- P2 ------------------------------------------------------------------------------------------------------------

def test_p2_six_components_one_by_one_equal_the_pair():
    mesh = tube()
    u = lambda p: 1e-4 * np.column_stack([p[:, 2], p[:, 0] ** 2, 1 + p[:, 1]])                          # noqa: E731
    r = lambda p: 1e-3 * np.column_stack([p[:, 0], 1 - p[:, 2], p[:, 1]])                               # noqa: E731
    single = {name: (lambda p, f=f, c=c: f(p)[:, c]) for f, names in ((u, ("ux", "uy", "uz")), (r, ("rx", "ry", "rz")))
              for c, name in enumerate(names)}
    a, b = (solve_shell(mesh, **STEEL, held={"left": "clamped"}, prescribed={"right": v}) for v in ((u, r), single))
    for name in ("displacement", "rotation", "membrane_force_per_width", "moment_per_width", "reaction_force"):
        assert np.array_equal(getattr(a, name), getattr(b, name)), name
    assert np.array_equal(a.support_moment["right"], b.support_moment["right"]) and np.abs(a.displacement).max() > 1e-5


# -- P3, P4 --------------------------------------------------------------------------------------------------------

def test_p3_p4_grips_that_leave_the_in_plane_rotation_free_shear_a_strip_uniformly():
    width, height, move = 12e-3, 4.5e-3, 1e-5
    mesh = flat(width, height, 48, 18, seed=3)
    layers = [ply(0.0, poisson_ratio=0.0)]
    held = {"all": ("uy", "uz", "rx", "ry"), "bottom": ("ux",)}
    exact = 92.3e6 / 5.29e9 / (move / height)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        found = [solve_crack_band_shell(
            mesh, layers=layers, tooth_count=10, material_axis=(1.0, 0.0, 0.0), held=held, prescribed={"top": top}, step_limit=2,
            strengths=PlyStrength(longitudinal_tensile_strength=2326.2e6, longitudinal_compressive_strength=1200.1e6,
                                  transverse_tensile_strength=62.3e6, transverse_compressive_strength=199.8e6,
                                  in_plane_shear_strength=92.3e6),
            fracture_energies=PlyFractureEnergy(
                fiber_tension_fracture_energy=81.5e3, fiber_compression_fracture_energy=106.3e3,
                matrix_tension_fracture_energy=277.4, matrix_compression_fracture_energy=1309.2, shear_fracture_energy=787.9))
            for top in ({"ux": move}, (lambda p: np.tile([move, 0.0, 0.0], (len(p), 1)), np.zeros_like))]
    free, clamped = (r.first_ply_load_factor / exact for r in found)
    assert abs(free - 1) <= 0.01 and clamped < 0.97
    r = solve_laminated_shell(mesh, layers=layers, material_axis=(1.0, 0.0, 0.0), held=held, prescribed={"top": {"ux": move}})
    force = 5.29e9 * move / height * width * T
    assert abs(r.support_force["top"][0] / force - 1) <= 1e-9 and abs(found[0].intact_load / move / force - 1) <= 1e-9


# -- P5 ------------------------------------------------------------------------------------------------------------

def balance(mesh, result):
    """|sum| over the largest term, of forces and of moments about the origin."""
    n = len(mesh.nodes)
    out = []
    for terms in ([*result.support_force.values(), *result.applied_force],
                  [*result.support_moment.values(), *np.cross(mesh.nodes[:n], result.applied_force)]):
        out.append(np.abs(np.sum(terms, axis=0)).max() / max(np.linalg.norm(v) for v in terms))
    return out


def reaction_cases():
    curved, plate, stack = tube(), flat(0.2, 0.1, 8, 6, seed=1), [ply(0.0, 5e-4), ply(35.0, 5e-4)]
    laminated = dict(layers=stack, material_axis=(0.3, 0.2, 1.0))
    yield "pressure", curved, solve_shell(curved, **STEEL, gauge_pressure=2e5, held={"left": "clamped", "bottom": ("uy", "rx", "rz")})
    yield "point force", curved, solve_shell(curved, **STEEL, force={70: (30.0, -20.0, 50.0)}, held={"left": ("ux", "uy", "uz")},
                                             held_vertices={8: ("ux", "uy")})
    yield "moved edge", curved, solve_laminated_shell(curved, **laminated, held={"left": "clamped"},
                                                      prescribed={"right": {"uz": 1e-4, "rx": lambda p: 0.1 * p[:, 0]}})
    yield "heated", curved, solve_laminated_shell(curved, **laminated, held={"left": "clamped", "right": ("uz",)},
                                                  temperature_change=80.0, temperature_gradient=1e4)
    yield "moved edge, flat", plate, solve_shell(plate, **STEEL, held={"left": "clamped"},
                                                 prescribed={"right": {"uz": 1e-3, "ry": 0.01}})


def test_p5_supports_and_loads_balance():
    for name, mesh, result in reaction_cases():
        force, moment = balance(mesh, result)
        assert max(np.abs(v).max() for v in result.support_force.values()) > 1.0, name
        assert force <= 1e-9 and moment <= 1e-9, (name, force, moment)


# -- P6, P7 --------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("seed", [None, 5], ids=["regular", "disturbed"])
@pytest.mark.parametrize("kind", ["isotropic", "[0/90]s"])
def test_p6_p7_ends_that_only_turn_bend_a_strip_to_a_parabola(kind, seed):
    length, width, a = 0.1, 0.03, 0.01
    mesh = flat(length, width, 12, 4, seed)
    held = {"bottom": ("uy", "rx"), "top": ("uy", "rx")}
    corner = [int(np.argmin(np.linalg.norm(mesh.nodes - [x, 0, 0], axis=1))) for x in (0.0, length)]
    supports = dict(held=held, held_vertices={corner[0]: ("ux", "uz", "rz"), corner[1]: ("uz",)},
                    prescribed={"left": {"ry": a}, "right": {"ry": -a}})
    if kind == "isotropic":
        r, d = solve_shell(mesh, **STEEL, **supports), E * H ** 3 / 12 / (1 - NU ** 2)
    else:
        layers = [ply(v) for v in (0, 90, 90, 0)]
        r = solve_laminated_shell(mesh, layers=layers, material_axis=(1.0, 0.0, 0.0), **supports)
        e1, e2, nu = 171.42e9, 9.08e9, 0.32
        q1, q2 = (e / (1 - nu ** 2 * e2 / e1) for e in (e1, e2))
        d = 2 / 3 * T ** 3 * (q1 * 7 + q2)
    x = mesh.nodes[:, 0]
    # ry = -dw/dx, so ends turned by (a, -a) lower the middle
    exact = -a * x * (length - x) / length
    assert np.abs(r.displacement[:len(x), 2] - exact).max() <= 1e-9 * np.abs(exact).max()
    moment = d * 2 * a / length * width
    assert abs(r.support_moment["left"][1] / moment - 1) <= 1e-9
    assert abs(r.support_moment["right"][1] / moment + 1) <= 1e-9
    assert np.abs(r.shear_force_per_width).max() <= 1e-9 * moment / width / length


# -- P8 ------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("supports, motions", [
    (dict(held={"left": ("rx", "ry", "rz")}, prescribed={"right": {"ry": 0.01}}), ["move along x", "move along y", "move along z"]),
    (dict(held={"left": ("ux", "uz", "ry", "rx", "rz")}), ["move along y"]),
    (dict(held={"left": ("ux", "uy", "uz")}), ["turn about the axis along y through (0, 0.05, 0)"]),
    (dict(held_vertices={0: ("ux", "uy", "uz")}), ["turn about the axis along x through (0.1, 0, 0)",
                                                    "turn about the axis along y through (0, 0.05, 0)",
                                                    "turn about the axis along z through (0, 0, 0)"]),
    (dict(prescribed={"right": {"uz": 1e-3}}, held={"left": ("uz",)}), ["move along x", "move along y",
                                                                       "turn about the axis along z through (0.1, 0.05, 0)"])],
    ids=["only rotations", "slides", "hinge", "ball", "lifted"])
def test_p8_a_free_rigid_motion_is_named(supports, motions):
    with pytest.raises(ValueError, match="supports leave a rigid motion of the shell free") as error:
        solve_shell(flat(0.2, 0.1, 4, 2), **STEEL, **supports)
    text = str(error.value)
    assert text.count("it can ") == len(motions) and all("it can " + m in text for m in motions), text


# -- P10 (engine), P11 ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("entry, words", [
    ({}, "is empty"), ({"uw": 1.0}, "unknown component 'uw'"), ({"ux": np.nan}, "non-finite"), ({"ux": True}, "must be a number"),
    ({"ux": lambda p: p}, "must return shape"), ({"uy": 1e-3}, r"held\['bottom'\] and prescribed\['right'\] give uy different")])
def test_p10_the_engine_refuses_by_name(entry, words):
    with pytest.raises(ValueError, match=words):
        solve_shell(flat(0.2, 0.1, 4, 2), **STEEL, held={"left": "clamped", "bottom": ("uy",)}, prescribed={"right": entry})


def test_p11_a_pair_that_overrides_a_held_component_at_a_corner_warns_and_keeps_its_numbers():
    mesh, zero = flat(0.2, 0.1, 4, 2), np.zeros_like
    move = lambda p: np.tile([0.0, 1e-3, 0.0], (len(p), 1))                                             # noqa: E731
    kw = dict(held={"left": "clamped", "bottom": ("uy",)}, prescribed={"right": (move, zero)})
    with pytest.warns(UserWarning, match=r"held\['bottom'\] and prescribed\['right'\] give uy different values, 0 and 0.001, "
                      r"at their common point \(0.2, 0, 0\); the second one is used") as caught:
        r = solve_shell(mesh, **STEEL, **kw)
    assert len(caught) == 1
    assert r.displacement[int(np.argmin(np.linalg.norm(mesh.nodes - [0.2, 0, 0], axis=1))), 1] == 1e-3
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        solve_shell(mesh, **STEEL, held={"left": "clamped", "bottom": ("uz",)}, prescribed={"right": (move, zero)})


# -- P12, P13 ------------------------------------------------------------------------------------------------------

def sheets(directions, n=6, size=0.1):
    """Square sheets that share the edge x = z = 0, 0 <= y <= size, one per direction."""
    points, index, triangles = [], {}, []

    def node(p):
        key = tuple(np.round(p, 9))
        if key not in index:
            index[key] = len(points)
            points.append(p)
        return index[key]

    at = np.linspace(0.0, size, n + 1)
    for d in directions:
        grid = [[node(np.array([0.0, y, 0.0]) + np.array(d) * x) for y in at] for x in at]
        for i in range(n):
            for j in range(n):
                a, b, c, e = grid[i][j], grid[i + 1][j], grid[i + 1][j + 1], grid[i][j + 1]
                triangles += [[a, b, c], [a, c, e]]
    p, t = np.array(points), np.array(triangles)
    edges = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    return ShellMesh(p, t, {"end": edges[np.isclose(p[edges][..., 0], size).all(axis=1)],
                            "tip": edges[np.isclose(p[edges][..., 2], size).all(axis=1)]})


def test_p12_a_t_joint_is_refused_by_name():
    mesh = sheets([(1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 0.0, 1.0)])
    strengths = PlyStrength(longitudinal_tensile_strength=1e9, longitudinal_compressive_strength=1e9,
                            transverse_tensile_strength=1e8, transverse_compressive_strength=1e8, in_plane_shear_strength=1e8)
    energies = PlyFractureEnergy(**{f"{k}_fracture_energy": 1e9 for k in (
        "fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear")})
    load = dict(held={"end": "clamped"}, prescribed={"tip": {"uz": 1e-5}})
    with pytest.raises(ValueError, match="an edge is shared by more than two triangles"):
        solve_shell(mesh, **STEEL, **load)
    with pytest.raises(ValueError, match="an edge is shared by more than two triangles"):
        solve_crack_band_shell(mesh, layers=[ply(0.0)], strengths=strengths, fracture_energies=energies, tooth_count=28,
                               material_axis=(1.0, 0.0, 1.0), **load)


def test_p13_supports_and_loads_balance_across_a_fold():
    mesh = sheets([(1.0, 0.0, 0.0), (0.0, 0.0, 1.0)])
    result = solve_shell(mesh, **STEEL, held={"end": "clamped"}, prescribed={"tip": {"ux": 1e-4}}, traction=(300.0, 0.0, -1e3))
    assert abs(result.support_force["tip"][0]) > 0.1 and max(balance(mesh, result)) <= 1e-9


@pytest.mark.parametrize("single", [True, False])
def test_rounding_at_a_corner_is_not_a_second_value(single):
    """sin(pi) is 1.2e-16, not 0: against a side held at 0 it is the same value, by either form, without a word."""
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], p[:, 1], 0 * p[:, 0]], 1), u_range=(0, 0.2), v_range=(0, 0.1), nx=8, ny=4)
    wave = lambda p: 1e-3 * np.sin(np.pi * p[:, 0] / 0.2)                                            # noqa: E731
    entry = {"uz": wave} if single else (lambda p: np.stack([0 * p[:, 0], 0 * p[:, 0], wave(p)], 1), lambda p: 0 * p)
    call = dict(youngs_modulus=70e9, poisson_ratio=0.3, thickness=1e-3,
                held={"left": ("ux", "uy", "uz"), "right": ("uz",), "bottom": ("uz",)})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = solve_shell(mesh, prescribed={"top": entry}, **call)
    assert np.abs(r.displacement[:, 2]).max() == pytest.approx(1e-3, rel=1e-9)
    # a difference of a millionth of the values is still told
    off = {"uz": lambda p: wave(p) + 1e-9}
    with pytest.raises(ValueError, match="different values"):
        solve_shell(mesh, prescribed={"top": off}, **call)
