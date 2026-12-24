# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.shell_path: large displacements of shells, against elastica, series and published values.

The references are computed apart from the solver (docs/packages/galerkin/shell_path.md); numbers without a formula here come
from the scripts of the registered study."""
import warnings

import numpy as np
import pytest
from scipy.special import ellipk

from galerkin import _shell_corotational as corotational
from galerkin import shell
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly
from galerkin.mesh import ShellMesh, parametric_shell_mesh
from galerkin.plate_shell_buckling import solve_laminated_shell_buckling
from galerkin.shell_path import ShellPathWarning, imperfect_mesh, solve_laminated_shell_path

E, H = 1e9, 0.01
STRIP = [IsotropicPly(thickness=H, youngs_modulus=E, poisson_ratio=0.0)]
STIFF = E * H ** 3 / 12


def _tape(rotation):
    return OrthotropicPly(thickness=1e-3, youngs_modulus=(130e9, 9e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3e9),
                          rotation=rotation, linear_expansion_coefficient=(0.0, 3e-5))


def _flat(length, width, nx, ny, height=lambda p: 0.0 * p[:, 0]):
    return parametric_shell_mesh(lambda p: np.stack([p[:, 0], p[:, 1], height(p)], 1), u_range=(0, length),
                                 v_range=(0, width), nx=nx, ny=ny)


def _fold(n=4):
    return parametric_shell_mesh(lambda p: np.stack([np.minimum(p[:, 0], 0.1), p[:, 1], np.maximum(p[:, 0] - 0.1, 0)], 1),
                                 u_range=(0, 0.2), v_range=(0, 0.2), nx=n, ny=n)


def _shares(mesh, tag, total):
    """{vertex: force} of a line force on an edge."""
    out = {}
    length = sum(np.linalg.norm(mesh.nodes[a] - mesh.nodes[b]) for a, b in mesh.boundary_edges[tag])
    for a, b in mesh.boundary_edges[tag]:
        part = np.linalg.norm(mesh.nodes[a] - mesh.nodes[b]) / (2 * length)
        for v in (int(a), int(b)):
            out[v] = out.get(v, 0.0) + part * np.asarray(total, dtype=float)
    return {v: tuple(f) for v, f in out.items()}


def _path(*args, **kwargs):
    with warnings.catch_warnings(record=True) as said:
        warnings.simplefilter("always")
        result = solve_laminated_shell_path(*args, **kwargs)
    return result, [str(w.message) for w in said if issubclass(w.category, ShellPathWarning)]


# -- the element -------------------------------------------------------------------------------------------------

def _facets(mesh):
    geo = shell.ShellGeometry(mesh)
    c, s = shell.material_rotation(geo, (1.0, 0.4, 0.2))
    section = shell.facet_section(c, s, shell.layer_section([_tape(0.0), _tape(0.7)], 5 / 6))
    stiffness, _ = shell.laminate_local_stiffness(geo, *section[:4])
    heat = shell.thermal_load(geo, None, None, 0, section[4], -50.0, None)
    along = geo.nodes3[geo.edges[:, 1]] - geo.nodes3[geo.edges[:, 0]]
    along /= np.linalg.norm(along, axis=1)[:, None]
    return corotational.Facets(geo, stiffness, heat, np.stack([along, np.cross(geo.edge_normal, along)], axis=2))


def _turned(facets, angle, amount, seed=0):
    """A rigid turn with random displacements, shifts and rotations of the points on top."""
    rng = np.random.default_rng(seed)
    axis = np.array([0.3, -0.5, 0.8]) / np.linalg.norm([0.3, -0.5, 0.8])
    turn, x, n = corotational.rotation(axis * angle), facets.points, facets.nodes
    move = x @ turn.T - x + 0.002 * amount * rng.standard_normal(x.shape)
    move[n:] = 0.001 * amount * rng.standard_normal(move[n:].shape) * [1.0, 1.0, 0.0]
    each = corotational.rotation(amount * rng.standard_normal(x.shape)) @ turn
    return np.concatenate([move, corotational._log(each - np.eye(3))], axis=1).ravel()


@pytest.mark.parametrize("angle, amount", [(0.0, 0.05), (1.0, 0.05), (2.2, 0.1)])
def test_force_and_stiffness_are_the_derivatives_of_the_energy(angle, amount):
    facets = _facets(_fold(2))
    y = _turned(facets, angle, amount)
    n = len(y)
    along = np.random.default_rng(1).standard_normal(n) * np.tile([0.02] * 3 + [1.0] * 3, n // 6)
    along[facets.unused] = 0.0
    gather = lambda e: np.bincount(facets.dofs.ravel(), e.ravel(), n)                       # noqa: E731
    step = 1e-4
    slope = lambda f: (8 * (f(step) - f(-step)) - (f(2 * step) - f(-2 * step))) / (12 * step)   # noqa: E731
    force, stiffness = facets.evaluate(y)
    assert slope(lambda t: facets.energy(y + t * along)) == pytest.approx(gather(force) @ along, rel=1e-9)
    change = gather(np.einsum("tij,tj->ti", stiffness, along[facets.dofs]))
    found = slope(lambda t: gather(facets.evaluate(y + t * along, stiffness=False)[0]))
    assert np.linalg.norm(found - change) < 1e-9 * np.linalg.norm(change)
    assert np.abs(stiffness - np.swapaxes(stiffness, 1, 2)).max() < 1e-12 * np.abs(stiffness).max()
    assert np.abs(gather(force)[facets.unused]).max() < 1e-12 * np.abs(force).max()
    # the temperature's part of the force, by itself
    whole, heat = gather(force), facets.h
    push = gather(facets.evaluate(y, push=heat)[0])
    facets.h = 0.0 * heat
    assert np.abs(gather(facets.evaluate(y)[0]) - push - whole).max() < 1e-10 * np.abs(whole).max()


def test_a_rigid_motion_changes_neither_energy_nor_forces():
    facets = _facets(_fold(2))
    y, n = _turned(facets, 0.0, 0.05), facets.nodes
    turn = corotational.rotation(np.array([0.6, -0.5, 0.62]))
    before = y.reshape(-1, 6)
    after = before.copy()                                                    # the shifts turn with their edges
    after[:n, :3] = (facets.points[:n] + before[:n, :3]) @ turn.T - facets.points[:n] + [1.0, 2.0, 3.0]
    after[:, 3:] = corotational._log(turn @ corotational.rotation(before[:, 3:]) - np.eye(3))
    z = after.ravel()
    assert np.abs(facets.displacement(z) + facets.points - (facets.points + facets.displacement(y)) @ turn.T - [1, 2, 3]).max() < 1e-13
    assert facets.energy(z) == pytest.approx(facets.energy(y), rel=1e-11)
    old, new = (facets.evaluate(v, stiffness=False)[0].reshape(-1, 6, 6)[:, :3, :3] for v in (y, z))
    assert np.abs(new - old @ turn.T).max() < 1e-10 * np.abs(old).max()


# -- paths -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("load, held", [
    (dict(gauge_pressure=1e-4), {"left": "clamped", "right": ("uz",)}),
    (dict(traction=(1e-4, 2e-4, -1e-4)), {"left": "clamped"}),
    (dict(prescribed={"right": {"ux": 1e-11, "uy": -2e-11}}), {"left": "clamped"}),
    (dict(traction=(1e-4, 0.0, 1e-4), temperature_change=1e-7), {"left": "clamped"})])
def test_a_small_load_gives_the_linear_shell(load, held):
    common = dict(layers=[_tape(0.0), _tape(np.pi / 2)], material_axis=(1.0, 0.4, 0.2), held=held)
    linear = shell.solve_laminated_shell(_fold(), **common, **load)
    if "gauge_pressure" in load:
        load = dict(load, pressure_load="fixed_direction")
    path, said = _path(_fold(), **common, **load, load_factors=[1.0])
    assert not said and path.end == "load_factors" and path.negative_eigenvalue_count.max() == 0
    for name in ("displacement", "rotation", "membrane_force_per_width", "moment_per_width"):
        a, b = getattr(path, name)[-1], getattr(linear, name)
        assert np.abs(a - b).max() < 1e-6 * np.abs(b).max(), name
    for name in ("support_force", "support_moment"):
        a, b = getattr(path, name)["left"][-1], getattr(linear, name)["left"]
        assert np.abs(a - b).max() < 1e-6 * np.abs(b).max(), name


@pytest.mark.parametrize("name, held", [("inclined", {"left": "clamped", "right": ("uz",)}),
                                        ("inclined", {"left": "clamped", "right": ("uz",), "top": ("ux", "uz")}),
                                        ("roof", {"left": "clamped", "bottom": ("uz",)})])
def test_a_small_load_gives_the_linear_shell_where_edges_are_held_at_an_angle(name, held):
    """Partly held edges whose normal is neither along nor across what is held: the same constraints, the same support forces."""
    shapes = {"inclined": lambda p: np.stack([p[:, 0], p[:, 1], 0.5 * p[:, 0]], 1),
              "roof": lambda p: np.stack([np.sin(p[:, 0]), p[:, 1], np.cos(p[:, 0])], 1)}
    mesh = parametric_shell_mesh(shapes[name], u_range=(0, 0.8), v_range=(0, 1), nx=5, ny=5)
    common = dict(layers=[IsotropicPly(thickness=H, youngs_modulus=E, poisson_ratio=0.3)], material_axis=(1.0, 0.1, 0.2), held=held,
                  traction=(1e-5, 2e-5, -1e-5))
    linear = shell.solve_laminated_shell(mesh, **common)
    path, said = _path(mesh, **common, load_factors=[1.0])
    assert not said
    for found, right in ((path.displacement[-1], linear.displacement), (path.moment_per_width[-1], linear.moment_per_width),
                         *((path.support_force[k][-1], linear.support_force[k]) for k in held)):
        scale = np.abs(right).max() if right.ndim > 1 else max(np.abs(v).max() for v in linear.support_force.values())
        assert np.abs(found - right).max() < 3e-6 * scale


@pytest.mark.parametrize("hold", [("uz",), ("uz", "rx"), ("uz", "rx", "rz")])
def test_midpoints_of_a_held_edge_stay_on_their_chord_when_the_edge_turns(hold):
    """Held in space by uz alone, they left it along the normal: the end of the strip bent as no edge of a shell can."""
    mesh = _flat(1.0, 0.4, 8, 2)
    path, _ = _path(mesh, layers=[IsotropicPly(thickness=H, youngs_modulus=E, poisson_ratio=0.3)], material_axis=(1.0, 0, 0),
                    held={"left": ("ux", "uz", "rx", "rz"), "right": hold}, held_vertices={0: ("uy",)},
                    prescribed={"left": {"ry": np.pi / 2}, "right": {"ry": -np.pi / 2}}, load_factors=[0.25, 0.5, 0.75, 1.0])
    assert path.end == "load_factors" and path.negative_eigenvalue_count.max() == 0
    geo, n = shell.ShellGeometry(mesh), len(mesh.nodes)
    for state in range(5):
        x = geo.p2_points() + path.displacement[state]
        normal = np.einsum("eij,ej->ei", corotational.rotation(path.rotation[state, n:]), geo.edge_normal)
        off = x[n:] - x[geo.edges].mean(axis=1)
        assert np.abs(np.einsum("ei,ei->e", normal, off)).max() < 1e-13
    ends = np.flatnonzero(mesh.nodes[:, 0] == 1.0)
    assert 1.0 + path.displacement[-1, ends, 0] == pytest.approx(2 / np.pi, rel=0.03)


# -- temperature -------------------------------------------------------------------------------------------------

def _heated_plate(imperfection, ratio, n=8):
    """A hinged square plate, held within its plane and heated to ``ratio`` times its buckling temperature: w/h of its middle."""
    e, nu, alpha = 70e9, 0.3, 23e-6
    critical = np.pi ** 2 * H ** 2 / 6 / (1 + nu) / alpha
    mesh = _flat(1.0, 1.0, n, n, lambda p: imperfection * H * np.sin(np.pi * p[:, 0]) * np.sin(np.pi * p[:, 1]))
    middle = (n + 1) * (n // 2) + n // 2
    path, said = _path(mesh, layers=[IsotropicPly(thickness=H, youngs_modulus=e, poisson_ratio=nu, linear_expansion_coefficient=alpha)],
                       material_axis=(1.0, 0, 0), force={middle: (0, 0, 1e-9)}, load_factors=[1.0], temperature_change=ratio * critical,
                       held={"left": ("ux", "uz", "rx"), "right": ("ux", "uz", "rx"), "bottom": ("uy", "uz", "ry"), "top": ("uy", "uz", "ry")})
    return path, said, path.displacement[0, middle, 2] / H


@pytest.mark.parametrize("imperfection, ratio, series", [(0.3, 2, 0.7221), (0.8, 3, 0.7619), (-0.8, 3, -0.7619), (1.2, 14, 1.9499)])
def test_a_heated_plate_bends_to_the_side_of_its_imperfection(imperfection, ratio, series):
    """Applied in one go, the temperature brought plates to the other side, or to another shape, with no word of it. The
    values: a double sine series of the von Karman plate (studies/shell_path_judgement.py); 16 x 16 cells come within 0.9 %."""
    path, said, w = _heated_plate(imperfection, ratio)
    assert w == pytest.approx(series, rel=0.035)
    assert not said and path.negative_eigenvalue_count.max() == 0 and path.temperature_critical_points == ()


def test_a_perfect_heated_plate_tells_where_it_buckles():
    """It does not move at all before: its steps have no direction, and rounding is not taken for one."""
    path, said, _ = _heated_plate(0.0, 1.5)
    point, = path.temperature_critical_points
    linear = solve_laminated_shell_buckling(
        _flat(1.0, 1.0, 8, 8), layers=[IsotropicPly(thickness=H, youngs_modulus=70e9, poisson_ratio=0.3)], material_axis=(1.0, 0, 0),
        membrane_force_per_width=-np.diag([1.0, 1.0, 0.0]) * 1.5 * np.pi ** 2 * 70e9 * H ** 3 / 6 / 0.91,
        held={"left": ("ux", "uz", "rx"), "right": ("ux", "uz", "rx"), "bottom": ("uy", "uz", "ry"), "top": ("uy", "uz", "ry")})
    assert point.kind == "bifurcation" and point.load_factors == pytest.approx((linear.load_factor[0],) * 2, abs=2e-3)
    assert path.negative_eigenvalue_count[0] == 1 and "as the temperatures come up, the shell passes" in said[0]
    assert not any("changed branch" in text for text in said)


def test_an_unsymmetric_laminate_passes_its_bifurcation_as_it_cools():
    """[0/90], held at its middle: beside the bifurcation no short step converges, and the path steps over it."""
    mesh = _flat(0.1, 0.1, 4, 4)
    plies = [OrthotropicPly(thickness=2e-4, youngs_modulus=(130e9, 9e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3e9),
                            rotation=a, linear_expansion_coefficient=(0.0, 3e-5)) for a in (0.0, np.pi / 2)]
    path, said = _path(mesh, layers=plies, material_axis=(1.0, 0, 0), held_vertices={12: "clamped"}, force={24: (0, 0, 1e-12)},
                       temperature_change=-100.0, load_factors=[1.0])
    assert [p.kind for p in path.temperature_critical_points] == ["bifurcation"] and "as the temperatures come up" in said[0]


def test_a_strip_rolls_into_a_half_circle():
    width, ends = 0.1, ("ux", "uy", "uz", "rx", "rz")
    path, _ = _path(_flat(1.0, width, 8, 1), layers=STRIP, material_axis=(1.0, 0, 0), held={"left": ends, "right": ("uz", "rx", "rz")},
                    prescribed={"left": {"ry": np.pi / 2}, "right": {"ry": -np.pi / 2}}, load_factors=[0.25, 0.5, 0.75, 1.0])
    assert abs(path.support_moment["right"][-1, 1]) == pytest.approx(STIFF * np.pi * width, rel=1e-8)
    right = 8                                                      # vertex at (1, 0)
    assert 1.0 + path.displacement[-1, right, 0] == pytest.approx(2 / np.pi, rel=0.01)
    assert abs(path.support_force["right"][-1]).max() < 1e-6 * STIFF
    assert path.prescribed_value_work[-1] == pytest.approx(STIFF * np.pi ** 2 * width, rel=1e-8)           # moment times angle
    assert path.largest_strain.max() == pytest.approx(np.pi * H / 2, rel=0.01)


def test_a_buckled_strut_carries_more_as_elastica_says():
    width = 0.1
    mesh = _flat(1.0, width, 16, 2)
    mesh = imperfect_mesh(mesh, displacement=np.outer(np.sin(np.pi * mesh.nodes[:, 0]), [0, 0, 1.0]), imperfection_amplitude=1e-4)
    euler = np.pi ** 2 * STIFF * width
    path, said = _path(mesh, layers=STRIP, material_axis=(1.0, 0, 0), held={"left": ("ux", "uy", "uz", "rx", "rz"), "right": ("uz", "rx", "rz")},
                       force=_shares(mesh, "right", (-euler, 0, 0)), first_load_factor_step=0.2, stop_load_factor=1.04)
    assert not said and path.end == "stop_load_factor" and path.load_factor[-1] == pytest.approx(1.04, rel=1e-12)
    slope = np.abs(path.rotation[:, 16, 1])
    loads = [np.interp(a, slope, path.load_factor) for a in (0.25, 0.5)]
    assert loads[1] > loads[0] + 0.02
    assert loads[1] == pytest.approx((2 * ellipk(np.sin(0.25) ** 2) / np.pi) ** 2, rel=0.005)


def _arch(n, **options):
    """Half of a hinged arch strip, radius 1, half angle 0.16; no shear flexibility, as the elastica of its reference."""
    mesh = parametric_shell_mesh(lambda p: np.stack([np.sin(p[:, 0]), p[:, 1], np.cos(p[:, 0])], 1), u_range=(0, 0.16),
                                 v_range=(0, 0.08), nx=n // 2, ny=max(1, n // 4))
    ply = [OrthotropicPly(thickness=H, youngs_modulus=(E, E), poisson_ratio=0.0, shear_modulus=(E / 2, 1e3 * E, 1e3 * E))]
    path, said = _path(mesh, layers=ply, material_axis=(1.0, 0, 0.1), force=_shares(mesh, "left", (0, 0, -4000.0 * 0.08 / 2)),
                       held={"left": ("ux", "uy", "ry", "rz"), "right": ("ux", "uy", "uz", "rx", "rz")}, **options)
    return path, said


def test_a_shallow_arch_snaps_through_at_the_loads_of_elastica():
    path, said = _arch(16, stop_load_factor=None, stop_displacement=(0, "uz", -0.0315), first_load_factor_step=0.02, largest_step=5e-4)
    assert path.end == "stop_displacement" and path.displacement[-1, 0, 2] == pytest.approx(-0.0315, rel=1e-6)
    assert [p.kind for p in path.critical_points] == ["limit", "limit"]
    load, first = 4000.0 * path.load_factor, path.critical_points[0].step + 1
    assert load[:first + 1].max() == pytest.approx(3668.15, rel=0.01)       # N/m, shooting for the extensible elastica
    assert load.min() == pytest.approx(-687.51, rel=0.02)
    assert path.highest_stable_load_factor == pytest.approx(3668.15 / 4000.0, rel=0.03)
    assert "unstable from load factor" in said[0] and "imperfection" not in said[0]


def _whole_arch(half_angle, load, sideways, **options):
    """A hinged arch strip of radius 1, its middle pushed down with a little of the load sideways."""
    mesh = parametric_shell_mesh(lambda p: np.stack([np.sin(p[:, 0]), p[:, 1], np.cos(p[:, 0])], 1),
                                 u_range=(-half_angle, half_angle), v_range=(0, 0.05), nx=16, ny=1)
    middle = np.flatnonzero(np.abs(mesh.nodes[:, 0]) < 1e-9)
    ends = ("ux", "uy", "uz", "rx", "rz")
    options.setdefault("stop_displacement", (int(middle[0]), "uz", -0.015))
    path, said = _path(mesh, layers=STRIP, material_axis=(1.0, 0, 0.1), held={"left": ends, "right": ends}, stop_load_factor=None,
                       force={int(v): (sideways * load / 2, 0.0, -load / 2) for v in middle}, **options)
    return path, said, path.displacement[:, middle[0], 2]


def test_a_step_does_not_turn_back_along_the_path():
    """Without the rule about the chord the second step went back to the start, past both the count and the halfway state."""
    path, _, down = _whole_arch(0.24, 3183.0, 0.03, first_load_factor_step=0.1)
    assert path.end == "stop_displacement" and np.all(np.diff(down[:6]) < 0)
    assert path.critical_points[0].kind == "limit" and path.critical_points[0].load_factors[0] == pytest.approx(0.0557, rel=0.02)


def test_a_step_does_not_leap_over_a_snap_through():
    """Without it the first step, eight times the limit load, landed beyond the snap-through without a word of it."""
    path, said, down = _whole_arch(0.16, 7161.0, 0.001, first_load_factor_step=0.2)
    assert path.critical_points[0].kind == "limit" and path.critical_points[0].load_factors[0] == pytest.approx(0.0241, rel=0.02)
    assert "unstable from load factor" in said[0] and np.abs(np.diff(down)).max() < 0.005


def test_a_path_that_returns_to_an_earlier_state_is_told():
    """The states of a circle: the rule of the frame's path (galerkin.frame3d), taken over."""
    from types import SimpleNamespace

    from galerkin import shell_path

    def followed(turns):
        states = [SimpleNamespace(y=np.array([np.cos(a), np.sin(a)]), level=0.0, count=0, certain=True, weighted=np.ones(2))
                  for a in np.linspace(0, 2 * np.pi * turns, round(40 * turns) + 1)]
        path = shell_path._Path(SimpleNamespace(weight=np.ones(2)), states[0])
        for state in states[1:]:
            path.add(state, True)
            path.look_back()
        return path.came_back

    assert followed(0.9) is None and followed(1.5) == (40, 0)


@pytest.mark.parametrize("sideways, levels, snaps", [(0.03, [0.02, 0.04, 0.3, 1.0], 177.0), (0.1, [0.05, 0.5], 173.0)])
def test_a_load_reached_by_a_jump_is_not_the_highest_stable_one(sideways, levels, snaps):
    """Given load factors carry the arch over its snap-through to a stable branch, so no state is unstable. The field said 3000
    and 1500 N, the last loads, where the arch snaps at 177 and 173 N."""
    mesh = parametric_shell_mesh(lambda p: np.stack([np.sin(p[:, 0]), p[:, 1], np.cos(p[:, 0])], 1), u_range=(-0.24, 0.24),
                                 v_range=(0, 0.05), nx=16, ny=1)
    ends = ("ux", "uy", "uz", "rx", "rz")
    path, said = _path(mesh, layers=STRIP, material_axis=(1.0, 0, 0.1), held={"left": ends, "right": ends}, load_factors=levels,
                       force={int(v): (1500.0 * sideways, 0.0, -1500.0) for v in np.flatnonzero(np.abs(mesh.nodes[:, 0]) < 1e-9)})
    assert path.unsure_steps and any("changed branch" in text for text in said)
    assert 3000.0 * path.highest_stable_load_factor == pytest.approx(snaps, rel=0.01)


def test_a_leap_past_a_change_of_stability_is_listed_and_the_kind_left_open():
    mesh = parametric_shell_mesh(lambda p: np.stack([np.sin(p[:, 0]), p[:, 1], np.cos(p[:, 0])], 1), u_range=(-0.2, 0.2),
                                 v_range=(0, 0.05), nx=16, ny=1)
    ends = ("ux", "uy", "uz", "rx", "rz")
    middle = np.flatnonzero(np.abs(mesh.nodes[:, 0]) < 1e-9)
    path, said = _path(mesh, layers=STRIP, material_axis=(1.0, 0, 0.1), held={"left": ends, "right": ends}, load_factors=[0.05, 0.5],
                       force={int(v): (150.0, 0.0, -1500.0) for v in middle})
    leap = int(np.abs(np.diff(path.displacement[:, middle[0], 2])).argmax()) + 1
    assert leap in path.unsure_steps
    assert path.critical_points[0].kind == "limit or bifurcation" and "Leave out load_factors" in said[0]


def test_an_uncertain_count_is_marked():
    """Large matrices that refuse diagonal pivots: only the eigenvalues nearest zero are seen."""
    import scipy.sparse as sp

    from galerkin import shell_path

    n = shell_path.DENSE + 2
    pair = sp.lil_matrix(sp.identity(n))
    pair[0, 0] = pair[1, 1] = 1e-20
    pair[0, 1] = pair[1, 0] = 1.0
    factor = shell_path._Factor(sp.csc_matrix(pair))
    factor.negative()
    assert not factor.certain
    sure = shell_path._Factor(sp.identity(n, format="csc"))
    assert sure.negative() == 0 and sure.certain


def test_load_control_does_not_pass_a_limit_point_in_silence():
    path, said = _arch(8, load_factors=[0.4, 0.8, 1.2])
    assert said and (path.unsure_steps or path.end == "not_converged")


def _plate(imperfection=0.0, n=4):
    mesh = _flat(1.0, 1.0, n, n, lambda p: imperfection * np.sin(np.pi * p[:, 0]) * np.sin(np.pi * p[:, 1]))
    held = {"left": ("ux", "uz", "rx"), "right": ("uz", "rx"), "bottom": ("uz", "ry"), "top": ("uz", "ry")}
    return mesh, dict(layers=[IsotropicPly(thickness=H, youngs_modulus=E, poisson_ratio=0.3)], material_axis=(1.0, 0, 0), held=held,
                      held_vertices={0: ("uy",)})


def test_a_perfect_plate_reports_its_bifurcation_and_an_imperfect_one_buckles():
    mesh, common = _plate()
    force = _shares(mesh, "right", (-1.0, 0, 0))
    critical = solve_laminated_shell_buckling(mesh, force=force, **common).load_factor[0]
    force = {v: tuple(critical * np.array(f)) for v, f in force.items()}
    path, said = _path(mesh, force=force, first_load_factor_step=0.15, stop_load_factor=1.2, **common)
    point, = path.critical_points
    assert point.kind == "bifurcation" and point.negative_eigenvalue_counts == (0, 1)
    assert point.load_factors[1] - point.load_factors[0] < 1e-3 and point.load_factors == pytest.approx((1.0, 1.0), abs=3e-3)
    assert path.unstable_from == point.load_factors[1] and path.highest_stable_load_factor == point.load_factors[0]
    assert "bifurcation" in said[0] and "imperfect_mesh" in said[0]

    bent, _ = _plate(1e-4 * H)
    path, said = _path(bent, force=force, first_load_factor_step=0.15, stop_load_factor=1.2, **common)
    assert not said and path.negative_eigenvalue_count.max() == 0 and path.critical_points == ()
    assert np.abs(path.displacement[-1, :, 2]).max() > 0.5 * H


def test_supports_balance_the_loads_on_the_deformed_shell():
    mesh = _fold()
    common = dict(layers=[_tape(0.0), _tape(np.pi / 2)], material_axis=(1.0, 0.4, 0.2))
    load = (4e3, 2e3, -3e3)
    path, _ = _path(mesh, traction=load, held={"left": ("ux", "uy", "uz", "rx"), "right": ("uz", "uy")},
                    temperature_change=-40.0, load_factors=[1.0], **common)
    assert np.abs(path.displacement[-1]).max() > 1e-3
    vertex = shell.surface_load(shell.ShellGeometry(mesh), None, load)
    x = mesh.nodes + path.displacement[-1, :len(mesh.nodes)]
    force = sum(path.support_force.values())[-1] + vertex.sum(axis=0)
    moment = sum(path.support_moment.values())[-1] + np.cross(x, vertex).sum(axis=0)
    assert np.abs(force).max() < 1e-8 * np.abs(vertex).sum()
    assert np.abs(moment).max() < 1e-8 * np.abs(np.cross(x, vertex)).sum()


def test_supports_balance_the_load_of_a_thin_strip_at_every_state():
    """Its membrane is 1e6 times stiffer than its bending: a last Newton correction left out shows in the forces."""
    thin, width = 1e-3, 0.1
    force = -3.0 * E * thin ** 3 / 12 * width
    path, _ = _path(_flat(1.0, width, 8, 2), layers=[IsotropicPly(thickness=thin, youngs_modulus=E, poisson_ratio=0.3)],
                    material_axis=(1.0, 0, 0), held={"left": "clamped"}, force={8: (0, 0, force)}, first_load_factor_step=0.1)
    assert abs(path.displacement[-1, 8, 2]) > 0.4
    assert np.abs(path.support_force["left"] + np.outer(path.load_factor, [0, 0, force])).max() < 1e-8 * abs(force)


@pytest.mark.parametrize("more", [{}, {"top": ("uz",)}])
def test_a_support_force_is_the_slope_of_the_energy_and_has_only_held_components(more):
    """No other support moves, so the moved side does all the work. With a held direction turned as the edge turns, the force
    was 1 % off, and the side that holds uy alone reported forces along x and z. A balance of all supports sees neither."""
    mesh = parametric_shell_mesh(lambda p: np.stack(
        [p[:, 0], p[:, 1], 0.8 * p[:, 0] + 0.24 * p[:, 1] + 0.02 * np.sin(np.pi * p[:, 0]) * np.sin(np.pi * p[:, 1])], 1),
        u_range=(0, 1), v_range=(0, 1), nx=4, ny=4)
    held = {"left": ("ux", "uy", "uz"), "right": ("uz",), "bottom": ("uy",), **more}
    path, _ = _path(mesh, layers=[IsotropicPly(thickness=H, youngs_modulus=E, poisson_ratio=0.3)], material_axis=(1.0, 0.1, 0.2),
                    held=held, prescribed={"right": {"ux": -0.02}}, load_factors=[0.7999, 0.8, 0.8001])
    slope = (path.strain_energy[-1] - path.strain_energy[-3]) / (0.0002 * -0.02)
    assert path.support_force["right"][-2, 0] == pytest.approx(slope, rel=1e-7)
    assert path.prescribed_value_work == pytest.approx(-0.02 * path.support_force["right"][:, 0], rel=1e-9)
    assert np.all(path.support_force["bottom"][:, [0, 2]] == 0) and abs(path.support_force["bottom"][-2, 1]) > 100.0
    assert not more or np.all(path.support_force["top"][:, :2] == 0)


def test_the_slope_of_the_force_that_moves_the_values():
    """Displacements and a rotation together, on a shell that is curved, heated and bent far."""
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.sin(p[:, 1]), np.cos(p[:, 1])], 1), u_range=(0, 1), v_range=(0, 0.5),
                                 nx=4, ny=4)
    near = [0.3, 0.5 - 1e-4, 0.5, 0.5 + 1e-4]
    path, _ = _path(mesh, layers=[_tape(0.3), _tape(1.2)], material_axis=(1.0, 0.1, 0), held={"left": "clamped"}, temperature_change=30.0,
                    prescribed={"right": {"ux": 1e-3, "uz": 5e-3, "ry": 0.05}}, load_factors=near)
    at = [int(np.argmin(np.abs(path.load_factor - v))) for v in near[1:]]
    work = path.prescribed_value_work[at]
    assert path.end == "load_factors" and not path.negative_eigenvalue_count.any()
    assert path.prescribed_value_stiffness[at[1]] == pytest.approx((work[2] - work[0]) / 2e-4, rel=1e-5)
    pushed, _ = _path(_flat(1.0, 0.1, 8, 1), layers=STRIP, material_axis=(1.0, 0, 0), held={"left": "clamped"}, force={8: (0, 0, 1.0)},
                      load_factors=[1.0])
    assert pushed.prescribed_value_work is None and pushed.prescribed_value_stiffness is None


@pytest.mark.parametrize("control", [dict(load_factors=[0.3, 0.6, 1.0]), dict(first_load_factor_step=0.1)])
def test_on_state_tells_every_state_and_its_words_end_the_path(control):
    call = dict(layers=STRIP, material_axis=(1.0, 0, 0), held={"left": "clamped"}, force={8: (0, 0, 40.0)}, **control)
    mesh, seen = _flat(1.0, 0.1, 8, 1), []
    plain, _ = _path(mesh, **call)
    told, _ = _path(mesh, on_state=lambda k, level: seen.append((k, level)), **call)
    last = len(plain.load_factor) - 1
    assert seen == [(k, float(v)) for k, v in enumerate(plain.load_factor) if k > 0]
    assert np.array_equal(told.displacement, plain.displacement) and told.end == plain.end
    cut, said = _path(mesh, on_state=lambda k, level: "enough" if k == 2 else None, **call)
    assert (cut.end, cut.end_reason) == ("caller", "enough") and np.array_equal(cut.displacement, plain.displacement[:3])
    assert not any("ended early" in text for text in said)
    whole, _ = _path(mesh, on_state=lambda k, level: "enough" if k == last else None, **call)
    assert whole.end == plain.end and len(whole.load_factor) == last + 1


def test_on_state_is_checked_and_its_exceptions_pass():
    call = dict(layers=STRIP, material_axis=(1.0, 0, 0), held={"left": "clamped"}, force={8: (0, 0, 1.0)}, load_factors=[0.5, 1.0])
    mesh = _flat(1.0, 0.1, 8, 1)
    with pytest.raises(ValueError, match="on_state must be a callable"):
        solve_laminated_shell_path(mesh, on_state=3, **call)
    with pytest.raises(TypeError, match="on_state must return None or a non-empty str"):
        solve_laminated_shell_path(mesh, on_state=lambda k, level: "", **call)
    with pytest.raises(ZeroDivisionError):
        solve_laminated_shell_path(mesh, on_state=lambda k, level: 1 / 0, **call)


def test_an_early_end_keeps_the_path_and_says_why():
    path, said = _arch(8, step_limit=2)
    assert path.end == "step_limit" and len(path.load_factor) == 3 and "2 steps" in path.end_reason
    assert any("ended early" in text for text in said)


@pytest.mark.parametrize("change, words", [
    (dict(gauge_pressure=1.0), "fixed_direction"), (dict(pressure_load="fixed_direction"), "goes with"),
    (dict(prescribed={"right": {"uz": 1e-3}}), "not both"), (dict(force={0: (0, 0, 0)}), "needs a load"),
    (dict(load_factors=[0.5, 0.5]), "different from the one before"), (dict(load_factors=[1.0], stop_displacement=(0, "uz", 1.0)), "arc length"),
    (dict(stop_load_factor=0.0), "must not be zero"), (dict(stop_displacement=(0, "rx", 1.0)), "ux"),
    (dict(step_limit=0), "step_limit"), (dict(first_load_factor_step=-1.0), "first_load_factor_step"),
    (dict(largest_step=0.0), "largest_step"), (dict(held={"left": ("ux", "uz")}), "rigid motion"),
    (dict(force=[(0, 0, 1.0)]), "mapping"), (dict(force={8: (0, 1.0)}), "Fx, Fy, Fz"), (dict(stop_load_factor=[1.0, 2.0]), "one number"),
    (dict(load_factors=[1.0], step_limit=5), "step_limit belongs"), (dict(load_factors=[1.0], stop_load_factor=2.0), "stop_load_factor belongs"),
    (dict(load_factors=[1.0], largest_step=1e-3), "largest_step belongs"),
    (dict(load_factors=[1.0], first_load_factor_step=0.1), "first_load_factor_step belongs")])
def test_refusals(change, words):
    call = dict(layers=STRIP, material_axis=(1.0, 0, 0), held={"left": "clamped"}, force={8: (0, 0, 1.0)})
    with pytest.raises(ValueError, match=words):
        solve_laminated_shell_path(_flat(1.0, 0.1, 8, 1), **{**call, **change})


def test_the_highest_stable_load_factor_keeps_its_sign():
    mesh = _flat(1.0, 0.1, 8, 1)
    path, _ = _path(mesh, layers=STRIP, material_axis=(1.0, 0, 0), held={"left": "clamped"}, force={8: (0, 0, 1.0)}, load_factors=[-0.5, -1.0])
    assert path.highest_stable_load_factor == -1.0 and path.unstable_from is None


def test_a_largest_step_also_bounds_the_first():
    mesh = _flat(1.0, 0.1, 8, 1)
    path, _ = _path(mesh, layers=STRIP, material_axis=(1.0, 0, 0), held={"left": "clamped"}, force={8: (0, 0, 2.0)}, largest_step=0.001, step_limit=3)
    each = np.diff(path.displacement[:, :len(mesh.nodes)], axis=0)
    size = np.sqrt((each ** 2).sum(axis=(1, 2)) / path.displacement.shape[1])       # a mean over all points
    assert size.max() <= 0.001 and path.load_factor[1] < 0.05    # 0.05: the first step without it


@pytest.mark.parametrize("drive", [dict(force={8: (0, 0, 1.0)}), dict(prescribed={"right": {"uz": 0.05}})])
def test_the_first_step_goes_to_the_load_factor_given(drive):
    path, _ = _path(_flat(1.0, 0.1, 8, 1), layers=STRIP, material_axis=(1.0, 0, 0), held={"left": "clamped"}, first_load_factor_step=0.1,
                    step_limit=1, **drive)
    assert path.load_factor[1] == pytest.approx(0.1, rel=1e-3)


def test_imperfect_mesh():
    mesh = _flat(1.0, 0.1, 2, 1)
    shape = np.zeros((len(mesh.nodes) + 3, 3))
    shape[1] = 0, 0, -4.0
    bent = imperfect_mesh(mesh, displacement=shape, imperfection_amplitude=1e-3)
    assert isinstance(bent, ShellMesh) and bent.nodes[1, 2] == -1e-3 and np.array_equal(np.delete(bent.nodes, 1, 0), np.delete(mesh.nodes, 1, 0))
    for bad in (shape[:2], 0 * shape):
        with pytest.raises(ValueError):
            imperfect_mesh(mesh, displacement=bad, imperfection_amplitude=1e-3)


def test_too_coarse_a_mesh_is_said():
    path, said = _path(_flat(1.0, 0.1, 3, 1), layers=STRIP, material_axis=(1.0, 0, 0),
                       held={"left": ("ux", "uy", "uz", "rx", "rz"), "right": ("uz", "rx", "rz")},
                       prescribed={"left": {"ry": 1.0}, "right": {"ry": -1.0}}, load_factors=[1.0])
    assert path.largest_facet_rotation.max() > 0.1 and any("refine" in text for text in said)
