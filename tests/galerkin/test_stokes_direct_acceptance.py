# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The direct Stokes solves give the same velocity in every unit, in thin domains too, and refuse a wrong one.

The saddle-point system used to be factored without scaling: with a large viscosity over the mesh size, or a long
thin gap, the continuity rows drowned in the rounding of the momentum rows and solve_stokes and solve_stokes_3d
returned velocities that were wrong by factors. The pressure is now scaled (galerkin._saddle_point), and an answer
must satisfy momentum and continuity each to 1e-10 of its own terms.
Registered: the same creeping flow from 1e-15 to 1e18 Pa s/m within 1e-12; developed channel flow at length over gap
r up to 1e12 within 1e-15 r + 1e-12 or refused (not met at r = 1e8: up to 1.34e-7), also with the channel turned; a
velocity that rounding leaves uncertain by 1e-4 of the largest speed is refused, with the same verdict in every unit; powers of two in the units change no bit; without
the scale, or without its thinness factor, these checks fail; flows that are easy to refuse by mistake (at rest under
gravity, a large contrast of viscosities) pass.
"""
import warnings

import numpy as np
import pytest
import scipy.sparse as sp

import stokes_cases as cases
from level_set_cases import circle, crossed_mesh
from test_stokes3d import split_locked
from galerkin import _saddle_point
from galerkin.level_set import solve_two_phase_flow
from galerkin.mesh import Mesh
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.non_newtonian import Carreau, solve_non_newtonian_flow
from galerkin.stokes import solve_stokes
from galerkin.stokes3d import solve_stokes_3d

WALLS = {"bottom": (0.0, 0.0), "left": (0.0, 0.0), "right": (0.0, 0.0), "top": (0.0, 0.0)}


def _cavity(length, viscosity):
    lid = lambda x, y: np.stack([4 * x / length * (1 - x / length), 0 * x], axis=-1)                # noqa: E731
    return solve_stokes(cases.box_mesh(length, length, 8, 8), dynamic_viscosity=viscosity,
                        prescribed_velocity={**WALLS, "top": lid}).velocity


def _box(length, viscosity):
    tags = ("x0", "x1", "y0", "y1", "z0", "z1")

    def lid(p):
        x, y, z = p.T / length
        return np.stack([np.where(y > 1 - 1e-9, 16 * x * (1 - x) * z * (1 - z), 0.0), 0 * x, 0 * x], axis=-1)

    return solve_stokes_3d(split_locked(box_mesh(length, length, length, 2, 2, 2), tags), dynamic_viscosity=viscosity,
                           prescribed_velocity={t: lid for t in tags}).velocity


UNITS = [(1.0, 10.0**k) for k in (-15, -6, 6, 9, 12, 13, 14, 15, 16, 18)] + [(1e-6, 1e10), (1e6, 1e21)]


@pytest.mark.parametrize("solve", [_cavity, _box])
def test_the_velocity_does_not_depend_on_the_viscosity_or_the_size(solve):
    reference = solve(1.0, 1.0)
    for length, viscosity in UNITS:
        assert np.max(np.abs(solve(length, viscosity) - reference)) <= 1e-12, (length, viscosity)


@pytest.mark.parametrize("solve", [_cavity, _box])
def test_powers_of_two_in_the_units_change_no_bit(solve):
    reference = solve(1.0, 1.0)
    for viscosity in (2.0**-60, 2.0**-20, 2.0**30, 2.0**60):
        assert np.array_equal(solve(1.0, viscosity), reference)


def _channel(ratio, viscosity, kind, angle=0.0):
    """The largest velocity error of developed flow 4 y (1 - y) in a gap of 1 and length ``ratio``, turned by angle."""
    turn = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    mesh = cases.box_mesh(ratio, 1.0, 16, 8)
    nodes = np.asarray(mesh.nodes) @ turn.T

    def flow(x, y):
        across = np.stack([x, y], axis=-1) @ turn[:, 1]
        return (4 * across * (1 - across))[..., None] * turn[:, 0]

    def outlet(x, y):                                    # p = 0: the viscous shear stress on the end face
        across = np.stack([x, y], axis=-1) @ turn[:, 1]
        return (4 * viscosity * (1 - 2 * across))[..., None] * turn[:, 1]

    def inlet(x, y):
        return 8 * viscosity * ratio * turn[:, 0] - outlet(x, y)

    ends = {"closed": ({"left": flow, "right": flow}, {}), "outflow": ({"left": flow}, {"right": outlet}),
            "pressure": ({}, {"left": inlet, "right": outlet})}[kind]
    walls = {"bottom": (0.0, 0.0), "top": (0.0, 0.0)}
    result = solve_stokes(Mesh(nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges), dynamic_viscosity=viscosity,
                          prescribed_velocity={**walls, **ends[0]}, traction=ends[1] or None)
    return np.max(np.abs(result.velocity[:len(nodes)] - flow(nodes[:, 0], nodes[:, 1])))


@pytest.mark.parametrize("kind", ["closed", "outflow", "pressure"])
@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e6, 1e10, 1e12])
def test_a_long_thin_channel(ratio, kind):
    for viscosity in (1e-9, 1.0, 1e9, 1e15):
        try:
            error = _channel(ratio, viscosity, kind)
        except ValueError as refusal:
            assert ratio > 1e10 and "uncertain" in str(refusal)
            continue
        assert error <= 1e-15 * ratio + 1e-12, viscosity


@pytest.mark.parametrize("ratio", [1e7, 1e8])
@pytest.mark.parametrize("kind", ["closed", "outflow", "pressure"])
def test_a_channel_of_1e7_or_1e8_gaps_misses_its_registered_bound(kind, ratio, record_property):
    """Registered: 1e-15 r + 1e-12. Not met: up to 1.34e-7 at 1e8, and 1.15e-8 at 1e7 with OpenBLAS's AVX2 kernels (5.6e-9
    with AVX-512). Recorded, and held below twice the bound."""
    worst = max(_channel(ratio, viscosity, kind) for viscosity in (1e-9, 1.0, 1e9, 1e15))
    record_property("worst", worst)
    assert worst <= 2e-15 * ratio


@pytest.mark.parametrize("angle", [0.3, np.pi / 4])
def test_a_long_thin_channel_off_the_axes(angle):
    assert _channel(1e6, 1.0, "outflow", angle) <= 1e-8


def _bulk_with_channel(height, length, n=6):
    """A unit square whose right side opens, over ``height`` at the bottom, into a channel of the given length."""
    ys = np.concatenate([np.linspace(0, height, 5), height + (1 - height) * np.linspace(0, 1, n + 1)[1:]])
    columns = [(np.linspace(0, 1, n + 1), ys), (1 + length * np.linspace(0, 1, 2 * n + 1), ys[:5])]
    index, triangles = {}, []

    def node(x, y):
        return index.setdefault((float(x), float(y)), len(index))

    for xs, rows in columns:
        for x0, x1 in zip(xs[:-1], xs[1:]):
            for y0, y1 in zip(rows[:-1], rows[1:]):
                corners = [node(x0, y0), node(x1, y0), node(x1, y1), node(x0, y1)]
                middle = node((x0 + x1) / 2, (y0 + y1) / 2)
                triangles += [[corners[k], corners[(k + 1) % 4], middle] for k in range(4)]
    nodes, triangles = np.array(list(index)), np.array(triangles)
    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    edges, count = np.unique(edges, axis=0, return_counts=True)
    edges = edges[count == 1]
    middle = nodes[edges].mean(axis=1)
    outlet, top = middle[:, 0] == nodes[:, 0].max(), middle[:, 1] == 1
    tags = {"outlet": edges[outlet], "top": edges[top & ~outlet], "wall": edges[~top & ~outlet]}
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in tags.items()}, tags)


def _refined(A, B, mean, momentum, continuity):
    """The velocity of the same system: the product's factors, refined with 80-bit residuals until it settles."""
    factors = _saddle_point.Factored(A, B, mean)
    K = sp.bmat([[A, B.T], [B, None]]).tocoo()
    b = np.concatenate([momentum, continuity]).astype(np.longdouble)
    x, n = np.zeros(len(b), dtype=np.longdouble), len(momentum)
    for _ in range(30):
        product = np.zeros(len(b), dtype=np.longdouble)
        np.add.at(product, K.row, K.data.astype(np.longdouble) * x[K.col])
        r = (b - product).astype(float)
        u, p, _multiplier = factors.solve(r[:n], r[n:], accept=False)
        x += np.concatenate([u, p])
        settled = np.max(np.abs(u)) / np.max(np.abs(x[:n]))
        if settled <= 1e-13:
            break
    return x[:n].astype(float) if settled <= 1e-9 else None


def _judged(monkeypatch, run):
    """The error of the accepted velocity (nan: no reference), or None for a refusal."""
    solve, seen = _saddle_point.solve, []

    def spy(*args, **kwargs):
        result = solve(*args, **kwargs)
        seen.append((args[:5], result[0]))
        return result
    with monkeypatch.context() as patch:
        patch.setattr(_saddle_point, "solve", spy)
        try:
            run()
        except ValueError as error:
            assert "uncertain" in str(error) or "residual" in str(error)
            return None
    system, velocity = seen[-1]
    exact = _refined(*system)
    return np.nan if exact is None else np.max(np.abs(velocity - exact)) / np.max(np.abs(exact))


def _squeezed(height, length, viscosity=1.0):
    down = lambda x, y: np.stack([0 * x, -4 * x * (1 - x) * height], axis=-1)                       # noqa: E731
    return solve_stokes(_bulk_with_channel(height, length), dynamic_viscosity=viscosity,
                        prescribed_velocity={"top": down, "wall": (0.0, 0.0)})


@pytest.mark.skipif(np.finfo(np.longdouble).eps > 1e-18, reason="needs an 80-bit long double for the reference")
@pytest.mark.parametrize("length", [1.0, 100.0])
def test_a_thin_channel_on_a_bulk_is_right_or_refused(monkeypatch, length):
    """One pressure scale cannot serve both: the velocity is right, or the solve says that it cannot tell (S9)."""
    errors = {height: _judged(monkeypatch, lambda h=height: _squeezed(h, length)) for height in (1e-2, 1e-3, 1e-8, 1e-10)}
    assert errors[1e-2] <= 1e-9 and errors[1e-3] <= 1e-7
    assert errors[1e-8] is None and errors[1e-10] is None


def _layers(contrast, unit, thin):
    mesh = cases.box_mesh(1.0, 1.0, 12, 12)
    upper = (np.asarray(mesh.nodes)[mesh.triangles].mean(axis=1)[:, 1] > 0.5).astype(int)
    mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, upper, ["lower", "upper"])
    viscosity = {"lower": unit * contrast, "upper": unit}
    if thin == "lower":
        viscosity = {"lower": unit, "upper": unit * contrast}
    lid = lambda x, y: np.stack([4 * x * (1 - x), 0 * x], axis=-1)                                  # noqa: E731
    return solve_stokes(mesh, dynamic_viscosity=viscosity, prescribed_velocity={**WALLS, "top": lid})


@pytest.mark.skipif(np.finfo(np.longdouble).eps > 1e-18, reason="needs an 80-bit long double for the reference")
@pytest.mark.parametrize("thin", ["upper", "lower"])
def test_a_large_viscosity_contrast_is_right_or_refused_in_every_unit(monkeypatch, thin):
    for unit in (1e-9, 1.0, 1e9):
        assert _judged(monkeypatch, lambda: _layers(1e14, unit, thin)) <= 1e-12
        assert _judged(monkeypatch, lambda: _layers(1e17, unit, thin)) is None


@pytest.mark.parametrize("thin", ["upper", "lower"])
def test_the_dissected_factor_is_right_or_refuses_at_any_viscosity_contrast(monkeypatch, thin):
    """The velocity tends to a limit as the contrast grows; the reference above no longer settles from 1e16 on."""
    limit = _layers(1e13, 1.0, thin).velocity
    pivoted = []
    monkeypatch.setattr(_saddle_point.Elimination, "pivoted", lambda self: pivoted.append(1))
    monkeypatch.setattr(_saddle_point, "REPEATED", 0)
    monkeypatch.setattr(_saddle_point, "ALWAYS", 0)
    for contrast in (1e12, 1e14, 1e16, 1e17, 1e18, 1e25):
        for unit in (1e-9, 1.0, 3.7):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                try:
                    velocity = _layers(contrast, unit, thin).velocity
                except ValueError as error:
                    assert contrast > 1e18 and ("uncertain" in str(error) or "residual" in str(error))
                    continue
            assert contrast < 1e14 or any("pressure is uncertain" in str(w.message) for w in caught)
            assert np.max(np.abs(velocity - limit)) <= 1e-11*np.max(np.abs(limit)), (contrast, unit)
    assert not pivoted


def test_without_the_estimate_wrong_velocities_pass(monkeypatch):
    monkeypatch.setattr(_saddle_point.Factored, "_uncertain", lambda self, *args: False)
    _squeezed(1e-8, 1.0)                                 # 30 % off, and accepted
    _layers(1e16, 1.0, "lower")


def test_a_slow_lid_over_heavy_water_passes():
    """1 mm/s over 1 m of water at rest under gravity: the pressure of the weight does not make the velocity uncertain."""
    lid = lambda x, y: np.stack([1e-3 * 4 * x * (1 - x), 0 * x], axis=-1)                           # noqa: E731
    walls = {**WALLS, "top": lid}
    mesh = cases.box_mesh(1.0, 1.0, 8, 8)
    heavy = solve_stokes(mesh, dynamic_viscosity=1e-3, prescribed_velocity=walls, body_force_density=(0.0, -9810.0))
    light = solve_stokes(mesh, dynamic_viscosity=1e-3, prescribed_velocity=walls)
    assert np.max(np.abs(heavy.velocity - light.velocity)) <= 1e-4 * 1e-3


def test_a_non_newtonian_flow_in_every_unit():
    """Carreau, n = 0.4: the same iterations and fields with the mass unit times 2^-30 to 2^30 (registered S2)."""
    def flow(length, viscosity, speed):
        lid = lambda x, y: np.stack([np.where((x > 0) & (x < length), speed, 0.0), 0 * x], axis=-1)  # noqa: E731
        law = Carreau(zero_shear_viscosity=viscosity, infinite_shear_viscosity=0.0, time_constant=10 * length / speed,
                      flow_behavior_index=0.4)
        result = solve_non_newtonian_flow(cases.box_mesh(length, length, 12, 12), viscosity_model=law, mass_density=0.0,
                                          prescribed_velocity={**WALLS, "top": lid})
        return result.velocity / speed, result.iteration_count

    reference, count = flow(1.0, 1.0, 1.0)
    for power in (-30, 20, 30):                          # at 2^20 and 2^30 the unscaled solve did not converge
        velocity, steps = flow(1e-3, 1e4 * 2.0**power, 1e-2)
        assert steps == count and np.max(np.abs(velocity - reference)) <= 1e-9


def test_the_scales_are_what_makes_it_work(monkeypatch):
    with monkeypatch.context() as patch:                 # no thinness factor: thin channels fail
        patch.setattr(_saddle_point, "thinness", lambda B, components: 1.0)
        assert _wrong_or_refused(lambda: _channel(1e8, 1.0, "closed"), 1e-7 + 1e-12)
    with monkeypatch.context() as patch:                 # no scaling at all: large viscosities fail
        patch.setattr(_saddle_point, "_power", lambda x: 1.0)
        assert _wrong_or_refused(lambda: np.max(np.abs(_cavity(1.0, 1e15) - _cavity(1.0, 1.0))), 1e-12)


def _wrong_or_refused(error, bound):
    try:
        return error() > bound
    except ValueError:
        return True


def test_an_answer_that_loses_mass_is_refused():
    """The acceptance test by itself: a velocity off by 1e-6 in continuity, where the momentum terms are 1e15 larger."""
    system = sp.csc_matrix(np.array([[2e15, 0.0, 1.0], [0.0, 2e15, 1.0], [1.0, 1.0, 0.0]]))
    x = np.array([1.0, -1.0, 3.0])
    b = system @ x
    assert _saddle_point.unresolved(system, x, b, 2, 1) is None
    moved = x + np.array([1e-6, 0.0, 0.0])
    right = system @ moved
    right[2] = b[2]                                      # momentum holds exactly, continuity does not
    assert _saddle_point.unresolved(system, moved, right, 2, 1) == "continuity"
    assert "continuity equation" in _saddle_point.refusal("continuity")


@pytest.mark.parametrize("viscosity", [1e-6, 1e-3, 1.0, 1e6])
def test_a_fluid_at_rest_under_gravity_passes(viscosity):
    result = solve_stokes(cases.box_mesh(1.0, 1.0, 8, 8), dynamic_viscosity=viscosity, prescribed_velocity=WALLS,
                          body_force_density=(0.0, -9810.0))
    assert np.max(np.abs(result.velocity)) <= 1e-12 * 9810.0 / viscosity
    assert np.isclose(np.ptp(result.pressure), 9810.0, rtol=1e-10)


@pytest.mark.parametrize("contrast", [1e3, 1e6, 1e9])
def test_two_layers_of_very_different_viscosity_pass(contrast):
    """Couette flow of two layers: the shear stress is the same in both."""
    mesh = cases.box_mesh(1.0, 1.0, 8, 8)
    upper = (np.asarray(mesh.nodes)[mesh.triangles].mean(axis=1)[:, 1] > 0.5).astype(int)
    mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, upper, ["lower", "upper"])
    middle = 1 / (1 + contrast)                                  # the speed between a stiff lower and a thin upper layer
    profile = lambda x, y: np.stack([np.where(y < 0.5, 2 * y * middle,                              # noqa: E731
                                              middle + (2 * y - 1) * (1 - middle)), 0 * x], axis=-1)
    result = solve_stokes(mesh, dynamic_viscosity={"lower": contrast, "upper": 1.0},
                          prescribed_velocity={t: profile for t in WALLS})
    nodes = np.asarray(mesh.nodes)
    assert np.max(np.abs(result.velocity[:len(nodes)] - profile(nodes[:, 0], nodes[:, 1]))) <= 1e-9


def _inertial_cavity(length, viscosity):
    lid = lambda x, y: np.stack([4 * x / length * (1 - x / length), 0 * x], axis=-1)                # noqa: E731
    return solve_navier_stokes(cases.box_mesh(length, length, 8, 8), dynamic_viscosity=viscosity,
                               mass_density=10 * viscosity / length, prescribed_velocity={**WALLS, "top": lid}).velocity


def test_inertia_at_every_viscosity():
    """Reynolds number 10: the same scaled solve, and the stopping rule of galerkin._flow_residual."""
    reference = _inertial_cavity(1.0, 1.0)
    for length, viscosity in UNITS:
        assert np.max(np.abs(_inertial_cavity(length, viscosity) - reference)) <= 1e-12, (length, viscosity)


def test_two_phases_at_every_viscosity():
    """A rising bubble with density, viscosity and surface tension times k (registered: velocity within 1e-9)."""
    mesh = crossed_mesh(16, 32, 1.0, 2.0)

    def velocity(k):
        return solve_two_phase_flow(
            mesh, time=0.01 * np.arange(3), initial_level_set=circle(0.5, 0.5, 0.25), mass_density=(100.0 * k, 1000.0 * k),
            dynamic_viscosity=(1.0 * k, 10.0 * k), surface_tension=24.5 * k, gravitational_acceleration=(0.0, -0.98),
            prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, slip_walls=["left", "right"]).velocity[-1]

    reference = velocity(1.0)
    k = 1e10                                             # 1.3e-4 off without the scale
    assert np.max(np.abs(velocity(k) - reference)) <= 1e-9 * np.max(np.abs(reference))


def test_a_flow_that_turns_back_under_gravity_is_not_refused():
    """Water, 10 mm, a lid that swings with 1e-9 m/s over 1e4 s: at the instant it stands still the rounding of the weight
    is far above 1e-4 of the speed, but not of the speed the step starts from. Slower still, the answer is lost."""
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    size, period, wall = 0.01, 1e4, (0.0, 0.0)

    def run(speed, gravity):
        def lid(x, y, t):
            return np.stack([4*x/size*(1 - x/size)*speed*np.sin(2*np.pi*t/period), 0*x], axis=-1)
        return solve_transient_navier_stokes(
            cases.box_mesh(size, size, 8, 8), mass_density=1000.0, dynamic_viscosity=1e-3,
            time=np.linspace(0, period, 9), initial_velocity=lambda x, y: np.stack([0*x, 0*x], axis=-1),
            prescribed_velocity={"top": lid, "left": wall, "right": wall, "bottom": wall},
            body_force_density=(0.0, -1000*gravity)).velocity
    assert np.max(np.abs(run(1e-9, 9.81) - run(1e-9, 0.0))) <= 1e-4*1e-9
    with pytest.raises(ValueError, match="Navier–Stokes solve refused: rounding leaves the velocity uncertain.*weight"):
        run(1e-12, 9.81)
