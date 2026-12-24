# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.thin_film against the criteria registered before the module existed (G1 to G21; docs/packages/galerkin/thin_film.md)."""
import dataclasses
import math
import warnings

import numpy as np
import pytest

import thin_film_references as ref
from galerkin import thin_film as tf
from galerkin.mesh import Mesh, disk_mesh, rectangle_mesh
from thin_film_cases import C, MU, grid, grooved_bearing, journal_gap, load, long_journal

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.thin_film.ThinFilmWarning")


def slider(cells, cavitation="none", **changes):
    mesh = grid(np.linspace(0, 1, cells + 1), [0.0, 0.1])
    given = dict(gap=lambda p: 1e-3 * (2 - p[:, 0]), dynamic_viscosity=1e-6, wall_velocity={"lower": (1.0, 0.0)},
                 prescribed_pressure={"left": 0.0, "right": 0.0}, cavitation=cavitation)
    if cavitation != "none":
        given["cavitation_pressure"] = 0.0
    return mesh, tf.solve_liquid_film(mesh, **{**given, **changes})


# -- liquid, full film ---------------------------------------------------------------------------------------------

def test_g1_infinite_slider():
    want_load, want_friction, want_flow = ref.slider(2.0)
    errors = [abs(slider(n)[1].force / 0.1 / want_load - 1) for n in (16, 32, 64, 128)]
    assert np.all(np.log2(np.array(errors[:-1]) / errors[1:]) >= 1.9)
    r = slider(64)[1]
    assert errors[2] <= 1e-3
    assert -r.film_friction_force["lower"][0] / 0.1 / 1e-3 == pytest.approx(want_friction, rel=1e-3)
    assert r.outward_volumetric_flow_rate["right"] / 0.1 / 1e-3 == pytest.approx(want_flow, rel=1e-3)
    # the walls and the pressure on the inclined wall balance: F_lower + F_upper + int p dh/dx = 0
    total = r.film_friction_force["lower"] + r.film_friction_force["upper"]
    assert total[0] == pytest.approx(-1e-3 * r.force, rel=1e-9)


def test_g2_step_bearing_is_exact():
    base = grid(np.linspace(0, 1, 11), [0.0, 0.1])
    mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges,
                (base.nodes[base.triangles, 0].mean(axis=1) > 0.7).astype(int), ["wide", "narrow"])
    r = tf.solve_liquid_film(mesh, gap={"wide": 1.8e-3, "narrow": 1e-3}, dynamic_viscosity=1e-6, wall_velocity={"lower": (1.0, 0.0)},
                             prescribed_pressure={"left": 0.0, "right": 0.0}, cavitation="none")
    assert r.force / 0.1 == pytest.approx(ref.step_load(1.8, 0.7), rel=1e-10)


@pytest.mark.parametrize("joined_at", ["smallest", "largest"])
@pytest.mark.parametrize("eps", [0.2, 0.5, 0.8])
def test_g3_full_sommerfeld_periodic(eps, joined_at):
    """Two pieces of film joined by periodic_tags at the smallest gap, with p = 0 at the largest one, where the solution is antisymmetric; and the
    other way round (G3b, added at the second review)."""
    shift = 0.0 if joined_at == "smallest" else math.pi                          # the angle of the join from the smallest gap
    n = 180
    # two pieces that meet in the periodic pair: the pair is at the smallest gap, the pressure level at the largest one
    left = grid(np.linspace(-math.pi, 0, n // 2 + 1), [0.0, 0.02])
    right = grid(np.linspace(1.0, 1.0 + math.pi, n // 2 + 1), [0.0, 0.02])
    offset = left.num_nodes
    mesh = Mesh(np.vstack([left.nodes, right.nodes]), np.vstack([left.triangles, right.triangles + offset]), {},
                {"start": left.boundary_edges["left"], "join a": left.boundary_edges["right"],
                 "join b": right.boundary_edges["left"] + offset, "end": right.boundary_edges["right"] + offset})
    angle = lambda p: np.where(p[:, 0] > 0.5, p[:, 0] - 1.0, p[:, 0])
    r = tf.solve_liquid_film(mesh, gap=lambda p: C * (1 - eps * np.cos(angle(p) + shift)), dynamic_viscosity=MU,
                             wall_velocity={"lower": (1.0, 0.0)}, prescribed_pressure={"start": 0.0, "end": 0.0}, cavitation="none",
                             periodic_tags=("join a", "join b"))
    t = angle(mesh.nodes) + shift
    force = tf.film_resultant(mesh, pressure=r.pressure, direction=np.column_stack([np.cos(t), np.sin(t)])) / 0.02
    assert np.hypot(*force) == pytest.approx(ref.full_sommerfeld_load(eps), rel=2e-3)
    assert abs(force[0]) < 1e-9 * abs(force[1])


def test_g13_manufactured_liquid_order():
    errors = []
    for n in (12, 24, 48):
        mesh = distorted(n)
        r = tf.solve_liquid_film(mesh, gap=lambda p: MMS.gap(p), dynamic_viscosity=1 / 12, wall_velocity={"lower": (0.8, 0.0), "upper": (0.0, -0.6)},
                                 prescribed_pressure=dict.fromkeys(("left", "right", "bottom", "top"), MMS.pressure), cavitation="none",
                                 film_gap_rate=MMS.rate)
        errors.append(l2_error(mesh, r.pressure, MMS.pressure))
    assert np.all(np.log2(np.array(errors[:-1]) / errors[1:]) >= 1.9)


class MMS:
    """p = 2 + sin(pi x) cos(2 y), h = 1 + 0.3 x + 0.2 sin(2 y), U = (0.4, -0.3), 12 mu = 1; derivatives by hand."""
    U = (0.4, -0.3)

    @staticmethod
    def parts(p):
        x, y = p[:, 0], p[:, 1]
        s, c, s2, c2 = np.sin(np.pi * x), np.cos(np.pi * x), np.sin(2 * y), np.cos(2 * y)
        return (2 + s * c2, np.pi * c * c2, -2 * s * s2, -(np.pi**2 + 4) * s * c2, 1 + 0.3 * x + 0.2 * s2, np.full_like(x, 0.3), 0.4 * c2)

    @classmethod
    def pressure(cls, p):
        return cls.parts(p)[0]

    @classmethod
    def gap(cls, p):
        return cls.parts(p)[4]

    @classmethod
    def rate(cls, p):
        """dh/dt that makes the liquid equation hold: div(h^3 grad p) - U . grad h."""
        _, px, py, lap, h, hx, hy = cls.parts(p)
        return h**3 * lap + 3 * h**2 * (hx * px + hy * py) - cls.U[0] * hx - cls.U[1] * hy

    @classmethod
    def gas_source(cls, p, reach):
        """div(-(p h^3 + 6 reach h^2) grad p + p h U)."""
        q, px, py, lap, h, hx, hy = cls.parts(p)
        g = q * h**3 + 6 * reach * h**2
        gx = px * h**3 + (3 * q * h**2 + 12 * reach * h) * hx
        gy = py * h**3 + (3 * q * h**2 + 12 * reach * h) * hy
        return -g * lap - gx * px - gy * py + cls.U[0] * (px * h + q * hx) + cls.U[1] * (py * h + q * hy)


def distorted(n):
    mesh = rectangle_mesh(1.0, 1.0, n, n)
    x, y = mesh.nodes.T
    bump = 0.08 * np.sin(np.pi * x) * np.sin(np.pi * y)
    return Mesh(np.column_stack([x + bump, y - 0.7 * bump]), mesh.triangles, mesh.boundary, mesh.boundary_edges)


def l2_error(mesh, p, exact):
    corners, w = mesh.nodes[mesh.triangles], tf._QW
    at = np.einsum("qa,tad->tqd", tf._QP, corners).reshape(-1, 2)
    e = p[mesh.triangles] @ tf._QP.T - exact(at).reshape(-1, len(w))
    return math.sqrt(np.einsum("t,q,tq->", mesh.areas(), w, e**2))


def test_g19_a_wall_that_carries_the_gap():
    a = slider(32)[1]
    b = slider(32, wall_velocity={"upper": (-1.0, 0.0)}, gap_moves_with="upper")[1]
    assert b.force == pytest.approx(a.force, rel=1e-10)
    assert slider(32, wall_velocity={"upper": (-1.0, 0.0)})[1].force == pytest.approx(-a.force, rel=1e-10)      # without it


def stepped(mesh, wide):
    """The mesh with the regions "wide" (where ``wide`` of the triangle centres holds) and "narrow"."""
    centre = mesh.nodes[mesh.triangles].mean(axis=1)
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, (~wide(centre)).astype(int), ["wide", "narrow"])


def test_a_wall_that_carries_a_stepped_gap():
    """A step bearing seen from the other wall: the jump of the gap between triangles is part of dh/dt = -U . grad h."""
    mesh = stepped(grid(np.linspace(0, 1, 11), [0.0, 0.1]), lambda c: c[:, 0] < 0.7)
    given = dict(gap={"wide": 1.8e-3, "narrow": 1e-3}, dynamic_viscosity=1e-6, prescribed_pressure={"left": 0.0, "right": 0.0}, cavitation="none")
    a = tf.solve_liquid_film(mesh, wall_velocity={"lower": (1.0, 0.0)}, **given)
    b = tf.solve_liquid_film(mesh, wall_velocity={"upper": (-1.0, 0.0)}, gap_moves_with="upper", **given)
    assert b.force / 0.1 == pytest.approx(ref.step_load(1.8, 0.7), rel=1e-10)
    np.testing.assert_allclose(b.pressure, a.pressure, atol=1e-12 * a.pressure.max())
    assert abs(b.balance_residual) < 1e-12


@pytest.mark.parametrize("cavitation", ["none", "reynolds"])
@pytest.mark.parametrize("start", [0.0, 0.3])
def test_a_wall_that_carries_a_stepped_gap_round_a_seam(start, cavitation):
    """The same on a closed ring, oblique to the mesh lines, with the step at the periodic seam (start 0) or away from it."""
    mesh = stepped(grid(np.linspace(0, 1, 21), np.linspace(0, 0.4, 9)), lambda c: (c[:, 0] - start) % 1.0 < 0.5)
    gap = {"wide": lambda p: 1.8e-3 + 2e-4 * p[:, 1], "narrow": 1e-3}
    given = dict(gap=gap, dynamic_viscosity=1e-6, prescribed_pressure={"bottom": 0.0, "top": 0.0}, cavitation=cavitation,
                 periodic_tags=("left", "right"), cavitation_pressure=None if cavitation == "none" else 0.0)
    a = tf.solve_liquid_film(mesh, wall_velocity={"lower": (1.0, 0.3)}, **given)
    b = tf.solve_liquid_film(mesh, wall_velocity={"upper": (-1.0, -0.3)}, gap_moves_with="upper", **given)
    assert a.pressure.max() > 0
    np.testing.assert_allclose(b.pressure, a.pressure, atol=1e-11 * a.pressure.max())


def test_g21_mean_cube():
    h = np.random.default_rng(3).uniform(0.1, 3.0, (1000, 3))
    monomials = sum(h[:, 0] ** i * h[:, 1] ** j * h[:, 2] ** (3 - i - j) for i in range(4) for j in range(4 - i)) / 10
    assert np.max(np.abs(tf.cubic_mean(h) / monomials - 1)) <= 1e-14
    assert np.max(np.abs(h.mean(axis=1) ** 3 / monomials - 1)) > 0.1


# -- liquid, ruptured ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("eps", [0.2, 0.5, 0.8])
def test_g4_long_journal_swift_stieber(eps):
    end, want, attitude = ref.swift_stieber(eps)
    mesh, r, force = long_journal(eps, 360, "reynolds")
    assert np.hypot(*force) == pytest.approx(want, rel=5e-3)
    assert math.degrees(math.atan2(-force[1], force[0])) == pytest.approx(attitude, abs=0.3)
    cell = 2 * math.pi / 360
    assert abs(np.max(mesh.nodes[r.pressure > 0, 0]) + math.pi - end) <= 1.5 * cell


@pytest.mark.parametrize("eps", [0.2, 0.5, 0.8])
def test_g5_short_journal(eps):
    ratio = 0.02
    mesh = grid(np.linspace(-math.pi, math.pi, 361), np.linspace(0, ratio, 9))
    r = tf.solve_liquid_film(mesh, gap=journal_gap(eps), dynamic_viscosity=MU, wall_velocity={"lower": (1.0, 0.0)},
                             prescribed_pressure={"left": 0.0, "right": 0.0, "top": 0.0}, cavitation="reynolds", cavitation_pressure=0.0)
    sommerfeld = 2 * ratio / math.pi / (2 * np.hypot(*load(mesh, r)))
    assert sommerfeld * ratio**2 == pytest.approx(ref.ocvirk(eps), rel=0.01)


@pytest.mark.parametrize("ratio", [0.5, 1.0])
def test_g6a_published_finite_bearing(ratio):
    for number, eps, attitude, flow in ref.LUND_THOMSEN[ratio]:
        a = math.radians(attitude)
        force, side = grooved_bearing(ratio, eps * math.cos(a), eps * math.sin(a))
        sommerfeld = 2 * ratio / math.pi / np.hypot(*force)
        assert abs(sommerfeld - number) <= 0.03 * number + 0.0005, eps
        assert abs(math.degrees(math.atan2(force[1], force[0]))) <= 1.0, eps
        assert side / (ratio * C) == pytest.approx(flow, rel=0.03), eps                             # pi N D L C/2 = L C/2


@pytest.mark.parametrize("ratio, eps", sorted(ref.LUND_THOMSEN_DYNAMIC))
def test_g6b_published_stiffness_and_damping(ratio, eps):
    a = math.radians(next(row[2] for row in ref.LUND_THOMSEN[ratio] if row[1] == eps))
    x, y, d = eps * math.cos(a), eps * math.sin(a), 0.01
    at = lambda *where, **k: grooved_bearing(ratio, *where, **k)[0]
    scale = 2 * d * np.hypot(*at(x, y))
    kx, ky = (at(x + d, y) - at(x - d, y)) / scale, (at(x, y + d) - at(x, y - d)) / scale
    bx, by = (at(x, y, rate=(d, 0.0)) - at(x, y, rate=(-d, 0.0))) / scale, (at(x, y, rate=(0.0, d)) - at(x, y, rate=(0.0, -d))) / scale
    stiffness, damping = ref.LUND_THOMSEN_DYNAMIC[ratio, eps]
    for got, want in zip((kx[0], ky[0], kx[1], ky[1], bx[0], by[0], bx[1], by[1]), (*stiffness, *damping)):
        assert abs(got - want) <= max(0.1, 0.05 * abs(want))


def test_g7_rupture_and_reformation():
    end, start, flow, along, across = ref.jfo_journal(0.6, 0.5)
    total = math.hypot(along, across)
    for cells in (180, 360, 720, 1440):
        cell = 2 * math.pi / cells
        mesh, r, force = long_journal(0.6, cells, "mass-conserving", supply=0.5)
        assert np.max(np.abs(-force - (along, across))) <= 1.2 * cell * total
        x = mesh.nodes[r.cavitated, 0] + math.pi
        assert abs(x.min() - end) <= 2 * cell and abs(x.max() - start) <= 2 * cell
        if cells == 720:
            assert np.max(np.abs(-force / (along, across) - 1)) <= 0.01
            assert r.outward_volumetric_flow_rate["right"] / 0.02 / C == pytest.approx(flow, rel=5e-3)
            # theta h is the flow; the last ruptured node before the reformation holds the front inside its cell
            inside = r.cavitated & (mesh.nodes[:, 0] + math.pi < x.max() - 0.5 * cell)
            want = 2 * flow / (1 - 0.6 * np.cos(mesh.nodes[inside, 0]))
            assert np.max(np.abs(r.film_fraction[inside] / want - 1)) <= 0.01


def finite_jfo(rotate=0.0, groove=0.0):
    """The groove lies ``groove`` rad past the largest gap."""
    mesh = grid(np.linspace(-math.pi, math.pi, 121) + groove, np.linspace(0, 2, 25))
    turn = np.array([[math.cos(rotate), -math.sin(rotate)], [math.sin(rotate), math.cos(rotate)]])
    turned = Mesh(mesh.nodes @ turn.T, mesh.triangles, mesh.boundary, mesh.boundary_edges)
    r = tf.solve_liquid_film(turned, gap=journal_gap(0.6)(mesh.nodes), dynamic_viscosity=MU, wall_velocity={"lower": turn @ (1.0, 0.0)},
                             prescribed_pressure={"left": 0.5, "right": 0.5, "top": 0.0, "bottom": 0.0}, cavitation="mass-conserving",
                             cavitation_pressure=0.0)
    return mesh, turned, r


def test_g8_g18_finite_bearing_conserves_its_liquid():
    mesh, _, r = finite_jfo()
    assert abs(r.balance_residual) <= 1e-10
    assert 0.1 < np.mean(r.cavitated) < 0.6
    assert np.min(r.pressure) >= 0 and np.min(r.film_fraction) >= 0 and np.max(r.film_fraction) <= 1
    assert np.max(r.pressure * (1 - r.film_fraction)) == 0
    # node by node, from an assembly apart from the solver's: the flow through the dual faces of every free node, and any sub-region's
    out = node_outflow(mesh, r)
    free = (np.abs(np.abs(mesh.nodes[:, 0]) - math.pi) > 1e-9) & (mesh.nodes[:, 1] > 0) & (mesh.nodes[:, 1] < 2)
    size = np.sum(np.abs(list(r.outward_volumetric_flow_rate.values())))
    assert np.max(np.abs(out[free])) <= 1e-10 * size
    region = free & (np.abs(mesh.nodes[:, 0] - 0.5) < 1.0) & (np.abs(mesh.nodes[:, 1] - 0.9) < 0.5)
    assert np.any(r.cavitated[region]) and not np.all(r.cavitated[region])
    assert abs(np.sum(out[region])) <= 1e-10 * size
    # a side at the cavitation pressure only drains: what arrives at each of its nodes never comes from outside
    sides = ((mesh.nodes[:, 1] == 0) | (mesh.nodes[:, 1] == 2)) & (np.abs(np.abs(mesh.nodes[:, 0]) - math.pi) > 1e-9)
    assert np.max(out[sides]) <= 1e-10 * size
    ss = tf.solve_liquid_film(mesh, gap=journal_gap(0.6), dynamic_viscosity=MU, wall_velocity={"lower": (1.0, 0.0)},
                              prescribed_pressure={"left": 0.5, "right": 0.5, "top": 0.0, "bottom": 0.0}, cavitation="reynolds",
                              cavitation_pressure=0.0)
    assert ss.balance_residual > 0.01                                                    # the condition makes liquid


def node_outflow(mesh, r):
    """Net flow out of each control volume through its dual faces, by a plain loop over triangles."""
    out = np.zeros(mesh.num_nodes)
    for t in mesh.triangles:
        x, p, th = mesh.nodes[t], r.pressure[t], r.film_fraction[t]
        h = journal_gap(0.6)(x)
        area = 0.5 * ((x[1, 0] - x[0, 0]) * (x[2, 1] - x[0, 1]) - (x[2, 0] - x[0, 0]) * (x[1, 1] - x[0, 1]))
        basis = np.linalg.inv(np.column_stack([np.ones(3), x]))[1:]
        grad = basis @ p
        cube = sum(h[i] * h[j] * h[k] for i in range(3) for j in range(i, 3) for k in range(j, 3)) / 10
        centre = x.mean(axis=0)
        for a in range(3):
            out[t[a]] += area * cube / (12 * MU) * (grad @ basis[:, a])
            b = (a + 1) % 3
            face = centre - 0.5 * (x[a] + x[b])
            q = 0.5 * face[1] * 0.5 * (0.5 * (h[a] + h[b]) + h.mean())                                # U = (1/2, 0), normal towards b
            q *= th[a] if q > 0 else th[b]
            out[t[a]] += q
            out[t[b]] -= q
    return out


def test_g18_axes_do_not_matter():
    _, _, a = finite_jfo()
    _, _, b = finite_jfo(0.3)
    assert b.force == pytest.approx(a.force, rel=1e-8)
    for tag, flow in a.outward_volumetric_flow_rate.items():
        assert b.outward_volumetric_flow_rate[tag] == pytest.approx(flow, rel=1e-8)
    assert np.array_equal(a.cavitated, b.cavitated)


@pytest.mark.parametrize("groove", [-1.0, 1.0, 2.0])
def test_g18_groove_away_from_the_largest_gap(groove):
    """Added at the review of the amendment: the ruptured zone reaches both sides, where it begins and ends; the sides still only drain."""
    mesh, _, r = finite_jfo(groove=groove)
    x, y = mesh.nodes.T
    size = np.sum(np.abs(list(r.outward_volumetric_flow_rate.values())))
    ends = np.abs(np.abs(x - groove) - math.pi) < 1e-9
    out = node_outflow(mesh, r)
    for side in (0.0, 2.0):
        ruptured = r.film_fraction[(y == side) & ~ends][np.argsort(x[(y == side) & ~ends])] < 1
        assert np.any(ruptured) and not ruptured[0] and not ruptured[-1]
        assert np.max(out[(y == side) & ~ends]) <= 1e-10 * size                          # drained outflow >= 0 at every side node
    assert np.max(np.abs(out[(y > 0) & (y < 2) & ~ends])) <= 1e-10 * size
    assert abs(r.balance_residual) <= 1e-10
    assert np.min(r.pressure) >= 0 and np.min(r.film_fraction) >= 0 and np.max(r.pressure * (1 - r.film_fraction)) == 0
    _, _, turned = finite_jfo(0.3, groove)
    assert turned.force == pytest.approx(r.force, rel=1e-8)
    for tag, flow in r.outward_volumetric_flow_rate.items():
        assert turned.outward_volumetric_flow_rate[tag] == pytest.approx(flow, rel=1e-8)


def test_g15_units_do_not_matter():
    a = slider(40, "mass-conserving")[1].force
    mesh = grid(np.linspace(0, 1e3, 41), [0.0, 100.0])                                # millimetres, seconds, kg: Pa = 1e-3 kg/(mm s^2)
    b = tf.solve_liquid_film(mesh, gap=lambda p: 2 - 1e-3 * p[:, 0], dynamic_viscosity=1e-9, wall_velocity={"lower": (1e3, 0.0)},
                             prescribed_pressure={"left": 0.0, "right": 0.0}, cavitation_pressure=0.0).force
    assert b == pytest.approx(1e3 * a, rel=1e-9)


def test_supply_fraction_and_starved_inlet():
    """A supply filled to s carries s U h1/2 until the film fills, where s h1 = h; the film then builds up from there."""
    mesh, r = slider(400, "mass-conserving", prescribed_film_fraction={"left": 0.6})
    x = mesh.nodes[:, 0]
    assert abs(r.balance_residual) <= 1e-10
    inside = r.cavitated & (x > 0) & (x < np.max(x[r.cavitated]) - 1.5 / 400)
    assert np.max(np.abs(r.film_fraction[inside] * (2 - x[inside]) / 1.2 - 1)) < 1 / 400          # upwind: up to half a cell late
    assert r.outward_volumetric_flow_rate["right"] == pytest.approx(0.6 * 1e-4, rel=1e-9)
    assert r.force < slider(400, "mass-conserving")[1].force


def opening_plates(steps):
    """(front errors in cells, relative errors of the centre pressure) at the registered instants, and the result."""
    times = np.linspace(0, 1, steps + 1)
    film, centre, opened, closed = ref.opening_plates(times)
    mesh = grid(np.linspace(0, 1, 201), [0.0, 0.02])
    r = tf.solve_transient_liquid_film(mesh, gap=lambda p, t: np.full(len(p), 1 + 0.5 * math.sin(math.pi * t) ** 2), dynamic_viscosity=1 / 12,
                                       time=times, prescribed_pressure={"left": 0.02, "right": 0.02}, cavitation_pressure=0.0)
    x, front, pressure = mesh.nodes[:, 0], [], []
    middle = np.flatnonzero((np.abs(x - 0.5) < 1e-9) & (mesh.nodes[:, 1] == 0))[0]
    for i in range(1, steps + 1):
        near = min(abs(times[i] - opened), abs(times[i] - closed)) <= 10.5 / 400
        if 1 - 2 * film[i] > 4 / 200:
            front.append(200 * abs(np.min(x[r.cavitated[i]], initial=0.5) - film[i]))
        elif film[i] == 0.5 and not near and abs(centre[i]) > 0.002:
            pressure.append(abs(r.pressure[i, middle] / centre[i] - 1))
    return np.array(front), np.array(pressure), r


def test_g9_opening_and_closing_plates_registered_not_met():
    """Registered: front within 2 cells at every step, centre pressure within 1 %, balance 1e-10. Only the balance holds at every step: the front
    misses at the steps next to rupture, the pressure at the last ones, where h' vanishes and backward Euler lags by half a step. Both errors
    shrink with the step."""
    front, pressure, r = opening_plates(400)
    assert np.max(np.abs(r.balance_residual)) <= 1e-10
    assert (len(front), len(pressure)) == (285, 96)
    assert np.sum(front > 2) == 3
    assert np.sum(pressure > 0.01) == 37 and np.max(pressure) == pytest.approx(0.0771, abs=5e-4)
    finer_front, finer, _ = opening_plates(800)
    assert np.max(finer_front) <= 2
    assert np.max(finer) == pytest.approx(0.5 * np.max(pressure), rel=0.02)


def test_g9b_rupture_judged_from_the_first_step():
    """Added at the second review, after G9 had run and before this case had: centre pressure within 1 % of the edge pressure up to rupture, then
    the front within 2 cells, with no step left out."""
    times, supply = np.linspace(0, 0.2, 321), 0.08
    film, centre, opened, _ = ref.opening_plates(times, supply)
    mesh = grid(np.linspace(0, 1, 201), [0.0, 0.02])
    r = tf.solve_transient_liquid_film(mesh, gap=lambda p, t: np.full(len(p), 1 + 0.5 * math.sin(math.pi * t) ** 2), dynamic_viscosity=1 / 12,
                                       time=times, prescribed_pressure={"left": supply, "right": supply}, cavitation_pressure=0.0)
    x = mesh.nodes[:, 0]
    middle = np.flatnonzero((np.abs(x - 0.5) < 1e-9) & (mesh.nodes[:, 1] == 0))[0]
    before = np.flatnonzero((times > 0) & (times <= opened))
    after = np.flatnonzero(1 - 2 * film > 4 / 200)
    assert len(before) > 50 and len(after) > 50
    assert np.max(np.abs(r.pressure[before, middle] - centre[before])) <= 0.01 * supply
    assert max(abs(np.min(x[r.cavitated[i]], initial=0.5) - film[i]) for i in after) <= 2 / 200
    assert np.max(np.abs(r.balance_residual)) <= 1e-10


@pytest.mark.parametrize("across", [8, 32])
def test_side_flow_of_a_short_ring_on_uniform_cells(across):
    """Swift-Stieber: the liquid that the condition creates at the ruptured edge is not a flow through that edge. Exact for L/D -> 0: eps U C L."""
    mesh = grid(np.linspace(0, 2 * math.pi, 121), np.linspace(0, 0.02, across + 1))
    r = tf.solve_liquid_film(mesh, gap=journal_gap(0.6, math.pi), dynamic_viscosity=MU, wall_velocity={"lower": (1.0, 0.0)}, cavitation="reynolds",
                             cavitation_pressure=0.0, prescribed_pressure={"bottom": 0.0, "top": 0.0}, periodic_tags=("left", "right"))
    assert sum(r.outward_volumetric_flow_rate.values()) == pytest.approx(0.6 * C * 0.02, rel=2e-3)


def ring(sides=0.0, cells=(120, 16), **changes):
    mesh = grid(np.linspace(0, 2 * math.pi, cells[0] + 1), np.linspace(0, 0.5, cells[1] + 1))
    given = dict(gap=journal_gap(0.5, math.pi), dynamic_viscosity=MU, wall_velocity={"lower": (1.0, 0.0)}, cavitation_pressure=0.0,
                 prescribed_pressure={"bottom": sides, "top": 0.0}, periodic_tags=("left", "right"))
    return tf.solve_liquid_film(mesh, **{**given, **changes})


@pytest.mark.parametrize("cells", [(60, 8), (120, 16)])
def test_a_ring_without_supply_drains_empty(cells):
    with pytest.raises(ValueError, match="runs empty"):
        ring(cells=cells)
    assert ring(sides=0.5, cells=(60, 8)).force > 0                                                         # a fed side
    assert ring(cells=(60, 8), cavitation="reynolds").force > 0                                             # a flooded film
    assert ring(cells=(60, 8), wall_velocity=None).force == 0                                               # nothing moves


@pytest.mark.parametrize("cells", [4, 8, 16, 32])
def test_an_open_film_without_supply_drains_empty(cells):
    """A pad without its inlet and a bearing without its groove pressure: refused on every mesh, not solved as an empty film."""
    pad = grid(np.linspace(0, 1, cells + 1), np.linspace(0, 1, cells + 1))
    given = dict(gap=lambda p: 1e-3 * (2 - p[:, 0]), dynamic_viscosity=1e-6, wall_velocity={"lower": (1.0, 0.0)}, cavitation_pressure=0.0)
    drains = dict.fromkeys(("right", "bottom", "top"), 0.0)
    with pytest.raises(ValueError, match="runs empty"):
        tf.solve_liquid_film(pad, prescribed_pressure=drains, **given)
    with pytest.raises(ValueError, match="runs empty"):                                                     # an inlet that carries nothing in
        tf.solve_liquid_film(pad, prescribed_pressure={**drains, "left": 0.0}, prescribed_film_fraction={"left": 0.0}, **given)
    wrapped = grid(np.linspace(0, 2 * math.pi, 4 * cells + 1), np.linspace(0, 1, cells + 1))
    with pytest.raises(ValueError, match="runs empty"):
        tf.solve_liquid_film(wrapped, prescribed_pressure={"bottom": 0.0, "top": 0.0}, **{**given, "gap": journal_gap(0.6, math.pi)})
    for fed in ({**drains, "left": 0.0}, {**drains, "right": 0.1}):
        assert tf.solve_liquid_film(pad, prescribed_pressure=fed, **given).force > 0
    assert tf.solve_liquid_film(pad, prescribed_pressure=drains, **{**given, "wall_velocity": None}).force == 0


# -- gas -----------------------------------------------------------------------------------------------------------

def gas_case(number, law="none", kn=0.0, cells=400):
    """h1/h2 = 2, Lambda = 6 mu U B/(p_a h2^2); nodes graded towards the trailing edge."""
    s = np.linspace(0, 1, cells + 1)
    grade = math.log(max(number, 10.0))
    x = np.expm1(-grade * s) / math.expm1(-grade)
    mesh = grid(x, [0.0, 0.01])
    pa, h2 = 1e5, 1e-4
    slip = {} if law == "none" else {"slip_model": law, "mean_free_path": kn * h2}
    r = tf.solve_gas_film(mesh, gap=lambda p: h2 * (2 - p[:, 0]), dynamic_viscosity=number * pa * h2**2 / 6, absolute_pressure=pa,
                          wall_velocity={"lower": (1.0, 0.0)}, prescribed_pressure={"left": pa, "right": pa}, **slip)
    shear = -r.film_friction_force["lower"][0] / 0.01 * 6 * h2 / (number * pa * h2**2) if law != "veijola" else None
    return r.outward_volumetric_flow_rate["right"] / 0.01 / (0.5 * h2), r.force / 0.01 / pa, shear, r


@pytest.mark.parametrize("number", [10.0, 100.0, 1000.0])
@pytest.mark.parametrize("law, kn", [("none", 0.0), ("first-order", 0.5), ("veijola", 0.5)])
def test_g10_g20_gas_slider(number, law, kn):
    flow, want, friction = ref.gas_slider(2.0, number, kn, law)
    got_flow, got, shear, r = gas_case(number, law, kn)
    assert got == pytest.approx(want, rel=5e-3)
    assert got_flow == pytest.approx(flow, rel=1e-3)
    assert abs(r.balance_residual) <= 1e-9
    if law == "veijola":
        assert r.film_friction_force is None
    else:
        assert shear == pytest.approx(friction, rel=5e-3)


def test_g10_slow_gas_is_a_liquid():
    assert gas_case(0.01)[1] == pytest.approx(0.01 / 6 * ref.slider(2.0)[0], rel=0.01)


def test_g13_manufactured_gas_order():
    errors = []
    for n in (12, 24, 48):
        mesh = distorted(n)
        film = tf._Film(mesh, dict.fromkeys(("left", "right", "bottom", "top"), MMS.pressure), None)
        at = np.einsum("qa,tad->tqd", tf._QP, film.corners).reshape(-1, 2)
        source = MMS.gas_source(at, 0.1).reshape(-1, 6)
        # a P1-weighted source: the same as the control volumes' to second order
        load_vector = film.scatter(np.einsum("t,q,tq,qa->ta", film.area, tf._QW, source, tf._QP))
        p = tf._solve_gas(film, MMS.gap(film.corners.reshape(-1, 2)).reshape(-1, 3), np.full(mesh.num_triangles, 1 / 12),
                          [np.array([0.8, 0.0]), np.array([0.0, -0.6])], tf._Slip("first-order", 0.1, None, 1.0), 1.0, load_vector)[0]
        errors.append(l2_error(mesh, p[film.node], MMS.pressure))
    assert np.all(np.log2(np.array(errors[:-1]) / errors[1:]) >= 1.9)


# -- squeeze film --------------------------------------------------------------------------------------------------

PA, GAP = 1e5, 1e-2


def squeeze(mesh, sigma, area, tags, length=1.0, **changes):
    given = dict(gap=GAP, dynamic_viscosity=sigma * PA * GAP**2 / (12 * 2 * math.pi * length**2), absolute_pressure=PA, displacement=1e-6,
                 frequency=1.0, vented_tags=tags)
    r = tf.solve_squeeze_film(mesh, **{**given, **changes})
    return np.array([r.film_stiffness, 2 * math.pi * r.film_damping_coefficient]) * GAP / (PA * area), r


ALL = ("left", "right", "bottom", "top")


def plate(sigma, beta, cells=64, graded=False):
    s = np.linspace(0, 1, cells + 1)
    if graded:
        s = 0.5 * (1 - np.cos(math.pi * s))
    return squeeze(grid(s, s / beta), sigma, 1 / beta, ALL)[0]


@pytest.mark.parametrize("sigma, beta", [(s, 1.0) for s in (1.0, 10.0, 2 * math.pi**2, 100.0)] + [(s, 0.5) for s in (1.0, 10.0, 100.0)])
def test_g11_blech(sigma, beta):
    assert np.max(np.abs(plate(sigma, beta) / ref.blech(sigma, beta) - 1)) <= 5e-3


@pytest.mark.parametrize("beta, damping_error", [(1.0, -0.01064), (0.5, -0.02054)])
def test_g11_blech_at_1000_registered_not_met(beta, damping_error):
    """Registered: 0.5 % on 64 x 64 uniform cells. The damping misses it (the edge layer is two cells wide); a graded mesh of the same size,
    chosen afterwards, reaches it."""
    error = plate(1000.0, beta) / ref.blech(1000.0, beta) - 1
    assert abs(error[0]) <= 5e-3
    assert error[1] == pytest.approx(damping_error, abs=2e-4)
    assert np.max(np.abs(plate(1000.0, beta, graded=True) / ref.blech(1000.0, beta) - 1)) <= 5e-3


def test_g11_order():
    want = ref.blech(10.0, 1.0)
    errors = [np.abs(plate(10.0, 1.0, n) / want - 1) for n in (16, 32, 64)]
    assert np.all(np.log2(errors[0] / errors[1]) >= 1.9) and np.all(np.log2(errors[1] / errors[2]) >= 1.9)


@pytest.mark.parametrize("sigma", [1.0, 10.0, 100.0])
def test_g12_wide_plate_and_disc(sigma):
    mesh = grid(np.linspace(0, 1, 129), [0.0, 0.1])
    assert np.max(np.abs(squeeze(mesh, sigma, 0.1, ("left", "right"))[0] / ref.strip(sigma) - 1)) <= 2e-3
    round_plate = disk_mesh(1.0, 48, 128)
    assert np.max(np.abs(squeeze(round_plate, sigma, math.pi, ("outer",))[0] / ref.disc(sigma) - 1)) <= 5e-3


def test_g14_slip_is_an_effective_viscosity():
    mesh = grid(np.linspace(0, 1, 17), np.linspace(0, 1, 17))
    mu = 10.0 * PA * GAP**2 / (24 * math.pi)
    for law, factor in (("first-order", 1 + 6 * 0.05), ("veijola", 1 + 9.638 * 0.05**1.159)):
        a = squeeze(mesh, 10.0, 1.0, ALL, slip_model=law, mean_free_path=0.05 * GAP)[0]
        assert a == pytest.approx(squeeze(mesh, 10.0, 1.0, ALL, dynamic_viscosity=mu / factor)[0], rel=1e-10)


def test_squeeze_film_signs_and_modes():
    """Closing the gap raises the pressure at once at high frequency; a tilt carries no net force; both coefficients are positive."""
    mesh = grid(np.linspace(0, 1, 33), np.linspace(0, 1, 33))
    k, r = squeeze(mesh, 1000.0, 1.0, ALL)
    assert r.force.real < 0 and np.all(k > 0)
    assert r.force == pytest.approx(-(r.film_stiffness - 2j * math.pi * r.film_damping_coefficient) * 1e-6, rel=1e-9)
    tilt, t = squeeze(mesh, 10.0, 1.0, ALL, displacement=lambda p: 1e-6 * (p[:, 0] - 0.5))
    assert abs(t.force) < 0.05 * abs(squeeze(mesh, 10.0, 1.0, ALL)[1].force) and np.all(tilt > 0)


# -- validity and refusals -----------------------------------------------------------------------------------------

def messages(call):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        call()
    return [str(w.message) for w in seen if issubclass(w.category, tf.ThinFilmWarning)]


def wedge(slope, h=1e-3, **changes):
    mesh = grid(np.linspace(0, 1, 9), np.linspace(0, 1, 9))
    given = dict(gap=lambda p: h + slope * p[:, 0], dynamic_viscosity=1.0, prescribed_pressure={"left": 1.0, "right": 0.0}, cavitation="none")
    return lambda: tf.solve_liquid_film(mesh, **{**given, **changes})


def gas_plate(**changes):
    mesh = grid(np.linspace(0, 1, 33), [0.0, 1.0])
    given = dict(gap=1e-3, dynamic_viscosity=1e-3, absolute_pressure=PA, prescribed_pressure={"left": PA, "right": PA})
    return lambda: tf.solve_gas_film(mesh, **{**given, **changes})


def moving_plate(**changes):
    mesh = grid(np.linspace(0, 1, 9), np.linspace(0, 1, 9))
    return lambda: squeeze(mesh, 1.0, 1.0, ALL, **{"gap": 1e-3, **changes})


@pytest.mark.parametrize("word, quiet, loud", [
    ("gap slope", wedge(0.29, 1e-3), wedge(0.31, 1e-3)),
    ("open edge", wedge(0.0, 0.0249), wedge(0.0, 0.0251)),                        # 2 area/open length = 1
    ("inertia", wedge(0.0, mass_density=0.99e6, wall_velocity={"lower": (1.0, 0.0)}), wedge(0.0, mass_density=1.01e6, wall_velocity={"lower": (1.0, 0.0)})),
    ("turbulent", wedge(0.0, mass_density=0.99e6, wall_velocity={"lower": (1.0, 0.0)}), wedge(0.0, mass_density=1.01e6, wall_velocity={"lower": (1.0, 0.0)})),
    ("zero absolute", wedge(0.0, prescribed_pressure={"left": 0.0, "right": -101300.0}),
     wedge(0.0, prescribed_pressure={"left": 0.0, "right": -101400.0})),
    ("Knudsen", gas_plate(mean_free_path=0.99e-5), gas_plate(mean_free_path=1.01e-5)),
    ("Knudsen", gas_plate(mean_free_path=0.99e-4, slip_model="first-order"), gas_plate(mean_free_path=1.01e-4, slip_model="first-order")),
    ("Knudsen", gas_plate(mean_free_path=0.879, slip_model="veijola"), gas_plate(mean_free_path=0.881, slip_model="veijola")),
    # 12 mu U/2 dx/(p h^2) = 2 at U = 2 * 0.1 * 32/(12e-3/2)
    ("Peclet", gas_plate(wall_velocity={"lower": (0.99 * 6.4 / 6e-3, 0.0)}), gas_plate(wall_velocity={"lower": (1.01 * 6.4 / 6e-3, 0.0)})),
    ("displacement", moving_plate(displacement=0.99e-4), moving_plate(displacement=1.01e-4)),
])
def test_g16_each_warning_on_one_side_of_its_limit(word, quiet, loud):
    assert not [m for m in messages(quiet) if word in m]
    assert len([m for m in messages(loud) if word in m]) == 1
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = loud()
    code = next(w.message.code for w in caught if word in str(w.message))
    assert code == "lowest_pressure" or code in (r[-1] if isinstance(r, tuple) else r).validity
    assert all(w.filename == __file__ for w in caught)                                    # the warning points at the caller


def test_a_travelling_gap_is_judged_by_its_own_slope():
    """Its largest value over time is flat; the gap at every instant is not."""
    def run(amplitude):
        times = np.linspace(0, 1, 33)
        return lambda: tf.solve_transient_liquid_film(
            grid(np.linspace(0, 1, 33), [0.0, 0.1]), gap=lambda p, t: 0.6 + amplitude * np.sin(2 * math.pi * (p[:, 0] - t)), dynamic_viscosity=1.0,
            time=times, prescribed_pressure={"left": 1e3, "right": 1e3}, cavitation_pressure=0.0)
    assert run(0.5)().validity["gap_slope"] == pytest.approx(math.pi, rel=0.01)
    assert [m for m in messages(run(0.05)) if "gap slope" in m]
    assert not [m for m in messages(run(0.045)) if "gap slope" in m]


def closing_pad(cells, ratio, across=False, moving=True):
    """A pad of unit length whose gap closes ``ratio`` times along (or across) the flow, on square cells, and its closed-form load."""
    line = np.linspace(0, 1, cells + 1)
    gap = lambda p: 1e-3*(1 + (ratio - 1)*(1 - p[:, 1 if across else 0]))
    kwargs = {"wall_velocity": {"lower": (1.0, 0.0)}, "prescribed_pressure": {"left": 0.0, "right": 0.0}} if moving else \
        {"prescribed_pressure": {"left": 1.0, "right": 0.0}}
    load = 6e-3/(1e-6*(ratio - 1)**2)*(math.log(ratio) - 2*(ratio - 1)/(ratio + 1))
    return lambda: tf.solve_liquid_film(grid(line, line), gap=gap, dynamic_viscosity=1e-3, cavitation="none", **kwargs), load


def test_a_gap_that_closes_within_an_element_is_warned_of():
    """Ten times on 5 cells: the load is 36 % low. As many times finer as the warning says, it is within 5 % and quiet."""
    coarse, load = closing_pad(5, 10.0)
    found = [m for m in messages(coarse) if "within an element" in m]
    assert len(found) == 1 and abs(coarse().force/load - 1) > 0.3 and coarse().validity["gap_change_per_element"] > 0.13
    finer = float(found[0].split("about ")[1].split(" times")[0])
    assert finer == pytest.approx(coarse().validity["gap_change_per_element"]/0.10, rel=0.05)
    fine, _ = closing_pad(math.ceil(5*finer), 10.0)
    assert not messages(fine) and abs(fine().force/load - 1) < 0.05


def test_a_narrow_corner_that_the_flow_avoids_is_not_warned_of():
    """A gap that closes obliquely, ten times to one corner, between two pressures: the elements at that corner change it by
    a half, but the flow turns to the wide side and is right to 1 % (an independent review found 32 such false warnings)."""
    def run(n):
        line = np.linspace(0, 1, n + 1)
        return lambda: tf.solve_liquid_film(grid(line, line), gap=lambda p: 1e-3*(10 - 4.5*p[:, 0] - 4.5*p[:, 1]), dynamic_viscosity=1e-3,
                                            prescribed_pressure={"left": 1.0, "right": 0.0}, cavitation="none")
    coarse, fine = run(16)(), run(96)()
    assert abs(coarse.outward_volumetric_flow_rate["right"]/fine.outward_volumetric_flow_rate["right"] - 1) < 0.01
    assert abs(coarse.force/fine.force - 1) < 0.01 and not messages(run(16))


def test_a_gap_that_changes_across_the_flow_or_without_a_pressure_is_not():
    """Across the flow the elements' mean of h^3 is exact; with no pressure-driven flow the ratio does not matter."""
    across, _ = closing_pad(5, 10.0, across=True, moving=False)
    exact = (10**4 - 1)/36*1e-9/(12*1e-3)
    assert across().outward_volumetric_flow_rate["right"] == pytest.approx(exact, rel=1e-12)
    assert not [m for m in messages(across) if "within an element" in m]
    level = lambda: tf.solve_liquid_film(grid(np.linspace(0, 1, 6), np.linspace(0, 1, 6)), gap=lambda p: 1e-3*(10 - 9*p[:, 0]), dynamic_viscosity=1e-3,
                                         prescribed_pressure={"left": 3.0, "right": 3.0}, cavitation="none")
    assert not messages(level) and level().validity["gap_change_per_element"] == 0.0


def test_g16_squeeze_inertia_and_unchecked():
    mu = 1e-3
    limit = mu / (2 * math.pi * 1e-6)
    assert not messages(moving_plate(dynamic_viscosity=mu, mass_density=0.99 * limit))
    assert "inertia" in messages(moving_plate(dynamic_viscosity=mu, mass_density=1.01 * limit))[0]
    assert wedge(0.0)().validity["film_inertia_number"] is None


@pytest.mark.parametrize("call, words", [
    (wedge(0.0, prescribed_pressure={}), "pressure level"),
    (gas_plate(prescribed_pressure={}), "pressure level"),
    (moving_plate(vented_tags=()), "pressure level"),
    (wedge(0.0, cavitation="mass-conserving"), "cavitation_pressure"),
    (wedge(0.0, cavitation_pressure=0.0), "no meaning"),
    (wedge(0.0, cavitation="jfo"), "cavitation must be"),
    (wedge(0.0, cavitation="reynolds", cavitation_pressure=0.5), "below the cavitation_pressure"),
    (wedge(0.0, cavitation="mass-conserving", cavitation_pressure=0.0, film_gap_rate=1.0), "transient"),
    (wedge(0.0, cavitation="mass-conserving", cavitation_pressure=0.0, gap_moves_with="upper"), "transient"),
    (wedge(0.0, gap_moves_with="both"), "gap_moves_with"),
    (wedge(0.0, prescribed_film_fraction={"left": 0.5}), "mass-conserving"),
    (wedge(0.0, cavitation="mass-conserving", cavitation_pressure=0.0, prescribed_film_fraction={"left": 1.5}), "between 0 and 1"),
    (wedge(0.0, gap=0.0), "positive"),
    (wedge(0.0, gap=lambda p: p[:, 0]), "positive"),
    (wedge(0.0, wall_velocity={"middle": (1.0, 0.0)}), "lower"),
    (wedge(0.0, wall_velocity={"lower": 1.0}), "two components"),
    (wedge(0.0, prescribed_pressure={"side": 0.0}), "no boundary edge tag"),
    (wedge(0.0, periodic_tags=("top", "left")), "translates"),
    (gas_plate(slip_model="first-order"), "mean_free_path"),
    (gas_plate(slip_model="veijola", mean_free_path=1e-6, accommodation_coefficient=0.9), "first-order"),
    (gas_plate(accommodation_coefficient=0.9), "first-order"),
    (gas_plate(slip_model="first-order", mean_free_path=1e-6, accommodation_coefficient=1.1), "at most 1"),
    (gas_plate(prescribed_pressure={"left": 0.0}), "absolute"),
    (moving_plate(displacement=0.0), "vanish"),
    (moving_plate(vented_tags="left"), "sequence"),
])
def test_g16_refusals(call, words):
    with pytest.raises(ValueError, match=words):
        call()


def test_balance_residual_of_a_film_with_one_open_edge():
    """Nothing flows through the edge; the residual is rounding over the flow inside, not over that rounding."""
    mesh = grid(np.linspace(0, 1, 17), [0.0, 0.1])
    gap = lambda p: 1e-3 * (2 - p[:, 0])
    wall = {"lower": (1.0, 0.0)}
    r = tf.solve_liquid_film(mesh, gap=gap, dynamic_viscosity=1e-6, wall_velocity=wall, prescribed_pressure={"left": 0.0}, cavitation="none")
    assert r.pressure.max() > 0 and abs(r.balance_residual) < 1e-12
    g = tf.solve_gas_film(mesh, gap=gap, dynamic_viscosity=1e-6, absolute_pressure=1.0, wall_velocity=wall, prescribed_pressure={"left": 1.0})
    assert g.pressure.max() > 1 and abs(g.balance_residual) < 1e-9


def test_a_film_fraction_above_the_cavitation_pressure_is_refused():
    def run(fraction):
        return slider(8, "mass-conserving", prescribed_pressure={"left": 0.5, "right": 0.0}, prescribed_film_fraction={"left": fraction})[1]
    with pytest.raises(ValueError, match="full there"):
        run(0.5)
    assert run(1.0).force > 0


def two_pads(**tags):
    """Two separate wedges; the edge tags of the second end in 2."""
    a = grid(np.linspace(0, 1, 9), [0.0, 0.1])
    n = a.num_nodes
    second = {f"{tag} 2": edges + n for tag, edges in a.boundary_edges.items()}
    return Mesh(np.vstack([a.nodes, a.nodes + (2.0, 0.0)]), np.vstack([a.triangles, a.triangles + n]), {}, {**a.boundary_edges, **second, **tags})


@pytest.mark.parametrize("cavitation", ["none", "reynolds", "mass-conserving"])
def test_every_separate_piece_needs_a_pressure(cavitation):
    given = dict(gap=lambda p: 1e-3 * (2 - p[:, 0] % 2.0), dynamic_viscosity=1e-6, wall_velocity={"lower": (1.0, 0.0)}, cavitation=cavitation,
                 cavitation_pressure=None if cavitation == "none" else 0.0)
    with pytest.raises(ValueError, match="separate piece"):
        tf.solve_liquid_film(two_pads(), prescribed_pressure={"left": 0.0, "right": 0.0}, **given)
    both = tf.solve_liquid_film(two_pads(), prescribed_pressure=dict.fromkeys(("left", "right", "left 2", "right 2"), 0.0), **given)
    assert both.force == pytest.approx(2 * slider(8, cavitation)[1].force, rel=1e-9)


def test_a_separate_piece_of_gas():
    gas = dict(gap=1e-3, dynamic_viscosity=1e-6, absolute_pressure=1.0)
    with pytest.raises(ValueError, match="separate piece"):
        tf.solve_gas_film(two_pads(), prescribed_pressure={"left": 1.0}, **gas)
    # a sealed plate that is squeezed only compresses its gas: k = p_a A/h, no damping
    r = tf.solve_squeeze_film(two_pads(), displacement=lambda p: 1e-6 * (p[:, 0] > 1.5), frequency=1.0, vented_tags=("left",), **gas)
    assert r.film_stiffness == pytest.approx(0.1 / 1e-3, rel=1e-9)
    assert abs(r.film_damping_coefficient) < 1e-9 * r.film_stiffness


def test_a_tag_without_edges_is_refused():
    mesh = two_pads(nothing=np.empty((0, 2), dtype=int))
    for tags in (("nothing",), ("left", "nothing")):
        with pytest.raises(ValueError, match="holds no edge"):
            tf.solve_liquid_film(mesh, gap=1e-3, dynamic_viscosity=1.0, prescribed_pressure=dict.fromkeys(tags, 0.0), cavitation="none")


def test_results_are_read_only_and_say_their_units():
    r = slider(8)[1]
    with pytest.raises(ValueError):
        r.pressure[0] = 1.0
    with pytest.raises(dataclasses.FrozenInstanceError):
        r.force = 0.0
    assert r.units["force"] == "N"
