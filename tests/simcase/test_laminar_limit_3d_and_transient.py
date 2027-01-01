# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-LAMINAR-LIMIT`` of the 3D and the transient flow kinds: one straight round or rectangular duct, and nothing else.

The criteria were registered before the code (2027-01-01). Silent at a Reynolds number of 2250 and said at 2350, for a pipe, a
square duct and one of 1:5, in every kind; the same number for a duct that is turned, drawn in another unit, driven from the other
end or with its walls written first; no number for any other shape; the results unchanged. 1:5 and the coarse pipe are there so
that a wrong hydraulic diameter, the largest speed in place of the mean, or the drawn circle's area in place of the mesh's fails.
"""

import copy
import itertools
import math

import numpy as np
import pytest

from simcase import Document, DocumentError, flow2d, run, straight_duct3d

RHO, MU = 998.0, 1.002e-3
STILL = ["0 m/s"] * 3
STOKES, STEADY, TRANSIENT = "flow.stokes3d", "flow.navier_stokes3d", "flow.transient_navier_stokes3d"
WALLS = ("left", "right", "bottom", "top")


def kernel():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")


def document(kind, domain, features, velocity, outlet, size, unit, steps=(0.0, 0.01, 0.02), dimension="3d", background=None):
    return {"openphysics": "0.3", "name": "duct",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": dimension, "length_unit": unit, "domain": domain, "background": {"material": background}, "features": features,
                **({"depth": None} if dimension == "2d" else {})}}},
            "materials": {"water": {"dynamic_viscosity": f"{MU} Pa s", "mass_density": f"{RHO} kg/m^3"}},
            "physics": {"f": {"type": kind, "prescribed_velocity": velocity, "traction": {outlet: ["0 Pa"] * (2 if dimension == "2d" else 3)}}},
            "mesh": {"element_size": f"{size!r} {unit}"},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(steps)}} if "transient" in kind else {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def slab(kind, reynolds, width=10.0, height=10.0, length=5.0, cells=2, unit="mm", walls_first=False, reverse=False, **more):
    """A duct of ``width`` by ``height`` mm along z, as a lone ``layers`` slab."""
    u = {"mm": 1.0, "m": 1e-3}[unit]
    speed = reynolds * MU / (RHO * 2e-3 * width * height / (width + height))
    inlet, outlet = ("z1", "z0") if reverse else ("z0", "z1")
    opening, walls = {inlet: ["0 m/s", "0 m/s", f"{-speed if reverse else speed!r} m/s"]}, {w: STILL for w in WALLS}
    domain = {"xmin": 0, "xmax": width * u, "ymin": 0, "ymax": height * u, "zmin": 0, "zmax": length * u}
    layers = [{"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "f", "thickness": length * u, "material": "water"}]}]
    return document(kind, domain, layers, {**walls, **opening} if walls_first else {**opening, **walls}, outlet,
                    min(width, height) / cells * u, unit, **more)


def pipe(kind, reynolds, cells=3, length=3.0, walls_first=True, unit="mm", **more):
    """A pipe of 10 mm diameter along z."""
    u = {"mm": 1.0, "m": 1e-3}[unit]
    domain = {"xmin": -10 * u, "xmax": 10 * u, "ymin": -10 * u, "ymax": 10 * u, "zmin": 0, "zmax": length * u}
    drawn = [{"name": "pipe", "id": "pipe", "type": "cylinder", "cx": 0, "cy": 0, "r": 5 * u, "zmin": 0, "zmax": length * u, "material": "water"}]
    opening, wall = {"pipe.bottom": ["0 m/s", "0 m/s", f"{reynolds * MU / (RHO * 0.010)!r} m/s"]}, {"pipe.side": STILL}
    return document(kind, domain, drawn, {**wall, **opening} if walls_first else {**opening, **wall}, "pipe.top", 10 / cells * u, unit, **more)


def channel(reynolds, table=None, steps=(0.0, 0.01, 0.02), initial=None):
    speed = reynolds * MU / (RHO * 0.010)
    still = ["0 m/s", "0 m/s"]
    inlet = [f"{speed!r} m/s", "0 m/s"] if table is None else {
        "x": {"waveform": "table", "time": {"unit": "s", "values": table[0]}, "values": {"unit": "m/s", "values": [speed * f for f in table[1]]}},
        "y": "0 m/s"}
    tree = document("flow.transient_navier_stokes2d", {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 5}, [],
                    {"left": inlet, "bottom": still, "top": still}, "right", 1.0, "mm", steps, "2d", "water")
    if initial is not None:
        tree["physics"]["f"]["initial_velocity"] = [f"{initial * MU / (RHO * 0.010)!r} m/s", "0 m/s"]
    return tree


def solved(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def said(holder):
    return [d for d in getattr(holder, "doc", holder).diagnostics if d.code == "W-LAMINAR-LIMIT"]


# ------------------------------------------------------------------------------------------------- the limit, by a run

SHAPES = {"pipe": (lambda kind, re: pipe(kind, re), "pipe", 0.010),
          "square": (lambda kind, re: slab(kind, re), "rectangular duct", 0.010),
          "1:5": (lambda kind, re: slab(kind, re, height=50.0, length=3.0), "rectangular duct", 1 / 60)}


@pytest.mark.parametrize("kind", [STOKES, STEADY, TRANSIENT])
@pytest.mark.parametrize("shape", list(SHAPES))
def test_l1_silent_at_2250_and_said_at_2350(kind, shape):
    if shape == "pipe":
        kernel()
    make, name, diameter = SHAPES[shape]
    for reynolds in (2250, 2350):
        result = solved(make(kind, reynolds))
        found = result.summary()["duct_flow"]
        assert found["shape"] == name and found["laminar_limit"]["value"] == flow2d.LAMINAR_LIMIT == 2300.0
        assert found["hydraulic_diameter"]["value"] == pytest.approx(diameter, rel=1e-9)
        assert found["reynolds_number"]["value"] == pytest.approx(reynolds, rel=1e-6)
        assert [d.path for d in said(result)] == ["physics.f"] * (reynolds > 2300)
        assert kind != TRANSIENT or found["time"]["value"] == 0.01           # a steady speed: the first step, whatever its rounding
        assert any(line.startswith(f"{name}: Reynolds number") for line in "\n".join(result.log).split("\n"))
        # validate says it of the slab alone, whose sides it knows without a mesh; the run does not repeat it
        assert len(said(Document.from_dict(make(kind, reynolds)))) == (reynolds > 2300 and shape != "pipe")


def test_l1_the_transient_channel():
    for reynolds in (2250, 2350):
        result = solved(channel(reynolds))
        assert result.duct_flow["reynolds_number"] == pytest.approx(reynolds, rel=1e-9)
        assert len(said(result)) == len(said(Document.from_dict(channel(reynolds)))) == (reynolds > 2300)


def test_l1_a_coarse_pipe_that_leaks_at_its_rim_stays_below_the_limit():
    """The inlet written first moves the rim of the wall, whose flat faces then leak 2.7 %: the outlet carries 2312, the inlet the
    prescribed flow."""
    kernel()
    result = solved(pipe(STOKES, 2250, cells=2, length=10.0, walls_first=False))
    flow = result.volumetric_flow_rate
    assert abs(flow["pipe.top"] / flow["pipe.bottom"]) > 1.02
    assert result.duct_flow["reynolds_number"] == pytest.approx(2250, rel=1e-6) and not said(result)


def test_l2_unit_end_and_order_do_not_matter():
    first = solved(slab(STOKES, 2350, height=50.0)).duct_flow["reynolds_number"]
    for more in ({"unit": "m"}, {"reverse": True}, {"walls_first": True}):
        other = solved(slab(STOKES, 2350, height=50.0, **more))
        assert other.duct_flow["reynolds_number"] == pytest.approx(first, rel=1e-9) and len(said(other)) == 1


# ------------------------------------------------------------------------------------------------- the finder, on meshes made here

class Body:
    """Tetrahedra on a grid of boxes: ``keep(i, j, k)`` of a cell, ``place`` of its nodes; the faces at the two ends of k are
    "in" and "out", all others "side" (``name`` may say otherwise)."""

    def __init__(self, counts, keep=None, place=None, name=None):
        nx, ny, nz = counts
        index = np.arange((nx + 1) * (ny + 1) * (nz + 1)).reshape(nx + 1, ny + 1, nz + 1)
        grid = np.stack(np.meshgrid(*(np.arange(n + 1.0) for n in counts), indexing="ij"), axis=-1).reshape(-1, 3)
        tets = []
        for i, j, k in itertools.product(range(nx), range(ny), range(nz)):
            if keep is None or keep(i, j, k):
                for order in itertools.permutations(range(3)):               # Kuhn's six tetrahedra of a box
                    at, path = [i, j, k], [index[i, j, k]]
                    for axis in order:
                        at[axis] += 1
                        path.append(index[tuple(at)])
                    tets.append(path)
        used, tets = np.unique(tets, return_inverse=True)
        self.made(grid[used], tets.reshape(-1, 4), nz, place, name)

    def made(self, grid, tets, top, place, name):
        self.nodes = (np.array([place(*p) for p in grid], dtype=float) if place else grid * 1.0)
        faces, seen = {}, {}
        for tet in tets:
            for k in range(4):
                face = np.delete(tet, k)
                seen[tuple(sorted(face))] = seen.get(tuple(sorted(face)), 0) + 1
                faces[tuple(sorted(face))] = (face, tet[k])
        self.inner = [f for f, n in seen.items() if n == 2]
        self.outer, tags = [], {}
        for key, (face, apex) in faces.items():
            if seen[key] == 1:
                a, b, c = self.nodes[face]
                outward = np.cross(b - a, c - a) @ (self.nodes[apex] - a) < 0
                face = face if outward else face[[0, 2, 1]]
                level = grid[face]
                tag = "in" if (level[:, 2] == 0).all() else "out" if (level[:, 2] == top).all() else "side"
                tags.setdefault((name(level) if name else None) or tag, []).append(face)
                self.outer.append(face)
        self.tagged_faces = {t: np.array(f) for t, f in tags.items()}

    def outward_boundary_faces(self):
        return np.array(self.outer)


def prism(outline, levels=2, place=None):
    """A star-shaped outline (n, 2) about the origin, extruded by ``levels`` along z."""
    n = len(outline)
    flat = np.vstack([[0.0, 0.0], outline])
    nodes = np.array([[x, y, k] for k in range(levels + 1) for x, y in flat])
    tets = []
    for k, i in itertools.product(range(levels), range(n)):
        low = sorted([0, 1 + i, 1 + (i + 1) % n])
        high = [v + n + 1 for v in low]
        corners = [v + k * (n + 1) for v in (*low, *high)]
        tets += [[corners[v] for v in t] for t in ((0, 1, 2, 5), (0, 1, 4, 5), (0, 3, 4, 5))]
    body = Body.__new__(Body)
    body.made(nodes, np.array(tets), levels, place, None)
    return body


def ring(count, turn=0.0, arc=2 * math.pi):
    at = turn + arc * np.arange(count) / (count if arc > 6 else count - 1)
    return np.column_stack([np.cos(at), np.sin(at)])


FORWARD = {"in": (0.0, 0.0, 1.0), "side": (0.0, 0.0, 0.0)}


def test_the_bodies_made_here_are_found_when_they_are_ducts():
    duct = straight_duct3d.find(Body((2, 3, 2), place=lambda x, y, z: (x, 2 * y, z)), FORWARD)
    assert duct.shape == "rectangular duct" and duct.hydraulic_diameter == pytest.approx(2 * 2 * 6 / 8, rel=1e-12)
    for count in (12, 16):
        duct = straight_duct3d.find(prism(ring(count)), FORWARD)
        assert duct.shape == "pipe" and duct.hydraulic_diameter == pytest.approx(2.0, rel=1e-12)
        assert np.linalg.norm(duct.areas[0].sum(axis=0)) == pytest.approx(count / 2 * math.sin(2 * math.pi / count), rel=1e-12)


@pytest.mark.parametrize("body, speed", [(lambda place: Body((1, 1, 2), place=lambda x, y, z: place(x, 5 * y, 3 * z)), 1.0),
                                         (lambda place: prism(ring(16), place=place), 1.0)], ids=["1:5", "pipe"])
def test_l2_a_turned_duct_gives_the_same_number(body, speed):
    turn = np.linalg.qr(np.random.default_rng(7).normal(size=(3, 3)))[0]
    turn *= np.linalg.det(turn)
    found = []
    for matrix in (np.eye(3), turn):
        mesh = body(lambda *p, m=matrix: 1e-3 * (m @ np.array(p) + 4.0))
        # a parabola-like field on the P2 nodes that vanishes at the walls is not needed: a shear is exact, and its mean is known
        edges = np.unique(np.sort(np.concatenate([np.array(mesh.outer)[:, p] for p in ([0, 1], [1, 2], [2, 0])]), axis=1), axis=0)
        points = np.concatenate([mesh.nodes, mesh.nodes[edges].mean(axis=1)])
        local = (points / 1e-3 - 4.0) @ matrix
        velocity = (speed * (1 + 0.3 * (local[:, 1] - local[:, 1].mean()) ** 2))[:, None] * matrix[:, 2]
        given = {"in": matrix[:, 2], "side": np.zeros(3)}
        duct = straight_duct3d.find(mesh, given)
        found.append((duct.hydraulic_diameter, float(duct.mean_speed(len(mesh.nodes), edges, velocity)),
                      float(straight_duct3d.prescribed_speed(mesh, duct, given))))
    assert found[1] == pytest.approx(found[0], rel=1e-9)
    assert found[0][2] == pytest.approx(1.0, rel=1e-12)


def _cells(name):
    """Bodies that are no single straight round or rectangular duct."""
    bend = Body((1, 4, 4), keep=lambda i, j, k: j == 0 or k == 3, name=lambda p: "out" if (p[:, 1] == 4).all() else "side" if (p[:, 2] == 4).all() else None)
    half = ring(13, arc=math.pi)
    half[:, 1] -= 0.3                                                        # about a point inside, its flat side without a node
    return {
        "a bend": (bend, FORWARD),
        "a bent pipe": (prism(ring(16), 4, place=lambda x, y, z: ((3 + x) * math.cos(z / 3), y, (3 + x) * math.sin(z / 3))), FORWARD),
        "a branch": (Body((1, 3, 4), keep=lambda i, j, k: j == 0 or k == 2, name=lambda p: "branch" if (p[:, 1] == 3).all() else None), FORWARD),
        "a taper": (Body((2, 2, 3), place=lambda x, y, z: (x * (1 - z / 10), y, z)), FORWARD),
        "a cone": (prism(ring(16), 3, place=lambda x, y, z: (x * (1 - z / 10), y * (1 - z / 10), z)), FORWARD),
        "a step": (Body((1, 2, 4), keep=lambda i, j, k: j == 0 or k > 1), FORWARD),
        "an obstacle": (Body((3, 3, 3), keep=lambda i, j, k: (i, j, k) != (1, 1, 1)), FORWARD),
        "an annulus": (Body((3, 3, 2), keep=lambda i, j, k: (i, j) != (1, 1)), FORWARD),
        "two ducts": (Body((3, 1, 2), keep=lambda i, j, k: i != 1), FORWARD),
        "an oblique end": (Body((2, 2, 3), place=lambda x, y, z: (x, y, z + (z == 3) * 0.3 * x)), FORWARD),
        "a hexagon": (prism(ring(6)), FORWARD),
        "a half round": (prism(half), FORWARD),
        "an end partly closed by a wall": (Body((2, 2, 2), name=lambda p: "side" if (p[:, 2] == 2).all() and p[:, 0].max() <= 1 else None), FORWARD),
        "an end partly held at zero across it": (Body((2, 2, 2), name=lambda p: "lid" if (p[:, 2] == 2).all() and p[:, 0].max() <= 1 else None),
                                                 {**FORWARD, "lid": (1.0, 0.0, 0.0)}),
        "a cavity under a lid": (Body((2, 2, 2)), {"in": (1.0, 0.0, 0.0), "side": (0.0, 0.0, 0.0), "out": (0.0, 0.0, 0.0)}),
        "a moving wall": (Body((2, 2, 2), name=lambda p: "belt" if (p[:, 0] == 2).all() else None), {**FORWARD, "belt": (0.0, 0.0, 1.0)}),
        "a half model with an open side": (Body((2, 2, 2), name=lambda p: "symmetry" if (p[:, 0] == 2).all() else None), FORWARD),
        "no wall": (Body((2, 2, 2)), {"in": (0.0, 0.0, 1.0)}),
    }[name]


SILENT = ("a bend", "a bent pipe", "a branch", "a taper", "a cone", "a step", "an obstacle", "an annulus", "two ducts", "an oblique end", "a hexagon",
          "a half round", "an end partly closed by a wall", "an end partly held at zero across it", "a cavity under a lid", "a moving wall",
          "a half model with an open side", "no wall")


@pytest.mark.parametrize("name", SILENT)
def test_l5_no_number_for_another_shape(name):
    assert straight_duct3d.find(*_cells(name)) is None


def test_l5_no_number_with_a_velocity_held_inside_the_fluid():
    body = Body((2, 2, 2))
    assert straight_duct3d.find(body, FORWARD) is not None
    body.tagged_faces["screen"] = np.array(body.inner[:2])
    assert straight_duct3d.find(body, {**FORWARD, "screen": (0.0, 0.0, 0.0)}) is None


def test_l5_no_number_without_one_density():
    creeping = slab(STOKES, 5000)
    del creeping["materials"]["water"]["mass_density"]
    two = slab(STEADY, 20)
    two["materials"]["oil"] = {"dynamic_viscosity": "0.1 Pa s", "mass_density": "900 kg/m^3"}
    layer = two["geometry"]["components"]["c"]["features"][0]["layers"]
    layer[0]["thickness"] = 2.5
    layer.append({"name": "g", "thickness": 2.5, "material": "oil"})
    for tree in (creeping, two):
        result = solved(tree)
        assert result.duct_flow is None and "duct_flow" not in result.summary() and not said(result)


# ------------------------------------------------------------------------------------------------- time, refusals, accept, words

TIMES = (0.0, 0.01, 0.02, 0.03, 0.04)


def test_l6_the_largest_mean_speed_over_the_solved_times():
    peak = ([0, 0.02, 0.04], [0, 1, 0])
    result = solved(channel(2350, peak, TIMES))
    found = result.summary()["duct_flow"]
    assert found["reynolds_number"]["value"] == pytest.approx(2350, rel=1e-9) and found["time"]["value"] == 0.02
    assert found["share_of_time_above_laminar_limit"] == pytest.approx(0.25)
    message, = [d.message for d in said(result)]
    assert "reaches 2350 at 0.02 s" in message and "25 % of the solved time" in message and "A flow held there" in message
    before, = said(Document.from_dict(channel(2350, peak, TIMES)))
    assert before.message == message
    assert not said(solved(channel(2250, peak, TIMES)))
    slow = solved(channel(100, steps=TIMES, initial=5000))                   # a fast start that is given, not solved
    assert not said(slow) and slow.duct_flow["reynolds_number"] == pytest.approx(100, rel=1e-9)


@pytest.mark.parametrize("make", [lambda: slab(STEADY, 50000, length=30.0, cells=1), lambda: slab(TRANSIENT, 50000, length=30.0, steps=(0.0, 1.0, 2.0)), lambda: channel(50000)],
                         ids=["steady", "transient", "channel"])
def test_l7_a_refused_duct_says_its_reynolds_number_too(make):
    with pytest.raises(DocumentError) as error:
        solved(make())
    text = str(error.value)
    assert error.value.diagnostics[0].code == "E-DOMAIN" and "or raise the viscosity. The Reynolds number of this" in text
    assert "is 5e+04, above 2300, where the real flow is usually turbulent" in text and "Darcy-Weisbach" in text


def test_l7_a_finder_that_fails_leaves_the_refusal_as_it_was(monkeypatch):
    kernel()
    tree, texts = pipe(STEADY, 50000, cells=2), []
    for find in (straight_duct3d.find, lambda *a: 1 / 0):
        monkeypatch.setattr(straight_duct3d, "find", find)
        with pytest.raises(DocumentError) as error:
            solved(tree)
        texts.append(str(error.value))
    assert texts[0].startswith(texts[1]) and texts[1].endswith("or raise the viscosity")
    assert texts[0][len(texts[1]):].startswith(". The Reynolds number of this pipe is 5e+04, above 2300")


def test_l7_another_shape_keeps_its_words():
    tree = slab(STEADY, 50000, length=30.0, cells=1)
    del tree["physics"]["f"]["prescribed_velocity"]["left"]                  # a side left open
    with pytest.raises(DocumentError) as error:
        solved(tree)
    assert str(error.value).endswith("or raise the viscosity")


def test_l9_accept_and_a_second_run():
    tree = slab(STOKES, 5000)
    tree["physics"]["f"]["accept"] = {"W-LAMINAR-LIMIT": "a creeping reference"}
    doc = Document.from_dict(tree)
    first, second = run(doc, verbose=False), run(doc, verbose=False)
    for result in (first, second):
        assert [d.acknowledged for d in said(result)] == ["a creeping reference"]


def test_l12_creeping_flow_says_that_it_leaves_out_inertia():
    words = "creeping flow leaves out inertia: right for slow or very viscous flow, a Reynolds number below about 1"
    assert words in Document.from_dict(slab(STOKES, 1)).summary() and words in Document.from_dict(slab(STOKES, 5000)).summary()
    assert words not in Document.from_dict(slab(STEADY, 1)).summary()


# ------------------------------------------------------------------------------------------------- thermal.conjugate3d

def cooled(reynolds, height=None, cells=3, length=3.0):
    """Water through a block of copper: a pipe of 10 mm, or a duct of 10 by ``height`` mm."""
    if height is None:
        drawn = {"name": "pipe", "id": "pipe", "type": "cylinder", "cx": 0, "cy": 0, "r": 5, "zmin": 0, "zmax": length, "material": "water"}
        domain, ends, diameter = {"xmin": -8, "xmax": 8, "ymin": -8, "ymax": 8}, ("pipe.bottom", "pipe.top"), 0.010
    else:
        drawn = {"name": "pipe", "id": "pipe", "type": "box", "xmin": 0, "xmax": 10, "ymin": 0, "ymax": height, "zmin": 0, "zmax": length,
                 "material": "water"}
        domain, ends = {"xmin": -3, "xmax": 13, "ymin": -3, "ymax": height + 3}, ("pipe.z0", "pipe.z1")
        diameter = 2e-3 * 10 * height / (10 + height)
    flow = {"prescribed_velocity": {ends[0]: ["0 m/s", "0 m/s", f"{reynolds * MU / (RHO * diameter)!r} m/s"]}, "traction": {ends[1]: ["0 Pa"] * 3}}
    tree = document("thermal.conjugate3d", {**domain, "zmin": 0, "zmax": length}, [drawn], {}, ends[1], 10 / cells, "mm", background="copper")
    tree["materials"]["water"].update(thermal_conductivity="0.6 W/(m K)", volumetric_heat_capacity="4.17e6 J/(m^3 K)")
    tree["materials"]["copper"] = {"thermal_conductivity": "400 W/(m K)"}
    tree["physics"]["f"] = {"type": "thermal.conjugate3d", "flow": flow, "prescribed_temperature": {ends[0]: "300 K"},
                            "inward_heat_flux": {"domain.y0": "1000 W/m^2"}}
    return tree


@pytest.mark.parametrize("height, name, diameter, cells", [(None, "pipe", 0.010, 3), (50, "rectangular duct", 1 / 60, 2)], ids=["pipe", "1:5"])
def test_l1_the_cooled_block(height, name, diameter, cells):
    kernel()
    for reynolds in (2250, 2350):
        result = solved(cooled(reynolds, height, cells))
        found = result.summary()["duct_flow"]
        assert found["shape"] == name and found["hydraulic_diameter"]["value"] == pytest.approx(diameter, rel=1e-9)
        assert found["reynolds_number"]["value"] == pytest.approx(reynolds, rel=1e-6)
        assert [d.path for d in said(result)] == ["physics.f"] * (reynolds > 2300)
        assert ("W-LAMINAR-LIMIT" in result.summary()["warnings"]) == (reynolds > 2300)


def test_l7_the_cooled_block_that_does_not_converge(monkeypatch):
    kernel()
    texts = []
    for find in (straight_duct3d.find, lambda *a: 1 / 0):
        monkeypatch.setattr(straight_duct3d, "find", find)
        with pytest.raises(DocumentError) as error:
            solved(cooled(50000, cells=2, length=10.0))
        texts.append(str(error.value))
    assert texts[1].endswith("or raise the viscosity")
    assert texts[0].startswith(texts[1] + ". The Reynolds number of this pipe is 5e+04, above 2300")


@pytest.mark.parametrize("make", [lambda: slab(STOKES, 5000), lambda: slab(STEADY, 2350), lambda: slab(TRANSIENT, 2350), lambda: channel(5000),
                                  lambda: cooled(2350, cells=3)], ids=["creeping", "steady", "transient 3D", "transient 2D", "cooled"])
def test_a_finder_that_fails_after_the_solve_does_not_cost_the_result(make, monkeypatch):
    kernel()
    doc = Document.from_dict(make())
    whole = run(doc, verbose=False)
    doc = Document.from_dict(make())                                         # its validation still finds the duct
    planted = lambda *a: 1 / 0                                               # noqa: E731
    monkeypatch.setattr(straight_duct3d, "find", planted)
    monkeypatch.setattr(flow2d, "duct_of", planted)
    monkeypatch.setattr(straight_duct3d, "expected", lambda *a: None)
    result = run(doc, verbose=False)
    for name, values in whole.arrays().items():
        assert np.array_equal(values, result.arrays()[name]), name
    assert (result.duct_flow() if callable(result.duct_flow) else result.duct_flow) is None
    assert not result.summary().get("duct_flow")
    line, = [part for entry in result.log for part in entry.split("\n") if "check for a straight duct failed" in part]
    assert "ZeroDivisionError: division by zero" in line and "not affected" in line
