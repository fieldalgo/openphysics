# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A current through a conductor between flux walls needs a way back, in the three 3D eddy-current engines.

Registered before the code. With flux walls on the ends of a post only, a prescribed current has no solution: the voltage
came out as 1e8 V and more, or the impedance as 1e8 Ohm, without a word. What has a solution stays solved.
"""
import warnings

import magnetostatics3d_cases as g3
import numpy as np
import pytest
from galerkin import _return_path
from galerkin.circuit_eddy_current import Circuit, CurrentSource, FieldBranch, Resistor, VoltageSource
from galerkin.circuit_eddy_current3d import solve_circuit_eddy_current_3d
from galerkin.eddy_current3d import Conductor, StrandedCoil, solve_eddy_current_3d
from galerkin.magnetostatics3d import conduction_current_density
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d

ENDS, SIGMA, SIDE = ["z0", "z1"], 1e6, 0.2
RESISTANCE = 1/(SIGMA*SIDE**2)
WORDS = r"region 'p'.*nothing leads it back.*\(flux_walls\)"


@pytest.fixture(scope="module")
def posts():
    """(mesh, {name: Conductor}): two posts "p" and "q" of 0.2 m square and 1 m long from z0 to z1."""
    base = g3.toroid_mesh(7)
    x, y, _ = base.nodes[base.tets].mean(axis=1).T
    regions = np.where((abs(x + .2) < .1) & (abs(y) < .1), 1, np.where((abs(x - .2) < .1) & (abs(y) < .1), 2, 0))
    mesh = Mesh3D(base.nodes, base.tets, regions=regions, region_names=["air", "p", "q"], tagged_faces=base.tagged_faces)
    return mesh, {n: Conductor(n, (g3.region_faces(mesh, n, "z0"), g3.region_faces(mesh, n, "z1"))) for n in "pq"}


def metal(mesh, *names):
    return np.where(np.isin(mesh.regions, [mesh.region_names.index(n) for n in names]), SIGMA, 0.0)


def step(posts, names, walls=ENDS, present="pq", **drives):
    mesh, conductors = posts
    return solve_transient_eddy_current_3d(
        mesh, time=np.linspace(0, 0.4, 5), electrical_conductivity=metal(mesh, *present), flux_walls=walls,
        conductors=[conductors[n] for n in names], **drives)


def circuit(posts, elements, names, walls=ENDS):
    mesh, conductors = posts
    return solve_circuit_eddy_current_3d(
        mesh, time=np.linspace(0, 0.4, 5), circuit=Circuit(elements), electrical_conductivity=metal(mesh, *names), flux_walls=walls,
        conductors={n: conductors[n] for n in names})


def test_a_current_without_a_way_back_is_refused(posts):
    mesh, conductors = posts
    with pytest.raises(ValueError, match=r"^at t = 0\.1 s conductor 0 .*" + WORDS):
        step(posts, "p", present="p", conductor_current={0: 1.0})
    with pytest.raises(ValueError, match=r"^at t = 0\.3 s .*region 'p'.*and.*region 'q'.* carry "):
        step(posts, "pq", conductor_current={0: 1.0, 1: lambda t: -1.0 if t < 0.25 else -0.9})
    with pytest.raises(ValueError, match="^no impedance exists: .*" + WORDS + ".*without an entry"):
        solve_eddy_current_3d(mesh, angular_frequency=100.0, electrical_conductivity=metal(mesh, "p"), flux_walls=ENDS,
                              conductors=[conductors["p"]])
    with pytest.raises(ValueError, match="current source 'i' asks for .*'p' carries a current.*nothing leads it back"):
        circuit(posts, [CurrentSource("i", "0", "a", current=1.0), FieldBranch("p", "a", "0")], "p")
    with pytest.raises(ValueError, match="without a solution"):                # both the same way
        circuit(posts, [CurrentSource("i", "0", "a", current=1.0), FieldBranch("p", "a", "0"), CurrentSource("j", "0", "b", current=1.0),
                        FieldBranch("q", "b", "0")], "pq")


def test_what_has_a_solution_is_solved(posts):
    """The DC voltage at the last time, by hand: R I for each post."""
    mesh, conductors = posts
    settled = pytest.approx(RESISTANCE, rel=1e-2)
    pair = step(posts, "pq", conductor_current={0: 1.0, 1: -1.0}).conductor_voltage[1:]
    assert pair[-1, 0] == settled and pair[:, 1] == pytest.approx(-pair[:, 0], rel=1e-9)       # their common part is held at 0
    back = step(posts, "pq", conductor_current={0: 1.0}, conductor_voltage={1: 0.0})
    assert back.conductor_voltage[1:, 0] == pytest.approx(2*pair[:, 0], rel=1e-9)
    assert back.conductor_voltage[-1, 0]/2 == settled and back.conductor_current[-1, 1] == pytest.approx(-1.0, rel=1e-9)
    assert step(posts, "p", conductor_current={0: 1.0}).conductor_voltage[-1, 0]/2 == settled          # "q" has no name
    for walls in (g3.BOX_WALLS, ENDS + ["x0"]):
        assert step(posts, "p", walls, "p", conductor_current={0: 1.0}).conductor_voltage[-1, 0] == settled
    idle = step(posts, "p", present="p", conductor_voltage={0: 1.0}).conductor_current
    assert np.max(np.abs(idle)) < 1e-9/RESISTANCE
    z = solve_eddy_current_3d(mesh, angular_frequency=1e-3, electrical_conductivity=metal(mesh, "p", "q"), flux_walls=ENDS,
                              conductors=[conductors["p"]]).impedance[0, 0]
    assert z.real/2 == settled


def test_circuits_that_have_a_solution_are_solved(posts):
    loop = circuit(posts, [CurrentSource("i", "0", "a", current=1.0), FieldBranch("p", "a", "b"), FieldBranch("q", "0", "b")], "pq")
    assert -loop.electric_potential["i"][-1]/2 == pytest.approx(RESISTANCE, rel=1e-2)
    source = [VoltageSource("v", "s", "0", electric_potential=1.0), Resistor("r", "s", "a", resistance=1.0), FieldBranch("p", "a", "0")]
    assert np.max(np.abs(circuit(posts, source, "p").current["p"])) < 1e-6
    beside = [CurrentSource("i", "0", "c", current=1.0), Resistor("load", "c", "0", resistance=1.0)]
    assert circuit(posts, source + beside, "p").electric_potential["load"][-1] == pytest.approx(1.0)
    shunted = [CurrentSource("i", "0", "a", current=1.0), Resistor("r", "a", "0", resistance=1.0), FieldBranch("p", "a", "0")]
    assert circuit(posts, shunted, "p").current["r"][-1] == pytest.approx(1.0, rel=1e-6)


def test_circuits_that_leave_a_common_voltage_open_hold_it_at_zero(posts):
    """Two sources drive opposite currents through two posts: only the difference of the voltages has a value, and as in the engine
    without a circuit the sum is 0. It was rounding, or the circuit was refused as singular."""
    want = step(posts, "pq", conductor_current={0: 1.0, 1: -1.0}).conductor_voltage[1:]
    p, q = [CurrentSource("i", "0", "a", current=1.0), FieldBranch("p", "a", "0")], CurrentSource("j", "0", "b", current=-1.0)
    for elements in (p + [q, FieldBranch("q", "b", "0")], p + [CurrentSource("j", "0", "b", current=1.0), FieldBranch("q", "0", "b")],
                     [CurrentSource("i", "0", "a", current=1.0), FieldBranch("p", "a", "b"), FieldBranch("q", "0", "b")],
                     [CurrentSource("i", "0", "s", current=1.0), Resistor("r", "s", "a", resistance=1e3*RESISTANCE), p[1], q,
                      FieldBranch("q", "b", "0")]):
        got = circuit(posts, elements, "pq").electric_potential
        assert got["p"][1:] == pytest.approx(want[:, 0], rel=1e-7) and got["q"][1:] == pytest.approx(want[:, 1], rel=1e-7)
    beside = circuit(posts, p + [q, FieldBranch("q", "b", "0"), Resistor("r", "b", "0", resistance=1e6*RESISTANCE)], "pq")
    assert np.max(np.abs(beside.electric_potential["q"])) < 1e-3*RESISTANCE                    # a resistor fixes it


def test_the_common_voltage_does_not_hide_the_field_of_the_better_post(posts):
    """Posts whose conductivities are any factor apart: the settled flux density is that of the currents, 1 A and -1 A."""
    mesh, conductors = posts
    elements = [CurrentSource("i", "0", "a", current=1.0), FieldBranch("p", "a", "0"), CurrentSource("j", "0", "b", current=-1.0),
                FieldBranch("q", "b", "0")]
    fields = []
    for ratio in (1e8, 1e12, 1e16):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            r = solve_circuit_eddy_current_3d(
                mesh, time=np.linspace(0, 400, 5), circuit=Circuit(elements), flux_walls=ENDS, conductors=conductors,
                electrical_conductivity=np.where(mesh.regions == 1, SIGMA, np.where(mesh.regions == 2, SIGMA/ratio, 0.0)))
        p, q = r.electric_potential["p"][-1], r.electric_potential["q"][-1]
        assert p - q == pytest.approx(RESISTANCE*(1 + ratio), rel=1e-9) and abs(p + q) <= 1e-12*abs(p)
        assert r.joule_power[-1] == pytest.approx(RESISTANCE*(1 + ratio), rel=1e-9)
        fields.append(r.magnetic_flux_density[-1])
    for field in fields[1:]:
        assert np.max(np.abs(field - fields[0])) <= 1e-8*np.max(np.abs(field))


def test_two_pairs_between_walls_of_their_own(monkeypatch):
    """Four posts, two pairs of walls: each pair has a common voltage of its own, held at a node of its own."""
    base = box_mesh(1.4, 1.4, 1.0, 7, 7, 5)
    x, y, _ = (base.nodes[base.tets].mean(axis=1)/0.2).T.astype(int)
    at = {"p": (1, 1), "q": (1, 5), "r": (5, 1), "s": (5, 5)}
    regions = sum(k*((x == u) & (y == v)) for k, (u, v) in enumerate(at.values(), 1))
    faces = dict(base.tagged_faces)
    for end in ENDS:                                                            # a strip between the pairs is no flux wall
        middle = base.nodes[faces[end]].mean(axis=1)[:, 0]
        faces[end + "l"], faces[end + "r"] = faces[end][middle < .6], faces[end][middle > .8]
    mesh = Mesh3D(base.nodes, base.tets, regions=regions, region_names=["air", *at], tagged_faces=faces)
    conductors = {n: Conductor(n, (g3.region_faces(mesh, n, "z0"), g3.region_faces(mesh, n, "z1"))) for n in at}
    currents, better = {"p": 1.0, "q": -1.0, "r": 2.0, "s": -2.0}, {"p": 1.0, "q": 30.0, "r": 5.0, "s": 2.0}
    sigma = sum(np.where(regions == k, 1e6*better[n], 0.0) for k, n in enumerate(at, 1))
    svd = np.linalg.svd

    def turned(matrix, **options):
        """Directions of equal size are any two of their plane: here so that the best post leads in both."""
        u, size, v = svd(matrix, **options)
        if len(size) > 1 and size[0] - size[1] < 1e-9*size[0]:
            c, s = np.cos(.6), np.sin(.6)
            v = np.concatenate([np.array([[c, s], [-s, c]]) @ v[:2], v[2:]])
        return u, size, v
    for fault in (False, True):
        if fault:
            monkeypatch.setattr(np.linalg, "svd", turned)
        for order in ("pqrs", "srqp", "rpsq"):
            elements = [e for n in order for e in (CurrentSource("i" + n, "0", n, current=currents[n]), FieldBranch(n, n, "0"))]
            r = solve_circuit_eddy_current_3d(
                mesh, time=np.linspace(0, 4e3, 5), circuit=Circuit(elements), electrical_conductivity=sigma,
                flux_walls=["z0l", "z0r", "z1l", "z1r"], conductors=conductors)
            v = {n: r.electric_potential[n][-1] for n in at}
            for a, b in ("pq", "rs"):
                assert v[a] == pytest.approx(-v[b], rel=1e-9)
                assert v[a] - v[b] == pytest.approx(RESISTANCE*currents[a]*(1/better[a] + 1/better[b]), rel=1e-6)


def test_a_coil_between_the_walls_counts(posts):
    """A stranded winding straight from wall to wall is the return of the post, unless both currents are prescribed."""
    mesh, _ = posts
    density, _ = conduction_current_density(mesh, "q", current=1.0, terminals=posts[1]["q"].terminals)
    coil = dict(present="p", stranded_coils=[StrandedCoil(density)])
    with pytest.raises(ValueError, match="returns through a stranded coil .* Drive one of them by its voltage"):
        step(posts, "p", conductor_current={0: 1.0}, coil_current={0: -1.0}, **coil)
    held = step(posts, "p", conductor_voltage={0: RESISTANCE}, coil_current={0: -1.0}, **coil)
    assert held.conductor_current[1:, 0] == pytest.approx(1.0, rel=1e-6)
    driven = step(posts, "p", conductor_current={0: 1.0}, coil_voltage={0: 0.0}, **dict(coil, stranded_coils=[
        StrandedCoil(density, resistance=RESISTANCE)]))
    assert driven.coil_current[1:, 0] == pytest.approx(-1.0, rel=1e-6)


def test_injected_faults(posts, monkeypatch):
    """Without the metal that joins the walls a sound model would be refused, and with a sign turned a wrong one accepted."""
    mesh, conductors = posts
    named = {"p": (mesh.regions == 1, conductors["p"].terminals)}
    walls = np.concatenate([mesh.tagged_faces[t] for t in ENDS])
    assert _return_path.Walls(mesh, metal(mesh, "p", "q"), walls, named).one_way == []
    assert _return_path.Walls(mesh, metal(mesh, "p"), walls, named).one_way == ["p"]
    made = _return_path.Walls.__init__

    def turned(self, *args, **more):
        made(self, *args, **more)
        self.leaving[:, 1:] *= -1.0
    monkeypatch.setattr(_return_path.Walls, "__init__", turned)
    with pytest.raises(ValueError, match="nothing leads it back"):
        step(posts, "pq", conductor_current={0: 1.0, 1: -1.0})
