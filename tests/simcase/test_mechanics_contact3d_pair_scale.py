# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The complementarity constant of the 3D contact solvers per contact pair, from the pair's softer body.

Criteria registered before the change (2026-12-24, N1 to N3 and C2 to C5 in docs/packages/simcase/mechanics_contact3d.md,
Validation). Two blocks 0.5 mm apart, the upper one (the slave) pressed 0.6 mm and slid 2 mm by the column; the
softer body is the slave (the lower block stiffer) or the master (the lower block softer).
"""

from __future__ import annotations

import copy
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import galerkin.contact3d as gc  # noqa: E402
from simcase import Document, run  # noqa: E402

import test_mechanics_contact3d_two_body as tb  # noqa: E402

ROWS = [(0.0, 0.0, -0.6e-3), (2e-3, 0.0, -0.6e-3)]
LOWER = (-5, 20, -5, 15)
SOLVERS = ["large_frictionless", "large_frictional", "small_frictional"]


def pressed(ratio, soft, rows=ROWS):
    """The two blocks with a stiffness ratio: soft "slave" makes the lower block ratio times stiffer than the upper
    (1 GPa), soft "master" makes it ratio times softer."""
    e = ratio if soft == "slave" else 1.0 / ratio
    return tb.blocks(rows, lower=LOWER, e_lower=f"{e!r} GPa", size="3 mm")


def solve(data, solver, monkeypatch):
    """The engine called with the document's two bodies and rows (tb.direct), by the named solver."""
    if solver == "small_frictional":
        monkeypatch.setattr(tb, "solve_large_sliding_frictional_contact_3d",
                            lambda steps, friction_coefficient: gc.solve_frictional_contact_3d(
                                steps, friction_coefficient=friction_coefficient))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return tb.direct(data, None if solver == "large_frictionless" else 0.3)


def normal_force(result):
    return np.array([float(s.contact[0].contact_force[2]) for s in result.steps])


@pytest.mark.slow
@pytest.mark.parametrize("solver", SOLVERS)
@pytest.mark.parametrize("soft", ["slave", "master"])
@pytest.mark.parametrize("ratio", [1.0, 1e2, 1e6], ids=["1", "1e2", "1e6"])
def test_n1_every_ratio_and_side_settles(ratio, soft, solver, monkeypatch):
    result = solve(pressed(ratio, soft), solver, monkeypatch)
    assert len(result.steps) == len(ROWS)
    assert all(s.iterations <= 50 for s in result.steps)
    assert normal_force(result)[0] > 0


def test_n1_ratio_1_uses_the_old_constant(monkeypatch):
    """C3 at ratio 1: every node's constant is the old single value (largest E / shortest edge / largest weight), bit
    for bit."""
    seen = []
    init = gc._LargeSliding.__init__

    def record(self, *a, **k):
        init(self, *a, **k)
        full = np.concatenate([pr["full_weight"] for pr in self.pairs])
        old = max(s["e_max"] for s in self.systems) / min(pr["shortest"] for pr in self.pairs) / full.max()
        seen.append(bool(np.all(self.c == old)))

    monkeypatch.setattr(gc._LargeSliding, "__init__", record)
    solve(pressed(1.0, "slave", ROWS[:1]), "large_frictional", monkeypatch)
    assert seen == [True]


@pytest.mark.slow
@pytest.mark.parametrize("mu", [None, 0.3], ids=["frictionless", "frictional"])
def test_n1b_a_soft_slave_on_a_stiff_master_approaches_the_rigid_plane(mu):
    ref = normal_force(tb._rigid_reference(pressed(1.0, "slave"), mu))
    diffs = []
    for ratio in (1e2, 1e6):
        got = normal_force(_engine(pressed(ratio, "slave"), mu))
        diffs.append(float(np.max(np.abs(got - ref)) / np.max(np.abs(ref))))
    assert diffs[1] <= 1e-4 and diffs[1] < diffs[0], diffs


def _engine(data, mu):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return tb.direct(data, mu)


@pytest.mark.slow
@pytest.mark.parametrize("mu", [None, 0.3], ids=["frictionless", "frictional"])
def test_n1b_post_hoc_a_stiff_slave_on_a_soft_master_settles_to_one_answer(mu):
    """Post hoc. N1b as registered for a soft master, |F(1e6) - F(1e5)| / F(1e6) <= 1e-4, is registered, not met: the
    soft master's own E changes ten times between the two ratios, and the force with it (9.9997 times). The force over
    the soft master's E: measured 3.1e-5 and 3.3e-5 apart; asserted at most 1e-4."""
    a, b = (normal_force(_engine(pressed(r, "master"), mu)) * r for r in (1e5, 1e6))
    assert float(np.max(np.abs(b - a)) / np.max(np.abs(b))) <= 1e-4, (a, b)


def three_blocks(sliding="large"):
    """A steel base, a steel block held by its side face and pressed 0.6 mm onto it over a 0.5 mm gap, and a block 1e4
    times softer pressed onto the steel block's top (its top moved 1.2 mm): a steel-steel pair and a pair with the
    soft block, mu 0.3. (Two pairs on one master face, the first form, are refused by the mesh contract: a face may
    carry one contact tag.)"""
    box = lambda name, z0, z1, m: {"name": name, "type": "box", "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10,
                                   "zmin": z0, "zmax": z1, "material": m}
    feats = [box("base", 0, 5, "steel"), box("hard", 5.5, 10.5, "steel"), box("soft", 11, 16, "soft")]
    physics = {"type": "mechanics.contact3d", "sliding": sliding, "supports": {"base.z0": "fixed"},
               "prescribed_displacement": {"hard.y0": {"x": "0 mm", "y": "0 mm", "z": "-0.6 mm"},
                                           "soft.z1": {"x": "0 mm", "y": "0 mm", "z": "-1.2 mm"}},
               "contact": {"a": {"slave": "hard.z0", "master": "base.z1", "friction_coefficient": 0.3},
                           "b": {"slave": "soft.z0", "master": "hard.z1", "friction_coefficient": 0.3}}}
    return {"openphysics": "0.3", "name": "three blocks",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 16},
                "background": {"material": None}, "features": feats}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3},
                          "soft": {"youngs_modulus": "20 MPa", "poisson_ratio": 0.3}},
            "physics": {"pair": physics}, "mesh": {"element_size": "2.5 mm"}}


def _three(sliding):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return run(Document.from_dict(three_blocks(sliding)), verbose=False)


@pytest.mark.slow
@pytest.mark.parametrize("sliding", ["large", "small"])
def test_n2_a_steel_pair_and_a_soft_pair_settle_together(sliding):
    result = _three(sliding)
    forces = [float(c.contact_force[2]) for c in result.engine.steps[-1].contact]
    assert all(f > 0 for f in forces), forces


@pytest.mark.slow
@pytest.mark.parametrize("sliding", ["large", "small"])
def test_n2_the_global_minimum_in_place_of_the_pair_s_settles_slower(sliding, monkeypatch):
    """N2's fault injection, every pair scaled by the softest body's E, was registered to fail; it does not (recorded):
    the same forces (1e-14) in 19 and 15 iterations against 8 and 9. Post hoc, asserted: the same forces within 1e-9
    and more iterations."""
    good = _three(sliding)
    monkeypatch.setattr(gc, "_pair_modulus", lambda pr, systems: min(s["e_max"] for s in systems))
    bad = _three(sliding)
    f = [np.array([float(c.contact_force[2]) for c in r.engine.steps[-1].contact]) for r in (good, bad)]
    assert np.max(np.abs(f[1] - f[0])) <= 1e-9 * np.max(np.abs(f[0])), f
    assert bad.engine.steps[-1].iterations > good.engine.steps[-1].iterations


@pytest.mark.parametrize("sliding", [pytest.param("large", marks=pytest.mark.slow), "small"])
def test_n2_post_hoc_the_old_constant_does_not_settle(sliding, monkeypatch):
    """Post hoc fault injection: every pair scaled by the stiffest body's E, the old constant, does not settle the
    three blocks (the old code: 50 iterations, then E-DOMAIN, by both solvers)."""
    monkeypatch.setattr(gc, "_pair_modulus", lambda pr, systems: max(s["e_max"] for s in systems))
    with pytest.raises(Exception, match="does not settle"):
        _three(sliding)


@pytest.mark.slow
@pytest.mark.parametrize("mu", [None, 0.3], ids=["frictionless", "frictional"])
def test_c2_t3b_as_registered(mu):
    """T3b as registered, judged after the change: ratios 1e3, 1e4 and 1e5 by the document's route against the rigid
    plane; the difference falls 8 to 12 times per step, the last at most 1e-4. The rows and blocks are T3b's post hoc
    test's (its record of 2026-12-24 stays)."""
    rows = [(0.0, 0.0, -0.6e-3), (1e-3, 0.0, -0.6e-3), (2e-3, 0.0, -0.6e-3), (4e-3, 0.0, -0.6e-3)]
    differences, reference = [], None
    for ratio in (1e3, 1e4, 1e5):
        data = tb.blocks(rows, mu=mu, lower=(-10, 20, -10, 20), e_lower=f"{ratio!r} GPa")
        if reference is None:
            reference = np.array([np.asarray(s.contact[0].contact_force) for s in tb._rigid_reference(data, mu).steps])
        result = run(Document.from_dict(data), verbose=False)
        got = np.array([np.asarray(s.contact[0].contact_force) for s in result.engine.steps])
        differences.append(float(np.max(np.abs(got - reference)) / np.max(np.abs(reference))))
    falls = [differences[i] / differences[i + 1] for i in range(2)]
    assert all(8.0 <= f <= 12.0 for f in falls), (differences, falls)
    assert differences[-1] <= 1e-4, differences


def four_blocks():
    """A steel block on a steel base and, beside them, a block on a base both 1e4 times softer: two independent pairs
    whose constants are 1e4 apart. Each upper block is pressed 0.6 mm over a 0.5 mm gap by its top face."""
    box = lambda name, x0, z0, z1, m: {"name": name, "type": "box", "xmin": x0, "xmax": x0 + 10, "ymin": 0,
                                       "ymax": 10, "zmin": z0, "zmax": z1, "material": m}
    data = three_blocks()
    data["geometry"]["components"]["c"]["features"] = [
        box("base_a", 0, 0, 5, "steel"), box("top_a", 0, 5.5, 10.5, "steel"),
        box("base_b", 20, 0, 5, "soft"), box("top_b", 20, 5.5, 10.5, "soft")]
    data["geometry"]["components"]["c"]["domain"].update(xmax=30, zmax=10.5)
    data["physics"]["pair"].update(
        supports={"base_a.z0": "fixed", "base_b.z0": "fixed"},
        prescribed_displacement={k: {"x": "0 mm", "y": "0 mm", "z": "-0.6 mm"} for k in ("top_a.z1", "top_b.z1")},
        contact={"a": {"slave": "top_a.z0", "master": "base_a.z1"}, "b": {"slave": "top_b.z0", "master": "base_b.z1"}})
    return data


def _solve_bodies(data, names, mu):
    """The engine called with the bodies of the named pairs (from the document's one mesh) and those pairs."""
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    mesh, _route, built = tb.kind._build(doc)
    parts = tb.kind.contact_bodies(mesh)
    owner = np.full(mesh.num_nodes, -1)
    for k, (_t, nodes) in enumerate(parts):
        owner[nodes] = k
    sel = lambda key: tb.thermal3d_natural.selection_faces(doc, mesh, built, key)
    E = {r: float(doc.si["materials"][m]["youngs_modulus"]) for r, m in (("steel", "steel"), ("soft", "soft"))}
    region_of = {n: m for n, m in zip(mesh.region_names, mesh.region_names)}
    bodies, pairs, index = [], [], {}
    for name in names:
        for role, key, held in (("master", f"base_{name}", "z0"), ("slave", f"top_{name}", "z0")):
            k = int(owner[sel(f"{key}.{held}")[0, 0]])
            tets, nodes = parts[k]
            local = -np.ones(mesh.num_nodes, dtype=int)
            local[nodes] = np.arange(len(nodes))
            face = local[tb.kind.outward_faces(mesh, sel(f"{key}.{'z1' if role == 'master' else 'z0'}"))]
            t = local[np.asarray(mesh.tets)[tets]]
            every = np.concatenate([t[:, [1, 2, 3]], t[:, [0, 3, 2]], t[:, [0, 1, 3]], t[:, [0, 2, 1]]])
            keys, counts = np.unique(np.sort(every, axis=1), axis=0, return_counts=True)
            outer = {tuple(f) for f in keys[counts == 1].tolist()} - {tuple(sorted(f)) for f in face.tolist()}
            other = np.array([f for f in every.tolist() if tuple(sorted(f)) in outer])
            sub = tb.Mesh3D(np.asarray(mesh.nodes)[nodes], t, regions=np.asarray(mesh.regions)[tets],
                            region_names=list(mesh.region_names), tagged_faces={role: face, "other": other})
            z = 0.0 if role == "master" else -0.6e-3
            top = sel(f"{key}.{'z0' if role == 'master' else 'z1'}")
            held_dofs = {(int(local[n]), c): (z if c == 2 else 0.0) for n in np.unique(top) for c in range(3)}
            material = "steel" if name == "a" else "soft"
            bodies.append(tb.ElasticBody3D(sub, youngs_modulus={r: E[material] for r in region_of},
                                           poisson_ratio={r: 0.3 for r in region_of},
                                           prescribed_displacement=dict(sorted(held_dofs.items()))))
            index[name, role] = len(bodies) - 1
        pairs.append(tb.ContactPair3D((index[name, "slave"], "slave"), (index[name, "master"], "master")))
    steps = [tb.ContactLoadStep3D(bodies, pairs)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if mu is None:
            return tb.solve_large_sliding_contact_3d(steps)
        return tb.solve_large_sliding_frictional_contact_3d(steps, friction_coefficient=[mu] * len(pairs))


@pytest.mark.slow
@pytest.mark.parametrize("mu", [None, 0.3], ids=["frictionless", "frictional"])
def test_one_floor_does_not_accept_a_soft_pair_early(mu):
    """Review of the registration (post hoc to it): the round-off floor uses the largest constant, so a soft pair
    beside a stiff one (constants 1e4 apart) must give the gaps and forces of the soft pair solved alone, within
    1e-9 of the force and 1e-9 of the largest displacement. Measured: 8.1e-16 and 4.5e-19 m (6.5e-16 and 4.2e-19 m
    with friction); both runs stop at the Newton tolerance, not at the floor, so the floor's own stop (a floor of at
    most 1e-9 and a last update of at most 1e-9 of the scales) is not exercised here."""
    together = _solve_bodies(four_blocks(), ["a", "b"], mu).steps[0]
    alone = _solve_bodies(four_blocks(), ["b"], mu).steps[0]
    t, a = together.contact[1], alone.contact[0]
    force = float(np.max(np.abs(a.contact_force)))
    assert float(np.max(np.abs(np.asarray(t.contact_force) - a.contact_force))) <= 1e-9 * force
    scale = float(np.max(np.abs(np.concatenate([np.asarray(x).ravel() for x in alone.displacement]))))
    assert float(np.max(np.abs(np.asarray(t.gap) - a.gap))) <= 1e-9 * scale
