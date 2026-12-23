# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A body that touches many others is asked about them a group at a time (cad_document_v6.md sections 5 and 8).

A flip-chip package's underfill touches every bump, the substrate and the die. The worker puts the partners of
such a body in groups of bodies pairwise apart and imprints, samples and intersects the body once per group,
where a pair at a time would do so once per partner. These tests hold it to what the pairs give: the exact
contact areas of the geometry (pi r^2 at a bump's ends, 2 pi r h on its side, the underfill's faces less the
holes), the same answer when every group fails in the kernel and the worker falls back to its pairs
(``OPENPHYSICS_CAD_FORCE_GROUP_FAILURE=1``), and the same overlap named first, a bump sunk into the underfill
or the die just above or just below the depth the kernel reads as touching. The package is built of native
features, ten times the size of a real one. Random pad stacks (cad_random_stacks.py) hold the groups to the pairs
to the byte, in the replay and in the mesh geometry: a group's areas are taken only where they are the pairs' to
the last bit (cad_document_v16.md section 11 keeps the earlier records bit for bit). The tests need the CAD worker;
without it they are skipped, not passed.
"""
import json
import math
import os
import subprocess

import pytest
import cad_worker
import cad_enclosure_docs as E
from cad_random_stacks import stack

PITCH, R, H, SUB, DIE = 2.0, 0.5, 0.7, 4.0, 3.0
# The depth (mm) the kernel reads as touching in these documents: a bump 0.99e-5 mm wider or taller than its
# hole touches, 1.01e-5 mm overlaps, by the pairs as by the groups.
TOUCHING, OVERLAPPING = 0.99e-5, 1.01e-5


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def circles(sid, plane, centres, r, pre):
    """A sketch of circles of radius r at ``centres``, fixed by coordinates and diameters."""
    points, rims, fixed = [], [], []
    for k, (x, y) in enumerate(centres):
        points.append({"id": f"{pre}c{k}", "xy": [x + 0.01, y]})
        rims.append({"id": f"{pre}r{k}", "center": f"{pre}c{k}", "r": r * 0.97})
        fixed += [{"id": f"{pre}x{k}", "kind": "coordinate", "point": f"{pre}c{k}", "axis": "x", "value": x},
                  {"id": f"{pre}y{k}", "kind": "coordinate", "point": f"{pre}c{k}", "axis": "y", "value": y},
                  {"id": f"{pre}d{k}", "kind": "diameter", "curve": f"{pre}r{k}", "value": 2 * r}]
    return {"op": "sketch", "id": sid, "plane": plane, "points": points, "lines": [], "arcs": [], "circles": rims,
            "constraints": fixed}


def package(n, wider=None, taller=None):
    """Substrate (body3), underfill with n x n holes (body6), die (body11) and n x n bumps (body14, body17, ...);
    ``wider`` and ``taller`` map a bump's number to how much wider or taller than its hole it is."""
    row = [(i - (n - 1) / 2) * PITCH for i in range(n)]
    at = [(x, y) for y in row for x in row]
    d = n * PITCH / 2 + PITCH / 2
    s = d + 20
    commands = [E.rect("s1", "XY", -s, -s, s, s, "S"), E.ext("e2", "s1", "body3", "new", SUB),
                E.rect("s4", "wp1", -d, -d, d, d, "U"), E.ext("e5", "s4", "body6", "new", H),
                circles("s7", "wp1", at, R, "h"), E.ext("e8", "s7", "body6", "cut", H),
                E.rect("s9", "wp2", -d, -d, d, d, "D"), E.ext("e10", "s9", "body11", "new", DIE)]
    k = 12
    for i, xy in enumerate(at):
        r, h = R + (wider or {}).get(i, 0.0), H + (taller or {}).get(i, 0.0)
        commands += [circles(f"s{k}", "wp1", [xy], r, f"b{i}_"), E.ext(f"e{k + 1}", f"s{k}", f"body{k + 2}", "new", h)]
        k += 3
    doc = E.doc(commands, [E.wp(1, SUB), E.wp(2, SUB + H)])
    doc["next_id"] = k
    return doc, 2 * d


def bump(i):
    return f"body{14 + 3 * i}"


def run(worker, doc, args=(), pairs=False):
    env = {**os.environ, "OPENPHYSICS_CAD_FORCE_GROUP_FAILURE": "1" if pairs else "0"}
    job = subprocess.run([worker, *args], input=json.dumps(doc).encode(), capture_output=True, check=True, env=env)
    return job.stdout


def test_package_contacts_have_their_exact_areas(worker):
    n = 6
    doc, side = package(n)
    reply = json.loads(run(worker, doc))
    assert reply["ok"], reply
    areas = {tuple(c["bodies"]): c["area_mm2"] for c in reply["contacts"]}
    end, wall, plate = math.pi * R * R, 2 * math.pi * R * H, side * side - n * n * math.pi * R * R
    expected = {("body3", "body6"): plate, ("body6", "body11"): plate}
    for i in range(n * n):
        expected[("body3", bump(i))] = end
        expected[("body6", bump(i))] = wall
        expected[("body11", bump(i))] = end
    assert areas.keys() == expected.keys()
    for pair, area in expected.items():
        assert areas[pair] == pytest.approx(area, rel=1e-9), pair


def test_a_failed_group_falls_back_to_its_pairs(worker):
    doc, _ = package(6)
    grouped, paired = json.loads(run(worker, doc)), json.loads(run(worker, doc, pairs=True))
    assert grouped["ok"] and paired["ok"], (grouped, paired)
    pairs = lambda reply: {tuple(c["bodies"]): c["area_mm2"] for c in reply["contacts"]}
    assert pairs(grouped).keys() == pairs(paired).keys()
    for pair, area in pairs(paired).items():
        assert pairs(grouped)[pair] == pytest.approx(area, rel=1e-12), pair


def overlap(worker, doc, pairs):
    reply = json.loads(run(worker, doc, ["--plc", "--h-mm=2"], pairs=pairs))
    if reply.get("ok"):
        return None
    assert reply["code"] == "CAD_MESH_UNSUPPORTED" and reply["params"]["reason"] == "overlap", reply
    return reply["params"]["bodies"]


@pytest.mark.parametrize("kind", ["wider", "taller"])
@pytest.mark.parametrize("depth", [TOUCHING, OVERLAPPING])
def test_a_sunk_bump_is_named_as_its_pair_names_it(worker, kind, depth):
    doc, _ = package(6, **{kind: {7: depth}})
    named = [overlap(worker, doc, pairs) for pairs in (False, True)]
    other = "body6" if kind == "wider" else "body11"
    assert named == [None, None] if depth == TOUCHING else named == [[other, bump(7)]] * 2


def test_of_two_sunk_bumps_the_first_pair_is_named(worker):
    # bump 7 sinks into the die, bump 20 into the underfill: the underfill comes before the die, so its pair
    # with bump 20 is the first in the pairs' order.
    doc, _ = package(6, wider={20: 1e-3}, taller={7: 1e-3})
    assert [overlap(worker, doc, pairs) for pairs in (False, True)] == [["body6", bump(20)]] * 2


#: seeds of `cad_random_stacks.stack` whose contact areas, taken from a group's imprint with its partners joined,
#: differed from the pairs' in the last bit (plain and mesh geometry alike); then three that never differed
DIFFERED, EQUAL = [5, 12, 16, 34, 46, 50], [0, 1, 2]


@pytest.mark.parametrize("seed", DIFFERED + EQUAL)
def test_a_random_stack_replies_as_its_pairs_to_the_byte(worker, seed):
    doc, h = stack(seed)
    for args in ((), ("--plc", f"--h-mm={h}")):
        assert run(worker, doc, args) == run(worker, doc, args, pairs=True), (seed, args)
