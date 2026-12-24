# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The worker's contact pairs (cad_document_v16.md section 18.2.1): with `--contact-pairs` beside `--plc`, each
contact gives the area of each of its pairs of faces, and the PLC the pair each contact facet lies on.

The models are ours, with areas known from their dimensions: a bridge whose two feet stand on one face of a plate (one
face in two pairs), a box in an air box (six pairs), and the flip-chip package of test_cad_contact_groups.py with its
curved contact areas. Without the option the reply is byte for byte what it was with the option's two keys taken out.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import json
import subprocess

import numpy as np
import pytest
import cad_enclosure_docs as E
import cad_worker
from test_cad_contact_groups import package

from simcase.studio import cad_replay

#: a tolerance at which a bump of radius 0.5 mm is a polygon of more than 20 sides
H = ["--plc", "--h-mm=2.0", "--curve-tolerance-mm=0.005"]


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def current(doc):
    upgraded = cad_replay.upgrade(doc)
    assert upgraded["ok"], upgraded
    return upgraded["document"]


def bridge():
    """A plate 20 x 10 x 2 mm and on it a block 20 x 10 x 6 mm with a slot from x = 6 to x = 13 cut through below it:
    feet of 60 and 70 mm2."""
    return current(E.doc([E.rect("s1", "XY", 0, 0, 20, 10, "A"), E.ext("e2", "s1", "body3", "new", 2),
                          E.rect("s4", "wp10", 0, 0, 20, 10, "B"), E.ext("e5", "s4", "body6", "new", 6),
                          E.rect("s7", "wp10", 6, -1, 13, 11, "C"), E.ext("e8", "s7", "body6", "cut", 3)], [E.wp(10, 2)]))


def boxed():
    """A box 6 x 5 x 4 mm in an air box 1 mm larger on each side."""
    doc = current(E.doc([E.rect("s1", "XY", 0, 0, 6, 5, "A"), E.ext("e2", "s1", "body3", "new", 4)]))
    doc["commands"].append({"op": "enclosure", "id": "enclosure50", "body": "body51", "shape": "box", "around": "all", "margin": 1})
    doc["next_id"] = 60
    return doc


def ask(worker, doc, *options):
    return subprocess.run([worker, *options], input=json.dumps(doc).encode(), capture_output=True, timeout=900, check=True).stdout


def facet_area(plc, facet):
    points = np.array(plc["vertices_mm"])
    total = np.zeros(3)
    for loop in facet:
        ring = points[loop] - points[loop[0]]
        total += np.cross(ring, np.roll(ring, -1, axis=0)).sum(0) / 2
    return float(np.linalg.norm(total))


def pair_areas(reply):
    """The PLC's area on each pair of each contact, from its facets, by the contact's tag."""
    plc, by_tag = reply["plc"], {c["tag"]: [0.0] * len(c["faces"]) for c in reply["contacts"]}
    for facet, tag, pair in zip(plc["facets"], plc["tags"], plc["facet_pairs"], strict=True):
        assert (pair is None) == (tag not in by_tag), (tag, pair)
        if pair is not None:
            by_tag[tag][pair] += facet_area(plc, facet)
    return by_tag


@pytest.mark.parametrize("make", [bridge, boxed, lambda: package(2)[0]], ids=["bridge", "air box", "package"])
def test_the_option_adds_its_two_keys_alone(worker, make):
    doc = make()
    plain = ask(worker, doc, *H)
    reply = json.loads(ask(worker, doc, *H, "--contact-pairs"))
    areas = pair_areas(reply)
    assert len(reply["contacts"]) == len(areas) > 0
    for contact in reply["contacts"]:
        exact = contact.pop("pair_areas_mm2")
        assert len(exact) == len(contact["faces"]) > 0
        assert sum(exact) == pytest.approx(contact["area_mm2"], rel=1e-12)
        # every pair has its facets, of its area less what chords of its curved edges leave out
        assert areas[contact["tag"]] == pytest.approx(exact, rel=0.05)
    reply["plc"].pop("facet_pairs")
    assert reply == json.loads(plain)
    assert "pair_areas_mm2" not in plain.decode() and "facet_pairs" not in plain.decode()


def test_one_face_in_two_pairs_gives_each_its_own_area(worker):
    reply = json.loads(ask(worker, bridge(), *H, "--contact-pairs"))
    [contact] = reply["contacts"]
    assert len(contact["faces"]) == 2 and len({a for a, _ in contact["faces"]}) == 1
    assert sorted(contact["pair_areas_mm2"]) == pytest.approx([60, 70], rel=1e-12)
    assert pair_areas(reply)[contact["tag"]] == pytest.approx(contact["pair_areas_mm2"], rel=1e-12)
    # and each pair's facets lie under its own foot
    points, side = np.array(reply["plc"]["vertices_mm"]), {}
    for facet, pair in zip(reply["plc"]["facets"], reply["plc"]["facet_pairs"], strict=True):
        if pair is not None:
            side.setdefault(pair, []).extend(points[facet[0]][:, 0])
    small = contact["pair_areas_mm2"].index(min(contact["pair_areas_mm2"]))
    assert max(side[small]) <= 6 + 1e-9 and min(side[1 - small]) >= 13 - 1e-9


def test_a_box_in_air_has_a_pair_for_each_face(worker):
    reply = json.loads(ask(worker, boxed(), *H, "--contact-pairs"))
    [contact] = reply["contacts"]
    assert sorted(contact["pair_areas_mm2"]) == pytest.approx([20, 20, 24, 24, 30, 30], rel=1e-12)
    assert pair_areas(reply)[contact["tag"]] == pytest.approx(contact["pair_areas_mm2"], rel=1e-12)


def test_a_kept_meshing_input_answers_only_its_own_option(worker, tmp_path, monkeypatch):
    """The import cache keeps the reply of a `--plc` request under its options (section 10)."""
    monkeypatch.setenv("OPENPHYSICS_CAD_STEP_CACHE", str(tmp_path))
    first, pairs = ask(worker, boxed(), *H), ask(worker, boxed(), *H, "--contact-pairs")
    assert len(list(tmp_path.glob("*.plc.json"))) == 2
    assert (ask(worker, boxed(), *H), ask(worker, boxed(), *H, "--contact-pairs")) == (first, pairs)


def test_the_option_belongs_to_a_meshing_replay(worker):
    reply = json.loads(ask(worker, boxed(), "--contact-pairs"))
    assert (reply["ok"], reply["code"]) == (False, "CAD_WORKER")
