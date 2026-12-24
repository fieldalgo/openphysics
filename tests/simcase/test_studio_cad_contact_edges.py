# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An edge two touching bodies share is one sampled edge in the PLC (cad_document_v6.md, contact areas and shared
geometry), and two edges of different bodies that are truly apart stay apart.

The worker takes another body's sample of an edge of a contact piece for its own only where the point lies within
the two edges' tolerances of the other edge, and the two samples within the smaller of 1e-6 x size and 1e-3 x the
samples' spacing. A ledge of 1e-4 mm is farther from the other edge than that: a 200 mm block with a second block on
top whose bottom overhangs it by 1e-4 mm keeps both edges, x = 200 and x = 200.0001. The test needs the CAD worker;
without it it is skipped, not passed.
"""
import json
import subprocess

import pytest
import cad_enclosure_docs as E
import cad_worker


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def test_a_ledge_of_1e_4_mm_between_touching_bodies_keeps_both_edges(worker):
    L, ledge = 200.0, 1e-4
    doc = E.doc([E.rect("s1", "XY", 0, 0, L, L, "A"), E.ext("e2", "s1", "body3", "new", L / 2),
                 E.rect("s4", "wp10", 0, 0, L + ledge, L, "B"), E.ext("e5", "s4", "body6", "new", L / 4)],
                [E.wp(10, L / 2)])
    out = subprocess.run([worker, "--plc", f"--h-mm={L / 10}"], input=json.dumps(doc).encode(), capture_output=True,
                         timeout=600)
    reply = json.loads(out.stdout)
    assert reply.get("ok") is not False, reply
    xs = sorted({v[0] for v in reply["plc"]["vertices_mm"] if v[0] > L - 1})
    assert xs == [L, L + ledge]
