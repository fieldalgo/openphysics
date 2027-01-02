# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What four documents of version 15 and earlier mesh to (cad_document_v16.md section 11), pinned to the bytes of
the PLC that the worker of main 0034080e4 gave them.

Section 11 promises that a document that uses none of version 16's new features replays and records as before. The
meshing's input, the `--plc` reply, carries everything the mesh is built from, so its bytes pin the mesh. A change
of the worker's sampling runs on every document, whatever its version; these four stand where such a change shows:

- `nist_ftc_11_asme1_rb.stp` (NIST, public domain, in tests/simcase/data/cad_step/nist): cone bands beside faces of
  smaller radius, so a rule that lays a narrow band anew, or samples its rims alike, changes their triangles;
- `nist_ctc_01_asme1_rd.stp`: 57 bands such a rule looks at and analytic faces that take the kernel's seeds, the move
  of a seed off its trimmed face (sample.rs) among them;
- two boxes stacked face on face: a contact of whole faces, which the meshing takes from the contact instead of
  imprinting (sample.rs);
- a revolved ring with a 0.1 mm fillet under a cylinder (version 9): the band beside the fillet is narrow and its
  rims are sampled unlike, and the plane annulus at its top meets both. Its area must stay within 1 % of
  pi (R^2 - r^2), on every platform: a rule that refines only the outer circle of that annulus makes it 9.3 % too
  large, so a heat flux on it puts 9.3 % more heat in.

The hashes were recorded with main's worker, not with the one under test; the reply's `vector_area_mm2` pieces
(section 16), added since, are taken out of its bytes before it is hashed. On Linux x86_64 the reply's SHA-256 is
compared. Elsewhere the kernel's floating point can differ in the last bits (another C library's mathematics), so the
counts are compared instead: vertices, facets and each curved face's triangles, which such a rule changes when it
acts. The tests need the CAD worker; without it they are skipped, not passed.
"""
import hashlib
import json
import math
import os
import platform
import re
import subprocess
import sys
from pathlib import Path

import pytest
import cad_worker
import cad_enclosure_docs as E

STEP = Path(__file__).parent / "data" / "cad_step"
EXACT = sys.platform.startswith("linux") and platform.machine() in ("x86_64", "AMD64")


def imported(name, item):
    """A version 15 document of one import of solid `item` of the STEP file `name`."""
    text = (STEP / name).read_bytes().decode()
    data = text.encode()
    return {"format": "openphysics-cad", "version": 15, "name": Path(name).name, "unit": "mm", "next_id": 4,
            "files": [{"id": "file1", "name": Path(name).name, "sha256": hashlib.sha256(data).hexdigest(),
                       "bytes": len(data), "text": text}],
            "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3",
                                            "item": item, "occurrence": [0]}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def ring():
    """A version 9 document: one sketch on XY revolved 360 degrees about y, a ring whose inner wall meets its base
    through a 0.1 mm fillet; the plane at y = 0.9 mm is an annulus between r = 1.784 and R = 2.102 mm."""
    at = {"a": (1.784, -1), "b": (5, -1), "c": (5, 0), "d": (2.202, 0), "e": (2.102, 0.1), "f": (2.102, 0.9),
          "g": (1.784, 0.9), "m": (2.202, 0.1)}
    constraints = [{"id": f"{axis}{k}", "kind": "coordinate", "point": k, "axis": axis, "value": float(v)}
                   for k, xy in at.items() for axis, v in zip("xy", xy) if not (k == "m" and axis == "x")]
    sketch = {"op": "sketch", "id": "s1", "plane": "XY", "points": [{"id": k, "xy": list(v)} for k, v in at.items()],
              "lines": [{"id": f"l{a}{b}", "start": a, "end": b} for a, b in ("ab", "bc", "cd", "ef", "fg", "ga")],
              "arcs": [{"id": "fil", "center": "m", "start": "e", "end": "d"}], "circles": [], "constraints": constraints}
    return {"format": "openphysics-cad", "version": 9, "name": "ring", "unit": "mm", "next_id": 10, "files": [],
            "workplanes": [], "commands": [sketch, {"op": "revolve", "id": "r2", "sketch": "s1", "body": "body3",
                                                    "operation": "new", "axis": "y", "angle": 360, "flip": False}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": []}


def newell(loop, points):
    """The area of a planar polygon given by vertex indices into `points` (Newell's normal, halved)."""
    n = [0.0, 0.0, 0.0]
    for i, k in enumerate(loop):
        a, b = points[k], points[loop[(i + 1) % len(loop)]]
        n[0] += (a[1] - b[1]) * (a[2] + b[2])
        n[1] += (a[2] - b[2]) * (a[0] + b[0])
        n[2] += (a[0] - b[0]) * (a[1] + b[1])
    return 0.5 * math.sqrt(sum(c * c for c in n))


def face_area(plc, tag):
    """The area of a plane face of a PLC: its facets' outer loops less their holes."""
    total = 0.0
    for loops, t in zip(plc["facets"], plc["tags"]):
        if t == tag:
            total += newell(loops[0], plc["vertices_mm"]) - sum(newell(h, plc["vertices_mm"]) for h in loops[1:])
    return total


def stacked():
    """A version 5 document of two 10 x 10 x 4 mm boxes, one on the other's top face."""
    return E.doc([E.rect("s1", "XY", 0, 0, 10, 10, "A"), E.ext("e2", "s1", "body3", "new", 4),
                  E.rect("s4", "wp1", 0, 0, 10, 10, "B"), E.ext("e5", "s4", "body6", "new", 4)], [E.wp(1, 4)])


CTC01_CURVED = [32, 32, 528, 290, 290, 290, 290, 378, 272, 546, 546, 546, 272, 290, 290, 290, 290, 272, 546, 546, 546,
                546, 272, 378, 528, 49, 49, 49, 49, 949, 949, 1952, 1952, 1952, 1952, 1021, 1021, 1021, 1021, 830, 117,
                830, 117, 830, 117, 830, 117, 336, 336, 336, 336, 336, 336, 9, 9, 9, 9, 20, 26, 22, 22, 24, 30, 34, 16,
                26, 36, 40]

#: name -> (document, mesh size in mm: the bodies' box diagonal / 20, main's PLC SHA-256, vertices, facets,
#: triangles of each curved face)
CASES = {
    "ftc11_rb": (lambda: imported("nist/nist_ftc_11_asme1_rb.stp", 189), 4.457297387431088,
                 "0e44c1da307ce2ea88bf58f5811ff5b34152da991d60daadb3214b109d00dd04", 2378, 4300, [157, 301, 2560, 1280]),
    "ctc01_rd": (lambda: imported("nist/nist_ctc_01_asme1_rd.stp", 101), 46.502688094345686,
                 "e7e17dff6b1c05a23ce655249f39c33ee1b77712422a5f31f0bde71cc2f5321d", 16168, 29299, CTC01_CURVED),
    "stacked_boxes": (stacked, 0.812403840463596,
                      "30a8a328af7c495f007e4c63a792ae0c7a26d887fb7e885e73f22bd81632a35d", 12, 11, []),
    "fillet_ring": (ring, 1.0, "cd6f4b361931ae569fa92d4c01a404ae5c3b8315597389dc5fc1e9b9ec4e38aa", 369, 575,
                    [130, 86, 100, 256]),
}


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


#: a face table entry's `vector_area_mm2` in the worker's compact JSON, its last key (keys are in name order)
VECTOR_AREA = re.compile(rb',"vector_area_mm2":\[[^\]]*\]')


@pytest.mark.parametrize("name", list(CASES))
def test_an_older_document_meshes_from_the_same_plc_as_on_main(worker, name):
    make, h, sha, vertices, facets, curved = CASES[name]
    raw = json.dumps(make(), separators=(",", ":"), ensure_ascii=False).encode()
    env = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_CAD_STEP_CACHE")}
    job = subprocess.run([worker, "--plc", f"--h-mm={h!r}"], input=raw, capture_output=True, check=True, env=env)
    reply = json.loads(job.stdout)
    assert reply["ok"], reply
    plc = reply["plc"]
    counts = (len(plc["vertices_mm"]), len(plc["facets"]), [c["triangles"] for c in plc.get("curved", [])])
    assert counts == (vertices, facets, curved), name
    # each face's exact vector area (section 16) is the one addition since the hash was taken: its pieces are taken out
    # of the reply's bytes, one for each face that has it, and the rest must be main's to the byte
    rest, pieces = VECTOR_AREA.subn(b"", job.stdout)
    assert pieces == sum("vector_area_mm2" in f for b in reply["bodies"] for f in b["face_table"]), name
    # and the reply protocol, 10 when the hash was taken, is 12 since an assembly's display meshes are shared and a pair
    # in contact gives its surfaces (cad_document_v17.md sections 12 and 11), which changes no part document's reply here
    # but this number
    assert reply["protocol"] == 12 and rest.count(b'"protocol":12') == 1, name
    rest = rest.replace(b'"protocol":12', b'"protocol":10')
    if EXACT:
        assert hashlib.sha256(rest).hexdigest() == sha, name


def test_the_ring_s_annulus_keeps_its_area(worker):
    """The plane annulus at the top of the fillet ring, r = 1.784 and R = 2.102 mm, within 1 % of pi (R^2 - r^2):
    what a heat flux on it puts in. Main's worker gives -0.27 %; the rule that sampled its outer circle alone finer,
    +9.31 %."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_CAD_STEP_CACHE")}
    raw = json.dumps(ring(), separators=(",", ":")).encode()
    job = subprocess.run([worker, "--plc", "--h-mm=1.0"], input=raw, capture_output=True, check=True, env=env)
    reply = json.loads(job.stdout)
    assert reply["ok"], reply
    exact = math.pi * (2.102 ** 2 - 1.784 ** 2)
    assert face_area(reply["plc"], "body3/r2/s1/side/lfg") == pytest.approx(exact, rel=0.01)
