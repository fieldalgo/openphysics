# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The worker measures a body's faces on several threads (``faces::exact_measures``), one per CPU it may use, at
most four, and the bodies of a few faces at once, one per CPU. The number of threads must not show in a reply:
the replays of NIST CTC-05 (208 faces) and of a model of twelve small bodies are byte-identical on 1, 2 and 4
CPUs, and so is the sampling for meshing (``--plc``) of stacks of many touching bodies. Needs the pinned CAD worker
and a system that can restrict a process to some CPUs (Linux) with at least two; otherwise it is skipped, not passed.
"""
import copy
import json
import os
import subprocess
from pathlib import Path

import pytest
import cad_worker
from cad_random_stacks import stack

from simcase.studio import cad_replay

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
FIXTURE = json.loads((HERE / "cad_part_cases.json").read_text())["fixtures"]["nist_ctc_05"]
#: the closed solid of the file (MANIFOLD_SOLID_BREP #6534), as case X3 imports it
ITEM = 6534


def nist_ctc_05():
    doc = copy.deepcopy(FIXTURE)
    entry = doc["files"][0]
    entry["text"] = (ROOT / entry.pop("path")).read_bytes().decode()
    doc["commands"] = [{"op": "import", "id": "import2", "file": entry["id"], "body": "body3", "item": ITEM,
                        "occurrence": [0]}]
    doc["next_id"] = 4
    return doc


def small_bodies():
    """Twelve frustums of different sizes along the y axis, none touching another: their cones have no closed form
    in the worker, so the kernel integrates them."""
    commands = []
    for k in range(12):
        points = [(0, 3 * k), (2 + k / 8, 3 * k), (1, 3 * k + 2), (0, 3 * k + 2)]
        ids = [f"p{k}_{i}" for i in range(4)]
        commands += [
            {"op": "sketch", "id": f"sketch{k}", "plane": "XY", "arcs": [], "circles": [],
             "points": [{"id": i, "xy": list(p)} for i, p in zip(ids, points)],
             "lines": [{"id": f"l{k}_{i}", "start": ids[i], "end": ids[(i + 1) % 4]} for i in range(4)],
             "constraints": [{"id": f"c{a}{i}", "kind": "coordinate", "point": i, "axis": a, "value": v}
                             for i, p in zip(ids, points) for a, v in zip("xy", p)]},
            {"op": "revolve", "id": f"revolve{k}", "sketch": f"sketch{k}", "body": f"body{k}", "operation": "new",
             "axis": "y", "angle": 360, "flip": False}]
    return {"format": "openphysics-cad", "version": 5, "name": "Frustums", "unit": "mm", "next_id": 100,
            "workplanes": [], "commands": commands, "conditions": []}


def replies_by_cpus(doc, *options):
    """The reply to `doc` on 1, 2 and 4 CPUs, as many as this machine has, without an import cache."""
    worker = cad_worker.worker_path()
    if not worker:
        pytest.skip("Pinned CAD worker required")
    if not hasattr(os, "sched_setaffinity"):
        pytest.skip("This system cannot restrict a process to some CPUs")
    cpus = sorted(os.sched_getaffinity(0))
    if len(cpus) < 2:
        pytest.skip("Two CPUs required")
    raw, refused = cad_replay._encoded(doc)
    assert refused is None
    env = {k: v for k, v in os.environ.items() if k != "OPENPHYSICS_CAD_STEP_CACHE"}
    return {count: subprocess.run([worker, *options], input=raw, capture_output=True, check=True, env=env, timeout=120,
                                  preexec_fn=lambda count=count: os.sched_setaffinity(0, cpus[:count])).stdout
            for count in (1, 2, 4) if count <= len(cpus)}


@pytest.mark.parametrize("make, faces", [(nist_ctc_05, [208]), (small_bodies, [3] * 12)])
def test_a_replay_is_byte_identical_on_1_2_and_4_cpus(make, faces):
    replies = replies_by_cpus(make())
    reply = json.loads(replies[1])
    assert reply["ok"] is True, reply
    assert [len(body["face_table"]) for body in reply["bodies"]] == faces
    assert set(replies.values()) == {replies[1]}, sorted(replies)


#: seeds of `cad_random_stacks.stack`: 27 bodies refused as an overlap; 18; 38, whose bumps joined into one imprint tool
#: came out with other last bits; 27
@pytest.mark.parametrize("seed", [0, 1, 5, 9])
def test_the_sampling_of_a_stack_is_byte_identical_on_1_2_and_4_cpus(seed):
    """`--plc` cuts the bodies at their contacts at once, one per CPU (sample.rs, `cut_with_neighbours`)."""
    doc, h = stack(seed)
    replies = replies_by_cpus(doc, "--plc", f"--h-mm={h}")
    reply = json.loads(replies[1])
    assert reply["ok"] or reply["code"] == "CAD_MESH_UNSUPPORTED", reply
    assert set(replies.values()) == {replies[1]}, sorted(replies)
