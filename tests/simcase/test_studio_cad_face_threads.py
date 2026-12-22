# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The worker measures a body's faces on several threads (``faces::exact_measures``), one per CPU it may use, at
most four. The number of threads must not show in a reply: the replay of NIST CTC-05 (208 faces) is
byte-identical on 1, 2 and 4 CPUs. Needs the pinned CAD worker and a system that can restrict a process to some
CPUs (Linux) with at least two; otherwise it is skipped, not passed.
"""
import copy
import json
import os
import subprocess
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_replay

HERE = Path(__file__).parent
ROOT = HERE.parents[1]
FIXTURE = json.loads((HERE / "cad_part_cases.json").read_text())["fixtures"]["nist_ctc_05"]
#: the closed solid of the file (MANIFOLD_SOLID_BREP #6534), as case X3 imports it
ITEM = 6534


def test_a_replay_is_byte_identical_on_1_2_and_4_cpus():
    worker = cad_worker.worker_path()
    if not worker:
        pytest.skip("Pinned CAD worker required")
    if not hasattr(os, "sched_setaffinity"):
        pytest.skip("This system cannot restrict a process to some CPUs")
    cpus = sorted(os.sched_getaffinity(0))
    if len(cpus) < 2:
        pytest.skip("Two CPUs required")
    doc = copy.deepcopy(FIXTURE)
    entry = doc["files"][0]
    entry["text"] = (ROOT / entry.pop("path")).read_bytes().decode()
    doc["commands"] = [{"op": "import", "id": "import2", "file": entry["id"], "body": "body3", "item": ITEM,
                        "occurrence": [0]}]
    doc["next_id"] = 4
    raw, refused = cad_replay._encoded(doc)
    assert refused is None
    # no import cache: every replay reads the file itself
    env = {k: v for k, v in os.environ.items() if k != "OPENPHYSICS_CAD_STEP_CACHE"}

    def replies(count):
        return subprocess.run([worker], input=raw, capture_output=True, check=True, env=env, timeout=120,
                              preexec_fn=lambda: os.sched_setaffinity(0, cpus[:count])).stdout

    one = replies(1)
    reply = json.loads(one)
    assert reply["ok"] is True, reply
    assert len(reply["bodies"][0]["face_table"]) == 208
    for count in (2, 4):
        if count <= len(cpus):
            assert replies(count) == one, f"{count} CPUs"
