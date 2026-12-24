# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The kernel's answers and the triangles' measures a sampling finds are kept for the next samplings of the same
size, and the request's answer is the same, to the byte, as with each sampling starting afresh
(OPENPHYSICS_CAD_TEST_SAMPLING_CACHE_OFF, for tests only).

The model needs every sampling the rules call for: the narrow cone band of test_studio_cad_cone_band.py, which the
second sampling lays again and the third with its rims alike, beside a free-form face of its own body (a spline
band the kernel reads as a spline, cad_spline_band.py), whose closest points, normals and chart parameters the
first sampling asks of the kernel and the later ones read again. The tests need the CAD worker; without it they
are skipped, not passed.
"""
import json
import os
import re
import subprocess

import pytest
import cad_spline_band
import cad_worker

from test_studio_cad_cone_band import document as cone_band

OFF = "OPENPHYSICS_CAD_TEST_SAMPLING_CACHE_OFF"


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def model():
    """The cone band and, as a body of its own, a spline band far from it."""
    doc = cone_band()
    text, solid = cad_spline_band.step_text(b=20.02)
    n = doc["next_id"]
    doc["files"] = doc.get("files", []) + [cad_spline_band.file_entry(f"file{n}", text)]
    doc["commands"].append({"op": "import", "id": f"import{n + 1}", "file": f"file{n}", "body": f"body{n + 2}",
                            "item": solid, "occurrence": [0]})
    doc["next_id"] = n + 3
    return doc


def plc(worker, doc, args, off):
    env = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_CAD")}
    env["OPENPHYSICS_CAD_TIMING"] = "1"
    if off:
        env[OFF] = "1"
    out = subprocess.run([worker, "--plc", *args], input=json.dumps(doc).encode(), capture_output=True, env=env,
                         timeout=900, check=True)
    return out.stdout, out.stderr.decode(errors="replace")


@pytest.mark.parametrize("args", [["--h-mm=20.3"], ["--h-mm=20.3", "--curve-tolerance-mm=0.01"]])
def test_samplings_that_keep_what_the_first_found_answer_as_samplings_made_afresh(worker, args):
    doc = model()
    kept, told = plc(worker, doc, args, off=False)
    fresh, _ = plc(worker, doc, args, off=True)
    reply = json.loads(kept)
    assert reply.get("ok") is not False, reply
    # every sampling the rules call for was made, and the free-form face asked the kernel
    samplings = re.findall(r"^sampling \d+ \(.*kernel answers kept (\d+) (\d+) (\d+)$", told, re.M)
    assert len(samplings) >= 2, told
    assert int(samplings[0][0]) > 0 and int(samplings[0][2]) > 0, told
    assert any(c["surface"] == "other" for c in reply["plc"]["curved"])
    assert kept == fresh

