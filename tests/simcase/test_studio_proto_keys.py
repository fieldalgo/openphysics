# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's file readers refuse a key named "__proto__" by its path, and no file sets a prototype.

JSON.parse keeps a "__proto__" key as an own property, but a reader that copies a file's keys into a
new object with ``out[key] = value`` sets that object's prototype instead. The compact map decoder
(decodeMaps) copied a multiphysics run's result, its physics, a coupled block and its refractive_index
that way. A file whose records were re-digested after adding the key gave objects whose prototype
came from the file, at eight positions of multiphysics-v17-compact.json. Every reader now refuses
the key first, at its path, as an unknown key.

The probe (studio_proto_keys.mjs) inserts "__proto__" and, separately, "constructor" as the first key
of every object. It re-digests the run records and reads the file. Regression: no fixture of the
optical, multiphysics, 3D and project families yields a foreign prototype, and Object.prototype is
never reached.
"""
import json
import subprocess
from pathlib import Path

from open_boundary_fixtures import FIXTURES, STATIC, node

HERE = Path(__file__).resolve().parent
OPTICAL = ["optical-v7-one.json", "optical-v13-nine-runs.json", "optical-v14-compact.json", "optical-v16-times.json"]
MULTIPHYSICS = ["multiphysics-v8.json", "multiphysics-v17-compact.json"]
OTHER = ["model3d-session", "project-v1.json"]
V17_POSITIONS = [f"runs[{r}].{p}" for r in (0, 2) for p in
                 ("result", "result.physics", "result.physics.modes1.coupled",
                  "result.physics.modes1.coupled.refractive_index")]


def _probe(names):
    done = subprocess.run([node(), str(HERE / "studio_proto_keys.mjs"), str(STATIC), str(FIXTURES), *names],
                          capture_output=True, text=True, encoding="utf-8", timeout=1200)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_no_file_sets_a_prototype_and_object_prototype_is_never_reached():
    report = _probe(OPTICAL + MULTIPHYSICS + OTHER)
    for name, r in report.items():
        assert r["objects"] > 0 and r["accepted"] > 0, (name, r)
        assert r["objectPrototype"] == 0, name
        assert r["foreign"] == [], (name, r["foreign"][:4])


def test_the_eight_compact_positions_are_refused_at_their_paths():
    r = _probe(["multiphysics-v17-compact.json"])["multiphysics-v17-compact.json"]
    for at in V17_POSITIONS:
        assert f'Unknown key "__proto__" at {at} in the session file.' in r["refusedProto"], at
