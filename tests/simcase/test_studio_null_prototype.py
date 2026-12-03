# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's session and project readers decode into objects that a "__proto__" key cannot re-parent.

JSON.parse keeps a "__proto__" key as an own property, but copying it into a new object with
``out[key] = value`` sets that object's prototype instead. The compact map decoder (decodeMaps) copied a
multiphysics run's result, its physics, a coupled block and its refractive_index that way: a file whose
run records were re-digested after adding the key gave objects with a prototype from the file at eight
positions of multiphysics-v17-compact.json, and a "__proto__" entry under a run's result.physics passed
the check that a "constructor" entry fails. The readers now copy file keys into objects without a
prototype (``Object.create(null)``): the key stays an own key, is checked like any other key and is
written back when the file is saved again. Nothing is refused for its name.

The probe (studio_null_prototype.mjs) inserts "__proto__" and, separately, "constructor" as the first key
of every object, re-digests the run records and reads the file; it also saves each file and each accepted
trial, reopens it and saves it again.
"""
import json
import subprocess
from pathlib import Path

from open_boundary_fixtures import FIXTURES, STATIC, node

HERE = Path(__file__).resolve().parent
OPTICAL = ["optical-v7-one.json", "optical-v13-nine-runs.json", "optical-v14-compact.json", "optical-v16-times.json"]
MULTIPHYSICS = ["multiphysics-v8.json", "multiphysics-v17-compact.json"]
#: every session and project file among the fixtures (and the 3D session): its save, reopen and save. The
#: 3 MB thirteen-run file is here only: an insertion trial per object of it would take hours.
PLAIN = ["optical-v6-empty.json", "optical-v6-one.json", "optical-v6-three.json", "optical-v7-empty.json",
         "optical-v7-one.json", "optical-v7-three.json", "optical-v10-open-f8ece10.json",
         "optical-v10-open-full-083e151.json", "optical-v12-numbers.json", "optical-v13-nine-runs.json",
         "optical-v14-compact.json", "optical-values-only-14.json", "optical-v16-times.json", "multiphysics-v8.json",
         "multiphysics-v15-thirteen-runs.json", "multiphysics-v17-compact.json", "model3d-session", "project-v1.json"]
OTHER = ["model3d-session", "project-v1.json"]
ALL = OPTICAL + MULTIPHYSICS + OTHER


def _probe(names):
    done = subprocess.run([node(), str(HERE / "studio_null_prototype.mjs"), str(STATIC), str(FIXTURES), *names],
                          capture_output=True, text=True, encoding="utf-8", timeout=1800)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_no_file_sets_a_prototype_and_every_file_round_trips():
    report = _probe(ALL)
    assert sorted(report) == sorted(ALL)
    for name, r in report.items():
        assert r["objects"] > 0 and r["accepted"] > 0, (name, r)
        assert r["objectPrototype"] == 0, name
        assert r["foreign"] == [], (name, r["foreign"][:4])
        assert r["asymmetric"] == [], (name, r["asymmetric"][:4])        # "__proto__" is read as "constructor" is
        assert r["errors"] == [], (name, r["errors"][:4])
        assert r["roundTrip"] is True, name                                # save, reopen, save: the same bytes
        assert r["trialRoundTrips"] == r["accepted"] and r["trialRoundTripFailures"] == [], (name, r)


def test_every_session_file_saved_again_round_trips_byte_identically():
    report = _probe([f"plain:{name}" for name in PLAIN])
    for name in PLAIN:
        assert report[name]["roundTrip"] is True, name


def test_a_proto_key_is_kept_as_an_own_key_and_written_back():
    report = _probe(MULTIPHYSICS[-1:] + OTHER)
    for name, r in report.items():
        assert r["protoAccepted"] > 0 and r["protoKept"] > 0, (name, r)
