# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a frame document says about its own answer: ``W-FRAME-SUBDIVISION``, against closed forms."""
import json
import math
import re

import numpy as np
import pytest

from simcase import Document, run
from simcase.cli import main

SUBDIVISION = "W-FRAME-SUBDIVISION"
E, SIDE = 210e9, 0.01
AREA, INERTIA = SIDE ** 2, SIDE ** 4 / 12.0
EI = E * INERTIA


def _bar(kind, held, parts=None, length=1.0, **entry):
    block = {"version": 1, "length_unit": "m", "nodes": {"a": [0, 0, 0], "b": [length, 0, 0]},
             "sections": {"bar": {"shape": "rectangle", "width": "10 mm", "height": "10 mm"}},
             "members": {"m": {"start": "a", "end": "b", "section": "bar", "material": "steel",
                               "orientation": [0, 1, 0]}}}
    if parts is not None:
        block["subdivision_count"] = parts
    return {"openphysics": "0.3", "name": "bar", "geometry": {"frame": block},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
            "physics": {"frame": {"type": f"mechanics.{kind}", "held": held, **entry}}}


def _run(data):
    return run(Document.from_dict(data), verbose=False)


def _found(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


CANTILEVER = {"a": ["clamped"], "b": ["uz", "ry"]}                     # in the x-y plane
PINNED = {"a": ["pinned"], "b": ["uy", "uz", "rx"]}


# ----------------------------------------------------------------------------- subdivision

def test_frequencies_of_too_few_parts_are_named_with_a_count_that_is_enough():
    data = _bar("frame_modes3d", {"a": ["clamped"]}, parts=2, mode_count=8)
    result = _run(data)
    exact = np.array([b ** 2 / (2 * math.pi) * math.sqrt(EI / (7850.0 * AREA)) for b in
                      (1.875104, 4.694091, 7.854757, 10.995541) for _ in range(2)])           # a square section: twice each
    off = result.solved.frequency / exact - 1.0
    found, = _found(result, SUBDIVISION)
    named = {int(x) for x in re.findall(r"\d+", found.message.split(" too high")[0])}
    assert found.severity == "warning" and found.path == "geometry.frame.subdivision_count"
    assert {i + 1 for i in np.flatnonzero(off > 0.05)} <= named and off.max() > 0.2
    assert not named & {i + 1 for i in np.flatnonzero(off < 0.01)}
    data["geometry"]["frame"]["subdivision_count"] = int(re.search(r"use subdivision_count (\d+)", found.message)[1])
    better = _run(data)
    assert not _found(better, SUBDIVISION) and np.all(np.abs(better.solved.frequency / exact - 1.0) < 0.02)


def test_members_with_their_own_counts_get_a_factor():
    data = _bar("frame_modes3d", CANTILEVER, parts=1, mode_count=2)
    block = data["geometry"]["frame"]
    block["nodes"]["c"] = [2.0, 0, 0]
    block["members"]["n"] = {**block["members"]["m"], "start": "b", "end": "c", "subdivision_count": 3}
    data["physics"]["frame"].update(held={"a": ["clamped"], "c": ["clamped"]}, mode_count=6)
    found, = _found(_run(data), SUBDIVISION)
    assert re.search(r"use \d+ times the subdivision_count of every member", found.message)


def test_a_load_factor_of_too_few_parts():
    data = _bar("frame_buckling3d", PINNED, parts=1, mode_count=1,
                nodal_loads=[{"node": "b", "force": ["-1 N", "0 N", "0 N"]}])
    result = _run(data)
    euler = math.pi ** 2 * EI
    assert result.solved.load_factor[0] / euler - 1.0 == pytest.approx(0.216, abs=0.01)
    found, = _found(result, SUBDIVISION)
    assert found.message.startswith("load factor 1 is too high")
    data["geometry"]["frame"]["subdivision_count"] = int(re.search(r"use subdivision_count (\d+)", found.message)[1])
    better = _run(data)
    assert not _found(better, SUBDIVISION) and better.solved.load_factor[0] == pytest.approx(euler, rel=0.02)


def test_repeated_twist_factors_are_no_sign_of_too_few_parts():
    # a cross-shaped section twists first: one equal factor per free node, so a finer split adds more of them
    data = _bar("frame_buckling3d", {"a": ["clamped"], "b": ["uy", "uz", "ry", "rz"]}, parts=8, mode_count=8,
                nodal_loads=[{"node": "b", "force": ["-1 N", "0 N", "0 N"]}])
    data["geometry"]["frame"]["sections"]["bar"] = {
        "shape": "general", "cross_section_area": "400 mm^2", "second_moment_of_area": ["2e5 mm^4", "2e5 mm^4"],
        "torsion_constant": "100 mm^4", "shear_correction_factor": [0.8, 0.8]}
    result = _run(data)
    assert np.sum(result.solved.torsion_energy_fraction > 0.999) >= 7
    assert not _found(result, SUBDIVISION)


# ----------------------------------------------------------------------------- strict and accept

CASES = {SUBDIVISION: _bar("frame_modes3d", CANTILEVER, parts=1, mode_count=2)}


@pytest.mark.parametrize("code", CASES)
def test_strict_stops_and_accept_lets_through(code, tmp_path, capsys):
    data = json.loads(json.dumps(CASES[code]))
    source = tmp_path / "frame.json"
    source.write_text(json.dumps(data))
    assert main(["run", str(source), "--out", str(tmp_path / "plain")]) == 0
    assert code in capsys.readouterr().out
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "strict")]) != 0
    said = capsys.readouterr()
    assert code in said.out + said.err and "refused under --strict" in said.err
    data["physics"]["frame"]["accept"] = {code: "looked at"}
    source.write_text(json.dumps(data))
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "accepted")]) == 0
    found, = _found(_run(data), code)
    assert found.acknowledged == "looked at"
    summary = json.loads((tmp_path / "accepted" / "summary.json").read_text())
    assert any(d["code"] == code for d in summary["diagnostics"])
