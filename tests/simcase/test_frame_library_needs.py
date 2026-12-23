# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The reader asks ``mechanics_frame.library_needs`` what each frame member needs of its library material. The loads
are read once per document (``library_context``), not once per member; the answer is the same as the earlier
per-member scan, kept here as the reference, for every member of documents with thermal loads, gravity, modes,
several physics entries and malformed loads."""
from __future__ import annotations

import copy
import json
import time
from pathlib import Path

import pytest

from simcase import Document
from simcase.mechanics_frame import MODES, library_context, library_needs

ROOT = Path(__file__).resolve().parents[2]
PORTAL = json.loads((ROOT / "examples" / "simcase" / "frame_portal_lateral_load.json").read_text(encoding="utf-8"))


def scan_needs(tree, path):
    """The earlier answer: each call scans every member load of every physics entry."""
    def table(value):
        return value if isinstance(value, dict) else {}
    member = path[-2] if len(path) > 1 else None
    record = table(table(table(table(tree.get("geometry")).get("frame")).get("members")).get(member))
    needs = ["youngs_modulus"]
    if record.get("kind", "beam") == "beam":
        needs.append("poisson_ratio")
    for p in map(table, table(tree.get("physics")).values()):
        if p.get("type") == MODES or "gravitational_acceleration" in p:
            needs.append("mass_density")
        loads = p.get("member_loads")
        if any(load.get("member") == member and ("temperature_change" in load or "temperature_gradient" in load)
               for load in map(table, loads if isinstance(loads, list) else ())):
            needs.append("linear_expansion_coefficient")
    return tuple(needs)


def _with(fn):
    d = copy.deepcopy(PORTAL)
    fn(d)
    return d


def _entry(d):
    return d["physics"]["frame"]


CASES = {
    "portal": PORTAL,
    "thermal": _with(lambda d: _entry(d).__setitem__("member_loads", [
        {"member": "top", "temperature_change": "30 K"},
        {"member": "left", "temperature_gradient": ["0 K/m", "10 K/m"]},
        {"member": "right", "distance": "1 m", "force": ["0 kN", "0 kN", "1 kN"]}])),
    "gravity": _with(lambda d: _entry(d).__setitem__("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"])),
    "modes": _with(lambda d: d["physics"].__setitem__("frame", {"type": MODES, "held": {"A": ["clamped"]}, "mode_count": 2})),
    "truss": _with(lambda d: d["geometry"]["frame"]["members"]["top"].update({"kind": "truss"})),
    "two entries": _with(lambda d: d["physics"].update({"other": {
        "type": "mechanics.frame3d", "gravitational_acceleration": [0, 0, -9.81],
        "member_loads": [{"member": "right", "temperature_change": "5 K"}]}})),
    "malformed loads": _with(lambda d: _entry(d).__setitem__("member_loads", [
        "not a load", 7, {"member": ["top"], "temperature_change": "1 K"}, {"temperature_change": "2 K"},
        {"member": {"x": 1}, "temperature_gradient": 1}, {"member": "top"}])),
    "loads not a list": _with(lambda d: _entry(d).__setitem__("member_loads", {"member": "top", "temperature_change": 1})),
    "physics not a mapping": _with(lambda d: d.__setitem__("physics", ["frame"])),
}


@pytest.mark.parametrize("name", list(CASES))
def test_the_answer_is_the_earlier_scans_for_every_member(name):
    tree = CASES[name]
    members = list(tree["geometry"]["frame"]["members"]) + ["no such member"]
    context = library_context(tree)
    for member in members:
        path = ["geometry", "frame", "members", member, "material"]
        assert library_needs(tree, path, context) == scan_needs(tree, path), (name, member)
        assert library_needs(tree, path) == scan_needs(tree, path), (name, member)
    for path in (["material"], []):                       # a path too short to name a member
        assert library_needs(tree, path, context) == scan_needs(tree, path)


@pytest.mark.parametrize("name", list(CASES))
def test_the_reader_gives_the_same_diagnostics_as_with_the_earlier_scan(name, monkeypatch):
    import simcase.mechanics_frame as mf
    from simcase.diagnostics import DocumentError
    def read():                                       # the diagnostics, or the refusal's text
        try:
            doc = Document.from_dict(copy.deepcopy(CASES[name]))
        except DocumentError as exc:
            return str(exc)
        return [(d.code, d.path, d.message) for d in doc.diagnostics]
    now = read()
    monkeypatch.setattr(mf, "library_needs", lambda tree, path, context=None: scan_needs(tree, path))
    assert read() == now


def test_the_reader_time_grows_about_linearly_with_the_member_loads():
    """1,000 and 4,000 members, each with a member load: before, the reader scanned every load once per member,
    which grows as the square of the count. The ratio of the two reading times stays well below the 16 a square
    would give."""
    def grid(n):
        d = copy.deepcopy(PORTAL)
        f = d["geometry"]["frame"]
        f["nodes"] = {f"n{i}": [float(i), 0.0, 0.0] for i in range(n + 1)}
        f["members"] = {f"m{i}": {"start": f"n{i}", "end": f"n{i + 1}", "section": "beam",
                                  "material": "physmat:structural_steel", "orientation": [0, 1, 0]} for i in range(n)}
        _entry(d).update({"held": {"n0": ["clamped"]}, "nodal_loads": [],
                          "member_loads": [{"member": f"m{i}", "line_force_density": ["0 kN/m", "0 kN/m", "-1 kN/m"]}
                                           for i in range(n)]})
        return d
    times = {}
    for n in (1000, 4000):
        tree = grid(n)
        start = time.perf_counter()
        Document.from_dict(tree)
        times[n] = time.perf_counter() - start
    assert times[4000] / times[1000] < 8, times
