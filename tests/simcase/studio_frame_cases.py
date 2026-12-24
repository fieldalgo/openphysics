# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of Studio's 3D frames page (test_studio_frame.py, studio_frame_fixtures.py).

- ``DOCS``: the seven registered documents: the four shipped frame examples and three written here, with point loads
  (one on a split point), linear segments in local axes and gravity, and springs with a release.
- ``SCRIPTS``: the eight F1 edit scripts, as the page's edit ops.
- ``REFUSALS``: the F6 documents, each a change of a case, with the code and path its refusal carries.
- ``page``: runs tests/simcase/studio_frame_runner.mjs with node for the page's own answers.
- ``js_json``, ``document_text`` and ``js_precision`` are the registered independent serializer and number format
  (studio_shell_cases).
"""
from __future__ import annotations

import base64
import copy
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import simcase

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from studio_shell_cases import document_text, js_json, js_precision, node_exe  # noqa: E402,F401

ROOT = HERE.parents[1]
EXAMPLES = ROOT / "examples" / "simcase"
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
RUNNER = HERE / "studio_frame_runner.mjs"
NAMES = ("frame_portal_lateral_load", "frame_cantilever_tip_load", "frame_beam_modes", "frame_column_buckling",
         "frame_lee_large_displacement")
STEEL = "physmat:structural_steel"


def example(name) -> dict:
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def points() -> dict:
    """The portal with point forces and moments inside its beam, one on a split point of its four parts."""
    d = example("frame_portal_lateral_load")
    d["name"] = "frame_portal_point_loads"
    d["geometry"]["frame"]["members"]["top"]["subdivision_count"] = 4
    d["physics"]["frame"]["member_loads"] = [
        {"member": "top", "distance": "2 m", "force": ["0 kN", "0 kN", "-20 kN"]},
        {"member": "top", "distance": "3 m", "force": ["0 kN", "0 kN", "-10 kN"]},          # a split point
        {"member": "top", "distance": "4.5 m", "moment": ["0 kN m", "8 kN m", "0 kN m"]},
        {"member": "left", "distance": "1500 mm", "force": ["5 kN", "0 kN", "0 kN"], "axes": "global"}]
    return d


def segments() -> dict:
    """A two-member frame with linear segments in local axes, a whole-member load and gravity."""
    return {
        "openphysics": "0.3", "name": "frame_segments",
        "geometry": {"frame": {
            "version": 1, "length_unit": "m", "subdivision_count": 3,
            "nodes": {"A": [0, 0, 0], "B": [5, 0, 0], "C": [5, 4, 1]},
            "sections": {"box": {"shape": "rectangle", "width": "150 mm", "height": "250 mm"},
                         "pipe": {"shape": "tube", "tube_outer_radius": "60 mm", "tube_inner_radius": "50 mm"}},
            "members": {"ab": {"start": "A", "end": "B", "section": "box", "material": STEEL, "orientation": [0, 0, 1]},
                        "bc": {"start": "B", "end": "C", "section": "pipe", "material": STEEL,
                               "orientation": [0, 0, 1]}}}},
        "physics": {"frame": {
            "type": "mechanics.frame3d", "held": {"A": ["clamped"], "C": ["ux", "uy", "uz"]},
            "member_loads": [
                {"member": "ab", "from": "0.5 m", "to": "3.5 m", "line_force_density": ["0 kN/m", "0 kN/m", "-4 kN/m"],
                 "line_force_density_end": ["0 kN/m", "0 kN/m", "-1 kN/m"], "axes": "local"},
                {"member": "bc", "line_force_density": ["1 kN/m", "0 kN/m", "0 kN/m"]}],
            "gravitational_acceleration": ["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"],
            "station_count": 9}},
        "results": {"save_fields": True}}


def springs() -> dict:
    """The portal on springs with a hinge (a release) at the top of its left column."""
    d = example("frame_portal_lateral_load")
    d["name"] = "frame_portal_springs"
    p = d["physics"]["frame"]
    p["held"] = {"A": ["ux", "uy", "uz", "rx", "rz"]}
    p["springs"] = {"D": {"ux": "50 kN/mm", "uy": "50 kN/mm", "uz": "200 kN/mm", "rx": "1000 kN m", "rz": "1000 kN m"},
                    "A": {"ry": "20000 kN m"}}
    d["geometry"]["frame"]["members"]["left"]["released"] = {"end": ["ry"]}
    return d


DOCS = {"portal": lambda: example(NAMES[0]), "cantilever": lambda: example(NAMES[1]),
        "beam_modes": lambda: example(NAMES[2]), "column_buckling": lambda: example(NAMES[3]),
        "points": points, "segments": segments, "springs": springs}
#: F4's three documents
UNIT_DOCS = ("points", "segments", "springs")
#: the F7 record fixtures
FIXTURES = ("portal", "beam_modes", "column_buckling", "points", "springs")


def case(name) -> dict:
    return DOCS[name]()


E = ["physics", "frame"]
B = ["geometry", "frame"]
#: F1: eight edit scripts (base document, the page's ops); the unit switch is its own script, through the server
SCRIPTS = {
    "node_and_member": ("portal", [
        {"op": "add_node", "name": "E", "at": [3, 0, 7]},
        {"op": "add_member", "name": "strut", "start": "C", "end": "E", "section": "beam", "material": STEEL,
         "orientation": [0, 1, 0]}]),
    "section": ("portal", [
        {"op": "set", "path": [*B, "sections", "beam", "height"], "value": "450 mm"},
        {"op": "add_section", "name": "round", "shape": "circle", "values": {"radius": "80 mm"}},
        {"op": "set", "path": [*B, "members", "top", "section"], "value": "round"}]),
    "point_load": ("portal", [
        {"op": "add_member_load", "member": "top", "values": {"distance": "2.5 m", "force": ["0 kN", "0 kN", "-15 kN"]}}]),
    "partial_line_load": ("cantilever", [
        {"op": "add_member_load", "member": "cantilever", "values": {"from": "0.2 m", "to": "0.6 m",
                                                               "line_force_density": ["0 kN/m", "0 kN/m", "-3 kN/m"],
                                                               "line_force_density_end": ["0 kN/m", "0 kN/m", "-1 kN/m"],
                                                               "axes": "local"}}]),
    "spring": ("portal", [
        {"op": "add_spring", "node": "D", "component": "ry", "value": "5000 kN m"},
        {"op": "hold", "node": "D", "components": ["ux", "uy", "uz", "rx", "rz"]}]),
    "release": ("portal", [{"op": "release", "member": "top", "end": "start", "component": "ry"}]),
    "remove_and_count": ("beam_modes", [
        {"op": "set", "path": [*E, "mode_count"], "value": 6},
        {"op": "set", "path": [*B, "subdivision_count"], "value": 16}]),
}
#: the unit switch script (F1 eighth, and F4): (base, quantity group, unit)
UNIT_SCRIPT = ("portal", ["force"], "N")


def page(request: dict) -> dict:
    done = subprocess.run([node_exe(), str(RUNNER), STATIC.as_uri() + "/"],
                          input=json.dumps(request), capture_output=True, text=True, encoding="utf-8")
    assert done.returncode == 0, done.stdout + done.stderr
    return json.loads(done.stdout)


def apply_ops(doc, ops):
    """This test's own edits (the registered meaning of each op), written independently of the page."""
    d = copy.deepcopy(doc)
    name = next(iter(d["physics"]))
    entry = d["physics"][name]
    block = d["geometry"]["frame"]
    for op in ops:
        kind = op["op"]
        if kind == "set":
            target = d
            for s in op["path"][:-1]:
                target = target.setdefault(s, {})
            target[op["path"][-1]] = op["value"]
        elif kind == "add_node":
            block["nodes"][op["name"]] = op["at"]
        elif kind == "add_member":
            block["members"][op["name"]] = {k: op[k] for k in ("start", "end", "section", "material")}
            if "orientation" in op:
                block["members"][op["name"]]["orientation"] = op["orientation"]
        elif kind == "add_section":
            block["sections"][op["name"]] = {"shape": op["shape"], **op.get("values", {})}
        elif kind == "add_member_load":
            entry.setdefault("member_loads", []).append({"member": op["member"], **op["values"]})
        elif kind == "add_nodal_load":
            entry.setdefault("nodal_loads", []).append({"node": op["node"], **op["values"]})
        elif kind == "add_spring":
            entry.setdefault("springs", {}).setdefault(op["node"], {})[op["component"]] = op["value"]
        elif kind == "hold":
            entry.setdefault("held", {})[op["node"]] = list(op["components"])
        elif kind == "release":
            block["members"][op["member"]].setdefault("released", {}).setdefault(op["end"], []).append(op["component"])
        else:
            raise AssertionError(f"no test edit {kind}")
    return d


# ----------------------------------------------------------------------------- routes and records

def done(client, doc, timeout=600):
    reply = client.post("/api/frame/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    end = time.monotonic() + timeout
    while (status := client.get(f"/api/frame/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() < end, "the run did not finish"
        time.sleep(0.05)
    return run_id, status


def b64(text, dtype):
    return np.frombuffer(base64.b64decode(text), dtype=dtype)


def record_arrays(record) -> dict:
    """The record's arrays by result name, as stored (float64 station and nodal arrays, float32 shapes)."""
    out = {}
    m = record["model"]
    out["node_coordinates"] = b64(m["nodes"], "<f8").reshape(-1, 3)
    out["member_connectivity"] = b64(m["connectivity"], "<i4").reshape(-1, 2)
    out["member_of_element"] = b64(m["member_of_element"], "<i4")
    if "stations" in record:
        for k, v in record["stations"].items():
            if k != "count":
                out[k] = b64(v["values"], "<f8").reshape(v["shape"])
        for k, v in record["nodal"].items():
            out[k] = b64(v, "<f8").reshape(-1, 3)
    if "modes" in record:
        md = record["modes"]
        out[md["factor_name"]] = b64(md["factor"], "<f8")
        for k, v in md.items():
            if k in ("factor_name", "count", "factor"):
                continue
            dtype = "<f4" if k.endswith(("displacement", "rotation")) else "<f8"
            out[k] = b64(v, dtype)
    if "prestress_normal_force" in record:
        v = record["prestress_normal_force"]
        out["normal_force"] = b64(v["values"], "<f8").reshape(v["shape"])
    return out
