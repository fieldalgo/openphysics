# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases, edit scripts and the test's own references for Studio's plates and shells (test_studio_shell*.py).

- ``CASES``: the registered documents: (p1), (p2), (s1), (s2) as shipped; (p2') (p2) at 16 x 16; (p3) (p2) with a
  [0/90/0] stack of an orthotropic and an isotropic ply, temperatures, membrane supports and a point force at
  16 x 16; (s3) (s1) on a sphere, held by components, with a temperature gradient and a point force. (p2'), (p3) and
  (s3) are built from the examples by edit scripts (``SCRIPTS``) that the page's setters and this module's own edits
  (``apply_ops``) both run (P1).
- ``js_json``: the registered serializer written here independently: JSON.stringify(doc, null, 2) and a final
  newline, numbers as ECMAScript's Number::toString writes them (``js_number``).
- ``js_precision``: ECMAScript's Number.prototype.toPrecision, written here independently (P3).
- ``page``: runs tests/simcase/studio_shell_runner.mjs with node for the page's own answers.
"""
from __future__ import annotations

import base64
import copy
import json
import math
import re
import shutil
import subprocess
import time
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np

import simcase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXAMPLES = ROOT / "examples" / "simcase"
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
RUNNER = HERE / "studio_shell_runner.mjs"
NAMES = {"p1": "plate_mindlin_square", "p2": "plate_angle_ply_clamped", "s1": "shell_cross_ply_panel",
         "s2": "shell_scordelis_lo_roof"}
SIDES = ("left", "right", "bottom", "top")
COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")


def example(name):
    return json.loads((EXAMPLES / f"{NAMES[name]}.json").read_text(encoding="utf-8"))


# ----------------------------------------------------------------------------- the edit scripts (P1)
#: case: (example, ops); every setter its type offers appears in the scripts of that type
SCRIPTS = {
    "p1": ("p1", [["setPlanform", {"xmin": 0, "xmax": 1.2, "ymin": 0, "ymax": 0.8}], ["setCells", 20, 12],
                  ["setQuantity", "youngs_modulus", "210 GPa"], ["setPoissonRatio", "0.29"],
                  ["setQuantity", "thickness", "12 mm"], ["setShearCorrection", "0.8333"],
                  ["setSupport", "left", "simply_supported"], ["setSupport", "top", "simply_supported_soft"],
                  ["setQuantity", "gauge_pressure", "8 kPa"],
                  ["setPointForce", 0, {"i": 10, "j": 6, "force": "50 N"}],
                  ["setPointForce", 1, {"i": 4, "j": 3, "force": "20 N"}], ["removePointForce", 0]]),
    "p2": ("p2", [["setLayer", 1, {"material": "m1", "thickness": "50 mm", "rotation": "-30 deg"}],
                  ["setMembraneSupport", "top", "normal"], ["setQuantity", "gauge_pressure", "2 Pa"],
                  ["setShearCorrection", "0.8"]]),
    "p2'": ("p2", [["setCells", 16, 16]]),
    "p3": ("p2", [["setCells", 16, 16],
                  ["setPlyMaterial", "iso", {"kind": "isotropic", "youngs_modulus": "70 GPa", "poisson_ratio": "0.33",
                                             "linear_expansion_coefficient": "23e-6 1/K"}],
                  ["setPlyMaterial", "m1", {"kind": "orthotropic", "youngs_modulus": ["25 MPa", "1 MPa"],
                                            "poisson_ratio": "0.25",
                                            "shear_modulus": ["0.5 MPa", "0.5 MPa", "0.2 MPa"],
                                            "linear_expansion_coefficient": ["1e-6 1/K", "3e-6 1/K"]}],
                  ["setLayer", 0, {"material": "m1", "thickness": "30 mm", "rotation": "0 deg"}],
                  ["setLayer", 1, {"material": "iso", "thickness": "40 mm", "rotation": "90 deg"}],
                  ["addLayer", 0], ["moveLayer", 1, 1], ["removeLayer", 1], ["addLayer", 0], ["moveLayer", 1, 1],
                  ["setQuantity", "temperature_change", "20 K"], ["setQuantity", "temperature_gradient", "100 K/m"],
                  ["setMembraneSupport", "bottom", "tangential"], ["setSupport", "right", "simply_supported"],
                  ["setPointForce", 0, {"i": 8, "j": 8, "force": "-3 N"}]]),
    "s1": ("s1", [["setSurface", "cylinder", "0.12 m"], ["setMaterialAxis", ["1", "0.4", "0"]],
                  ["setHeld", "top", ["ux", "uy", "uz", "rx"]], ["setTraction", ["0 Pa", "0 Pa", "-100 Pa"]],
                  ["setLayer", 0, {"material": "cfrp", "thickness": "0.3 mm", "rotation": "15 deg"}],
                  ["setQuantity", "gauge_pressure", "10 kPa"]]),
    "s2": ("s2", [["setQuantity", "youngs_modulus", "430 MPa"], ["setPoissonRatio", "0"],
                  ["setQuantity", "thickness", "0.24 m"], ["setTraction", ["0 Pa", "0 Pa", "-80 Pa"]],
                  ["setHeld", "left", ["uz", "uy"]], ["setHeld", "bottom", ["rz", "uy", "rx"]],
                  ["setCells", 24, 24]]),
    "s3": ("s1", [["setPlanform", {"xmin": 0.05, "xmax": 0.2, "ymin": -0.05, "ymax": 0.05}],
                  ["setSurface", "sphere", "0.1 m"],
                  ["setHeld", "left", ["ux", "uy", "uz"]], ["setHeld", "right", ["clamped"]],
                  ["setHeld", "bottom", ["uz"]], ["setHeld", "top", ["uz", "ux", "uy"]],
                  ["setPlyMaterial", "cfrp", {"kind": "orthotropic", "youngs_modulus": ["140 GPa", "10 GPa"],
                                              "poisson_ratio": "0.3", "shear_modulus": ["5 GPa", "5 GPa", "3.5 GPa"],
                                              "linear_expansion_coefficient": ["-0.5e-6 1/K", "30e-6 1/K"]}],
                  ["setQuantity", "temperature_gradient", "200 K/m"],
                  ["setPointForce", 0, {"i": 8, "j": 8, "force": ["0 N", "0 N", "-2 N"]}],
                  ["setMaterialAxis", ["1", "0.5", "0"]]]),
    # the section switch: the roof as a one-ply stack and back (setSectionKind both ways)
    "s2x": ("s2", [["setSectionKind", "laminate"], ["setSectionKind", "isotropic"], ["setCells", 8, 8]]),
}
CASES = ("p1", "p2", "s1", "s2", "p2'", "p3", "s3")


def case(name):
    """The registered document of a case (shipped, or the example with its script applied here)."""
    if name in NAMES and name not in SCRIPTS_ONLY:
        return example(name)
    base, ops = SCRIPTS[name]
    return apply_ops(example(base), ops)


#: the cases that are their script's result (the others are the shipped examples, P2 and P7)
SCRIPTS_ONLY = {"p2'", "p3", "s3"}

# ----------------------------------------------------------------------------- the test's own edits

_UNITS = {"length": {"m": 1, "cm": 1e-2, "mm": 1e-3, "um": 1e-6}, "modulus": {"Pa": 1, "kPa": 1e3, "MPa": 1e6, "GPa": 1e9},
          "pressure": {"Pa": 1, "kPa": 1e3, "MPa": 1e6}, "force": {"N": 1, "mN": 1e-3, "kN": 1e3},
          "angle": {"deg": math.pi / 180, "rad": 1}, "temperature_change": {"K": 1},
          "temperature_gradient": {"K/m": 1, "K/mm": 1e3}, "expansion": {"1/K": 1, "ppm/K": 1e-6}}
_QUANTITY_KIND = {"youngs_modulus": "modulus", "thickness": "length", "gauge_pressure": "pressure",
                  "temperature_change": "temperature_change", "temperature_gradient": "temperature_gradient"}
_QNUM = re.compile(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$")


def _text(raw, kind):
    m = _QNUM.match(str(raw))
    unit = (m.group(2) or next(iter(_UNITS[kind]))).strip()
    assert unit in _UNITS[kind], (raw, kind)
    return f"{m.group(1)} {unit}"


def _si(text, kind):
    m = _QNUM.match(str(text))
    return float(m.group(1)) * _UNITS[kind][(m.group(2) or next(iter(_UNITS[kind]))).strip()]


def _number(raw):
    v = float(raw)
    return int(v) if v == int(v) and abs(v) < 2 ** 53 else v


def _entry(doc):
    return next(iter(doc["physics"].values()))


def _r12(v):
    return float(f"{v:.12g}")


def apply_ops(doc, ops):
    """The edit scripts applied by this module's own code: the document a user's edits should give."""
    doc = copy.deepcopy(doc)
    for name, *args in ops:
        e = _entry(doc)
        if name == "setPlanform":
            doc["geometry"]["domain"] = {k: _number(args[0][k]) for k in ("xmin", "xmax", "ymin", "ymax")}
        elif name == "setCells":
            doc["mesh"] = {"subdivision_count": [int(args[0]), int(args[1])]}
        elif name == "setQuantity":
            e[args[0]] = _text(args[1], _QUANTITY_KIND[args[0]])
        elif name == "setPoissonRatio":
            e["poisson_ratio"] = _number(args[0])
        elif name == "setShearCorrection":
            e["shear_correction_factor"] = _number(args[0])
        elif name == "setSurface":
            e["surface"] = {"type": args[0]} if args[0] == "plane" else {"type": args[0],
                                                                        "radius": _text(args[1], "length")}
        elif name == "setSectionKind":
            if args[0] == "laminate":
                doc["materials"] = {"ply": {"youngs_modulus": e["youngs_modulus"], "poisson_ratio": e["poisson_ratio"]}}
                e["layers"] = [{"material": "ply", "thickness": e["thickness"], "rotation": "0 deg"}]
                for k in ("youngs_modulus", "poisson_ratio", "thickness"):
                    del e[k]
                if e["type"] == "mechanics.shell3d":
                    e["material_axis"] = [1, 0, 0]
            else:
                first = doc["materials"][e["layers"][0]["material"]]
                e["youngs_modulus"], e["poisson_ratio"] = first["youngs_modulus"], first["poisson_ratio"]
                h = sum(_si(layer["thickness"], "length") for layer in e["layers"])
                e["thickness"] = f"{js_number(float(f'{h:.15g}'))} m"
                for k in ("layers", "material_axis", "membrane_supports", "temperature_change", "temperature_gradient"):
                    e.pop(k, None)
                doc["materials"] = {}
        elif name == "setLayer":
            i, spec = args
            e["layers"][i] = {"material": spec["material"], "thickness": _text(spec["thickness"], "length"),
                              "rotation": _text(spec["rotation"], "angle")}
        elif name == "addLayer":
            e["layers"].insert(args[0] + 1, copy.deepcopy(e["layers"][args[0]]))
        elif name == "removeLayer":
            del e["layers"][args[0]]
        elif name == "moveLayer":
            layer = e["layers"].pop(args[0])
            e["layers"].insert(args[0] + args[1], layer)
        elif name == "setPlyMaterial":
            mname, spec = args
            if spec["kind"] == "isotropic":
                m = {"youngs_modulus": _text(spec["youngs_modulus"], "modulus"),
                     "poisson_ratio": _number(spec["poisson_ratio"])}
                if spec.get("linear_expansion_coefficient"):
                    m["linear_expansion_coefficient"] = _text(spec["linear_expansion_coefficient"], "expansion")
            else:
                o = {"youngs_modulus": [_text(v, "modulus") for v in spec["youngs_modulus"]],
                     "poisson_ratio": _number(spec["poisson_ratio"]),
                     "shear_modulus": [_text(v, "modulus") for v in spec["shear_modulus"]]}
                if spec.get("linear_expansion_coefficient"):
                    o["linear_expansion_coefficient"] = [_text(v, "expansion")
                                                         for v in spec["linear_expansion_coefficient"]]
                m = {"orthotropic": o}
            doc["materials"] = {**doc.get("materials", {}), mname: m}
        elif name == "setMaterialAxis":
            e["material_axis"] = [_number(v) for v in args[0]]
        elif name in ("setSupport", "setMembraneSupport"):
            key = "supports" if name == "setSupport" else "membrane_supports"
            side, value = args
            if value == "":
                e.get(key, {}).pop(side, None)
                if key == "membrane_supports" and key in e and not e[key]:
                    del e[key]
            else:
                e.setdefault(key, {})[side] = value
                e[key] = {s: e[key][s] for s in SIDES if s in e[key]}
        elif name == "setHeld":
            side, comps = args
            if not comps:
                e.get("held", {}).pop(side, None)
            else:
                e.setdefault("held", {})[side] = ["clamped"] if "clamped" in comps else [c for c in COMPONENTS
                                                                                         if c in comps]
                e["held"] = {s: e["held"][s] for s in SIDES if s in e["held"]}
        elif name == "setTraction":
            if args[0] is None:
                e.pop("traction", None)
            else:
                e["traction"] = [_text(v, "pressure") for v in args[0]]
        elif name == "setPointForce":
            k, spec = args
            position = [f"{js_number(v)} {doc['geometry'].get('length_unit', 'm')}"
                        for v in vertex_position(doc, spec["i"], spec["j"])]
            force = (_text(spec["force"], "force") if e["type"] == "mechanics.plate2d"
                     else [_text(v, "force") for v in spec["force"]])
            forces = e.get("point_forces", [])
            if k == len(forces):
                forces.append(None)
            forces[k] = {"position": position, "force": force}
            e["point_forces"] = forces
        elif name == "removePointForce":
            del e["point_forces"][args[0]]
            if not e["point_forces"]:
                del e["point_forces"]
        else:
            raise AssertionError(f"no edit {name}")
    return doc


def vertex_position(doc, i, j):
    """Grid vertex (i, j) in the document's length unit, 12 significant digits (the kind's surface maps)."""
    e = _entry(doc)
    d = doc["geometry"]["domain"]
    nx, ny = doc["mesh"]["subdivision_count"]
    u = d["xmin"] + (d["xmax"] - d["xmin"]) * i / nx
    v = d["ymin"] + (d["ymax"] - d["ymin"]) * j / ny
    if e["type"] == "mechanics.plate2d":
        return [_r12(u), _r12(v)]
    s = e["surface"]
    if s["type"] == "plane":
        return [_r12(u), _r12(v), 0]
    r = _si(s["radius"], "length") / _UNITS["length"][doc["geometry"].get("length_unit", "m")]
    if s["type"] == "cylinder":
        return [_r12(u), _r12(r * math.sin(v / r)), _r12(r * math.cos(v / r))]
    return [_r12(r * math.sin(u / r) * math.cos(v / r)), _r12(r * math.sin(u / r) * math.sin(v / r)),
            _r12(r * math.cos(u / r))]


# ----------------------------------------------------------------------------- ECMAScript's number texts

def js_number(x) -> str:
    """Number::toString(x) of ECMAScript (ES2024, 6.1.6.1.20) from Python's shortest round-trip digits."""
    if isinstance(x, bool):
        raise TypeError(x)
    x = float(x)
    if x == 0:
        return "0"
    if x < 0:
        return "-" + js_number(-x)
    mantissa, _, exp = repr(x).partition("e")
    digits_part = mantissa.replace(".", "")
    point = mantissa.index(".") if "." in mantissa else len(mantissa)
    lead = len(digits_part) - len(digits_part.lstrip("0"))
    digits = digits_part.strip("0") or "0"
    n = point - lead + (int(exp) if exp else 0)          # x = 0.d1d2...dk x 10^n
    k = len(digits)
    if k <= n <= 21:
        return digits + "0" * (n - k)
    if 0 < n <= 21:
        return digits[:n] + "." + digits[n:]
    if -6 < n <= 0:
        return "0." + "0" * (-n) + digits
    e = n - 1
    return digits[0] + ("." + digits[1:] if k > 1 else "") + "e" + ("+" if e > 0 else "-") + str(abs(e))


def js_json(value, indent=0) -> str:
    """JSON.stringify(value, null, 2) written independently (the registered serializer, without the newline)."""
    pad, end = "  " * (indent + 1), "  " * indent
    if isinstance(value, dict):
        if not value:
            return "{}"
        return "{\n" + ",\n".join(f"{pad}{json.dumps(k, ensure_ascii=False)}: {js_json(v, indent + 1)}"
                                   for k, v in value.items()) + "\n" + end + "}"
    if isinstance(value, list):
        if not value:
            return "[]"
        return "[\n" + ",\n".join(pad + js_json(v, indent + 1) for v in value) + "\n" + end + "]"
    if value is True:
        return "true"
    if value is False:
        return "false"
    if value is None:
        return "null"
    if isinstance(value, (int, float)):
        return js_number(value)
    return json.dumps(value, ensure_ascii=False)


def document_text(doc) -> str:
    return js_json(doc) + "\n"


def js_precision(x, p=4) -> str:
    """Number.prototype.toPrecision(p) of ECMAScript (ties away from zero on the exact binary value)."""
    x = float(x)
    if x == 0:
        return "0" + ("." + "0" * (p - 1) if p > 1 else "")
    if x < 0:
        return "-" + js_precision(-x, p)
    d = Decimal(x)
    e = d.adjusted()
    q = d.scaleb(-e).quantize(Decimal(1).scaleb(-(p - 1)), rounding=ROUND_HALF_UP)
    if q >= 10:
        e += 1
        q = d.scaleb(-e).quantize(Decimal(1).scaleb(-(p - 1)), rounding=ROUND_HALF_UP)
    digits = str(q).replace(".", "")
    if e < -6 or e >= p:
        return digits[0] + ("." + digits[1:] if p > 1 else "") + "e" + ("+" if e >= 0 else "-") + str(abs(e))
    if e == p - 1:
        return digits
    if e >= 0:
        return digits[:e + 1] + "." + digits[e + 1:]
    return "0." + "0" * (-(e + 1)) + digits


# ----------------------------------------------------------------------------- the page's answers

def node_exe() -> str:
    found = shutil.which("node")
    assert found, "node is required: the page's modules answer these checks (as tests/simcase/*.cjs)"
    return found


def page(request: dict) -> dict:
    done = subprocess.run([node_exe(), str(RUNNER), (STATIC / "workspace-shell.mjs").as_uri()],
                          input=json.dumps(request), capture_output=True, text=True, encoding="utf-8")
    assert done.returncode == 0, done.stdout + done.stderr
    return json.loads(done.stdout)


# ----------------------------------------------------------------------------- routes and records

def done(client, doc, timeout=300):
    reply = client.post("/api/shell/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    end = time.monotonic() + timeout
    while (status := client.get(f"/api/shell/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() < end, "the run did not finish"
        time.sleep(0.05)
    return run_id, status


def f64(b):
    return np.frombuffer(base64.b64decode(b), dtype="<f8")


def f32(b):
    return np.frombuffer(base64.b64decode(b), dtype="<f4")


def u32(b):
    return np.frombuffer(base64.b64decode(b), dtype="<u4")


def record_arrays(record) -> dict:
    """The record's arrays as numpy: mesh, nodal (N, k) and per-triangle (T, k) fields, frames (T, 3, 3)."""
    n, t = record["mesh"]["node_count"], record["mesh"]["triangle_count"]
    out = {"node_coordinates": f64(record["mesh"]["nodes"]).reshape(n, record["mesh"]["dim"]),
           "triangles": u32(record["mesh"]["triangles"]).reshape(t, 3)}
    for name, s in record["nodal"].items():
        v = f32(s["values"])
        out[name] = v if not s["components"] else v.reshape(n, len(s["components"]))
    for name, s in record["triangle"].items():
        out[name] = f32(s["values"]).reshape(t, len(s["components"]))
    if record["frame"] is not None:
        out["frame_transform"] = f32(record["frame"]).reshape(t, 3, 3)
    return out
