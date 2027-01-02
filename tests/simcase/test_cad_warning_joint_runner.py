# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of cad_warning_joint_cases.json run on Studio's server and the CAD worker, with the corpus's expectations
unchanged.

WR: the import of a solid that fails only the kernel tests version 16 section 4.9 lists. The document records
acceptance with the import key ``"accept": "kernel_check"``; the listing (``step_list``) and the replay give the
tests, and every record of a run in which the body was accepted ends with ``accepted_bodies``. WR5, a volume
disagreement with no failed test, opens with the warning of section 4.10 (the import's ``volume_check``).

JS: two bonded quarter tubes (plane strain) through Studio's study run, built with the stage 6b structure runner's
document builder. A surface vertex belongs to the bodies of its triangles (``triangle_faces``, ``faces[].minus``);
the joint vertices are those at radius 12.5 mm. JS1's largest values per body and JS3's record are compared with the
records of main ``35c223929``, measured by the acceptance track on 2026-12-23 (``MAIN_35C223929`` below): the mesh to
the bit, the solve's values and fields within rounding (``ROUNDING``), since the linear algebra's kernel (OpenBLAS picks
one per processor) changes their last digits.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""
import hashlib
import json
import math
import re
from functools import cache
from pathlib import Path

import cad_worker
import numpy as np
import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_warning_joint_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
STAGE8 = HERE / "data" / "cad_step" / "stage8"
STUDY = "study99"

# Version 16 section 4.9: the tests an accepted solid may fail, matched by class, number and name.
LISTED = {("SmBrep", 0, "Bad Gap"), ("SmBrep", 1, "Bad Gap"), ("SmBrep", 2, "Bad Gap"), ("SmBrep", 3, "Bad Gap"),
          ("SmFace", 12, "Face->Vertex"), ("SmFace", 36, "Face Near missing Seam"),
          ("SmSurface", 5, "Bad Surf Pole Approximation"), ("SmSurfOfRevolution", 10, "Dist U"),
          ("SmBSplineCurve", 13, "Bad CurveCusp"), ("SmBSplineCurve", 14, "Bad CurveCusp"),
          ("SmBSplineCurve", 15, "Bad Repeated CPts")}
FAILED = re.compile(r"(\w+)::Test #(\d+) ([^:\n]+):")

# Main 35c223929 (tree 48439eb3a, worker of that tree), the same documents and mesh, 2026-12-23.
MAIN_35C223929 = {
    "JS1_max_von_mises_pa": {"body3": 416628511.6338742, "body6": 96432179.15835184},
    "JS3_digests": {"field": "c4702fe0e3829cee5f5e339500ee16e761702b2f09e3c1ac5d23c28f42d2e2fb",
                    "values": "9d36f29dfd19f17040085d1f6c7e69ca38c7f81b22f61249836ba611d5ecec4a",
                    "surface": "b0d7fbdebd96f775fd33526556f28e6871c1d8593059c6128474ed1e60b8383a",
                    "mesh": "0ddd6e97d547c44661f4740b13585182b59f98897842bfc88471296373b54f2e"},
    "JS3_analysis_adapter": 2,
}
#: JS3's record as numbers (the mesh's digest, the solve's values and summarized fields), main 35c223929's
JS3_COMPARABLE = json.loads((HERE / "cad_warning_joint_js3_record.json").read_text(encoding="utf-8"))


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


# ---- WR: the warned import ---------------------------------------------------------------------

def fixture_of(cid):
    return CASES[cid]["fixture"].split(":")[0].strip()


@cache
def listed(name):
    from simcase.studio import cad_replay
    text = (STAGE8 / name).read_text(encoding="utf-8")
    reply = cad_replay.step_list(name, text)
    assert reply["ok"], reply
    (solid,) = reply["solids"]
    return text, solid


def document(name, accept):
    from simcase.studio import cad_replay
    text, solid = listed(name)
    sha, size = cad_replay.text_digest(text)
    command = {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"],
               "occurrence": solid["occurrence"]}
    if accept:
        command["accept"] = "kernel_check"
    return {"format": "openphysics-cad", "version": 16, "name": "Warned import", "unit": "mm", "next_id": 10,
            "files": [{"id": "file1", "name": name, "sha256": sha, "bytes": size, "text": text}],
            "workplanes": [], "commands": [command], "materials": [], "bodies": [], "interfaces": [],
            "conditions": [], "studies": []}


@cache
def replayed(name, accept):
    from simcase.studio import cad_replay
    return cad_replay.replay(document(name, accept))


def named(message):
    return {(c, int(n), label.strip()) for c, n, label in FAILED.findall(message)}


def keyed(tests):
    return {(t["class"], t["number"], t["label"].split(":")[0].strip()) for t in tests}


def refused_invalid(reply):
    assert reply["ok"] is False and reply["code"] == "CAD_IMPORT", reply
    assert reply["params"]["reason"] == "invalid", reply["params"]
    return named(reply["params"]["message"])


def runs_of(name, reply):
    """The accepted box's records: a steady heat run and a structural study run of the same document."""
    from simcase.studio import cad_heat, cad_study
    refs = [f["reference"] for f in reply["bodies"][0]["face_table"] if f["reference"]][:2]
    doc = dict(document(name, True), next_id=20,
               materials=[{"id": "mat11", "name": "Steel", "thermal_conductivity": 50.0, "density": 7800.0,
                           "specific_heat": 460.0, "young_modulus": 2e11, "poisson_ratio": 0.3,
                           "thermal_expansion": 1.2e-5}],
               bodies=[{"body": "body3", "material": "mat11"}])
    heat = dict(doc, conditions=[
        {"id": "bc12", "kind": "fixed_temperature", "kelvin": 300, "faces": [refs[0]], "unresolved": []},
        {"id": "bc13", "kind": "fixed_temperature", "kelvin": 400, "faces": [refs[1]], "unresolved": []}])
    structural = dict(doc, conditions=[
        {"id": "bc12", "kind": "fixed", "faces": [refs[0]], "unresolved": []},
        {"id": "bc13", "kind": "pressure", "pa": 1e6, "faces": [refs[1]], "unresolved": []}],
        studies=[{"id": STUDY, "name": "Study", "kind": "structural"}])
    out = {}
    for kind, got in (("heat", cad_heat.run(heat, h_mm=3, jobs=Jobs())),
                      ("structural", cad_study.run(structural, STUDY, 3, None, jobs=Jobs()))):
        assert "record" in got, {k: got.get(k) for k in ("code", "params", "refused")}
        out[kind] = got["record"]
    return out


def wr1():
    case = CASES["WR1"]
    name = fixture_of("WR1")
    _, solid = listed(name)
    assert solid["closed"] is case["expect"]["closed"], solid
    assert solid["acceptable"], solid
    failed = refused_invalid(replayed(name, False))        # the tests the kernel names, read without the key
    reply = replayed(name, True)
    assert reply["ok"] is case["expect"]["opens"], reply
    (body,) = reply["bodies"]
    # the warning names every failed kernel test, in the import reply and in the record of every run
    assert keyed(body["accepted"]) == failed and failed <= LISTED, (body["accepted"], failed)
    assert body["accepted"] == solid["acceptable"]["tests"]
    want = case["expect"]["volume_mm3"]
    assert math.isclose(body["measure"]["volume"], want["value"], rel_tol=want["rel"]), body["measure"]
    for kind, record in runs_of(name, reply).items():
        assert list(record)[-1] == "accepted_bodies", (kind, list(record))
        assert record["accepted_bodies"] == [{"body": "body3", "tests": body["accepted"]}], (kind, record)
    return {"tests": sorted(failed), "volume_mm3": body["measure"]["volume"]}


def wr2():
    name = fixture_of("WR2")
    failed = refused_invalid(replayed(name, False))
    assert failed and failed == keyed(listed(name)[1]["acceptable"]["tests"]), failed
    return {"tests": sorted(failed)}


def wr_still_refused(cid):
    name = fixture_of(cid)
    plain, accepted = refused_invalid(replayed(name, False)), refused_invalid(replayed(name, True))
    assert plain and plain == accepted, (plain, accepted)
    assert listed(name)[1]["acceptable"] is None, listed(name)[1]
    return {"tests": sorted(plain), "outside_the_list": sorted(plain - LISTED),
            "volume_check": listed(name)[1].get("volume_check")}


def wr3():
    got = wr_still_refused("WR3")
    assert got["outside_the_list"], got                   # a test the contract does not list
    return got


def wr4():
    return wr_still_refused("WR4")


def wr5():
    """Opens with and without the key, accepts nothing, and warns through the import's volume check (4.10)."""
    e = CASES["WR5"]["expect"]
    name = fixture_of("WR5")
    got = {}
    for accept in (False, True):
        reply = replayed(name, accept)
        assert reply["ok"] is e["opens"] and (reply["ok"] or not e["refused"]), reply
        (body,) = reply["bodies"]
        assert "accepted" not in body, body                   # "accepted": "none"
        check = body["import"]["volume_check"]
        assert check["exceeds"] is True and check["ratio"] > 1, check
        got["accept" if accept else "plain"] = {"volume_mm3": body["measure"]["volume"], "volume_check": check}
    assert listed(name)[1]["volume_check"]["exceeds"] is True, listed(name)[1]   # warned before importing too
    return got


# ---- JS: joint stress of bonded bodies ---------------------------------------------------------

H_MM = math.sqrt(15**2 + 15**2 + 4**2) / 20                  # diagonal / 20
TOL_MM = 1.05 * (2 * math.pi * 10 / 16) ** 2 / (8 * 10)       # 16 pieces on the bore


def ring(sid, rid, body, a, b):
    """A quarter tube: the rectangle x a..b, y 0..4 revolved 90 degrees about y."""
    pts = [("a", [a + 0.3, -0.2]), ("b", [b + 0.4, 0.3]), ("c", [b - 0.2, 4.4]), ("d", [a - 0.3, 3.7])]
    lines = [("bottom", "a", "b"), ("outer", "b", "c"), ("top", "c", "d"), ("inner", "d", "a")]
    cons = [("x0", "coordinate", {"point": "a", "axis": "x", "value": a}),
            ("y0", "coordinate", {"point": "a", "axis": "y", "value": 0}),
            ("h", "horizontal", {"line": "bottom"}), ("v", "vertical", {"line": "outer"}),
            ("t", "horizontal", {"line": "top"}), ("i", "vertical", {"line": "inner"}),
            ("w", "length", {"line": "bottom", "value": b - a}), ("l", "length", {"line": "outer", "value": 4})]
    q = sid + "-"
    sketch = {"op": "sketch", "id": sid, "plane": "XY", "points": [{"id": q + i, "xy": xy} for i, xy in pts],
              "lines": [{"id": q + i, "start": q + s, "end": q + e} for i, s, e in lines], "arcs": [],
              "circles": [],
              "constraints": [dict(id=q + i, kind=k, **{n: (q + v if n in ("point", "line") else v)
                                                       for n, v in vals.items()}) for i, k, vals in cons]}
    revolve = {"op": "revolve", "id": rid, "sketch": sid, "body": body, "operation": "new", "axis": "y",
               "angle": 90, "flip": False}
    return [sketch, revolve]


@cache
def tubes(two, order):
    """Studio's record of the tubes (JS1, JS2) or of the inner tube alone (JS3)."""
    import test_cad_structure_runner as S
    from simcase.studio import cad_study
    commands = ring("sketch1", "revolve2", "body3", 10.0, 12.5)
    if two:
        commands += ring("sketch4", "revolve5", "body6", 12.5, 15.0)
    fixture = {"format": "openphysics-cad", "version": 5, "name": "Two tubes", "unit": "mm",
               "next_id": 7 if two else 4, "workplanes": [], "commands": commands, "conditions": []}
    S.CORPUS["fixtures"]["warning_joint_tubes"] = fixture
    try:
        model = S.Model({"start": "warning_joint_tubes"})
    finally:
        del S.CORPUS["fixtures"]["warning_joint_tubes"]
    t = CORPUS["exact"]["two_tubes"]
    bodies = [("body3", "revolve2/sketch1", t["young_modulus_pa"][0])]
    if two:
        bodies.append(("body6", "revolve5/sketch4", t["young_modulus_pa"][1]))
    for body, _, e in bodies:
        model.set_material({"body": body, "thermal_conductivity": 10.0, "density": 2000.0, "specific_heat": 500.0,
                            "young_modulus": e, "poisson_ratio": t["poisson_ratio"], "thermal_expansion": 1.2e-05})
    for face in ("start", "end", "side/bottom", "side/top"):
        model.set_condition({"kind": "symmetry", "faces": [
            f"{b}/{p}/" + face.replace("side/", "side/" + p.split("/")[1] + "-") for b, p, _ in bodies]})
    model.set_condition({"kind": "pressure", "faces": ["body3/revolve2/sketch1/side/sketch1-inner"],
                         "pa": t["inner_pressure_pa"]})
    doc = model.document({"kind": "structural", **({"element_order": 2} if order == 2 else {})})
    if order == 2:
        doc["version"] = 16                                  # element_order is a version 16 key
    reply = cad_study.run(doc, STUDY, H_MM, TOL_MM, jobs=Jobs())
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
    return reply["record"]


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def adapter(record):
    return record.get("analysis_adapter", (record.get("versions") or {}).get("analysis_adapter"))


def joint(record):
    """Von Mises (MPa) at each joint position, per body."""
    import test_cad_structure_runner as S
    s = record["surface"]
    xyz = S.arr(s["positions"], "<f4", 3).astype(float) + np.asarray(s["origin_m"])
    tri = S.arr(s["indices"], "<u4", 3).astype(np.int64)
    tface = S.arr(s["triangle_faces"], "<u4").astype(np.int64)
    face_body = {f["id"]: f["minus"][0] for f in s["faces"]}
    vm = S.arr(s["von_mises"], "<f4").astype(float) / 1e6
    owner = {}
    for t, f in zip(tri, tface):
        for v in t:
            owner.setdefault(int(v), set()).add(face_body[int(f)])
    r_mm = np.hypot(xyz[:, 0], xyz[:, 2]) * 1e3
    at = [v for v in range(len(vm)) if abs(r_mm[v] - 12.5) < 1e-3]      # float32 positions
    per = {}
    for v in at:
        assert len(owner[v]) == 1, ("a surface vertex of two bodies", v, owner[v])
        (b,) = owner[v]
        per.setdefault(b, {})[tuple(np.round(xyz[v] * 1e9).astype(np.int64))] = vm[v]
    return per


#: the solve's values and fields against a stored record: the same document and mesh solved with OpenBLAS's kernels for
#: SkylakeX, Haswell, Zen and Nehalem (OPENBLAS_CORETYPE) differ by at most 3.3e-13 of a field's largest value
#: (principal stress, JS1) and 5e-14 of a value, and force_balance_n by about 1e-15 of the loads; rounding in a solve
#: of a stiffness of condition near 1e6 is about 1e-10 (condition times 2.2e-16), which the gate takes
ROUNDING = 1e-10
#: the surface's 32-bit arrays: eight units in their last place
ROUNDING_F32 = 1e-6
AT = 8                      # each array's values at eight indices spread over it


def _floats(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from _floats(v, f"{path}/{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _floats(v, f"{path}/{i}")
    elif isinstance(x, float):
        yield path, x


def _summary(a):
    a = np.asarray(a, float)
    idx = np.linspace(0, len(a) - 1, AT).astype(int) if len(a) else []
    return {"max_abs": float(np.abs(a).max()) if len(a) else 0.0, "l2": float(np.linalg.norm(a)),
            "sum": float(a.sum()), "at": [[int(i), float(a[i])] for i in idx]}


def comparable(record):
    """What the solve gives, as numbers that can be compared within rounding: every float of values and of the
    surface, and the solved arrays of the field and the surface summarized (largest magnitude, norm, sum and the values
    at eight indices); the mesh's own arrays are left out (the mesh is compared to the bit)."""
    import base64
    arrays = {}
    for part, dtype, skip in (("field", "<f8", {"nodes_m"}), ("surface", "<f4", {"positions"})):
        for k, v in record[part].items():
            if k in skip or not isinstance(v, str) or len(v) <= 64:
                continue
            raw = base64.b64decode(v)
            if len(raw) % np.dtype(dtype).itemsize or k in ("tetrahedra", "regions", "indices", "triangle_faces"):
                continue
            arrays[f"{part}/{k}"] = _summary(np.frombuffer(raw, dtype))
    return {"values": dict(_floats(record["values"])), "surface": dict(_floats(record["surface"])), "arrays": arrays}


def same_as(got, want):
    """Each number of ``want`` matched in ``got`` within rounding: a value within ROUNDING of itself (the loads,
    reactions and force balance within ROUNDING of the largest load or reaction, their scale), an array's summary
    within ROUNDING (field) or ROUNDING_F32 (surface) of the array's largest magnitude. Returns the worst ratio of a
    difference to its gate."""
    worst = (0.0, "")
    forces = [abs(v) for p, v in want["values"].items() if p.startswith(("/loads_n", "/reactions_n"))]
    force_scale = max(forces, default=0.0)

    def check(label, g, w, gate):
        nonlocal worst
        assert g is not None, (label, "missing")
        ratio = abs(g - w) / gate if gate > 0 else (0.0 if g == w else math.inf)
        assert ratio <= 1.0, (label, g, w, gate)
        worst = max(worst, (ratio, label))

    for p, w in want["values"].items():
        scale = force_scale if p.startswith(("/loads_n", "/reactions_n", "/force_balance_n")) else abs(w)
        check(f"values{p}", got["values"].get(p), w, ROUNDING * scale)
    for p, w in want["surface"].items():
        check(f"surface{p}", got["surface"].get(p), w, ROUNDING * abs(w))
    for name, s in want["arrays"].items():
        g = got["arrays"].get(name)
        assert g is not None, (name, "missing")
        tol = (ROUNDING_F32 if name.startswith("surface/") else ROUNDING) * s["max_abs"]
        n = max(1, len(s["at"]))
        for key in ("max_abs", "l2", "sum"):
            factor = {"max_abs": 1, "l2": math.sqrt(n), "sum": n}[key]
            check(f"{name} {key}", g[key], s[key], tol * factor)
        for (i, w), (j, v) in zip(s["at"], g["at"]):
            assert i == j, (name, i, j)
            check(f"{name}[{i}]", v, w, tol)
    return f"{worst[0]:.2e} of its gate ({worst[1]})"

def js_two(cid, order):
    e = CASES[cid]["expect"]
    record = tubes(True, order)
    per = joint(record)
    assert sorted(per) == ["body3", "body6"], sorted(per)
    inner, outer = per["body3"], per["body6"]
    # a value per body at every joint vertex
    assert inner and set(inner) == set(outer), (len(inner), len(outer), len(set(inner) ^ set(outer)))
    got = {"positions": len(inner), "inner_mean_mpa": float(np.mean(list(inner.values()))),
           "outer_mean_mpa": float(np.mean(list(outer.values()))),
           "smallest_inner_minus_outer_mpa": min(inner[k] - outer[k] for k in inner),
           "analysis_adapter": adapter(record)}
    lo, hi = e["inner_mean_mpa"]
    assert lo <= got["inner_mean_mpa"] <= hi, got
    lo, hi = e["outer_mean_mpa"]
    assert lo <= got["outer_mean_mpa"] <= hi, got
    assert got["smallest_inner_minus_outer_mpa"] > 0, got      # inner above outer at every joint vertex
    return got, record


def js1():
    got, record = js_two("JS1", 1)
    largest = {b: v["max_von_mises_pa"] for b, v in record["values"]["bodies"].items()}
    want = MAIN_35C223929["JS1_max_von_mises_pa"]
    assert sorted(largest) == sorted(want), largest
    for b, w in want.items():
        assert abs(largest[b] - w) <= ROUNDING * abs(w), (b, largest[b], w)
    return got


def js2():
    return js_two("JS2", 2)[0]


def js3():
    record = tubes(False, 1)
    assert digest(record["mesh"]) == MAIN_35C223929["JS3_digests"]["mesh"], digest(record["mesh"])
    worst = same_as(comparable(record), JS3_COMPARABLE)
    assert adapter(record) == MAIN_35C223929["JS3_analysis_adapter"], adapter(record)
    return {"mesh": "equal to main 35c223929 to the bit", "solve": f"within rounding, worst {worst}",
            "analysis_adapter": adapter(record)}


def js4():
    got = {"JS1": adapter(tubes(True, 1)), "JS3": adapter(tubes(False, 1))}
    assert got == {"JS1": 3, "JS3": MAIN_35C223929["JS3_analysis_adapter"]}, got
    return got


RUN = {"WR1": wr1, "WR2": wr2, "WR3": wr3, "WR4": wr4, "WR5": wr5, "JS1": js1, "JS2": js2, "JS3": js3, "JS4": js4}


def test_every_case_has_a_run():
    assert sorted(RUN) == sorted(CASES)


@pytest.mark.parametrize("cid", sorted(RUN))
def test_case(native, cid):
    print(cid, json.dumps(RUN[cid](), sort_keys=True, default=str))
