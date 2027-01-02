# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the listed-split corpus (cad_listed_split_cases.json): each case, one ``test_case[<ID>]``, run through
Studio's study runs (simcase.studio.cad_study.run) and judged against closed forms, a run of one block alone, the
independent solver's values stored in the corpus (cad_structure_reference.py) and digests of main's records.

A case's document is its fixture upgraded by Studio's reader to the current version, then given the keys the corpus's
steps set. Every value a case judges is printed, so a case that does not pass reports what it measured.

Tests need the CAD worker and the compiled mesher; without them they are skipped, and a skip is not a pass. Cases the
corpus lists as registered are run only with ``OPENPHYSICS_LISTED_SPLIT_RUN_REGISTERED=1``."""
import base64
import copy
import hashlib
import json
import os
import sys
from pathlib import Path

import cad_worker
import numpy as np
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
CORPUS = json.loads((HERE / "cad_listed_split_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
RUN = sorted((cid for cid, c in CASES.items()
              if c["status"] == "wired" or os.environ.get("OPENPHYSICS_LISTED_SPLIT_RUN_REGISTERED") == "1"),
             key=lambda cid: int(cid[2:]))
STUDY = "study99"
ROUNDING_REL = 1e-10        # what separates BLAS kernels on these runs (the warning-joint comparisons: 3.3e-13)
PLANE_TOL_M = 1e-9          # a vertex on a plane of the model, in metres
EDGE_PAIRS = ((0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3))


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def current(doc):
    """A fixture as the current version: Studio's upgrade, then the keys of version 10 on, in their order."""
    from simcase.studio import cad_heat
    if doc.get("version", 0) <= 6:
        doc6, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(doc))
        assert refusal is None, refusal
        doc = cad_heat.upgrade_v6(doc6)
    else:
        doc = dict(copy.deepcopy(doc), version=17)
    tail = ("materials", "bodies", "interfaces", "conditions", "studies")
    out = {k: v for k, v in doc.items() if k not in tail}
    for k in tail:
        out[k] = copy.deepcopy(doc.get(k, []))
    return out


class Model:
    def __init__(self):
        self.doc = None

    def start(self, fixture):
        self.doc = current(copy.deepcopy(CORPUS["fixtures"][fixture]))

    def set_material(self, step):
        mid = f"mat9{len(self.doc['materials']) + 1}"
        keys = ("thermal_conductivity", "density", "young_modulus", "poisson_ratio")
        given = dict({"thermal_conductivity": 10.0}, **{k: step[k] for k in keys[1:]})
        extra = {k: step[k] for k in ("thermal_expansion",) if k in step}
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}", **{k: given[k] for k in keys}, **extra))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append({"body": step["body"], "material": mid})

    def set_condition(self, step):
        cid = f"bc9{len(self.doc['conditions']) + 1}"
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        self.doc["conditions"].append(dict(id=cid, kind=step["kind"], **values, faces=list(step["faces"]),
                                           unresolved=[]))

    def set_interface(self, step):
        self.doc["interfaces"] = [i for i in self.doc["interfaces"] if sorted(i["bodies"]) != sorted(step["bodies"])]
        if step["state"] != "bonded":
            self.doc["interfaces"].append({"bodies": list(step["bodies"]), "state": step["state"]})

    def reply(self, study, h_mm):
        from simcase.studio import cad_heat, cad_study
        doc = copy.deepcopy(self.doc)
        if study["kind"] == "steady_heat":     # the steady heat route of version 6 (no study), at the study's order
            doc["studies"] = []
            order = study.get("element_order", 1)
            return cad_heat.run(doc, h_mm, jobs=Jobs(), **({"element_order": order} if order != 1 else {})), doc
        doc["studies"] = [dict(id=STUDY, name="Study", **copy.deepcopy(study))]
        return cad_study.run(doc, STUDY, h_mm, None, jobs=Jobs()), doc


def arr(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def digest(record):
    """sha256 of the record's field and values as canonical JSON: what must not change, bit for bit."""
    text = json.dumps({"field": record["field"], "values": record["values"]}, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


class Record:
    def __init__(self, reply, doc):
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
        self.record = record = reply["record"]
        self.doc = doc
        f = record["field"]
        self.nodes = arr(f["nodes_m"], "<f8", 3)
        self.tets = arr(f["tetrahedra"], "<u4", 4).astype(np.int64)
        self.regions = arr(f["regions"], "<u4").astype(np.int64)
        self.names = f["region_names"]
        self.values = record["values"]
        self.modes = self.values.get("modes")
        self.f = [m["frequency_hz"] for m in self.modes] if self.modes else None
        self.u = arr(f["displacement_m"], "<f8", 3) if "displacement_m" in f else None
        self.t = arr(f["temperature_k"], "<f8") if "temperature_k" in f else None
        self.von_mises = arr(f["von_mises_pa"], "<f8") if "von_mises_pa" in f else None
        self.edges = arr(f["quadratic_edges"], "<u4", 2).astype(np.int64) if "quadratic_edges" in f else None

    def energy(self, body=None):
        bodies = self.values["bodies"]
        return float(bodies[body]["strain_energy_j"]) if body else float(sum(b["strain_energy_j"]
                                                                              for b in bodies.values()))

    def umax(self):
        return float(np.linalg.norm(self.u, axis=1).max())

    def body_nodes(self, body):
        return np.unique(self.tets[self.regions == self.names.index(body)])

    def _edge_nodes(self):
        """{(a, b) vertex pair, a < b: its edge node} at order 2."""
        e = np.sort(self.edges, axis=1)
        return {(int(a), int(b)): len(self.nodes) + i for i, (a, b) in enumerate(e.tolist())}

    def volume_mean(self, values, body):
        """The volume mean of a nodal field over a body's tetrahedra, exact at order 1 and 2 (straight elements):
        a linear tetrahedron's mean is its corners' mean; a ten-node one's is -1/20 of each corner and 1/5 of each
        edge node."""
        tets = self.tets[self.regions == self.names.index(body)]
        p = self.nodes[tets]
        vol = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6
        if self.edges is None:
            per = values[tets].mean(axis=1)
        else:
            lookup = self._edge_nodes()
            mids = np.array([[lookup[(min(t[i], t[j]), max(t[i], t[j]))] for i, j in EDGE_PAIRS]
                             for t in tets.tolist()])
            per = -0.05 * values[tets].sum(axis=1) + 0.2 * values[mids].sum(axis=1)
        return float((vol * per).sum() / vol.sum())

    def plane_faces(self, body, axis, at_m):
        """The faces (K, 3) of a body's tetrahedra lying on the plane x_axis = at_m, one per place."""
        tets = self.tets[self.regions == self.names.index(body)]
        faces = np.concatenate([tets[:, [0, 1, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 3]], tets[:, [1, 2, 3]]])
        faces = faces[np.all(np.abs(self.nodes[faces][..., axis] - at_m) <= PLANE_TOL_M, axis=1)]
        return faces[np.unique(np.sort(faces, axis=1), axis=0, return_index=True)[1]]

    def face_mean(self, values, body, axis, at_m):
        """The area mean of a nodal field over the faces of a body's tetrahedra lying on the plane x_axis = at_m,
        exact at order 1 and 2 (a flat six-node triangle's mean is its midsides' mean)."""
        tets = self.tets[self.regions == self.names.index(body)]
        faces = np.concatenate([tets[:, [0, 1, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 3]], tets[:, [1, 2, 3]]])
        faces = faces[np.all(np.abs(self.nodes[faces][..., axis] - at_m) <= PLANE_TOL_M, axis=1)]
        faces = faces[np.unique(np.sort(faces, axis=1), axis=0, return_index=True)[1]]
        p = self.nodes[faces]
        area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        if self.edges is None:
            per = values[faces].mean(axis=1)
        else:
            lookup = self._edge_nodes()
            mids = np.array([[lookup[(min(f[i], f[j]), max(f[i], f[j]))] for i, j in ((0, 1), (1, 2), (0, 2))]
                             for f in faces.tolist()])
            per = values[mids].mean(axis=1)
        return float((area * per).sum() / area.sum()), len(faces)


def check(rec, e, results, label):
    failed = []

    def judge(name, ok, text):
        print(f"  [{'passed' if ok else 'FAILED'}] {label} {name}: {text}")
        if not ok:
            failed.append(f"{label} {name}: {text}")

    for key, want in e.items():
        if key == "energy_as_run":
            for body in want["bodies"]:
                other = results[want["run"]]
                a, b = rec.energy(body), other.energy()
                judge(f"energy of {body}", abs(a / b - 1) <= want["tol"]["rel"],
                      f"{a!r} J against {b!r} J of {want['run']}, relative {abs(a / b - 1):.3e} (gate "
                      f"{want['tol']['rel']})")
        elif key == "energy_reference":
            for body in want["bodies"]:
                a = rec.energy(body)
                judge(f"energy of {body} against the reference", abs(a / want["value"] - 1) <= want["tol"]["rel"],
                      f"{a!r} J against {want['value']!r} J, relative {abs(a / want['value'] - 1):.3e} (gate "
                      f"{want['tol']['rel']})")
        elif key == "zero_on":
            nodes = rec.body_nodes(want["body"])
            umax = float(np.linalg.norm(rec.u, axis=1).max())
            on = float(np.linalg.norm(rec.u[nodes], axis=1).max())
            judge(f"displacement of {want['body']}", on <= want["tol_of_max"] * umax,
                  f"largest |u| on its {len(nodes)} vertices {on:.3e} m, of the model {umax:.3e} m (gate "
                  f"{want['tol_of_max']} of it)")
            w, total = rec.energy(want["body"]), rec.energy()
            judge(f"strain energy of {want['body']}", w <= want["energy_tol_of_total"] * total,
                  f"{w:.3e} J of {total:.3e} J (gate {want['energy_tol_of_total']} of it)")
        elif key == "pairs_of":
            single = results[want["run"]].f
            for i in range(want["count"]):
                for k in (2 * i, 2 * i + 1):
                    err = abs(rec.f[k] / single[i] - 1)
                    judge(f"mode {k + 1}", err <= want["tol"]["rel"],
                          f"{rec.f[k]!r} Hz against mode {i + 1} of {want['run']} {single[i]!r} Hz, relative "
                          f"{err:.3e} (gate {want['tol']['rel']})")
        elif key == "same_as_parts":
            for body, run in want["parts"].items():
                for name, ok, text in same_as_part(rec, results[run], body, want["tol_rel"]):
                    judge(f"{body} {name} as {run}", ok, text)
        elif key == "union_of":
            parts = [results[r] for r in want["runs"]]
            theirs = sorted(f for p in parts for f in p.f)
            worst = max(m["relative_rounding"] for r in [rec, *parts] for m in r.modes)
            gate = max(want["tol_rel"], want["rounding_factor"] * worst)
            for k, (a, b) in enumerate(zip(rec.f, theirs, strict=True)):
                judge(f"mode {k + 1}", abs(a / b - 1) <= gate,
                      f"{a!r} Hz against {b!r} Hz of {' and '.join(want['runs'])} together, relative "
                      f"{abs(a / b - 1):.3e} (gate {gate:.1e})")
        elif key == "corner_triangle":
            # the defect's trigger: a triangle of the pair's shared face whose three nodes all lie on the third body
            third = set(rec.body_nodes(want["third"]).tolist())
            for body in want["bodies"]:
                faces = rec.plane_faces(body, want["axis"], want["at_mm"] * 1e-3)
                p = rec.nodes[faces]
                area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
                on = np.array([all(int(n) in third for n in f) for f in faces], dtype=bool)
                share = float(area[on].sum() / area.sum()) if len(faces) else 0.0
                judge(f"corner triangle of {body}", bool(on.any()),
                      f"{int(on.sum())} of its {len(faces)} faces on the plane have all three nodes on "
                      f"{want['third']} ({share:.1%} of the face's area; at least one wanted)")
        elif key == "separated_coarse":
            # the share of the pair's face on triangles the heat's mesh (the whole model's, from the run named) leaves
            # whole, measured here: the warning must be given exactly when it is above the threshold, with that share
            mesh = results[want["mesh_of"]]
            a, b = want["pair"]
            faces = mesh.plane_faces(a, want["axis"], want["at_mm"] * 1e-3)
            theirs = set(mesh.body_nodes(b).tolist())
            p = mesh.nodes[faces]
            area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
            whole = np.array([all(int(n) in theirs for n in f) for f in faces], dtype=bool)
            share = float(area[whole].sum() / area.sum())
            given = [w for w in rec.values.get("warnings", []) + rec.values.get("heat", {}).get("warnings", [])
                     if w["code"] == "W-SEPARATED-COARSE" and w.get("params", {}).get("pair") == want["tag"]]
            judge("share regime", (share > want["above"]) == want["share_above"],
                  f"{int(whole.sum())} of {len(faces)} faces of {a} on the pair's plane whole, {share:.4%} of its area "
                  f"(wanted {'above' if want['share_above'] else 'at most'} {want['above']:.0%}; mesh of "
                  f"{want['mesh_of']})")
            ok = (len(given) == 1) == (share > want["above"])
            if given and ok:
                got = float(given[0]["params"]["share"])
                ok = abs(got - share) <= 1e-9
                text = f"given once for {want['tag']}, params.share {got!r} against {share!r} measured (gate 1e-9)"
            else:
                text = (f"{len(given)} W-SEPARATED-COARSE for {want['tag']} given, the share {share:.4%} "
                        f"{'above' if share > want['above'] else 'at most'} {want['above']:.0%}: wanted "
                        f"{'one' if share > want['above'] else 'none'}")
            judge("W-SEPARATED-COARSE", ok, text)
        elif key == "heat_as_run":
            mine = rec.values["heat"]["conditions_w"] if "heat" in rec.values else rec.values["conditions_w"]
            other = results[want["run"]].values
            theirs = other["heat"]["conditions_w"] if "heat" in other else other["conditions_w"]
            for cid, w in theirs.items():
                off = abs(mine[cid] - w)
                judge(f"heat rate {cid} as {want['run']}", off <= want["tol_rel"] * abs(w),
                      f"{mine[cid]!r} W against {w!r} W (gate {want['tol_rel']} of it)")
        elif key == "mean_difference":
            a, b = want["bodies"]
            ta, tb = rec.volume_mean(rec.t, a), rec.volume_mean(rec.t, b)
            d = ta - tb
            err = abs(d / want["value"] - 1)
            judge(f"mean temperature of {a} minus {b}", err <= want["tol"]["rel"],
                  f"{ta!r} K - {tb!r} K = {d!r} K against {want['value']!r} K, relative {err:.3e} (gate "
                  f"{want['tol']['rel']})")
        elif key == "opening":
            a, b = want["bodies"]
            at = want["at_mm"] * 1e-3
            ma, na = rec.face_mean(rec.u[:, want["axis"]], a, want["axis"], at)
            mb, nb = rec.face_mean(rec.u[:, want["axis"]], b, want["axis"], at)
            d = mb - ma
            faces = f"{na} and {nb} faces"
            if "rel" in want["tol"]:
                err = abs(d / want["value"] - 1)
                judge(f"opening of {a} and {b}", err <= want["tol"]["rel"],
                      f"{b}'s mean {mb!r} m - {a}'s {ma!r} m = {d!r} m ({faces}) against {want['value']!r} m, "
                      f"relative {err:.3e} (gate {want['tol']['rel']})")
            else:
                gate = want["tol"]["of_umax"] * rec.umax()
                judge(f"opening of {a} and {b}", abs(d) <= gate and na == nb,
                      f"{b}'s mean {mb!r} m - {a}'s {ma!r} m = {d!r} m ({faces}), gate {gate:.3e} m "
                      f"({want['tol']['of_umax']} of the largest |u|)")
        elif key == "energy_total":
            a, value = rec.energy(), want["value"]
            err = abs(a / value - 1)
            judge("strain energy of the model against the reference", err <= want["tol"]["rel"],
                  f"{a!r} J against {value!r} J, relative {err:.3e} (gate {want['tol']['rel']})")
        elif key == "frequencies":
            for k, value in enumerate(want["values"]):
                err = abs(rec.f[k] / value - 1)
                judge(f"mode {k + 1} against the reference", err <= want["tol"]["rel"],
                      f"{rec.f[k]!r} Hz against {value!r} Hz, relative {err:.3e} (gate {want['tol']['rel']})")
        elif key == "as_main":
            # main's values at rounding on any machine; bit for bit (the digest) where asked, on the machine and
            # BLAS kernel the digests were taken on
            for body, value in want["energies"].items():
                a = rec.energy(body)
                judge(f"strain energy of {body} as main's", abs(a / value - 1) <= ROUNDING_REL,
                      f"{a!r} J against {value!r} J, relative {abs(a / value - 1):.3e} (gate {ROUNDING_REL})")
            judge("largest |u| as main's", abs(rec.umax() / want["umax_m"] - 1) <= ROUNDING_REL,
                  f"{rec.umax()!r} m against {want['umax_m']!r} m (gate {ROUNDING_REL})")
            if os.environ.get("OPENPHYSICS_LISTED_SPLIT_DIGEST") == "1":
                got = digest(rec.record)
                judge("digest", got == want["digest"], f"{got} (want {want['digest']}, main's record)")
        else:
            raise AssertionError(key)
    return failed


def _keys(rec, nodes):
    return [tuple(np.round(rec.nodes[n] * 1e9).astype(np.int64)) for n in nodes]


def same_as_part(rec, part, body, tol):
    """Body by body, the listed run against the run listing that body alone: (name, ok, text) per quantity."""
    out = []
    mine = rec.tets[rec.regions == rec.names.index(body)]
    theirs = part.tets[part.regions == part.names.index(body)]
    out.append(("tetrahedra", len(mine) == len(theirs), f"{len(mine)} against {len(theirs)}"))
    # displacement at the vertices, matched by place (each record numbers its own nodes)
    nodes = np.unique(mine)
    at = dict(zip(_keys(part, np.unique(theirs)), np.unique(theirs)))
    keys = _keys(rec, nodes)
    missing = sum(k not in at for k in keys)
    out.append(("vertices", missing == 0, f"{len(nodes)} vertices, {missing} without a vertex at their place"))
    if missing:
        return out
    ours, other = rec.u[nodes], part.u[[at[k] for k in keys]]
    # at order 2, the edge nodes, matched by the places of their two vertices
    if rec.edges is not None:
        def edge_map(r, tets):
            vs = set(np.unique(tets).tolist())
            return {frozenset(_keys(r, e)): len(r.nodes) + i for i, e in enumerate(r.edges.tolist())
                    if e[0] in vs and e[1] in vs}
        em, et = edge_map(rec, mine), edge_map(part, theirs)
        common = [k for k in em if k in et]
        out.append(("edge nodes", len(common) == len(em) == len(et), f"{len(em)} and {len(et)}, {len(common)} alike"))
        ours = np.vstack([ours, rec.u[[em[k] for k in common]]])
        other = np.vstack([other, part.u[[et[k] for k in common]]])
    scale = float(np.linalg.norm(other, axis=1).max())
    off = float(np.linalg.norm(ours - other, axis=1).max())
    out.append(("displacement", off <= tol * scale, f"largest difference {off:.3e} m of {scale:.3e} m (gate {tol})"))
    # von Mises per tetrahedron, matched by its vertices' places
    vm_of = {tuple(sorted(_keys(part, t))): v for t, v in zip(part.tets.tolist(), part.von_mises, strict=True)}
    index = rec.names.index(body)
    vm_mine = [(tuple(sorted(_keys(rec, t))), v)
               for t, v, g in zip(rec.tets.tolist(), rec.von_mises, rec.regions, strict=True) if g == index]
    found = [(v, vm_of[k]) for k, v in vm_mine if k in vm_of]
    vscale = float(max(abs(b) for _, b in found)) if found else 0.0
    voff = float(max(abs(a - b) for a, b in found)) if found else float("inf")
    text = (f"{len(found)} of {len(vm_mine)} tetrahedra matched, largest difference {voff:.3e} Pa of {vscale:.3e} "
            f"Pa (gate {tol})")
    out.append(("von Mises", len(found) == len(vm_mine) and voff <= tol * vscale, text))
    a, b = rec.energy(body), part.energy(body)
    out.append(("strain energy", abs(a - b) <= tol * abs(b), f"{a!r} J against {b!r} J (gate {tol})"))
    on_body = [c["id"] for c in rec.doc["conditions"] if all(f.startswith(body + "/") for f in c["faces"])]
    for cid in on_body:
        if cid in rec.values.get("reactions_n", {}):
            ra, rb = np.asarray(rec.values["reactions_n"][cid]), np.asarray(part.values["reactions_n"][cid])
            d, s_ = float(np.linalg.norm(ra - rb)), float(np.linalg.norm(rb))
            out.append((f"reaction {cid}", d <= tol * s_, f"{ra.tolist()} N against {rb.tolist()} N (gate {tol})"))
    return out


def run_case(cid):
    case = CASES[cid]
    model = Model()
    results, failed = {}, []
    for step in case["steps"]:
        op = step["op"]
        if op == "start":
            model.start(step["fixture"])
        elif op in ("set_material", "set_condition", "set_interface"):
            getattr(model, op)(step)
        elif op == "run":
            reply, doc = model.reply(step["study"], step["h_mm"])
            if not reply.get("ok"):
                text = f"refused {reply.get('code')} {json.dumps(reply.get('params'))}: {reply.get('refused')}"
                print(f"  [FAILED] {step['label']}: {text}")
                failed.append(f"{step['label']}: {text}")
                continue
            rec = Record(reply, doc)
            results[step["label"]] = rec
            if rec.f:
                shown = f"f {rec.f} Hz"
            elif "structure" in rec.values:
                shown = f"heat {json.dumps(rec.values['heat']['conditions_w'])} W"
            elif rec.t is not None:
                ranges = {b: [v["minimum_k"], v["maximum_k"]] for b, v in rec.values["bodies"].items()}
                shown = f"temperature range {json.dumps(ranges)} K"
            else:
                energies = {b: v["strain_energy_j"] for b, v in rec.values["bodies"].items()}
                shown = f"strain energy {json.dumps(energies)} J, largest |u| {rec.umax()!r} m"
            print(f"{step['label']}: {len(rec.tets)} tetrahedra, {shown}, digest {digest(rec.record)}")
            failed += check(rec, step.get("expect", {}), results, step["label"])
        else:
            raise AssertionError(op)
    print(f"{cid}: {len(failed)} failed")
    return failed


@pytest.mark.parametrize("cid", RUN)
def test_case(native, cid):
    failed = run_case(cid)
    assert not failed, failed
