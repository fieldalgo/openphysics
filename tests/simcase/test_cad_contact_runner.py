# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD contact corpus (cad_contact_cases.json): each case, one ``test_case[<ID>]``, run through
Studio's study runs (simcase.studio.cad_study.run, contract version 17 section 11) and judged from the server's record
(section 11.8) against the corpus's closed forms, statics and the independent contact code on the record's own mesh
(cad_contact_reference.py) only. Nothing of the engine is read for a reference.

Every step ends as passed, failed (with what it measured) or not run (with the reason, such as a study the server
refuses for now); a case passes only when every step passed. Every value a step judges is printed, so that a case that
does not pass reports what it measured.

Tests need the CAD worker and the compiled mesher; without them they are skipped, and a skip is not a pass. Cases the
corpus lists as registered are run only with ``OPENPHYSICS_CONTACT_RUN_REGISTERED=1``. A reference the corpus stores
(``at_half_stored``: CT6's order 2 reference at h/2, over an hour to solve) is read, not solved; with
``OPENPHYSICS_CONTACT_SOLVE_HALF=1`` it is solved and compared with the stored value.
"""
import contextlib
import copy
import json
import math
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import test_cad_modes_runner as T  # the fixture upgrade, the worker check and the packed arrays

CORPUS = json.loads((HERE / "cad_contact_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
RUN = [cid for cid, c in CASES.items()
       if c["status"] == "wired" or os.environ.get("OPENPHYSICS_CONTACT_RUN_REGISTERED") == "1"]
STUDY = "study99"
#: the largest reference solved whole by the direct solver (measured: 40,218 unknowns fit in 0.9 GB; 228,237 did not
#: fit in 13 GB, and a failed attempt leaves too little for the body-by-body solve, which then fits in 3.4 GB)
DIRECT_UNKNOWNS = 120_000
SWEEP = "study98"
SUPPORTS = ("fixed", "displacement", "symmetry")
LOADS = ("force", "pressure")
PROPERTIES = ("thermal_conductivity", "density", "specific_heat", "electrical_conductivity", "young_modulus",
              "poisson_ratio", "thermal_expansion")
#: keys of a record that are not the solve's: the embedded document, the run's identity and its times
NOT_COMPARED = {"document", "measured", "run", "run_id", "created", "created_at", "started", "finished", "elapsed_s", "times",
                "timing", "duration_s", "wall_s"}
native = T.native


class NotRun(Exception):
    """A step that cannot be run on this build, with the reason; reported, never counted as passed."""


# ---- the document ------------------------------------------------------------------------------

class Model:
    def __init__(self, start):
        self.start(start)

    def start(self, start):
        if start is None:
            self.doc = None
        elif start.startswith("step:"):
            self.doc = step_document(start[5:])
        else:
            self.doc = T.current(copy.deepcopy(CORPUS["fixtures"][start]))
        self.interfaces = []

    def set_material(self, step):
        mid = f"mat9{len(self.doc['materials']) + 1}"
        given = dict({"thermal_conductivity": 10.0}, **{k: v for k, v in step.items() if k in PROPERTIES})
        self.doc["materials"].append(dict(id=mid, name=f"Material {mid}", **{k: given[k] for k in PROPERTIES
                                                                             if k in given}))
        self.doc["bodies"] = [b for b in self.doc["bodies"] if b["body"] != step["body"]]
        self.doc["bodies"].append({"body": step["body"], "material": mid})

    def material_of(self, body):
        (mid,) = [b["material"] for b in self.doc["bodies"] if b["body"] == body]
        (mat,) = [m for m in self.doc["materials"] if m["id"] == mid]
        return mat

    def set_condition(self, step):
        if any(" " in f for f in step["faces"]):
            step = dict(step, faces=[r for words in step["faces"] for r in faces_in_words(self.doc, words)])
        cid = f"bc9{len(self.doc['conditions']) + 1}"
        values = {k: v for k, v in step.items() if k not in ("op", "kind", "faces")}
        self.doc["conditions"].append(dict(id=cid, kind=step["kind"], **values, faces=list(step["faces"]),
                                           unresolved=[]))

    def set_interface(self, step):
        self.interfaces = [i for i in self.interfaces if sorted(i["bodies"]) != sorted(step["bodies"])]
        self.interfaces.append({"bodies": list(step["bodies"]), "state": step["state"]})

    def document(self, study, interfaces=None, also=()):
        """The document with the step's interface entries (or the model's) and ``study`` as ``STUDY``."""
        doc = copy.deepcopy(self.doc)
        entries = self.interfaces if interfaces is None else interfaces
        for i in entries:
            doc["interfaces"] = [x for x in doc["interfaces"] if sorted(x["bodies"]) != sorted(i["bodies"])]
            if i["state"] != "bonded":
                doc["interfaces"].append({"bodies": list(i["bodies"]), "state": i["state"]})
        doc["studies"] = [dict(id=a.get("id", f"study9{k}"), name=a.get("id", "Study"),
                               **{x: v for x, v in a.items() if x != "id"}) for k, a in enumerate(copy.deepcopy(list(also)))]
        if study is None:
            return doc, None
        study = copy.deepcopy(study)
        sid = study.pop("id", STUDY)
        doc["studies"].append(dict(id=sid, name="Study", **study))
        return doc, sid

    def reply(self, step, interfaces=None):
        from simcase.studio import cad_heat, cad_study
        doc, sid = self.document(step.get("study"), interfaces if interfaces is not None else step_interfaces(step),
                                 step.get("also_studies", ()))
        with T.environment(step.get("env", {})), without_modules(step.get("without", ())), \
                time_limit(step.get("time_limit_s")):
            if sid is None:                       # the steady heat run of version 6, the run without a study
                return cad_heat.run(doc, step["h_mm"], jobs=T.Jobs()), doc, sid
            return cad_study.run(doc, sid, step["h_mm"], None, jobs=T.Jobs()), doc, sid


STEP_BODIES = {"post": "body0", "lower": "body1", "upper": "body2"}    # CT13's "bodies", in the file's order


def step_document(name):
    """CT13's start: every solid of the file imported, in the file's order, as body0, body1, ... (the IDs the case's
    steps name), in a version 15 document upgraded to the current version."""
    from simcase.studio import cad_replay
    text = (HERE / "data" / "cad_step" / name).read_bytes().decode("utf-8")
    listing = cad_replay.step_list(name, text)
    assert listing["ok"], listing
    sha, size = cad_replay.text_digest(text)
    doc = {"format": "openphysics-cad", "version": 15, "name": Path(name).stem, "unit": "mm", "next_id": 100,
           "files": [{"id": "file90", "name": name, "sha256": sha, "bytes": size, "text": text}], "workplanes": [],
           "commands": [{"op": "import", "id": f"import{i}", "file": "file90", "body": f"body{i}", "item": s["item"],
                         "occurrence": s["occurrence"]} for i, s in enumerate(listing["solids"])],
           "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
    print(f"{name}: {len(listing['solids'])} solids, closed {[s['closed'] for s in listing['solids']]}")
    return T.current(doc)


def faces_in_words(doc, words):
    """A face set CT13 names in words, "the planar face(s) of <bodies> at <axis> = <value>", found on the replayed
    model: the planar faces of those bodies whose centroid has that coordinate (mm)."""
    import re

    from simcase.studio import cad_replay
    m = re.fullmatch(r"the planar faces? of (.+) at ([xyz]) = (-?[0-9.]+)", words)
    assert m, words
    bodies = [STEP_BODIES[b] for b in re.split(r" and |, ", m.group(1))]
    axis, value = "xyz".index(m.group(2)), float(m.group(3))
    reply = cad_replay.replay(doc)
    assert reply.get("ok"), reply
    found = [f["reference"] for b in reply["bodies"] if b["id"] in bodies for f in b["face_table"]
             if f.get("surface") == "plane" and abs(f["centroid_mm"][axis] - value) <= 1e-9]
    print(f"  '{words}': {found}")
    assert found, words
    return found


class AssemblyModel(Model):
    """A case's version 13 assembly (CT11): its part definitions from the corpus's fixtures, built step by step with
    the assembly corpus's edits."""

    def __init__(self, parts):
        self.doc = {"format": "openphysics-cad", "version": 17, "kind": "assembly", "name": "Contact assembly",
                    "unit": "mm", "next_id": 1000,
                    "parts": [dict(id=pid, name=pid, **copy.deepcopy(CORPUS["fixtures"][fx])) for pid, fx in parts.items()],
                    "instances": [], "constraints": [], "materials": [], "bodies": [], "interfaces": [],
                    "conditions": [], "studies": []}
        self.interfaces = []

    def add_instance(self, step):
        entry = {"id": step["instance"], "part": step["part"]}
        if step.get("placement"):
            entry["placement"] = copy.deepcopy(step["placement"])
        self.doc["instances"].append(entry)

    def add_constraint(self, step):
        self.doc["constraints"].append(copy.deepcopy(step["constraint"]))

    def set_body(self, step):
        self.set_material(step)

    def material_of(self, body):
        entries = {b["body"]: b for b in self.doc["bodies"]}
        if body not in entries:
            inst, name = body.split(":", 1)
            (part,) = [i["part"] for i in self.doc["instances"] if i["id"] == inst]
            body = f"{part}:{name}"
        (mat,) = [m for m in self.doc["materials"] if m["id"] == entries[body]["material"]]
        return mat


@contextlib.contextmanager
def without_modules(names):
    """The solve children started meanwhile cannot import ``names`` (a stub that raises ImportError, first on the
    import path the server passes them), as on a machine where they are not installed."""
    if not names:
        yield
        return
    with tempfile.TemporaryDirectory() as stub:
        for n in names:
            (Path(stub) / n).mkdir()
            (Path(stub) / n / "__init__.py").write_text(f"raise ImportError('{n} hidden by the contact runner')\n")
        sys.path.insert(0, stub)
        try:
            yield
        finally:
            sys.path.remove(stub)


@contextlib.contextmanager
def time_limit(seconds):
    """The study run's time limit (simcase.studio.cad_study.TIME_LIMIT_S) set to ``seconds`` meanwhile."""
    if seconds is None:
        yield
        return
    from simcase.studio import cad_study
    saved = cad_study.TIME_LIMIT_S
    cad_study.TIME_LIMIT_S = float(seconds)
    try:
        yield
    finally:
        cad_study.TIME_LIMIT_S = saved


def step_interfaces(step):
    if "interfaces" in step:
        return step["interfaces"]
    if "interface" in step:
        return [step["interface"]] if step["interface"] else []
    return None


def not_built(reply):
    """A refusal this build gives for what it does not do yet (the server's temporary contact_not_built)."""
    params = reply.get("params") or {}
    if not reply.get("ok") and params.get("reason") == "contact_not_built":
        raise NotRun(f"the server refuses it for now: {reply.get('code')} {json.dumps(params)}")


# ---- the record --------------------------------------------------------------------------------

class Record:
    def __init__(self, reply, doc):
        self.record = record = reply["record"]
        self.doc = doc
        f = record["field"]
        self.nodes = T.arr(f["nodes_m"], "<f8", 3)
        self.tets = T.arr(f["tetrahedra"], "<u4", 4).astype(np.int64)
        self.regions = T.arr(f["regions"], "<u4").astype(np.int64)
        self.names = f["region_names"]
        self.faces = {t: T.arr(v, "<u4", 3).astype(np.int64) for t, v in f["boundary_faces"].items()}
        self.u = T.arr(f["displacement_m"], "<f8", 3)
        # order 2 (version 16 section 15): displacement_m holds the N vertices, then an edge node per row of
        # quadratic_edges, at the midpoint of its two vertices on straight elements
        self.edges = T.arr(f["quadratic_edges"], "<u4", 2).astype(np.int64) if "quadratic_edges" in f else None
        self.all_nodes = self.nodes if self.edges is None else np.vstack(
            [self.nodes, 0.5 * (self.nodes[self.edges[:, 0]] + self.nodes[self.edges[:, 1]])])
        # element_shape curved (version 16 section 17): the edge nodes where the solve put them, on the CAD faces
        self.edge_nodes = T.arr(f["edge_nodes_m"], "<f8", 3) if "edge_nodes_m" in f else None
        self.edge_of = None if self.edges is None else {
            (int(min(a, b)), int(max(a, b))): len(self.nodes) + k for k, (a, b) in enumerate(self.edges)}
        self.values = record["values"]
        self.contacts = self.values.get("contacts", {})
        self.fields = {t: {"nodes": T.arr(c["nodes"], "<u4").astype(np.int64),
                           "pressure": T.arr(c["pressure_pa"], "<f8"), "gap": T.arr(c["gap_m"], "<f8")}
                       for t, c in f.get("contacts", {}).items()}
        self.umax = float(np.linalg.norm(self.u, axis=1).max()) if len(self.u) else 0.0

    def face_mean_u(self, faces):
        """The area mean of u over faces' triangles: at order 1 the vertices' mean; at order 2 the quadratic
        triangle's exact mean, the mean of its three edge nodes (its vertex shape functions integrate to zero)."""
        tris = self.tris(faces)
        p = self.nodes[tris]
        area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        if self.edges is None:
            per = self.u[tris].mean(axis=1)
        else:
            mid = np.array([[self.edge_of[(min(t[i], t[j]), max(t[i], t[j]))] for i, j in ((0, 1), (1, 2), (2, 0))]
                            for t in tris.tolist()])
            per = self.u[mid].mean(axis=1)
        return (per * area[:, None]).sum(axis=0) / area.sum()

    def tris(self, faces):
        return np.concatenate([self.faces[f] for f in faces])

    def body_nodes(self, body):
        return np.unique(self.tets[self.regions == self.names.index(body)])

    def slave_triangles(self, tag):
        """The slave's contact triangles of ``tag``: the faces of the slave body's tetrahedra whose three corners are
        slave vertices of the pair and which the master has coincident (the record's boundary faces hold only the
        exposed parts; a triangle of another face whose corners all lie on the contact's rim is not one)."""
        slave = self.contacts[tag]["slave"]
        master = next(b for b in tag[1:].split("|") if b != slave)
        tris, opposite = tet_faces_on(self.tets[self.regions == self.names.index(slave)],
                                      set(self.fields[tag]["nodes"].tolist()))
        mt = self.tets[self.regions == self.names.index(master)]
        faces = np.concatenate([mt[:, [a, b, c]] for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))])
        on_master = set(map(tuple, np.round(self.nodes[faces].mean(axis=1) * 1e12).astype(np.int64)))
        keep = np.array([tuple(c) in on_master for c in np.round(self.nodes[tris].mean(axis=1) * 1e12)
                         .astype(np.int64)], dtype=bool)
        return tris[keep], opposite[keep]

    def vertex_weights(self, tag):
        """Each slave vertex's third of the area of its slave triangles (the corpus's weight, section 11.8)."""
        tris, _ = self.slave_triangles(tag)
        p = self.nodes[tris]
        area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        w = np.zeros(len(self.nodes))
        for k in range(3):
            np.add.at(w, tris[:, k], area / 3)
        return w[self.fields[tag]["nodes"]], tris

    def largest_edge(self, tag):
        tris, _ = self.slave_triangles(tag)
        p = self.nodes[tris]
        return max(float(np.linalg.norm(p[:, i] - p[:, (i + 1) % 3], axis=1).max()) for i in range(3))


def tet_faces_on(tets, nodes):
    """The faces of ``tets`` whose three corners are all in ``nodes``, each wound so that its normal points away
    from the tetrahedron's fourth node (outward), as (triangles, opposite nodes)."""
    faces, opposite = [], []
    for a, b, c, d in ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0)):
        tri = tets[:, [a, b, c]]
        keep = np.all(np.isin(tri, list(nodes)), axis=1)
        faces.append(tri[keep])
        opposite.append(tets[keep, d])
    return np.concatenate(faces), np.concatenate(opposite)


def outward(nodes, tris, opposite):
    """Unit normals of ``tris`` pointing away from ``opposite``."""
    p = nodes[tris]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    flip = np.einsum("ij,ij->i", n, nodes[opposite] - p[:, 0]) > 0
    n[flip] *= -1
    return n / np.linalg.norm(n, axis=1)[:, None]


class Judge:
    """Collects a case's checks: passed, failed, not run."""

    def __init__(self, cid):
        self.cid, self.rows = cid, []

    def check(self, label, ok, detail):
        self.rows.append((label, "passed" if ok else "failed", detail))
        print(f"  [{'passed' if ok else 'FAILED'}] {label}: {detail}")

    def skip(self, label, why):
        self.rows.append((label, "not run", why))
        print(f"  [not run] {label}: {why}")

    def value(self, label, got, want, tol, exact=False):
        if exact or tol is None:
            self.check(label, got == want, f"{got!r} (want exactly {want!r})")
            return
        kind, t = next(iter(tol.items()))
        if kind == "rel":
            err = abs(got - want) / abs(want) if want else abs(got)
            self.check(label, err <= t, f"{got!r} against {want!r}, relative {err:.3e} (gate {t})")
        elif kind == "abs":
            err = abs(got - want)
            self.check(label, err <= t, f"{got!r} against {want!r}, difference {err:.3e} (gate {t})")
        else:
            raise AssertionError(tol)


# ---- checks of a run ---------------------------------------------------------------------------

def _vec(label, judge, got, want, tol):
    got, want = np.asarray(got, float), np.asarray(want, float)
    if "exact" in tol:
        judge.check(label, bool(np.all(got == want)), f"{got.tolist()} (want exactly {want.tolist()})")
        return
    scale = tol.get("abs_of_norm", 0) * float(np.linalg.norm(want)) + tol.get("abs", 0)
    err = float(np.linalg.norm(got - want))
    judge.check(label, err <= scale, f"{got.tolist()} against {want.tolist()}, |difference| {err:.3e} (gate {scale:.3e})")


def check_contact(judge, rec, tag, e, label):
    c = rec.contacts.get(tag)
    if c is None:
        judge.check(f"{label} {tag}", False, f"no values.contacts entry (have {list(rec.contacts)})")
        return
    umax_mm = rec.umax * 1e3
    for key, want in e.items():
        name = f"{label} {tag} {key}"
        if key == "normal_force_n" and want.get("value") == "1 MPa times the area of the face the pressure is on":
            faces = [f for c in rec.doc["conditions"] if c["kind"] == "pressure" for f in c["faces"]]
            tris = rec.tris(faces)
            p = rec.nodes[tris]
            area = float(0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum())
            want = dict(want, value=1e6 * area)
        if key in ("normal_force_n", "area_mm2", "paired_area_mm2"):
            if want.get("exact"):
                judge.value(name, c[key], want["value"], None, exact=True)
            else:
                judge.value(name, c[key], want["value"], want["tol"])
                if want.get("at_most"):
                    judge.check(name + " at most", c[key] <= want["value"], f"{c[key]!r} <= {want['value']!r}")
        elif key == "force_n":
            _vec(name, judge, c[key], want["value"], want.get("tol", {"exact": True}) if not want.get("exact")
                 else {"exact": True})
        elif key == "pressing_vertices":
            target = c["vertices"] if want == "vertices" else want
            judge.check(name, c[key] == target, f"{c[key]} of {c['vertices']} (want {target})")
        elif key == "pressure_pa_every_vertex":
            p = rec.fields[tag]["pressure"]
            err = float(np.max(np.abs(p / want["value"] - 1))) if len(p) else math.inf
            judge.check(name, err <= want["tol"]["rel"], f"{len(p)} vertices, min {p.min()!r} max {p.max()!r}, "
                        f"largest relative difference {err:.3e} (gate {want['tol']['rel']})")
        elif key in ("max_gap_mm", "max_overlap_mm"):
            if "max_of_max_displacement" in want:
                bound = want["max_of_max_displacement"] * umax_mm
                judge.check(name, c[key] <= bound, f"{c[key]!r} mm <= {bound:.3e} mm")
            else:
                judge.value(name, c[key], want["value"], want["tol"])
        else:
            raise AssertionError(key)


def piecewise(z_mm, zs, vs):
    return np.interp(z_mm, zs, vs)


def check_run(model, judge, rec, e, label, results):
    umax = rec.umax
    v = rec.values
    for key, want in e.items():
        name = f"{label} {key}"
        if key == "displacement_z_m":
            pl = want["piecewise_linear_in_z"]
            ref = piecewise(rec.all_nodes[:, 2] * 1e3, pl["z_mm"], pl["value_m"])
            err = float(np.abs(rec.u[:, 2] - ref).max())
            bound = want["tol"]["abs_of_max"] * umax
            judge.check(name, err <= bound, f"largest |u_z - closed form| {err:.3e} m (gate {bound:.3e} m)")
        elif key == "displacement_xy_m":
            err = float(np.abs(rec.u[:, :2]).max())
            bound = want["tol"]["abs_of_max"] * umax
            judge.check(name, err <= bound, f"largest |u_x|, |u_y| {err:.3e} m (gate {bound:.3e} m)")
        elif key == "contacts":
            for tag, ce in want.items():
                check_contact(judge, rec, tag, ce, label)
        elif key == "contact_work_j":
            bound = want["max_of_load_work"] * abs(v["load_work_j"])
            judge.check(name, abs(v["contact_work_j"]) <= bound, f"{v['contact_work_j']!r} J (gate {bound:.3e} J)")
        elif key == "warnings":
            codes = [w["code"] for w in v.get("warnings", [])]
            if want == "none":
                judge.check(name, not codes, f"{codes}")
            elif "includes" in want:
                judge.check(name, all(c in codes for c in want["includes"]), f"{codes} includes {want['includes']}")
            else:
                judge.check(name, not any(c in codes for c in want["excludes"]), f"{codes} excludes {want['excludes']}")
        elif key == "max_von_mises_pa":           # the largest over the tetrahedra (field.von_mises_pa)
            vm = T.arr(rec.record["field"]["von_mises_pa"], "<f8")
            judge.value(name, float(vm.max()), want["value"], want["tol"])
        elif key == "body_max_displacement_mm":
            for body, w in want.items():
                got = float(np.linalg.norm(rec.u[rec.body_nodes(body)], axis=1).max()) * 1e3
                judge.value(f"{name} {body}", got, w["value"], w["tol"])
        elif key == "contact_pressure_pa":
            (tag,) = [t for t in rec.contacts]
            c = rec.contacts[tag]
            got = c["normal_force_n"] / (c["paired_area_mm2"] * 1e-6)
            judge.value(name, got, want["value"], want["tol"])
        elif key == "outer_radial_displacement_m":
            nodes = np.unique(rec.tris(["body6/revolve5/sketch4/side/e-right"]))
            x, z = rec.nodes[nodes, 0], rec.nodes[nodes, 2]
            got = float(np.mean((x * rec.u[nodes, 0] + z * rec.u[nodes, 2]) / np.hypot(x, z)))
            judge.value(name, got, want["value"], want["tol"])
        elif key == "tip_deflection_m":
            got = -float(rec.face_mean_u(["body7/extrude6/sketch5/side/r-right"])[2])
            results[label + ".tip"] = got
            judge.value(name, got, want["value"], want["tol"])
        elif key == "slip_m":
            (tag,) = [t for t in rec.contacts]
            slave, master = rec.contacts[tag]["slave"], next(b for b in tag[1:].split("|")
                                                              if b != rec.contacts[tag]["slave"])
            at = {tuple(np.round(rec.nodes[n] * 1e12).astype(np.int64)): int(n) for n in rec.body_nodes(master)}
            ends = [int(n) for n in rec.fields[tag]["nodes"] if abs(rec.nodes[n, 0] - 0.1) < 1e-9]
            pairs = [(n, at[tuple(np.round(rec.nodes[n] * 1e12).astype(np.int64))]) for n in ends]
            got = float(np.mean([rec.u[m_, 0] - rec.u[n, 0] for n, m_ in pairs]))
            print(f"  slip over {len(pairs)} slave vertices at x = 100 mm (slave {slave}, master {master})")
            judge.value(name, got, want["value"], want["tol"])
        elif key == "centre_of_pressure_x_mm":
            (tag,) = [t for t in rec.contacts]
            w, _ = rec.vertex_weights(tag)
            p = rec.fields[tag]["pressure"]
            x = rec.nodes[rec.fields[tag]["nodes"], 0] * 1e3
            got = float(np.sum(p * w * x) / np.sum(p * w))
            edge = rec.largest_edge(tag) * 1e3
            judge.check(name, abs(got - want["value"]) <= edge, f"{got:.4f} mm against {want['value']} mm "
                        f"(gate one edge, {edge:.3f} mm)")
        elif key == "contact_faces":
            check_faces(judge, rec, want, label)
        elif key == "solver":                    # section 11.8 at order 2: the engine's route
            got = rec.record.get("solver")
            ok = isinstance(got, dict) and set(got) == set(want["value"]) and all(
                (isinstance(got[k], int) and got[k] > float(v[2:])) if isinstance(v, str) and v.startswith("> ")
                else got[k] == v for k, v in want["value"].items())
            judge.check(name, ok, f"{got} (want {want['value']})")
        elif key == "walls_force_n":
            total = np.sum([rec.contacts[t]["force_n"] for t in ("~body8|body12", "~body12|body16")], axis=0)
            _vec(name, judge, total, want["value"], want["tol"])
        elif key == "normal_force_vs":
            if want["run"] not in results:
                judge.skip(name, f"its run {want['run']} gave no record")
                continue
            other = results[want["run"]][0]
            (tag,) = list(rec.contacts)
            a, b = rec.contacts[tag]["normal_force_n"], other.contacts[_tag(other, tag)]["normal_force_n"]
            judge.check(name, abs(a / b - 1) <= want["tol"]["rel"], f"{a!r} N against {want['run']}'s {b!r} N, "
                        f"relative {abs(a / b - 1):.3e} (gate {want['tol']['rel']})")
        elif key == "pairs_absent":
            bodies = set(want)
            for part in ("overlaps", "contacts"):
                names = [t for t in (rec.values.get(part) or {}) if set(t[1:].split("|")) == bodies]
                judge.check(f"{name} {part}", not names, f"values.{part} keys {list(rec.values.get(part) or {})}")
        elif key == "studio_reads":
            judge.check(name, *studio_reads(rec.record, want))
        elif key in ("contact_force_balances_load", "reaction_balances_load", "contact_moment_balances_load",
                     "normal_force_balances_load"):
            statics_check(judge, rec, key, want, name)
        elif key == "reported":
            for what in want:
                print(f"  reported {what}: " + json.dumps({t: {k: c[k] for k in ("normal_force_n", "area_mm2",
                                                                              "pressing_vertices", "vertices",
                                                                              "max_gap_mm")}
                                                          for t, c in rec.contacts.items()}))
        else:
            raise AssertionError(key)


def check_faces(judge, rec, want, label):
    """surface.contact_faces against the record's own values (section 11.8)."""
    faces = rec.record["surface"].get("contact_faces", {})
    peak = (rec.record["surface"].get("contact_pressure_max") or {}).get("value")   # {"value", "unit": "Pa"}
    for tag, e in want.items():
        f = faces.get(tag)
        if f is None:
            judge.check(f"{label} contact_faces {tag}", False, f"no surface.contact_faces entry (have {list(faces)})")
            continue
        pos = T.arr(f["positions"], "<f4", 3).astype(np.float64)
        tri = T.arr(f["indices"], "<u4", 3).astype(np.int64)
        p = T.arr(f["pressure"], "<f4").astype(np.float64)
        q = pos[tri]
        area = 0.5 * np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1)
        got = {"pressure_integral_n": float(np.sum(area * p[tri].mean(axis=1))), "area_mm2": float(area.sum()) * 1e6,
               "max_pressure_pa": float(p.max()) if len(p) else 0.0}
        record = {"normal_force_n": rec.contacts[tag]["normal_force_n"],
                  "paired_area_mm2": rec.contacts[tag]["paired_area_mm2"], "contact_pressure_max": peak}
        for key, w in e.items():
            judge.value(f"{label} contact_faces {tag} {key}", got[key], record[w["equals"]], w["tol"])


def run_step(model, step, judge, results):
    reply, doc, _ = model.reply(step)
    not_built(reply)
    if not reply.get("ok"):
        judge.check(step["label"], False, f"refused {reply.get('code')} {json.dumps(reply.get('params'))}: "
                    f"{reply.get('refused')}")
        return
    rec = Record(reply, doc)
    print(f"{step['label']}: {rec.record['result']}, {len(rec.nodes)} nodes, {len(rec.tets)} tetrahedra, largest |u| "
          f"{rec.umax:.6e} m, contacts {json.dumps(rec.contacts)}, warnings {rec.values.get('warnings')}")
    results[step["label"]] = (rec, copy.deepcopy(model), step)
    check_run(model, judge, rec, step["expect"], step["label"], results)
    if rec.contacts:
        every_contact_run(judge, rec, step["label"], step)



def studio_reads(record, function):
    """Studio's reader of a record (workspace-cad-heat-record.mjs), run by Node: (accepted, detail)."""
    import shutil
    import subprocess
    if not shutil.which("node"):
        raise NotRun("Node.js is not installed")
    from simcase.studio import cad_replay
    module = (Path(cad_replay.__file__).parent / "static" / "workspace-cad-heat-record.mjs").as_uri()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "record.json"
        path.write_text(json.dumps(record), encoding="utf-8")
        script = (f"import * as R from {json.dumps(module)}; import {{readFileSync}} from 'node:fs';"
                  f"const r = JSON.parse(readFileSync({json.dumps(str(path))}, 'utf8'));"
                  f"console.log(JSON.stringify(R.{function}(r)));")
        done = subprocess.run(["node", "--input-type=module", "-e", script], capture_output=True, text=True,
                              timeout=120, check=False)
    if done.returncode != 0:
        return False, f"node failed: {done.stderr[-400:]}"
    got = json.loads(done.stdout.strip().splitlines()[-1])
    return got is True, f"{function} gave {got!r}"


# ---- the checks of every run with a contact (the corpus's every_contact_run) ---------------------

def _groups(rec):
    """The bodies that share mesh nodes (bonded) or a condition, joined: the parts whose balance the record's forces
    decide (a condition's reaction cannot be split between the bodies it spans)."""
    names = [n for n in rec.names if (rec.regions == rec.names.index(n)).any()]
    nodes = {n: set(rec.body_nodes(n).tolist()) for n in names}
    parent = {n: n for n in names}

    def find(a):
        while parent[a] != a:
            a = parent[a]
        return a

    def join(a, b):
        parent[find(a)] = find(b)

    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if nodes[a] & nodes[b]:
                join(a, b)
    on = {}
    for c in rec.doc["conditions"]:
        tris = rec.tris([f for f in c["faces"] if f in rec.faces]) if any(f in rec.faces for f in c["faces"]) else None
        if tris is None:
            continue
        touched = [n for n in names if any(set(tri) <= nodes[n] for tri in tris.tolist())]
        for a in touched[1:]:
            join(touched[0], a)
        on[c["id"]] = touched
    groups = {}
    for n in names:
        groups.setdefault(find(n), []).append(n)
    return list(groups.values()), on


def every_contact_run(judge, rec, label, step=None):
    """The corpus's every_contact_run: each group balances, each pair's force is its pressure's, no overlap beyond the
    weighted conditions' allowance."""
    v = rec.values
    groups, on = _groups(rec)
    loads, reactions = v.get("loads_n", {}), v.get("reactions_n", {})
    for group in groups:
        terms = [np.asarray(x, float) for cid, x in list(loads.items()) + list(reactions.items())
                 if set(on.get(cid, [])) & set(group)]
        for tag, c in rec.contacts.items():
            a, b = tag[1:].split("|")
            slave = c["slave"]
            master = b if slave == a else a
            if (slave in group) != (master in group):
                terms.append(np.asarray(c["force_n"], float) * (1.0 if slave in group else -1.0))
        if not terms:
            continue
        total = np.sum(terms, axis=0)
        scale = max(float(np.linalg.norm(x)) for x in terms)
        gate = max(1e-8 * scale, BALANCE_FLOOR_N)
        judge.check(f"{label} balance {'+'.join(group)}", float(np.linalg.norm(total)) <= gate,
                    f"loads + reactions + contact forces = {total.tolist()} N against the largest {scale:.6e} N "
                    f"(gate 1e-8 of it, at least {BALANCE_FLOOR_N} N: {gate:.3e} N)")
    for tag, c in rec.contacts.items():
        tris, opposite = rec.slave_triangles(tag)
        n = outward(rec.nodes, tris, opposite)
        pv = np.zeros(len(rec.nodes))
        pv[rec.fields[tag]["nodes"]] = rec.fields[tag]["pressure"]
        step = step or {}
        surfaces = step.get("surfaces", [])
        which, delta = _on_surfaces(rec.nodes, tris, n, surfaces)
        if rec.edge_nodes is not None:
            # curved order 2: the six-node faces the solve used (section 11.8), their own normal at each point
            got, pressure_n, delta = _six_node_force(rec, tris, n, pv, surfaces, which, delta)
            where = "the six-node slave faces the solve used (curved, the pressure linear over each)"
        else:
            q = rec.nodes[tris]
            area = 0.5 * np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1)
            got = -np.sum((area * pv[tris].mean(axis=1))[:, None] * n, axis=0)
            pressure_n = float(np.sum(area * pv[tris].mean(axis=1)))      # the integral of p over the triangles
            where = "the slave triangles with each triangle's normal"
        worst = float(delta.max()) if len(delta) else 0.0
        factor = 2 * math.sin(worst / 2)
        scale = max(float(c["normal_force_n"]), float(np.linalg.norm(c["force_n"])), 1e-300)
        gate = max(1e-9 * scale, factor * pressure_n)
        off = float(np.linalg.norm(got - np.asarray(c["force_n"], float)))
        judge.check(f"{label} {tag} force from pressure", off <= gate,
                    f"-integral p n dA over {where} {got.tolist()} N, force_n {c['force_n']} N, apart by {off:.6e} N "
                    f"(gate {gate:.6e} N: 2 sin(delta / 2) of the pressure's integral {pressure_n:.6e} N, delta "
                    f"{math.degrees(worst):.3f} deg the largest angle between the face's normal and the true normal; "
                    "at least 1e-9 of the force)")
        if surfaces:
            # the record's force against the pressure integrated with the faces' true normals (known in closed form)
            if rec.edge_nodes is not None:
                true = _six_node_force(rec, tris, n, pv, surfaces, which, delta, true_normal=True)[0]
            else:
                true = _true_normal_force(rec.nodes, tris, n, pv, surfaces, which)
            tol = max(1e-9 * scale, (1 - math.cos(worst)) * pressure_n)
            off = float(np.linalg.norm(true - np.asarray(c["force_n"], float)))
            judge.check(f"{label} {tag} force with the true normal", off <= tol,
                        f"-integral p n_true dA {true.tolist()} N, force_n {c['force_n']} N, apart by {off:.6e} N (gate "
                        f"{tol:.6e} N: 1 - cos(delta) of the pressure's integral, the mesh's second order; delta "
                        f"{math.degrees(worst):.3f} deg)")
        # the conditions hold at the vertices in their weighted form (section 11.5): the weighted gap of field.contacts
        # is not below rounding; between the vertices the sides may pass, by what max_overlap_mm reports
        lowest = float(rec.fields[tag]["gap"].min()) * 1e3 if len(rec.fields[tag]["gap"]) else 0.0
        allowed = PATCH_U * rec.umax * 1e3
        judge.check(f"{label} {tag} overlap", lowest >= -allowed and float(c["max_overlap_mm"]) >= 0,
                    f"lowest weighted gap of field.contacts {lowest:.3e} mm (gate -1e-9 of the largest displacement, "
                    f"{-allowed:.3e} mm); max_overlap_mm {c['max_overlap_mm']!r} reported, between the vertices")



def _surface_normal(s, x):
    """The unit normal (unsigned) of a closed-form surface of the case at points ``x`` (m, rows)."""
    if s["kind"] == "cylinder":
        a = np.asarray(s["axis"], float) / np.linalg.norm(s["axis"])
        d = x - np.asarray(s["point_mm"], float) * 1e-3
        r = d - np.outer(d @ a, a)
        return r / np.linalg.norm(r, axis=1)[:, None]
    if s["kind"] == "sphere":
        d = x - np.asarray(s["centre_mm"], float) * 1e-3
        return d / np.linalg.norm(d, axis=1)[:, None]
    if s["kind"] == "cone":
        a = np.asarray(s["axis"], float) / np.linalg.norm(s["axis"])
        d = x - np.asarray(s["apex_mm"], float) * 1e-3
        r = d - np.outer(d @ a, a)
        g = r / np.linalg.norm(r, axis=1)[:, None] - math.tan(math.radians(s["half_angle_deg"])) * a
        return g / np.linalg.norm(g, axis=1)[:, None]
    if s["kind"] == "torus":
        d = x - _tube_centre(s, x)
        return d / np.linalg.norm(d, axis=1)[:, None]
    raise AssertionError(s["kind"])


def _tube_centre(s, x):
    """The nearest point of a torus's centre circle (radius major_mm about its axis through centre_mm) to each x."""
    a = np.asarray(s["axis"], float) / np.linalg.norm(s["axis"])
    c = np.asarray(s["centre_mm"], float) * 1e-3
    d = x - c
    r = d - np.outer(d @ a, a)
    with np.errstate(invalid="ignore", divide="ignore"):       # a point on the axis has no nearest point (nan)
        return c + s["major_mm"] * 1e-3 * r / np.linalg.norm(r, axis=1)[:, None]


def _surface_distance(s, x):
    if s["kind"] == "cylinder":
        a = np.asarray(s["axis"], float) / np.linalg.norm(s["axis"])
        d = x - np.asarray(s["point_mm"], float) * 1e-3
        return np.abs(np.linalg.norm(d - np.outer(d @ a, a), axis=1) - s["radius_mm"] * 1e-3)
    if s["kind"] == "sphere":
        return np.abs(np.linalg.norm(x - np.asarray(s["centre_mm"], float) * 1e-3, axis=1) - s["radius_mm"] * 1e-3)
    if s["kind"] == "cone":
        a = np.asarray(s["axis"], float) / np.linalg.norm(s["axis"])
        d = x - np.asarray(s["apex_mm"], float) * 1e-3
        along = d @ a
        radial = np.linalg.norm(d - np.outer(along, a), axis=1)
        return np.abs(radial - math.tan(math.radians(s["half_angle_deg"])) * along) * math.cos(
            math.radians(s["half_angle_deg"]))
    if s["kind"] == "torus":
        return np.abs(np.linalg.norm(x - _tube_centre(s, x), axis=1) - s["minor_mm"] * 1e-3)
    raise AssertionError(s["kind"])


#: a mesh vertex on a CAD face lies on it to the kernel's accuracy; 0.1 um is far above that and far below any element
ON_SURFACE_M = 1e-7


def _on_surfaces(nodes, tris, n, surfaces):
    """Each slave triangle's closed-form surface (index into ``surfaces``, or -1 for a plane: its own normal is the
    face's) and delta, the largest angle between the triangle's normal and the surface's true normal at its corners. A
    triangle belongs to a surface where its three corners lie on it and the true normal at its centroid is within 45
    degrees of its own (a flat triangle whose corners all lie on a round rim is not one)."""
    which = -np.ones(len(tris), dtype=int)
    delta = np.zeros(len(tris))
    for k, s in enumerate(surfaces):
        corners = nodes[tris].reshape(-1, 3)
        on = (_surface_distance(s, corners).reshape(-1, 3) <= ON_SURFACE_M).all(axis=1)
        centre = _surface_normal(s, nodes[tris].mean(axis=1))
        on &= np.abs(np.einsum("ij,ij->i", centre, n)) >= math.cos(math.radians(45))
        on &= which < 0
        for t in np.flatnonzero(on):
            # at a cone's tip (on its axis) the normal is not defined: the angle is taken at the other corners
            with np.errstate(invalid="ignore", divide="ignore"):
                m = _surface_normal(s, nodes[tris[t]])
            m = m[np.isfinite(m).all(axis=1)]
            delta[t] = float(np.arccos(np.clip(np.abs(m @ n[t]), -1.0, 1.0)).max())
            which[t] = k
    return which, delta


# the seven-point rule exact to degree 5 on a triangle (barycentric coordinates and weights)
_A1, _B1, _A2, _B2 = 0.059715871789770, 0.470142064105115, 0.797426985353087, 0.101286507323456
_RULE = np.array([[1 / 3, 1 / 3, 1 / 3], [_A1, _B1, _B1], [_B1, _A1, _B1], [_B1, _B1, _A1],
                  [_A2, _B2, _B2], [_B2, _A2, _B2], [_B2, _B2, _A2]])
_WEIGHTS = np.array([0.225] + [0.132394152788506] * 3 + [0.125939180544827] * 3)


def _true_normal_force(nodes, tris, n, pv, surfaces, which):
    """-integral of p n_true dA over the slave triangles: p linear between the vertices, n_true the closed-form
    surface's normal at each point of the seven-point rule (turned to the triangle's outward side), a plane triangle's
    own normal elsewhere, and on a surface marked "normal": "triangles" (a face section 11.5 leaves to its triangles'
    normals, too few points for its fit) the triangle's own normal too."""
    total = np.zeros(3)
    q = nodes[tris]
    area = 0.5 * np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1)
    for t in range(len(tris)):
        pts = _RULE @ q[t]
        p = _RULE @ pv[tris[t]]
        if which[t] < 0 or surfaces[which[t]].get("normal") == "triangles":
            normals = np.repeat(n[t][None, :], len(pts), axis=0)
        else:
            normals = _surface_normal(surfaces[which[t]], pts)
            normals *= np.sign(normals @ n[t])[:, None]
        total -= area[t] * np.sum((_WEIGHTS * p)[:, None] * normals, axis=0)
    return total


def _six_node_force(rec, tris, n, pv, surfaces, which, delta, true_normal=False):
    """Over the six-node slave faces of a curved order 2 run (corners, then the edge nodes of 01, 12 and 20 where the
    record puts them, P2 shape functions), with the pressure linear in the corners' barycentrics: -integral p n dA
    with the face's own normal (or, with ``true_normal``, the surface's true normal where the triangle is on one),
    the integral of p dA, and per triangle the largest angle between the face's normal and the true normal at the
    points of a 36-point collapsed Gauss rule (0 off a listed surface)."""
    x, w = np.polynomial.legendre.leggauss(6)
    x, w = (x + 1) / 2, w / 2
    a, b = np.meshgrid(x, x, indexing="ij")
    l1, l2 = a.ravel(), (b * (1 - a)).ravel()
    l0 = 1 - l1 - l2
    weight = (2 * np.outer(w, w) * (1 - a)).ravel() / 2                 # sums to 1/2, the reference triangle's area
    shape = np.column_stack([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), 4 * l0 * l1, 4 * l1 * l2,
                             4 * l2 * l0])
    d1 = np.column_stack([1 - 4 * l0, 4 * l1 - 1, 0 * l0, 4 * (l0 - l1), 4 * l2, -4 * l2])
    d2 = np.column_stack([1 - 4 * l0, 0 * l0, 4 * l2 - 1, -4 * l1, 4 * l1, 4 * (l0 - l2)])
    bary = np.column_stack([l0, l1, l2])
    N = len(rec.nodes)
    total, pressure, angle = np.zeros(3), 0.0, np.zeros(len(tris))
    for t, tri in enumerate(tris.tolist()):
        mid = [rec.edge_of[(min(tri[i], tri[j]), max(tri[i], tri[j]))] - N for i, j in ((0, 1), (1, 2), (2, 0))]
        X = np.vstack([rec.nodes[tri], rec.edge_nodes[mid]])
        cross = np.cross(d1 @ X, d2 @ X)
        cross *= np.sign(cross.sum(axis=0) @ n[t])
        jac = np.linalg.norm(cross, axis=1)
        own = cross / jac[:, None]
        p = bary @ pv[tri]
        k = which[t]
        on = k >= 0 and surfaces[k].get("normal") != "triangles"
        if on:
            m = _surface_normal(surfaces[k], shape @ X)
            m *= np.sign(np.einsum("ij,ij->i", m, own))[:, None]
            angle[t] = float(np.arccos(np.clip(np.einsum("ij,ij->i", m, own), -1.0, 1.0)).max())
        normal = m if (true_normal and on) else own
        total -= np.sum((weight * jac * p)[:, None] * normal, axis=0)
        pressure += float(np.sum(weight * jac * p))
    return total, pressure, angle


PATCH_U = 1e-9
#: rounding of a force on these parts: 1e-16 of E (2e11 Pa) times an area of 1e-4 m2 is 2e-9 N
BALANCE_FLOOR_N = 1e-8


def _largest_bend(tris, n):
    """The largest angle between the normals of two triangles sharing an edge, below 45 degrees (a larger one is the
    crease between two faces of the pair, not a curved face's facets)."""
    by_edge = {}
    for k, t in enumerate(tris.tolist()):
        for i, j in ((0, 1), (1, 2), (2, 0)):
            by_edge.setdefault((min(t[i], t[j]), max(t[i], t[j])), []).append(k)
    worst = 0.0
    for ks in by_edge.values():
        if len(ks) == 2:
            ang = math.acos(max(-1.0, min(1.0, float(np.dot(n[ks[0]], n[ks[1]])))))
            if ang < math.radians(45):
                worst = max(worst, ang)
    return worst


def _leaves(x):
    if isinstance(x, dict):
        return [_leaves(v) for v in x.values()]
    if isinstance(x, list):
        return [_leaves(v) for v in x]
    return x


def _tag(rec, want):
    """The record's tag of the pair ``want`` names, whichever order it writes the bodies in."""
    bodies = set(want[1:].split("|"))
    return next((t for t in rec.contacts if set(t[1:].split("|")) == bodies), None)


def _on_body(rec, body):
    """The conditions whose faces are all on ``body``."""
    _, on = _groups(rec)
    return [cid for cid, bodies in on.items() if bodies == [body]]


def _pressure_vector(rec, nodes, pressure):
    pv = np.zeros(len(rec.nodes))
    pv[np.asarray(nodes, dtype=np.int64)] = pressure
    return pv


def _triangle_forces(rec, tag, pv):
    """Per slave triangle of ``tag``: its centroid (m), area (m2), outward normal, the force of the pressure ``pv``
    (per mesh vertex, linear between the vertices) on the slave (N) and the pressure's first moment over it (N m,
    about the origin), and the triangles."""
    tris, opposite = rec.slave_triangles(tag)
    n = outward(rec.nodes, tris, opposite)
    q = rec.nodes[tris]
    area = 0.5 * np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1)
    p = pv[tris]
    force = -(area * p.mean(axis=1))[:, None] * n
    first = (area / 12)[:, None] * (p.sum(axis=1)[:, None] * q.sum(axis=1) + np.einsum("ti,tij->tj", p, q))
    return q.mean(axis=1), area, n, force, first, tris


def statics_check(judge, rec, key, want, name):
    """The statics a case's geometry decides: a body's contact force against its loads, a support's reaction against
    every load, or the moment of the contact's pressure on a body against that of its loads."""
    v = rec.values
    loads, reactions = v.get("loads_n", {}), v.get("reactions_n", {})
    if key == "reaction_balances_load":
        kinds = {c["id"]: c["kind"] for c in rec.doc["conditions"]}
        r = np.sum([reactions[c] for c in reactions if kinds.get(c) == want["support"]], axis=0)
        total = np.sum(list(loads.values()), axis=0)
        a = want["axis"]
        off = abs(r[a] + total[a])
        judge.check(name, off <= want["tol"]["rel"] * abs(total[a]),
                    f"{want['support']} reaction {r[a]!r} N against the total load {total[a]!r} N along axis {a}, "
                    f"off by {off:.3e} N (gate {want['tol']['rel']} of the load)")
        return
    tag = _tag(rec, want["tag"])
    if tag is None:
        judge.check(name, False, f"no values.contacts entry for {want['tag']} (have {list(rec.contacts)})")
        return
    c = rec.contacts[tag]
    sign = 1.0 if c["slave"] == want["body"] else -1.0
    mine = [x for x in _on_body(rec, want["body"]) if x in loads]
    if key == "normal_force_balances_load":
        # on a plane or a cone about the axis the true normal's component along the axis is one number, so the
        # normal force times it is the load: N cos(theta) = P on a plane tilted by theta, N sin(alpha) on a cone
        load = np.sum([loads[x] for x in mine], axis=0)
        a = want["axis"]
        got = float(c["normal_force_n"]) * want["factor"]
        off = abs(got - abs(load[a]))
        judge.check(name, off <= want["tol"]["rel"] * abs(load[a]),
                    f"normal_force_n {c['normal_force_n']!r} N times {want['factor']!r} = {got!r} N against the load "
                    f"on {want['body']} {load[a]!r} N along axis {a}, off by {off:.3e} N (gate {want['tol']['rel']} "
                    f"of the load)")
        return
    if key == "contact_force_balances_load":
        load = np.sum([loads[x] for x in mine], axis=0)
        a = want["axis"]
        got = sign * c["force_n"][a]
        off = abs(got + load[a])
        judge.check(name, off <= want["tol"]["rel"] * abs(load[a]),
                    f"contact force on {want['body']} {got!r} N against its load {load[a]!r} N along axis {a}, off "
                    f"by {off:.3e} N (gate {want['tol']['rel']} of the load)")
        return
    p0 = np.asarray(want["about_mm"], float) * 1e-3
    pv = _pressure_vector(rec, rec.fields[tag]["nodes"], rec.fields[tag]["pressure"])
    _, area, n, _, first, tris = _triangle_forces(rec, tag, pv)
    mag = (area * pv[tris].mean(axis=1))[:, None]
    m_contact = sign * np.sum(np.cross(first - p0 * mag, -n), axis=0)
    m_load = np.zeros(3)
    for cid in mine:
        (cond,) = [x for x in rec.doc["conditions"] if x["id"] == cid]
        ft = rec.tris([f for f in cond["faces"] if f in rec.faces])
        qq = rec.nodes[ft]
        aa = 0.5 * np.linalg.norm(np.cross(qq[:, 1] - qq[:, 0], qq[:, 2] - qq[:, 0]), axis=1)
        centroid = (qq.mean(axis=1) * aa[:, None]).sum(axis=0) / aa.sum()
        m_load += np.cross(centroid - p0, np.asarray(loads[cid], float))
    reach = float(np.linalg.norm(rec.nodes[rec.fields[tag]["nodes"]] - p0, axis=1).max())
    theta = _largest_bend(tris, n)
    tol = max(1e-9, 2 * (1 - math.cos(theta / 2)))
    scale = float(c["normal_force_n"]) * reach
    off = float(np.linalg.norm(m_contact + m_load))
    judge.check(name, off <= tol * scale, f"moment of the contact's pressure on {want['body']} {m_contact.tolist()} "
                f"N m and of its loads {m_load.tolist()} N m about {want['about_mm']} mm: off by {off:.3e} N m (gate "
                f"{tol:.3e} of normal_force_n times the farthest contact vertex, {scale:.3e} N m; theta "
                f"{math.degrees(theta):.2f} deg)")

# ---- the same-mesh reference -------------------------------------------------------------------

def _coords(rec, nodes):
    return {tuple(np.round(rec.nodes[n] * 1e12).astype(np.int64)) for n in nodes}


def _where(keys):
    def inside(q):
        pts = np.round(np.asarray(q).reshape(3, -1).T * 1e12).astype(np.int64)
        return np.array([tuple(p) in keys for p in pts]).reshape(np.asarray(q).shape[1:])
    return inside


def _true_normals(surfaces):
    """The contact normal for the reference at points x (3, q) of slave facets with outward normals n (3, q) and
    corners c (q, 3, 3): a closed-form surface's true normal at the point (turned to the facet's side) where the facet
    belongs to the surface (its three corners on it and the surface's normal at its centroid within 45 degrees of its
    own, as in _on_surfaces), as section 11.5 asks of a fitted face; the facet's own normal on a plane, on a surface
    marked "normal": "triangles" and elsewhere. The points lie on the straight facet, off a curved surface: the normal
    there is the surface's at the point (radial for a sphere or cylinder), as the engine's fitted surfaces give it."""
    def normal(x, own, corners):
        x, own = np.asarray(x, float).T, np.asarray(own, float).T
        out, done = own.copy(), np.zeros(len(x), dtype=bool)
        # whether a facet belongs to a surface is decided once per facet, from its flat normal (on a curved facet
        # the normal at a point can turn past 45 degrees within the facet)
        flat = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
        flat /= np.linalg.norm(flat, axis=1, keepdims=True)
        for s in surfaces:
            on = (_surface_distance(s, corners.reshape(-1, 3)).reshape(-1, 3) <= ON_SURFACE_M).all(axis=1)
            centre = _surface_normal(s, corners.mean(axis=1))
            on &= (np.abs(np.einsum("ij,ij->i", centre, flat)) >= math.cos(math.radians(45))) & ~done
            if s.get("normal") != "triangles":
                m = _surface_normal(s, x)
                m *= np.where(np.einsum("ij,ij->i", m, own) < 0, -1.0, 1.0)[:, None]
                out[on] = m[on]
            done |= on
        return out.T
    return normal


def reference_solve(model, rec, order, by_bodies=False, surfaces=None, curved=False, nnls=False):
    """The record's mesh solved again by cad_contact_reference.py with the document's supports, loads and contacts;
    ``by_bodies``: its solve_by_bodies (each body on its own, GMRES to a relative residual of 1e-10) in place of the
    direct solve of the whole system; ``surfaces``: the run's closed-form surfaces, whose true normals the contact
    conditions then use (None: each slave triangle's own normal)."""
    import cad_contact_reference as R
    bodies = [b["body"] for b in rec.doc["bodies"] if b["body"] in rec.names]
    index = {b: k for k, b in enumerate(bodies)}
    body_of_tet = np.array([index[rec.names[g]] for g in rec.regions])
    young = [model.material_of(b)["young_modulus"] for b in bodies]
    nu = [model.material_of(b)["poisson_ratio"] for b in bodies]
    edges = None
    if curved and rec.edge_nodes is not None:
        n = len(rec.nodes)
        edges = {k: rec.edge_nodes[v - n] for k, v in rec.edge_of.items()}
    P = R.Problem(rec.nodes, rec.tets, body_of_tet, young, nu, order, edge_nodes=edges)
    face_body = {}
    for ref in rec.faces:
        face_body[ref] = ref.split("/")[0]
    for c in rec.doc["conditions"]:
        for ref in c["faces"]:
            k = index[face_body[ref]]
            tris = rec.faces[ref]
            where = _where(_coords(rec, np.unique(tris)))
            if c["kind"] == "fixed":
                P.fix(k, where, [0, 1, 2])
            elif c["kind"] == "symmetry":
                p = rec.nodes[tris]
                n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]).sum(axis=0)
                axis = int(np.argmax(np.abs(n)))
                assert np.abs(n[axis]) > (1 - 1e-9) * np.linalg.norm(n), f"symmetry face {ref} not axis-aligned"
                P.fix(k, where, [axis])
            elif c["kind"] == "displacement":
                for a, key in enumerate(("dx", "dy", "dz")):
                    if key in c:
                        P.fix(k, where, [a], c[key] * 1e-3)
            elif c["kind"] == "force":
                P.force(k, where, [c["fx"], c["fy"], c["fz"]])
            elif c["kind"] == "pressure":
                P.pressure(k, where, c["pa"])
    for i in rec.doc["interfaces"]:
        if i["state"] != "contact":
            continue
        s, m = i["bodies"]
        tag = next(t for t in rec.fields if set(t[1:].split("|")) == {s, m})
        P.contact(index[s], index[m], _where(_coords(rec, rec.fields[tag]["nodes"])),
                  facet_normal=_true_normals(surfaces) if surfaces else None)
    # body by body only where the whole system did not fit: then a body's factors would not fit beside the rest either,
    # so each body is solved by CG with AMG
    return P, (R.solve_by_bodies(P, inner="amg") if by_bodies else R.solve(P, nnls_fallback=nnls))


def reference_overlap_mm(P, r):
    """How far the independent code's two sides pass through each other, as max_overlap_mm is defined (section 11.8,
    the overlaps of version 11): at each of the pair's coincident nodes (its vertices, and its edge nodes at order 2)
    max(0, -(u_master - u_slave) . n), n the area-weighted mean normal of the slave's facets of the pair that meet at
    that node; the largest over the nodes (mm). The displacement is the code's own."""
    worst = 0.0
    u = r["u"]
    for c in P.contacts:
        normal_sum, partner = {}, {}
        for j, (s_nodes, m_nodes) in enumerate(c["nodes"]):
            weighted = c["area"][j] * c["facet_normals"][j]       # the facet's area vector (its own normal)
            for s, m in zip(s_nodes, m_nodes):
                s, m = int(s), int(m)
                normal_sum[s] = normal_sum.get(s, 0.0) + weighted
                partner[s] = m
        for s, total in normal_sum.items():
            n = total / np.linalg.norm(total)
            d = u[partner[s]:partner[s] + 3] - u[s:s + 3]
            worst = max(worst, -float(np.dot(d, n)))
    return worst * 1e3

def half_reference(m, run, order, name, judge, surfaces=None):
    """The reference's largest gap (mm) on the run's model meshed at h/2, and its mesh in words; None if not run."""
    half = dict(run, h_mm=run["h_mm"] / 2)
    reply, doc, _ = m.reply(half)
    if not reply.get("ok"):
        judge.check(name, False, f"the run at h/2 was refused: {reply.get('code')} {reply.get('params')}")
        return None
    rec2 = Record(reply, doc)
    unknowns = 3 * (len(rec2.nodes) + (0 if rec2.edges is None else len(rec2.edges)))
    try:
        if unknowns > DIRECT_UNKNOWNS:
            raise MemoryError(f"{unknowns} unknowns, above the {DIRECT_UNKNOWNS} a direct solve fits")
        _, r2 = reference_solve(m, rec2, order, surfaces=surfaces)
        how = "direct"
    except Exception as exc:                 # SuperLU reports a failed allocation as a plain Exception
        if not isinstance(exc, MemoryError) and "memory" not in str(exc).lower() and "gssv" not in str(exc):
            raise
        print(f"  the direct reference at h/2 ({unknowns} unknowns) does not fit ({exc!r}); solving it body by body")
        try:
            _, r2 = reference_solve(m, rec2, order, by_bodies=True, surfaces=surfaces)
            how = f"body by body, {r2['inner']}, GMRES residual {r2['residual']:.2e}"
        except (RuntimeError, MemoryError, SystemError) as exc2:
            judge.skip(name, f"cannot run: the reference of the run at h/2 ({len(rec2.tets)} tetrahedra, about "
                       f"{unknowns} unknowns at order {order}) fits neither whole nor body by body ({exc2!r})")
            return None
    print(f"  the reference at h/2: {how}")
    return float(r2["gap"].max()) * 1e3, f"{len(rec2.tets)} tetrahedra, {unknowns} unknowns"


def same_mesh_reference(model, step, judge, results):
    from crosscheck import require_tool
    require_tool("scikit-fem")
    if step["label"] not in results:
        raise NotRun(f"its run {step['label']} did not give a record")
    rec, m, run = results[step["label"]]
    order = run["study"].get("element_order", 1)
    # "contact_normal": "surfaces": the reference's contact conditions along the run's surfaces' true normals, as the
    # server's (section 11.5); otherwise along each slave triangle's own normal
    surfaces = run.get("surfaces") if step.get("contact_normal") == "surfaces" else None
    try:
        P, r = reference_solve(m, rec, order, surfaces=surfaces, curved=bool(step.get("curved")),
                               nnls=bool(step.get("nnls_fallback")))
    except (KeyError, ValueError, AssertionError, StopIteration) as exc:
        judge.check(f"{step['label']} reference", False, f"not compared: the record's mesh cannot be read whole "
                    f"({exc!r})")
        return
    (tag,) = list(rec.fields)
    c = rec.contacts[tag]
    ref_force = float(r["normal_force"][0])
    ref_area = float(r["weight"][r["pressure"] > 0].sum()) * 1e6
    ref_umax = float(np.linalg.norm(r["u"][P.basis.nodal_dofs].T, axis=1).max()) * 1e3   # at the vertices
    rec_umax = float(np.linalg.norm(rec.u[:len(rec.nodes)], axis=1).max()) * 1e3           # at the vertices
    print(f"  reference ({r['iterations']} active-set steps): force {ref_force!r} N, pressing {int(r['active'].sum())} of {len(r['pressure'])}, area "
          f"{ref_area:.4f} mm2, largest |u| {ref_umax:.6e} mm, largest gap {r['gap'].max() * 1e3:.6e} mm; record: force "
          f"{c['normal_force_n']!r} N, pressing {c['pressing_vertices']} of {c['vertices']}, area {c['area_mm2']!r} mm2, "
          f"largest |u| {rec.umax * 1e3:.6e} mm, largest gap {c['max_gap_mm']!r} mm")
    e = step["expect"]
    edge = rec.largest_edge(tag) * 1e3
    for key, want in e.items():
        name = f"{step['label']} reference {key}"
        if key == "area_mm2":
            phrase = want["tol"]["abs"]
            if "10 mm" in phrase:                     # CT6: the 10 mm lift line times the largest slave edge
                bound, how = 10.0 * edge, f"one ring, 10 mm x {edge:.3f} mm"
            else:                                     # one ring: the slave triangles the reference's boundary crosses
                ring = ring_area_mm2(rec, tag, P, r)
                bound = max(ring, 1e-9 * ref_area)
                how = f"one ring, the {ring:.3f} mm2 of the slave triangles with pressing and open reference vertices"
            judge.check(name, abs(c["area_mm2"] - ref_area) <= bound, f"record {c['area_mm2']:.4f}, reference "
                        f"{ref_area:.4f} mm2 (gate {how} = {bound:.3f} mm2)")
        elif key == "pressing_vertices":
            judge.check(name, *pressing_agree(rec, tag, P, r))
        elif key == "max_gap_mm":
            stored = want.get("at_half_stored")
            g1 = float(r["gap"].max()) * 1e3
            if stored and os.environ.get("OPENPHYSICS_CONTACT_SOLVE_HALF") != "1":
                g2, tets = stored["max_gap_mm"], stored["mesh"]
                print(f"  the reference at h/2: stored ({stored['how']}; {stored['measured']})")
            else:
                got = half_reference(m, run, order, name, judge, surfaces)
                if got is None:
                    continue
                g2, tets = got
                if stored:
                    off = abs(g2 / stored["max_gap_mm"] - 1)
                    judge.check(f"{name} stored", off <= 1e-6, f"solved at h/2 {g2:.6e} mm, stored "
                                f"{stored['max_gap_mm']:.6e} mm, relative {off:.2e} (gate 1e-6)")
            tol = max(2 * abs(g2 - g1) / g1, 0.05)
            err = abs(c["max_gap_mm"] / g1 - 1)
            judge.check(name, err <= tol, f"record {c['max_gap_mm']:.6e} mm, reference {g1:.6e} mm (at h/2 {g2:.6e}, "
                        f"{tets}), relative {err:.3e} (gate twice the reference's change, at "
                        f"least 0.05: {tol:.4f})")
        elif key == "centre_of_pressure_x_mm":
            w, _ = rec.vertex_weights(tag)
            p = rec.fields[tag]["pressure"]
            x = rec.nodes[rec.fields[tag]["nodes"], 0] * 1e3
            got = float(np.sum(p * w * x) / np.sum(p * w))
            judge.check(name, abs(got - want["value"]) <= edge, f"{got:.4f} mm against {want['value']} mm "
                        f"(one edge {edge:.3f} mm)")
        elif key == "max_displacement_mm":
            err = abs(rec_umax / ref_umax - 1)
            judge.check(name, err <= want["tol"]["rel"], f"record {rec_umax:.6e}, reference {ref_umax:.6e} mm (at the "
                        "vertices), "
                        f"relative {err:.3e} (gate {want['tol']['rel']})")
        elif key in ("force_n", "shares_n"):
            ref_pv = _pressure_vector(rec, r["vertex"], r["pressure"])
            rec_pv = _pressure_vector(rec, rec.fields[tag]["nodes"], rec.fields[tag]["pressure"])
            centre, _, _, f_ref, _, _ = _triangle_forces(rec, tag, ref_pv)
            _, _, _, f_rec, _, _ = _triangle_forces(rec, tag, rec_pv)
            if key == "force_n":
                got, ref = np.asarray(c["force_n"], float), f_ref.sum(axis=0)
                off = float(np.linalg.norm(got - ref)) / float(np.linalg.norm(ref))
                judge.check(name, off <= want["tol"]["abs_of_norm"], f"record {got.tolist()} N, reference "
                            f"{ref.tolist()} N (-sum p n dA of its pressures), relative {off:.3e} (gate "
                            f"{want['tol']['abs_of_norm']})")
            else:
                s = want["split"]
                side = centre[:, s["axis"]] * 1e3 < s["at_mm"]
                comp = want["component"]
                for part, mask in (("below", side), ("above", ~side)):
                    a, b = float(f_rec[mask, comp].sum()), float(f_ref[mask, comp].sum())
                    off = abs(a / b - 1)
                    judge.check(f"{name} {part} {s['at_mm']} mm", off <= want["tol"]["rel"],
                                f"record {a!r} N, reference {b!r} N (component {comp}, from each one's pressures), "
                                f"relative {off:.3e} (gate {want['tol']['rel']})")
        elif key == "max_overlap_mm":
            ref_ovl = reference_overlap_mm(P, r)
            got = float(c["max_overlap_mm"])
            floor = PATCH_U * max(rec.umax * 1e3, 1e-300)
            off = abs(got - ref_ovl) / max(ref_ovl, floor)
            judge.check(name, abs(got - ref_ovl) <= want["tol"]["rel"] * max(ref_ovl, floor) or
                        max(got, ref_ovl) <= floor, f"record {got:.6e} mm, reference {ref_ovl:.6e} mm (its sides' "
                        f"passing at the coincident nodes), relative {off:.3e} (gate {want['tol']['rel']}, both at most "
                        f"1e-9 of the largest displacement passing)")
        elif key == "normal_force_n":
            err = abs(c["normal_force_n"] / ref_force - 1)
            judge.check(name, err <= want["tol"]["rel"], f"record {c['normal_force_n']!r}, reference {ref_force!r} N, "
                        f"relative {err:.3e} (gate {want['tol']['rel']})")
        elif key == "lateral_force_n":
            # the reference's force on the slave from its own rows (B^T p on the slave's nodes), against force_n,
            # across the axis (the load's direction, where statics fixes both)
            B, _, _, _ = P.contact_rows()
            g = B.T @ r["pressure"]
            slave = {int(x) for pair in P.contacts[0]["nodes"] for x in pair[0]}
            f_ref = np.array([sum(g[x + k] for x in slave) for k in range(3)])
            f_rec = np.asarray(c["force_n"], float)
            a = want["axis"]
            side_ref, side_rec = f_ref.copy(), f_rec.copy()
            side_ref[a] = side_rec[a] = 0.0
            off = float(np.linalg.norm(side_rec - side_ref)) / float(np.linalg.norm(side_ref))
            text = (f"record {f_rec.tolist()} N, reference {f_ref.tolist()} N: the force across axis {a} "
                    f"{float(np.linalg.norm(side_rec))!r} against {float(np.linalg.norm(side_ref))!r} N, apart by "
                    f"{off:.3e} of it (gate {want['tol']['rel']})")
            judge.check(name, off <= want["tol"]["rel"], text)
        elif key == "axisymmetric":
            # the record against the converged axisymmetric solution, each quantity within twice the same-mesh
            # reference's own difference from it (what the mesh allows, from a code that is not the server's)
            rec_band = _band_mean(rec, tag, _pressure_vector(rec, rec.fields[tag]["nodes"], rec.fields[tag]["pressure"]),
                                  want["axis"], want["band_mm"])
            ref_band = _band_mean(rec, tag, _pressure_vector(rec, r["vertex"], r["pressure"]), want["axis"],
                                  want["band_mm"])
            for what, got, mine, axi in (("normal_force_n", c["normal_force_n"], ref_force, want["force_n"]),
                                         (f"mean pressure y {want['band_mm'][0]:g} to {want['band_mm'][1]:g} mm",
                                          rec_band, ref_band, want["band_pressure_pa"])):
                gate = max(2 * abs(mine / axi - 1), want["floor"])
                err = abs(got / axi - 1)
                judge.check(f"{name} {what}", err <= gate, f"record {got!r}, axisymmetric {axi!r}, relative "
                            f"{err:.3e}; the same-mesh reference {mine!r}, relative {abs(mine / axi - 1):.3e} (gate "
                            f"twice it, at least {want['floor']}: {gate:.4f})")
        elif key == "if_mesh_not_whole":
            pass
        else:
            raise AssertionError(key)


def _band_mean(rec, tag, pv, axis, band_mm):
    """The mean of the pressure ``pv`` (linear on each slave triangle) over the slave triangles whose centroid lies in
    ``band_mm`` along ``axis``."""
    centre, area, _, _, _, tris = _triangle_forces(rec, tag, pv)
    y = centre[:, axis] * 1e3
    inside = (y >= band_mm[0]) & (y <= band_mm[1])
    return float((area[inside] * pv[tris[inside]].mean(axis=1)).sum() / area[inside].sum())


def _reference_pressing(rec, tag, P, r):
    keys = [tuple(np.round(rec.nodes[n] * 1e12).astype(np.int64)) for n in rec.fields[tag]["nodes"]]
    vx = P.mesh.p[:, r["vertex"]].T
    ref = {tuple(np.round(q * 1e12).astype(np.int64)): bool(a) for q, a in zip(vx, r["pressure"] > 0)}
    return np.array([ref.get(k, False) for k in keys])


def ring_area_mm2(rec, tag, P, r):
    """The area of the slave triangles that have both pressing and open vertices in the reference."""
    theirs = _reference_pressing(rec, tag, P, r)
    pos = {int(n): i for i, n in enumerate(rec.fields[tag]["nodes"])}
    tris, _ = rec.slave_triangles(tag)
    total = 0.0
    for t in tris:
        if len({bool(theirs[pos[int(n)]]) for n in t}) > 1:
            q = rec.nodes[t]
            total += 0.5 * float(np.linalg.norm(np.cross(q[1] - q[0], q[2] - q[0])))
    return total * 1e6


def pressing_agree(rec, tag, P, r):
    """The record's pressing vertices differ from the reference's only within one slave triangle of the boundary of
    the reference's pressing set."""
    keys = [tuple(np.round(rec.nodes[n] * 1e12).astype(np.int64)) for n in rec.fields[tag]["nodes"]]
    vx = P.mesh.p[:, r["vertex"]].T
    ref = {tuple(np.round(q * 1e12).astype(np.int64)): bool(a) for q, a in zip(vx, r["pressure"] > 0)}
    mine = rec.fields[tag]["pressure"] > 0
    theirs = np.array([ref.get(k, False) for k in keys])
    _, tris = rec.vertex_weights(tag)
    pos = {int(n): i for i, n in enumerate(rec.fields[tag]["nodes"])}
    boundary = set()
    for t in tris:
        idx = [pos[int(n)] for n in t]
        if len({bool(theirs[i]) for i in idx}) > 1:
            boundary |= set(idx)
    differ = np.flatnonzero(mine != theirs)
    outside = [int(i) for i in differ if i not in boundary]
    return not outside, f"{len(differ)} vertices differ, {len(outside)} of them away from the reference's boundary"


# ---- refusals ----------------------------------------------------------------------------------

def _flat(x):
    return [y for z in x for y in _flat(z)] if isinstance(x, list) else [x]


def _motion(entry_motion, centroid=None):
    """A rigid motion r(x) (x in mm) of version 11 section 9's kinds; ``other`` is the rotation vector and the
    translation of the group's centroid (mm)."""
    if entry_motion["kind"] == "other":
        w, t = np.asarray(entry_motion["rotation"], float), np.asarray(entry_motion["translation_mm"], float)
        return lambda x: t + np.cross(w, np.asarray(x) - centroid)
    e = np.eye(3)["xyz".index(entry_motion["axis"])]
    if entry_motion["kind"] == "translation":
        return lambda x: np.broadcast_to(e, np.shape(x))
    point = np.asarray(entry_motion["point_mm"], float)
    return lambda x: np.cross(e, np.asarray(x) - point)


def check_params(judge, label, got, want, tol_paths):
    def walk(g, w, path):
        if isinstance(w, str) and w in ("not gated", "certificate"):
            return True
        if isinstance(w, dict):
            return isinstance(g, dict) and set(g) == set(w) and all(walk(g[k], w[k], f"{path}/{k}") for k in w)
        if isinstance(w, list):
            return isinstance(g, list) and len(g) == len(w) and all(walk(a, b, f"{path}/{i}")
                                                                    for i, (a, b) in enumerate(zip(g, w)))
        if path.lstrip("/") in tol_paths:
            return abs(g - w) <= tol_paths[path.lstrip("/")]["abs"]
        if "/point_mm/" in path:             # a gated point: within 1e-6 mm (the corpus page's tolerances)
            return isinstance(g, (int, float)) and abs(g - w) <= 1e-6
        return g == w
    judge.check(label, walk(got, want, ""), f"got {json.dumps(got)}, want {json.dumps(want)}")


def certificate(model, judge, label, step, doc, got):
    """A contact_lifts motion checked as the balance's certificate (the step's certificate): a mesh of the same
    model, its pairs separated and every body held on one face that touches no other body (for meshing only; the case's
    own supports and loads are read from its document and found on that mesh's faces), gives the points it is judged
    at."""
    from simcase.studio import cad_replay, cad_study
    entry = got["free"][0]["moves"]
    named = [b for g in entry for b in g["bodies"]]
    want_bodies = step["params"]["bodies"]
    judge.check(f"{label} certificate moves_only", named == want_bodies and len(got["free"]) == 1,
                f"entry moves {named}, want only {want_bodies}")
    mesh_doc = copy.deepcopy(doc)
    replay = cad_replay.replay(mesh_doc)
    used = {f for i in replay.get("contacts", []) for f in _flat(i["faces"])}
    first = {b["id"]: next(f["reference"] for f in b["face_table"] if f["reference"] not in used)
             for b in replay["bodies"]}
    mesh_doc["interfaces"] = [dict(i, state="separated") if i["state"] == "contact" else i
                              for i in mesh_doc["interfaces"]]
    mesh_doc["conditions"] = [{"id": "bc80", "kind": "fixed", "faces": list(first.values()), "unresolved": []}]
    mesh_doc["studies"] = [{"id": STUDY, "name": "Mesh", "kind": "structural"}]
    reply = cad_study.run(mesh_doc, STUDY, step["h_mm"], None, jobs=T.Jobs())
    assert reply.get("ok"), reply
    rec = Record(reply, mesh_doc)
    motions = {}
    for g in entry:
        tets = rec.tets[np.isin(rec.regions, [rec.names.index(b) for b in g["bodies"]])]
        p = rec.nodes[tets] * 1e3
        vol = np.abs(np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])) / 6
        centroid = (p.mean(axis=1) * vol[:, None]).sum(axis=0) / vol.sum()
        given = g["motion"].get("centroid_mm") if isinstance(g["motion"], dict) else None
        if given is not None:                # the record's own reference point of an "other" motion
            print(f"  {g['bodies']}: centroid_mm {given} (the mesh's volume centroid {centroid.tolist()})")
            centroid = np.asarray(given, float)
        rot = g["motion"].get("rotation") if isinstance(g["motion"], dict) else None
        if rot is not None and abs(rot[1]) > 0 and g["motion"]["kind"] == "other":
            t = np.asarray(g["motion"]["translation_mm"], float)
            print(f"  hinge where r_z = 0 on y = centroid y: x = {centroid[0] + t[2] / rot[1]:.6f} mm")
        for b in g["bodies"]:
            motions[b] = _motion(g["motion"], centroid)

    def r_at(body, pts):
        return motions[body](pts * 1e3) if body in motions else np.zeros_like(pts)
    rmax = max(float(np.linalg.norm(r_at(b, rec.nodes[rec.body_nodes(b)]), axis=1).max()) for b in rec.names)
    work, scale = 0.0, 0.0
    for c in doc["conditions"]:
        for ref in c["faces"]:
            body = ref.split("/")[0]
            tris = rec.faces[ref]
            p = rec.nodes[tris]
            n2 = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
            area = 0.5 * np.linalg.norm(n2, axis=1)
            rmean = r_at(body, p.mean(axis=1))
            if c["kind"] == "force":
                F = np.array([c["fx"], c["fy"], c["fz"]])
                work += float(F @ (rmean * area[:, None]).sum(axis=0) / area.sum())
                scale += float(np.linalg.norm(F)) * rmax
            elif c["kind"] == "pressure":
                work += float(-c["pa"] * np.sum(0.5 * n2 * rmean))
                scale += c["pa"] * area.sum() * rmax
    judge.check(f"{label} certificate load_work", work > 1e-9 * scale, f"work {work:.6e} (scale {scale:.3e})")
    worst = 0.0
    for info in replay.get("contacts", []):
        entry_i = next((i for i in doc["interfaces"] if i["state"] == "contact"
                        and set(i["bodies"]) == set(info["bodies"])), None)
        if entry_i is None:
            continue
        s, m = entry_i["bodies"]
        ns, nm = rec.body_nodes(s), rec.body_nodes(m)
        master_at = {tuple(np.round(rec.nodes[n] * 1e12).astype(np.int64)) for n in nm}
        twins = {int(n) for n in ns if tuple(np.round(rec.nodes[n] * 1e12).astype(np.int64)) in master_at}
        tris, opp = tet_faces_on(rec.tets[rec.regions == rec.names.index(s)], twins)
        n = outward(rec.nodes, tris, opp)
        p = rec.nodes[tris]
        for k in range(3):
            close = np.einsum("ij,ij->i", r_at(m, p[:, k]) - r_at(s, p[:, k]), n)
            worst = min(worst, float(close.min()) if len(close) else 0.0)
    judge.check(f"{label} certificate closes_no_vertex", worst >= -1e-9 * rmax,
                f"least (r_m - r_s) . n_s {worst:.3e} (gate {-1e-9 * rmax:.3e})")
    moved = 0.0
    for c in doc["conditions"]:
        if c["kind"] not in SUPPORTS:
            continue
        for ref in c["faces"]:
            body = ref.split("/")[0]
            tris = rec.faces[ref]
            pts = rec.nodes[np.unique(tris)]
            r = r_at(body, pts)
            if c["kind"] == "fixed":
                moved = max(moved, float(np.abs(r).max()))
            elif c["kind"] == "displacement":
                comps = [a for a, key in enumerate(("dx", "dy", "dz")) if key in c]
                moved = max(moved, float(np.abs(r[:, comps]).max()) if comps else 0.0)
            else:
                p = rec.nodes[tris]
                n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]).sum(axis=0)
                moved = max(moved, float(np.abs(r @ (n / np.linalg.norm(n))).max()))
    judge.check(f"{label} certificate moves_no_support", moved <= 1e-9 * rmax,
                f"largest support motion {moved:.3e} (gate {1e-9 * rmax:.3e})")


def refused(model, step, judge, results):
    m = copy.deepcopy(model)
    if "document_version" in step:
        m.doc["version"] = step["document_version"]
    env = step.get("env", {})
    if any(isinstance(v, str) and v.startswith("the run's memory count minus 100") for v in env.values()):
        first, _, _ = m.reply(dict(step, env={k: "1" for k in env}))
        not_built(first)
        print(f"  first run at 1 MB: {first.get('code')} {json.dumps(first.get('params'))}")
        fp = first.get("params") or {}
        if first.get("code") == "CAD_MESH_LIMIT" and fp.get("reason") == "memory" and "estimate" in fp:
            # the mesh's own memory check (version 16 section 15.4) answers first at 1 MB; the contact count is read
            # from a run just above that estimate, which the case's phrase means by "a first run"
            first, _, _ = m.reply(dict(step, env={k: str(fp["estimate"] + 1) for k in env}))
            print(f"  run at {fp['estimate'] + 1} MB: {first.get('code')} {json.dumps(first.get('params'))}")
        need = (first.get("params") or {}).get("need_mb")
        if not isinstance(need, int) or need <= 101:
            judge.check(f"{step.get('why')} first run", False, f"no usable need_mb from a run at 1 MB: {first}")
            return
        step = dict(step, env={k: str(need - 100) for k in env})
    reply, doc, _ = m.reply(step)
    label = step.get("label") or step.get("why", "refusal")
    print(f"{label}: {reply.get('code')} path {reply.get('path')} params {json.dumps(reply.get('params'))}")
    if reply.get("ok"):
        if step.get("if_solved"):
            raise NotRun(f"{step['if_solved']}: it solved in {reply['record']['measured'].get('elapsed_s')} s")
        judge.check(label, False, f"solved, not refused (want {step['code']})")
        return
    not_built(reply)
    judge.check(f"{label} code", reply.get("code") == step["code"], f"{reply.get('code')} (want {step['code']})")
    if "path" in step:
        judge.check(f"{label} path", reply.get("path") == step["path"], f"{reply.get('path')} (want {step['path']})")
    if "params" in step:
        want = copy.deepcopy(step["params"])
        got = copy.deepcopy(reply.get("params") or {})
        for k, v in list(want.items()):
            if isinstance(v, str) and v.startswith("> "):        # "> 0" or "> <another params key>"
                bound = got.get(v[2:]) if v[2:] in got else float(v[2:])
                ok = isinstance(got.get(k), (int, float)) and isinstance(bound, (int, float)) and got[k] > bound
                judge.check(f"{label} {k}", ok, f"{got.get(k)} {v} ({bound})")
                want[k] = got.get(k)
            elif isinstance(v, str) and v == "as set":
                judge.check(f"{label} {k}", str(got.get(k)) == next(iter(step["env"].values())),
                            f"{got.get(k)} (set {next(iter(step['env'].values()))})")
                want[k] = got.get(k)
        check_params(judge, f"{label} params", got, want, step.get("params_tol", {}))
        if step.get("certificate") and got.get("free"):
            certificate(m, judge, label, step, doc, got)
    if "params_reason" in step:
        got = (reply.get("params") or {}).get("reason")
        judge.check(f"{label} reason", got == step["params_reason"], f"{got} (want {step['params_reason']})")
    if "params_bodies" in step:
        got = (reply.get("params") or {}).get("bodies")
        judge.check(f"{label} bodies", isinstance(got, list) and sorted(got) == sorted(step["params_bodies"]),
                    f"{got} (want {sorted(step['params_bodies'])})")
    if "free_count" in step:
        got = (reply.get("params") or {}).get("free")
        judge.check(f"{label} free", isinstance(got, list) and len(got) == step["free_count"],
                    f"{len(got) if isinstance(got, list) else got} entries (want {step['free_count']})")
    if "params_name" in step:
        values = [v for v in _flat(_leaves(reply.get("params") or {})) if isinstance(v, str)]
        a, b = step["params_name"]["pair"]
        judge.check(f"{label} names the pair", any(v in (f"~{a}|{b}", f"~{b}|{a}") for v in values),
                    f"string values of params: {values}")
        for body in step["params_name"]["bodies"]:
            judge.check(f"{label} names {body}", body in values, f"string values of params: {values}")
    if "duration_at_most_s" in step:
        d = (reply.get("params") or {}).get("duration_s")
        judge.check(f"{label} duration_s", isinstance(d, (int, float)) and d <= step["duration_at_most_s"],
                    f"{d} s (at most {step['duration_at_most_s']} s)")
    if "when" in step:
        print(f"  when: {step['when']} (not observable from the reply)")


# ---- comparisons -------------------------------------------------------------------------------

def _strip(x):
    if isinstance(x, dict):
        return {k: _strip(v) for k, v in x.items() if k not in NOT_COMPARED}
    if isinstance(x, list):
        return [_strip(v) for v in x]
    return x


def _differences(a, b, path="", out=None, limit=8):
    out = [] if out is None else out
    if len(out) >= limit:
        return out
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k} only in {'first' if k in a else 'second'}")
            else:
                _differences(a[k], b[k], f"{path}/{k}", out, limit)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            _differences(x, y, f"{path}/{i}", out, limit)
    elif a != b:
        out.append(f"{path}: {str(a)[:80]} != {str(b)[:80]}")
    return out


def records_equal(model, step, judge, results):
    replies = []
    for entry in step["interfaces"]:
        reply, _, _ = model.reply(step, interfaces=[entry])
        not_built(reply)
        if not reply.get("ok"):
            judge.check(step["label"], False, f"{entry['state']}: refused {reply.get('code')} "
                        f"{json.dumps(reply.get('params'))}: {reply.get('refused')}")
            return
        replies.append(reply["record"])
    a, b = (_strip(r) for r in replies)
    diff = _differences(a, b)
    judge.check(f"{step['label']} bit for bit", not diff, "equal" if not diff else "; ".join(diff))
    judge.check(f"{step['label']} mesh key", replies[0].get("mesh_key") == replies[1].get("mesh_key"),
                f"{replies[0].get('mesh_key')} / {replies[1].get('mesh_key')}")
    named = json.dumps(replies[0].get("values", {})).count('"contact"')
    print(f"  the contact run's values name 'contact' {named} times")


def compare_runs(step, judge, results):
    (a, _, _), (b, _, _) = (results[x] for x in step["labels"])
    if a.u.shape != b.u.shape:
        judge.check(f"compare {step['labels']}", False, "meshes differ")
        return
    err = float(np.abs(a.u - b.u).max())
    bound = step["tol"]["abs_of_max"] * a.umax
    judge.check(f"compare {step['labels']}", err <= bound, f"largest difference {err:.3e} m (gate {bound:.3e})")


def sweep(model, step, judge, results):
    """The sweep through the server's routes; each point's summary against the single run of its document, bit for
    bit, and the point of 10 MPa judged as CT1."""
    from simcase.studio import cad_study, cad_sweep
    doc, sid = model.document(step["study"], step_interfaces(step))
    cid = next(c["id"] for c in doc["conditions"] if c["kind"] == "pressure")
    entry = {"id": SWEEP, "name": "Sweep", "kind": "sweep", "study": sid,
             "parameter": dict(step["sweep"]["parameter"], condition=cid), "values": list(step["sweep"]["values"])}
    doc["studies"].append(entry)
    view = T.job(doc, SWEEP, step["h_mm"])
    if view.get("status") != "done":
        judge.check(step["label"], False, json.dumps({k: view.get(k) for k in ("status", "code", "params", "refused")}))
        return
    for k, point in enumerate(view["record"]["values"]["points"]):
        single = cad_sweep.sweep_point(doc, entry, k)
        reply = cad_study.run(single, sid, step["h_mm"], None, jobs=T.Jobs())
        if point.get("status") != "done" or not reply.get("ok"):
            judge.check(f"{step['label']} point {k}", False, f"point {point.get('status')}, single "
                        f"{reply.get('code')} {reply.get('params')}")
            continue
        mine = [(n, float(v).hex() if isinstance(v, float) else v) for n, v in point["summary"]]
        theirs = [(n, float(v).hex() if isinstance(v, float) else v) for n, v in cad_sweep.record_summary(reply["record"])]
        judge.check(f"{step['label']} point {k} ({point['value']})", mine == theirs,
                    "summary bit for bit as the single run" if mine == theirs else f"{mine} != {theirs}")
        if point["value"] == 1e7:
            check_run(model, judge, Record(reply, single), step["expect"]["point_1e7"], f"{step['label']} 1e7", results)


# ---- the case ----------------------------------------------------------------------------------

def run_case(cid):
    case = CASES[cid]
    judge = Judge(cid)
    if case.get("start") is None and "parts" not in case:
        why = {"CT10": "compares other corpora on two builds (records_unchanged, run separately)",
               "CT13": "an imported STEP file at order 2"}.get(cid, "not handled by this runner yet")
        judge.skip(cid, why)
        return judge
    model = AssemblyModel(case["parts"]) if "parts" in case else Model(case["start"])
    results = {}
    for step in case["steps"]:
        op = step["op"]
        label = step.get("label", op)
        try:
            if step.get("deferred"):
                raise NotRun(f"deferred: {step['deferred']}")
            if op == "set_material":
                model.set_material(step)
            elif op == "set_condition":
                model.set_condition(step)
            elif op == "set_interface":
                model.set_interface(step)
            elif op == "start":
                model.start(step["fixture"])
            elif op in ("add_instance", "add_constraint", "set_body"):
                getattr(model, op)(step)
            elif op == "run":
                run_step(model, step, judge, results)
            elif op == "refused":
                refused(model, step, judge, results)
            elif op == "same_mesh_contact_reference":
                same_mesh_reference(model, step, judge, results)
            elif op == "records_equal":
                records_equal(model, step, judge, results)
            elif op == "compare_runs":
                if all(x in results for x in step["labels"]):
                    compare_runs(step, judge, results)
                else:
                    raise NotRun(f"a run of {step['labels']} gave no record")
            elif op == "ratio":
                keys = [f"{x}.tip" for x in step["of"]]
                if not all(k in results for k in keys):
                    raise NotRun("a run it divides gave no record")
                got = results[keys[0]] / results[keys[1]]
                judge.value(f"ratio {step['of']}", got, step["value"], step["tol"])
            elif op == "sweep":
                sweep(model, step, judge, results)
            else:
                raise AssertionError(op)
        except NotRun as why:
            judge.skip(label, str(why))
    return judge


@pytest.mark.parametrize("cid", RUN)
def test_case(native, cid):
    judge = run_case(cid)
    failed = [r for r in judge.rows if r[1] == "failed"]
    skipped = [r for r in judge.rows if r[1] == "not run"]
    print(f"{cid}: {sum(r[1] == 'passed' for r in judge.rows)} passed, {len(failed)} failed, {len(skipped)} not run")
    assert not failed, failed
    if skipped:
        pytest.skip(f"{len(skipped)} steps not run: " + "; ".join(f"{a}: {c}" for a, _, c in skipped))
