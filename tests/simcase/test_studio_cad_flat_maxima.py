# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record's optional ``flat_maxima`` (cad_document_v16.md section 22): a body whose largest von Mises stress sits in a
near-flat element. The rule is tested on meshes made by hand; the runs, which need the CAD worker and the compiled mesher,
raise the shape limit to just above the element that holds their maximum, since a sound mesh has no near-flat one there."""
import base64
import copy
import json
import subprocess
from pathlib import Path
from types import SimpleNamespace

import cad_worker
import numpy as np
import pytest

import test_studio_cad_assembly_runs as assembly_runs
import test_studio_cad_curved as curved
import test_studio_cad_order2_limits as O
import test_studio_cad_thermoelastic as thermoelastic
from simcase.studio import cad_runs, cad_structure, cad_study, cad_sweep
from test_studio_cad_stiff_cells import BENT, FIXED, PUSH, read, record_of, structural
from test_studio_cad_structure import AXIAL, Jobs, heated, native  # noqa: F401

STATIC = Path(cad_study.__file__).parent / "static"
KEY = "max_von_mises_without_flat_pa"
REGULAR = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float)
FLAT = REGULAR * [1, 1, 1e-3]
#: the flat element in m, away from any face: its long edges are the diagonals of a square of side 2
NEAR = dict(faces=[], touched=0, longest_edge_mm=pytest.approx(2e3 * 2 ** 0.5), shortest_edge_mm=pytest.approx(2e3, rel=1e-5))


def mesh_of(*bodies):
    """Separate tetrahedra (each its own four corners) in bodies ``b0``, ``b1``, ..."""
    corners = [t for b in bodies for t in b]
    return SimpleNamespace(nodes=np.concatenate(corners), cells=np.arange(4 * len(corners)).reshape(-1, 4),
                           regions=np.concatenate([np.full(len(b), i) for i, b in enumerate(bodies)]),
                           bodies=[f"b{i}" for i in range(len(bodies))], exposed={})


def test_the_shape_is_one_for_a_regular_tetrahedron_and_falls_to_zero():
    corner = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    mesh = mesh_of([REGULAR, REGULAR * 1e-6 + 5, corner, FLAT, REGULAR * [1, 1, 0]])
    shapes = cad_structure.tetrahedron_shapes(mesh.nodes, mesh.cells)
    # 6 sqrt(2) V / L³: a cube's corner has V = 1/6 and L = sqrt(2), so 1/2; the flattened one V = 8e-3/3, L = 2 sqrt(2)
    assert shapes == pytest.approx([1, 1, 0.5, 1e-3, 0], abs=1e-9)
    ten = np.hstack([mesh.cells, np.zeros((len(mesh.cells), 6), dtype=int)])
    assert np.array_equal(cad_structure.tetrahedron_shapes(mesh.nodes, ten), shapes)


def test_only_a_body_whose_largest_stress_is_in_a_flat_element_is_noted():
    mesh = mesh_of([REGULAR, FLAT, REGULAR, FLAT], [FLAT, REGULAR], [REGULAR])
    vm = np.array([3.0, 9.0, 0.1 + 0.2, 4.0, 5.0, 7.0, 8.0])
    found = cad_structure.flat_maxima(mesh, vm)
    assert found == dict(shape_limit=0.05, bodies=dict(b0={"shape": pytest.approx(1e-3), "elements": 2, **NEAR, KEY: 3.0}))
    assert list(found["bodies"]["b0"]) == ["shape", "elements", *NEAR, KEY]
    assert cad_structure.flat_maxima(mesh, np.array([9.0, 8, 1, 1, 5, 7, 8])) is None
    # bit for bit the largest of the others
    vm[[0, 2]] = 0.1, 0.1 + 0.2
    assert cad_structure.flat_maxima(mesh, vm)["bodies"]["b0"][KEY] == 0.1 + 0.2


def test_an_equal_value_in_a_sound_element_or_a_drop_too_small_says_nothing(monkeypatch):
    mesh = mesh_of([FLAT, REGULAR])
    assert cad_structure.flat_maxima(mesh, np.array([5.0, 5.0])) is None
    assert cad_structure.flat_maxima(mesh, np.array([0.0, 0.0])) is None
    at = 1 - cad_structure.FLAT_DROP
    assert cad_structure.flat_maxima(mesh, np.array([1.0, at + 1e-6])) is None
    assert cad_structure.flat_maxima(mesh, np.array([1.0, at - 1e-6]))["bodies"]["b0"][KEY] == at - 1e-6
    monkeypatch.setattr(cad_structure, "FLAT_DROP", 0.0)   # the rule does not lean on the constant
    assert cad_structure.flat_maxima(mesh, np.array([5.0, 5.0])) is None
    assert cad_structure.flat_maxima(mesh, np.array([4.0, 5.0])) is None


def test_a_body_of_flat_elements_only_has_no_other_value():
    found = cad_structure.flat_maxima(mesh_of([FLAT, FLAT], [REGULAR]), np.array([5.0, 6.0, 1.0]))
    assert found["bodies"] == dict(b0=dict(shape=pytest.approx(1e-3), elements=2, **NEAR))


def test_the_faces_near_an_element_are_those_it_touches_then_its_neighbours():
    """Four elements in a row, each on the last three vertices of the one before; another body beside them at vertex 0."""
    cells = np.array([[0, 1, 2, 3], [1, 2, 3, 4], [2, 3, 4, 5], [3, 4, 5, 6], [0, 7, 8, 9]])
    exposed = {"b0/x/far": np.array([[4, 5, 6]]), "?b0/2": np.array([[0, 1, 3]]), "b0/x/here": np.array([[0, 1, 2]]),
               "b0/x/there": np.array([[3, 4, 6]]), "b1/y/other": np.array([[0, 7, 8]])}
    mesh = SimpleNamespace(cells=cells, regions=np.array([0, 0, 0, 0, 1]), bodies=["b0", "b1"], exposed=exposed)
    assert cad_structure.faces_near(mesh, 0) == (["b0/x/here", "b0/x/there", "b0/x/far"], 2)
    assert cad_structure.faces_near(mesh, 4) == (["b1/y/other"], 1)
    mesh.exposed = {"b0/x/end": np.array([[10, 11, 12]])}                       # beyond the neighbours
    assert cad_structure.faces_near(mesh, 0) == ([], 0)


def solved_here(doc, monkeypatch, h=2.0, raised=True):
    """A run's record, solved in this process, with the limit just above the shape of the element that holds the largest
    stress of the record's first body (``raised``)."""
    def once():
        checked = cad_study.check(doc, "study99", h, None)
        assert "refusal" not in checked, checked
        meshed = cad_study.mesh_run(checked, Jobs())
        solved = cad_study.solve(meshed["volume"], meshed["inputs"])
        assert "refused" not in solved, solved
        return cad_study.record("0" * 32, doc, checked["study"], meshed["built"], solved,
                                checked["prepared"]["solid"], meshed["meshes"])
    record = once()
    assert "flat_maxima" not in record
    if not raised:
        return record
    _, vm, shapes, regions = elements(record)
    mine = np.flatnonzero(regions == 0)
    monkeypatch.setattr(cad_structure, "FLAT_SHAPE", float(np.nextafter(shapes[mine[vm[mine].argmax()]], 1)))
    monkeypatch.setattr(cad_structure, "FLAT_DROP", 0.0)
    noted = once()
    assert {k: v for k, v in noted.items() if k != "flat_maxima"} == record
    return noted


def elements(record):
    def array(name, dtype, width=None):
        value = record["field"][name]
        value = np.frombuffer(base64.b64decode(value[-1] if isinstance(value, list) else value), dtype=dtype)
        return value if width is None else value.reshape(-1, width)
    nodes, cells = array("nodes_m", "<f8", 3), array("tetrahedra", "<u4", 4)
    regions = array("regions", "<u4") if "regions" in record["field"] else np.zeros(len(cells), dtype=int)
    return cells, array("von_mises_pa", "<f8"), cad_structure.tetrahedron_shapes(nodes, cells), regions


def check_note(record):
    """The note of the record's first body against the record's own field, bit for bit."""
    noted, values = record["flat_maxima"], record["values"].get("structure", record["values"])
    body = next(iter(values["bodies"]))
    _, vm, shapes, regions = elements(record)
    mine = regions == 0
    sound = mine & ~(shapes < noted["shape_limit"])
    assert noted["bodies"][body][KEY] == vm[sound].max() < values["bodies"][body]["max_von_mises_pa"] == vm[mine].max()
    assert noted["bodies"][body]["elements"] == int((mine & ~sound).sum())
    entry, field = noted["bodies"][body], record["field"]
    assert entry["faces"] and set(entry["faces"]) <= set(field["boundary_faces"])
    assert 0 < entry["shortest_edge_mm"] <= entry["longest_edge_mm"] < 20
    return body


@pytest.mark.parametrize("order", (1, 2))
def test_a_run_says_it_and_keeps_every_value(native, monkeypatch, order):  # noqa: F811
    record = solved_here(structural(BENT, dict(element_order=order)), monkeypatch)
    check_note(record)
    keys = list(record)
    assert keys[keys.index("flat_maxima") - 1] == ("stiff_cells" if order == 1 else "versions")
    after = [k for k in keys[keys.index("flat_maxima") + 1:] if k != "held_edge_maxima"]             # section 26's note
    assert after[0] == "values"
    assert read([record]) == [True]


def test_curved_edges_and_several_meshes_say_it_too(native, monkeypatch):  # noqa: F811
    record = solved_here(structural(BENT, dict(element_order=2, element_shape="curved")), monkeypatch)
    check_note(record)
    monkeypatch.undo()
    study = dict(kind="thermo_structural", reference_kelvin=300, mesh=dict(h_mm=1.7), heat_mesh=dict(h_mm=2.0))
    record = solved_here(dict(heated(study, [FIXED, dict(PUSH, fz=1000.0)]), version=16), monkeypatch)
    check_note(record)
    noted = cad_runs.noted(dict(ok=True, record=record), [dict(contact="~a|b", status="ambiguous", state="bonded")])["record"]
    # the five optional keys after the versions, in their order
    assert list(noted)[list(noted).index("versions"):][:7] == ["versions", "unconfirmed_contacts", "stiff_cells", "flat_maxima",
                                                             "held_edge_maxima", "transfers", "values"]
    assert read([record, noted]) == [True, True]


def test_the_load_time_of_a_thermoelastic_run_and_the_listed_bodies(native, monkeypatch):  # noqa: F811
    mat = dict(thermoelastic.SYNTHETIC)
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98",
                 coupling=dict(thermoelastic=True, tolerance_k=1e-9, relaxation=0.5))
    doc = thermoelastic.v14([dict(FIXED), dict(id="bc90", kind="fixed_temperature", kelvin=350.0, faces=PUSH["faces"])], study, mat,
                            also=[thermoelastic.HEAT])
    record = solved_here(doc, monkeypatch)
    assert record["result"] == "cad-structural-v3" and len(record["field"]["von_mises_pa"]) > 1
    check_note(record)                                    # the last saved time is the load time
    monkeypatch.undo()
    monkeypatch.setattr(cad_study, "BODIES_BUILT", frozenset({"structural", "thermo_structural"}))
    part = "body3/extrude2/sketch1/"
    doc = O.bimetal_cantilever(2.0, element_order=1)
    doc = dict(doc, studies=[dict(id="study99", name="S", kind="structural", bodies=["body3"])],
               conditions=[dict(id="bc1", kind="fixed", faces=[part + "side/left"], unresolved=[]),
                           dict(id="bc2", kind="force", fx=0, fy=0, fz=-10.0, faces=[part + "side/right"], unresolved=[])])
    assert check_note(solved_here(doc, monkeypatch)) == "body3"


def test_an_assembly_names_the_instances_body(native, monkeypatch):  # noqa: F811
    left, right = [assembly_runs.LEFT.format(i) for i in (1, 2)], [assembly_runs.RIGHT.format(i) for i in (1, 2)]
    doc = assembly_runs.assembly([dict(id="inst1", part="partdef1"),
                                  dict(id="inst2", part="partdef1", placement=dict(translation=[0, 0, 5]))], {},
                                 [("fixed", left, {}), ("force", right, dict(fx=0, fy=0, fz=-100.0))],
                                 [dict(id="study99", name="S", kind="structural")])
    record = solved_here(doc, monkeypatch)
    assert check_note(record) == "inst1:body3" and set(record["flat_maxima"]["bodies"]) <= {"inst1:body3", "inst2:body3"}
    assert f"bodies/inst1:body3/{KEY}" in dict(cad_sweep.record_summary(record))
    assert read([record]) == [True]


def test_a_sound_run_says_nothing(native):  # noqa: F811
    pull = dict(id="bc84", kind="force", fx=1000.0, fy=0, fz=0, faces=PUSH["faces"])
    for order in (1, 2):
        for conditions in (AXIAL + [pull], BENT):
            assert "flat_maxima" not in record_of(structural(conditions, dict(element_order=order)))
    # a 60 x 40 x 5 mm plate with a hole of 8 mm, pulled: its largest stress is at the hole, in a sound element
    doc, _ = curved.plate([(20, 20, 8, "through")], [], [])
    find = curved.faces(doc)
    conditions = [dict(kind="fixed", faces=find("body3", "plane", 0, 0.0)),
                  dict(kind="pressure", pa=-1e7, faces=find("body3", "plane", 0, 60.0))]
    for shape, order in (("curved", 2), (None, 2), (None, 1)):
        model = curved.study(doc, conditions, "structural", shape=shape)
        model["studies"][0]["element_order"] = order
        record = record_of(model, 3.0)
        assert "flat_maxima" not in record and record["values"]["bodies"]["body3"]["max_von_mises_pa"] > 1.5e7


@pytest.fixture(scope="module")
def noted():
    """A bent plate's record with a note as a run would write it."""
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    record = record_of(structural(BENT))
    [body] = record["values"]["bodies"]
    note = dict(shape_limit=0.05, bodies={body: {"shape": 0.01, "elements": 3,
                                                 KEY: record["values"]["bodies"][body]["max_von_mises_pa"] / 2}})
    return {k: v for key, value in record.items()
            for k, v in ([(key, value), ("flat_maxima", note)] if key == "stiff_cells" else [(key, value)])}


def test_studio_refuses_a_malformed_one_or_another_place(noted):
    note, bad = noted["flat_maxima"], []
    [body] = note["bodies"]
    entry, without = note["bodies"][body], {k: v for k, v in noted.items() if k != "flat_maxima"}
    assert read([noted, without, dict(noted, flat_maxima=dict(note, bodies={body: dict(shape=0.01, elements=3)}))]) == [True] * 3
    top = noted["values"]["bodies"][body]["max_von_mises_pa"]
    for change in (dict(shape=0.05), dict(shape=-1), dict(shape=None), dict(elements=0), dict(elements=1.5), {KEY: top}, {KEY: None},
                   dict(more=1)):
        bad.append(dict(noted, flat_maxima=dict(note, bodies={body: dict(entry, **change)})))
    near = dict(faces=[f"{body}/x/1", f"{body}/x/2"], touched=1, longest_edge_mm=3.0, shortest_edge_mm=0.2)
    placed = lambda **change: dict(noted, flat_maxima=dict(note, bodies={body: {**dict(shape=0.01, elements=3), **near, **change, KEY: entry[KEY]}}))
    assert read([placed(), placed(faces=[], touched=0)]) == [True] * 2
    bad += [placed(**change) for change in (dict(faces=None), dict(faces=[f"{body}/x/1"] * 2), dict(faces=["body99/x/1"]), dict(faces=[1]), dict(touched=3), dict(touched=-1), dict(touched=None),
                                            dict(longest_edge_mm=0.1), dict(shortest_edge_mm=0), dict(shortest_edge_mm=None))]
    for change in (dict(bodies={}), dict(bodies=dict(body99=entry)), dict(shape_limit=0), dict(shape_limit=1), dict(more=1)):
        bad.append(dict(noted, flat_maxima=dict(note, **change)))
    bad += [dict(noted, flat_maxima=None), dict(without, flat_maxima=note)]
    bad.append({k: v for key, value in without.items()
                for k, v in ([("flat_maxima", note), (key, value)] if key == "stiff_cells" else [(key, value)])})
    assert read(bad) == [False] * len(bad)


def studio(name, records):
    script = (f"import('{(STATIC / 'workspace-cad-summary.mjs').as_uri()}').then(async M=>{{const fs=await import('node:fs');"
              f"console.log(JSON.stringify(JSON.parse(fs.readFileSync(0,'utf8')).map(r=>M.{name}(r))));}})")
    try:
        done = subprocess.run(["node", "-e", script], input=json.dumps(records), capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_the_summary_gains_its_lines_at_the_end_and_changes_no_other(noted):
    note = noted["flat_maxima"]
    [body] = note["bodies"]
    plain = {k: v for k, v in noted.items() if k != "flat_maxima"}
    value, own = note["bodies"][body][KEY], noted["values"]["bodies"][body]
    base = cad_sweep.record_summary(plain)
    assert cad_sweep.record_summary(noted) == [*base, [KEY, value], [f"bodies/{body}/{KEY}", value]]
    assert cad_sweep.summary_unit(KEY) == cad_sweep.summary_unit(f"bodies/{body}/{KEY}") == "Pa"
    assert cad_sweep.summary_csv(noted).startswith(cad_sweep.summary_csv(plain))

    def with_other(peak, entry=None):
        r = copy.deepcopy(noted)
        r["values"]["bodies"]["body9"] = dict(own, max_von_mises_pa=peak)
        if entry is not None:
            r["flat_maxima"]["bodies"]["body9"] = entry
        return r
    top = own["max_von_mises_pa"]
    line = [f"bodies/{body}/{KEY}", value]
    cases = [(with_other(2 * top), [line]),                                       # the largest is a sound body's
             (with_other(0.75 * top), [[KEY, 0.75 * top], line]),                 # below the noted one's, above its other value
             (with_other(2 * top, dict(shape=0.0, elements=9)), [line]),          # a body with no other element
             (with_other(2 * top, {"shape": 0.0, "elements": 9, KEY: top}), [[KEY, top], line, [f"bodies/body9/{KEY}", top]])]
    for record, end in cases:
        assert cad_sweep.record_summary(record)[-len(end):] == end
        assert len(cad_sweep.record_summary(record)) == len(base) + 4 + len(end)
    records = [plain, noted, *[r for r, _ in cases]]
    assert studio("cadRecordSummary", records) == [cad_sweep.record_summary(r) for r in records]
    assert studio("cadSummaryCsv", records) == [cad_sweep.summary_csv(r) for r in records]


def test_a_sweeps_table_leaves_the_other_points_blank(noted):
    plain = {k: v for k, v in noted.items() if k != "flat_maxima"}

    def sweep(*records):
        return dict(values=dict(points=[dict(value=i, status="done", summary=cad_sweep.record_summary(r))
                                        for i, r in enumerate(records)]))
    header, first, second = cad_sweep.sweep_csv(sweep(plain, noted)).splitlines()
    assert header.split(",")[-2:] == [KEY, f"bodies/{next(iter(noted['flat_maxima']['bodies']))}/{KEY}"]
    assert first.endswith(",,") and not second.endswith(",")
    assert KEY not in cad_sweep.sweep_csv(sweep(plain, plain))
    both = [sweep(plain, noted), sweep(noted, plain), sweep(plain, plain)]
    assert studio("cadSweepCsv", both) == [cad_sweep.sweep_csv(s) for s in both]
