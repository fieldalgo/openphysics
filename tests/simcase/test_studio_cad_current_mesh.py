# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``current_mesh`` beside a CAD run's record (cad_document_v17.md section 15): a current that turns or crowds faster than the elements
can follow, by the judgement of ``W-CURRENT-RESOLUTION`` (``test_current_resolution.py``), and the note of section 13 where a
conductor meets an electrode along an edge only, in the model that was reported."""
import json
import subprocess
from types import SimpleNamespace

import numpy as np
import pytest

import test_studio_cad_study as cad
from simcase import unresolved_current
from simcase.studio import cad_amounts, cad_contact_area, cad_current, cad_study
from test_studio_cad_contact_area import STATIC, TABLE, TIMES, blocks, nothing_kept, read, record_of  # noqa: F401
from test_studio_cad_study import native  # noqa: F401

NOTE, AREA = cad_current.KEY, cad_contact_area.KEY


def model(places, monkeypatch, sigma, hot, cold, study=None, **entry):
    """Blocks with one conductivity each (None: an insulator); ``hot`` and ``cold`` are (block, side), "end" its top."""
    made, sides = blocks(places)
    monkeypatch.setitem(cad.FIXTURES, "blocks", made)
    study = study or dict(kind="electric")

    def face(block, side):
        if side != "end":
            return sides[block][1][side]
        body, extrude, sketch, *_ = sides[block][1]["low"].split("/")
        return f"{body}/{extrude}/{sketch}/end"
    ends = [dict(id="bc91", kind="potential", volts=1e-3, faces=[face(*f) for f in hot]), dict(id="bc92", kind="potential", volts=0.0, faces=[face(*f) for f in cold])]
    if study["kind"] != "electric":
        ends.append(dict(id="bc94", kind="fixed_temperature", kelvin=300.0, faces=[face(*f) for f in (*hot, *cold)]))
    doc = cad.document("blocks", ends, study, bodies=[dict(body=body, material=f"mat{90 + i}") for i, (body, _) in enumerate(sides)],
                       materials=[cad.material(f"mat{90 + i}", **({} if s is None else dict(electrical_conductivity=s))) for i, s in enumerate(sigma)])
    return dict(doc, version=17, **entry)


def reported(monkeypatch, apart=False):
    """The model of section 15: the electrode's corner is also a corner of the good conductor ``body15``."""
    pair = dict(interfaces=[dict(bodies=["body12", "body15"], state="separated")]) if apart else {}
    return model([(0, 2, 0, 2), (0, 1, 2, 3), (1, 2, 2, 3), (2, 3, 0, 2), (2, 3, 2, 3)], monkeypatch, [1e4, 1e7, None, 1e5, 1e7],
                 [(0, "end")], [(3, "right"), (4, "right")], **pair)


def elbow(monkeypatch, sigma=1e6, **more):
    """A bar that turns a corner, which 0.5 mm does not hold."""
    return model([(0, 3, 0, 1), (2, 3, 1, 3)], monkeypatch, [sigma, sigma], [(0, "left")], [(1, "left")], **more)


@pytest.mark.parametrize("apart", [False, True])
def test_the_reported_model_is_told(native, monkeypatch, apart):  # noqa: F811
    record = record_of(reported(monkeypatch, apart))
    assert record[AREA]["bodies"] == ["body15"] and record[AREA]["at_mm"] == pytest.approx([2, 2, 0.25]) and record[AREA]["share"] > 0.85
    assert cad_current.of_record(record) is None                                            # one note, not two of the same numbers
    assert cad_current.of_record({k: v for k, v in record.items() if k != AREA})["error"] > 0.3
    (taken, words, _last), = read([record])
    assert taken and words.startswith("body15 touches an electrode, or another part of itself, only along an edge or at a point, near (2, 2, 0.25) mm")
    assert "Give the electrode a face of body15 there, or keep the two apart, and run again." in words


def test_the_judgement_is_that_of_the_documents_and_no_record_holds_it(native, monkeypatch):  # noqa: F811
    record = record_of(elbow(monkeypatch))
    before = json.dumps(record)
    answer = cad_current.beside(dict(ok=True, record=record))
    assert json.dumps(record) == before and list(answer) == ["ok", "record", NOTE] and answer["record"] is record
    note, checked = answer[NOTE], cad_study.check(record["document"], "study99", 0.5, None)
    meshed = cad_study.mesh_run(checked, cad.Jobs())
    mesh = cad_study.Mesh(meshed["volume"], meshed["inputs"])
    solution, _, _ = cad_study.solve_electric(mesh, meshed["inputs"])
    held = np.unique(np.concatenate([mesh.exposed[f].ravel() for c in record["document"]["conditions"] for f in c["faces"]]))
    error, cell, _longest, times = unresolved_current(
        SimpleNamespace(nodes=mesh.nodes, num_nodes=len(mesh.nodes), tets=mesh.cells), 1e6, solution.current_density, solution.electric_potential, held)
    assert note["error"] == pytest.approx(error, rel=1e-9) and 0.03 < error < 0.1
    assert note["at_mm"] == pytest.approx((mesh.nodes[mesh.cells[cell]].mean(axis=0) * 1e3).tolist())
    assert note["body"] == mesh.bodies[mesh.regions[cell]] and 0.5 / 2 / times < note["size_mm"] <= 0.5 / times
    # elements longer than the size that was asked do not make the advice larger than that
    asked = dict(record, settings=dict(record["settings"], h_mm=0.01))
    assert cad_current.of_record(asked)["size_mm"] == pytest.approx(0.01 / times)


def test_a_mesh_of_the_advised_size_is_fine_enough(native, monkeypatch):  # noqa: F811
    """A current that turns twice, and a slab so thin that its elements are smaller than the size asked already."""
    turn = lambda: model([(0, 3, 0, 1), (2.5, 3, 1, 1.2), (0, 3, 1.2, 2.2)], monkeypatch, [1e6] * 3, [(0, "left")], [(2, "left")])
    note = cad_current.of_record(record_of(turn()))
    assert 0.03 < note["error"] < 0.04 and note["size_mm"] < 0.5 / 2
    assert cad_current.beside(dict(record=record_of(turn(), note["size_mm"]))).keys() == {"record"}


def test_every_run_of_a_current_is_judged(native, monkeypatch):  # noqa: F811
    """One way and coupled, in time, on a mesh of its own beside the heat's: always the mesh that the current was solved on."""
    plain = cad_current.of_record(record_of(elbow(monkeypatch)))
    joule = dict(kind="joule")
    assert cad_current.of_record(record_of(elbow(monkeypatch, study=joule))) == plain
    timed = cad_current.of_record(record_of(elbow(monkeypatch, study=dict(joule, **TIMES))))
    assert timed == plain
    table = cad_current.of_record(record_of(elbow(monkeypatch, sigma=TABLE, study=joule)))
    assert table["error"] == pytest.approx(plain["error"], rel=1e-3) and table["at_mm"] == plain["at_mm"]
    at = float(np.interp(300.0, TABLE["kelvin"], TABLE["values"]))                          # beside another conductor the value counts
    mixed, number = (model([(0, 3, 0, 1), (2, 3, 1, 3)], monkeypatch, [s, 1e5], [(0, "left")], [(1, "left")], joule) for s in (TABLE, at))
    assert cad_current.of_record(record_of(mixed))["error"] == pytest.approx(cad_current.of_record(record_of(number))["error"], rel=1e-3)
    own = record_of(elbow(monkeypatch, study=dict(joule, electric_mesh=dict(h_mm=0.3))))
    assert len(own["meshes"]) == 2
    finer = cad_current.of_record(own)
    assert finer is None or finer["error"] < plain["error"]
    alone = record_of(elbow(monkeypatch), 0.3)
    expected = cad_current.of_record(alone)
    assert (finer is None) == (expected is None) and (finer is None or finer["error"] == pytest.approx(expected["error"], rel=0.2))


def test_an_opened_run_is_asked_with_its_amounts_and_a_defect_costs_the_note_only(native, monkeypatch, caplog):  # noqa: F811
    record = record_of(elbow(monkeypatch))
    note = cad_current.of_record(record)
    assert cad_amounts.of_saved(json.loads(json.dumps(record))) == dict(ok=True, amounts=None, **{NOTE: note})
    spoiled = dict(record, field=dict(record["field"], potential_v=None))
    answer = dict(ok=True, record=spoiled)
    assert cad_current.beside(answer) is answer and "could not be judged" in caplog.text
    without = dict(record, field={k: v for k, v in record["field"].items() if k != "current_density_a_m2"})
    for silent in (without, dict(record, maps="dropped", field=None)):
        assert cad_current.of_record(silent) is None


def test_the_words_and_where_they_appear():
    script = f"""import {{currentMeshText as text,keepCurrentMesh,mountCurrentMesh}} from {json.dumps((STATIC / 'workspace-cad-current.mjs').as_uri())};
      globalThis.document={{createElement:()=>({{attributes:{{}},setAttribute(k,v){{this.attributes[k]=v;}}}})}};
      const note={{error:0.0584,body:'body3',at_mm:[1.99148,0.79151,0.25],size_mm:0.2379}},big={{...note,error:1.4,size_mm:0.00319}};
      const host={{all:[],append(p){{this.all.push(p);}}}},word=(en,ko)=>en,name=b=>b.toUpperCase(),later={{}},known={{}},none={{}};
      keepCurrentMesh(known,note);keepCurrentMesh(none,undefined);
      for(const r of [known,none,later,later])mountCurrentMesh(host,r,{{word,name}});
      const before=host.all.map(p=>p.hidden);keepCurrentMesh(later,note);
      console.log(JSON.stringify([text(note,name),text(big),text(null),before,host.all.map(p=>[p.hidden,p.textContent.length>0])]));"""
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script], capture_output=True, text=True, timeout=60)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert done.returncode == 0, done.stderr
    words, big, none, before, after = json.loads(done.stdout)
    assert words["en"] == (
        "The mesh is too coarse for this current: near (1.991, 0.7915, 0.25) mm in BODY3 it turns or crowds faster than the elements can follow. The resistance, "
        "and with it the currents and the heat of this run, is off by an estimated 5.8 %. Give the mesh a size of at most 0.23 mm there and run again.")
    assert "BODY3의 (1.991, 0.7915, 0.25) mm 근처" in words["ko"] and "약 5.8 %" in words["ko"] and "0.23 mm 이하" in words["ko"]
    assert "off by more than 100 % by estimate" in big["en"] and "at most 0.0031 mm" in big["en"] and none is None
    assert before == [False, True, True, True] and after == [[False, True], [True, False], [False, True], [False, True]]
