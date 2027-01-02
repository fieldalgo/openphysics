# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``multiphysics.run(doc, outdir=..., resume=True)``: the folder of a sweep that was ended and went on is the folder of one
that was not. Written before the code (2027-01-02, SM-4 and SM-5): every file the same but for the times and the ``reused``
lists, wherever the sweep was ended; a point that ended is not solved again; a folder that cannot go on is refused and
left as it is. ``simcase run`` writes the folder that is compared with."""
import json
import re
import shutil
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, examples, multiphysics, multiphysics_sweep, reader
from simcase.cli import main

TIMES = re.compile(r"\d+(?:\.\d+)? ?s\b")


class Ended(Exception):
    pass


def text(name, parameter, unit, values, **changes):
    return reader.dumps({**examples.document(name), **changes, "study": {
        "type": "sweep", "parameter": parameter, "values": {"unit": unit, "values": values}}}, indent=2) + "\n"


def strip(values):
    return text("multiphysics_joule_thermoelastic_strip", "physics.dc.prescribed_electric_potential.right", "V", values,
                mesh={"element_size": "0.1 mm"})


def without_times(value):
    if isinstance(value, dict):
        return {k: without_times(v) for k, v in value.items() if k not in ("timing", "seconds", "reused")}
    return [without_times(v) for v in value] if isinstance(value, list) else value


def same(one: Path, other: Path, log=True):
    names = sorted(p.relative_to(one).as_posix() for p in one.rglob("*") if p.is_file())
    assert names == sorted(p.relative_to(other).as_posix() for p in other.rglob("*") if p.is_file())
    for name in names:
        a, b = one / name, other / name
        if name.endswith(".npz"):
            with np.load(a) as x, np.load(b) as y:
                assert x.files == y.files
                for key in x.files:
                    if key == "metadata_json":
                        assert without_times(json.loads(str(x[key]))) == without_times(json.loads(str(y[key]))), name
                    else:
                        assert x[key].dtype == y[key].dtype and x[key].tobytes() == y[key].tobytes(), (name, key)
        elif name.endswith("summary.json"):
            assert without_times(json.loads(a.read_text("utf-8"))) == without_times(json.loads(b.read_text("utf-8"))), name
        elif name.endswith("log.txt"):
            assert not log or TIMES.sub("T", a.read_text("utf-8")) == TIMES.sub("T", b.read_text("utf-8")), name
        else:
            assert a.read_bytes() == b.read_bytes(), name


def line(tmp_path, given) -> Path:
    """What ``simcase run`` writes of this text in one go."""
    (tmp_path / "typed.json").write_bytes(given.encode("utf-8"))
    assert main(["run", str(tmp_path / "typed.json"), "-o", str(tmp_path / "line"), "--quiet"]) in (0, 2)
    return tmp_path / "line"


def ended(out, given, at, event="point_started"):
    """Solve until ``event`` of point ``at`` and end there."""
    def stop(e):
        if e["event"] == event and e["point"] == at:
            raise Ended
    with pytest.raises(Ended):
        multiphysics.run(Document.loads(given.encode("utf-8")), verbose=False, outdir=out, on_event=stop)


def resumed(out, given, **options):
    started = []
    result = multiphysics.run(Document.loads(given.encode("utf-8")), verbose=False, outdir=out, resume=True, **options,
                              on_event=lambda e: started.append(e["point"]) if e["event"] == "point_started" else None)
    return started, result


def stamps(out):
    return {p.relative_to(out).as_posix(): (p.stat().st_mtime_ns, p.read_bytes()) for p in sorted(out.rglob("*")) if p.is_file()}


@pytest.mark.parametrize("workers", [None, 2])
@pytest.mark.parametrize("at, event", [(0, "point_started"), (2, "point_started"), (2, "physics_finished"), (3, "point_finished")])
def test_the_folder_is_that_of_a_sweep_in_one_go(tmp_path, at, event, workers):
    given, out = strip([0.05, 0.1, 0.15, 0.2, 0.25]), tmp_path / "out"
    ended(out, given, at, event)
    done = at + (event == "point_finished")
    before = {k: v for k, v in stamps(out).items() if k.startswith("point_")}
    started, result = resumed(out, given, workers=workers)
    assert sorted(started) == list(range(done, 5)) and result.saved_to == out and result.refused == []
    assert before == {k: v for k, v in stamps(out).items() if k in before}
    same(out, line(tmp_path, given), log=workers is None)
    times = json.loads((out / "summary.json").read_text("utf-8"))["timing"]["points"]
    assert len(times) == 5 and all(t["value"] > 0 for t in times)


def test_the_physics_that_the_value_does_not_reach(tmp_path):
    given, out = text("multiphysics_joule_thermoelastic_strip", "physics.structure.stress_free_temperature", "K", [290, 300, 310]), tmp_path / "out"
    ended(out, given, 1)
    assert resumed(out, given)[0] == [1, 2]
    # the process that goes on has solved nothing before: its first point solves what the others use again, and its log says so
    same(out, line(tmp_path, given), log=False)


def test_points_that_ended_out_of_order_and_what_they_were_told(tmp_path, monkeypatch):
    """As with workers: points 0 and 2 ended and 1 did not. The sweep's list names the first point that was told."""
    given, out = text("multiphysics_heated_slab", "physics.heat1.prescribed_temperature.top", "K", [310, 320, 330, 340],
                      mesh={"element_size": "0.08 um"}), tmp_path / "out"
    made = multiphysics_sweep._Sweep.__init__
    with monkeypatch.context() as m:
        m.setattr(multiphysics_sweep._Sweep, "__init__", lambda self, *a: (made(self, *a), self.left.__setitem__(slice(None), [0, 2, 1, 3]))[0])
        ended(out, given, 1)
    assert [p["status"] for p in json.loads((out / "summary.json").read_text("utf-8"))["study"]["points"]] == ["done", "cancelled", "done", "cancelled"]
    assert resumed(out, given)[0] == [1, 3]
    same(out, line(tmp_path, given))


def test_a_refused_point_stays_refused_with_what_it_was_told(tmp_path):
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    given, out = text("multiphysics_cold_plate3d", 'physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]', "m/s",
                      [50, 0.2, 0.1], mesh={"element_size": "1 mm"}), tmp_path / "out"
    ended(out, given, 2)
    started, result = resumed(out, given)
    assert started == [2] and result.refused == [0]
    same(out, line(tmp_path, given))


def test_a_point_that_had_too_little_memory_is_solved_again(tmp_path):
    given, out = strip([0.05, 0.1, 0.15, 0.2]), tmp_path / "out"
    ended(out, given, 2)
    summary = json.loads((out / "summary.json").read_text("utf-8"))
    first = summary["study"]["points"][0]
    summary["study"]["points"][0] = {k: first[k] for k in ("authored", "value", "unit")} | {
        "status": "refused", "code": None, "path": None, "message": f"the worker ended; {multiphysics_sweep._memory_words(3)}"}
    (out / "summary.json").write_text(json.dumps(summary), encoding="utf-8")
    shutil.rmtree(out / "point_0000")
    started, result = resumed(out, given)
    assert started == [0, 2, 3] and result.refused == []
    same(out, line(tmp_path, given))


def test_what_was_written_in_part_is_solved_again(tmp_path):
    given, out = strip([0.05, 0.1, 0.15]), tmp_path / "out"
    ended(out, given, 1)
    (out / "point_0001.partial" / "dc").mkdir(parents=True)
    (out / "point_0002").mkdir()                         # renamed, and its process ended before the summary had it
    (out / "point_0002" / "summary.json").write_text("{}", encoding="utf-8")
    assert resumed(out, given)[0] == [1, 2]
    same(out, line(tmp_path, given))


def test_the_document_of_a_folder_is_written_once_and_whole(tmp_path, monkeypatch):
    """A process can be killed at any moment: a model.json that was there in part would make the sweep that of another document."""
    from simcase import results_common
    given, out, write, seen = strip([0.05, 0.1]), tmp_path / "out", results_common.write_model_json, []

    def watched(doc, path):
        seen.append((Path(path).relative_to(out).as_posix(), (out / "model.json").exists()))
        write(doc, path)
    monkeypatch.setattr(results_common, "write_model_json", watched)
    stamp = []
    ended(out, given, 1)
    stamp.append((out / "model.json").stat().st_mtime_ns)
    resumed(out, given)
    assert [s for s in seen if not s[0].startswith("point_")] == [("model.json.new", False)]
    assert (out / "model.json").stat().st_mtime_ns == stamp[0] and (out / "model.json").read_bytes() == given.encode("utf-8")
    assert not list(out.glob("*.new"))


def test_a_sweep_with_nothing_left_solves_nothing(tmp_path):
    given = strip([0.05, 0.1])
    out = line(tmp_path, given)
    before = {k: v[1] for k, v in stamps(out).items()}
    assert resumed(out, given)[0] == []
    assert before == {k: v[1] for k, v in stamps(out).items()}
    new = tmp_path / "new"                               # a folder that is not there is a new sweep
    assert resumed(new, given)[0] == [0, 1]
    same(new, out)


def test_a_folder_that_cannot_go_on_is_left_as_it_is(tmp_path):
    given, out = strip([0.05, 0.1, 0.15]), tmp_path / "out"
    ended(out, given, 1)
    before = stamps(out)
    for other in (strip([0.05, 0.1, 0.2]), strip([0.05, 0.1]), given.replace("\n", "\r\n")):
        with pytest.raises(ValueError, match="another document"):
            resumed(out, other)
    with pytest.raises(FileExistsError):
        multiphysics.run(Document.loads(given.encode("utf-8")), verbose=False, outdir=out)
    assert stamps(out) == before
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(ValueError, match="not the folder of a multiphysics sweep"):
        resumed(empty, given)
    assert not any(empty.iterdir())
    doc = Document.loads(given.encode("utf-8"))
    with pytest.raises(ValueError, match="resume needs outdir"):
        multiphysics.run(doc, verbose=False, resume=True)
    with pytest.raises(ValueError, match="one point"):
        multiphysics.run(Document.from_dict(examples.document("multiphysics_joule_thermoelastic_strip")), verbose=False, resume=True)


def test_a_document_that_is_no_text_goes_on_too(tmp_path):
    tree, out = json.loads(strip([0.05, 0.1])), tmp_path / "out"

    def stop(e):
        if e["event"] == "point_finished":
            raise Ended
    with pytest.raises(Ended):
        multiphysics.run(Document.from_dict(tree), verbose=False, outdir=out, on_event=stop)
    multiphysics.run(Document.from_dict(tree), verbose=False, outdir=out, resume=True)
    multiphysics.run(Document.from_dict(tree), verbose=False, outdir=tmp_path / "once")
    same(out, tmp_path / "once")
