# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker's memory limit (cad_document_v16.md section 30): half of the computer's memory unless
``OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB`` says otherwise, held by the server, which reads the worker's resident memory
and ends it once it is past the limit.

The first tests need no worker: a stand-in (Python holding memory) takes its place, on every system. The last ones run
the CAD worker, and are skipped, not passed, without it.
"""
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import cad_worker
import pytest

from simcase.studio import cad_limits, cad_replay, cad_runs, cad_worker_memory

VARIABLE = cad_worker_memory.VARIABLE
STEP = Path(__file__).parent / "data" / "cad_step"
EMPTY = {"format": "openphysics-cad", "version": 16, "name": "empty", "unit": "mm", "next_id": 1, "files": [],
         "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
#: holds 300 MB, written so that it is resident, then sleeps
HOLDS_300_MB = [sys.executable, "-c", "import time; b = bytearray(b'x') * (300 << 20); time.sleep(30)"]


LISTING_WORDS = ("The CAD worker needed more than the {} MB memory limit to read this file and was stopped. The model is "
                 "unchanged. Use a file with fewer or simpler solids.")


def words(limit):
    return (f"The CAD worker needed more than the {limit} MB memory limit and was stopped. The model is unchanged. "
            "Use fewer instances or a simpler part.")


# ---- the limit ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize(("memory", "limit"), [(8192.0, 4096), (65536.0, 32768), (7821.3, 3910), (1.0, 1)])
def test_the_limit_is_half_of_the_computers_memory(monkeypatch, memory, limit):
    monkeypatch.delenv(VARIABLE, raising=False)
    monkeypatch.setattr(cad_worker_memory, "_physical_mb", lambda: memory)
    monkeypatch.setattr(cad_worker_memory, "_cgroup_limits_mb", lambda: [])
    assert cad_worker_memory.limit_mb() == limit


def test_a_smaller_container_limit_counts_instead_of_the_computers_memory(monkeypatch):
    monkeypatch.delenv(VARIABLE, raising=False)
    monkeypatch.setattr(cad_worker_memory, "_physical_mb", lambda: 65536.0)
    monkeypatch.setattr(cad_worker_memory, "_cgroup_limits_mb", lambda: [4096.0, 1e13])
    assert cad_worker_memory.limit_mb() == 2048
    monkeypatch.setattr(cad_worker_memory, "_cgroup_limits_mb", lambda: [1e13])     # version 1's "no limit"
    assert cad_worker_memory.limit_mb() == 32768


def test_the_container_limits_are_read_up_to_the_root(monkeypatch, tmp_path):
    monkeypatch.setattr(sys, "platform", "linux")                    # files stand in for the system's, on every system
    root, own = tmp_path / "cgroup", tmp_path / "own"
    (root / "a" / "b").mkdir(parents=True)
    (root / "a" / "memory.max").write_text("2147483648\n")
    (root / "a" / "b" / "memory.max").write_text("max\n")
    read = cad_worker_memory._cgroup_limits_mb
    own.write_text("0::/a/b\n")
    assert read(str(root), str(own)) == [2048.0]
    own.write_text("0::/not/mounted/here\n")                       # a container that sees only its own cgroup, as the root
    assert read(str(root), str(own)) == []
    (root / "memory.max").write_text("1073741824\n")
    assert read(str(root), str(own)) == [1024.0]
    (root / "memory" / "c").mkdir(parents=True)                    # version 1
    (root / "memory" / "c" / "memory.limit_in_bytes").write_text("536870912\n")
    own.write_text("5:devices:/x\n4:cpu,memory:/c\n")
    assert read(str(root), str(own)) == [512.0]
    assert read(str(root), str(tmp_path / "none")) == []


def test_a_computer_whose_memory_cannot_be_read_has_no_limit(monkeypatch):
    monkeypatch.delenv(VARIABLE, raising=False)
    monkeypatch.setattr(cad_worker_memory, "_physical_mb", lambda: None)
    assert cad_worker_memory.limit_mb() is None
    monkeypatch.undo()
    monkeypatch.delenv(VARIABLE, raising=False)

    def fails():
        raise OSError("not here")
    monkeypatch.setattr(cad_limits, "machine_mb", fails)
    monkeypatch.setattr(cad_worker_memory, "_windows_physical_mb", fails)
    assert cad_worker_memory.limit_mb() is None


def test_this_computers_memory_is_read():
    memory = cad_worker_memory.memory_mb()
    assert memory is not None and 256 < memory < 1 << 26


@pytest.mark.parametrize(("value", "limit"), [("4096", 4096), (" 2048.0 ", 2048), ("off", None), ("OFF", None)])
def test_the_variable_sets_the_limit_or_turns_it_off(monkeypatch, value, limit):
    monkeypatch.setenv(VARIABLE, value)
    assert cad_worker_memory.limit_mb() == limit


@pytest.mark.parametrize("value", ["0", "-1", "115.5", "4 GB", "none", "nan", "inf"])
def test_a_bad_value_of_the_variable_is_refused_by_name(monkeypatch, value):
    """As ``OPENPHYSICS_CAD_MEMORY_LIMIT_MB``'s: an error that names the variable, not a refusal of the model."""
    monkeypatch.setenv(VARIABLE, value)
    monkeypatch.setattr(cad_replay, "worker_path", lambda: "/stand-in/worker")
    for call in (cad_worker_memory.limit_mb, lambda: cad_replay.replay(EMPTY), lambda: cad_replay.upgrade(EMPTY),
                 lambda: cad_replay.step_list("a.step", "ISO-10303-21;")):
        with pytest.raises(ValueError, match=VARIABLE):
            call()
    assert cad_replay._slots._value == 2                             # no slot is kept


# ---- the watch, on every system ----------------------------------------------------------------------------

def held(limit, args=HOLDS_300_MB, timeout=30):
    return cad_replay.run_process(args, input=b"", timeout=timeout, env=os.environ.copy(), memory_mb=limit)


def in_a_run(limit):
    run = cad_runs.Run.__new__(cad_runs.Run)
    run.__dict__.update(id="r", lock=threading.Lock(), cancelled=False, process=None)
    token = cad_replay.current_run.set(run)
    try:
        return held(limit)
    finally:
        cad_replay.current_run.reset(token)


@pytest.mark.parametrize("way", [held, lambda limit: cad_replay.as_task("m-1", held, limit), in_a_run],
                         ids=["request", "task", "run"])
def test_a_process_past_the_limit_is_ended(way):
    started = time.monotonic()
    with pytest.raises(cad_worker_memory.OverMemory) as stopped:
        way(150)
    assert time.monotonic() - started < 15                           # not its 30 s
    assert stopped.value.limit_mb == 150 and 150 < stopped.value.peak_mb < 400
    assert cad_replay._tasks == {}


def test_a_process_within_the_limit_ends_as_without_one():
    args = [sys.executable, "-c", "import sys; sys.stdout.write(sys.stdin.read().upper()); sys.stderr.write('said')"]
    for limit in (None, 1 << 20):
        done = cad_replay.run_process(args, input=b"hello", timeout=30, env=os.environ.copy(), memory_mb=limit)
        assert (done.returncode, done.stdout, done.stderr) == (0, b"HELLO", b"said")
        with pytest.raises(subprocess.CalledProcessError) as failed:
            held(limit, [sys.executable, "-c", "raise SystemExit(3)"])
        assert failed.value.returncode == 3
        with pytest.raises(subprocess.TimeoutExpired):
            held(limit, [sys.executable, "-c", "import time; time.sleep(30)"], timeout=0.5)


def test_a_process_whose_memory_cannot_be_read_has_no_limit(monkeypatch):
    monkeypatch.setattr(cad_worker_memory, "resident_mb", lambda process: None)
    script = "b = bytearray(b'x') * (300 << 20); print(len(b))"
    assert held(150, [sys.executable, "-c", script]).stdout.split() == [str(300 << 20).encode()]


@pytest.mark.parametrize(("read", "said"), [(150.004, 150.1), (150.1, 150.1), (163.25, 163.3)])
def test_a_refusal_never_gives_the_limit_as_the_peak(read, said):
    """The first reading past the limit can be a few KB above it."""
    params = cad_worker_memory.refusal(cad_worker_memory.OverMemory(150, read))["params"]
    assert params == {"reason": "memory", "limit_mb": 150, "peak_mb": said}


def with_import(item, occurrence):
    text = (STEP / "assembly_pair.step").read_text()
    sha256, size = cad_replay.text_digest(text)
    return dict(EMPTY, next_id=4, files=[dict(id="file1", name="pair.step", sha256=sha256, bytes=size, text=text)],
                commands=[dict(op="import", id="import2", file="file1", body="body3", item=item, occurrence=occurrence)])


@pytest.mark.parametrize(("call", "listing"), [
    (lambda doc: cad_replay.replay(doc), False),
    (lambda doc: cad_replay.replay(doc, for_mesh=True, h_mm=2.0), False),
    (lambda doc: cad_replay.replay(doc, for_mesh=True, h_list=[2.0, 3.0])[1], False),
    (lambda doc: cad_replay.upgrade(doc), False),
    (lambda doc: cad_replay.step_export(doc), False),
    (lambda doc: cad_replay.step_list("pair.step", doc["files"][0]["text"]), True),
], ids=["replay", "plc", "sizes", "upgrade", "step_export", "step_list"])
def test_every_request_of_the_worker_is_refused_for_memory(monkeypatch, tmp_path, call, listing):
    """A process that holds 300 MB in the worker's place: the refusal says memory on each request, whether its imports are
    read first or not, and the request's slot is free again."""
    real = cad_replay.run_process
    monkeypatch.setattr(cad_replay, "worker_path", lambda: sys.executable)
    monkeypatch.setattr(cad_replay, "run_process", lambda args, **keys: real(HOLDS_300_MB, **keys))
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path))
    monkeypatch.setenv(VARIABLE, "150")
    reply = call(with_import(1, [0]))
    assert 150 < reply["params"].pop("peak_mb") < 400
    assert reply == {"ok": False, "code": "CAD_WORKER", "params": {"reason": "memory", "limit_mb": 150},
                     "refused": LISTING_WORDS.format(150) if listing else words(150)}
    assert cad_replay._slots._value == 2


# ---- the worker --------------------------------------------------------------------------------------------

@pytest.fixture
def worker():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")


def doubling(levels):
    """ia1_two_levels.step with its pair of pins placed twice, that twice again and so on: 2^levels pins in a small
    file."""
    lines = (STEP / "stage10" / "ia1_two_levels.step").read_text().splitlines()
    end = lines.index("ENDSEC;", lines.index("DATA;"))
    added, (product, shape, origin) = [], (34, 48, 39)
    for level in range(2, levels + 1):
        n = 1000 * level
        added += [f"#{n}=PRODUCT('l{level}','l{level}','',(#8));", f"#{n + 1}=PRODUCT_DEFINITION_FORMATION('','',#{n});",
                  f"#{n + 2}=PRODUCT_DEFINITION('design','',#{n + 1},#12);", f"#{n + 3}=PRODUCT_DEFINITION_SHAPE('','',#{n + 2});",
                  f"#{n + 4}=AXIS2_PLACEMENT_3D('',#36,#37,#38);", f"#{n + 5}=CARTESIAN_POINT('',({20.0 * 2 ** level},0.0,0.0));",
                  f"#{n + 6}=AXIS2_PLACEMENT_3D('',#{n + 5},#37,#38);",
                  f"#{n + 7}=SHAPE_REPRESENTATION('l{level}',(#{n + 4},#{n + 6}),#7);",
                  f"#{n + 8}=SHAPE_DEFINITION_REPRESENTATION(#{n + 3},#{n + 7});"]
        for k, place in ((n + 10, n + 4), (n + 20, n + 6)):
            added += [f"#{k}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{k}','{k}','',#{n + 2},#{product},$);",
                      f"#{k + 1}=PRODUCT_DEFINITION_SHAPE('','',#{k});",
                      f"#{k + 2}=ITEM_DEFINED_TRANSFORMATION('','',#{origin},#{place});",
                      f"#{k + 3}=(REPRESENTATION_RELATIONSHIP('','',#{shape},#{n + 7})"
                      f"REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{k + 2})SHAPE_REPRESENTATION_RELATIONSHIP());",
                      f"#{k + 4}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{k + 3},#{k + 1});"]
        product, shape, origin = n + 2, n + 7, n + 4
    return "\n".join([*lines[:end], *added, *lines[end:]]) + "\n"


def test_a_small_file_of_very_many_solids_is_refused_for_memory(worker, monkeypatch, tmp_path):
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path))
    text = doubling(12)
    assert len(text) < 50_000
    monkeypatch.setenv(VARIABLE, "400")
    reply = cad_replay.step_list("many.step", text)
    peak = reply["params"].pop("peak_mb")
    assert reply == {"ok": False, "code": "CAD_WORKER", "params": {"reason": "memory", "limit_mb": 400},
                     "refused": LISTING_WORDS.format(400)}
    assert 400 < peak < 800
    monkeypatch.setenv(VARIABLE, cad_worker_memory.OFF)
    assert len(cad_replay.step_list("few.step", doubling(3))["solids"]) == 11    # with the file's own pair and block


def test_a_request_within_the_limit_gives_the_same_bytes(worker, monkeypatch, tmp_path):
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", str(tmp_path))
    text = (STEP / "assembly_pair.step").read_text()
    solid = cad_replay.step_list("pair.step", text)["solids"][0]
    raw = json.dumps(with_import(solid["item"], solid["occurrence"])).encode()
    for args in ([], ["--face-geometry"], ["--plc", "--h-mm=2.0"], ["--upgrade"]):
        plain, watched = (cad_replay.run_process([cad_worker.worker_path(), *args], input=raw, timeout=60,
                                                 env=cad_replay.worker_env(60), memory_mb=limit).stdout
                          for limit in (None, 1 << 20))
        assert json.loads(plain)["ok"] and plain == watched
