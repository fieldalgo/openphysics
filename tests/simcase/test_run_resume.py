# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase run --resume``: a sweep that was ended goes on from the command line.

Pre-registered checks R1 to R7 (docs/packages/simcase/multiphysics_document.md). What ``resume=True`` of the engine writes is
checked in test_multiphysics_sweep_resume.py; here it is the command, its refusals, and ``unfinished.json``."""
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

import simcase
from simcase import _sweep_folder, multiphysics_sweep
from simcase.cli import main

from test_multiphysics_sweep_resume import same, stamps, strip, text

MARK = _sweep_folder.NAME


@pytest.fixture
def model(tmp_path):
    """Write a sweep of the strip; its path."""
    def write(values=(0.05, 0.1, 0.15, 0.2), given=None):
        path = tmp_path / "m.json"
        path.write_bytes((given or strip(list(values))).encode("utf-8"))
        return path
    return write


def command(path, out, *options):
    return main(["run", str(path), "-o", str(out), "-q", *options])


def _with_point(monkeypatch, at, does, run):
    """``run()``, where ``does()`` is in place of the solve of point ``at``."""
    real = multiphysics_sweep._solve_point
    with monkeypatch.context() as patch:
        patch.setattr(multiphysics_sweep, "_solve_point",
                      lambda job, i, *rest, **more: does() if i == at else real(job, i, *rest, **more))
        return run()


def interrupted(monkeypatch, path, out, at):
    """A run that ends in point ``at``."""
    def stop():
        raise KeyboardInterrupt
    with pytest.raises(KeyboardInterrupt):
        _with_point(monkeypatch, at, stop, lambda: command(path, out))


def refused_at(monkeypatch, path, out, at, message):
    """A run that ends by itself, with point ``at`` refused."""
    entry = {"status": "refused", "code": None, "path": None, "message": message}
    assert _with_point(monkeypatch, at, lambda: (entry, [], None), lambda: command(path, out)) == 2


@pytest.mark.parametrize("at", [0, 2, 3])
def test_r1_r2_an_interrupted_run_goes_on_to_the_folder_of_one_go(at, model, tmp_path, monkeypatch, capsys):
    path, out = model(), tmp_path / "out"
    interrupted(monkeypatch, path, out, at)
    assert json.loads((out / MARK).read_text("utf-8")) == {"simcase": simcase.__version__}
    before = {k: v for k, v in stamps(out).items() if k.startswith("point_")}
    capsys.readouterr()
    assert main(["run", str(path), "-o", str(out), "--resume"]) == 0
    assert f"{out} has {at} of 4 points; solving the other {4 - at}" in capsys.readouterr().out
    after = stamps(out)
    assert {k: after[k] for k in before} == before
    assert command(path, tmp_path / "line") == 0
    same(out, tmp_path / "line", log=False)
    assert not (out / MARK).exists()


@pytest.mark.parametrize("workers", [[], ["--workers", "2"]])
def test_r1_a_killed_run_goes_on(workers, model, tmp_path, capsys):
    path, out = model(given=text("multiphysics_joule_thermoelastic_strip", "physics.dc.prescribed_electric_potential.right", "V",
                                 [0.01 * k for k in range(1, 7)], mesh={"element_size": "0.04 mm"})), tmp_path / "out"
    with subprocess.Popen([sys.executable, "-m", "simcase", "run", str(path), "-o", str(out), "-q", *workers],
                          env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}) as running:
        end = time.monotonic() + 60
        while not (out / "point_0001").exists() and time.monotonic() < end and running.poll() is None:
            time.sleep(0.002)
        running.kill()
    assert (out / MARK).is_file()
    left = [p["status"] for p in json.loads((out / "summary.json").read_text("utf-8"))["study"]["points"]].count("cancelled")
    assert 0 < left < 6
    end = time.monotonic() + 30                        # until its workers have ended, which write in the folder, nobody goes on
    while (code := command(path, out, "--resume", *workers)) == 1 and workers and time.monotonic() < end:
        assert "has not ended yet" in capsys.readouterr().err
        time.sleep(0.05)
    assert code == 0
    assert command(path, tmp_path / "line") == 0
    same(out, tmp_path / "line", log=False)


def _refused(path, out, words, capsys, code=1, options=()):
    before = stamps(out) if out.exists() else None
    capsys.readouterr()
    assert command(path, out, "--resume", *options) == code
    said = capsys.readouterr()
    assert words in said.err and "Traceback" not in said.err, said.err
    assert (stamps(out) if out.exists() else None) == before


def test_r3_a_folder_that_cannot_go_on_says_why_and_stays(model, tmp_path, monkeypatch, capsys):
    path, out = model(), tmp_path / "out"
    interrupted(monkeypatch, path, out, 2)
    _refused(model((0.05, 0.1, 0.15, 0.25)), out, "has the sweep of another document", capsys)
    path = model()
    with monkeypatch.context() as patch:
        patch.setattr(simcase, "__version__", "99.0")
        _refused(path, out, f"was solved by simcase {_named(out)}, and this is 99.0", capsys)
    whole = (out / MARK).read_bytes()
    for broken in (b"", b'{"simc', b"[1]", b"{}"):
        (out / MARK).write_bytes(broken)
        _refused(path, out, "does not say by which version", capsys)
    (out / MARK).unlink()
    _refused(path, out, "does not say by which version", capsys)
    (out / MARK).write_bytes(whole)
    assert command(path, out, "--resume") == 0
    other = tmp_path / "other"
    other.mkdir()
    (other / "notes.txt").write_text("mine", encoding="utf-8")
    _refused(path, other, "is not the folder of a multiphysics sweep", capsys)


def _named(out):
    return json.loads((out / MARK).read_text("utf-8"))["simcase"]


@pytest.mark.parametrize("hold", ["Claim().take", "join"])
def test_r3_a_folder_that_a_process_solves_is_left_to_it(hold, model, tmp_path, monkeypatch, capsys):
    path, out = model(), tmp_path / "out"
    interrupted(monkeypatch, path, out, 2)
    holding = subprocess.Popen([sys.executable, "-c", "import sys\nfrom simcase._sweep_folder import Claim, join\nc = Claim()\n"
                                f"kept = {hold.replace('Claim()', 'c')}({str(out)!r})\nprint('held', flush=True)\nsys.stdin.read()"],
                               stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
                               env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
    try:
        assert holding.stdout.readline().strip() == "held"
        _refused(path, out, "is being solved by another process", capsys)
    finally:
        holding.kill()                                 # however it ends, the folder is free
        holding.communicate()
    assert command(path, out, "--resume") == 0


def _workers_of(pid):
    """The worker processes of a run, from /proc."""
    found = []
    for stat in Path("/proc").glob("[0-9]*/stat"):
        try:
            parent = int(stat.read_text().rpartition(")")[2].split()[1])
            if parent == pid and b"spawn_main" in (stat.parent / "cmdline").read_bytes():
                found.append(int(stat.parent.name))
        except OSError:                                # it has ended
            pass
    return found


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="stops a process and reads /proc")
def test_r3_a_worker_that_outlives_its_killed_run_keeps_the_folder(model, tmp_path, capsys):
    """A worker in the middle of a long step ends only after it, and until then it can write."""
    path, out = model(given=text("multiphysics_joule_thermoelastic_strip", "physics.dc.prescribed_electric_potential.right", "V",
                                 [0.01 * k for k in range(1, 7)], mesh={"element_size": "0.04 mm"})), tmp_path / "out"
    stopped = []
    with subprocess.Popen([sys.executable, "-m", "simcase", "run", str(path), "-o", str(out), "-q", "--workers", "2"],
                          env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}) as running:
        try:
            end = time.monotonic() + 60
            while not (out / "point_0000").exists() and time.monotonic() < end and running.poll() is None:
                time.sleep(0.002)
            stopped = _workers_of(running.pid)
            for pid in stopped:
                os.kill(pid, signal.SIGSTOP)
        finally:
            running.kill()
    try:
        assert stopped
        _refused(path, out, "has not ended yet", capsys)
    finally:
        for pid in stopped:
            os.kill(pid, signal.SIGCONT)
    end = time.monotonic() + 30
    while (code := command(path, out, "--resume")) == 1 and time.monotonic() < end:
        time.sleep(0.05)
    assert code == 0 and not (out / MARK).exists()


def test_r3_a_document_without_a_sweep_has_nothing_to_go_on(model, tmp_path, capsys):
    tree = json.loads(strip([0.05]))
    tree["study"] = {"type": "single"}
    _refused(model(given=json.dumps(tree)), tmp_path / "out", "--resume is for a multiphysics document with a sweep", capsys, code=2)


def test_r4_nothing_left_is_said_with_the_code_of_the_run(model, tmp_path, monkeypatch, capsys):
    path, out = model((0.05, 0.1)), tmp_path / "out"
    assert command(path, out) == 0
    before = stamps(out)
    capsys.readouterr()
    assert command(path, out, "--resume") == 0
    assert "nothing is left to solve" in capsys.readouterr().out and stamps(out) == before
    out = tmp_path / "refused"
    path = model((0.05, 0.1, 0.15))
    refused_at(monkeypatch, path, out, 1, "no answer here")
    assert not (out / MARK).exists()
    before = stamps(out)
    capsys.readouterr()
    assert command(path, out, "--resume") == 2
    assert "point 1 (0.1 V) refused: no answer here" in capsys.readouterr().err and stamps(out) == before


def test_r4_the_code_of_a_strict_run_that_warned(model, tmp_path, capsys):
    path, out = model(given=strip([0.1, 0.2]).replace("0.1 mm", "0.25 mm")), tmp_path / "out"
    codes = [command(path, out, "--strict"), command(path, out, "--strict", "--resume"), command(path, out, "--resume")]
    assert codes == [3, 3, 0]


def test_r5_r6_a_new_folder_and_a_run_without_the_option(model, tmp_path, capsys):
    path = model((0.05, 0.1))
    assert command(path, tmp_path / "new", "--resume") == 0 and command(path, tmp_path / "line") == 0
    same(tmp_path / "new", tmp_path / "line")
    assert sorted(p.name for p in (tmp_path / "line").iterdir()) == [
        "log.txt", "model.json", "point_0000", "point_0001", "summary.json", "sweep.csv"]
    before = stamps(tmp_path / "line")
    capsys.readouterr()
    assert command(path, tmp_path / "line") == 1
    assert "output already exists" in capsys.readouterr().err and stamps(tmp_path / "line") == before


def test_r7_a_point_that_had_too_little_memory_is_solved_again(model, tmp_path, monkeypatch):
    path, out = model(), tmp_path / "out"
    refused_at(monkeypatch, path, out, 1, f"the point ended; {multiphysics_sweep._memory_words(2)}")
    assert (out / MARK).is_file()                      # the sweep ended by itself, and a point is left
    assert command(path, out, "--resume") == 0
    assert command(path, tmp_path / "line") == 0
    same(out, tmp_path / "line", log=False)


def test_a_file_system_without_locks_still_solves(model, tmp_path, monkeypatch):
    fcntl = pytest.importorskip("fcntl")
    import errno

    def no_locks(*arguments):
        raise OSError(errno.ENOLCK, "No locks available")
    monkeypatch.setattr(fcntl, "flock", no_locks)
    path, out = model((0.05, 0.1)), tmp_path / "out"
    interrupted(monkeypatch, path, out, 1)
    assert command(path, out, "--resume") == 0 and not (out / MARK).exists()
