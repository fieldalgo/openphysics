# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The uncertainty driver with worker processes (``workers``):

* Q1 uncertainty.json is byte-identical for workers None, 1, 2 and 4: the slab with a Latin hypercube,
  with Sobol indices, with Morris, and the flat slab whose samples with k <= 0 fail, in both modes;
* Q3b a worker that ends once while it holds a sample: the same report, and one run more;
* Q4 a run stopped after 40 samples leaves no worker and resumes with 1 or 2 workers to the same
  report, each sample recorded once; Q4b the files it leaves are readable, and so are those of a stop
  inside save();
* Q8 workers with a callable model, or a workers value that is not a positive integer, is refused;
* the command line's --workers gives the same report.
"""
from __future__ import annotations

import copy
import json
import multiprocessing
import shutil
import sys
from pathlib import Path

import pytest

import simcase.points as points_module
import simcase.uncertainty_analysis as driver
from simcase import UncertaintyError, uncertainty

sys.path.insert(0, str(Path(__file__).parent))
import points_runners  # noqa: E402
import uncertainty_models as M  # noqa: E402
from test_optimize import FLAT_SLAB  # noqa: E402
from test_points import no_worker_left  # noqa: E402
from test_uncertainty_documents import INPUTS, model, slab_spec  # noqa: E402

BOUNDED = [
    {"name": "T0", "path": "physics.heat1.prescribed_temperature.left",
     "distribution": {"type": "uniform", "lower": "296 K", "upper": "304 K"}},
    {"name": "q", "path": "physics.heat1.inward_heat_flux.right",
     "distribution": {"type": "triangular", "lower": "8e4 W/m^2", "mode": "1e5 W/m^2", "upper": "1.2e5 W/m^2"}},
    INPUTS[2],
]
FAILING = {"inputs": [{"name": "k", "path": "physics.heat1.thermal_conductivity",
                       "distribution": {"type": "normal", "mean": "50 W/(m K)", "std": "25 W/(m K)"}}],
           "outputs": [{"name": "T_max", "result": "maximum_temperature"}],
           "design": {"method": "latin_hypercube", "samples": 32, "replicates": 2, "seed": 35}}

CASES = {
    "latin_hypercube": (lambda: slab_spec(samples=64, replicates=4, seed=61, exceedance={"T_max": "322 K"}), model),
    "sobol_indices": (lambda: slab_spec("sobol", samples=16, replicates=2, seed=62, sobol_indices=True), model),
    "morris": (lambda: slab_spec(samples=4, replicates=2, seed=63, inputs=BOUNDED,
                                 morris={"trajectories": 8, "levels": 4}), model),
    "failures_report": (lambda: copy.deepcopy(FAILING), lambda: copy.deepcopy(FLAT_SLAB)),
    "failures_exclude": (lambda: {**copy.deepcopy(FAILING), "failures": "exclude"}, lambda: copy.deepcopy(FLAT_SLAB)),
}


def report(tmp_path, name, spec, doc, **kw) -> bytes:
    folder = tmp_path / name
    uncertainty(spec, model=doc, out=folder, **kw)
    return (folder / "uncertainty.json").read_bytes()


# ----------------------------------------------------------------------------- Q1

@pytest.mark.slow
@pytest.mark.parametrize("case", list(CASES))
def test_q1_the_report_is_byte_identical_whatever_the_number_of_workers(case, tmp_path):
    make_spec, make_model = CASES[case]
    got = {w: report(tmp_path, f"w{w}", make_spec(), make_model(), workers=w) for w in (None, 1, 2, 4)}
    print(f"Q1 {case}: {len(got[None])} bytes; identical {[got[w] == got[None] for w in (1, 2, 4)]}")
    assert all(got[w] == got[None] for w in got)


# ----------------------------------------------------------------------------- Q3b

def test_q3b_a_worker_that_ends_once_changes_nothing_but_one_more_run(tmp_path, monkeypatch):
    s = slab_spec(samples=8, replicates=2, seed=64)
    whole = report(tmp_path, "whole", s, model())
    count, kill = tmp_path / "count", tmp_path / "kill"
    monkeypatch.setenv(points_runners.COUNT_FILE, str(count))
    monkeypatch.setenv(points_runners.KILL_FILE, str(kill))
    monkeypatch.setenv(points_runners.KILL_AT, "5")
    monkeypatch.setattr(points_module, "RUNNER", "points_runners:counting")
    assert report(tmp_path, "killed", s, model(), workers=2) == whole
    assert kill.exists() and len(count.read_text().splitlines()) == 16 + 1


# ----------------------------------------------------------------------------- Q4, Q4b

def _complete_lines(path: Path) -> list[dict]:
    data = path.read_bytes()
    end = data.rfind(b"\n") + 1
    return [json.loads(line) for line in data[:end].decode("utf-8").splitlines()]


def test_q4_a_stopped_run_leaves_no_worker_and_resumes_with_other_workers(tmp_path, monkeypatch):
    s = slab_spec(samples=16, replicates=4, seed=65, exceedance={"T_max": "322 K"})
    whole = report(tmp_path, "whole", s, model())
    seen = []

    def stop(k):
        seen.append(k)
        if len(seen) == 40:
            raise KeyboardInterrupt
    part = tmp_path / "part"
    monkeypatch.setattr(driver, "_after_sample", stop)
    with pytest.raises(KeyboardInterrupt):
        uncertainty(s, model=model(), out=part, workers=4)
    assert no_worker_left(10.0)
    monkeypatch.setattr(driver, "_after_sample", None)
    lines = _complete_lines(part / "samples.jsonl")             # Q4b: every complete line is a record
    assert len(lines) == 1 + 40 and not (part / "uncertainty.json").exists()
    assert not list(part.glob("*.tmp"))
    for workers in (1, 2):
        again = tmp_path / f"again{workers}"
        shutil.copytree(part, again)
        uncertainty(s, model=model(), out=again, resume=True, workers=workers)
        assert (again / "uncertainty.json").read_bytes() == whole
        indices = [r["index"] for r in _complete_lines(again / "samples.jsonl")[1:]]
        assert sorted(indices) == list(range(64))


def test_q4b_a_stop_inside_save_leaves_no_half_report(tmp_path, monkeypatch):
    s = spec_callable = {"inputs": M.LINEAR_INPUTS, "outputs": [{"name": "y"}],
                         "design": {"method": "latin_hypercube", "samples": 8, "replicates": 2, "seed": 66}}
    real = driver.os.replace

    def interrupted(src, dst):
        raise KeyboardInterrupt
    monkeypatch.setattr(driver.os, "replace", interrupted)
    with pytest.raises(KeyboardInterrupt):
        uncertainty(s, model=M.linear, out=tmp_path)
    assert not (tmp_path / "uncertainty.json").exists() and not list(tmp_path.glob("*.tmp"))
    monkeypatch.setattr(driver.os, "replace", real)
    uncertainty(spec_callable, model=M.linear, out=tmp_path, resume=True)
    json.loads((tmp_path / "uncertainty.json").read_text(encoding="utf-8"))


# ----------------------------------------------------------------------------- Q8

def test_q8_workers_with_a_callable_or_a_bad_value_is_refused():
    s = {"inputs": M.LINEAR_INPUTS, "outputs": [{"name": "y"}],
         "design": {"method": "latin_hypercube", "samples": 8, "replicates": 2, "seed": 1}}
    with pytest.raises(UncertaintyError, match="workers: a callable model is evaluated in this process"):
        uncertainty(s, model=M.linear, workers=2)
    with pytest.raises(UncertaintyError, match="workers: must be a positive integer, or None"):
        uncertainty(slab_spec(samples=4, replicates=2), model=model(), workers=0)
    assert not multiprocessing.active_children()


# ----------------------------------------------------------------------------- the command line

def test_the_command_line_takes_workers(tmp_path):
    from test_uncertainty_documents import SLAB, _cli
    (tmp_path / "slab.json").write_text(json.dumps(SLAB), encoding="utf-8")
    spec = {"model": "slab.json", **slab_spec(samples=4, replicates=2, seed=67)}
    (tmp_path / "spec.json").write_text(json.dumps(spec), encoding="utf-8")
    one = _cli("uncertainty", "spec.json", "-o", "one", cwd=tmp_path)
    two = _cli("uncertainty", "spec.json", "-o", "two", "--workers", "2", cwd=tmp_path)
    assert one.returncode == two.returncode == 0, two.stderr
    assert (tmp_path / "one" / "uncertainty.json").read_bytes() == (tmp_path / "two" / "uncertainty.json").read_bytes()


# ----------------------------------------------------------------------------- Q7b

PARENT = """
import sys, tempfile
sys.path[:0] = [{here!r}, {support!r}]
from process_memory import peak_rss_bytes
from simcase import uncertainty
from test_uncertainty_documents import model, slab_spec
if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        uncertainty(slab_spec(samples=64, replicates=4, seed=61), model=model(), out=d, workers={workers})
    print(peak_rss_bytes())
"""


@pytest.mark.slow
def test_q7b_the_parent_s_peak_memory_with_workers_is_not_above_the_serial_run(tmp_path):
    import os
    import subprocess
    here = Path(__file__).parent
    peaks = {}
    for workers in (None, 4):
        script = tmp_path / f"parent_{workers}.py"
        script.write_text(PARENT.format(here=str(here), support=str(here.parent / "_support"), workers=workers),
                          encoding="utf-8")
        p = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=600,
                           env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
        assert p.returncode == 0, p.stderr
        peaks[workers] = int(p.stdout.split()[-1])
    print(f"Q7b: parent peak RSS serial {peaks[None] / 2**20:.1f} MiB, with 4 workers {peaks[4] / 2**20:.1f} MiB")
    assert peaks[4] <= peaks[None]
