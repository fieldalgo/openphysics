# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Edge cases of the uncertainty driver found in review: each gave a wrong result without a word, lost
the work resume exists for, or crashed after all the runs.

1. two inputs naming one value of the model (one string, or two spellings) are refused by both names;
2. resume compares each recorded row's place in the design and its SI inputs with the present design;
3. resume drops an incomplete last line (a run killed while writing it) and refuses a broken line before;
4. an exceedance threshold in a wrong unit is refused after the first successful run, not after all;
5. a folder that holds samples is not overwritten without resume;
6. a constant output's Sobol indices are withheld (zero variance) and the report is written;
7. with failures "exclude", a replicate with fewer than 2 successful samples withholds the statistic,
   and the samples used per replicate are given.
"""
from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import numpy as np
import pytest

import simcase.uncertainty_analysis as driver
from simcase import UncertaintyError, uncertainty, uncertainty_plan

sys.path.insert(0, str(Path(__file__).parent))
import uncertainty_models as M  # noqa: E402
from test_optimize import SLAB  # noqa: E402
from test_uncertainty_documents import INPUTS, slab_spec  # noqa: E402


def spec(inputs=M.LINEAR_INPUTS, method="latin_hypercube", samples=16, replicates=2, seed=5, **extra):
    analysis = extra.pop("analysis", {})
    return {"inputs": copy.deepcopy(inputs), "outputs": [{"name": "y"}],
            "design": {"method": method, "samples": samples, "replicates": replicates, "seed": seed},
            "analysis": analysis, **extra}


def lines_of(folder) -> list[str]:
    return (Path(folder) / "samples.jsonl").read_text(encoding="utf-8").splitlines()


# ----------------------------------------------------------------------------- 1. one value, two inputs

T0_AGAIN = {"name": "T0b", "distribution": {"type": "normal", "mean": "300 K", "std": "1 K"}}


@pytest.mark.parametrize("path", ["physics.heat1.prescribed_temperature.left",
                                  'physics.heat1.prescribed_temperature["left"]'])
def test_two_inputs_on_one_value_are_refused_by_both_names(path, monkeypatch):
    import simcase.optimization as opt
    runs = []
    monkeypatch.setattr(opt, "_run_point", lambda *a, **k: runs.append(1))
    s = slab_spec(samples=4, replicates=2, inputs=[*INPUTS, {**T0_AGAIN, "path": path}])
    with pytest.raises(UncertaintyError) as err:
        uncertainty(s, model=copy.deepcopy(SLAB))
    words = str(err.value)
    assert words.startswith("inputs[3].path: ") and "'T0b'" in words and "'T0'" in words
    assert "name the same value of the model" in words
    assert runs == []


def test_the_reader_s_quoted_spelling_is_one_input_path():
    inputs = [{**INPUTS[0], "path": 'physics.heat1.prescribed_temperature["left"]'}, *INPUTS[1:]]
    assert uncertainty_plan(slab_spec(samples=4, replicates=2, inputs=inputs), model=copy.deepcopy(SLAB))["total"] == 8


# ----------------------------------------------------------------------------- 2. resume checks the rows

def test_resume_refuses_a_recorded_input_that_this_design_does_not_draw(tmp_path):
    s = spec()
    uncertainty(s, model=M.linear, out=tmp_path)
    lines = lines_of(tmp_path)
    kept = json.loads(lines[4])                       # design row 3
    kept["inputs"]["x2"]["si"] += 1.0
    lines[4] = json.dumps(kept)
    (tmp_path / "samples.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(UncertaintyError) as err:
        uncertainty(s, model=M.linear, out=tmp_path, resume=True)
    words = str(err.value)
    assert "line 5: row 3 records x2 = " in words and "this design draws" in words
    import numpy
    import scipy
    assert f"numpy {numpy.__version__} and scipy {scipy.__version__}" in words


def test_resume_refuses_a_row_recorded_at_another_place_of_the_design(tmp_path):
    s = spec()
    uncertainty(s, model=M.linear, out=tmp_path)
    lines = lines_of(tmp_path)
    kept = json.loads(lines[2])
    kept["replicate"] = 1
    lines[2] = json.dumps(kept)
    (tmp_path / "samples.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(UncertaintyError, match="line 3: row 1 is recorded as"):
        uncertainty(s, model=M.linear, out=tmp_path, resume=True)


# ----------------------------------------------------------------------------- 3. a run killed mid-line

def test_resume_drops_an_incomplete_last_line_and_runs_that_sample_again(tmp_path):
    s = spec()
    whole, part = tmp_path / "whole", tmp_path / "part"
    uncertainty(s, model=M.linear, out=whole)
    data = (whole / "samples.jsonl").read_bytes()
    cut = data.rfind(b"\n", 0, len(data) - 1) + 1 + 40     # 40 bytes into the last line
    part.mkdir()
    (part / "samples.jsonl").write_bytes(data[:cut])
    seen = []

    def counted(x):
        seen.append(len(x["x1"]))
        return M.linear(x)
    counted.__module__, counted.__qualname__, counted.__name__ = M.linear.__module__, "linear", "linear"
    uncertainty(s, model=counted, out=part, resume=True)
    assert seen == [1]
    assert (part / "samples.jsonl").read_bytes() == data
    assert (part / "uncertainty.json").read_bytes() == (whole / "uncertainty.json").read_bytes()


def test_resume_refuses_a_broken_line_before_the_last(tmp_path):
    s = spec()
    uncertainty(s, model=M.linear, out=tmp_path)
    lines = lines_of(tmp_path)
    lines[3] = lines[3][:20]
    (tmp_path / "samples.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(UncertaintyError, match="line 4 is not a complete record"):
        uncertainty(s, model=M.linear, out=tmp_path, resume=True)


# ----------------------------------------------------------------------------- 4. a threshold's unit

def test_a_threshold_in_a_wrong_unit_is_refused_after_the_first_run(monkeypatch):
    import simcase.optimization as opt
    real, runs = opt._run_point, []

    def counted(point, max_nodes=None):
        runs.append(1)
        return real(point, max_nodes)
    monkeypatch.setattr(opt, "_run_point", counted)
    s = slab_spec(samples=4, replicates=2, exceedance={"T_max": "3 mm"})
    with pytest.raises(UncertaintyError, match="analysis.exceedance.T_max: '3 mm' is not a value in K"):
        uncertainty(s, model=copy.deepcopy(SLAB))
    assert runs == [1]


# ----------------------------------------------------------------------------- 5. no silent overwrite

def test_a_folder_with_samples_is_not_overwritten_without_resume(tmp_path):
    s = spec()
    uncertainty(s, model=M.linear, out=tmp_path)
    before = (tmp_path / "samples.jsonl").read_bytes()
    with pytest.raises(UncertaintyError) as err:
        uncertainty(s, model=M.linear, out=tmp_path)
    assert "already holds samples" in str(err.value) and "resume=True (--resume)" in str(err.value)
    assert "another folder" in str(err.value)
    assert (tmp_path / "samples.jsonl").read_bytes() == before


# ----------------------------------------------------------------------------- 6. a constant output

def test_a_constant_output_withholds_its_indices_and_the_report_is_written(tmp_path):
    s = spec(method="sobol", analysis={"sobol_indices": True})
    r = uncertainty(s, model=lambda x: {"y": np.full(len(x["x1"]), 5.0)}, out=tmp_path)
    assert r.sobol_indices["y"]["withheld"] == "the output's variance is zero in replicate 0, so its indices " \
                                              "are not defined"
    assert r.statistics["y"]["std"]["value"] == 0.0
    saved = json.loads((tmp_path / "uncertainty.json").read_text(encoding="utf-8"))
    assert saved["sobol_indices"]["y"]["withheld"] == r.sobol_indices["y"]["withheld"]


# ----------------------------------------------------------------------------- 7. few samples left

def _failing_in_replicate_1(s, keep: int):
    """A model that fails every row of replicate 1 but its first ``keep``."""
    rows = uncertainty(s, model=M.linear).samples
    bad = {sm["inputs"]["x1"]["si"] for sm in rows if sm["replicate"] == 1 and sm["row"] >= keep}

    def model(x):
        y = M.linear(x)["y"].copy()
        y[np.isin(x["x1"], list(bad))] = np.nan
        return {"y": y}
    return model


@pytest.mark.parametrize("keep", [0, 1])
def test_exclude_withholds_a_replicate_with_fewer_than_two_samples(keep, tmp_path):
    s = spec(failures="exclude")
    r = uncertainty(s, model=_failing_in_replicate_1(s, keep), out=tmp_path)
    st = r.statistics["y"]
    assert st["withheld"] == (f"replicate 1 has {keep} successful samples; each replicate needs at least 2 "
                              f"(per replicate: [16, {keep}])")
    assert st["samples_per_replicate"] == [16, keep] and st["conditional_on_success"] is True
    assert json.loads((tmp_path / "uncertainty.json").read_text(encoding="utf-8"))["statistics"]["y"] == st


def test_exclude_gives_the_samples_used_per_replicate():
    s = spec(failures="exclude")
    r = uncertainty(s, model=_failing_in_replicate_1(s, 5))
    st = r.statistics["y"]
    assert st["samples_per_replicate"] == [16, 5] and st["samples"] == 21 and "mean" in st


def test_exclude_withholds_sobol_indices_of_a_replicate_with_fewer_than_two_blocks():
    s = spec(method="sobol", failures="exclude", analysis={"sobol_indices": True})
    rows = uncertainty(s, model=M.linear).samples
    bad = {sm["inputs"]["x1"]["si"] for sm in rows if sm["replicate"] == 1 and sm["part"] == "A" and sm["row"] >= 1}

    def model(x):
        y = M.linear(x)["y"].copy()
        y[np.isin(x["x1"], list(bad))] = np.nan
        return {"y": y}
    r = uncertainty(s, model=model)
    entry = r.sobol_indices["y"]
    assert entry["withheld"].startswith("replicate 1 has 1 successful blocks")
    assert entry["blocks_per_replicate"] == [16, 1]


# ----------------------------------------------------------------------------- round-off only (C6)

def _noisy(size):
    """1 + a deterministic, uniform-looking noise of relative size ``size`` (from the inputs' digits)."""
    def model(x):
        u = np.modf(x["x1"] * 1e6 + x["x2"] * 7e5)[0]           # in [0, 1)
        return {"y": 1.0 + size * (2.0 * np.abs(u) - 1.0)}
    return model


@pytest.mark.parametrize("size", [2e-16, 1e-14, 1e-13])
def test_an_output_that_varies_only_at_round_off_withholds_its_indices(size):
    s = spec(method="sobol", samples=64, analysis={"sobol_indices": True})
    r = uncertainty(s, model=_noisy(size))
    words = r.sobol_indices["y"].get("withheld", "")
    std = r.statistics["y"]["std"]["value"]
    print(f"C6: noise {size:g}: std {std:.3g} relative to max|y| ~1; withheld: {words!r}")
    assert words.startswith("the output varies only at round-off in replicate 0 (std ")
    assert "1024 eps max|y|" in words and "so its indices are not defined" in words
    assert "mean" in r.statistics["y"]


def test_an_output_that_varies_above_round_off_keeps_its_indices():
    s = spec(method="sobol", samples=64, analysis={"sobol_indices": True})
    r = uncertainty(s, model=lambda x: {"y": 1.0 + 1e-10 * x["x1"]})
    assert "withheld" not in r.sobol_indices["y"] and r.sobol_indices["y"]["x1"]["total"]["value"] > 0.9


def test_an_output_centred_on_zero_keeps_its_indices():
    s = spec(method="sobol", samples=64, analysis={"sobol_indices": True})
    r = uncertainty(s, model=lambda x: {"y": x["x1"] - 1.0})          # x1 ~ normal(1, ...): mean near zero
    assert "withheld" not in r.sobol_indices["y"]
    assert abs(r.statistics["y"]["mean"]["value"]) < 0.1 * r.statistics["y"]["std"]["value"]


def test_an_output_that_is_zero_everywhere_is_withheld_for_zero_variance():
    s = spec(method="sobol", analysis={"sobol_indices": True})
    r = uncertainty(s, model=lambda x: {"y": np.zeros(len(x["x1"]))})
    assert r.sobol_indices["y"]["withheld"].startswith("the output's variance is zero in replicate 0")
