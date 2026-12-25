# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The advisory memory on each path (cad_document_v14.md section 9, v16 section 15.4): where only the mesh and
its supports decide whether the structure iterates or factors, the estimate answer adds ``memory_iterative_mb``
and ``memory_factor_mb`` after ``memory_advice_mb``, the larger of the two. Existing keys keep their values.
"""
import copy
import json
import math
from pathlib import Path

import pytest
import cad_worker

from simcase.studio import cad_heat, cad_limits, cad_mesh, cad_study

FIXTURES = json.loads((Path(__file__).parent / "data" / "cad_physics_fixtures.json").read_text())


def test_an_order_1_structure_above_the_iterative_bound_has_two_paths():
    t, n = 20_000.0, 5_000.0                       # 3 N = 15 000 free unknowns from above: the path is open
    assert cad_limits.path_undecided(["structural"], t, n)
    iterative, direct = cad_limits.advice_paths_mb(["structural"], t, n)
    assert max(iterative, direct) == cad_limits.advice_mb(["structural"], t, n)
    assert iterative == max(cad_limits.memory_mb(["structural"], t, n), cad_limits.cg_mb(t))
    assert direct == max(cad_limits.memory_mb(["structural"], t, n), cad_limits.direct_mb("structural", t, 3 * n))
    assert iterative < direct
    # below the bound the solve factors, and heat or electric solves have one path
    assert cad_limits.advice_paths_mb(["structural"], t, 3_000.0) is None
    assert cad_limits.advice_paths_mb(["steady_heat"], t, n) is None
    assert cad_limits.advice_paths_mb(["electric"], t, n) is None
    # a coupled run's sum is in both
    both = cad_limits.advice_paths_mb(["steady_heat", "structural"], t, n, coupled=True)
    assert max(both) == cad_limits.advice_mb(["steady_heat", "structural"], t, n, coupled=True)


def test_an_order_2_structure_has_two_paths(amg):
    amg(False)                                          # the diagonal's line (the AMG line has its own tests)
    t, n = 20_000.0, 5_000.0
    iterative, direct = cad_limits.advice_paths_mb(["structural_p2"], t, n)
    assert iterative == cad_limits.memory_mb(["structural_p2"], t, n, path="iterative")
    assert iterative == cad_limits.BASE_MB_P2 + cad_limits.SLOPES_P2["structural_p2"] * t / 1000.0
    assert direct == cad_limits.advice_mb(["structural_p2"], t, n) == cad_limits.memory_mb(["structural_p2"], t, n)
    assert iterative < direct
    # past the factorization's compact model the referee may still let it factor: two paths, the factor's at most
    # the limit (here the line itself is above it)
    big_t, big_n = 400_000.0, 80_000.0
    assert cad_limits.factor_mb_p2(3 * (big_n + 1.22 * (big_n + big_t))) > cad_limits.limit_mb()
    line = cad_limits.BASE_MB_P2 + cad_limits.SLOPES_P2["structural_p2"] * big_t / 1000.0
    assert cad_limits.advice_paths_mb(["structural_p2"], big_t, big_n) == (line, max(line, cad_limits.limit_mb()))


def test_the_refusing_memory_is_unchanged():
    """``path`` only feeds the advice; memory_mb without it is the version 12 / section 15.4 value."""
    t, n = 20_000.0, 5_000.0
    for kinds in (["structural"], ["structural_p2"], ["steady_heat_p2", "structural_p2"]):
        assert cad_limits.memory_mb(kinds, t, n, path="direct") == cad_limits.memory_mb(kinds, t, n)


@pytest.fixture
def native():
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Compiled mesher required")


@pytest.mark.parametrize("order", [None, 2])
def test_the_estimate_route_answers_both_paths(native, monkeypatch, order):
    from simcase.studio import cad_replay
    real = cad_replay.replay

    def replay(doc, *args, **kwargs):              # the worker's reader of the key comes with section 15.7
        if isinstance(doc, dict) and doc.get("studies"):
            doc = dict(doc, studies=[{k: v for k, v in s.items() if k != "element_order"} for s in doc["studies"]])
        return real(doc, *args, **kwargs)
    monkeypatch.setattr(cad_replay, "replay", replay)
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(FIXTURES["plate"]))
    assert refusal is None
    face = "body3/extrude2/sketch1/{}"
    material = dict(id="mat90", name="Steel", thermal_conductivity=50.0, density=7800.0, specific_heat=460.0,
                    young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    conditions = [dict(id="bc1", kind="fixed", faces=[face.format("start")], unresolved=[]),
                  dict(id="bc2", kind="force", fx=0, fy=0, fz=-100.0, faces=[face.format("end")], unresolved=[])]
    study = dict(id="study99", name="S", kind="structural", **({"element_order": order} if order else {}))
    doc = dict(doc, version=11, materials=[material], bodies=[dict(body="body3", material="mat90")], interfaces=[],
               conditions=conditions, studies=[study])
    # h 1: 3 N above 10 000 at order 1; the order 2 factorization about 3235 MB. At order 1, whose memory is for 1.2 times the
    # count, the model's line covers both paths at h 1; at h 0.7 the factorization's term passes it
    h = 1.0 if order else 0.7
    out = cad_study.estimate(doc, "study99", h, None)
    assert out["ok"], out
    keys = list(out)
    at = keys.index("memory_advice_mb")
    assert keys[at + 1:at + 3] == ["memory_iterative_mb", "memory_factor_mb"], keys
    assert out["memory_advice_mb"] == max(out["memory_iterative_mb"], out["memory_factor_mb"])
    assert out["memory_iterative_mb"] < out["memory_factor_mb"]
    checked = cad_study.check(doc, "study99", h)
    expected, refusal = cad_mesh.limits_before_meshing(dict(checked["prepared"], doc=checked["model"]))
    assert refusal is None
    kinds = ["structural_p2"] if order else ["structural"]
    # the study solves once: a first-order structure at 1.2 times the count (cad_document_v16.md section 21.2)
    iterative, direct = cad_limits.advice_paths_mb(kinds, *cad_limits.before_meshing(expected), once=True)
    assert (out["memory_iterative_mb"], out["memory_factor_mb"]) == (math.ceil(iterative), math.ceil(direct))
    # at order 1 a coarse mesh whose structure factors (3 N below 10 000) has one path, no new keys; at order 2 a
    # fine one whose factorization's model is over the memory limit (h 0.7: about 26 400 MB) keeps both: the
    # referee may still let it factor, within the limit ("up to the limit")
    single = cad_study.estimate(doc, "study99", 0.7 if order else 2.0, None)
    if order:
        assert single["ok"] and single["memory_factor_mb"] == single["limits"]["memory_mb"] == 8192, single
        assert single["memory_iterative_mb"] < single["memory_factor_mb"] == single["memory_advice_mb"], single
    else:
        assert single["ok"] and "memory_iterative_mb" not in single and "memory_factor_mb" not in single, single



DATA = Path(__file__).parent / "data"
CALIBRATION_P2 = [r for r in json.loads((DATA / "cad_memory_calibration_p2.json").read_text())["runs"] if r["order"] == 2]
REFEREE_P2 = json.loads((DATA / "cad_factor_referee_p2.json").read_text())["runs"]


def kinds_of(run):
    return {"structural": ["structural_p2"], "cantilever": ["structural_p2"],
            "thermo": ["steady_heat_p2", "structural_p2"]}.get(run["kind"], ["steady_heat_p2"])


def test_the_factorization_s_term_is_its_model_at_most_the_limit(monkeypatch):
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    # the model on the order 2 base (BASE_MB_P2 in place of the model's 145 MB)
    assert cad_limits.factor_term_mb_p2(50_000) == cad_limits.factor_mb_p2(50_000) + 45.0 < 8192
    assert cad_limits.factor_mb_p2(215_313) > 29_000 and cad_limits.factor_term_mb_p2(215_313) == 8192.0
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "2000")
    assert cad_limits.factor_term_mb_p2(215_313) == 2000.0


def test_a_factorization_the_model_alone_puts_over_the_limit_is_in_the_estimate(monkeypatch):
    """An imported part of 215,313 order 2 unknowns on 36,459 tetrahedra: its factorization (allowed by the
    referee, cad_fill) peaked at 1,658 to 1,742 MB in the solve child; the line alone is 893 MB and the model 29 GB."""
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    t, unknowns, measured = 36_459, 215_313, 1_742.3
    line = cad_limits.memory_mb(["structural_p2"], t, 0, unknowns=unknowns, path="iterative")
    assert line < measured <= cad_limits.memory_mb(["structural_p2"], t, 0, unknowns=unknowns) == 8192.0


@pytest.mark.parametrize("limit", [1000, 2000, 4096, 8192, 16384])
def test_no_measured_model_is_newly_refused(monkeypatch, limit):
    """The factorization's term is at most the limit, so it never makes memory_mb exceed it: the refusal (memory_mb
    over the limit) is that of the version before, where the term counted only within the limit, for every
    measured order 2 run and every factorization measured for the referee."""
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(limit))
    points = [(kinds_of(r), r["tetrahedra"], r["nodes"], 3 * (r["nodes"] + r["quadratic_nodes"])) for r in CALIBRATION_P2]
    points += [(["structural_p2"], r["unknowns"] / 5.9, 0.0, r["unknowns"]) for r in REFEREE_P2]
    assert len(points) >= 60
    for kinds, t, n, unknowns in points:
        line = cad_limits.memory_mb(kinds, t, n, unknowns=unknowns, path="iterative")
        model = cad_limits.factor_mb_p2(unknowns)
        before = max(line, model) if model <= limit else line
        now = cad_limits.memory_mb(kinds, t, n, unknowns=unknowns)
        assert (now > limit) == (before > limit) and now >= before
        assert cad_limits.after_meshing_refusal(kinds, t, n) is None or before > limit


def test_a_large_order_2_structure_has_two_paths_the_factor_s_at_most_the_limit(monkeypatch, amg):
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    amg(False)
    t, n = 100_000.0, 20_000.0
    assert cad_limits.factor_mb_p2(3 * (n + 1.22 * (n + t))) > cad_limits.limit_mb()
    iterative, direct = cad_limits.advice_paths_mb(["structural_p2"], t, n)
    assert iterative == cad_limits.BASE_MB_P2 + cad_limits.SLOPES_P2["structural_p2"] * t / 1000.0 < direct == 8192.0


AMG_RUNS = json.loads((DATA / "cad_memory_amg_p2.json").read_text())["runs"]


@pytest.fixture
def amg(monkeypatch):
    """PyAMG loading, or not: simcase's lazy names come from structure3d_p2."""
    from simcase import structure3d_p2

    def set_to(value):
        monkeypatch.setattr(structure3d_p2, "amg_available", lambda: value)
        import simcase
        monkeypatch.setattr(simcase, "amg_available", lambda: value, raising=False)
    return set_to


def test_every_accepted_amg_run_is_under_090_of_the_amg_line_and_the_closest_is_pinned(amg):
    amg(True)
    assert len(AMG_RUNS) >= 25 and {r["shape"] for r in AMG_RUNS} == {"straight", "curved"}
    ratios = {(r["model"], r["shape"]): r["peak_mb"] / cad_limits.amg_line_mb(["structural_p2"], r["tetrahedra"])
              for r in AMG_RUNS}
    top = max(ratios, key=ratios.get)
    assert max(ratios.values()) <= 0.90 and top == ("package h 0.2, 8 pieces", "straight") and ratios[top] > 0.85


def test_the_amg_line_enters_the_advice_only(monkeypatch, amg):
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    t, n = 60_000.0, 15_000.0
    amg(False)
    assert cad_limits.amg_line_mb(["structural_p2"], t) is None
    without = cad_limits.advice_paths_mb(["structural_p2"], t, n)
    refusing = cad_limits.memory_mb(["structural_p2"], t, n)
    amg(True)
    line = cad_limits.BASE_MB_P2 + cad_limits.AMG_SLOPE_P2 * t / 1000.0
    assert cad_limits.amg_line_mb(["structural_p2"], t) == line
    iterative, direct = cad_limits.advice_paths_mb(["structural_p2"], t, n)
    assert iterative == line > without[0] and direct == max(without[1], line)
    assert cad_limits.memory_mb(["structural_p2"], t, n) == refusing          # the refusal's line is unchanged
    assert cad_limits.amg_line_mb(["structural"], t) is None and cad_limits.amg_line_mb(["steady_heat_p2"], t) is None
    # the bands where the refusal's line lies under an AMG run of the advice's slope: no refusal comes from the advice
    for limit in (2048, 4096, 8192):
        monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(limit))
        for r in AMG_RUNS:
            if r["peak_mb"] <= limit:
                assert cad_limits.after_meshing_refusal(["structural_p2"], r["tetrahedra"], 0) is None, (limit, r)
