# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The advisory memory of POST /api/model3d/cad/estimate (cad_document_v12.md section 15, correction of stage
7b; v14 section 9): ``memory_advice_mb`` after ``memory_mb``, the largest of the version 12 model, the
per-path term of each solve (the direct solver's predicted fill, or the structural conjugate-gradient
term) and, for a coupled study, the coupled sum. It is advice only: ``memory_mb`` alone refuses."""
import json
import math
from pathlib import Path

import pytest

from simcase.studio import cad_limits, cad_mesh, cad_study

from test_studio_cad_estimate import expected_of, native, record_case  # noqa: F401

T, N = 120_000.0, 42_000.0


def direct(c, t, n):
    return 145.0 + 3.0 * t / 1000.0 + 14.0 * (c * n ** 1.65) / 1e6


def test_the_electric_term_is_the_direct_path_with_c_1_80():
    assert cad_limits.path_mb("electric", T, N) == pytest.approx(direct(1.80, T, N), rel=1e-12)


def structural_direct(t, n):
    """The structural direct term with the fill of stage 7d (v12 section 15)."""
    fill = max(1.62 * n ** 1.65, 0.94 * n ** 1.733, 0.49 * n ** 1.789)
    return 145.0 + 3.0 * t / 1000.0 + 14.0 * fill / 1e6


def test_the_structural_term_before_meshing_bounds_the_path():
    """Before meshing: n_free at most 3N; direct (the structural fill of stage 7d) at or below 10 000 free
    components, else the larger of the direct and conjugate-gradient terms, the path depending on a reach not
    known yet."""
    small_t, small_n = 9_000.0, 3_000.0                                    # 3N = 9000
    assert cad_limits.path_mb("structural", small_t, small_n) == pytest.approx(structural_direct(small_t, 9_000.0))
    cg = 145.0 + 7.0 * T / 1000.0
    assert cad_limits.path_mb("structural", T, N) == pytest.approx(max(structural_direct(T, 3 * N), cg))
    compact = cad_limits.path_mb("structural", T, 3_400.0)                  # 3N = 10 200: the CG term is larger
    assert compact == pytest.approx(max(structural_direct(T, 10_200.0), cg)) and compact == pytest.approx(cg)


def test_heat_has_no_per_path_term():
    assert cad_limits.path_mb("steady_heat", T, N) is None and cad_limits.path_mb("transient_heat", T, N) is None


def test_the_coupled_sum_counts_every_part_the_run_solves():
    assert cad_limits.coupled_mb(["electric", "transient_heat"], T) == pytest.approx(
        145.0 + 2.49 * (3.262 + 2.493) * 120.0)
    assert cad_limits.coupled_mb(["steady_heat", "structural"], T) == pytest.approx(
        145.0 + 2.49 * (1.851 + 9.061) * 120.0)
    assert cad_limits.coupled_mb(["electric", "transient_heat", "structural"], T) == pytest.approx(
        145.0 + 2.49 * (3.262 + 2.493 + 9.061) * 120.0)


def test_the_advice_is_the_largest_and_never_below_the_model():
    kinds = ["electric", "steady_heat"]
    v12 = cad_limits.memory_mb(kinds, T, N)
    plain = cad_limits.advice_mb(kinds, T, N)
    assert plain == pytest.approx(max(v12, direct(1.80, T, N)))
    coupled = cad_limits.advice_mb(kinds, T, N, coupled=True)
    assert coupled == pytest.approx(max(v12, direct(1.80, T, N), cad_limits.coupled_mb(kinds, T)))
    tiny = cad_limits.advice_mb(["steady_heat"], 100.0, 35.0)
    assert tiny == pytest.approx(cad_limits.memory_mb(["steady_heat"], 100.0, 35.0))


@pytest.mark.parametrize("name", ["electric", "transient_heat", "joule"])
def test_the_estimate_carries_the_advice_after_memory_mb(name):
    doc, study, h = record_case(name)
    out = cad_study.estimate(doc, study, h)
    assert list(out)[:6] == ["ok", "tetrahedra", "nodes", "memory_mb", "memory_advice_mb", "time_s"], out
    expected, (kinds, steps) = expected_of(doc, study, h)
    t = cad_limits.ESTIMATE_FACTOR * expected
    n = cad_limits.NODES_PER_TETRAHEDRON * t
    assert out["memory_mb"] == math.ceil(cad_limits.memory_mb(kinds, t, n, steps))          # version 12, unchanged
    assert out["memory_advice_mb"] == math.ceil(cad_limits.advice_mb(kinds, t, n, steps))
    assert out["memory_advice_mb"] >= out["memory_mb"]


def test_a_coupled_estimate_takes_the_coupled_sum():
    from test_studio_cad_coupling import coupled
    doc = coupled(dict(kind="joule", coupling=dict(iterations=20)))
    out = cad_study.estimate(doc, "study99", 2.0)
    assert "coupling" in out, out
    expected, (kinds, steps) = expected_of(doc, "study99", 2.0)
    t = cad_limits.ESTIMATE_FACTOR * expected
    n = cad_limits.NODES_PER_TETRAHEDRON * t
    assert out["memory_advice_mb"] == math.ceil(cad_limits.advice_mb(kinds, t, n, steps, coupled=True))
    assert out["memory_advice_mb"] >= math.ceil(cad_limits.coupled_mb(kinds, t))


def test_a_coupled_thermoelastic_run_adds_what_it_keeps_per_saved_interval():
    """v14 section 9, "Results kept per saved interval": (0.34 max(0, n - 10) + 0.02 max(0, N - 10)) T / 1000
    MB, nothing up to 10 saved intervals and 10 steps (every run the factor 2.49 was fitted on); the
    contract's example, 50 saved intervals of 50 steps at 175 000 tetrahedra, adds about 2.5 GB, and saving
    every step 0.36 MB per 1000 tetrahedra per step."""
    assert cad_limits.kept_mb(10, 10, 175_000.0) == 0.0 and cad_limits.kept_mb(3, 7, 175_000.0) == 0.0
    assert cad_limits.kept_mb(50, 50, 175_000.0) == pytest.approx((0.34 * 40 + 0.02 * 40) * 175.0)   # 2520 MB
    assert cad_limits.kept_mb(11, 11, 1000.0) == pytest.approx(0.36)
    assert cad_limits.kept_mb(10, 60, 1000.0) == pytest.approx(0.02 * 50)    # few saved of many steps
    kinds = ["transient_heat", "structural"]
    assert cad_limits.coupled_mb(kinds, T, (50, 50)) == pytest.approx(
        cad_limits.coupled_mb(kinds, T) + cad_limits.kept_mb(50, 50, T))
    assert cad_limits.advice_mb(kinds, T, N, 50, coupled=True, kept=(50, 50)) >= cad_limits.coupled_mb(kinds, T, (50, 50))
    # on several meshes the kept results are the structure's: on its mesh's tetrahedra only
    meshes = [(["transient_heat"], 2 * T, 2 * N), (["structural"], T, N)]
    plain = cad_limits.advice_meshes(meshes, 50, coupled=True)
    kept = cad_limits.advice_meshes(meshes, 50, coupled=True, kept=(50, 50))
    assert kept == pytest.approx(max(plain, kept)) and kept - plain <= cad_limits.kept_mb(50, 50, T) + 1e-9


def _loop_document(steps=10, every=1, **material):
    import test_studio_cad_thermoelastic as te
    heat = dict(te.HEAT, time=dict(end_s=10.0, steps=steps, save_every=every))
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=dict(thermoelastic=True))
    return te.v14([te.symmetry(81, te.LEFT, te.BOTTOM, te.START)], study, dict(te.SYNTHETIC, **material), source=3.8e6,
                  also=[heat])


def _counts(doc, h):
    expected, (kinds, steps) = expected_of(doc, "study99", h)
    t = cad_limits.ESTIMATE_FACTOR * expected
    return expected, kinds, steps, t, cad_limits.NODES_PER_TETRAHEDRON * t


def _held(heat, structure, share, saved, steps):
    """cad_document_v16.md section 21.2: what a loop holds without and with its kept factorization."""
    without = 145 + (2.5 * heat + 5.5 * structure + 0.04 * max(0, steps - 10) * heat
                     + 0.34 * max(0, saved - 10) * structure) / 1000.0
    return without, without + 8e-6 * (5.3 + 4.0 * share) * structure ** (4.0 / 3.0)


@pytest.mark.parametrize("steps, every, over", [(10, 1, False), (10, 2, False), (50, 1, True), (50, 5, False), (60, 60, False)])
def test_the_estimate_of_a_coupled_thermoelastic_study_is_what_its_loop_holds(native, steps, every, over):
    """v16 section 21.2: the larger of memory_mb and what a loop that keeps its factorization holds, with its saved
    intervals and steps beyond ten; no path is left open, so no figure for each. memory_mb is version 12's, unchanged."""
    doc = _loop_document(steps, every)
    out = cad_study.estimate(doc, "study99", 2.0)
    assert "coupling" in out, out
    expected, kinds, nsteps, t, n = _counts(doc, 2.0)
    saved = len(sorted({0, steps, *range(0, steps + 1, every)})) - 1
    v12 = cad_limits.memory_mb(kinds, t, n, nsteps)
    checked = cad_study.check(doc, "study99", 2.0)
    share = min(1.0, cad_mesh.counted_volume(dict(checked["prepared"], doc=checked["model"])) / expected)
    held = _held(1.2 * expected, 1.2 * expected, share, saved, steps)[1]
    assert out["memory_mb"] == math.ceil(v12)
    assert out["memory_advice_mb"] == math.ceil(max(v12, held)) and (held > v12) == over, (out, held)
    assert "memory_iterative_mb" not in out and "memory_factor_mb" not in out


def test_a_loop_whose_factorization_is_not_expected_to_fit_gives_both_figures(native):
    """The block at h 0.25: the iteration's figure without the factor, and the limit, up to which it may still factor."""
    doc = _loop_document()
    out = cad_study.estimate(doc, "study99", 0.25)
    expected, kinds, steps, t, n = _counts(doc, 0.25)
    keys = list(out)
    assert keys[keys.index("memory_advice_mb") + 1:][:2] == ["memory_iterative_mb", "memory_factor_mb"]
    assert out["memory_iterative_mb"] == math.ceil(_held(1.2 * expected, 1.2 * expected, 0.0, 10, steps)[0]) == 3314
    assert out["memory_factor_mb"] == out["memory_advice_mb"] == out["limits"]["memory_mb"] == 8192
    assert out["memory_mb"] == math.ceil(cad_limits.memory_mb(kinds, t, n, steps))


@pytest.mark.parametrize("table", ["young_modulus", "thermal_expansion"])
def test_a_loop_with_a_table_keeps_the_coupled_sum(native, table):
    values = dict(young_modulus={"kelvin": [250.0, 500.0], "values": [1e9, 0.9e9]},
                  thermal_expansion={"kelvin": [250.0, 500.0], "values": [1e-5, 1.4e-5]})
    doc = _loop_document(**{table: values[table]})
    out = cad_study.estimate(doc, "study99", 1.0)
    _, kinds, steps, t, n = _counts(doc, 1.0)
    how = dict(coupled=True, kept=(10, 10))
    assert out["memory_advice_mb"] == math.ceil(cad_limits.advice_mb(kinds, t, n, steps, **how))
    assert (out["memory_iterative_mb"], out["memory_factor_mb"]) == tuple(
        math.ceil(v) for v in cad_limits.advice_paths_mb(kinds, t, n, steps, **how))


def test_no_measured_loop_needed_more_than_its_figure():
    """data/cad_loop_time.json: every run, in air too, against what its loop is expected to hold, not the larger memory_mb."""
    data = json.loads((Path(__file__).parent / "data" / "cad_loop_time.json").read_text(encoding="utf-8"))
    shares = {(r["file"], r["diagonal_over_h"]): r["volume_share"] for r in data["runs"] + data["memory_runs"]
              if "volume_share" in r}
    ratios = {}
    for r in data["runs"] + data["memory_runs"]:
        share = shares.get((r["file"], r["diagonal_over_h"]), 0.0)
        held = cad_limits.loop_mb(1.2 * r["count"], 1.2 * r["count_structure"], share, r["saved"], r["intervals"])
        assert held == pytest.approx(_held(1.2 * r["count"], 1.2 * r["count_structure"], share, r["saved"], r["intervals"]))
        ratios[r["file"], r["diagonal_over_h"], r["intervals"], r["saved"], r["air"]] = r["peak_mb"] / held[1]
    assert len(ratios) == 33 and max(ratios.values()) < 1, ratios


def test_the_structural_fill_covers_a_cube():
    """v12 section 15, correction of stage 7d: the structural fill is the largest of 1.62 n^1.65 (the slab's,
    kept, so nothing decreases), 0.94 n^1.733 and 0.49 n^1.789; the electric fill is unchanged. Before meshing
    (n = 3N = 1.05 T) the direct term grows over the old fill by the contract's factors (1.03 at T 5000, 1.09
    at 10 000, 1.36 at 50 000, 1.63 at 200 000) and passes version 12's structural value above T of about 3840
    instead of 4790."""
    for n in (1_000.0, 16_000.0, 97_000.0, 1e6):
        expected = max(1.62 * n ** 1.65, 0.94 * n ** 1.733, 0.49 * n ** 1.789)
        assert cad_limits.fill_entries("structural", n) == pytest.approx(expected, rel=1e-15)
        assert cad_limits.fill_entries("structural", n) >= 1.62 * n ** 1.65
        assert cad_limits.fill_entries("electric", n) == pytest.approx(1.80 * n ** 1.65, rel=1e-15)
    assert cad_limits.fill_entries("structural", 97_000.0) == pytest.approx(0.94 * 97_000.0 ** 1.733, rel=1e-15)
    assert cad_limits.fill_entries("structural", 1e6) == pytest.approx(0.49 * 1e6 ** 1.789, rel=1e-15)

    def old(t):
        return direct(1.62, t, 1.05 * t)

    def new(t):
        return cad_limits.direct_mb("structural", t, 1.05 * t)

    for t, factor in ((5_000.0, 1.03), (10_000.0, 1.09), (50_000.0, 1.36), (200_000.0, 1.63)):
        assert new(t) / old(t) == pytest.approx(factor, rel=0.005)     # the contract's factors, rounded

    def v12(t):
        return cad_limits.memory_mb(["structural"], t, 0.35 * t)

    assert new(3_800.0) < v12(3_800.0) < new(3_900.0) / (v12(3_900.0) / v12(3_800.0))   # crossing near 3840
    assert old(4_750.0) < v12(4_750.0) and old(4_850.0) > v12(4_850.0)                     # the old one near 4790
