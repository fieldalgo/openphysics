# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The structure's time when its factorization is kept (cad_document_v14.md section 9; v15 section 8): a coupled
thermo-elastic run whose E has no table times its structure as assembly once, one factorization and one
back-substitution per structure solve, ``13e-6 T + 9.9e-12 F^1.56 + I (1.5e-9 F + 0.6e-6 T)`` s, with I every
structure solve of the run (the iterations per interval times the intervals) and F the structural fill at 3N.
The model holds only where the path is known to be direct before meshing, 3N <= 10 000 on the structure's mesh;
where it is not known, and with a table on E, the structure part keeps version 14's rule (version 12's
structural term times the iteration count per interval). The heat part and the base are unchanged.
On one mesh at order 1, without a table of E or alpha, cad_document_v16.md section 21.2 times the run instead: solved
once, plus every solve of the loop. The estimate route's runs need the pinned CAD worker and the compiled mesher."""
import json
from pathlib import Path

import pytest

from simcase.studio import cad_limits, cad_study

from test_studio_cad_estimate import expected_of, native  # noqa: F401
import test_studio_cad_thermoelastic as te

RUNS = json.loads((Path(__file__).parent / "data" / "cad_loop_time.json").read_text(encoding="utf-8"))


def kept(t, n, solves):
    free = 3.0 * n
    fill = max(1.62 * free ** 1.65, 0.94 * free ** 1.733, 0.49 * free ** 1.789)
    return 13e-6 * t + 9.9e-12 * fill ** 1.56 + solves * (1.5e-9 * fill + 0.6e-6 * t)


def test_the_kept_model():
    t, n = 3_000.0, 3_000.0                                                  # 3N = 9000: direct
    assert cad_limits.kept_structure_s(t, n, 60) == pytest.approx(kept(t, n, 60), rel=1e-12)
    assert cad_limits.kept_structure_s(t, n, 60) < cad_limits.structural_s(t) * 6   # it lowers the time here


def test_the_path_is_known_to_be_direct_up_to_10_000_free_unknowns():
    """Either side of 3N = 10 000: at or below, the kept model replaces version 12's structural term times the
    iterations; above, version 14's rule stands, whatever the solves."""
    once, t = 2.2 + 30.0, 9_000.0
    below, above = 10_000 / 3.0, 10_003 / 3.0
    assert cad_limits.kept_known(below) and not cad_limits.kept_known(above)
    v14 = 2.2 + 6 * (once - 2.2)
    rest = once - 2.2 - 0.379 * t / 1000.0
    assert cad_study._coupled_time(once, 6, 10, t, below) == pytest.approx(2.2 + 6 * rest + kept(t, below, 60))
    assert cad_study._coupled_time(once, 6, 10, t, above) == pytest.approx(v14)
    assert cad_study._coupled_time(once, 6, 200, t, above) == pytest.approx(v14)
    assert cad_study._coupled_time(once, 6, None, t, below) == pytest.approx(v14)


def plate(steps=10, e=None, iterations=None):
    heat = dict(te.HEAT, time=dict(end_s=10.0, steps=steps, save_every=max(1, steps // 200)))
    coupling = dict(thermoelastic=True, **({"iterations": iterations} if iterations is not None else {}))
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=coupling)
    material = dict(te.SYNTHETIC, **({"young_modulus": e} if e is not None else {}))
    return te.v14([te.symmetry(81, te.LEFT, te.BOTTOM, te.START)], study, material, source=3.8e6, also=[heat])


def tenths(x):
    import math
    return math.ceil(x * 10 - 1e-9) / 10


def _sizes(doc, h):
    expected, (kinds, steps) = expected_of(doc, "study99", h)
    t = cad_limits.ESTIMATE_FACTOR * expected
    return t, cad_limits.NODES_PER_TETRAHEDRON * t, cad_limits.time_s(kinds, t, steps)


def loop(t, intervals, iterations, structure=None):
    """cad_document_v16.md section 21.2, from 1.2 times the counts: solved once, plus every solve of the loop."""
    s = t if structure is None else structure
    once = 2.2 + (0.370 * t + 0.001 * t * max(0, intervals - 10) + 0.379 * s) / 1000.0
    return once + iterations * intervals * (0.0009 * t + 0.0081 * s) / 1000.0


@pytest.mark.parametrize("h, steps, typical, worst", [(2.0, 10, 3.8, 8.6), (0.5, 10, None, None), (0.325, 10, None, None),
                                                      (1.3, 400, None, None)])
def test_a_loop_that_keeps_its_factorizations_is_timed_as_solved_once_and_its_solves(native, h, steps, typical, worst):
    """v16 section 21.2: on both sides of 3N = 10 000, at 1.2 times the count, every interval's iterations counted."""
    doc = plate(steps=steps)
    out = cad_study.estimate(doc, "study99", h)
    t = 1.2 * expected_of(doc, "study99", h)[0]
    assert out["time_s"] == tenths(loop(t, steps, 6)), out
    assert out["coupling"]["time_worst_s"] == tenths(loop(t, steps, 50)), out
    assert (out["margin"], out["time_margin"]) == (1.86, 1.2) and "memory_margin" not in out
    assert typical is None or (out["time_s"], out["coupling"]["time_worst_s"]) == (typical, worst)


def test_a_table_of_the_expansion_keeps_version_14s_rule(native):
    """The heat's capacity then follows the temperature, so each of the loop's heat solves factors anew."""
    doc = plate()
    doc["materials"][0]["thermal_expansion"] = te.ALPHA
    out = cad_study.estimate(doc, "study99", 1.0)
    t, n, once = _sizes(doc, 1.0)
    assert 3 * n > 10_000 and "time_margin" not in out
    assert out["time_s"] == tenths(2.2 + 6 * (once - 2.2)), out


def test_a_cube_in_air_with_a_table_of_the_expansion_is_warned_of_the_limit(native):
    """A 30 mm steel cube on the floor of a 100 mm box of air, the study lists the cube, ten steps at h 2.2 mm. The heat is
    factored at every solve on a mesh that fills a volume, 21 s each, so the run is stopped at the limit of 900 s."""
    import cad_enclosure_docs as D
    from simcase.studio import cad_replay
    upgraded = cad_replay.upgrade(D.part_on_floor(100.0, 30.0))
    assert upgraded["ok"], upgraded
    steel = te.material(density=7850.0, specific_heat=460.0, thermal_conductivity=50.0, young_modulus=2e11, poisson_ratio=0.3,
                        thermal_expansion={"kelvin": [200.0, 293.15, 1500.0], "values": [1.1e-5, 1.2e-5, 1.6e-5]})
    air = dict(id="mat91", name="Air", thermal_conductivity=0.026, density=1.2, specific_heat=1005.0)
    floor = ["body8/e7/s6/start"]
    doc = dict(upgraded["document"], materials=[steel, air],
               bodies=[dict(body="body8", material="mat90", heat_source_density=1e5), dict(body="body3", material="mat91")],
               conditions=[dict(id="bc1", kind="fixed", faces=floor, unresolved=[]),
                           dict(id="bc2", kind="fixed_temperature", kelvin=293.15, faces=floor, unresolved=[])],
               studies=[dict(te.HEAT, initial_kelvin=293.15, time=dict(end_s=100.0, steps=10, save_every=1)),
                        dict(id="study99", name="Structure", kind="thermo_structural", reference_kelvin=293.15, heat="study98",
                             bodies=["body8"], coupling=dict(thermoelastic=True))])
    out = cad_study.estimate(doc, "study99", 2.2)
    assert out["ok"] and 470_000 < out["counted"] < 490_000, out
    assert out["warning"]["key"] == "time_over_limit" and out["time_s"] > 900, out


def test_a_compact_body_of_400_000_tetrahedra_is_timed_as_iterating(native):
    """The block at h 0.25: its factorization is not expected to fit at 8,192 MB, so version 14's rule, the longer."""
    out = cad_study.estimate(plate(), "study99", 0.25)
    t, n, once = _sizes(plate(), 0.25)
    assert out["time_s"] == tenths(2.2 + 6 * (once - 2.2)) == 2760.9 and "time_margin" not in out, out


def test_a_factorization_that_would_not_fit_takes_the_longer_of_the_two_times(native, monkeypatch):
    doc = plate()
    monkeypatch.setattr(cad_limits, "loop_factor_fits", lambda structure, share: False)
    out = cad_study.estimate(doc, "study99", 1.0)
    t, n, once = _sizes(doc, 1.0)
    assert out["time_s"] == tenths(max(2.2 + 6 * (once - 2.2), loop(1.2 * t / 1.86, 10, 6))) == 56.0, out
    assert "time_margin" not in out
    # with very many intervals version 14's rule, which does not count them, is the shorter
    many = plate(steps=2000)
    out = cad_study.estimate(many, "study99", 1.0)
    t = 1.2 * expected_of(many, "study99", 1.0)[0]
    assert out["time_s"] == tenths(loop(t, 2000, 6)), out


def test_the_factorization_s_size_before_meshing_is_from_above():
    """Section 25's count of every measured mesh is below the line, on thin parts and on cubes."""
    line = [(r["file"], r["counted_entries"] / ((cad_limits.LOOP_FILL + cad_limits.LOOP_FILL_VOLUME * r["volume_share"])
                                             * (1.2 * r["count_structure"]) ** (4 / 3)))
            for r in RUNS["runs"] if "volume_share" in r]
    assert len(line) == 18 and max(v for _, v in line) < 1, line
    # at the default 8,192 MB
    fits = [cad_limits.loop_factor_fits(1.2 * count, share) for count, share in
            ((440_000, 0.0), (470_000, 0.0), (200_000, 0.9), (210_000, 0.9))]
    assert fits == [True, False, True, False]


def test_every_measured_loop_took_less_than_its_time():
    """data/cad_loop_time.json: as it ran, and with the typical six iterations in every interval at its own seconds a
    solve, since the loads there can need fewer."""
    over = {}
    for r in RUNS["runs"]:
        expected = loop(1.2 * r["count"], r["intervals"], 6, 1.2 * r["count_structure"])
        full = r["seconds"] + max(0, 6 * r["intervals"] - r["iterations"]) * (r["heat_s"] / r["iterations"]
                                                                             + r["structure_s"] / (r["iterations"] + 1))
        over[r["file"], r["diagonal_over_h"], r["intervals"], r["air"]] = max(r["seconds"], full) / expected
    assert len(over) == len(RUNS["runs"]) >= 25 and max(over.values()) < 1, over


def test_a_table_on_e_keeps_version_14s_rule(native):
    """E a table: the factorization is not kept, so the structure keeps version 12's term times the
    iteration count, as in version 14."""
    doc = plate(e={"kelvin": [250.0, 500.0], "values": [1e9, 0.9e9]})
    out = cad_study.estimate(doc, "study99", 2.0)
    expected, (kinds, steps) = expected_of(doc, "study99", 2.0)
    t = cad_limits.ESTIMATE_FACTOR * expected
    once = cad_limits.time_s(kinds, t, steps)
    assert out["time_s"] == tenths(2.2 + 6 * (once - 2.2)), out
    assert out["coupling"]["time_worst_s"] == tenths(2.2 + 50 * (once - 2.2)), out


def test_on_two_meshes_the_structure_part_is_the_structure_meshs(native):
    """v15 section 8: T and N of the structure's mesh; the heat mesh's part and each mesh's 2.2 s base as
    before."""
    heat = dict(te.HEAT, time=dict(end_s=10.0, steps=10, save_every=1), mesh=dict(h_mm=1.0))
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=dict(thermoelastic=True),
                 mesh=dict(h_mm=2.0))
    doc = dict(te.v14([te.symmetry(81, te.LEFT, te.BOTTOM, te.START)], study, te.SYNTHETIC, source=3.8e6,
                      also=[heat]), version=15)
    out = cad_study.estimate(doc, "study99", 1.0)
    heat_mesh, structure_mesh = out["meshes"]
    assert heat_mesh["parts"] == ["heat"] and structure_mesh["parts"] == ["structure"]
    # recompute from the unrounded counts the estimate used
    from simcase.studio import cad_mesh
    sizes = {}
    for part, h in (("heat", 1.0), ("structure", 2.0)):
        prepared, refusal = cad_mesh.prepare(doc, h, None)
        assert refusal is None, refusal
        estimate, refusal = cad_mesh.limits_before_meshing(dict(prepared, doc=doc))
        sizes[part] = cad_limits.before_meshing(estimate)
    (th, nh), (ts, ns) = sizes["heat"], sizes["structure"]
    once = cad_limits.time_s(["transient_heat"], th, 10) + cad_limits.time_s(["structural"], ts, 10)
    rest = once - 2 * 2.2 - 0.379 * ts / 1000.0
    assert 3 * ns <= 10_000                                       # the structure's own path is known: direct
    assert out["time_s"] == tenths(2 * 2.2 + 6 * rest + kept(ts, ns, 60)), out


def test_on_two_meshes_a_structure_mesh_above_10_000_free_unknowns_keeps_version_14s_rule(native):
    """v15 section 8: the path is judged on the structure's own mesh; the heat mesh is the coarser one here."""
    heat = dict(te.HEAT, time=dict(end_s=10.0, steps=10, save_every=1), mesh=dict(h_mm=2.0))
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=dict(thermoelastic=True),
                 mesh=dict(h_mm=1.0))
    doc = dict(te.v14([te.symmetry(81, te.LEFT, te.BOTTOM, te.START)], study, te.SYNTHETIC, source=3.8e6,
                      also=[heat]), version=15)
    out = cad_study.estimate(doc, "study99", 2.0)
    from simcase.studio import cad_mesh
    sizes = {}
    for part, h in (("heat", 2.0), ("structure", 1.0)):
        prepared, refusal = cad_mesh.prepare(doc, h, None)
        assert refusal is None, refusal
        estimate, refusal = cad_mesh.limits_before_meshing(dict(prepared, doc=doc))
        sizes[part] = cad_limits.before_meshing(estimate)
    (th, nh), (ts, ns) = sizes["heat"], sizes["structure"]
    assert 3 * nh <= 10_000 < 3 * ns
    once = cad_limits.time_s(["transient_heat"], th, 10) + cad_limits.time_s(["structural"], ts, 10)
    assert out["time_s"] == tenths(2 * 2.2 + 6 * (once - 2 * 2.2)), out
    assert out["coupling"]["time_worst_s"] == tenths(2 * 2.2 + 50 * (once - 2 * 2.2)), out


@pytest.mark.parametrize("h", [2.0, 1.0])
def test_a_study_that_iterates_less_than_the_typical_count_is_typically_its_worst(native, h):
    """v14 section 9: the typical count is capped at the study's iterations, here 3 below the thermo-elastic 6."""
    doc = plate(iterations=3)
    out = cad_study.estimate(doc, "study99", h)
    t = 1.2 * expected_of(doc, "study99", h)[0]
    assert (out["coupling"]["iterations"], out["coupling"]["iterations_worst"]) == (3, 3), out
    assert out["time_s"] == out["coupling"]["time_worst_s"] == tenths(loop(t, 10, 3)), out
