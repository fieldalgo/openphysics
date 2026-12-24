# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The structure's time when its factorization is kept (cad_document_v14.md section 9; v15 section 8): a coupled
thermo-elastic run whose E has no table times its structure as assembly once, one factorization and one
back-substitution per structure solve, ``13e-6 T + 9.9e-12 F^1.56 + I (1.5e-9 F + 0.6e-6 T)`` s, with I every
structure solve of the run (the iterations per interval times the intervals) and F the structural fill at 3N.
The model holds only where the path is known to be direct before meshing, 3N <= 10 000 on the structure's mesh;
where it is not known, and with a table on E, the structure part keeps version 14's rule (version 12's
structural term times the iteration count per interval). The heat part and the base are unchanged. The
estimate route's runs need the pinned CAD worker and the compiled mesher."""
import pytest

from simcase.studio import cad_limits, cad_study

from test_studio_cad_estimate import expected_of, native  # noqa: F401
import test_studio_cad_thermoelastic as te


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


def test_where_the_path_is_known_to_be_direct_the_kept_model_lowers_the_time(native):
    """h 2 (3N 1 981): the typical time counts 6 iterations in each of 10 intervals, 60 structure solves, and
    the worst 50 per interval, 500; version 14's rule gives 10.7 and 72.9 s."""
    doc = plate()
    out = cad_study.estimate(doc, "study99", 2.0)
    t, n, once = _sizes(doc, 2.0)
    assert 3 * n <= 10_000
    rest = once - 2.2 - 0.379 * t / 1000.0
    assert out["time_s"] == tenths(2.2 + 6 * rest + kept(t, n, 60)) == 6.6, out
    assert out["coupling"]["time_worst_s"] == tenths(2.2 + 50 * rest + kept(t, n, 500)) == 38.1, out
    assert (tenths(2.2 + 6 * (once - 2.2)), tenths(2.2 + 50 * (once - 2.2))) == (10.7, 72.9)


@pytest.mark.parametrize("h, typical", [(1.0, 56.0), (0.5, 375.3), (0.325, 1288.8), (0.25, 2760.9)])
def test_where_the_path_is_not_known_the_time_is_version_14s(native, h, typical):
    doc = plate()
    out = cad_study.estimate(doc, "study99", h)
    t, n, once = _sizes(doc, h)
    assert 3 * n > 10_000
    assert out["time_s"] == tenths(2.2 + 6 * (once - 2.2)) == typical, out
    assert out["coupling"]["time_worst_s"] == tenths(2.2 + 50 * (once - 2.2)), out


def test_many_intervals_on_a_direct_path_can_exceed_version_14(native):
    """h 1.3 (3N 6 162) with 400 heat steps: 2 400 typical and 20 000 worst structure solves, whose
    back-substitutions add up past version 12's structural term times the count per interval."""
    doc = plate(steps=400)
    out = cad_study.estimate(doc, "study99", 1.3)
    t, n, once = _sizes(doc, 1.3)
    assert 3 * n <= 10_000
    rest = once - 2.2 - 0.379 * t / 1000.0
    assert out["time_s"] == tenths(2.2 + 6 * rest + kept(t, n, 2400)) == 50.2, out
    assert out["coupling"]["time_worst_s"] == tenths(2.2 + 50 * rest + kept(t, n, 20_000)) == 400.1, out
    assert (tenths(2.2 + 6 * (once - 2.2)), tenths(2.2 + 50 * (once - 2.2))) == (42.4, 336.5)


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
    """v14 section 9: the typical count is capped at the study's iterations, here 3 below the thermo-elastic
    6, on the direct path (h 2, kept model) and where the path is not known (h 1, version 14's rule)."""
    doc = plate(iterations=3)
    out = cad_study.estimate(doc, "study99", h)
    t, n, once = _sizes(doc, h)
    assert (out["coupling"]["iterations"], out["coupling"]["iterations_worst"]) == (3, 3), out
    if 3 * n <= 10_000:
        expected = 2.2 + 3 * (once - 2.2 - 0.379 * t / 1000.0) + kept(t, n, 30)
    else:
        expected = 2.2 + 3 * (once - 2.2)
    assert out["time_s"] == out["coupling"]["time_worst_s"] == tenths(expected), out
