# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Coupled Joule runs of a CAD document (cad_document_v14.md sections 4, 9 and 11) through cad_study.run.

The model is the stage 6a plate (20 x 10 x 5 mm) of test_studio_cad_study, made version 14. A steady joule
study whose material gives the electrical conductivity as a table of temperatures is the Picard loop of
simcase.solve_joule3d_coupled; its reference is R2, the one-dimensional boundary value problem of a bar held
at T0 at both electrodes (test_coupled3d.steady_reference). A coupled study with no table gives the version
13 record; a table in a study that solves no temperature, and a loop that does not converge, are refused.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""
import copy

import pytest

from simcase.studio import cad_mesh, cad_sweep

from test_coupled3d import steady_reference
from test_studio_cad_study import LEFT, RIGHT, POTENTIALS, document, material, native, run  # noqa: F401

TABLE = {"kelvin": [280.0, 350.0], "values": [120000.0, 50000.0]}     # sigma = 1e5 (1 - 0.01 (T - 300))
ENDS = [dict(id="bc94", kind="fixed_temperature", kelvin=300.0, faces=[LEFT, RIGHT])]
W, H = 0.01, 0.005


def coupled(study, sigma=TABLE, **extra):
    doc = document("plate", copy.deepcopy(POTENTIALS) + copy.deepcopy(ENDS), study,
                   materials=[material(electrical_conductivity=sigma, **extra)])
    return dict(doc, version=14)


def test_a_steady_bar_with_a_conductivity_table_converges_to_r2(native):
    """CJ2: the electrodes' current converges to R2's at better than first order; at each level the loop's
    last changes are within its tolerances, the power is the Joule heat and leaves through the held ends."""
    ref = steady_reference(1e5, -0.01, 10.0, 0.1)
    i_ref = ref.sol(0.0)[1] * W * H
    errors = []
    for h in (2.0, 1.0):
        reply = run(coupled(dict(kind="joule", coupling=dict(tolerance_k=1e-9))), h)
        assert reply["ok"], reply
        record = reply["record"]
        v = record["values"]
        assert record["result"] == "cad-joule-v3" and list(v) == ["electric", "heat", "coupling"]
        c = v["coupling"]
        assert len(c["temperature_change_k"]) == c["iterations"] == len(c["conductivity_change_rel"])
        assert c["temperature_change_k"][-1] <= 1e-9 and c["conductivity_change_rel"][-1] <= 1e-8
        power = v["electric"]["power_w"]
        assert sum(b["joule_w"] for b in v["electric"]["bodies"].values()) == pytest.approx(power, rel=1e-9)
        assert sum(v["heat"]["outward_w"].values()) == pytest.approx(power, rel=1e-9)
        assert abs(v["heat"]["balance_w"]) <= 1e-9 * power
        errors.append(abs(v["electric"]["conditions"]["bc91"]["a"] - i_ref))
        summary = dict(cad_sweep.record_summary(record))
        assert summary["coupling/iterations"] == c["iterations"]
        assert list(record["measured"]["phases"]) == ["mesh", "electric", "heat"]
    assert errors[1] < errors[0] and errors[0] / errors[1] >= 2 ** 1.5, errors
    assert errors[1] <= 0.007979240152154373, errors   # CJ2's bound at its finest level, h 0.5 mm


def test_coupling_without_a_table_gives_the_version_13_record(native):
    """CJ3: the coupling object of a study whose materials give no table changes nothing in the record."""
    plain = run(coupled(dict(kind="joule"), sigma=1e5))
    with_coupling = run(coupled(dict(kind="joule", coupling=dict(tolerance_k=1e-9, iterations=7)), sigma=1e5))
    assert plain["ok"] and with_coupling["ok"], (plain, with_coupling)
    a, b = plain["record"], with_coupling["record"]
    assert a["result"] == "cad-joule-v2"
    skip = {"run", "measured", "document"}
    assert {k: a[k] for k in a if k not in skip} == {k: b[k] for k in b if k not in skip}


@pytest.mark.parametrize("study, extra, prop", [
    (dict(kind="electric"), {}, "electrical_conductivity"),
])
def test_a_table_in_a_study_that_solves_no_temperature_is_refused_before_meshing(native, monkeypatch, study, extra,
                                                                                prop):
    """CR3 (the electric half): CAD_MATERIAL_RANGE ``no_temperature``, with no mesh made."""
    monkeypatch.setattr(cad_mesh, "mesh", lambda *a, **k: pytest.fail("meshed before the refusal"))
    reply = run(coupled(study, **extra))
    assert reply.get("code") == "CAD_MATERIAL_RANGE", reply
    assert reply["params"] == dict(reason="no_temperature", material="mat90", property=prop, study="study99")


def test_a_coupled_solve_that_does_not_converge_is_refused(native):
    """CR4 (the joule half): one iteration cannot meet the tolerance; CAD_COUPLING ``iterations`` gives the
    last changes, the temperature change above 1 K, and no record."""
    reply = run(coupled(dict(kind="joule", coupling=dict(iterations=1))))
    assert reply.get("code") == "CAD_COUPLING" and "record" not in reply, reply
    p = reply["params"]
    assert list(p) == ["reason", "iterations", "temperature_change_k", "conductivity_change_rel"]
    assert p["reason"] == "iterations" and p["iterations"] == 1 and p["temperature_change_k"] > 1.0


CJ1_TABLE = {"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]}   # sigma = 1e5 (1 + 0.01 (T - 300))


@pytest.mark.parametrize("steps, kelvin", [(50, 474.59727008596076), (100, 473.19990264290266)])
def test_an_insulated_bar_heats_as_the_backward_euler_recursion_r1(native, steps, kelvin):
    """CJ1: with no heat leaving, T stays uniform and P1 is exact; each interval's loop meets R1,
    theta_n = (theta_(n-1) + dt P0 / C) / (1 - gamma dt P0 / C), to 1e-6 K. The Joule heat is a list per
    interval whose last entry is the electric part's, and the ledger closes interval by interval."""
    pots = [dict(c, volts=0.02 if c["volts"] else 0.0) for c in POTENTIALS]
    doc = document("plate", pots, dict(kind="joule", initial_kelvin=300.0, time=dict(end_s=1000.0, steps=steps),
                                       coupling=dict(tolerance_k=1e-9)),
                   materials=[material(electrical_conductivity=CJ1_TABLE, density=2000.0, specific_heat=500.0)])
    reply = run(dict(doc, version=14))
    assert reply["ok"], reply
    record = reply["record"]
    v = record["values"]
    assert record["result"] == "cad-joule-v3" and list(v) == ["electric", "heat", "coupling"]
    body = v["heat"]["bodies"]["body3"]
    assert body["maximum_k"][-1] == pytest.approx(kelvin, abs=1e-6)
    assert body["minimum_k"][-1] == pytest.approx(kelvin, abs=1e-6)
    sigma = 1e5 * (1 + 0.01 * (kelvin - 300.0))
    assert v["electric"]["conditions"]["bc91"]["a"] == pytest.approx(sigma * 5e-5 * 0.02 / 0.02, rel=1e-8)
    assert list(body)[:6] == ["generated_w", "volume_mm3", "stored_j", "minimum_k", "maximum_k", "joule_w"]
    assert len(body["joule_w"]) == steps and body["joule_w"][-1] == v["electric"]["bodies"]["body3"]["joule_w"]
    assert body["generated_w"] == pytest.approx(body["joule_w"][-1], rel=1e-12)
    c = v["coupling"]
    assert len(c["iterations"]) == len(c["temperature_change_k"]) == len(c["conductivity_change_rel"]) == steps
    assert max(c["temperature_change_k"]) <= 1e-9 and max(c["conductivity_change_rel"]) <= 1e-8
    assert max(abs(b) for b in v["heat"]["balance_w"]) <= 1e-9 * max(body["joule_w"])
    assert dict(cad_sweep.record_summary(record))["coupling/iterations"] == max(c["iterations"])


def test_a_temperature_outside_the_table_is_refused(native):
    """CR2 (the joule half): the bar passes 400 K, the table's top, and is refused, not extrapolated."""
    pots = [dict(c, volts=0.02 if c["volts"] else 0.0) for c in POTENTIALS]
    table = {"kelvin": [250.0, 400.0], "values": [50000.0, 200000.0]}
    doc = document("plate", pots, dict(kind="joule", initial_kelvin=300.0, time=dict(end_s=1000.0, steps=100)),
                   materials=[material(electrical_conductivity=table)])
    reply = run(dict(doc, version=14))
    assert reply.get("code") == "CAD_MATERIAL_RANGE" and "record" not in reply, reply
    p = reply["params"]
    assert {k: p[k] for k in ("reason", "material", "property", "body", "range")} == dict(
        reason="range", material="mat90", property="electrical_conductivity", body="body3", range=[250.0, 400.0])
    assert p["kelvin"] > 400.0


def test_the_estimate_of_a_coupled_study(native):
    """Section 9: a coupled study's time_s is the time model with its solve part done 8 times (a steady joule
    study, measured) or 9 times per interval (a transient joule study, measured; 3 for other transient runs), and ``coupling`` gives the study's cap and the time at it; a study without a table
    keeps the version 13 keys; a sweep adds time_worst_s, the sum of the points' worst times."""
    from simcase.studio import cad_limits, cad_study

    def iterated(plain, n):
        return cad_limits.TIME_BASE_S + n * (plain - cad_limits.TIME_BASE_S)

    plain = cad_study.estimate(coupled(dict(kind="joule"), sigma=1e5), "study99", 2.0)
    assert list(plain) == ["ok", "tetrahedra", "nodes", "memory_mb", "memory_advice_mb", "time_s", "counted", "margin",
                           "time_margin", "limits"], plain
    steady = cad_study.estimate(coupled(dict(kind="joule", coupling=dict(iterations=20))), "study99", 2.0)
    assert list(steady) == ["ok", "tetrahedra", "nodes", "memory_mb", "memory_advice_mb", "time_s", "coupling", "counted", "margin", "limits"], steady
    assert steady["coupling"]["iterations"] == 8 and steady["coupling"]["iterations_worst"] == 20
    # cad_document_v16.md section 21.2: the study without a table solves once, its time at 1.2 times the count, not 1.86
    alone = cad_limits.time_s(["electric", "steady_heat"], plain["tetrahedra"])
    assert plain["time_s"] == pytest.approx(cad_limits.time_s(["electric", "steady_heat"], plain["tetrahedra"] * 1.2 / 1.86), abs=0.11)
    assert steady["time_s"] == pytest.approx(iterated(alone, 8), abs=0.8)
    assert steady["coupling"]["time_worst_s"] == pytest.approx(iterated(alone, 20), abs=2.0)
    assert steady["coupling"]["time_worst_s"] > steady["time_s"] > plain["time_s"]
    transient = cad_study.estimate(coupled(dict(kind="joule", initial_kelvin=300.0, time=dict(end_s=10.0, steps=10))),
                                   "study99", 2.0)
    assert transient["coupling"] == dict(iterations=9, iterations_worst=50, time_worst_s=transient["coupling"]["time_worst_s"])
    doc = coupled(dict(kind="joule"))
    doc["studies"].append({"id": "study98", "name": "S", "kind": "sweep", "study": "study99",
                           "parameter": {"kind": "material", "material": "mat90", "key": "thermal_conductivity"},
                           "values": [10.0, 20.0]})
    sweep = cad_study.estimate(doc, "study98", 2.0)
    assert list(sweep) == ["ok", "points", "time_s", "time_worst_s", "limits"], sweep
    assert sweep["time_worst_s"] == pytest.approx(sum(p["coupling"]["time_worst_s"] for p in sweep["points"]), abs=0.2)


def test_measured_factors_count_each_factorization_by_phase(native):
    """cad_document_v14.md section 10, measured.factors: a transient coupled joule run factors the electric
    system once per iterate and the heat system once for the run (one step size, reused by every iterate);
    nnz is SuperLU's own count. A sweep's measured adds its points' counts and keeps the largest."""
    from simcase.studio import cad_measured
    pots = [dict(c, volts=0.02 if c["volts"] else 0.0) for c in POTENTIALS]
    doc = document("plate", pots, dict(kind="joule", initial_kelvin=300.0, time=dict(end_s=1000.0, steps=10),
                                       coupling=dict(tolerance_k=1e-9)),
                   materials=[material(electrical_conductivity=CJ1_TABLE)])
    reply = run(dict(doc, version=14))
    assert reply["ok"], reply
    record = reply["record"]
    measured = record["measured"]
    assert list(measured) == ["elapsed_s", "phases", "max_rss_mb", "factors", "reuse"]
    factors = measured["factors"]
    assert list(factors) == ["electric", "heat"]
    assert factors["electric"]["count"] == sum(record["values"]["coupling"]["iterations"])
    assert factors["heat"]["count"] == 1 and factors["heat"]["max_nnz"] == factors["heat"]["sum_nnz"] > 0
    assert 0 < factors["electric"]["max_nnz"] <= factors["electric"]["sum_nnz"]
    combined = cad_measured.combined_factors([measured, measured, dict(elapsed_s=0.0, phases={}, max_rss_mb=None)])
    assert combined["electric"] == dict(count=2 * factors["electric"]["count"], max_nnz=factors["electric"]["max_nnz"],
                                        sum_nnz=2 * factors["electric"]["sum_nnz"])
    assert cad_measured.combined_factors([dict(elapsed_s=0.0, phases={}, max_rss_mb=None)]) is None
