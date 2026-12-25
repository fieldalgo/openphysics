# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Thermo-structural runs of a version 14 CAD document with temperature tables and coupled thermo-elasticity
(cad_document_v14.md sections 4, 9, 10 and 11) through cad_study.run.

The model is the stage 6a plate (20 x 10 x 5 mm, one body) of test_studio_cad_study. Closed forms:
- a free plate held only by symmetry planes at a uniform temperature T strains by the integral of alpha from
  T_ref to T in every direction, without stress;
- held axially with nu = 0, it carries sigma_xx = -E(T) times that integral;
- under coupled thermo-elasticity, insulated and with a uniform source q, a free body heats at q / (rho c)
  (the thermoelastic heat -3 T0 alpha beta dtheta/dt cancels the change of capacity) and a body held in
  every direction at q / (rho c - 3 T0 alpha beta), with its stress -beta theta in every direction.
The synthetic material (E 1 GPa, nu 0.25, alpha 1e-3, rho c 3.8e6) makes the coupling strong: beta 2e6 Pa/K,
3 T0 alpha beta 1.8e6, rho c_eps 2e6.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""
import copy
import math

import pytest

from simcase.studio import cad_mesh, cad_sweep

from test_studio_cad_study import LEFT, RIGHT, START, document, material, native, run  # noqa: F401

BOTTOM, TOP = "body3/extrude2/sketch1/side/bottom", "body3/extrude2/sketch1/side/top"
END = "body3/extrude2/sketch1/end"
ALPHA = {"kelvin": [250.0, 350.0, 500.0], "values": [1e-05, 1.4e-05, 1.6e-05]}
STRAIN_400 = 0.0013666666666666666                    # the integral of ALPHA from 300 to 400 K
SYNTHETIC = dict(thermal_conductivity=10.0, density=1900.0, specific_heat=2000.0, young_modulus=1e9,
                 poisson_ratio=0.25, thermal_expansion=1e-3)
ALL = [START, END, BOTTOM, RIGHT, TOP, LEFT]


def v14(conditions, study, mat, source=None, also=()):
    bodies = [dict(body="body3", material="mat90", **({"heat_source_density": source} if source else {}))]
    doc = document("plate", conditions, study, materials=[material(**mat)], bodies=bodies)
    doc["studies"] += [dict(s) for s in also]
    return dict(doc, version=14)


def symmetry(i, *faces):
    return dict(id=f"bc{i}", kind="symmetry", faces=list(faces))


HEAT = dict(id="study98", name="Heat", kind="transient_heat", initial_kelvin=300.0,
            time=dict(end_s=10.0, steps=10, save_every=1))


def test_a_free_plate_strains_by_the_integral_of_its_alpha_table(native):
    """CT1: uniform 400 K, free: the thermal strain is the table's integral, the plate grows by it from its
    symmetry planes and carries no stress."""
    conditions = [dict(id="bc80", kind="fixed_temperature", kelvin=400.0, faces=[LEFT]), symmetry(81, LEFT, BOTTOM, START)]
    reply = run(v14(conditions, dict(kind="thermo_structural", reference_kelvin=300.0),
                    dict(electrical_conductivity=1e5, young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=ALPHA)))
    assert reply["ok"], reply
    record = reply["record"]
    v = record["values"]
    assert record["result"] == "cad-structural-v3" and list(v) == ["heat", "structure"]
    s = v["structure"]
    assert s["thermal_strain_min"] == pytest.approx(STRAIN_400, rel=1e-9)
    assert s["thermal_strain_max"] == pytest.approx(STRAIN_400, rel=1e-9)
    corner = math.sqrt(20.0 ** 2 + 10.0 ** 2 + 5.0 ** 2)
    assert s["bodies"]["body3"]["max_displacement_mm"] == pytest.approx(STRAIN_400 * corner, rel=1e-9)
    assert s["bodies"]["body3"]["max_von_mises_pa"] <= 0.2733333333333333
    summary = dict(cad_sweep.record_summary(record))
    assert summary["thermal_strain_max"] == pytest.approx(STRAIN_400, rel=1e-9) and "coupling/iterations" not in summary


def test_a_clamped_plate_with_e_and_alpha_tables(native):
    """CT2: held axially, nu = 0: sigma_xx = -E(400 K) times the integral, -2.46e8 Pa, and the reactions
    +-12300 N."""
    conditions = [dict(id="bc80", kind="fixed_temperature", kelvin=400.0, faces=[LEFT]),
                  symmetry(81, LEFT), symmetry(82, RIGHT), symmetry(83, BOTTOM, START)]
    mat = dict(electrical_conductivity=1e5, poisson_ratio=0.0, thermal_expansion=ALPHA,
               young_modulus={"kelvin": [250.0, 500.0], "values": [2.1e11, 1.6e11]})
    reply = run(v14(conditions, dict(kind="thermo_structural", reference_kelvin=300.0), mat))
    assert reply["ok"], reply
    s = reply["record"]["values"]["structure"]
    body = s["bodies"]["body3"]
    assert body["min_principal_pa"] == pytest.approx(-2.46e8, abs=0.246)
    assert body["max_von_mises_pa"] == pytest.approx(2.46e8, rel=1e-9)
    assert s["reactions_n"]["bc81"] == pytest.approx([12300.0, 0.0, 0.0], abs=1.23e-5)
    assert s["reactions_n"]["bc82"] == pytest.approx([-12300.0, 0.0, 0.0], abs=1.23e-5)


def test_a_free_body_with_coupled_thermoelasticity_heats_as_uncoupled(native):
    """CE7: q t / (rho c), the thermoelastic heat -1.8 W in every interval, the stored heat 20 J, and the
    structure at every saved time (relaxation 0.5 against the free body's factor -0.9; the loop stops at
    tolerance_k 1e-9, as the case sets it, so that the heat of the kept strain is within 1e-9)."""
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98",
                 coupling=dict(thermoelastic=True, tolerance_k=1e-9, relaxation=0.5))
    conditions = [symmetry(81, LEFT, BOTTOM, START)]
    reply = run(v14(conditions, study, SYNTHETIC, source=3.8e6, also=[HEAT]))
    assert reply["ok"], reply
    record = reply["record"]
    v = record["values"]
    assert record["result"] == "cad-structural-v3" and list(v) == ["heat", "coupling", "structure"]
    body = v["heat"]["bodies"]["body3"]
    assert body["maximum_k"][5] == pytest.approx(305.0, rel=1e-9) and body["minimum_k"][10] == pytest.approx(310.0, rel=1e-9)
    assert body["thermoelastic_w"] == pytest.approx([-1.8] * 10, rel=1e-9)
    assert body["stored_j"][10] - body["stored_j"][0] == pytest.approx(20.0, rel=1e-9)
    assert max(abs(b) for b in v["heat"]["balance_w"]) <= 3.8e-9
    c = v["coupling"]
    assert list(c) == ["iterations", "temperature_change_k", "displacement_change_rel"]
    assert len(c["iterations"]) == 10 and max(c["temperature_change_k"]) <= 1e-6
    s = v["structure"]
    corner = math.sqrt(20.0 ** 2 + 10.0 ** 2 + 5.0 ** 2)
    assert s["load_time_s"] == 10.0
    assert s["bodies"]["body3"]["max_displacement_mm"] == pytest.approx(0.01 * corner, rel=1e-9)
    assert s["bodies"]["body3"]["max_von_mises_pa"] <= 0.01
    field, surface = record["field"], record["surface"]
    assert list(field)[-5:] == ["temperature_k", "displacement_m", "von_mises_pa", "principal_stress_pa", "saved_s"]
    assert len(field["saved_s"]) == 11 and all(len(field[k]) == 11 for k in ("temperature_k", "displacement_m"))
    assert all(len(surface[k]) == 11 for k in ("temperature", "displacement", "von_mises", "principal_max",
                                               "principal_min"))
    # the loop without relaxation does not converge within the default 50 iterations
    unrelaxed = run(v14(conditions, dict(study, coupling=dict(thermoelastic=True)), SYNTHETIC, source=3.8e6, also=[HEAT]))
    assert unrelaxed.get("code") == "CAD_COUPLING", unrelaxed
    p = unrelaxed["params"]
    assert list(p) == ["reason", "iterations", "temperature_change_k", "displacement_change_rel", "interval"]
    assert p["iterations"] == 50 and p["interval"] == 1


def test_a_held_body_heats_with_the_capacity_at_constant_strain(native):
    """CE9: every face held: no thermoelastic heat, theta = q t / (rho c - 3 T0 alpha beta) = 1.9 t, the stored
    heat 38 J and the stress -beta theta = -3.8e7 Pa in every direction."""
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=dict(thermoelastic=True))
    reply = run(v14([dict(id="bc81", kind="fixed", faces=ALL)], study, SYNTHETIC, source=3.8e6, also=[HEAT]))
    assert reply["ok"], reply
    v = reply["record"]["values"]
    body = v["heat"]["bodies"]["body3"]
    assert body["maximum_k"][10] == pytest.approx(319.0, rel=1e-9)
    assert max(abs(w) for w in body["thermoelastic_w"]) <= 3.8e-9
    assert body["stored_j"][10] - body["stored_j"][0] == pytest.approx(38.0, rel=1e-9)
    s = v["structure"]["bodies"]["body3"]
    assert s["min_principal_pa"] == pytest.approx(-3.8e7, abs=0.038)
    assert s["max_principal_pa"] == pytest.approx(-3.8e7, abs=0.038)


def test_measured_charges_the_initial_structure_to_the_structure_phase(native):
    """cad_document_v14.md section 10, measured.factors: in a coupled thermo-elastic run the structure at the
    initial temperature, solved before the first interval, is a structure solve, not the heat phase's (the heat
    of a run without a table is factored once)."""
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=dict(thermoelastic=True))
    reply = run(v14([dict(id="bc81", kind="fixed", faces=ALL)], study, SYNTHETIC, source=3.8e6, also=[HEAT]))
    assert reply["ok"], reply
    factors = reply["record"]["measured"]["factors"]
    assert factors["heat"]["count"] == 1 and factors["structure"]["count"] >= 1, factors
    assert factors["heat"]["max_nnz"] != factors["structure"]["max_nnz"], factors     # 3 unknowns a node against 1


def test_a_coupled_run_without_a_modulus_table_factors_its_structure_once(native):
    """Without a table of E the elastic operator is the same at every temperature: the run's every structure
    solve (the initial one, every iterate of every interval) uses one simcase.LinearElastic3D, one factorization
    (the records are those of a solve per call, byte for byte: tests/simcase/test_mesh_level_elastic.py)."""
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=dict(thermoelastic=True))
    reply = run(v14([dict(id="bc81", kind="fixed", faces=ALL)], study, SYNTHETIC, source=3.8e6, also=[HEAT]))
    assert reply["ok"], reply
    factors = reply["record"]["measured"]["factors"]
    assert factors["structure"]["count"] == 1 and sum(reply["record"]["values"]["coupling"]["iterations"]) > 1


def test_thermoelastic_coupling_over_a_steady_heat_solve_is_the_uncoupled_record(native):
    """CE10: no change of strain in time, no thermoelastic heat: the version 13 record."""
    conditions = [dict(id="bc80", kind="fixed_temperature", kelvin=400.0, faces=[LEFT]), symmetry(81, LEFT, BOTTOM, START)]
    mat = dict(electrical_conductivity=1e5, young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=1.2e-5)
    plain = run(v14(conditions, dict(kind="thermo_structural", reference_kelvin=300.0), mat))
    coupled = run(v14(conditions, dict(kind="thermo_structural", reference_kelvin=300.0,
                                       coupling=dict(thermoelastic=True)), mat))
    assert plain["ok"] and coupled["ok"], (plain, coupled)
    a, b = plain["record"], coupled["record"]
    assert a["result"] == "cad-structural-v2"
    skip = {"run", "measured", "document"}
    assert {k: a[k] for k in a if k not in skip} == {k: b[k] for k in b if k not in skip}


def test_where_the_diagonal_does_not_converge_below_the_amg_threshold_one_solve_factors_once(native):
    """A nearly incompressible plate (Poisson ratio 0.499) of more than 10,000 free unknowns, whose diagonal iteration
    does not converge, below simcase.structure3d.AMG_FROM_FREE (262,116). A study that solves its structure once
    factors it once (AMG is taken from the threshold on, test_structure3d_amg_threshold); coupling over a steady heat
    solve is that study and gives its record (CE10), byte for byte; the loop over a transient heat study solves the
    structure at every iterate and keeps one factorization."""
    pytest.importorskip("pyamg")
    mat = dict(electrical_conductivity=1e5, young_modulus=2e11, poisson_ratio=0.499, thermal_expansion=1e-6)
    conditions = [dict(id="bc80", kind="fixed_temperature", kelvin=400.0, faces=[LEFT]),
                  dict(id="bc82", kind="fixed_temperature", kelvin=300.0, faces=[RIGHT]), dict(id="bc81", kind="fixed", faces=[START])]
    study = dict(kind="thermo_structural", reference_kelvin=300.0)
    plain = run(v14(conditions, study, mat), 0.6)
    coupled = run(v14(conditions, dict(study, coupling=dict(thermoelastic=True)), mat), 0.6)
    assert plain["ok"] and coupled["ok"], (plain, coupled)
    a, b = plain["record"], coupled["record"]
    assert 11_000 < 3 * a["mesh"]["nodes"] < 262_116
    skip = {"run", "measured", "document"}
    assert {k: a[k] for k in a if k not in skip} == {k: b[k] for k in b if k not in skip}
    assert a["measured"]["factors"]["structure"]["count"] == b["measured"]["factors"]["structure"]["count"] == 1
    heat = dict(HEAT, time=dict(end_s=2.0, steps=2, save_every=1))
    loop = run(v14(conditions, dict(study, heat="study98", coupling=dict(thermoelastic=True)), mat, also=[heat]), 0.6)
    assert loop["ok"], loop
    assert loop["record"]["measured"]["factors"]["structure"]["count"] == 1
    assert sum(loop["record"]["values"]["coupling"]["iterations"]) > 1


def test_electric_heat_and_structure_in_one_loop(native):
    """C3F: a held bar with sigma(T) under 0.02 V, insulated, 100 intervals to 1000 s, one loop for the three
    fields: E's values at h 2 mm (365.0790365 K, the current sigma(T) A V / L and the stress -beta theta)."""
    joule = dict(id="study97", name="Joule", kind="joule", initial_kelvin=300.0,
                 time=dict(end_s=1000.0, steps=100, save_every=100), coupling=dict(tolerance_k=1e-9))
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study97",
                 coupling=dict(thermoelastic=True, tolerance_k=1e-9))
    mat = dict(SYNTHETIC, electrical_conductivity={"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]})
    conditions = [dict(id="bc91", kind="potential", volts=0.02, faces=[LEFT]),
                  dict(id="bc92", kind="potential", volts=0.0, faces=[RIGHT]), dict(id="bc81", kind="fixed", faces=ALL)]
    reply = run(v14(conditions, study, mat, also=[joule]))
    assert reply["ok"], reply
    record = reply["record"]
    v = record["values"]
    assert record["result"] == "cad-structural-v3" and list(v) == ["electric", "heat", "coupling", "structure"]
    kelvin = 365.0790365064812
    body = v["heat"]["bodies"]["body3"]
    assert body["maximum_k"][-1] == pytest.approx(kelvin, abs=1e-6)
    assert v["electric"]["conditions"]["bc91"]["a"] == pytest.approx(8.253951825324059, rel=1e-8)
    assert max(abs(w) for w in body["thermoelastic_w"]) <= 2e-10
    assert body["joule_w"][-1] == v["electric"]["bodies"]["body3"]["joule_w"]
    c = v["coupling"]
    assert list(c) == ["iterations", "temperature_change_k", "displacement_change_rel", "conductivity_change_rel"]
    assert max(c["temperature_change_k"]) <= 1e-9 and max(c["conductivity_change_rel"]) <= 1e-8
    s = v["structure"]["bodies"]["body3"]
    assert s["min_principal_pa"] == pytest.approx(-130158073.0129624, abs=130.1580730129624)
    # measured.phases charges each solve inside the loop to its own phase (cad_measured)
    phases = record["measured"]["phases"]
    assert set(phases) == {"mesh", "electric", "heat", "structure"}, phases
    assert phases["electric"] > 0 and phases["structure"] > 0


def test_the_structural_refusals_of_tables_and_coupling(native, monkeypatch):
    """CR2, CR3, CR5 (before meshing) and CR4 (during the loop), the structural halves."""
    real_mesh = cad_mesh.mesh
    monkeypatch.setattr(cad_mesh, "mesh", lambda *a, **k: pytest.fail("meshed before the refusal"))
    # CR2: reference_kelvin outside the alpha table
    conditions = [dict(id="bc80", kind="fixed_temperature", kelvin=400.0, faces=[LEFT]), symmetry(81, LEFT, BOTTOM, START)]
    mat = dict(electrical_conductivity=1e5, young_modulus=2e11, poisson_ratio=0.3, thermal_expansion=ALPHA)
    reply = run(v14(conditions, dict(kind="thermo_structural", reference_kelvin=240.0), mat))
    assert reply.get("code") == "CAD_MATERIAL_RANGE", reply
    assert reply["params"] == dict(reason="range", material="mat90", property="thermal_expansion", body="body3",
                                   kelvin=240.0, range=[250.0, 500.0])
    # CR3: a young_modulus table in a structural study
    mat = dict(electrical_conductivity=1e5, poisson_ratio=0.3, thermal_expansion=1.2e-5,
               young_modulus={"kelvin": [250.0, 500.0], "values": [2.1e11, 1.6e11]})
    conditions = [symmetry(81, START), dict(id="bc82", kind="force", fx=1e4, fy=0.0, fz=0.0, faces=[RIGHT])]
    reply = run(v14(conditions, dict(kind="structural"), mat))
    assert reply.get("code") == "CAD_MATERIAL_RANGE", reply
    assert reply["params"] == dict(reason="no_temperature", material="mat90", property="young_modulus", study="study99")
    # CR5: rho c - 3 T0 alpha beta = 1.5e6 - 1.8e6
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=dict(thermoelastic=True))
    reply = run(v14([dict(id="bc81", kind="fixed", faces=ALL)], study, dict(SYNTHETIC, density=750.0),
                    source=3.8e6, also=[HEAT]))
    assert reply.get("code") == "CAD_MATERIAL_PROPERTY", reply
    p = reply["params"]
    assert {k: p[k] for k in ("reason", "body", "material", "property")} == dict(
        reason="capacity", body="body3", material="mat90", property="specific_heat")
    assert p["capacity_j_m3_k"] == pytest.approx(-3e5, abs=1e-6) and "kelvin" not in p
    # CR4: one iteration per interval cannot converge
    monkeypatch.setattr(cad_mesh, "mesh", real_mesh)
    heat = dict(HEAT, time=dict(end_s=1.5, steps=100, save_every=100))
    conditions = [dict(id="bc80", kind="fixed_temperature", kelvin=310.0, faces=[START]),
                  symmetry(81, START), symmetry(82, LEFT), symmetry(83, RIGHT), symmetry(84, TOP), symmetry(85, BOTTOM)]
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98",
                 coupling=dict(thermoelastic=True, iterations=1))
    reply = run(v14(conditions, study, SYNTHETIC, also=[heat]), 1.0)
    assert reply.get("code") == "CAD_COUPLING" and "record" not in reply, reply
    p = reply["params"]
    assert list(p) == ["reason", "iterations", "temperature_change_k", "displacement_change_rel", "interval"]
    assert p["iterations"] == 1 and p["interval"] == 1


def test_the_estimate_of_a_thermo_structural_study(native):
    """Section 9: coupled thermo-elasticity iterates, 6 times per interval as typical (9 over a coupled joule heat
    study) and the study's cap as the worst; tables of E or alpha alone solve once and the estimate has no ``coupling``."""
    from simcase.studio import cad_study
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", coupling=dict(thermoelastic=True))
    out = cad_study.estimate(v14([symmetry(81, LEFT, BOTTOM, START)], study, SYNTHETIC, source=3.8e6, also=[HEAT]),
                             "study99", 2.0)
    assert out["coupling"]["iterations"] == 6 and out["coupling"]["iterations_worst"] == 50, out
    conditions = [dict(id="bc80", kind="fixed_temperature", kelvin=400.0, faces=[LEFT]), symmetry(81, LEFT, BOTTOM, START)]
    tables = cad_study.estimate(v14(conditions, dict(kind="thermo_structural", reference_kelvin=300.0),
                                    dict(electrical_conductivity=1e5, young_modulus=2e11, poisson_ratio=0.3,
                                         thermal_expansion=ALPHA)), "study99", 2.0)
    assert list(tables) == ["ok", "tetrahedra", "nodes", "memory_mb", "memory_advice_mb", "time_s", "counted", "margin",
                            "time_margin", "memory_margin", "limits"], tables
    joule = dict(id="study97", name="Joule", kind="joule", initial_kelvin=300.0,
                 time=dict(end_s=10.0, steps=10), coupling=dict(iterations=30))
    three = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study97",
                 coupling=dict(thermoelastic=True, iterations=40))
    mat = dict(SYNTHETIC, electrical_conductivity={"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]})
    potentials = [dict(id="bc91", kind="potential", volts=0.02, faces=[LEFT]),
                  dict(id="bc92", kind="potential", volts=0.0, faces=[RIGHT]), dict(id="bc81", kind="fixed", faces=ALL)]
    out = cad_study.estimate(v14(potentials, three, mat, also=[joule]), "study99", 2.0)
    assert (out["coupling"]["iterations"], out["coupling"]["iterations_worst"]) == (9, 40), out
    # without thermo-elasticity the loop is the heat study's transient coupled joule loop, with its settings
    over = cad_study.estimate(v14(potentials, dict(three, coupling=dict(iterations=40)), mat, also=[joule]), "study99", 2.0)
    assert (over["coupling"]["iterations"], over["coupling"]["iterations_worst"]) == (9, 30), over


def test_a_free_body_with_an_alpha_table_heats_as_uncoupled_to_first_order_in_dt(native):
    """A capacity at constant strain that changes from interval to interval (alpha a table, 0.7e-3 1/K at 300 K):
    a free body still heats at q t / (rho c) in the limit, since tr eps = 3 int alpha and the capacity's change
    cancel, but backward Euler takes beta at the iterate and the strain over the interval, so the error is first
    order in dt. The ledger accumulates stored_j with each interval's capacity (section 10), so balance_w closes."""
    alpha = {"kelvin": [250.0, 400.0], "values": [0.6e-3, 0.9e-3]}
    errors = []
    for steps in (10, 20):
        heat = dict(HEAT, time=dict(end_s=10.0, steps=steps, save_every=steps))
        study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98",
                     coupling=dict(thermoelastic=True, tolerance_k=1e-9, relaxation=0.5))
        reply = run(v14([symmetry(81, LEFT, BOTTOM, START)], study, dict(SYNTHETIC, thermal_expansion=alpha),
                        source=3.8e6, also=[heat]))
        assert reply["ok"], reply
        v = reply["record"]["values"]
        body = v["heat"]["bodies"]["body3"]
        assert body["maximum_k"][-1] - body["minimum_k"][-1] <= 1e-9          # uniform: P1 is exact in space
        assert max(abs(b) for b in v["heat"]["balance_w"]) <= 3.8e-9          # 1e-9 of the source's 3.8 W
        errors.append(body["maximum_k"][-1] - 310.0)
    assert errors[0] > errors[1] > 0 and errors[0] / errors[1] == pytest.approx(2.0, rel=0.05), errors
