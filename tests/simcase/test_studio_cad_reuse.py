# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Partial recompute (cad_stage7d2.md): a run takes the kept results of the units that feed another one way and
gives the record of a full recompute, byte for byte apart from ``run`` and ``measured`` (section 4).

Each case runs a document, edits it, runs the edited document (reusing what the edit left valid), then runs it
again asking for a full recompute (``reuse`` False, section 6), and compares the two records; it also checks
``measured.reuse`` (section 5): the stages reused and recomputed and why. The model is the stage 6a plate of
test_studio_cad_study. The tests need OPENPHYSICS_CAD_WORKER and the compiled mesher; without them they are
skipped, not passed.
"""
import copy
import json

import pytest

from simcase.studio import cad_mesh, cad_reuse, cad_study
from test_studio_cad_study import LEFT, RIGHT, POTENTIALS, Jobs, document, material, native  # noqa: F401
import test_studio_cad_thermoelastic as te

HEAT = dict(te.HEAT, time=dict(end_s=10.0, steps=10, save_every=5))
ENDS = [dict(id="bc94", kind="fixed_temperature", kelvin=300.0, faces=[LEFT, RIGHT])]


@pytest.fixture(autouse=True)
def nothing_kept():
    """Each case starts with no kept mesh or result."""
    cad_reuse.STORE.clear()
    cad_mesh._cache.clear()
    yield
    cad_reuse.STORE.clear()
    cad_reuse.STORE.budget = cad_reuse.BUDGET_BYTES


def run(doc, h=2.0, reuse=True):
    reply = cad_study.run(doc, "study99", h, None, jobs=Jobs(), reuse=reuse)
    assert reply["ok"], reply
    return reply["record"]


def meaning(record):
    """The record apart from ``run`` and ``measured`` (version 12 section 10's reproduction rule)."""
    return json.dumps({k: v for k, v in record.items() if k not in ("run", "measured")})


def stages(record):
    """``(reused, recomputed)`` of ``measured.reuse`` apart from factorizations: ``[(stage, of)]`` and
    ``[(stage, of, reason)]``."""
    r = record["measured"]["reuse"]
    return [(e["stage"], e["of"]) for e in r["reused"]], \
        [(e["stage"], e["of"], e["reason"]) for e in r["recomputed"] if e["stage"] != "factorization"]


def factorizations(record):
    """``[(of, reason)]`` of the factorization stages (never kept across runs, Q3)."""
    return [(e["of"], e["reason"]) for e in record["measured"]["reuse"]["recomputed"] if e["stage"] == "factorization"]


def edited_against_full(doc, edit, h=2.0):
    """Run ``doc``, apply ``edit``, run again; then the full recompute of the edited document: both records,
    whose meaning must be equal."""
    run(doc, h)
    changed = copy.deepcopy(doc)
    edit(changed)
    reused = run(changed, h)
    full = run(changed, h, reuse=False)
    assert meaning(reused) == meaning(full)
    return reused, full


def study(doc, sid="study99"):
    return next(s for s in doc["studies"] if s["id"] == sid)


def thermo_structural(**study_fields):
    return te.v14([te.symmetry(81, te.LEFT, te.BOTTOM, te.START)],
                  dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", **study_fields),
                  te.SYNTHETIC, source=3.8e6, also=[HEAT])


def test_a_structural_edit_reuses_the_mesh_and_the_heat(native):
    """PR2: a thermo_structural study over a transient heat study; the reference temperature changed (a
    structure input): the mesh and the heat are reused, the structure (the run's last unit) is solved."""
    def edit(doc):
        study(doc)["reference_kelvin"] = 310.0
    reused, full = edited_against_full(thermo_structural(), edit)
    assert stages(reused) == ([("mesh", "0"), ("solve", "heat")], [("solve", "structure", "not_kept")])
    assert stages(full) == ([], [("mesh", "0", "disabled"), ("solve", "heat", "disabled"),
                                 ("solve", "structure", "disabled")])
    r = reused["measured"]["reuse"]
    assert list(r) == ["keys", "reused", "recomputed"]
    assert r["keys"]["meshes"] == [reused["mesh_key"]] and list(r["keys"]["units"]) == ["heat", "structure"]
    assert r["keys"]["transfers"] == [] and all(e["saved_s"] >= 0 for e in r["reused"])
    assert r["keys"] == full["measured"]["reuse"]["keys"]
    # the structure factored its system in this run: a factorization is not kept across runs (Q3)
    assert ("structure", "not_kept") in factorizations(reused) and ("heat", "not_kept") not in factorizations(reused)
    assert ("structure", "disabled") in factorizations(full) and ("heat", "disabled") in factorizations(full)


def test_young_s_modulus_is_not_a_heat_input(native):
    """Section 2: E or nu changed keep the heat of a one-way study."""
    def edit(doc):
        doc["materials"][0]["young_modulus"] = 2e9
    reused, _ = edited_against_full(thermo_structural(), edit)
    assert stages(reused) == ([("mesh", "0"), ("solve", "heat")], [("solve", "structure", "not_kept")])


def test_a_heat_edit_recomputes_the_heat(native):
    """PR4: the heat source density changed: the mesh is reused, the heat has no entry of its new key."""
    def edit(doc):
        doc["bodies"][0]["heat_source_density"] = 2.0e6
    reused, _ = edited_against_full(thermo_structural(), edit)
    assert stages(reused) == ([("mesh", "0")], [("solve", "heat", "no_entry"), ("solve", "structure", "not_kept")])


def test_on_its_own_mesh_the_structure_reuses_both_meshes_the_heat_and_the_transfer(native):
    """PR3: the structure on its own mesh (cad_document_v15.md section 5); a structure input changed: both
    meshes, the heat and the transfer of temperature are reused."""
    doc = dict(thermo_structural(mesh=dict(h_mm=2.0)), version=15)
    study(doc, "study98")["mesh"] = dict(h_mm=1.0)

    def edit(d):
        study(d)["reference_kelvin"] = 310.0
    reused, _ = edited_against_full(doc, edit, h=1.0)
    assert stages(reused) == ([("mesh", "0"), ("mesh", "1"), ("solve", "heat"), ("transfer", "0")],
                              [("solve", "structure", "not_kept")])
    keys = reused["measured"]["reuse"]["keys"]
    assert len(keys["meshes"]) == 2 and len(keys["transfers"]) == 1 == len(reused["transfers"])


def joule(**study_fields):
    return dict(document("plate", copy.deepcopy(POTENTIALS) + copy.deepcopy(ENDS), dict(kind="joule", **study_fields)),
                version=14)


def test_a_one_way_joule_study_reuses_its_electric_part(native):
    """PR7: a joule study without a table of sigma; a heat condition changed: the electric part is reused."""
    def edit(doc):
        next(c for c in doc["conditions"] if c["id"] == "bc94")["kelvin"] = 310.0
    reused, _ = edited_against_full(joule(), edit)
    assert stages(reused) == ([("mesh", "0"), ("solve", "electric")], [("solve", "heat", "not_kept")])


def test_an_electric_part_on_its_own_mesh_is_reused_with_its_projection(native):
    """PR7 on two meshes: the electric part on its own mesh; its projection onto the heat mesh is reused."""
    doc = dict(joule(electric_mesh=dict(h_mm=1.0)), version=15)

    def edit(d):
        next(c for c in d["conditions"] if c["id"] == "bc94")["kelvin"] = 310.0
    reused, _ = edited_against_full(doc, edit)
    assert stages(reused) == ([("mesh", "0"), ("mesh", "1"), ("solve", "electric"), ("transfer", "0")],
                              [("solve", "heat", "not_kept")])


def test_an_electric_edit_recomputes_what_it_feeds(native):
    """A thermo_structural study over a one-way joule study: an electrode's potential changed: the electric
    part has no entry of its new key and the heat, fed by it, is recomputed as ``upstream``."""
    doc = dict(document("plate", copy.deepcopy(POTENTIALS) + copy.deepcopy(ENDS) +
                        [te.symmetry(81, te.LEFT, te.BOTTOM, te.START)],
                        dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98"),
                        materials=[material(young_modulus=1e9, poisson_ratio=0.25, thermal_expansion=1e-5)]),
               version=14)
    doc["studies"].append(dict(id="study98", name="Joule", kind="joule"))

    def edit(d):
        next(c for c in d["conditions"] if c["kind"] == "potential" and c["volts"])["volts"] *= 2
    reused, _ = edited_against_full(doc, edit)
    assert stages(reused) == ([("mesh", "0")], [("solve", "electric", "no_entry"), ("solve", "heat", "upstream"),
                                                ("solve", "structure", "not_kept")])

    def nothing(d):
        study(d)["reference_kelvin"] = 290.0
    again, _ = edited_against_full(doc, nothing)
    assert stages(again)[0] == [("mesh", "0"), ("solve", "electric"), ("solve", "heat")]


def test_a_kept_entry_that_fails_its_check_is_recomputed(native):
    """PR10: the kept heat entry altered (its stored key changed) before the second run: recomputed as
    ``check_failed``, the record equal to the full one."""
    doc = thermo_structural()
    run(doc)
    for entry in cad_reuse.STORE.entries.values():
        entry["key"] = "0" * 64
    again = run(doc)
    assert stages(again) == ([("mesh", "0")], [("solve", "heat", "check_failed"), ("solve", "structure", "not_kept")])
    assert meaning(again) == meaning(run(doc, reuse=False))


def test_beyond_the_budget_nothing_is_kept(native):
    """PR11: a budget below the heat entry's arrays: nothing is kept, the heat has no entry."""
    cad_reuse.STORE.budget = 100
    doc = thermo_structural()
    run(doc)
    again = run(doc)
    assert stages(again) == ([("mesh", "0")], [("solve", "heat", "no_entry"), ("solve", "structure", "not_kept")])
    assert cad_reuse.STORE.size == 0


def test_a_full_recompute_keeps_what_it_computes(native):
    """Section 6: a run asked to reuse nothing records every stage ``disabled`` and keeps its results."""
    doc = thermo_structural()
    first = run(doc, reuse=False)
    assert {e["reason"] for e in first["measured"]["reuse"]["recomputed"]} == {"disabled"}
    assert first["measured"]["reuse"]["reused"] == []
    again = run(doc)
    assert stages(again)[0] == [("mesh", "0"), ("solve", "heat")]


def test_a_coupled_loop_is_not_kept(native):
    """Section 2, in this stage: a coupled thermo-elastic loop is one unit and is not kept."""
    doc = te.v14([te.symmetry(81, te.LEFT, te.BOTTOM, te.START)],
                 dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98",
                      coupling=dict(thermoelastic=True, tolerance_k=1e-9, relaxation=0.5)), te.SYNTHETIC,
                 source=3.8e6, also=[HEAT])
    run(doc)
    again = run(doc)
    assert stages(again) == ([("mesh", "0")], [("solve", "coupled", "not_kept")])
    assert list(again["measured"]["reuse"]["keys"]["units"]) == ["coupled"]
    assert meaning(again) == meaning(run(doc, reuse=False))


def test_store_drops_the_least_recently_used_beyond_its_budget():
    store = cad_reuse.Store(budget=300)
    entry = lambda n: dict(arrays=dict(v=cad_reuse.pack([0.0] * n)), data={})
    store.put("a", entry(16))                             # 128 bytes
    store.put("b", entry(16))
    store.get("a")
    store.put("c", entry(16))
    assert list(store.entries) == ["a", "c"] and store.size == 256
    store.put("d", entry(64))                             # 512 bytes: above the budget, not kept
    assert list(store.entries) == ["a", "c"]


class SweepJobs(Jobs):
    def child_running(self):
        return False


def sweep(runs, doc, reuse=True):
    import time
    from simcase.studio import cad_runs  # noqa: F401
    doc = copy.deepcopy(doc)
    doc["studies"].append(dict(id="study97", name="E", kind="sweep", study="study99",
                               parameter=dict(kind="material", material="mat90", key="young_modulus"),
                               values=[1e9, 2e9, 4e9]))
    started = runs.start(doc, "study97", 2.0, reuse=reuse)
    assert started["ok"], started
    end = time.monotonic() + 600
    while (view := runs.status(started["run"]))["status"] == "running":
        assert time.monotonic() < end
        time.sleep(0.05)
    assert view["status"] == "done", view
    return view["record"]


def test_a_sweep_over_a_structure_input_reuses_the_heat_from_its_second_point(native):
    """PR9: a sweep of E over a thermo_structural study: the first point solves the heat, the later ones reuse
    it and the mesh; each point's measured carries its reuse. A sweep asked to reuse nothing reuses nothing
    and gives the same points."""
    from simcase.studio import cad_runs
    runs = cad_runs.CadRuns(SweepJobs())
    record = sweep(runs, thermo_structural())
    points = record["measured"]["points"]
    assert [[(e["stage"], e["of"]) for e in p["reuse"]["reused"]] for p in points] == \
        [[], [("mesh", "0"), ("solve", "heat")], [("mesh", "0"), ("solve", "heat")]]
    full = sweep(runs, thermo_structural(), reuse=False)
    assert {e["reason"] for p in full["measured"]["points"] for e in p["reuse"]["recomputed"]} == {"disabled"}
    assert [p for p in full["values"]["points"]] == [p for p in record["values"]["points"]]


def test_reuse_is_true_or_false():
    from simcase.studio import cad_runs
    refused = cad_runs.CadRuns(SweepJobs()).start(thermo_structural(), "study99", 2.0, reuse="no")
    assert refused["code"] == "CAD_SCHEMA" and refused["ok"] is False


def test_on_a_new_mesh_the_units_it_feeds_are_upstream(native):
    """Section 5's order: on a first run the mesh has no entry, and the heat, on it, is recomputed as
    ``upstream`` (PR5's every upstream unit)."""
    first = run(thermo_structural())
    assert stages(first) == ([], [("mesh", "0", "no_entry"), ("solve", "heat", "upstream"),
                                  ("solve", "structure", "not_kept")])


def test_the_steady_heat_route_records_its_mesh_and_heat(native):
    """The version 6 steady heat route (a document without studies): the mesh, and the heat, its last unit,
    not kept."""
    from simcase.studio import cad_heat
    ends = [dict(id="bc90", kind="fixed_temperature", kelvin=400.0, faces=[LEFT]),
            dict(id="bc91", kind="fixed_temperature", kelvin=300.0, faces=[RIGHT])]
    doc = dict(document("plate", ends, dict(kind="steady_heat")), studies=[])

    def steady(reuse=True):
        reply = cad_heat.run(doc, 2.0, jobs=Jobs(), reuse=reuse)
        assert reply["ok"], reply
        return reply["record"]
    steady()
    again, full = steady(), steady(reuse=False)
    assert stages(again) == ([("mesh", "0")], [("solve", "heat", "not_kept")])
    assert stages(full) == ([], [("mesh", "0", "disabled"), ("solve", "heat", "disabled")])
    assert meaning(again) == meaning(full)
    assert list(again["measured"]["reuse"]["keys"]["units"]) == ["heat"]


SIGMA_TABLE = {"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]}


def over_a_coupled_joule(**joule_fields):
    """A thermo_structural study over a steady joule study whose sigma is a table: a coupled loop that feeds
    the structure one way."""
    pots = [dict(c, volts=0.02 if c["volts"] else 0.0) for c in copy.deepcopy(POTENTIALS)]
    doc = dict(document("plate", pots + copy.deepcopy(ENDS) + [te.symmetry(81, te.LEFT, te.BOTTOM, te.START)],
                        dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98"),
                        materials=[material(electrical_conductivity=SIGMA_TABLE, young_modulus=1e9,
                                            poisson_ratio=0.25, thermal_expansion=1e-5)]),
               version=14)
    doc["studies"].append(dict(id="study98", name="Joule", kind="joule", coupling=dict(tolerance_k=1e-9),
                               **joule_fields))
    return doc


def test_a_coupled_joule_loop_feeding_the_structure_is_kept_as_one_unit(native):
    """The coordinator's scope of 2026-12-17: the loop (electric and heat together) feeds the structure one
    way and is kept whole; a structure edit reuses it, and the record equals the full recompute."""
    def edit(d):
        study(d)["reference_kelvin"] = 310.0
    reused, full = edited_against_full(over_a_coupled_joule(), edit)
    assert stages(reused) == ([("mesh", "0"), ("solve", "coupled")], [("solve", "structure", "not_kept")])
    assert list(reused["measured"]["reuse"]["keys"]["units"]) == ["coupled", "structure"]
    assert reused["values"]["coupling"]["iterations"] == full["values"]["coupling"]["iterations"]
    assert factorizations(reused) == [("structure", "not_kept")]

    def heat(d):
        next(c for c in d["conditions"] if c["id"] == "bc94")["kelvin"] = 305.0
    changed, _ = edited_against_full(over_a_coupled_joule(), heat)
    assert stages(changed) == ([("mesh", "0")], [("solve", "coupled", "no_entry"), ("solve", "structure", "not_kept")])


def test_a_kept_loop_on_three_meshes_puts_back_its_transfers(native):
    """The loop's electric part, its heat and the structure each on its own mesh: the kept loop gives back the
    Joule heat projected onto the heat mesh and its transfers' notes (made, largest); the temperature's
    transfer onto the structure is kept apart."""
    doc = dict(over_a_coupled_joule(electric_mesh=dict(h_mm=1.0), mesh=dict(h_mm=2.0)), version=15)
    study(doc)["mesh"] = dict(h_mm=1.5)

    def edit(d):
        study(d)["reference_kelvin"] = 310.0
    reused, _ = edited_against_full(doc, edit)
    assert stages(reused) == ([("mesh", "0"), ("mesh", "1"), ("mesh", "2"), ("solve", "coupled"), ("transfer", "0")],
                              [("solve", "structure", "not_kept")])
    assert len(reused["transfers"]) == 3 and all(t["transfers_made"] >= 1 for t in reused["transfers"])


def test_a_kept_loop_that_fails_its_check_is_solved_again(native):
    doc = over_a_coupled_joule()
    run(doc)
    for entry in cad_reuse.STORE.entries.values():
        if entry["of"] == "coupled":
            entry["key"] = "0" * 64
    again = run(doc)
    assert stages(again) == ([("mesh", "0")], [("solve", "coupled", "check_failed"), ("solve", "structure", "not_kept")])
    assert meaning(again) == meaning(run(doc, reuse=False))


def test_a_transient_coupled_joule_loop_is_kept_too(native):
    """The loop per interval of a transient joule study: the structure reads its last temperature; the record
    of the reusing run equals the full recompute's."""
    doc = over_a_coupled_joule(initial_kelvin=300.0, time=dict(end_s=100.0, steps=4, save_every=2))

    def edit(d):
        study(d)["reference_kelvin"] = 310.0
    reused, _ = edited_against_full(doc, edit)
    assert stages(reused) == ([("mesh", "0"), ("solve", "coupled")], [("solve", "structure", "not_kept")])
