# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase evidence``: what a result's types were checked against, the criteria not met, its warnings and balances.

That the checks are the documentation's is ``tools/tests/test_result_evidence_data.py``'s. Here: real runs of the types of the 3D
chain, both languages, the warnings and balances as their files have them, the types without data, and the refusals."""
from collections import Counter
import hashlib
import json
import re
import warnings

import pytest

import simcase
from simcase import cli, examples, result_evidence
from simcase.result_evidence import EvidenceError, evidence, render_text

RUNS = {"electric.steady3d": "electric_strip3d", "thermal.steady3d": "thermal_chip_stack3d", "joule.steady3d": "joule_strip3d",
        "mechanics.thermoelastic3d": "thermoelastic_bimetal3d", "mechanics.elasticity3d": "elastic_arm3d",
        "chain": "multiphysics_joule_thermoelastic_bar3d"}
SOURCE = "W-SOURCE-RESOLUTION"


def _save(document, folder):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        simcase.run(simcase.Document.from_dict(document), verbose=False).save(folder)
    return folder


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """{type: the folder of one real run}, each solved once when it is asked for."""
    made = {}

    def get(name):
        if name not in made:
            made[name] = _save(examples.document(RUNS[name]), tmp_path_factory.mktemp("run") / "result")
        return made[name]
    return get


@pytest.fixture(scope="module")
def coarse(tmp_path_factory):
    """The chain on one element along the bar with a stiff bending material: two warnings, one of them accepted."""
    document = examples.document(RUNS["chain"])
    document["mesh"]["element_size"] = "5 mm"
    next(iter(document["materials"].values()))["poisson_ratio"] = 0.49
    document["physics"]["structure"]["accept"] = {"W-P1-LOCKING": "only the current matters here"}
    return _save(document, tmp_path_factory.mktemp("coarse") / "result")


def _summary(folder):
    return json.loads((folder / "summary.json").read_text(encoding="utf-8"))


def _files(folder):
    return {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in folder.rglob("*") if p.is_file()}


@pytest.mark.parametrize("name", RUNS)
@pytest.mark.parametrize("language", ["en", "ko"])
def test_every_unmet_criterion_is_in_the_short_text(results, name, language):
    found = evidence(results(name), language=language)
    text = render_text(found)
    types = {one["type"] for one in found["physics"]}
    assert types == ({name} if name != "chain" else {"electric.steady3d", "thermal.steady3d", "mechanics.thermoelastic3d"})
    data = result_evidence._data()
    pages = {data["types"][t]["page"] for t in types} | {p for t in types for p in data["types"][t]["engine"]}
    shown = 0
    for page in pages:
        for item in data["pages"][page][language]["not_met"]:
            words = result_evidence._EMPTY.sub("", result_evidence._plain(item["text"]))
            assert (words in text) is (not page.endswith("hexahedra.md")), words     # solved on tetrahedra
            shown += words in text
    assert shown >= {"electric.steady3d": 1, "thermal.steady3d": 7, "joule.steady3d": 7, "mechanics.thermoelastic3d": 11,
                     "mechanics.elasticity3d": 4, "chain": 17}[name]


def test_the_rows_recorded_as_failed_are_shown_apart(results):
    text = render_text(evidence(results("chain")))
    assert text.count("that the page records as failed") == 2
    assert "R4 (first registration)" in text and "XS3, check (c); Gated" in text


@pytest.mark.parametrize("name", RUNS)
def test_all_the_checks_are_in_the_long_text(results, name):
    for language in ("en", "ko"):
        found = evidence(results(name), language=language)
        text = render_text(found, checks=True)
        groups = [*found["physics"], *([found["chain"]] if found["chain"] else [])]
        cells = [cell for one in groups for t in one["checks"] for row in t["rows"] for cell in row["cells"].values()]
        assert len(cells) > 20 and all(result_evidence._plain(cell) in text for cell in cells)


#: the words that stand for a number in one language only
WORDS = ("million", "an eighth", "en-node", "laminate, 2 × 1 mm", "three", "second-order", "quadratic field", "at most one")


@pytest.mark.parametrize("name", RUNS)
@pytest.mark.parametrize("checks", [False, True])
def test_both_languages_give_the_same_numbers(results, name, checks):
    texts = [render_text(evidence(results(name), language=language), checks=checks).splitlines() for language in ("en", "ko")]
    assert len(texts[0]) == len(texts[1])
    for english, korean in zip(*texts):
        numbers = [Counter(re.findall(r"\d+(?:[.,]\d+)*(?:e[-+]?\d+)?", re.sub(r"https://\S+", "", line)))
                   for line in (english, korean)]
        assert numbers[0] == numbers[1] or any(word in english for word in WORDS), (english, korean)


@pytest.mark.parametrize("name", RUNS)
def test_the_balances_are_the_saved_values(results, name):
    folder = results(name)
    summary, found = _summary(folder), evidence(folder)
    text = render_text(found)
    for one in found["physics"]:
        own = _summary(folder / one["name"]) if name == "chain" else summary
        flat = {**own, **{f"balance.{k}": v for k, v in own.get("balance", {}).items()}}
        assert one["balances"] and [b["saved"] for b in one["balances"]] == [flat.get(b["name"]) for b in one["balances"]]
        missing = [b["name"] for b in one["balances"] if b["saved"] is None]
        assert missing == (["heat_rate_imbalance", "relative_conservation_residual"] if one["name"] == "structure" and name == "chain"
                           else [])                               # the chain's structure entry solves no heat
        for b in one["balances"]:
            value = (b["saved"] or {}).get("value", (b["saved"] or {}).get("values"))
            assert f"{b['name'].removeprefix('balance.')}: {'not in this result' if value is None else json.dumps(value)}" in text
    if name == "chain":
        assert [c["conservation_residual"] for c in found["chain"]["couplings"]] == [
            c["conservation_residual"] for c in summary["couplings"].values()] == [0.0, None]
    assert "It does not say that the mesh is fine enough" in text


def test_a_loop_is_shown_with_what_its_residual_means(tmp_path):
    """The chain with a conductivity that follows the temperature: the connection's own checks and the loop's record."""
    document = examples.document(RUNS["chain"])
    document["mesh"]["element_size"] = "2.5 mm"
    (material,) = document["materials"].values()
    material["electrical_conductivity"] = {
        "model": "linear_resistivity", "reference_conductivity": "1e5 S/m", "reference_temperature": "300 K",
        "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["200 K", "600 K"]}}
    document["physics"]["dc"]["initial_temperature"] = "300 K"
    document["couplings"]["feedback"] = {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}
    document["study"]["loops"] = [{"physics": ["dc", "heat"], "method": "fixed_point", "max_iterations": 30, "relaxation": 0.5,
                                   "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-3 K"}}]
    folder = _save(document, tmp_path / "r")
    found = evidence(folder)
    assert found["chain"]["connections"] == ["electric-heat-stress", "temperature-feedback"]
    assert not found["chain"]["without_evidence"]
    (loop,) = _summary(folder)["loops"]
    for language, words in (("en", "not how far it is from the answer"), ("ko", "답까지 남은 거리가 아닙니다")):
        text = render_text(evidence(folder, language=language))
        assert words in text and json.dumps(loop["residuals"][-1]["value"]) in text and str(loop["iterations"]) in text
    assert "not how far it is" not in render_text(evidence(_save(examples.document(RUNS["chain"]), tmp_path / "one way")))


def test_nothing_is_written_solved_or_meshed(results, monkeypatch, capsys):
    folder = results("chain")
    before = _files(folder)
    document = folder / "model.json"

    def never(*_a, **_k):
        raise AssertionError("evidence solved or meshed something")
    import simcase.geometry_engine3d as engine
    import simcase.runner as runner
    for module, name in ((simcase, "run"), (runner, "run"), (engine, "build_mesh3d"), (cli, "run")):
        monkeypatch.setattr(module, name, never)
    assert cli.main(["evidence", str(folder)]) == 0 and cli.main(["evidence", str(document)]) == 0
    capsys.readouterr()
    assert cli.main(["evidence", str(folder), "--json"]) == 0
    assert json.loads(capsys.readouterr().out) == evidence(folder)
    assert _files(folder) == before


# -- the warnings ------------------------------------------------------------------------------------------------------

def _listed(found):
    return [(d["code"], d["path"], d["message"], d["acknowledged"]) for d in (
        *found["diagnostics"]["open"], *found["diagnostics"]["accepted"])]


def _saved_warnings(folder):
    return [(d["code"], d["path"], d["message"], d["acknowledged"]) for d in _summary(folder)["diagnostics"]
            if d["severity"] == "warning"]


def test_one_warning_open_and_one_accepted_in_a_chain(coarse):
    found = evidence(coarse)
    (is_open,), (accepted,) = found["diagnostics"]["open"], found["diagnostics"]["accepted"]
    assert is_open["code"] == SOURCE and accepted["code"] == "W-P1-LOCKING"
    assert sorted(_listed(found)) == sorted(_saved_warnings(coarse))
    text = render_text(found)
    assert text.count(is_open["message"]) == 1 and text.count(accepted["message"]) == 1
    assert "1 not accepted" in text and "accepted because: only the current matters here" in text
    korean = render_text(evidence(coarse, language="ko"))
    assert is_open["message"] in korean and "받아들인 까닭: only the current matters here" in korean


@pytest.mark.parametrize("accept", [False, True])
def test_a_coarse_joule_run_and_the_same_accepted(tmp_path, accept):
    document = examples.document(RUNS["joule.steady3d"])
    (entry,) = document["physics"].values()
    document["mesh"]["element_size"] = "40 mm"
    if accept:
        entry["accept"] = {SOURCE: "a first look"}
    found = evidence(_save(document, tmp_path / "r"))
    assert [d["code"] for d in found["diagnostics"]["accepted" if accept else "open"]] == [SOURCE]
    assert _listed(found) == _saved_warnings(tmp_path / "r") and not found["diagnostics"]["open" if accept else "accepted"]


def test_no_warning_is_said_and_an_engine_warning_is_shown(results, tmp_path, monkeypatch):
    assert "  0 not accepted\n  0 accepted in the document" in render_text(evidence(results("thermal.steady3d")))
    import galerkin.thermal3d as module
    solve = module.solve_steady_heat_3d

    def warns(*args, **kwargs):
        warnings.warn("the test's engine is not sure of this answer", UserWarning, stacklevel=2)
        return solve(*args, **kwargs)
    monkeypatch.setattr(module, "solve_steady_heat_3d", warns)
    found = evidence(_save(examples.document(RUNS["thermal.steady3d"]), tmp_path / "r"))
    (one,) = found["diagnostics"]["open"]
    assert one["code"] == "W-ENGINE" and "not sure of this answer" in one["message"] and one["message"] in render_text(found)


def test_every_open_warning_is_shown(results, tmp_path):
    import shutil
    folder = tmp_path / "three"
    shutil.copytree(results("joule.steady3d"), folder)
    summary = _summary(folder)
    for i in range(3):
        summary["diagnostics"].append({"code": f"W-TEST-{i}", "severity": "warning", "path": f"physics.joule.k{i}",
                                       "message": f"warning number {i}", "fix": None, "suggestions": [], "acknowledged": None})
    _put(folder / "summary.json", json.dumps(summary))
    text = render_text(evidence(folder))
    assert "3 (W-TEST-0, W-TEST-1, W-TEST-2)" in text and "  3 not accepted" in text
    assert all(f"    - W-TEST-{i} (physics.joule.k{i}): warning number {i}" in text.splitlines() for i in range(3))


def test_what_a_result_does_not_record_or_did_not_finish_is_said_first(results, tmp_path):
    import shutil

    def copied(name, source="chain"):
        shutil.copytree(results(source), tmp_path / name)
        return tmp_path / name

    def first(folder, language="en"):
        lines = render_text(evidence(folder, language=language)).splitlines()
        return lines[lines.index(result_evidence.WORDS[language]["short"]) + 1:][:6]
    bare = copied("bare", "joule.steady3d")
    summary = _summary(bare)
    del summary["diagnostics"]
    _put(bare / "summary.json", json.dumps(summary))
    text = render_text(evidence(bare))
    assert "does not record them" in first(bare)[2] and "not accepted" not in text and "적혀 있지 않습니다" in first(bare, "ko")[2]
    for place, said in (("", "half"), ("heat", "heat/")):
        half = copied("half" + place)
        (half / place / ".incomplete").write_bytes(b"")
        assert first(half)[0].startswith("  - THIS RESULT IS NOT COMPLETE") and said in first(half)[0]
        assert "완전하지 않습니다" in first(half, "ko")[0]
    lost = copied("lost")
    shutil.rmtree(lost / "heat")
    assert first(lost)[0] == "  - THIS RESULT IS NOT COMPLETE: the folder of heat or its summary is missing."
    assert "NOT COMPLETE" not in render_text(evidence(results("chain")))


BROKEN = {
    "a member is a number": lambda s: s["physics"].update(heat=5),
    "a type is an object": lambda s: s["physics"]["heat"].update(type={}),
    "diagnostics is an object": lambda s: s.update(diagnostics={"a": 1}),
    "a diagnostic is a text": lambda s: s.update(diagnostics=["W-X at y"]),
    "a diagnostic without a path": lambda s: s["diagnostics"][0].pop("path"),
    "couplings is a list": lambda s: s.update(couplings=[1]),
    "a coupling is a number": lambda s: s["couplings"].update(expansion=1),
    "residuals is a number": lambda s: s.update(loops=[{"physics": ["a"], "residuals": 5}]),
    "a loop is a number": lambda s: s.update(loops=[1]),
    "a folder outside": lambda s: s["physics"]["heat"].update(folder="../other"),
    "a folder deeper": lambda s: s["physics"]["heat"].update(folder="heat/../../other"),
    "a folder is a number": lambda s: s["physics"]["heat"].update(folder=3),
}


@pytest.mark.parametrize("what", [*BROKEN, "a member's summary is a list", "a member's summary is no JSON"])
def test_a_damaged_summary_is_refused_in_one_line(results, tmp_path, capsys, what):
    import shutil
    folder = tmp_path / "r"
    shutil.copytree(results("chain"), folder)
    shutil.copytree(results("chain") / "heat", tmp_path / "other")
    if what in BROKEN:
        summary = _summary(folder)
        BROKEN[what](summary)
        _put(folder / "summary.json", json.dumps(summary))
    else:
        _put(folder / "heat" / "summary.json", "[1]" if "list" in what else "{")
    for more in ([], ["--checks"], ["--json"]):
        assert cli.main(["evidence", str(folder), *more]) == 2
        out, err = capsys.readouterr()
        assert out == "" and err.startswith("error: ") and err.count("\n") == 1 and "summary" in err


# -- the connections ---------------------------------------------------------------------------------------------------

def test_a_connection_gets_its_own_checks_and_criteria_and_an_unplaced_one_is_kept_and_marked(monkeypatch):
    """Two connections on one page: what is recorded about one is not said of the other, and nothing is dropped unsaid."""
    import copy
    data = copy.deepcopy(result_evidence._data())
    data["chains"] = {"first": {"pairs": [["electric.steady3d", "thermal.steady3d"]], "anchor": {"en": "a", "ko": "a"}},
                      "second": {"pairs": [["thermal.conjugate3d", "mechanics.thermoelastic3d"]], "anchor": {"en": "b", "ko": "b"}}}
    for language in ("en", "ko"):
        page = data["pages"][data["multiphysics"]][language]
        page["tables"] = [{"section": key, "anchor": key, "columns": ["Check", "Measured"], "chain": key,
                           "rows": [["", f"{key} check", "1"]]} for key in ("first", "second")]
        page["not_met"] = [{"section": "s", "anchor": "s", "in_register": True, "remark": False, "text": f"{key} missed", "chain": key}
                           for key in ("first", "second", "other", None)]
    monkeypatch.setattr(result_evidence, "_data", lambda: data)

    def said(types, couplings):
        return simcase.evidence_of_types(types, couplings=couplings)["groups"][-1]
    steel = said({"e": "electric.steady3d", "h": "thermal.steady3d"}, [("e", "h")])
    cooled = said({"c": "thermal.conjugate3d", "s": "mechanics.thermoelastic3d"}, [("c", "s")])
    for one, mine, others in ((steel, "first", "second"), (cooled, "second", "first")):
        assert [t["section"] for t in one["checks"]] == [mine]
        assert [p["text"] for p in one["not_met"]] == [f"{mine} missed", "(may be about another connection on this page) None missed"]
        assert others not in json.dumps(one) and one["not_met_count"] == 2
    unknown = said({"c": "thermal.conjugate3d", "h": "thermal.steady3d"}, [("c", "h")])
    assert not unknown["has_evidence"] and not unknown["not_met"]
    both = said({"e": "electric.steady3d", "h": "thermal.steady3d", "s": "mechanics.thermoelastic3d"}, [("e", "h"), ("h", "s")])
    assert both["has_evidence"] and both["without_evidence"] == ["h -> s"]


# -- the element shape -------------------------------------------------------------------------------------------------

def _hexahedra(text):
    items = result_evidence._data()["pages"]["packages/galerkin/hexahedra.md"]["en"]["not_met"]
    assert len(items) >= 13
    return sum(result_evidence._EMPTY.sub("", result_evidence._plain(i["text"])) in text for i in items), len(items)


def test_the_criteria_of_hexahedra_are_left_out_only_when_the_run_is_surely_on_tetrahedra(results, tmp_path):
    text = render_text(evidence(results("mechanics.elasticity3d")))
    assert _hexahedra(text)[0] == 0 and f"{_hexahedra(text)[1]} about hexahedral elements are left out" in text
    everything = render_text(evidence(results("mechanics.elasticity3d")), checks=True)
    assert _hexahedra(everything)[0] == _hexahedra(everything)[1]
    document = examples.document(RUNS["mechanics.elasticity3d"])
    path = tmp_path / "model.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    assert _hexahedra(render_text(evidence(path)))[0] == 0 and "this document asks for tetrahedra" in render_text(evidence(path))
    (entry,) = document["physics"].values()
    document["mesh"] = {"element_size": "4 mm", "element_type": "hexahedron"}
    entry["element_order"] = 1
    path.write_text(json.dumps(document), encoding="utf-8")
    for source in (path, _save(document, tmp_path / "hex")):
        found = evidence(source)
        assert found["physics"][0]["element_shape"] == "hexahedra"
        assert _hexahedra(render_text(found))[0] == _hexahedra("")[1]
    summary = _summary(tmp_path / "hex")                          # a result that does not say: everything is shown
    del summary["field_shapes"]
    (tmp_path / "hex" / "summary.json").write_text(json.dumps(summary), encoding="utf-8")
    found = evidence(tmp_path / "hex")
    assert found["physics"][0]["element_shape"] is None and _hexahedra(render_text(found))[0] == _hexahedra("")[1]


# -- the results of every type are read ---------------------------------------------------------------------------------

#: type -> an example of it that is solved and saved in less than half a second
QUICK = {
    "acoustics.modes3d": "acoustic_box_modes", "acoustics.pressure3d": "porous_impedance_tube",
    "acoustics.thermoviscous2d": "perforated_absorber", "electric.steady2d": "electric_rectangle",
    "electric.steady3d": "electric_strip3d", "electrochemistry.secondary2d": "electrochemistry_secondary_cell",
    "electrochemistry.tertiary2d": "electrochemistry_binary_layer", "em.cavity3d": "cavity_box",
    "em.charged_particles3d": "tracing_proton_cyclotron", "em.eddy_current2d": "verification_slot_conductor",
    "em.eddy_current3d": "eddy_current_coaxial_line", "em.eddy_current_axisymmetric": "coil_cylinder_impedance",
    "em.electroquasistatic2d": "em_lossy_bead_axisymmetric",
    "em.electrostatics2d": "em_electrostatics_two_layer_capacitor",
    "em.electrostatics3d": "em_electrostatics3d_layered_plate", "em.induction_heating3d": "induction_rod_in_solenoid",
    "em.induction_heating_axisymmetric": "induction_rod_axisymmetric",
    "em.magnetostatics2d": "em_magnetostatics_busbar_pair",
    "em.magnetostatics3d": "magnetostatics_iron_rod_in_solenoid", "em.modes2d": "vector_slab",
    "em.rays3d": "verification_ball_lens", "em.rotating_machine2d": "machine_slotless_4pole",
    "em.tm0_axisymmetric": "tm0_coax_slab", "em.transient_eddy2d": "published_slot_conductor",
    "em.transient_electroquasistatic2d": "em_charging_two_layer_insulation",
    "em.transient_electroquasistatic3d": "em_charging_layered_plate3d", "flow.mhd_duct2d": "mhd_duct_thick_walls",
    "flow.particles3d": "verification_settling_spheres", "flow.stokes2d": "flow_pipe_axisymmetric",
    "flow.thin_film2d": "thin_film_thrust_pad", "joule.steady2d": "joule_rectangle",
    "joule.steady3d": "joule_strip3d", "joule.temperature2d": "joule_temperature",
    "mechanics.cyclic_elasticity3d": "cyclic_fan_blade_force", "mechanics.elasticity2d": "elastic_plate",
    "mechanics.frame3d": "frame_portal_lateral_load", "mechanics.frame_buckling3d": "published_hinged_column",
    "mechanics.frame_modes3d": "frame_beam_modes", "mechanics.homogenization2d": "homogenization_fiber_composite",
    "mechanics.homogenization3d": "homogenization_layer_stack", "mechanics.modes3d": "motor_bracket_modes",
    "mechanics.plasticity3d": "plasticity_soil_triaxial", "mechanics.plate2d": "plate_mindlin_square",
    "mechanics.plate_buckling2d": "verification_plate_shear_buckling",
    "mechanics.plate_modes2d": "plate_modes_square", "mechanics.thermoelastic2d": "thermoelastic_bar",
    "moisture.transient3d": "verification_moisture_plate", "piezoelectric.harmonic3d": "piezo_thickness_admittance",
    "piezoelectric.modes3d": "piezo_thickness_resonator", "species.transport2d": "species_tubular_reactor",
    "thermal.homogenization2d": "homogenization_via_sheet", "thermal.homogenization3d": "homogenization_copper_via3d",
    "thermal.participating_radiation2d": "participating_fibrous_insulation",
    "thermal.steady2d": "verification_radiating_bar", "thermal.transient2d": "transient_thermal_uniform",
    "thermal.transient3d": "thermal_chip_warmup3d", "thermoelectric.steady3d": "thermoelectric_generator_leg",
}
#: type -> an example of it that takes up to 8 s
LONGER = {
    "em.driven3d": "em_driven3d_dielectric_slab", "em.rotating_machine_static2d": "machine_cogging_12s8p",
    "em.transient_eddy3d": "transient_eddy3d_rod_step", "flow.darcy2d": "porous_sheet_pile_seepage",
    "flow.darcy_transient2d": "porous_drained_layer", "flow.mhd2d": "mhd_pump2d", "flow.mhd3d": "mhd_magnet_exit3d",
    "flow.navier_stokes2d": "flow_lid_cavity", "flow.richards2d": "richards_rain_ditch",
    "flow.stokes3d": "flow_duct_stokes3d", "flow.transient_navier_stokes2d": "transient_channel_startup",
    "flow.transient_navier_stokes3d": "transient_duct_startup3d", "fsi.steady2d": "fsi_flap_steady",
    "joule.transient3d": "joule_strip_warmup3d", "mechanics.buckling3d": "buckling_column",
    "mechanics.cohesive2d": "cohesive_double_cantilever_beam", "mechanics.contact2d": "contact_cylinder_on_block",
    "mechanics.contact3d": "contact_sphere_on_block", "mechanics.crack3d": "verification_surface_crack_half_circle",
    "mechanics.cyclic_modes3d": "cyclic_heated_ring_modes", "mechanics.elasticity3d": "bolted_plates",
    "mechanics.elastohydrodynamic_contact": "ehl_roller_on_flat",
    "mechanics.explicit_dynamics3d": "explicit_bar_impact",
    "mechanics.finite_strain_plasticity3d": "finite_plasticity_bar_stretch",
    "mechanics.frame_large_displacement3d": "frame_lee_large_displacement", "mechanics.harmonic3d": "harmonic_plate",
    "mechanics.hygrothermal3d": "hygrothermal_strip3d", "mechanics.hyperelasticity3d": "hyperelastic_block_stretch",
    "mechanics.laminate_damage2d": "laminate_damage_strip",
    "mechanics.phase_field_fracture3d": "phase_field_edge_crack3d",
    "mechanics.poroelasticity2d": "porous_terzaghi_column",
    "mechanics.prestressed_harmonic3d": "prestressed_harmonic_tension_bar",
    "mechanics.prestressed_modes3d": "verification_tensioned_microbeam",
    "mechanics.random_vibration3d": "random_vibration_cantilever",
    "mechanics.response_spectrum3d": "response_spectrum_cantilever",
    "mechanics.rotating_modes3d": "verification_rotating_blade_flapwise",
    "mechanics.shell3d": "shell_scordelis_lo_roof", "mechanics.shell_buckling3d": "shell_cylinder_buckling",
    "mechanics.shell_modes3d": "shell_modes_panel", "mechanics.state_space3d": "state_space_arm",
    "mechanics.thermoelastic3d": "thermoelastic_bimetal3d", "mechanics.topology2d": "topology_cantilever2d",
    "mechanics.transient3d": "transient_plate", "mechanics.transient_thermoelastic3d": "fatigue_power_cycle",
    "mechanics.vibroacoustic3d": "vibroacoustic_plate_cavity",
    "mechanics.vibroacoustic_exterior3d": "vibrating_block_in_water",
    "piezoelectric.static3d": "piezoelectric_bimorph", "semiconductor.steady2d": "published_silicon_diode",
    "thermal.buoyant2d": "buoyant_cavity", "thermal.conjugate2d": "published_conjugate_channel",
    "thermal.mhd_duct2d": "mhd_duct_heat_entry", "thermal.phase_change2d": "phase_change_neumann_strip",
    "thermal.state_space3d": "state_space_chip_plate", "thermal.steady3d": "thermal_chip_stack3d",
    "thermal.transient_buoyant2d": "transient_buoyant_cavity",
    "thermoelectric.transient3d": "thermoelectric_pulse_cooling",
}
#: the types whose examples all take longer: their summaries are only tried as the two forms a summary has
TOO_LONG = {
    "em.electroquasistatic3d", "em.electrostatic_actuation2d", "em.moving_conductor3d",
    "flow.compressible2d", "flow.navier_stokes3d", "fsi.transient2d",
    "mechanics.cohesive3d", "mechanics.phase_field_fracture2d", "mechanics.shell_large_displacement3d",
    "mechanics.topology3d", "thermal.buoyant3d", "thermal.conjugate3d", "thermal.low_mach_buoyant2d",
    "thermal.phase_change3d", "thermal.transient_conjugate2d",
}
KNOWN = {"electric.steady3d", "thermal.steady3d", "joule.steady3d", "mechanics.thermoelastic3d", "mechanics.elasticity3d"}


def _is_read(folder, kind):
    found = evidence(folder)
    assert [one["type"] for one in found["physics"]] == [kind] and found["kind"] == "result"
    assert found["physics"][0]["has_evidence"] is (kind in KNOWN)
    assert ("no evidence data yet" in render_text(found)) is (kind not in KNOWN)


def test_every_type_is_on_one_of_the_lists():
    """A new type goes on a list, so that its saved result is tried."""
    from simcase import registry
    assert sorted([*QUICK, *LONGER, *TOO_LONG]) == sorted(registry.physics_types())


@pytest.mark.parametrize("kind", QUICK)
def test_a_saved_result_of_the_type_is_read(tmp_path, kind):
    document = examples.document(QUICK[kind])
    assert [entry["type"] for entry in document["physics"].values()] == [kind]
    _is_read(_save(document, tmp_path / "r"), kind)


@pytest.mark.slow
def test_the_saved_results_of_the_longer_examples_are_read(tmp_path):
    for kind, name in LONGER.items():
        _is_read(_save(examples.document(name), tmp_path / kind), kind)


@pytest.mark.parametrize("names_it", [True, False])
def test_both_forms_of_a_summary_are_read_for_every_type(tmp_path, names_it):
    """A summary names its type, or (waveguide modes) only the document saved beside it does."""
    for kind in [*QUICK, *LONGER, *TOO_LONG]:
        folder = tmp_path / kind
        folder.mkdir()
        _put(folder / "summary.json", json.dumps({"name": "x", "diagnostics": [], **({"physics_type": kind} if names_it else {})}))
        _put(folder / "model.json", json.dumps({"openphysics": "0.3", "physics": {"a": {"type": kind}}}))
        _is_read(folder, kind)


@pytest.mark.parametrize("model", [None, "{", "[1]", '{"physics": {"a": {"type": "x"}}}', '{"openphysics": "0.3", "physics": [1]}',
                                   '{"openphysics": "0.3", "physics": {"a": {"type": 3}}}'])
def test_a_summary_without_a_type_and_without_a_document_that_has_one_is_refused(tmp_path, capsys, model):
    _put(tmp_path / "summary.json", '{"name": "x"}')
    if model is not None:
        _put(tmp_path / "model.json", model)
    assert cli.main(["evidence", str(tmp_path)]) == 2
    assert "names no physics type" in capsys.readouterr().err


# -- types without data, and refusals ----------------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["layered_wall", "multiphysics_joule_thermoelastic_strip", "modes_arm3d", "thermal_chip_warmup3d"])
def test_a_type_without_data_is_said_to_have_none(tmp_path, name, capsys):
    path = tmp_path / "model.json"
    path.write_text(json.dumps(examples.document(name)), encoding="utf-8")
    assert cli.main(["evidence", str(path)]) == 0
    text = capsys.readouterr().out
    for entry in examples.document(name)["physics"].values():
        assert f"({entry['type']}): no evidence data yet" in text and f"({entry['type']}): not known" in text
    assert "recorded checks" not in text and "none recorded" not in text and "listed in 3" not in text
    assert cli.main(["evidence", str(path), "--language", "ko"]) == 0
    assert "아직 근거 자료 없음" in capsys.readouterr().out


def test_a_type_without_data_beside_one_with_data_and_its_warnings(results, tmp_path):
    """No document couples such a pair today; the folder is a saved one with a type this release does not know."""
    import shutil
    folder = tmp_path / "mixed"
    shutil.copytree(results("chain"), folder)
    summary = _summary(folder)
    summary["physics"]["heat"]["type"] = "thermal.other3d"
    summary["diagnostics"].append({"code": "W-ENGINE", "severity": "warning", "path": "physics.heat", "message": "odd",
                                   "fix": None, "suggestions": [], "acknowledged": None})
    (folder / "summary.json").write_text(json.dumps(summary), encoding="utf-8")
    text = render_text(evidence(folder))
    assert "heat (thermal.other3d): no evidence data yet" in text and "dc (electric.steady3d): 10 recorded checks" in text
    assert "the connections between them: no evidence data yet" in text and "W-ENGINE (physics.heat): odd" in text


REFUSED = {
    "missing": (lambda p: p / "nowhere", "does not exist"),
    "no summary": (lambda p: p, "has no summary.json"),
    "broken": (lambda p: (_put(p / "summary.json", "{"), p)[1], "cannot be read"),
    "another JSON": (lambda p: (_put(p / "summary.json", '{"a": 1}'), p)[1], "names no physics type"),
    "a list": (lambda p: (_put(p / "summary.json", "[1]"), p)[1], "is not the summary of a simcase run"),
    "optimization": (lambda p: (_put(p / "optimization.json", "{}"), p)[1], "holds an optimization"),
    "uncertainty": (lambda p: (_put(p / "uncertainty.json", "{}"), p)[1], "holds an uncertainty study"),
    "no document": (lambda p: _put(p / "m.json", '{"a": 1}'), "neither a result folder nor a format 0.3 document"),
    "an invalid document": (lambda p: _put(p / "m.json", '{"openphysics": "0.3", "name": "x"}'), "is not a valid document"),
}


def _put(path, text):
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize("what", REFUSED)
def test_refusals_are_one_line_and_exit_2(tmp_path, capsys, what):
    make, words = REFUSED[what]
    assert cli.main(["evidence", str(make(tmp_path))]) == 2
    out, err = capsys.readouterr()
    assert out == "" and words in err and err.startswith("error: ") and err.count("\n") == 1


def test_the_folder_of_a_multiphysics_sweep_asks_for_one_point_and_a_point_is_read(results, tmp_path, capsys):
    import shutil
    folder = tmp_path / "sweep"
    shutil.copytree(results("chain"), folder / "point_0000")
    shutil.copytree(results("chain"), folder / "point_0001.partial")               # a point that could not be saved whole
    shutil.copytree(results("chain"), folder / "point_0000.partial")
    _put(folder / "sweep.csv", "value\n1\n")
    _put(folder / "summary.json", json.dumps({"result": "multiphysics-run-v1", "diagnostics": [], "study": {
        "parameter": "physics.dc.prescribed_electric_potential.z0", "values": [0.1], "points": [{"folder": "point_0000"}]}}))
    assert cli.main(["evidence", str(folder)]) == 2
    out, err = capsys.readouterr()
    assert out == "" and err.count("\n") == 1 and "holds a sweep (1 point folders)" in err
    assert err.rstrip().endswith(str(folder / "point_0000"))
    assert cli.main(["evidence", str(folder / "point_0000")]) == 0
    assert "the connections between them: 9 recorded checks" in capsys.readouterr().out


def test_an_unknown_language_is_refused(results, capsys):
    assert cli.main(["evidence", str(results("thermal.steady3d")), "--language", "fr"]) == 2
    assert "'fr' is not one of en, ko" in capsys.readouterr().err
    with pytest.raises(EvidenceError):
        evidence(results("thermal.steady3d"), language="fr")


@pytest.mark.parametrize("language", ["en", "ko"])
def test_a_summary_comes_first_then_what_this_run_said(coarse, language):
    found = evidence(coarse, language=language)
    lines = render_text(found).splitlines()
    words = result_evidence.WORDS[language]
    start = lines.index(words["short"])
    summary = lines[start + 1:lines.index("", start)]
    assert start <= 3 and len(summary) == 6 and summary[0] == f"  - {words['not_yours']}"
    assert "W-SOURCE-RESOLUTION" in summary[2] and "W-P1-LOCKING" not in "".join(summary)       # open, and accepted
    numbers = [[int(n) for n in re.findall(r": (\d+)", line)] for line in summary[3:5]]
    groups = [*found["physics"], found["chain"]]
    assert numbers[0] == [sum(len(t["rows"]) for t in one["checks"]) for one in groups]
    # steady 3D heat has 8: its mesh check's judged paragraph (the advised size and the cost on slabs) and the
    # region part's added time; thermal stress has 9, two of them the time of its buckling and temperature checks
    assert numbers[1] == [*(len(one["not_met"]) + len(one["recorded_as_failed"]) for one in groups), 6] and numbers[1][1:3] == [8, 9]
    heat = next(one for one in found["physics"] if one["name"] == "heat")
    assert json.dumps(heat["balances"][1]["saved"]["value"]) in summary[5] and "maximum_residual_force" in summary[5]
    places = [lines.index(words[key]) for key in ("short", "three", "four", "one", "two", "five")]
    assert places == sorted(places)


def test_the_limits_of_what_is_said_are_always_said(results, tmp_path):
    path = _put(tmp_path / "m.json", json.dumps(examples.document("joule_strip3d")))
    for source in (results("joule.steady3d"), path):
        text = render_text(evidence(source))
        assert "Your problem was not checked." in text and "was not judged" in text and "passed" not in text
    assert "not run" in text and "the document has not been run" in text
