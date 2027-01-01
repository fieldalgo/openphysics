# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``--strict`` and the warnings a run adds itself.

The document's own warnings are checked before the solve. A warning found later (by the mesher, during the
solve or in the result) follows one rule for every kind: nobody has acknowledged it, so ``run --strict`` ends
with exit code 3, the results written; with its code in the physics entry's ``accept`` the run ends with 0
and the reason is in the summary. ``optimize`` and ``uncertainty`` follow the same rule over their runs.
"""

from __future__ import annotations

import copy
import json
import math
import re
import warnings
from importlib import resources
from pathlib import Path

import galerkin
import pytest

import simcase
from simcase import Document, DocumentError, examples
from simcase.cli import main
from simcase.diagnostics import DiagnosticList, unacknowledged_warnings

from multiphysics_fixtures import heated_slab
import test_acoustics_thermoviscous2d as acoustics
import test_buoyant_flow_documents as buoyant
import test_conjugate_heat as conjugate
import test_crack_life as crack_life
import test_electrochemistry2d as electrochemistry
import test_em_rotating_machine2d as machine
import test_fsi2d as fsi
import test_mechanics_contact2d as contact
import test_mechanics_crack3d as crack3d
import test_low_mach_buoyant_documents as low_mach_buoyant
import test_mechanics_explicit3d as explicit
import test_mechanics_laminate as laminate
import test_mechanics_phase_field_fracture2d as fracture
import test_mhd2d as mhd
import test_participating_radiation2d as radiation
import test_plastic_locking_diagnostic as locking
import test_species_transport2d as species
import test_thermal_phase_change2d as phase_change
import test_thin_film2d as thin_film
import test_transient_buoyant_flow_documents as transient_buoyant

REASON = "looked at and fine here"


def entry(tree):
    return next(iter(tree["physics"].values()))


def conjugate_document():
    def change(tree):
        entry(tree).pop("accept")                                          # the example's own, for its pressure drop
        entry(tree)["stabilization"] = "none"
    return conjugate.with_(conjugate.CHIP, change)


def buoyant_document():
    tree = buoyant.with_(buoyant.CAVITY, f"materials.air.{buoyant.BETA}",
                         {"value": "0.05 1/K", "accept": {"W-MAGNITUDE": "test"}})
    tree = buoyant.with_(tree, "mesh.element_size", "12.5 mm")
    return buoyant.with_(tree, "materials.air.dynamic_viscosity",
                         {"value": "0.02 Pa s", "accept": {"W-MATERIAL-PAIR": "a thick model gas keeps the flow slow"}})


def dense_document():
    still = low_mach_buoyant.with_(low_mach_buoyant.SMALL, "physics.convection.gravitational_acceleration", ["0 m/s^2", "0 m/s^2"])
    return low_mach_buoyant.with_(still, "materials.air.specific_gas_constant", "2 J/(kg K)")


def transient_buoyant_document():
    tree = transient_buoyant.with_(transient_buoyant.small(steps=2, outputs=(2,)),
                                   f"materials.air.{transient_buoyant.BETA}",
                                   {"value": "0.05 1/K", "accept": {"W-MAGNITUDE": "test"}})
    return transient_buoyant.with_(tree, "materials.air.dynamic_viscosity",
                         {"value": "0.02 Pa s", "accept": {"W-MATERIAL-PAIR": "a thick model gas keeps the flow slow"}})


def transmitting_document():
    """A slit whose driven wall sends more power out at the far end than came in."""
    tree = acoustics.coarse(acoustics.slit(1, transmission={"from": "left", "to": "right"}, frequency="10 kHz"))
    entry(tree).update(slip_walls=[], prescribed_acoustic_pressure={"left": "0.1 Pa"},
                       outward_normal_velocity={"bottom": "-0.048 mm/s"})
    return tree


def contact_document():
    slide = 2.0 * contact._spacing(0.05, contact.H)
    return contact.x1(contact={"top": {"slave": "top", "rigid_cylinder": {
        "center": ["0 mm", "50 mm"], "radius": "50 mm", "displacement": [f"{slide!r} m", "-0.02 mm"]}}})


def species_document():
    tree = species.channel(element_size="1 mm")
    entry(tree)["stabilization"] = "none"
    return tree


def layer_document():
    """2 A -> B consumed in a layer of about 0.4 mm below a surface, with elements of 1 mm."""
    tree = species.channel(element_size="1 mm")
    p = entry(tree)
    for key in ("flow", "advection_velocity", "mass_transfer", "stabilization"):
        p.pop(key, None)
    p["species"] = {"A": {"diffusion_coefficient": "1e-8 m^2/s"}, "B": {"diffusion_coefficient": "1e-8 m^2/s"}}
    p["reactions"] = [{"stoichiometry": {"A": -2, "B": 1}, "forward_rate_constant": "0.1 m^3/(mol s)"}]
    p["prescribed_concentration"] = {"left": {"A": "1 mol/m^3", "B": "0 mol/m^3"}}
    return tree


def film_document():
    film = thin_film.squeeze({"type": "uniform", "gap": "10 um"}, vented_boundaries=list(thin_film.SIDES),
                             frequency="737000 Hz")
    return thin_film.document(film, domain=(0, 1, 0, 1), size="0.05 mm", **thin_film.AIR)


def laminate_document():
    tree = laminate.small()
    del entry(tree)["accept"]                                                          # the example's own
    return tree


def plain(document):
    """The tree a document was made from, its numbers as JSON has them."""
    return json.loads(json.dumps(document.data, default=float))


def closed_crack_document():
    """A coarse strip that is pressed: K_I < 0."""
    return plain(crack3d.through(h=0.1, traction={"z0": (0, 0, 1.0), "z1": (0, 0, -1.0)}))


def crack_life_document():
    """A stress intensity range in the wrong unit: one cycle grows the crack by more than its length."""
    return plain(crack_life.grown(crack_life.strip(), law={**crack_life.LAW, "reference_stress_intensity_range": "1 N/m^(3/2)"}))


def sliver_document():
    """A waveguide document with a 1 pm shape, which the mesher leaves out."""
    tree = copy.deepcopy(examples.SLAB_TE_CHECK)
    film = tree["geometry"]["shapes"][0]
    tree["geometry"]["shapes"] = [dict(film, name="dopant", w=1e-6, h=1e-6), dict(film, name="film")]
    tree["geometry"]["accept"] = {"W-GEOMETRY-SCALE": "the sliver is the point of this document"}
    return tree


#: flow.richards2d, flow.compressible2d, em.moving_conductor3d, mechanics.laminate_damage2d,
#: mechanics.phase_field_fracture3d, the spectrum types and the fatigue results have the same check, by name, in their
#: own test files
#: kind -> (a document whose run raises the code after the check before the solve, the code)
CASES = {
    "thermal.conjugate_heat2d": (conjugate_document, "W-CELL-PECLET-UNSTABILIZED"),
    "thermal.buoyant2d": (buoyant_document, "W-NON-BOUSSINESQ"),
    "thermal.low_mach_buoyant2d": (dense_document, "W-LOW-MACH-GAS-DENSITY"),
    "thermal.transient_buoyant2d": (transient_buoyant_document, "W-NON-BOUSSINESQ"),
    "acoustics.thermoviscous2d": (lambda: acoustics.slit(wall_model="boundary_layer", frequency="10 kHz"),
                                  "W-BOUNDARY-LAYER-RANGE"),
    "acoustics.thermoviscous2d mesh": (lambda: acoustics.slit(frequency="100 kHz"), "W-BOUNDARY-LAYER-MESH"),
    "acoustics.thermoviscous2d transmission": (transmitting_document, "W-TRANSMISSION-END"),
    "mechanics.explicit_dynamics3d energy": (explicit.quiet_bar, "W-EXPLICIT-ENERGY-BALANCE"),
    "mechanics.explicit_dynamics3d contact": (explicit.pressed_block, "W-PENETRATION"),
    "mechanics.crack3d": (closed_crack_document, "W-CRACK-FACES-OVERLAP"),
    "mechanics.crack3d life": (crack_life_document, "W-CRACK-GROWTH-SCALE"),
    "mechanics.shell3d laminate": (laminate_document, "W-ULTIMATE-LOAD-MESH"),
    "fsi.transient2d": (lambda: fsi.cavity(ramp_end=0.02, end=0.02), "W-FSI-INTERFACE-POWER"),
    "electrochemistry.tertiary2d": (lambda: copy.deepcopy(electrochemistry.K1["tertiary_binary"]),
                                    "W-NEGATIVE-CONCENTRATION"),
    "thermal.phase_change2d": (lambda: phase_change.d8_doc(4, False)[0], "W-PHASE-STEP"),
    "thermal.participating_radiation2d": (lambda: radiation.other_method("participating_fibrous_insulation"),
                                          "W-RADIATION-LAYER"),
    "mechanics.phase_field_fracture2d": (lambda: fracture.resolution_bar(0.3, 0.6), "W-RESOLUTION"),
    "species.transport2d": (species_document, "W-CELL-PECLET-UNSTABILIZED"),
    "species.transport2d layer": (layer_document, "W-CONCENTRATION-LAYER"),
    "mechanics.finite_strain_plasticity3d": (lambda: locking.pad(locking.FINITE, .02), "W-P1-LOCKING"),
    "mechanics.contact2d": (contact_document, "W-CONTACT-LARGE-SLIDING"),
    "flow.thin_film2d": (film_document, "W-THIN-FILM"),
    "flow.mhd2d": (lambda: mhd.changed(mhd.BRAKE, {"mesh": {"element_size": "5 mm"}}), "W-MHD-HARTMANN-LAYER"),
    "em.modes2d, the mesher": (sliver_document, "W-SHAPE-DROPPED"),
}


@pytest.fixture
def forced(monkeypatch):
    """The two warnings whose own trigger takes a long run: the solve is real, the finding is forced."""
    from simcase import electrochemistry2d, fsi2d
    monkeypatch.setattr(fsi2d, "interface_power_warns", lambda e: True)
    original = electrochemistry2d.Electrochemistry2DRunResult.flag_negative_concentration

    def lowered(self):
        c = dict(self.solved.concentration)
        object.__setattr__(self.solved, "concentration", {**c, "M": c["M"] - 1e3})
        return original(self)
    monkeypatch.setattr(electrochemistry2d.Electrochemistry2DRunResult, "flag_negative_concentration", lowered)


def strict_run(tree, folder, *flags):
    folder.mkdir()
    path = folder / "model.json"
    path.write_text(json.dumps(tree), encoding="utf-8")
    code = main(["run", *flags, "-q", str(path), "-o", str(folder / "out")])
    return code, json.loads((folder / "out" / "summary.json").read_text(encoding="utf-8"))


def warnings_in(summary):
    return [d for d in summary["diagnostics"] if d["severity"] == "warning"]


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("case", CASES)
def test_a_warning_of_the_run_ends_strict_with_3_and_accept_with_0(case, tmp_path, capsys, forced):
    make, code = CASES[case]
    tree = make()
    before = Document.from_dict(copy.deepcopy(tree)).diagnostics
    assert unacknowledged_warnings(before) == []                       # nothing for the check before the solve
    got, summary = strict_run(tree, tmp_path / "plain", "--strict")
    err = capsys.readouterr().err
    late = {d["code"] for d in warnings_in(summary) if d["acknowledged"] is None}
    assert got == 3 and code in late, (got, late, err)
    assert "the results are written" in err and all(c in err for c in late)
    entry(tree)["accept"] = {c: REASON for c in late}
    got, summary = strict_run(tree, tmp_path / "accepted", "--strict")
    assert got == 0, capsys.readouterr().err
    assert {d["code"] for d in warnings_in(summary) if d["acknowledged"] == REASON} == late
    assert not [d for d in warnings_in(summary) if d["acknowledged"] is None]


@pytest.mark.filterwarnings("ignore")
def test_without_strict_the_same_run_ends_with_0(tmp_path):
    got, summary = strict_run(film_document(), tmp_path / "plain")
    assert got == 0 and [d["acknowledged"] for d in warnings_in(summary)] == [None]


@pytest.mark.filterwarnings("ignore")
def test_the_command_line_prints_the_warnings_the_run_raised(tmp_path, capsys):
    path = tmp_path / "film.json"
    path.write_text(json.dumps(film_document()), encoding="utf-8")
    for options, times in (([], 1), (["--quiet"], 0)):
        assert main(["run", str(path), "--out", str(tmp_path / f"out{times}"), *options]) == 0
        out = capsys.readouterr().out
        assert out.count("warnings raised by the run:") == times
        assert out.partition("warnings raised by the run:")[2].count("W-THIN-FILM") == times


def test_accept_of_an_entry_does_not_reach_the_readers_value_warnings():
    """An entry's accept covers what its kind finds; a value outside its usual range is acknowledged beside it."""
    tree = film_document()
    entry(tree)["absolute_pressure"] = "1e13 Pa"
    entry(tree)["accept"] = {"W-MAGNITUDE": REASON}
    found = Document.from_dict(tree).diagnostics
    assert [d.acknowledged for d in found if d.code == "W-MAGNITUDE"] == [None]
    entry(tree)["absolute_pressure"] = {"value": "1e13 Pa", "accept": {"W-MAGNITUDE": REASON}}
    del entry(tree)["accept"]
    found = Document.from_dict(tree).diagnostics
    assert [d.acknowledged for d in found if d.code == "W-MAGNITUDE"] == [REASON]


def test_a_document_copy_keeps_its_accept():
    from physmat.units import Diagnostic
    tree = film_document()
    entry(tree)["accept"] = {"W-THIN-FILM": REASON}
    doc = Document.from_dict(tree).copy()
    doc.diagnostics.append(Diagnostic("W-THIN-FILM", "physics.f", "found later"))
    doc.diagnostics.append(Diagnostic("W-RESOLUTION", "mesh", "of another code"))
    assert [d.acknowledged for d in doc.diagnostics][-2:] == [REASON, None]
    kept = DiagnosticList([Diagnostic("E-DOMAIN", "x", "an error")])
    kept.accepts = {"E-DOMAIN": REASON}
    kept.append(Diagnostic("E-DOMAIN", "y", "an error is never acknowledged"))
    assert [d.acknowledged for d in kept] == [None, None]


def test_a_multiphysics_run_follows_the_rule(tmp_path, capsys, monkeypatch):
    """A warning one physics adds while it is solved is on the whole document, under the same rule."""
    from physmat.units import Diagnostic
    from simcase import thermal_regions
    solve = thermal_regions.run_region_thermal

    def warned(view, *args, **kwargs):
        view.diagnostics.append(Diagnostic("W-ENERGY-BALANCE", "mesh.element_size", "found by the heat solve"))
        return solve(view, *args, **kwargs)
    monkeypatch.setattr(thermal_regions, "run_region_thermal", warned)
    tree = heated_slab(h=0.1)
    assert unacknowledged_warnings(Document.from_dict(copy.deepcopy(tree)).diagnostics) == []
    got, summary = strict_run(tree, tmp_path / "plain", "--strict")
    assert got == 3 and [d["code"] for d in warnings_in(summary)] == ["W-ENERGY-BALANCE"]
    assert "W-ENERGY-BALANCE" in capsys.readouterr().err
    tree["physics"]["modes1"]["accept"] = {"W-ENERGY-BALANCE": REASON}                  # of the other physics
    assert strict_run(tree, tmp_path / "other", "--strict")[0] == 3
    tree["physics"]["heat1"]["accept"] = {"W-ENERGY-BALANCE": REASON}
    got, summary = strict_run(tree, tmp_path / "accepted", "--strict")
    assert got == 0 and [d["acknowledged"] for d in warnings_in(summary)] == [REASON]


# ----------------------------------------------------------------------------- engine warnings without a diagnostic

class NewEngineWarning(UserWarning):
    """A warning class no table names."""


def warning_before(monkeypatch, module, name, raised):
    solve = getattr(module, name)

    def warned(*args, **kwargs):
        for warning in raised:
            warnings.warn(warning, stacklevel=2)
        return solve(*args, **kwargs)
    monkeypatch.setattr(module, name, warned)


@pytest.mark.parametrize("raised, code, message", [
    (NewEngineWarning("nobody knows this one"), "W-ENGINE", "NewEngineWarning: nobody knows this one"),
    (RuntimeWarning("overflow encountered in multiply"), "W-ENGINE", "RuntimeWarning: overflow encountered in multiply")])
def test_an_engine_warning_without_a_code_ends_strict_with_3(raised, code, message, tmp_path, capsys, monkeypatch):
    """Nothing passes --strict silently: a warning no kind and no table knows is W-ENGINE, and accept takes it."""
    from galerkin import thin_film as engine
    monkeypatch.setattr(engine, "_warn", lambda *a, **k: None)                          # only the one below
    warning_before(monkeypatch, engine, "solve_squeeze_film", [raised, raised])
    tree = film_document()
    entry(tree)["frequency"] = "10 kHz"
    with pytest.warns(type(raised), match=str(raised)):                                 # still a Python warning too
        got, summary = strict_run(tree, tmp_path / "plain", "--strict")
    assert got == 3 and code in capsys.readouterr().err
    assert [(d["code"], d["path"], d["message"]) for d in warnings_in(summary)] == [(code, "physics.f", message)]
    entry(tree)["accept"] = {code: {str(raised)[:20]: REASON}}
    with pytest.warns(type(raised)):
        got, summary = strict_run(tree, tmp_path / "accepted", "--strict")
    assert got == 0 and [d["acknowledged"] for d in warnings_in(summary)] == [REASON]


@pytest.mark.parametrize("name, code", [("LockingWarning", "W-P1-LOCKING"), ("FrequencyRoundingWarning", "W-FREQUENCY-ROUNDING")])
def test_the_warnings_of_natural_frequencies_have_codes_of_their_own(name, code):
    from galerkin import structural_modes3d as engine
    from simcase.engine_warnings import collecting
    doc = Document.from_dict(film_document())
    with pytest.warns(getattr(engine, name)), collecting(doc):
        warnings.warn("the text of the engine", getattr(engine, name), stacklevel=1)
    assert [(d.code, d.message) for d in doc.diagnostics if d.code == code] == [(code, "the text of the engine")]


@pytest.mark.filterwarnings("ignore")
def test_an_engine_warning_in_a_multiphysics_run_is_at_its_physics(tmp_path, monkeypatch):
    from simcase import thermal_regions
    warning_before(monkeypatch, thermal_regions, "run_region_thermal", [NewEngineWarning("from the heat solve")])
    tree = heated_slab(h=0.1)
    got, summary = strict_run(tree, tmp_path / "plain", "--strict")
    assert got == 3 and [(d["code"], d["path"]) for d in warnings_in(summary)] == [("W-ENGINE", "physics.heat1")]
    tree["physics"]["heat1"]["accept"] = {"W-ENGINE": {"NewEngineWarning": REASON}}
    assert strict_run(tree, tmp_path / "accepted", "--strict")[0] == 0


def test_accepting_one_engine_warning_accepts_no_other():
    """W-ENGINE covers any warning of any library, so its accept names each one, by its class or a part of its text."""
    from simcase.engine_warnings import collecting
    tree = film_document()
    entry(tree)["accept"] = {"W-ENGINE": {"NewEngineWarning": "known", "colour map": "a picture"}}
    for part in ("colour map", "UserWarning", "RuntimeWarning", ""):                     # too short, or any warning at all
        entry(tree)["accept"]["W-ENGINE"] = {part: REASON}
        assert ("E-VALUE-FORM", "physics.f.accept.W-ENGINE") in refusals(tree), part
    for whole in (REASON, {}, {"NewEngineWarning": " "}, ["NewEngineWarning"]):
        entry(tree)["accept"]["W-ENGINE"] = whole
        assert ("E-VALUE-FORM", "physics.f.accept.W-ENGINE") in refusals(tree), whole
    entry(tree)["accept"]["W-ENGINE"] = {"NewEngineWarning": "known", "the colour map": "a picture"}
    doc = Document.from_dict(tree)
    texts = [NewEngineWarning("nobody knows this one"), UserWarning("the colour map is missing"),
             UserWarning("the result is wrong by 40 %"), RuntimeWarning("invalid value encountered in divide"),
             UserWarning("NewEngineWarning in a text")]
    with pytest.warns(Warning), collecting(doc):
        for text in texts:
            warnings.warn(text, stacklevel=1)
    assert [d.acknowledged for d in doc.diagnostics if d.code == "W-ENGINE"] == ["known", "a picture", None, None, None]


@pytest.mark.parametrize("code", ["W-ENGINE", "W-BUOYANT-ENGINE", "W-FRAME-ENGINE", "W-LAMINATE-ENGINE", "W-MHD-ENGINE", "W-MOVING-ENGINE", "W-PHASE-FIELD-ENGINE", "W-RADIATION-ENGINE"])
def test_every_general_code_of_an_engine_is_accepted_warning_by_warning(code):
    from physmat.units import DIAGNOSTIC_CODES, Diagnostic
    from simcase.diagnostics import DiagnosticList, is_engine_code
    assert is_engine_code(code) and {c for c in DIAGNOSTIC_CODES if c.endswith("-ENGINE")} == {
        "W-ENGINE", "W-BUOYANT-ENGINE", "W-FRAME-ENGINE", "W-LAMINATE-ENGINE", "W-MHD-ENGINE", "W-MOVING-ENGINE",
        "W-PHASE-FIELD-ENGINE", "W-RADIATION-ENGINE"}
    tree = film_document()
    for whole in (REASON, {"UserWarning": REASON}, {"too short": REASON}, {}):
        entry(tree)["accept"] = {code: whole}
        assert ("E-VALUE-FORM", f"physics.f.accept.{code}") in refusals(tree), whole
    found = DiagnosticList()
    found.accepts = {code: {"NewEngineWarning": "by class", "the wall is thin": "by text"}}
    for text in ("NewEngineWarning: anything", "UserWarning: the wall is thin", "near x = 0: the wall is thin", "UserWarning: another thing"):
        found.append(Diagnostic(code, "physics.f", text))
    assert [d.acknowledged for d in found] == ["by class", "by text", "by text", None]


def test_an_accepted_engine_text_of_a_kind_leaves_the_others_open(monkeypatch):
    """The liquid-metal kind end to end: its engine gives two warnings without a code, and one is accepted."""
    from galerkin import mhd as engine
    tree = mhd.changed(mhd.BRAKE, mhd.COARSE)
    entry(tree)["accept"] = {"W-MHD-ENGINE": {"a known kind of trouble": REASON}}
    solve = engine.solve_mhd_flow

    def noisy(*args, **kw):
        warnings.warn("a known kind of trouble", stacklevel=2)
        warnings.warn("a new kind of trouble", stacklevel=2)
        return solve(*args, **kw)
    monkeypatch.setattr(engine, "solve_mhd_flow", noisy)
    found = simcase.run(Document.from_dict(tree), verbose=False).doc.diagnostics
    assert {d.message: d.acknowledged for d in found if d.code == "W-MHD-ENGINE"} == {
        "a known kind of trouble": REASON, "a new kind of trouble": None}


def refusals(tree):
    with pytest.raises(DocumentError) as error:
        Document.from_dict(copy.deepcopy(tree))
    return [(d.code, d.path) for d in error.value.diagnostics]


def test_a_warning_is_not_dropped_for_words_said_elsewhere():
    """Only the same words, from the same run and still open, count as said."""
    from physmat.units import Diagnostic
    from simcase.engine_warnings import collecting
    tree = film_document()
    entry(tree)["accept"] = {"W-RESOLUTION": REASON}
    doc = Document.from_dict(tree)
    doc.diagnostics.append(Diagnostic("W-THIN-FILM", "physics.f", "said before the run"))
    with pytest.warns(UserWarning), collecting(doc):
        doc.diagnostics.append(Diagnostic("I-DEFAULT-BOUNDARY", "physics.f", "note: in an info"))
        doc.diagnostics.append(Diagnostic("W-RESOLUTION", "mesh", "in an accepted one"))
        doc.diagnostics.append(Diagnostic("W-THIN-FILM", "physics.f", "a longer text: open words, and more"))
        doc.diagnostics.append(Diagnostic("W-THIN-FILM", "physics.f", "code: said by the kind"))
        for text in ("said before the run", "in an info", "in an accepted one", "open words", "said by the kind"):
            warnings.warn(text, stacklevel=1)
    assert [d.message for d in doc.diagnostics if d.code == "W-ENGINE"] == [
        f"UserWarning: {text}" for text in ("said before the run", "in an info", "in an accepted one", "open words")]


def heat_document(**more):
    tree = copy.deepcopy(examples.EXAMPLES["thermal_slab"])
    tree.update(more)
    return tree


@pytest.mark.filterwarnings("ignore")
def test_a_korean_name_on_a_picture_is_no_warning_of_the_run(tmp_path):
    """matplotlib has no such letters in its font and says so at its caller's line: about the picture, not the result."""
    tree = {**copy.deepcopy(examples.SLAB_TE_CHECK), "name": "온도 판"}
    tree["results"] = {**tree.get("results", {}), "plots": True}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        got, summary = strict_run(tree, tmp_path / "plain", "--strict")
    assert (tmp_path / "plain" / "out" / "results.png").is_file()
    assert any("Glyph" in str(w.message) for w in caught)                                # else this shows nothing
    assert got == 0 and warnings_in(summary) == []


@pytest.mark.parametrize("name", ["conjugate_block_duct3d", "shell_ply_discount_panel"])
def test_the_examples_that_warn_say_why_they_accept_it(name, tmp_path):
    """The warnings are real findings of a mesh kept small; the accept gives their size."""
    got, summary = strict_run(copy.deepcopy(examples.EXAMPLES[name]), tmp_path / "run", "--strict")
    assert got == 0 and all("%" in d["acknowledged"] or "3.4 thicknesses" in d["acknowledged"] for d in warnings_in(summary))


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore")
def test_a_warning_raised_while_saving_is_in_the_summary(tmp_path, monkeypatch, capsys):
    from simcase import thermal
    save = thermal.ThermalRunResult.save

    def warned(self, out):
        warnings.warn(NewEngineWarning("found while saving"), stacklevel=2)
        return save(self, out)
    monkeypatch.setattr(thermal.ThermalRunResult, "save", warned)
    plain = strict_run(heat_document(), tmp_path / "quiet")[1]
    got, summary = strict_run(heat_document(), tmp_path / "plain", "--strict")
    assert got == 3 and "W-ENGINE" in capsys.readouterr().err
    assert [d["message"] for d in warnings_in(summary)] == ["NewEngineWarning: found while saving"]
    assert {k for k in summary} == {k for k in plain}


@pytest.mark.filterwarnings("ignore")
def test_a_length_scale_in_the_wrong_unit_has_its_code(tmp_path):
    tree = fracture.resolution_bar(0.3, 0.3)
    entry(tree)["length_scale"] = "60 mm"                                               # a bar of 2 mm
    got, summary = strict_run(tree, tmp_path / "plain", "--strict")
    assert got == 3 and [d["code"] for d in warnings_in(summary)] == ["W-LENGTH-SCALE"]


def test_no_machine_document_turns_its_rotor_by_unequal_steps():
    """A document has one speed, whole pitches and even times, so the engine's RotorStepWarning cannot come up in a
    run; its code stands ready for a release that takes more."""
    from galerkin.rotating_machine import RotorStepWarning
    from simcase import run
    from simcase.engine_warnings import collecting
    tree = machine.scaled(machine.example("machine_slotless_4pole"), 96)
    pitch_time = 2 * math.pi / 96 / (50 * math.pi)
    for steps, why in (((0, 1, 2, 5, 6, 7), "uniformly spaced"), ((0, 1.5, 3, 4.5), "whole pitch")):
        tree["study"]["time"] = {"unit": "s", "values": [k * pitch_time for k in steps]}
        with pytest.raises(DocumentError, match=why):
            run(Document.from_dict(tree), verbose=False)
    doc = Document.from_dict(film_document())
    with pytest.warns(RotorStepWarning), collecting(doc):
        warnings.warn("by 1, 3 and 1 pitches", RotorStepWarning, stacklevel=1)
    assert [d.code for d in doc.diagnostics.warnings] == ["W-ROTOR-STEP"]


@pytest.mark.filterwarnings("ignore")
def test_a_wavelength_at_a_cutoff_of_the_box(tmp_path, monkeypatch):
    """The cutoffs of the meshed box are read off the engine's own matrices, and the wavelength is then put on one."""
    from galerkin import _waveguide_kernels as kernels
    from scipy.sparse.linalg import eigsh
    tree = copy.deepcopy(examples.EXAMPLES["vector_slab"])
    seen, distance = [], kernels._cutoff_distance
    with monkeypatch.context() as patch:
        patch.setattr(kernels, "_cutoff_distance", lambda *a: seen.append(a) or distance(*a))
        got, summary = strict_run(tree, tmp_path / "off", "--strict")
    assert got == 0 and warnings_in(summary) == []
    nodal, _factors, mass = seen[0]                                                   # K - k0^2 M and k0^2 M
    away = float(eigsh(nodal.real, 1, mass.real, sigma=0.0)[0][0])                         # of the nearest cutoff, in k0^2
    entry(tree)["vacuum_wavelength"] = f"{1.55 / math.sqrt(1 + away)!r} um"
    got, summary = strict_run(tree, tmp_path / "on", "--strict")
    assert got == 3 and [d["code"] for d in warnings_in(summary)] == ["W-STATIC-MODES"]
    entry(tree)["accept"] = {"W-STATIC-MODES": REASON}
    assert strict_run(tree, tmp_path / "accepted", "--strict")[0] == 0


def test_every_engine_warning_class_a_run_can_reach_is_mapped():
    """Each warning class of galerkin has a code, or is here with the reason that no document run raises it."""
    from simcase.engine_warnings import CODES
    # two classes are named EnergyBalanceWarning: CODES holds the transient fluid-structure one (W-FSI-ENERGY); the
    # explicit dynamics kind catches its own and gives it W-EXPLICIT-ENERGY-BALANCE before CODES is asked
    elsewhere = {
        "AreaChangeWarning": "two-phase flow: no document type",
        "AbsorbingLayerWarning": "maxwell3d's absorbing layer: no document type",
        "AcousticDispersionWarning": "acoustics3d documents: W-ENGINE",
        "AxialConductionWarning": "the kind gives it its own code, W-MHD-AXIAL-CONDUCTION",
        "AcousticSampleWarning": "acoustics3d.solve_acoustic_sample_3d: no document type",
        "CellsAcrossWarning": "the kind gives it its own code, W-CELLS-ACROSS",
        "CircuitChatterWarning": "circuit_eddy_current: no document type",
        "CircuitStepWarning": "circuit_eddy_current: no document type",
        "CoarseContactWarning": "the kind gives it its own code, W-CONTACT-COARSE",
        "ContactRotationWarning": "the kind gives it its own code, W-CONTACT-ROTATION",
        "ConjugateHeat3DResolutionWarning": "the kind gives it its own codes, for the cell Peclet number and W-TEMPERATURE-OUTSIDE-DATA",
        "ConjugateHeatResolutionWarning": "as ConjugateHeat3DResolutionWarning",
        "ConductorPotentialWarning": "3D transient eddy current documents: W-ENGINE",
        "ContactPressureWarning": "the kind gives it its own code, W-CONTACT-PRESSURE",
        "ContactStepEquilibriumWarning": "contact at finite strain in 2D: no document type",
        "ContactStepHalvingWarning": "as ContactStepEquilibriumWarning",
        "ContactStabilityWarning": "as ContactStepEquilibriumWarning",
        "CrackBandExperimentalWarning": "the kind gives it its own code, W-LAMINATE-DAMAGE-EXPERIMENTAL",
        "CreepLayerWarning": "creep in 3D: no document type",
        "CreepStrainWarning": "creep in 3D: no document type",
        "CurvedContactWarning": "the kind gives it its own code, W-CONTACT-P1-CURVED",
        "CoarseThinPlateWarning": "the kind gives it its own code, W-P2-THIN-PLATE",
        "DegenerateModeWarning": "mode derivatives: no document asks for them; W-ENGINE if one does",
        "EdgeCrossingWarning": "contact between deformable bodies in explicit dynamics: no document type",
        "ElastohydrodynamicWarning": "the kind gives it one of its codes by its topic",
        "EnclosureBalanceWarning": "the kind gives it its own code, W-ENCLOSURE-BALANCE",
        "FewStepsWarning": "the kind gives it its own code, W-FEW-TIME-STEPS",
        "FramePlasticInteractionWarning": "plastic hinges in 3D frames: no document type",
        "FramePlasticSpanWarning": "as FramePlasticInteractionWarning",
        "HeatingSamplingWarning": "heating that changes along a duct: a document has no callbacks",
        "FsiMeshWarning": "the kind gives it its own codes, W-FSI-SOLID-CELLS and W-FSI-FLUID-CELLS",
        "HexDistortionWarning": "a document's hexahedra are boxes along x, y and z, never distorted",
        "InflowFluxPecletWarning": "species transport in 3D: no document type",
        "LargeStaticDeformationWarning": "the kind gives it its own code, W-LARGE-STATIC-DEFORMATION",
        "LinearCrackElementsWarning": "mechanics.crack3d always solves on ten-node tetrahedra",
        "LinearTetrahedraLockingWarning": "the kind gives it its own code, W-P1-LOCKING",
        "LithiumIonInputWarning": "lithium-ion cells: no document type",
        "VoltageStepWarning": "as LithiumIonInputWarning",
        "MhdFactorizationWarning": "the kind gives it its own code",
        "MhdLayerWarning": "the kind gives it its own codes, W-MHD-HARTMANN-LAYER and W-MHD-SIDE-LAYER",
        "MhdSizeWarning": "as MhdFactorizationWarning",
        "MhdSteadyStatesWarning": "liquid-metal documents: W-MHD-ENGINE",
        "MhdWallWarning": "the kind gives it its own code, W-MHD-WALL",
        "MissedContactWarning": "the kind gives it its own code, W-CONTACT-MISSED",
        "MissingInitialConcentrationWarning": "the kind refuses such a document (E-KEY-MISSING)",
        "MovingConductorBoundaryWarning": "the kind gives it one of its codes by its text, W-MOVING-ENGINE if none fits",
        "MovingConductorPecletWarning": "the kind gives it its own code, W-MOVING-PECLET",
        "NearCriticalHeatingWarning": "the kind gives it its own code, W-MHD-NEAR-CRITICAL",
        "NoEffectWarning": "the kinds give it their own code, W-NO-EFFECT",
        "NoLoadWarning": "the kind refuses such a document (E-KEY-MISSING)",
        "OwnHeatWarning": "the kind gives it its own code, W-MHD-OWN-HEAT",
        "PairResolutionWarning": "as EdgeCrossingWarning",
        "ParticipatingRadiationWarning": "the kind gives it one of four codes by its topic",
        "PhaseChange3DBoundWarning": "the kind gives it its own code, W-PHASE-BOUNDS",
        "PerforatedPlateWarning": "the kinds give it their own codes, W-PERFORATED-PLATE-RANGE and -RIM",
        "PhaseFieldBandLockingWarning": "the phase-field kinds give it their own code, W-BAND-LOCKING",
        "PhaseFieldCrackClosureWarning": "the phase-field kinds give it their own code, W-CRACK-CLOSING",
        "PhaseFieldLoadStepWarning": "the phase-field kinds give it their own code, W-LOAD-STEP",
        "PhaseFieldLargePlasticStrainWarning": "galerkin.phase_field_ductile2d: no document type",
        "OpenBalanceWarning": "transient flow documents: W-ENGINE",
        "PhaseFieldStrengthWarning": "the 3D phase-field kind gives it its own code, W-STRENGTH",
        "PorousMaterialWarning": "the kinds give it their own codes, W-POROUS-RANGE, -MESH and -FRAME",
        "PortCutOnWarning": "acoustic_ports: no document type",
        "RadialMeshWarning": "as LithiumIonInputWarning",
        "RansExperimentalWarning": "rans: no document type",
        "RansInflowWarning": "rans: no document type",
        "RansResolutionWarning": "rans: no document type",
        "ResolutionWarning": "the base of the two conjugate heat classes, never raised itself",
        "SampleResolutionWarning": "layered absorbers without a mesh: no document type",
        "ShellPathWarning": "large-deflection shell documents: W-ENGINE",
        "RoundSurfaceWarning": "the readers of mesh files: no document takes one",
        "StateSpaceRangeWarning": "responses of a state-space model in Python: no document asks for them",
        "SubmodelCutWarning": "submodels: no document type",
        "SubmodelLoadWarning": "as SubmodelCutWarning",
        "SymmetricOnlyWarning": "the kind refuses such a document (E-MHD-CRITICAL-HEATING)",
        "TurbulentHeatExperimentalWarning": "turbulent_heat: no document type",
        "TurbulentHeatPrandtlWarning": "as TurbulentHeatExperimentalWarning",
        "TurbulentHeatResolutionWarning": "as TurbulentHeatExperimentalWarning",
        "UndeclaredContactWarning": "as EdgeCrossingWarning",
        "UnjudgedMotionWarning": "the kind gives it its own code, W-ACTUATION-UNJUDGED-MOTION",
        "ViscoelasticLayerWarning": "viscoelasticity in 3D: no document type",
        "WavelengthWarning": "the kind gives it its own code, W-WAVELENGTH-MESH"}
    source = Path(galerkin.__file__).parent
    classes = {name for path in source.rglob("*.py")
               for name in re.findall(r"^class (\w+Warning)\(", path.read_text(encoding="utf-8"), re.M)}
    assert classes == set(CODES) | set(elsewhere)
    assert not set(CODES) & set(elsewhere)


def test_a_notice_to_programmers_is_no_warning_of_the_run():
    from simcase.engine_warnings import collecting
    doc = Document.from_dict(film_document())
    before = len(doc.diagnostics)
    with pytest.warns(DeprecationWarning), collecting(doc):
        warnings.warn("an old name", DeprecationWarning, stacklevel=1)
    assert len(doc.diagnostics) == before


# ----------------------------------------------------------------------------- a place to accept every value

def test_a_vector_takes_accept_as_a_whole(tmp_path):
    tree = buoyant_document()
    weak = ["0 m/s^2", "-0.01 m/s^2"]
    for value in (weak, {"unit": "m/s^2", "values": [0, -0.01]}):
        entry(tree)["gravitational_acceleration"] = value
        found = unacknowledged_warnings(Document.from_dict(copy.deepcopy(tree)).diagnostics)
        assert [d.code for d in found] == ["W-MAGNITUDE"]
        entry(tree)["gravitational_acceleration"] = {"value": value, "accept": {"W-MAGNITUDE": "nearly weightless"}}
        doc = Document.from_dict(copy.deepcopy(tree))
        assert unacknowledged_warnings(doc.diagnostics) == []
        assert doc.si["physics"]["convection"]["gravitational_acceleration"] == [0.0, -0.01]
    entry(tree)["accept"] = {"W-NON-BOUSSINESQ": REASON}
    assert strict_run(tree, tmp_path / "run", "--strict")[0] == 0


def test_a_component_object_takes_accept_as_a_whole():
    tree = contact_document()
    plain = Document.from_dict(copy.deepcopy(tree)).si["physics"]["indent"]["prescribed_displacement"]
    held = entry(tree)["prescribed_displacement"]["bottom"]
    entry(tree)["prescribed_displacement"]["bottom"] = {"value": held, "accept": {"W-MAGNITUDE": REASON}}
    assert Document.from_dict(tree).si["physics"]["indent"]["prescribed_displacement"] == plain


def test_every_quantity_slot_takes_an_accept():
    slots = json.loads(resources.files("simcase").joinpath("slot_table.json").read_text(encoding="utf-8"))["slots"]
    assert not [e["pattern"] for e in slots if e["kind"] in ("quantity", "material_property") and "AV" not in e["forms"]]


# ----------------------------------------------------------------------------- optimize and uncertainty

def spec_file(folder, command, tree):
    folder.mkdir()
    (folder / "model.json").write_text(json.dumps(tree), encoding="utf-8")
    pressure = "physics.f.absolute_pressure"
    spec = {"optimize": {"variables": [{"name": "p", "path": pressure, "lower": "0.9 bar", "upper": "1.1 bar"}],
                         "objective": {"result": "film_stiffness", "goal": "maximize"}, "method": "Nelder-Mead",
                         "tolerance": 0.5},
            "uncertainty": {"inputs": [{"name": "p", "path": pressure,
                                        "distribution": {"type": "uniform", "lower": "0.9 bar", "upper": "1.1 bar"}}],
                            "outputs": [{"name": "k", "result": "film_stiffness"}],
                            "design": {"method": "sobol", "samples": 2, "replicates": 2, "seed": 1}}}[command]
    path = folder / "spec.json"
    path.write_text(json.dumps({"model": "model.json", **spec}), encoding="utf-8")
    return str(path)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("command", ["optimize", "uncertainty"])
def test_optimize_and_uncertainty_follow_the_rule_over_their_runs(command, tmp_path, capsys):
    kept = {"optimize": "optimization.json", "uncertainty": "uncertainty.json"}[command]
    plain = spec_file(tmp_path / "plain", command, film_document())
    assert main([command, plain, "-o", str(tmp_path / "a")]) == 0
    assert "W-THIN-FILM (unacknowledged) in" in capsys.readouterr().out
    assert main([command, plain, "--strict", "-o", str(tmp_path / "b")]) == 3
    assert "W-THIN-FILM" in capsys.readouterr().err
    assert '"warnings"' in (tmp_path / "b" / kept).read_text(encoding="utf-8")
    tree = film_document()
    entry(tree)["accept"] = {"W-THIN-FILM": REASON}
    accepted = spec_file(tmp_path / "accepted", command, tree)
    assert main([command, accepted, "--strict", "-o", str(tmp_path / "c")]) == 0
    assert '"warnings"' not in (tmp_path / "c" / kept).read_text(encoding="utf-8")
    # a model with a warning of its own: nothing is run
    entry(tree)["absolute_pressure"] = "1e13 Pa"
    refused = spec_file(tmp_path / "refused", command, tree)
    capsys.readouterr()
    assert main([command, refused, "--strict", "-o", str(tmp_path / "d")]) == 3
    assert "nothing was run" in capsys.readouterr().err and not (tmp_path / "d").exists()


@pytest.mark.filterwarnings("ignore")
def test_resumed_samples_keep_their_warnings(tmp_path, capsys):
    path, out = spec_file(tmp_path / "plain", "uncertainty", film_document()), str(tmp_path / "out")
    assert main(["uncertainty", path, "--strict", "-o", out]) == 3
    assert main(["uncertainty", path, "--strict", "-o", out, "--resume"]) == 3          # every sample is a kept one


# ---------------------------------------------------------------- a stage that starts a new list of diagnostics

def _narrow_duct(accept):
    """One square of elements across a duct: too few cells, and an inlet that cannot carry its flow beside the walls."""
    wall = ["0 m/s", "0 m/s", "0 m/s"]
    layers = [{"name": "water", "thickness": 2, "material": "water"}]
    duct = {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
            "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 2},
            "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": layers}]}
    entry = {"type": "flow.stokes3d", "prescribed_velocity": {
        **dict.fromkeys(("left", "right", "bottom", "top"), wall), "z0": ["0 m/s", "0 m/s", "1 mm/s"]}}
    if accept:
        entry["accept"] = accept
    return {"openphysics": "0.3", "name": "duct", "geometry": {"version": 1, "components": {"duct": duct}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s"}}, "physics": {"flow": entry},
            "mesh": {"element_size": "2 mm"}}


def test_a_3d_flow_run_hears_accept(tmp_path, capsys):
    """Its look at the cells across starts a new list of diagnostics."""
    codes = {"W-CELLS-ACROSS", "W-PRESCRIBED-FLOW"}
    for name, accept, status in (("plain", {}, 3), ("accepted", dict.fromkeys(codes, "a coarse first look"), 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(_narrow_duct(accept)), encoding="utf-8")
        assert main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / name)]) == status
        found = json.loads((tmp_path / name / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
        found = [d for d in found if d["severity"] == "warning"]
        assert {d["code"] for d in found} == codes and {d.get("acknowledged") for d in found} == {accept.get("W-CELLS-ACROSS")}


def test_a_second_run_of_a_document_hears_accept():
    doc = Document.from_dict(_narrow_duct({"W-CELLS-ACROSS": "known", "W-PRESCRIBED-FLOW": "known"}))
    for _ in range(2):
        found = [d for d in simcase.run(doc, verbose=False).doc.diagnostics if d.severity == "warning"]
        assert len(found) == 2 and all(d.acknowledged == "known" for d in found)


def test_forgetting_a_code_keeps_what_the_entry_accepts():
    from physmat.units import Diagnostic

    from simcase.diagnostics import forget
    doc = Document.from_dict(_narrow_duct({"W-CELLS-ACROSS": "known"}))
    warning = Diagnostic("W-CELLS-ACROSS", "mesh.element_size", "too few")
    doc.diagnostics.append(warning)
    forget(doc, "W-CELLS-ACROSS")
    assert not doc.diagnostics.warnings
    doc.diagnostics.append(warning)
    assert [d.acknowledged for d in doc.diagnostics.warnings] == ["known"]


# ---------------------------------------------------------------- an accept that does not reach the warning it names

def _outside_shape():
    tree = copy.deepcopy(examples.EXAMPLES["soi_strip"])
    tree["geometry"]["shapes"].append(
        {"name": "far", "type": "rect", "x": 10.0, "y": 10.0, "w": 1.0, "h": 1.0, "material": "physmat:Si"})
    return tree


def _unheard(diagnostics):
    return {d["path"]: d["message"] for d in diagnostics if d["code"] == "I-ACCEPT-UNUSED"}


def test_an_accept_on_the_geometry_for_a_warning_of_the_mesh_is_reported(tmp_path, capsys):
    tree = _outside_shape()
    (name, only), = tree["physics"].items()
    accept = {"W-SHAPE-DROPPED": "a shape outside on purpose"}
    path = tmp_path / "model.json"

    def strict():
        path.write_text(json.dumps(tree), encoding="utf-8")
        status = main(["run", str(path), "--strict", "-o", str(tmp_path / "out")])
        summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
        return status, _unheard(summary["diagnostics"]), capsys.readouterr().out
    tree["geometry"]["accept"] = accept
    status, notes, printed = strict()
    assert status == 3 and list(notes) == ["geometry.accept.W-SHAPE-DROPPED"]
    assert f"physics.{name}.accept" in notes["geometry.accept.W-SHAPE-DROPPED"]
    assert printed.count("geometry.accept.W-SHAPE-DROPPED") == 1
    del tree["geometry"]["accept"]
    only["accept"] = accept
    assert strict()[:2] == (0, {})


def test_an_accept_in_the_entry_for_a_value_is_reported_when_the_document_is_read():
    tree = film_document()
    entry(tree)["absolute_pressure"] = "1e13 Pa"
    entry(tree)["accept"] = {"W-MAGNITUDE": REASON}
    (name,) = tree["physics"]
    notes = lambda: _unheard(d.as_dict() for d in Document.from_dict(copy.deepcopy(tree)).diagnostics)
    assert list(notes()) == [f"physics.{name}.accept.W-MAGNITUDE"]
    assert f"physics.{name}.absolute_pressure" in notes()[f"physics.{name}.accept.W-MAGNITUDE"]
    entry(tree)["absolute_pressure"] = {"value": "1e13 Pa", "accept": {"W-MAGNITUDE": REASON}}
    del entry(tree)["accept"]
    assert notes() == {}


def test_an_accept_for_a_warning_that_does_not_come_up_is_left_alone():
    tree = _narrow_duct({"W-CELLS-ACROSS": "known", "W-PRESCRIBED-FLOW": "known", "W-LAMINAR-LIMIT": "for a faster run"})
    assert not _unheard(d.as_dict() for d in simcase.run(Document.from_dict(tree), verbose=False).doc.diagnostics)


def test_an_accept_beside_a_value_is_not_reported_for_a_warning_about_another_value():
    tree = copy.deepcopy(examples.EXAMPLES["transient_thermal_boundary"])
    material = entry(tree)
    material["volumetric_heat_capacity"] = {"value": "3.6e6 J/(m^3 K)", "accept": {"W-MAGNITUDE": "measured"}}
    material["thermal_conductivity"] = "1e9 W/(m K)"
    found = Document.from_dict(tree).diagnostics
    assert [d.acknowledged for d in found if d.code == "W-MAGNITUDE"] == [None]
    assert not _unheard(d.as_dict() for d in found)


def test_with_several_physics_the_note_names_the_entry_that_raised_the_warning():
    from types import SimpleNamespace

    from physmat.units import Diagnostic

    from simcase.diagnostics import note_unused_accepts
    doc = SimpleNamespace(_resolution=SimpleNamespace(accepts={"physics.heat": {"W-P1-LOCKING": "thick"}}),
                          data={"physics": {"heat": {}, "structure": {}}})
    for path in ("physics.structure.element_order", "mesh.element_size"):
        doc.diagnostics = DiagnosticList([Diagnostic("W-P1-LOCKING", path, "locks")])
        note_unused_accepts(doc)
        (said,) = _unheard(d.as_dict() for d in doc.diagnostics).values()
        assert "physics.structure.accept" in said and "physics.heat.accept" not in said


def test_a_document_changed_after_it_was_read_keeps_the_readers_warnings_open():
    tree = film_document()
    entry(tree)["accept"] = {"W-MAGNITUDE": REASON}
    doc = Document.from_dict(tree)
    entry(doc.data)["absolute_pressure"] = "1e13 Pa"
    doc.validate()
    assert [d.acknowledged for d in doc.diagnostics if d.code == "W-MAGNITUDE"] == [None]
    assert len(_unheard(d.as_dict() for d in doc.diagnostics)) == 1


def test_an_accept_on_a_component_for_a_warning_about_the_mesh_size_is_reported():
    tree = _narrow_duct({"W-PRESCRIBED-FLOW": "known"})
    tree["geometry"]["components"]["duct"]["accept"] = {"W-CELLS-ACROSS": "a coarse first look"}
    notes = _unheard(d.as_dict() for d in simcase.run(Document.from_dict(tree), verbose=False).doc.diagnostics)
    assert list(notes) == ["geometry.components.duct.accept.W-CELLS-ACROSS"] and "physics.flow.accept" in notes[list(notes)[0]]


def test_the_locking_advice_of_a_dynamics_document_names_its_own_key():
    """The engine advises its quadratic mesh class, which a document reaches by element_order. The check of the mesh and the
    engine's own of the solution give one warning, in the words of a document."""
    data = copy.deepcopy(examples.RESPONSE_SPECTRUM_CANTILEVER)
    (physics,) = data["physics"].values()
    physics.pop("element_order", None)
    physics.pop("accept", None)
    result = simcase.run(Document.from_dict(data))
    told, = [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert told.path == "mesh.element_size" and told.message.count("use element_order 2") == 1 and "Mesh3D" not in told.message
    assert "stress jumps" in told.message
