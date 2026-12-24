# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``'s solute block (galerkin.richards_solute): SK1, SK2, SK4, SK5, SK7, SK9, SK10 and the
concentration-table step-peak rule of the solute registration (amendments 1-3)."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from galerkin.richards import VanGenuchtenMualem
from galerkin.richards_solute import Solute, solve_richards_solute
from simcase import Document, examples, run
from simcase.diagnostics import DocumentError
from simcase.richards2d import richards2d_mesh

ROOT = Path(__file__).resolve().parents[2]
EXAMPLE = ROOT / "examples" / "simcase" / "richards_column_salt.json"
DAY = 86400.0


def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def short(doc=None, hours=24):
    """The example over its first ``hours`` (rain only)."""
    d = copy.deepcopy(example() if doc is None else doc)
    d["study"]["time"] = {"unit": "h", "values": list(range(0, hours + 1, 3))}
    d["mesh"]["subdivision_count"] = [2, 40]
    return d


def entry(d):
    return d["physics"]["column"]


def codes(result):
    return {(x.code, x.path) for x in result.doc.diagnostics}


class Table:
    """A piecewise-linear table held at both ends, with its exact integral (written here, not the kind's)."""

    def __init__(self, t, v):
        self.t, self.v = np.asarray(t, float), np.asarray(v, float)

    def area(self, a, b):
        knots = np.unique(np.concatenate([[a, b], self.t[(self.t > a) & (self.t < b)]]))
        vals = np.interp(knots, self.t, self.v)
        return float(np.sum(0.5 * (vals[1:] + vals[:-1]) * np.diff(knots)))


class Potential:
    def __init__(self, rain, evaporation):
        self.rain, self.evaporation = rain, evaporation

    def integral(self, points, normals, t0, t1):
        e = 0.0 if self.evaporation is None else self.evaporation.area(t0, t1)
        return np.full(len(points), self.rain.area(t0, t1) - e)


def test_the_example_is_listed_and_equal_to_its_file():
    assert examples.EXAMPLES["richards_column_salt"] == example()


def test_sk1_sk4_the_example_against_a_hand_written_engine_call():
    d = short(hours=72)
    r = run(Document.from_dict(d), verbose=False)
    mesh, _materials, _s = richards2d_mesh(Document.from_dict(d))
    rain = Table(np.array([0, 2, 2.125]) * DAY, np.array([10, 10, 0]) * 1e-3 / DAY)
    evap = Table(np.array([0, 2.125, 2.25]) * DAY, np.array([0, 0, 3]) * 1e-3 / DAY)
    from galerkin.richards import AtmosphericBoundary
    soil = VanGenuchtenMualem(residual_water_content=0.102, saturated_water_content=0.368, van_genuchten_alpha=3.35,
                              van_genuchten_exponent=2.0, pore_connectivity=0.5, saturated_hydraulic_conductivity=9.22e-5)
    hand = solve_richards_solute(
        mesh, solutes=(Solute(name="salt", diffusion_coefficient=2e-9, longitudinal_dispersivity=0.05,
                              transverse_dispersivity=0.005),),
        initial_concentration={"salt": 2.0}, inflow_concentration={"top": {"salt": 0.0}, "bottom": {"salt": 1.0}},
        atmospheric_rain={"top": Potential(rain, None)}, soil=soil, gravity_direction=(0.0, -1.0),
        time=np.arange(0, 25) * 3 * 3600.0, initial_pressure_head=-np.asarray(mesh.nodes)[:, 1],
        prescribed_pressure_head={"bottom": 0.0},
        atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=Potential(rain, evap))})
    c = np.asarray(r.solute.concentration["salt"])
    assert np.max(np.abs(c - np.asarray(hand.concentration["salt"]))) <= 1e-12 * np.max(np.abs(c))
    s = r.summary()["solute"]["species"]["salt"]
    assert s["stored_species_amount"]["values"] == [float(v) for v in r.solute.stored_species_per_depth["salt"]]
    assert s["cumulative_relative_species_balance"]["value"] <= 1e-11
    assert max(abs(v) for v in s["relative_species_balance"]["values"]) <= 1e-11
    saved = r.arrays()["concentration"]
    assert saved.shape == (c.shape[0], 1, c.shape[1]) and np.array_equal(saved[:, 0], c)
    assert r.field_specs()["concentration"]["components"] == ["salt"]
    assert s["molecular_diffusion"] == "Millington-Quirk"


def test_sk2_units_give_identical_bytes():
    a = short()
    b = short()
    sp = entry(b)["solute"]["species"]["salt"]
    sp["longitudinal_dispersivity"], sp["transverse_dispersivity"] = "50 mm", "0.5 cm"
    entry(b)["solute"]["initial_concentration"]["salt"] = "0.002 mmol/cm^3"
    ra, rb = run(Document.from_dict(a), verbose=False), run(Document.from_dict(b), verbose=False)
    assert np.asarray(ra.solute.concentration["salt"]).tobytes() == np.asarray(rb.solute.concentration["salt"]).tobytes()


def refused(d):
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(d), verbose=False)
    return error.value


@pytest.mark.parametrize("change, code, path", [
    (lambda e: e["solute"].update(color=1), "E-KEY-UNKNOWN", "physics.column.solute.color"),
    (lambda e: e["solute"].pop("species"), "E-KEY-MISSING", "physics.column.solute.species"),
    (lambda e: e["solute"]["species"]["salt"].update(longitudinal_dispersivity="-1 cm"), "E-DOMAIN",
     "physics.column.solute.species.salt.longitudinal_dispersivity"),
    (lambda e: e["solute"]["species"]["salt"].update(longitudinal_dispersivity="1 m^2/s"), "E-UNIT-DIMENSION",
     "physics.column.solute.species.salt.longitudinal_dispersivity"),
    (lambda e: e["solute"]["species"]["salt"].update(distribution_coefficient="1 cm^3/g"), "E-KEY-MISSING",
     "physics.column.solute.species"),
    (lambda e: e["solute"]["inflow_concentration"].pop("bottom"), "E-KEY-MISSING",
     "physics.column.solute.inflow_concentration"),
    (lambda e: e["solute"]["inflow_concentration"].update(side={"salt": "1 mol/m^3"}), "E-SELECTION-UNKNOWN",
     "physics.column.solute.inflow_concentration.side"),
    (lambda e: e["solute"]["initial_concentration"].update(other="1 mol/m^3"), "E-SELECTION-UNKNOWN",
     "physics.column.solute.initial_concentration.other"),
    (lambda e: e["solute"].update(prescribed_concentration={"top": {"salt": "1 mol/m^3"}}), "E-CONTRACT",
     "physics.column.solute.prescribed_concentration.top.salt"),
    (lambda e: e["solute"].update(advection="supg"), "E-VALUE-FORM", "physics.column.solute.advection"),
    (lambda e: e["solute"]["species"]["salt"].update(retardation_factor=2), "E-KEY-UNKNOWN",
     "physics.column.solute.species.salt.retardation_factor"),
    (lambda e: e["solute"]["species"]["salt"].update(diffusion_coefficient="0 m^2/s"), "E-DOMAIN",
     "physics.column.solute.species.salt.diffusion_coefficient"),
    # SK10: amount against mass concentrations (amendment 2, A2.4 (12))
    (lambda e: e["solute"]["initial_concentration"].update(salt="1 kg/m^3"), "E-UNIT-DIMENSION",
     "physics.column.solute.initial_concentration.salt"),
    (lambda e: e["solute"]["initial_concentration"].update(salt="1 g/L"), "E-UNIT-UNKNOWN",
     "physics.column.solute.initial_concentration.salt"),
    (lambda e: e.update(bulk_mass_density="1500 mol/m^3"), "E-UNIT-DIMENSION", "physics.column.bulk_mass_density"),
])
def test_sk5_sk10_refusals(change, code, path):
    d = short()
    change(entry(d))
    error = refused(d)
    assert (error.code, error.path) == (code, path), str(error)


def test_sk5_a_steady_study_refuses_the_block():
    d = short()
    d["study"] = {"type": "single"}
    entry(d)["atmospheric_boundary"]["top"] = {"rainfall_rate": "1 mm/day"}
    error = refused(d)
    assert error.path == "physics.column.solute"


def test_sk7_sk9_diagnostics_follow_their_rules_and_a_document_without_the_block_is_unchanged():
    d = short()
    r = run(Document.from_dict(d), verbose=False)
    found = codes(r)
    ratio = max(float(np.max(r.solute.maximum_numerical_dispersion_ratio)),
                float(np.max(r.solute.maximum_transverse_numerical_dispersion_ratio)))
    assert (ratio > 0.22) == (("W-RICHARDS-SOLUTE-DISPERSION", "physics.column.solute") in found)
    sub = int(np.max(r.solute.transport_substeps))
    assert (sub > 1) == (("I-RICHARDS-SOLUTE-SUBSTEPS", "physics.column.solute") in found)
    assert not any(c == "W-RICHARDS-SOLUTE-NEGATIVE" for c, _ in found)
    plain = short()
    entry(plain).pop("solute")
    p = run(Document.from_dict(plain), verbose=False)
    assert "solute" not in p.summary() and not any(k.startswith("concentration_") for k in p.arrays())
    assert np.asarray(p.solved.pressure_head).tobytes() == np.asarray(r.solved.pressure_head).tobytes()
    # an outward inward-flux name carries the solute away: I-RICHARDS-SOLUTE-WITHDRAWAL (answer 3)
    w = short()
    e = entry(w)
    e.pop("atmospheric_boundary")
    e["inward_volumetric_flux"] = {"top": "-0.5 mm/day"}
    e["solute"]["inflow_concentration"].pop("top")
    rw = run(Document.from_dict(w), verbose=False)
    assert ("I-RICHARDS-SOLUTE-WITHDRAWAL", "physics.column.inward_volumetric_flux.top") in codes(rw)


def test_the_step_peak_rule_judges_the_hidden_solute_load():
    d = short()
    e = entry(d)
    e["atmospheric_boundary"]["top"]["rainfall_rate"] = {
        "waveform": "table", "time": {"unit": "h", "values": [0, 1, 2, 24]}, "values": {"unit": "mm/day",
                                                                                     "values": [0, 40, 0, 0]}}
    e["solute"]["inflow_concentration"]["top"]["salt"] = {
        "waveform": "table", "time": {"unit": "h", "values": [0, 1, 2, 24]}, "values": {"unit": "mol/m^3",
                                                                                     "values": [0, 5, 0, 0]}}
    r = run(Document.from_dict(d), verbose=False)
    at = "physics.column.solute.inflow_concentration.top.salt"
    assert ("W-RICHARDS-STEP-PEAK", at) in codes(r)
    e["solute"]["inflow_concentration"]["top"]["salt"] = "5 mol/m^3"        # a constant concentration hides nothing
    r = run(Document.from_dict(d), verbose=False)
    assert ("W-RICHARDS-STEP-PEAK", at) not in codes(r)
