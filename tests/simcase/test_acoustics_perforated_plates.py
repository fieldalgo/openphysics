# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``perforated_plates`` in ``acoustics.thermoviscous2d`` documents: the gates T1 to T10 registered before the code was written.

References: the closed form of a plate before a cavity, mode matching for the lined duct with a facing
(tests/_support/lined_duct_reference.py), the fit of Temiz et al. (2016) written again, and direct engine calls."""
import copy
import json
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "_support"))

from lined_duct_reference import LinedDuct  # noqa: E402
from porous_reference import Foam  # noqa: E402
from thermoviscous_reference import Air  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402
from galerkin.perforated_plates import (PerforatedPlate, computed_sharp_edge_end_mass_factor,  # noqa: E402
                                        computed_sharp_edge_end_resistance_factor, hole_wavelength)
from galerkin.porous_acoustics import JohnsonChampouxAllard  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402
from simcase import Document, examples, run  # noqa: E402
from simcase import _perforated_plates as plates  # noqa: E402
from simcase.diagnostics import DocumentError  # noqa: E402

AIR, FOAM, MM = Air(), Foam(), 1e-3
ZC = AIR.rho * AIR.c
SOUND, TUBE, DUCT = "physics.sound", "geometry.components.tube", "geometry.components.silencer"
PLATE, FACING = f"{SOUND}.perforated_plates.plate", f"{SOUND}.perforated_plates.facing"
SPACING = 0.0022156
KEPT = {}


def edited(tree, changes):
    """A copy of ``tree`` with {dotted path: value}; None removes the key."""
    tree = copy.deepcopy(tree)
    for path, value in changes.items():
        *way, last = path.split(".")
        at = tree
        for key in way:
            at = at[int(key)] if isinstance(at, list) else at.setdefault(key, {})
        if value is None:
            at.pop(last)
        elif isinstance(at, list):
            at[int(last)] = value
        else:
            at[last] = value
    return tree


def absorber(changes=None):
    return edited(examples.EXAMPLES["perforated_absorber"], changes or {})


def lined(changes=None):
    return edited(examples.EXAMPLES["perforated_lined_duct"], changes or {})


def solve(tree):
    return run(Document.from_dict(tree), verbose=False)


def kept(name, make):
    if name not in KEPT:
        KEPT[name] = solve(make())
    return KEPT[name]


def by_hand(d, h, share, **more):
    return PerforatedPlate(hole_diameter=d, plate_thickness=h, open_area_ratio=share, dynamic_viscosity=AIR.eta,
                           end_resistance_factor=computed_sharp_edge_end_resistance_factor,
                           end_mass_factor=computed_sharp_edge_end_mass_factor, **more)


def rows(result):
    return result.summary()["frequencies"]


def in_tube(plate, frequency, front=50 * MM, cavity=50 * MM):
    """(absorption, peak hole velocity per Pa at the driven end, absorbed power per area) by hand."""
    air = AIR.at(frequency=frequency)
    k = air.omega / air.c
    z = plate.transfer_impedance(frequency=frequency, mass_density=air.rho) + 1j * ZC / np.tan(k * cavity)
    r = (z - ZC) / (z + ZC)
    there, here = np.exp(1j * k * front), np.exp(-1j * k * front)                # e^{ikx} + R e^{-ikx}, x = 0 at the plate
    velocity = abs((1 - r) / ZC / (here + r * there)) / plate.open_area_ratio
    return 1 - abs(r) ** 2, velocity


# ---- T1 the document run is the engine call ------------------------------------------------------------------

def engine_call(result, frequency, **arguments):
    """The run's own mesh before the cut: made again from the document."""
    from simcase.acoustics_thermoviscous2d import thermoviscous2d_mesh
    mesh = thermoviscous2d_mesh(result.doc)[0]
    (name,) = result.entry["perforated_plates"]
    clean = Mesh(mesh.nodes, mesh.triangles, {}, {**{k: v for k, v in mesh.boundary_edges.items() if k != name},
                                                  name: mesh.selection_edges[name]}, mesh.regions, mesh.region_names)
    return solve_boundary_layer_acoustics(
        clean, frequency=frequency, **{k: v for k, v in AIR.arguments(True).items() if k != "frequency"},
        prescribed_acoustic_pressure={"left": 1.0}, **arguments)


def test_t1_the_documents_are_direct_engine_calls():
    result = kept("absorber", absorber)
    for j, f in enumerate(result.frequency):
        direct = engine_call(result, f, slip_walls=("bottom", "top", "right"), interior_impedances={"plate": by_hand(3e-4, 5e-4, 0.01)})
        assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[j].tobytes()
    result = kept("lined", lined)
    foam = JohnsonChampouxAllard(**FOAM.arguments(AIR))
    facing = by_hand(5e-4, 5e-4, np.pi / 4 * (5e-4 / SPACING) ** 2, porous_contact=True)
    for j, f in enumerate(result.frequency):
        direct = engine_call(result, f, slip_walls=("bottom", "top", "outer"), specific_acoustic_impedance={"right": 413.31576},
                             porous_regions={"lining": foam}, interior_impedances={"facing": facing})
        assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[j].tobytes()
        assert direct.mesh.nodes.tobytes() == result.mesh.nodes.tobytes()


# ---- T2, T8 a plate before a cavity ---------------------------------------------------------------------------

def test_t2_absorption_and_hole_velocity_against_the_closed_form():
    result = kept("absorber", absorber)
    known = {250: 0.2254, 500: 0.7745, 750: 0.9929, 1000: 0.8221, 1500: 0.4669}
    for row in rows(result):
        f = row["frequency"]["value"]
        a, velocity = in_tube(by_hand(3e-4, 5e-4, 0.01), f)
        got, there = row["sound_absorption_coefficient"]["value"], row["perforated_plates"]["plate"]["hole_particle_velocity"]["value"]
        print(f"{f:g} Hz: {got:.6f} {a:.6f}; {there:.6f} {velocity:.6f} m/s")
        assert got == pytest.approx(a, rel=1e-3) and there == pytest.approx(velocity, rel=1e-3)
        assert a == pytest.approx(known[f], abs=6e-5)


def disc(changes=None):
    return absorber({f"{TUBE}.dimension": "axisymmetric", f"{TUBE}.depth": None, f"{TUBE}.domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 100},
                     f"{TUBE}.features.0": {"name": "cavity", "type": "rect", "x": 0, "y": 50, "w": 20, "h": 50, "material": "air"},
                     f"{SOUND}.prescribed_acoustic_pressure": {"bottom": "1 Pa"}, f"{SOUND}.slip_walls": ["right", "top"],
                     f"{SOUND}.absorption": {"at": "bottom"}, **(changes or {})})


def test_t8_a_round_tube():
    result = kept("disc", disc)
    for row in rows(result):
        f, own = row["frequency"]["value"], row["perforated_plates"]["plate"]
        a, velocity = in_tube(by_hand(3e-4, 5e-4, 0.01), f)
        assert row["sound_absorption_coefficient"]["value"] == pytest.approx(a, rel=1e-3)
        assert own["hole_particle_velocity"]["value"] == pytest.approx(velocity, rel=1e-3)
        lost = np.pi * (20 * MM) ** 2 * 0.5 * own["interior_transfer_impedance"]["re"] * (velocity * 0.01) ** 2
        assert own["interior_impedance_dissipation"]["value"] == pytest.approx(lost, rel=2e-3)


# ---- T3, T7 the facing on the foam ----------------------------------------------------------------------------

@pytest.mark.parametrize("contact", [True, False])
def test_t3_transmission_loss_against_mode_matching(contact):
    result = kept("lined", lined) if contact else kept("apart", lambda: lined({f"{FACING}.porous_contact": False}))
    share = np.pi / 4 * (5e-4 / SPACING) ** 2
    psi = sum(c * np.sqrt(share) ** n for n, c in enumerate((1, -1.40925, 0, 0.33818, 0, 0.06793, -0.02287, 0.03015, -0.01641, 0.01729,
                                                             -0.01248, 0.01205, -0.00985)))
    for f, row in zip(result.frequency, rows(result)):
        air = AIR.at(frequency=f)
        z = by_hand(5e-4, 5e-4, share).transfer_impedance(frequency=f, mass_density=air.rho)
        if contact:
            x = 5e-4 * np.sqrt(air.omega * air.rho / (4 * air.eta))
            z += -1j * air.omega * (FOAM.fluid(air)[0] - air.rho) * 0.425 * psi * 5e-4 / share
            z -= np.hypot(3.458, 12.788 / x) / 2 * np.sqrt(2 * air.eta * air.omega * air.rho) / 2 / share      # that end's friction
        exact, loss = LinedDuct(FOAM, 20 * MM, 25 * MM, 200 * MM, air, plate=z).transmission_loss, row["transmission_loss"]["value"]
        print(f"{f:g} Hz: {loss:.4f} dB, mode matching {exact:.4f}")
        assert abs(loss - exact) <= 0.1
        used = row["perforated_plates"]["facing"]["interior_transfer_impedance"]
        assert complex(used["re"], used["im"]) == pytest.approx(z, rel=1e-12)


def test_t7_power_balance():
    for result, own in ((kept("lined", lined), "facing"), (kept("absorber", absorber), "plate")):
        for row in rows(result):
            value = lambda key: row.get(key + "_per_depth", {"value": 0.0})["value"]
            spent = sum(value(k) for k in ("viscous_dissipation", "thermal_dissipation", "impedance_absorbed_power", "porous_dissipation"))
            spent += row["perforated_plates"][own]["interior_impedance_dissipation_per_depth"]["value"]
            assert value("acoustic_input_power") == pytest.approx(spent, rel=1e-10)


# ---- T4 two ways to give the plate, two units -----------------------------------------------------------------

def test_t4_spacing_and_units():
    base = kept("absorber", absorber).acoustic_pressure
    for pattern, spacing in (("square", 0.3 * np.sqrt(np.pi / 4 / 0.01)), ("triangular", 0.3 * np.sqrt(np.pi / (2 * np.sqrt(3)) / 0.01))):
        result = solve(absorber({f"{PLATE}.open_area_ratio": None, f"{PLATE}.hole_spacing": f"{float(spacing)!r} mm", f"{PLATE}.hole_pattern": pattern}))
        assert np.abs(result.acoustic_pressure - base).max() <= 1e-12
        given = result.summary()["perforated_plates"]["plate"]
        assert given["open_area_ratio"]["value"] == pytest.approx(0.01, rel=1e-12)
        assert given["hole_spacing"]["value"] == pytest.approx(spacing * MM, rel=1e-12) and given["hole_pattern"] == pattern
    metres = absorber({f"{TUBE}.length_unit": "m", f"{TUBE}.domain": {"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 0.02},
                       f"{TUBE}.features.0": {"name": "cavity", "type": "rect", "x": 0.05, "y": 0, "w": 0.05, "h": 0.02, "material": "air"},
                       f"{PLATE}.hole_diameter": "300 um", f"{PLATE}.plate_thickness": "0.0005 m"})
    assert np.abs(solve(metres).acoustic_pressure - base).max() <= 1e-10


# ---- T5, T6 the level -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("d, h, share, frequency", [(0.2e-3, 0.2e-3, 0.01, 250.0), (0.05e-3, 0.1e-3, 0.01, 100.0), (0.5e-3, 0.5e-3, 0.01, 1000.0),
                                                    (3e-3, 1e-3, 0.08, 2000.0)])
def test_t5_the_limit_adds_a_tenth(d, h, share, frequency):
    """Temiz et al. (2016), eqs. 2, 12, 13 and 15a, with their Sr = omega d / u and Sh = x."""
    air = AIR.at(frequency=frequency)
    entry = {"hole_diameter": d, "plate_thickness": h, "open_area_ratio": share, "hole_ends": "computed_sharp_edges"}
    gas = {"mass_density": air.rho, "dynamic_viscosity": air.eta}
    u = plates.velocity_limit(entry, frequency, gas)
    strouhal, shear = air.omega * d / u, max(d * np.sqrt(air.omega * air.rho / (4 * air.eta)), 0.75)
    fc = 1 / (1 + 2 * strouhal * (1 + 0.06 * np.exp(3.74 / shear)))
    linear = by_hand(d, h, share).transfer_impedance(frequency=frequency, mass_density=air.rho).real
    assert fc * u * air.rho / (2 * 0.7 ** 2 * share) == pytest.approx(0.1 * linear, rel=1e-10)


def test_t6_the_level_warning():
    quiet = kept("absorber", absorber)
    own = [r["perforated_plates"]["plate"] for r in rows(quiet)]
    share = [r["hole_particle_velocity"]["value"] / r["hole_particle_velocity_limit"]["value"] for r in own]
    worst = int(np.argmax(share))
    assert not list(quiet.doc.diagnostics)
    assert [r["hole_particle_velocity_limit"]["value"] for r in own] == pytest.approx(
        [0.958, 1.169, 1.368, 1.553, 1.900], abs=6e-4)
    for times in (0.999, 1.001):
        loud = solve(absorber({f"{SOUND}.prescribed_acoustic_pressure.left": f"{float(times / share[worst])!r} Pa"}))
        found = [d for d in loud.doc.diagnostics if d.code == "W-PERFORATED-PLATE-LEVEL"]
        assert len(found) == (times > 1)
        for before, after in zip(own, rows(loud)):
            after = after["perforated_plates"]["plate"]
            assert after["hole_particle_velocity"]["value"] == pytest.approx(before["hole_particle_velocity"]["value"] * times / share[worst], rel=1e-12)
            assert after["hole_particle_velocity_limit"] == before["hole_particle_velocity_limit"]
    assert found[0].path == f"{PLATE}" and f"at {quiet.frequency[worst]:g} Hz" in str(found[0].message) and "1 times smaller" in str(found[0].message)
    wide = solve(absorber({f"{SOUND}.prescribed_acoustic_pressure.left": "1 kPa", f"{PLATE}.hole_diameter": "2 mm", f"{PLATE}.open_area_ratio": 0.04,
                           f"{TUBE}.domain.ymax": 40, f"{TUBE}.features.0.h": 40}))
    (message,) = [str(d.message) for d in wide.doc.diagnostics if d.code == "W-PERFORATED-PLATE-LEVEL"]
    assert "frequencies are above their limit" in message and "end at x = 8" in message


# ---- T9 refusals and warnings ---------------------------------------------------------------------------------

def given(**more):
    return {"hole_diameter": "0.3 mm", "plate_thickness": "0.5 mm", "open_area_ratio": 0.01, "hole_ends": "given_factors",
            "end_resistance_factor": 4, **more}


def refusal(tree, monkeypatch):
    from simcase import acoustics_thermoviscous2d as kind
    monkeypatch.setattr(kind.common, "mesh", lambda doc: pytest.fail("meshed before the refusal"))
    with pytest.raises(DocumentError) as caught:
        solve(tree)
    return caught.value


REFUSED = [
    ({f"{SOUND}.perforated_plates": {"left": given()}}, f"{SOUND}.perforated_plates.left", "E-CONTRACT", "specific_acoustic_impedance"),
    ({f"{SOUND}.perforated_plates": {"nothing": given()}}, f"{SOUND}.perforated_plates.nothing", "E-SELECTION-UNKNOWN", "'plate'"),
    ({f"{SOUND}.specific_acoustic_impedance": {"plate": "400 Pa s/m"}}, f"{SOUND}.specific_acoustic_impedance.plate", "E-CONTRACT", "interface"),
    ({f"{SOUND}.wall_model": "resolved", f"{SOUND}.absorption": None}, f"{SOUND}.perforated_plates", "E-CONTRACT", "boundary_layer"),
    ({f"{PLATE}.open_area_ratio": None}, PLATE, "E-KEY-MISSING", "hole_spacing with hole_pattern"),
    ({f"{PLATE}.hole_spacing": "3 mm", f"{PLATE}.hole_pattern": "square"}, PLATE, "E-CONTRACT", "not both"),
    ({f"{PLATE}.hole_pattern": "square"}, f"{PLATE}.hole_pattern", "E-CONTRACT", "goes with hole_spacing"),
    ({f"{PLATE}.open_area_ratio": None, f"{PLATE}.hole_spacing": "3 mm"}, f"{PLATE}.hole_pattern", "E-KEY-MISSING", "square or triangular"),
    ({f"{PLATE}.open_area_ratio": None, f"{PLATE}.hole_spacing": "0.3 mm", f"{PLATE}.hole_pattern": "square"}, f"{PLATE}.hole_spacing", "E-DOMAIN",
     "would touch"),
    ({PLATE: given(open_area_ratio=0.91)}, f"{PLATE}.open_area_ratio", "E-DOMAIN", "holes touch"),
    ({f"{PLATE}.open_area_ratio": 0.081}, f"{PLATE}.open_area_ratio", "E-DOMAIN", "given_factors"),
    ({f"{PLATE}.open_area_ratio": None, f"{PLATE}.hole_spacing": "0.93 mm", f"{PLATE}.hole_pattern": "square"}, f"{PLATE}.hole_spacing", "E-DOMAIN",
     "given_factors"),
    ({f"{PLATE}.end_resistance_factor": 4}, f"{PLATE}.end_resistance_factor", "E-CONTRACT", "computed_sharp_edges"),
    ({f"{PLATE}.end_mass_factor": 0.8}, f"{PLATE}.end_mass_factor", "E-CONTRACT", "computed_sharp_edges"),
    ({f"{PLATE}.hole_ends": "given_factors"}, f"{PLATE}.end_resistance_factor", "E-KEY-MISSING", "1 to 8"),
    ({f"{PLATE}.hole_ends": None}, f"{PLATE}.hole_ends", None, "hole_ends"),
    ({f"{PLATE}.hole_diameter": "0 mm"}, f"{PLATE}.hole_diameter", None, ""),
    ({f"{PLATE}.porous_contact": False}, f"{PLATE}.porous_contact", "E-CONTRACT", "no porous region"),
]


@pytest.mark.parametrize("changes, path, code, words", REFUSED, ids=lambda v: v.split(".")[-1] if isinstance(v, str) else None)
def test_t9_refused_before_meshing(changes, path, code, words, monkeypatch):
    error = refusal(absorber(changes), monkeypatch)
    assert error.path == path and (code is None or error.code == code) and words in str(error), str(error)


def test_t9_refused_beside_an_absorber(monkeypatch):
    error = refusal(lined({f"{FACING}.porous_contact": None}), monkeypatch)
    assert (error.path, error.code) == (f"{FACING}.porous_contact", "E-KEY-MISSING") and "'lining'" in str(error)
    # a facing half on foam and half on a cavity of air
    half = lined({f"{DUCT}.features.1": {"name": "lining", "type": "rect", "x": 60, "y": 20, "w": 100, "h": 25, "material": "foam"},
                  f"{DUCT}.selections.facing": {"boundary": {"any": [{"between": ["lining", "background"]}, {"between": ["empty", "background"]}]}}})
    half["geometry"]["components"]["silencer"]["features"].append(
        {"name": "empty", "type": "rect", "x": 160, "y": 20, "w": 100, "h": 25, "material": "air"})
    error = refusal(half, monkeypatch)
    assert (error.path, error.code) == (f"{FACING}.porous_contact", "E-CONTRACT") and "change along it" in str(error)
    # a facing whose selection runs on over the wall
    wall = lined({f"{DUCT}.selections.facing": {"boundary": {"any": [{"between": ["lining", "background"]}, "wall_before.bottom"]}}})
    error = refusal(wall, monkeypatch)
    assert error.path == FACING and "boundary of the gas or of a void" in str(error)


def test_t9_an_entry_of_2d_in_a_3d_document():
    """3D documents take plates by ``between`` (test_acoustics3d_perforated_plates.py): the 2D form alone is refused."""
    tree = json.loads((ROOT / "examples" / "simcase" / "porous_impedance_tube.json").read_text(encoding="utf-8"))
    with pytest.raises(DocumentError, match="plate needs between"):
        Document.from_dict(edited(tree, {f"{SOUND}.perforated_plates": {"plate": given()}})).validate()


def test_t9_two_plates_on_one_place(monkeypatch):
    error = refusal(absorber({f"{TUBE}.selections.again": {"boundary": {"between": ["background", "cavity"]}},
                              f"{SOUND}.perforated_plates.again": given()}), monkeypatch)
    assert error.path == f"{SOUND}.perforated_plates.again" and "share a part" in str(error)


def ranges(tree):
    doc = Document.from_dict(tree)
    doc.validate()
    assert all(d.path.startswith(f"{SOUND}.perforated_plates.") for d in doc.diagnostics if d.code == "W-PERFORATED-PLATE-RANGE")
    return [str(d.message) for d in doc.diagnostics if d.code == "W-PERFORATED-PLATE-RANGE"]


F = f"{SOUND}.frequency.values"
D_AT_LOW = 0.3 * np.sqrt(4 * AIR.eta / (2 * np.pi * 250 * AIR.rho)) / MM               # x = 0.3 at 250 Hz, in mm
D_AT_HIGH = 30 * np.sqrt(4 * AIR.eta / (2 * np.pi * 1500 * AIR.rho)) / MM              # x = 30 at 1500 Hz

THICK = 0.1 * hole_wavelength(by_hand(3e-4, 5e-4, 0.01), 2 * np.pi * 1500, AIR.rho, AIR.c) / MM


@pytest.mark.parametrize("inside, outside, words", [
    ({f"{PLATE}.hole_diameter": f"{D_AT_LOW * 1.001} mm"}, {f"{PLATE}.hole_diameter": f"{D_AT_LOW * 0.999} mm"}, "at 250 Hz x = "),
    ({f"{PLATE}.hole_diameter": f"{D_AT_HIGH * 0.999} mm", f"{PLATE}.plate_thickness": "3 mm", F: [1000, 1500], f"{PLATE}.open_area_ratio": 0.04},
     {f"{PLATE}.hole_diameter": f"{D_AT_HIGH * 1.001} mm", f"{PLATE}.plate_thickness": "3 mm", F: [1000, 1500], f"{PLATE}.open_area_ratio": 0.04}, "at 1500 Hz x = "),
    ({f"{PLATE}.open_area_ratio": 0.04}, {f"{PLATE}.open_area_ratio": 0.0401}, "the open share, 0.0401"),
    ({f"{PLATE}.open_area_ratio": 0.01}, {f"{PLATE}.open_area_ratio": 0.0099}, "the open share, 0.0099"),
    ({f"{PLATE}.plate_thickness": "0.15 mm"}, {f"{PLATE}.plate_thickness": "0.149 mm"}, "hole diameters; the computed"),
    ({PLATE: given(end_mass_factor=0.9)}, {PLATE: given()}, "too small for narrow holes"),
    ({PLATE: given(end_mass_factor=0.9, hole_diameter="0.71 um")}, {PLATE: given(end_mass_factor=0.9, hole_diameter="0.69 um")}, "mean free paths"),
    ({PLATE: given(hole_diameter="3 mm", open_area_ratio=0.08, plate_thickness="1 mm")},
     {PLATE: given(hole_diameter="3 mm", open_area_ratio=0.081, plate_thickness="1 mm")}, "not checked here above"),
    ({f"{PLATE}.open_area_ratio": None, f"{PLATE}.hole_diameter": "3 mm", f"{PLATE}.hole_spacing": "22.8 mm", f"{PLATE}.hole_pattern": "square", f"{PLATE}.plate_thickness": "2 mm"},
     {f"{PLATE}.open_area_ratio": None, f"{PLATE}.hole_diameter": "3 mm", f"{PLATE}.hole_spacing": "22.9 mm", f"{PLATE}.hole_pattern": "square", f"{PLATE}.plate_thickness": "2 mm"},
     "wavelengths apart"),
    ({f"{PLATE}.plate_thickness": f"{THICK * 0.999} mm"}, {f"{PLATE}.plate_thickness": f"{THICK * 1.001} mm"}, "times the wavelength of the sound in the holes")])
def test_t9_ranges(inside, outside, words):
    assert not [m for m in ranges(absorber(inside)) if words in m]
    assert len([m for m in ranges(absorber(outside)) if words in m]) == 1


def test_t9_pores_and_width():
    narrow = lambda d: ranges(lined({FACING: {**given(end_mass_factor=0.8, hole_diameter=d), "porous_contact": True}}))
    assert not [m for m in narrow("0.284 mm") if "viscous_characteristic_length" in m] and [m for m in narrow("0.283 mm") if "single pores" in m]
    found = {}
    for step in (6.6, 6.7):
        result = solve(absorber({f"{PLATE}.open_area_ratio": None, f"{PLATE}.hole_diameter": "1 mm", f"{PLATE}.hole_spacing": f"{step} mm",
                                 f"{PLATE}.hole_pattern": "square", F: [250]}))
        found[step] = [str(d.message) for d in result.doc.diagnostics if "too few holes" in str(d.message)]
    assert found[6.6] == [] and len(found[6.7]) == 1
    # a disc counts with its diameter, 40 mm
    for step, count in ((13.2, 0), (13.4, 1)):
        result = solve(disc({f"{PLATE}.open_area_ratio": None, f"{PLATE}.hole_diameter": "1 mm", f"{PLATE}.hole_spacing": f"{step} mm",
                             f"{PLATE}.hole_pattern": "square", F: [250]}))
        assert len([d for d in result.doc.diagnostics if "too few holes" in str(d.message)]) == count


def test_accept_acknowledges_the_warnings_of_a_plate(tmp_path):
    from simcase.cli import main
    tree = absorber({f"{SOUND}.prescribed_acoustic_pressure.left": "20 Pa", f"{PLATE}.open_area_ratio": 0.009, F: [750]})
    reasons = {"W-PERFORATED-PLATE-LEVEL": "a trial of the drive", "W-PERFORATED-PLATE-RANGE": "just below the runs"}
    for name, data, code in (("plain", tree, 3), ("level", edited(tree, {f"{PLATE}.accept": dict([list(reasons.items())[1]])}), 3),
                             ("both", edited(tree, {f"{PLATE}.accept": reasons}), 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert (main(["run", "--strict", str(path), "--out", str(tmp_path / f"{name}_out")]) == 0) == (code == 0), name
    found = {d.code: d.acknowledged for d in solve(edited(tree, {f"{PLATE}.accept": reasons})).doc.diagnostics if d.severity == "warning"}
    assert found == reasons


# ---- T10 files ------------------------------------------------------------------------------------------------

def test_t10_saved_files(tmp_path):
    result = kept("lined", lined)
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz") as fields:
        for key, value in result.arrays().items():
            assert fields[key].tobytes() == np.asarray(value).tobytes(), key
        nodes, p = fields["node_coordinates"], fields["acoustic_pressure"]
    # both sides of the facing are there: 51 mesh nodes twice, but for its two ends on the walls of the void
    _unique, count = np.unique(np.round(nodes, 12), axis=0, return_counts=True)
    double = _unique[count == 2]
    assert np.allclose(double[:, 1], 20 * MM) and count.max() == 2 and len(double) >= 49
    here = np.flatnonzero(np.all(np.isclose(nodes, double[len(double) // 2]), axis=1))
    assert len(here) == 2 and abs(p[-1, here[0]] - p[-1, here[1]]) > 1e-3
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["perforated_plates"] == json.loads(json.dumps(result.summary()["perforated_plates"]))
    log = (out / "log.txt").read_text(encoding="utf-8")
    assert "+ plates " in log and "holes of facing: up to " in log


def test_t10_the_shipped_examples():
    for name in ("perforated_absorber", "perforated_lined_duct"):
        assert json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8")) == examples.EXAMPLES[name]
        assert "perforated plates on" in Document.from_dict(examples.EXAMPLES[name]).summary()
