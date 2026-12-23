# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``acoustics.thermoviscous2d``: the gates D1 to D12 registered before the kind was written.

References: the exact slit mode and the Zwikker-Kosten form (tests/_support/thermoviscous_reference.py), a transmission
line, the squeezed gap's closed form, and direct engine calls. D6 and D13, the engine's part, are in
tests/galerkin/test_thermoviscous_acoustics.py.
"""
import copy
import json
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.special import jv

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "_support"))

from thermoviscous_reference import Air, DuctMode, errors_of, low_reduced_frequency  # noqa: E402
from galerkin import thermoviscous_acoustics as engine  # noqa: E402
from simcase import Document, examples, run  # noqa: E402
from simcase import acoustics_thermoviscous2d as kind  # noqa: E402
from simcase.diagnostics import DocumentError  # noqa: E402

AIR = Air()
ZL = 413.32
NAMES = ("thermoviscous_slit", "thermoviscous_resonator", "thermoviscous_microphone_gap")
SOLVED = {}


def example(name, **entry):
    tree = copy.deepcopy(examples.EXAMPLES[name])
    tree["physics"]["sound"].update(entry)
    return tree


def solved(name):
    if name not in SOLVED:
        SOLVED[name] = run(Document.from_dict(example(name)), verbose=False)
    return SOLVED[name]


def codes(doc):
    return [d.code for d in doc.diagnostics if not d.code.startswith("I-")]


def slit(length_mm=5, end="413.32 Pa s/m", **entry):
    tree = example("thermoviscous_slit", specific_acoustic_impedance={"right": end}, **entry)
    tree["geometry"]["components"]["slit"]["domain"]["xmax"] = length_mm
    return tree


def coarse(tree):
    """``tree`` with one layer at the wall at 10 kHz: for the checks that do not judge the losses."""
    tree["mesh"] = {"element_size": "40 um", "controls": [{"select": "top", "near": "20 um", "far": "40 um",
                                                            "refinement_distance": "60 um"}]}
    return tree


# ---- D1 the document run is the engine call ---------------------------------------------------------------

@pytest.mark.parametrize("name", NAMES)
def test_d1_run_equals_a_direct_engine_call(name):
    result = solved(name)
    gas = dict(mass_density=1.2043, speed_of_sound=343.2, dynamic_viscosity=1.814e-5, thermal_conductivity=0.02587,
               specific_heat_capacity=1006.0, ambient_temperature=293.15)
    solve, conditions = {
        "thermoviscous_slit": (engine.solve_thermoviscous_acoustics, dict(
            prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": ZL}, slip_walls=("bottom",))),
        "thermoviscous_resonator": (engine.solve_boundary_layer_acoustics, dict(
            prescribed_acoustic_pressure={"top": 1.0}, slip_walls=("left",))),
        "thermoviscous_microphone_gap": (engine.solve_thermoviscous_acoustics, dict(
            prescribed_velocity={"bottom": (0.0, 1e-3)}, prescribed_acoustic_pressure={"right": 0.0},
            coordinate_system="axisymmetric"))}[name]
    values = examples.EXAMPLES[name]["physics"]["sound"]["frequency"]
    scale = {"Hz": 1.0, "kHz": 1e3}[values["unit"]]
    arrays = result.arrays()
    for j, value in list(enumerate(values["values"]))[-1:]:                  # each frequency is one independent call
        direct = solve(result.mesh, frequency=value * scale, **gas, **conditions)
        for key in ("acoustic_pressure", "particle_velocity", "temperature_change"):
            if key in arrays:
                assert arrays[key][j].tobytes() == getattr(direct, key).tobytes(), key


# ---- D2, D2b, D3 the slit ----------------------------------------------------------------------------------

def line(air, length, load):
    """(K, Zc, input impedance, forward and backward mean pressure at the entrance) of a slit fed with 1 Pa."""
    k, zc = low_reduced_frequency("slit", 1e-4, air)
    t = np.tan(k * length)
    reflected = (load - zc) / (load + zc) * np.exp(2j * k * length)
    return k, zc, zc * (load - 1j * zc * t) / (zc - 1j * load * t), 1 / (1 + reflected), reflected / (1 + reflected)


def test_d2_input_impedance():
    result = solved("thermoviscous_slit")
    p, v = result.boundary_means()["left"]
    for j, f in enumerate(result.frequency):
        expected = line(AIR.at(frequency=f), 5e-3, ZL)[2]
        off = abs(-(p[j] / v[j]) / expected - 1)                         # positive v_n leaves the gas
        print(f, off)
        assert off <= 2e-2
        row = result.summary()["frequencies"][j]["boundaries"]["left"]
        assert row["specific_acoustic_impedance_into_gas"]["re"] > 0 > row["specific_acoustic_impedance"]["re"]
        assert row["specific_acoustic_impedance_into_gas"]["im"] == pytest.approx((-p[j] / v[j]).imag)


def test_d2b_wavenumber_from_two_lengths():
    """T(L1) T(L2)^-1 is similar to the transfer matrix of the length difference: the ends drop out. At 1 and 10 kHz;
    studies/thermoviscous_acoustics_judgement.py runs the registered 3 kHz too."""
    from thermoviscous_cases import slit_wavenumbers
    known = {tag: (p[[0, 2]], v[[0, 2]]) for tag, (p, v) in solved("thermoviscous_slit").boundary_means().items()}
    for f, wave, determinants in slit_wavenumbers((1.0, 10.0), known):
        assert np.all(np.abs(determinants - 1) <= 1e-2)
        whole, loss = errors_of(wave, DuctMode("slit", 1e-4, AIR.at(frequency=f)).K)
        print(f, whole, loss)
        assert whole <= 5e-3 and loss <= 1e-2


def test_d3_viscous_and_thermal_loss():
    result = solved("thermoviscous_slit")
    for j, f in enumerate(result.frequency):
        air = AIR.at(frequency=f)
        forward, backward = line(air, 5e-3, ZL)[3:]
        exact = DuctMode("slit", 1e-4, air).dissipation(forward, backward, 5e-3)
        for power, reference in zip(("viscous_dissipation", "thermal_dissipation"), exact):
            off = result.power(power)[j] / reference - 1
            print(f, power, off)
            assert abs(off) <= 3e-2


# ---- D4 the squeezed gap ------------------------------------------------------------------------------------

def test_d4_gap_pressure():
    """The closed form's V is the floor's velocity into the gas: V = -v_n of the document. Gate 1e-2 since the review
    (3e-2 as first registered)."""
    result, gap, radius = solved("thermoviscous_microphone_gap"), 2e-6, 1e-4
    inward = -float(result.doc.si["physics"]["sound"]["outward_normal_velocity"]["bottom"].real)
    assert inward == 1e-3
    p, _v = result.boundary_means()["bottom"]
    for j, f in enumerate(result.frequency):
        air = AIR.at(frequency=f)
        k, _zc = low_reduced_frequency("slit", gap / 2, air)
        b = np.sqrt(1j * air.omega * air.rho / air.eta) * gap / 2
        density = air.rho / (1 - np.tan(b) / b)
        expected = (1j * air.omega * density * inward / (gap * k ** 2)
                    * (1 - 2 * jv(1, k * radius) / (k * radius * jv(0, k * radius))))
        print(f, abs(p[j] / expected - 1))
        assert abs(p[j] / expected - 1) <= 1e-2


# ---- D7, D8, D9 --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", NAMES)
def test_d7_power_identity(name):
    r = solved(name)
    out = r.power("viscous_dissipation") + r.power("thermal_dissipation") + r.power("impedance_absorbed_power")
    assert np.all(np.abs(out / r.power("acoustic_input_power") - 1) <= 1e-10)


@pytest.mark.parametrize("model", kind.WALL_MODELS)
def test_d8_lossless_transmission(model):
    tree = slit(5, wall_model=model, slip_walls=["bottom", "top"], frequency="10 kHz")
    ratio, coefficient, loss = run(Document.from_dict(coarse(tree)), verbose=False).transmission()
    assert np.all(np.abs(coefficient - 1) <= 1e-3) and np.all(np.abs(loss) <= 1e-2)
    k = 2 * np.pi * 1e4 / 343.2
    assert np.all(np.abs(ratio / np.exp(1j * k * 5e-3) - 1) <= 1e-3)


@pytest.mark.parametrize("model", kind.WALL_MODELS)
def test_d8_a_reflecting_end(model):
    """Z = 2 rho c at the end of a lossless duct: R = 1/3, so 8/9 of the arriving power goes in, and a warning."""
    tree = coarse(slit(5, "826.63 Pa s/m", wall_model=model, slip_walls=["bottom", "top"], frequency="10 kHz"))
    doc = Document.from_dict(tree)
    _ratio, coefficient, _loss = run(doc, verbose=False).transmission()
    print(model, coefficient * 9 / 8 - 1)
    assert abs(coefficient[0] - 8 / 9) <= 1e-3
    assert [d.path for d in doc.diagnostics if d.code == "W-TRANSMISSION-END"] == [f"{S}.transmission.to"]
    assert "W-TRANSMISSION-END" not in codes(solved("thermoviscous_slit").doc)


def test_d9_units_and_scaling():
    base = run(Document.from_dict(coarse(slit(frequency="3 kHz"))), verbose=False)
    tree = coarse(slit(frequency="3 kHz"))
    part = tree["geometry"]["components"]["slit"]
    part["length_unit"] = "um"
    part["domain"] = {"xmin": 0, "xmax": 5000, "ymin": 0, "ymax": 100}
    same = run(Document.from_dict(tree), verbose=False)
    assert np.max(np.abs(same.acoustic_pressure - base.acoustic_pressure)) <= 1e-10
    twice = run(Document.from_dict(coarse(slit(prescribed_acoustic_pressure={"left": "2 Pa"}, frequency="3 kHz"))),
                verbose=False)
    assert np.max(np.abs(twice.acoustic_pressure - 2 * base.acoustic_pressure)) <= 1e-12 * 2
    assert np.allclose(twice.power("viscous_dissipation"), 4 * base.power("viscous_dissipation"), rtol=1e-12)


# ---- D5 the resonator, both models ---------------------------------------------------------------------------

def test_d5_wall_condition_against_the_resolved_model():
    """Three frequencies, wall elements of one layer; studies/thermoviscous_acoustics_judgement.py runs the registered
    five, with half a layer."""
    from thermoviscous_cases import resonance, resonator_document
    f1, q1 = resonance(*resonator_document("resolved", 0.8, 3, "1.5 mm"))
    f2, q2 = resonance(*resonator_document("boundary_layer", None, 3))
    print(f1, q1, f2, q2)
    assert abs(f2 / f1 - 1) <= 1e-2 and abs(q2 / q1 - 1) <= 0.1


# ---- D10 the mesh warning --------------------------------------------------------------------------------------

def mesh_warnings(tree):
    doc = Document.from_dict(tree)
    kind.thermoviscous2d_mesh(doc)
    return [d.message for d in doc.diagnostics if d.code == "W-BOUNDARY-LAYER-MESH"]


def test_d10_mesh_warning():
    assert mesh_warnings(slit()) == []
    coarse = slit(frequency={"unit": "kHz", "values": [100, 1]})             # the highest, wherever it is listed
    found = mesh_warnings(coarse)
    assert len(found) == 2 and all("100000 Hz" in m for m in found)
    assert "layers high" in found[0] and "meets a driven or open end" in found[1]
    assert mesh_warnings(slit(frequency="1 kHz")) == []
    ends = slit()                                                           # fine wall, one long edge at the end only
    ends["mesh"] = {"element_size": "25 um"}
    found = mesh_warnings(ends)
    assert found and all("boundary layers" in m for m in found)
    assert mesh_warnings(slit(wall_model="boundary_layer", frequency="100 kHz")) == []


# ---- D11 refusals --------------------------------------------------------------------------------------------------

def edit(tree, path, value):
    keys = path.split(".")
    for key in keys[:-1]:
        tree = tree[key]
    if value is None:
        tree.pop(keys[-1])
    else:
        tree[keys[-1]] = value


S = "physics.sound"
REFUSALS = [
    ({f"{S}.prescribed_acoustic_pressure": None, f"{S}.transmission": None}, S, "E-KEY-MISSING"),
    ({f"{S}.prescribed_acoustic_pressure": {"left": "0 Pa"}}, S, "E-KEY-MISSING"),
    ({f"{S}.outward_normal_velocity": {"left": "1 mm/s"}}, f"{S}.outward_normal_velocity.left", "E-CONTRACT"),
    ({f"{S}.slip_walls": ["bottom", "nowhere"]}, f"{S}.slip_walls[1]", "E-SELECTION-UNKNOWN"),
    ({f"{S}.adiabatic_walls": ["bottom"]}, f"{S}.adiabatic_walls[0]", "E-CONTRACT"),
    ({f"{S}.frequency": "0 Hz"}, f"{S}.frequency", "E-DOMAIN"),
    ({f"{S}.frequency": {"unit": "Hz", "values": [100, 100]}}, f"{S}.frequency", "E-DOMAIN"),
    ({f"{S}.frequency": {"unit": "Hz", "values": list(range(1, 102))}}, f"{S}.frequency", "E-DOMAIN"),
    ({f"{S}.specific_acoustic_impedance": {"right": "0 Pa s/m"}}, f"{S}.specific_acoustic_impedance.right", "E-DOMAIN"),
    ({f"{S}.ambient_temperature": "20 K"}, f"{S}.ambient_temperature", "E-DOMAIN"),
    ({f"{S}.ambient_temperature": None}, f"{S}.ambient_temperature", "E-KEY-MISSING"),
    ({"materials.air.dynamic_viscosity": None}, "materials.air.dynamic_viscosity", "E-PROPERTY-MISSING"),
    ({"materials.air.speed_of_sound": "1482 m/s", "materials.air.specific_heat_capacity": "4184 J/(kg K)"},
     "materials.air.isobaric_expansion_coefficient", "E-PROPERTY-MISSING"),
    ({f"{S}.transmission": {"from": "right", "to": "right"}}, f"{S}.transmission.from", "E-CONTRACT"),
    ({f"{S}.transmission": {"from": "left", "to": "left"}}, f"{S}.transmission.to", "E-CONTRACT"),
    ({f"{S}.pml": {}}, f"{S}.pml", "E-CONTRACT"),
    ({f"{S}.mode_count": 3}, f"{S}.mode_count", "E-CONTRACT"),
    ({f"{S}.narrow_ducts": {}}, f"{S}.narrow_ducts", "E-CONTRACT"),
    ({f"{S}.element_order": 2}, f"{S}.element_order", "E-CONTRACT"),
    ({f"{S}.prescribed_velocity": {}}, f"{S}.prescribed_velocity", "E-CONTRACT"),
    ({"results.plots": True}, "results.plots", None),
    ({f"{S}.wall_model": "thin"}, f"{S}.wall_model", "E-VALUE-FORM"),
]


@pytest.mark.parametrize("changes,path,code", REFUSALS)
def test_d11_refused_before_meshing(changes, path, code, monkeypatch):
    monkeypatch.setattr(kind.common, "mesh", lambda doc: pytest.fail("meshed before the refusal"))
    tree = slit()
    for key, value in changes.items():
        edit(tree, key, value)
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(tree), verbose=False)
    found = [(d.path, d.code) for d in getattr(error.value, "diagnostics", None) or []] or [(error.value.path,
                                                                                            error.value.code)]
    assert path in [p for p, _c in found], found
    assert code is None or (path, code) in found, found


def refused(tree):
    with pytest.raises(DocumentError) as error:
        kind.thermoviscous2d_mesh(Document.from_dict(tree))
    return error.value


def test_d11_the_axis_and_two_gases():
    gap = example("thermoviscous_microphone_gap", slip_walls=["axis"])
    assert refused(gap).path == f"{S}.slip_walls[0]"
    two = slit()
    two["materials"]["other"] = dict(two["materials"]["air"])
    two["geometry"]["components"]["slit"]["features"] = [
        {"name": "plug", "type": "rect", "x": 1, "y": 0, "w": 1, "h": 0.1, "material": "other"}]
    assert "one gas" in str(refused(two))


def test_d11_refused_after_meshing():
    slant = slit()
    slant["geometry"]["components"]["slit"]["features"] = [
        {"name": "wedge", "type": "polygon", "points": [[2, 0.1], [3, 0.1], [3, 0.05]], "material": None}]
    slant["physics"]["sound"]["slip_walls"] = ["bottom", "outer"]
    assert (refused(slant).path, refused(slant).code) == (f"{S}.slip_walls[1]", "E-CONTRACT")
    slant["physics"]["sound"].update(slip_walls=["bottom"], outward_normal_velocity={"outer": "1 mm/s"})
    assert (refused(slant).path, refused(slant).code) == (f"{S}.outward_normal_velocity.outer", "E-CONTRACT")


def test_d11_two_names_on_one_edge():
    doc = Document.from_dict(slit())
    mesh, *_rest = kind.thermoviscous2d_mesh(doc)
    mesh.boundary_edges["lid"] = mesh.boundary_edges["top"][:2]
    entry = dict(kind.common.entry(doc)[1], slip_walls=["bottom", "top"], adiabatic_walls=["lid"])
    with pytest.raises(DocumentError, match="'lid' and 'top' .* share a part") as error:
        kind._check_mesh_boundaries(mesh, entry, S)
    assert (error.value.path, error.value.code) == (f"{S}.adiabatic_walls[0]", "E-CONTRACT")


def test_d11_the_wall_condition_refuses_a_narrow_duct():
    """Judged at the lowest frequency; the slit is modelled in half, so its walls are 0.2 mm apart."""
    error = refused(slit(wall_model="boundary_layer"))                       # 1 kHz: 2.4 thicker layers
    assert (error.path, error.code) == (f"{S}.wall_model", "E-DOMAIN") and "1000 Hz" in str(error)
    wide = Document.from_dict(slit(wall_model="boundary_layer", frequency={"unit": "kHz", "values": [10, 5]}))
    result = run(wide, verbose=False)                                        # 5.4 layers: runs and warns
    assert "W-BOUNDARY-LAYER-RANGE" in codes(wide) and len(result.engine_warnings) == 2


def test_d11_size_limits(monkeypatch):
    monkeypatch.setattr(kind, "MAXIMUM_UNKNOWNS", 1000)
    assert (refused(slit()).path, refused(slit()).code) == ("mesh.element_size", "E-MESH-COUNT")
    monkeypatch.undo()
    monkeypatch.setattr(kind, "MAXIMUM_SAVED_VALUES", 50_000)
    assert refused(slit()).path == f"{S}.frequency"


# ---- D12 the saved files ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", NAMES)
def test_d12_saved_files(name, tmp_path):
    result = solved(name)
    result.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz") as saved:
        for key, value in result.arrays().items():
            assert saved[key].tobytes() == np.asarray(value).tobytes(), key
        assert str(saved["field_layout"]) == result.field_layout
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == kind.RESULT_FORMAT and len(summary["frequencies"]) == len(result.frequency)
    assert set(summary["field_shapes"]) == set(result.arrays())
    assert [w["message"] for w in summary["engine_warnings"]] == [m for _f, m in result.engine_warnings]
    with pytest.raises(FileExistsError):
        result.save(tmp_path / "out")


def test_d12_every_engine_warning_is_in_the_summary():
    doc = Document.from_dict(slit(frequency="100 kHz"))
    result = run(doc, verbose=False)
    direct = [w["message"] for w in result.summary()["engine_warnings"]]
    assert any("times as high" in m for m in direct) and any("driven or open end" in m for m in direct)
    assert "W-BOUNDARY-LAYER-MESH" in codes(doc)
    assert all(m in "\n".join(result.log) for m in direct)


@pytest.mark.parametrize("model", kind.WALL_MODELS)
def test_one_name_on_two_opposite_faces(model):
    """Both faces of a 2 x 2 mm square move into the gas, under two names or one: each along its own normal. With the
    first edge's normal for both, the one name gave a zero pressure."""
    def tree(names, tags=None, selections=None):
        out = example("thermoviscous_slit", specific_acoustic_impedance={}, prescribed_acoustic_pressure={}, slip_walls=[],
                      outward_normal_velocity={n: "-1 mm/s" for n in names}, frequency="1 kHz", wall_model=model)
        out["physics"]["sound"].pop("transmission", None)
        for key in ("specific_acoustic_impedance", "prescribed_acoustic_pressure", "slip_walls"):
            out["physics"]["sound"].pop(key)
        out["geometry"]["components"]["slit"]["domain"] = {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2}
        if selections:
            out["geometry"]["components"]["slit"]["selections"] = selections
        out["mesh"] = {"element_size": "100 um"}
        return out

    two = run(Document.from_dict(tree(["left", "right"])), verbose=False)
    both = {"faces": {"boundary": {"any": ["domain.left", "domain.right"]}}}
    one = run(Document.from_dict(tree(["faces"], selections=both)), verbose=False)
    assert abs(two.acoustic_pressure).min() > 20
    assert abs(one.acoustic_pressure.mean() / two.acoustic_pressure.mean() - 1) <= 1e-3
    assert one.boundary_means()["faces"][1][0] == pytest.approx(-1e-3, rel=1e-9)


def test_a_cold_gas_with_its_own_properties_only_warns():
    tree = example("thermoviscous_slit", ambient_temperature="20 K")
    tree["materials"]["air"].update(mass_density="2.44 kg/m^3", speed_of_sound="263 m/s", dynamic_viscosity="3.5e-6 Pa s",
                                    thermal_conductivity="0.026 W/(m K)", specific_heat_capacity="5250 J/(kg K)")
    doc = Document.from_dict(tree)
    doc.validate()
    assert [d.path for d in doc.diagnostics if d.code == "W-CELSIUS-AS-KELVIN"] == ["physics.sound.ambient_temperature"]


def test_a_side_named_through_a_selection_is_no_default_wall():
    """'left' driven through a selection was used, and still reported as a rigid wall."""
    def notes(selections, **entry):
        tree = example("thermoviscous_slit", **entry)
        tree["geometry"]["components"]["slit"]["selections"] = selections
        tree["physics"]["sound"].pop("transmission", None)
        doc = Document.from_dict(tree)
        doc.validate()
        return {d.path: str(d.message) for d in doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY"}

    inlet = {"inlet": {"boundary": "domain.left"}}
    assert set(notes(inlet, prescribed_acoustic_pressure={"inlet": "1 Pa"})) == {"physics.sound.top"}
    assert set(notes(inlet)) == {"physics.sound.top"}
    assert set(notes(inlet, prescribed_acoustic_pressure={}, outward_normal_velocity={"top": "1 mm/s"})) == {"physics.sound.left"}


def test_an_end_that_misses_its_input_is_reported(monkeypatch):
    """The corner corrections of the engine keep the shipped examples within 1 %; without the impedance end's, 'right' of
    a coarse slit is 2 to 3 % off and named."""
    from galerkin.kernels import ThermoviscousBoundary
    found = {}
    for corrected in (True, False):
        if not corrected:
            monkeypatch.setattr(ThermoviscousBoundary, "end_coverage", lambda self, index: np.ones(len(index)))
        doc = Document.from_dict(coarse(slit(1, frequency="10 kHz")))
        run(doc, verbose=False)
        found[corrected] = [str(d.message) for d in doc.diagnostics if "mean p over mean v_n" in str(d.message)]
    assert found[True] == [] and len(found[False]) == 1 and "'right'" in found[False][0]


def test_a_transmission_coefficient_above_one_is_reported():
    tree = coarse(slit(1, transmission={"from": "left", "to": "right"}, frequency="10 kHz"))
    tree["physics"]["sound"].update(slip_walls=[], prescribed_acoustic_pressure={"left": "0.1 Pa"},
                                    outward_normal_velocity={"bottom": "-0.048 mm/s"})
    doc = Document.from_dict(tree)
    result = run(doc, verbose=False)
    assert result.transmission()[1][0] > 1
    found = [d for d in doc.diagnostics if d.path == "physics.sound.transmission"]
    assert [d.code for d in found] == ["W-TRANSMISSION-END"] and "above 1" in str(found[0].message)


def test_shipped_files_are_the_examples():
    root = Path(__file__).resolve().parents[2] / "examples" / "simcase"
    for name in NAMES:
        assert json.loads((root / f"{name}.json").read_text(encoding="utf-8")) == examples.EXAMPLES[name]
