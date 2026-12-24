# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``porous_regions`` and ``absorption`` in ``acoustics.thermoviscous2d`` and ``acoustics.pressure3d``: the gates Q1 to Q10
registered before the code was written.

References: mode matching for the lined duct (tests/_support/lined_duct_reference.py), transfer matrices and the papers'
formulas (porous_reference.py), and direct engine calls."""
import copy
import json
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "_support"))

from lined_duct_reference import LinedDuct  # noqa: E402
from porous_reference import Foam, miki, plain, stack_impedance  # noqa: E402
from thermoviscous_reference import Air, errors_of  # noqa: E402
from galerkin import acoustics3d as engine3d  # noqa: E402
from galerkin import thermoviscous_acoustics as engine2d  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402
from galerkin.porous_acoustics import JohnsonChampouxAllard  # noqa: E402
from simcase import Document, examples, run  # noqa: E402
from simcase import _porous_absorbers as porous  # noqa: E402
from simcase import results_common  # noqa: E402
from simcase.diagnostics import DocumentError  # noqa: E402

AIR, FOAM, MM = Air(), Foam(), 1e-3
ZC = AIR.rho * AIR.c
LIMP = FOAM.with_(frame=11.958)
TUBE = json.loads((ROOT / "examples" / "simcase" / "porous_impedance_tube.json").read_text(encoding="utf-8"))
SOUND, DUCT = "physics.sound", "geometry.components.silencer"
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


def lined(**changes):
    return edited(examples.EXAMPLES["porous_lined_duct"], changes)


def tube(**changes):
    return edited(TUBE, changes)


def solve(tree):
    doc = Document.from_dict(tree)
    return run(doc, verbose=False)


def kept(name, tree):
    if name not in KEPT:
        KEPT[name] = solve(tree)
    return KEPT[name]


def codes(doc, info=False):
    return [d.code for d in doc.diagnostics if info or not d.code.startswith("I-")]


def share(z):
    return 1 - abs((z - ZC) / (z + ZC)) ** 2


def coefficients(result):
    return [row["sound_absorption_coefficient"] for row in result.summary()["frequencies"]]


def by_hand(foam=FOAM):
    return JohnsonChampouxAllard(**foam.arguments(AIR))


# ---- Q1 the document run is the engine call ------------------------------------------------------------------

def lined_call(mesh, material, frequency, **tags):
    names = {"left": "left", "right": "right", "walls": ("bottom", "top", "outer"), **tags}
    return engine2d.solve_boundary_layer_acoustics(
        mesh, frequency=frequency, **{k: v for k, v in AIR.arguments(True).items() if k != "frequency"},
        prescribed_acoustic_pressure={names["left"]: 1.0}, specific_acoustic_impedance={names["right"]: 413.31576},
        slip_walls=names["walls"], porous_regions={"lining": material})


def test_q1_the_lined_duct_is_a_direct_engine_call():
    result = kept("lined", lined())
    for j, f in enumerate((250.0, 500.0, 1000.0, 2000.0)):
        direct = lined_call(result.mesh, by_hand(), f)
        assert direct.acoustic_pressure.tobytes() == result.arrays()["acoustic_pressure"][j].tobytes()
        assert direct.porous_dissipation_per_depth == result.power("porous_dissipation")[j]


@pytest.mark.parametrize("more", [{}, {"materials.foam.static_thermal_permeability": "3e-9 m^2"}])
def test_q1_the_tube_is_a_direct_engine_call(more):
    result = solve(tube(**more, **{"mesh.element_size": "5 mm", f"{SOUND}.frequency": "1 kHz"})) if more else kept("tube", tube())
    foam = FOAM.with_(heat=3e-9) if more else FOAM
    f = float(result.frequency[-1])
    names = result.mesh.region_names
    direct = engine3d.solve_acoustic_pressure_3d(
        result.mesh, frequency=f, mass_density={n: AIR.rho for n in names}, speed_of_sound={n: AIR.c for n in names},
        outward_normal_velocity={"z0": -1e-3}, porous_regions={"foam": by_hand(foam)})
    assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[-1].tobytes()
    assert direct.porous_dissipation == result.response["porous_dissipation"][-1]


# ---- Q2, Q3 the lined duct -----------------------------------------------------------------------------------

def test_q2_transmission_loss_against_mode_matching():
    result = kept("lined", lined())
    for f, loss in zip(result.frequency, result.transmission()[2]):
        exact = LinedDuct(FOAM, 20 * MM, 25 * MM, 200 * MM, AIR.at(frequency=f))
        print(f"{f:.0f} Hz: {loss:.4f} dB, mode matching {exact.transmission_loss:.4f}, one mode {exact.one_mode_loss:.3f}")
        assert abs(loss - exact.transmission_loss) <= 0.1


def test_q3_wavenumber_of_the_lining():
    """From the airway's mean pressure at three stations of a 400 mm lining, 160 mm and more from its ends."""
    features = f"{DUCT}.features"
    result = solve(lined(**{f"{DUCT}.domain.xmax": 520, f"{features}.1.w": 400, f"{features}.2.x": 460,
                            f"{SOUND}.frequency": {"unit": "Hz", "values": [1000, 2000]}}))
    mesh, points = result.mesh, np.linspace(0, 20 * MM, 41)
    from galerkin import _p2_geometry as p2
    grad, _area, _bary, _w, _p = p2.affine_geometry(mesh)
    centre, cells = mesh.nodes[mesh.triangles].mean(axis=1), p2.space(mesh).cells

    def mean(p, x):
        out = []
        for y in points:
            bary = 1 / 3 + np.einsum("tad,td->ta", grad, np.array([x, y]) - centre)
            t = np.argmax(bary.min(axis=1))
            out.append(p2.basis(bary[t:t + 1])[0] @ p[cells[t]])
        return np.trapezoid(out, points) / points[-1]

    for f, p in zip(result.frequency, result.acoustic_pressure):
        a, b, c = (mean(p, (60 + x) * MM) for x in (160, 200, 240))
        wave = np.arccos((a + c) / (2 * b)) / (40 * MM)
        whole, loss = errors_of(wave if wave.real > 0 else -wave, LinedDuct(FOAM, 20 * MM, 25 * MM, 0.4, AIR.at(frequency=f)).wave[0])
        print(f, whole, loss)
        assert whole <= 5e-3 and loss <= 1e-2


def test_q10_the_whole_duct_loses_as_much_as_its_half():
    """The run's mesh and its mirror image, solved as the full duct with foam on both sides."""
    result = kept("lined", lined())
    mesh, n = result.mesh, len(result.mesh.nodes)
    on_axis = mesh.nodes[:, 1] == 0
    other = np.where(on_axis, np.arange(n), n + np.cumsum(~on_axis) - 1)
    nodes = np.concatenate([mesh.nodes, mesh.nodes[~on_axis] * [1, -1]])
    tags = {k: np.concatenate([np.asarray(e), other[np.asarray(e)]]) for k, e in mesh.boundary_edges.items() if k != "bottom"}
    whole = Mesh(nodes, np.concatenate([mesh.triangles, other[mesh.triangles][:, ::-1]]), {}, tags, np.tile(mesh.regions, 2),
                 list(mesh.region_names))
    for f, half in zip(result.frequency, result.transmission()[2]):
        r = lined_call(whole, by_hand(), f, walls=("top", "outer"))
        edges = tags["left"]
        length = np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)
        middle = {tuple(e): len(nodes) + i for i, e in enumerate(r.edges.tolist())}
        p = r.acoustic_pressure
        mids = p[[middle[min(a, b), max(a, b)] for a, b in edges.tolist()]]
        mean = np.sum(length * (p[edges].sum(axis=1) + 4 * mids) / 6) / length.sum()
        v = r.acoustic_volume_velocity_per_depth["left"] / length.sum()
        arrives = length.sum() * abs((mean - ZC * v) / 2) ** 2 / (2 * ZC)
        loss = -10 * np.log10(r.impedance_absorbed_power_per_depth / arrives)
        print(f, loss / half - 1)
        assert loss == pytest.approx(half, rel=1e-9)


# ---- Q4, Q5, Q6 absorption -----------------------------------------------------------------------------------

@pytest.mark.parametrize("model", ["foam", "miki", "limp"])
def test_q4_the_impedance_tube(model):
    change = {"foam": {}, "miki": {f"{SOUND}.porous_regions.foam": {"model": "delany_bazley_miki", "gas": "air"}},
              "limp": {"materials.foam.frame_mass_density": "11.958 kg/m^3"}}[model]
    result = solve(tube(**change)) if change else kept("tube", tube())
    for f, got in zip(result.frequency, coefficients(result)):
        air = AIR.at(frequency=f)
        exact = share(stack_impedance([((LIMP if model == "limp" else FOAM).fluid(air) if model != "miki" else
                                        miki(FOAM.sigma, air)) + (24 * MM,)], air))
        print(model, f, got["value"] / exact - 1)
        assert got["value"] == pytest.approx(exact, rel=1e-2)
    unread = [d.path for d in result.doc.diagnostics if d.code == "I-UNUSED-PROPERTY"]
    assert len(unread) == (4 if model == "miki" else 0)


def layer(dimension, **changes):
    """24 mm of foam behind 30 mm of air on a rigid wall, 6 mm wide, driven at ``bottom``."""
    axial = dimension == "axisymmetric"
    component = {"dimension": dimension, "length_unit": "mm", "domain": {"xmin": 0, "xmax": 6, "ymin": 0, "ymax": 54},
                 "background": {"material": "air"}, "features": [
                     {"name": "lining", "type": "rect", "x": 0, "y": 30, "w": 6, "h": 24, "material": "foam"}]}
    tree = edited(examples.EXAMPLES["porous_lined_duct"], {
        "geometry.components": {"layer": component if axial else {**component, "depth": None}}, "mesh.element_size": "3 mm",
        f"{SOUND}.slip_walls": ["right", "top"] + ([] if axial else ["left"]), f"{SOUND}.specific_acoustic_impedance": None,
        f"{SOUND}.prescribed_acoustic_pressure": None, f"{SOUND}.transmission": None, f"{SOUND}.absorption": {"at": "bottom"},
        f"{SOUND}.outward_normal_velocity": {"bottom": "-1 mm/s"}, f"{SOUND}.frequency": {"unit": "kHz", "values": [0.5, 1, 2]}})
    return edited(tree, changes)


@pytest.mark.parametrize("dimension", ["2d", "axisymmetric"])
def test_q5_a_layer_in_2d(dimension):
    result = kept(dimension, layer(dimension))
    for f, got in zip(result.frequency, coefficients(result)):
        air = AIR.at(frequency=f)
        exact = share(stack_impedance([(*plain(air), 30 * MM), (*FOAM.fluid(air), 24 * MM)], air))
        print(dimension, f, got["value"] / exact - 1)
        assert got["value"] == pytest.approx(exact, rel=1e-3)
    pressed = solve(layer(dimension, **{f"{SOUND}.outward_normal_velocity": None,
                                        f"{SOUND}.prescribed_acoustic_pressure": {"bottom": "1 Pa"}}))
    assert [a["value"] for a in coefficients(pressed)] == pytest.approx([a["value"] for a in coefficients(result)], rel=1e-9)


def test_q6_power():
    row = lambda r: [r.power(n) for n in ("acoustic_input_power", "viscous_dissipation", "thermal_dissipation",
                                          "impedance_absorbed_power", "porous_dissipation")]
    given, *spent = row(kept("lined", lined()))
    assert np.abs(sum(spent) / given - 1).max() <= 1e-10 and spent[-1].min() > 0
    result = kept("tube", tube())
    mean = result.response["acoustic_pressure"][:, np.unique(result.mesh.tagged_faces["z0"])].mean(axis=1)
    arrives = 1e-4 * np.abs((mean + ZC * 1e-3) / 2) ** 2 / (2 * ZC)
    for lost, incident, a in zip(result.summary()["frequencies"], arrives, coefficients(result)):
        assert lost["porous_dissipation"]["value"] / incident == pytest.approx(a["value"], rel=1e-2)


# ---- Q7 units and scaling ------------------------------------------------------------------------------------

def test_q7_units_and_scaling():
    one = kept("2d", layer("2d"))
    component = layer("2d")["geometry"]["components"]["layer"]
    metres = {**component, "length_unit": "m", "domain": {"xmin": 0, "xmax": 0.006, "ymin": 0, "ymax": 0.054},
              "features": [{**component["features"][0], "y": 0.03, "w": 0.006, "h": 0.024}]}
    ratio = lambda tree, scale=1.0: np.abs(solve(tree).acoustic_pressure / one.acoustic_pressure / scale - 1).max()
    assert ratio(layer("2d", **{"geometry.components.layer": metres})) <= 1e-10
    assert ratio(layer("2d", **{"materials.foam.airflow_resistivity": "18.709 kPa s/m^2"})) <= 1e-12
    assert ratio(layer("2d", **{f"{SOUND}.outward_normal_velocity.bottom": "-2 mm/s"}), 2.0) <= 1e-12


# ---- Q8 refusals and warnings --------------------------------------------------------------------------------

def refusal(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree).validate()
    return caught.value


P2, P3, FOAM_AT = f"{SOUND}.porous_regions.lining", f"{SOUND}.porous_regions.foam", "materials.foam"
COLD = {k: v for k, v in TUBE["physics"]["sound"]["porous_regions"]["foam"].items() if k != "ambient_temperature"}
REFUSED = [
    (lined, {f"{SOUND}.porous_regions": {"wool": {"model": "delany_bazley_miki", "gas": "air"},
                                         "lining": {"model": "delany_bazley_miki", "gas": "air"}}}, f"{SOUND}.porous_regions.wool",
     "E-SELECTION-UNKNOWN"),
    (lined, {f"{SOUND}.porous_regions": None}, f"{SOUND}.porous_regions", "E-KEY-MISSING"),
    (tube, {f"{SOUND}.porous_regions": None}, f"{SOUND}.porous_regions", "E-KEY-MISSING"),
    (lined, {f"{P2}.model": "biot"}, f"{P2}.model", None),
    (lined, {f"{P2}.model": None}, f"{P2}.model", None),
    (lined, {f"{P2}.gas": None}, f"{P2}.gas", None),
    (tube, {f"{P3}.gas": "steam"}, f"{P3}.gas", "E-MATERIAL-UNKNOWN"),
    (tube, {f"{P3}.gas": "foam"}, f"{P3}.gas", "E-CONTRACT"),
    (lined, {f"{P2}.gas": "foam"}, f"{P2}.gas", "E-CONTRACT"),
    (tube, {"materials.air.thermal_conductivity": None}, "materials.air.thermal_conductivity", "E-PROPERTY-MISSING"),
    (lined, {f"{FOAM_AT}.tortuosity": None}, f"{FOAM_AT}.tortuosity", "E-PROPERTY-MISSING"),
    (lined, {f"{FOAM_AT}.airflow_resistivity": None}, f"{FOAM_AT}.airflow_resistivity", "E-PROPERTY-MISSING"),
    (lined, {f"{FOAM_AT}.porosity": 1.2}, f"{FOAM_AT}.porosity", None),
    (lined, {f"{FOAM_AT}.porosity": 0}, f"{FOAM_AT}.porosity", None),
    (lined, {f"{FOAM_AT}.tortuosity": 0.9}, f"{FOAM_AT}.tortuosity", None),
    (lined, {f"{FOAM_AT}.airflow_resistivity": "-1 Pa s/m^2"}, f"{FOAM_AT}.airflow_resistivity", None),
    (lined, {f"{FOAM_AT}.mass_density": "10 kg/m^3"}, f"{FOAM_AT}.mass_density", "E-CONTRACT"),
    (tube, {f"{FOAM_AT}.speed_of_sound": "343 m/s"}, f"{FOAM_AT}.speed_of_sound", "E-CONTRACT"),
    (lined, {f"{SOUND}.wall_model": "resolved"}, f"{SOUND}.porous_regions", "E-CONTRACT"),
    (lined, {f"{P2}.ambient_temperature": "293.15 K"}, f"{P2}.ambient_temperature", "E-CONTRACT"),
    (tube, {P3: COLD}, f"{P3}.ambient_temperature", "E-KEY-MISSING"),
    (tube, {f"{P3}.ambient_temperature": "20 K"}, P3, "E-DOMAIN"),
    (tube, {"materials.air.speed_of_sound": "1482 m/s", "materials.air.mass_density": "998 kg/m^3"}, P3, "E-DOMAIN"),
    (tube, {f"{SOUND}.narrow_ducts": {"foam": {"cross_section": "slit", "gap": "20 um", "ambient_temperature": "293.15 K"}},
            "materials.foam.dynamic_viscosity": "1.8e-5 Pa s", "materials.foam.thermal_conductivity": "0.026 W/(m K)",
            "materials.foam.specific_heat_capacity": "1006 J/(kg K)"}, P3, "E-CONTRACT"),
    (tube, {f"{SOUND}.absorption.at": "z1"}, f"{SOUND}.absorption.at", "E-CONTRACT"),
    (tube, {f"{SOUND}.outward_normal_velocity": {"z1": "1 mm/s"}, f"{SOUND}.prescribed_acoustic_pressure": {"z0": "1 Pa"}},
     f"{SOUND}.absorption.at", "E-CONTRACT"),
    (tube, {f"{SOUND}.type": "acoustics.modes3d", f"{SOUND}.frequency": None, f"{SOUND}.outward_normal_velocity": None,
            f"{SOUND}.mode_count": 2}, f"{SOUND}.porous_regions", "E-CONTRACT"),
]


@pytest.mark.parametrize("make,changes,path,code", REFUSED)
def test_q8_refused_before_meshing(make, changes, path, code):
    error = refusal(make(**changes))
    found = [(error.path, error.code)] + [(d.path, d.code) for d in getattr(error, "diagnostics", ())]
    assert any(p == path and code in (None, c) for p, c in found), (str(error), found)


@pytest.mark.parametrize("make,at", [(lined, P2), (tube, P3)])
def test_q8_the_range_of_the_fit_at_every_frequency(make, at):
    fit = {at: {"model": "delany_bazley_miki", "gas": "air"}}
    tree = lambda *f: make(**fit, **{f"{SOUND}.frequency": {"unit": "Hz", "values": list(f)}})
    error = refusal(tree(1000, 120))
    assert (error.path, error.code) == (at, "E-DOMAIN")
    assert "120 Hz" in str(error) and "frequency / airflow_resistivity" in str(error)
    for f, warned in ((150, True), (200, False), (18000, False), (19000, True)):
        doc = Document.from_dict(tree(1000, f))
        doc.validate()
        found = [d for d in doc.diagnostics if d.code == "W-POROUS-RANGE"]
        assert len(found) == warned and all(d.path == at and f"at {f} Hz" in str(d.message) and
                                            "frequency / airflow_resistivity" in str(d.message) for d in found)


def test_q8_parameters_in_a_wrong_unit_warn():
    for change in ({f"{FOAM_AT}.airflow_resistivity": "18.709 Pa s/m^2"}, {f"{FOAM_AT}.frame_mass_density": "0.012 kg/m^3"},
                   {"materials.air.thermal_conductivity": "25.87 W/(m K)"}):
        doc = Document.from_dict(lined(**change))
        doc.validate()
        found = [d for d in doc.diagnostics if d.code == "W-POROUS-RANGE"]
        assert found and all("check the unit" in str(d.message) and d.path == P2 for d in found)


def test_q8_lengths_in_the_wrong_order_warn():
    doc = Document.from_dict(lined(**{f"{FOAM_AT}.viscous_characteristic_length": "200 um"}))
    doc.validate()
    assert codes(doc) == ["W-POROUS-RANGE"]


@pytest.mark.parametrize("make,region,size,limit", [
    (lambda **k: layer("2d", **k), "lining", 3, 1.0), (tube, "foam", 5, 0.3)])
def test_q8_mesh_warning_at_the_highest_frequency(make, region, size, limit):
    """The size to use is named; just enough and just too much, by the frequency."""
    def result(top):
        return solve(make(**{"mesh.element_size": f"{size} mm", f"{SOUND}.frequency": {"unit": "Hz", "values": [top, 100]}}))

    mesh = result(500).mesh
    cells = np.asarray(mesh.tets if hasattr(mesh, "tets") else mesh.triangles)[mesh.regions == mesh.region_names.index(region)]
    q = mesh.nodes[cells]
    edge = max(np.linalg.norm(q[:, i] - q[:, j], axis=1).max() for i in range(q.shape[1]) for j in range(i))

    def step(f):
        rho, bulk = FOAM.fluid(AIR.at(frequency=f))
        return abs(2 * np.pi * f * np.sqrt(rho / bulk)) * edge / limit

    low, high = 10.0, 1e5
    for _ in range(50):
        middle = np.sqrt(low * high)
        low, high = (middle, high) if step(middle) < 1 else (low, middle)
    for f, warned in ((0.98 * low, 0), (1.02 * low, 1)):
        found = [d for d in result(round(f, 3)).doc.diagnostics if d.code == "W-POROUS-MESH"]
        assert len(found) == warned and all(d.path == "mesh.element_size" and repr(region) in str(d.message) for d in found)


def wide(width, frequency, **changes):
    """The planar layer, ``width`` mm wide."""
    component = layer("2d")["geometry"]["components"]["layer"]
    component["domain"]["xmax"] = component["features"][0]["w"] = width
    return layer("2d", **{"geometry.components.layer": component, f"{SOUND}.frequency": frequency, **changes})


def test_q8_a_pressure_that_varies_gives_no_number():
    """Foam over half the width only: the sound at the drive, 30 mm away, is not plane; over all of it, it is."""
    tree = wide(60, "2 kHz")
    even = solve(tree)
    assert coefficients(even)[0] is not None and codes(even.doc) == []
    tree["geometry"]["components"]["layer"]["features"][0]["w"] = 30
    tree["mesh"]["element_size"] = "4 mm"
    uneven = solve(tree)
    assert coefficients(uneven) == [None]
    (found,) = [d for d in uneven.doc.diagnostics if d.code == "W-ABSORPTION-PLANE-WAVE"]
    assert found.path == f"{SOUND}.absorption" and "differs from its mean" in str(found.message)


@pytest.mark.parametrize("make,cut_on", [
    (lambda f: wide(60, f), AIR.c / 0.12),
    (lambda f: layer("axisymmetric", **{f"{SOUND}.frequency": f, "mesh.element_size": "2 mm"}), 3.8317059702 * AIR.c / (2 * np.pi * 6e-3)),
    (lambda f: tube(**{f"{SOUND}.frequency": f, "mesh.element_size": "1 mm"}), AIR.c / 0.02)])
def test_q8_above_the_first_cut_on_the_number_comes_with_a_warning(make, cut_on):
    for f, warned in ((0.99 * cut_on, 0), (1.01 * cut_on, 1)):
        result = solve(make(f"{f:.6f} Hz"))
        found = [str(d.message) for d in result.doc.diagnostics if d.code == "W-ABSORPTION-PLANE-WAVE"]
        assert coefficients(result)[0] is not None
        assert len(found) == warned and all("first cut-on" in m for m in found)
        assert result.summary()["absorption"]["cut_on_frequency"]["value"] == pytest.approx(cut_on, rel=5e-3)


def test_q8_absorption_boundary_after_meshing():
    """On the foam itself, bent, and two faces under one name."""
    on_foam = layer("2d", **{f"{SOUND}.outward_normal_velocity": {"top": "-1 mm/s"}, f"{SOUND}.absorption.at": "top",
                             f"{SOUND}.slip_walls": ["left", "right", "bottom"]})
    two = {"ends": {"boundary": {"any": ["domain.left", "domain.right"]}}}
    faces = layer("2d", **{"geometry.components.layer.selections": two, f"{SOUND}.outward_normal_velocity": {"ends": "-1 mm/s"},
                           f"{SOUND}.absorption.at": "ends", f"{SOUND}.slip_walls": ["top", "bottom"]})
    sideways = layer("axisymmetric", **{f"{SOUND}.outward_normal_velocity": {"right": "-1 mm/s"}, f"{SOUND}.absorption.at": "right",
                                        f"{SOUND}.slip_walls": ["top", "bottom"]})
    solid = tube(**{f"{SOUND}.outward_normal_velocity": {"z1": "-1 mm/s"}, f"{SOUND}.absorption.at": "z1"})
    for tree, words in ((on_foam, "porous region"), (faces, "one straight boundary"), (sideways, "right angles to the axis"),
                        (solid, "porous or narrow region")):
        with pytest.raises(DocumentError, match=words) as caught:
            solve(tree)
        assert caught.value.path == f"{SOUND}.absorption.at"


# ---- Q9 files ------------------------------------------------------------------------------------------------

def test_q9_saved_files(tmp_path):
    for name, tree in (("lined", lined()), ("tube", tube())):
        result = kept(name, tree)
        out = Path(result.save(tmp_path / name) or tmp_path / name)
        read = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        assert read == json.loads(results_common.dumps_summary(result.summary()))
        with np.load(out / "fields.npz") as fields:
            assert fields["acoustic_pressure"].tobytes() == np.ascontiguousarray(result.acoustic_pressure).tobytes()
        region, material = ("lining", "lining") if name == "lined" else ("foam", "foam")
        fluids = read["porous_regions"][region]["effective_fluid"]
        for f, row in zip(result.frequency, fluids):
            rho, bulk = by_hand().effective_fluid(frequency=f, mass_density=AIR.rho, speed_of_sound=AIR.c)
            assert complex(row["mass_density"]["re"], row["mass_density"]["im"]) == rho
            assert complex(row["bulk_modulus"]["re"], row["bulk_modulus"]["im"]) == bulk


def test_q9_every_quantity_a_summary_echoes_is_a_result():
    """The rule of test_units_closure.py, whose run over all examples needs meshloom; with the optional parameters too."""
    from physmat import units

    def echoed(tree):
        items = tree.items() if isinstance(tree, dict) else enumerate(tree) if isinstance(tree, list) else ()
        for key, value in items:
            if isinstance(value, dict) and "unit" in value:
                yield key
            else:
                yield from echoed(value)

    more = {"materials.foam.static_thermal_permeability": "3e-9 m^2", "materials.foam.frame_mass_density": "12 kg/m^3",
            "mesh.element_size": "5 mm", f"{SOUND}.frequency": "1 kHz"}
    known = 0
    for result in (kept("lined", lined()), solve(tube(**more))):
        for key in echoed(result.summary()):
            try:
                quantity = units.quantity(key)
            except units.UnitError:
                continue
            assert "result" in quantity.places, key
            known += 1
    assert known > 30


def test_q9_a_document_without_the_keys_has_no_new_ones():
    plain_tube = json.loads((ROOT / "examples" / "simcase" / "acoustic_duct.json").read_text(encoding="utf-8"))
    slit = examples.EXAMPLES["thermoviscous_microphone_gap"]
    for tree in (plain_tube, slit):
        text = json.dumps(solve(tree).summary())
        assert "porous" not in text and "absorption" not in text


def test_the_cut_on_of_a_rectangular_face():
    from galerkin.mesh3d import box_mesh
    box = box_mesh(1.0, 3e-2, 2e-2, 1, 6, 4)
    assert porous.face_cut_on(box.nodes, box.tagged_faces["x0"], AIR.c) == pytest.approx(AIR.c / 6e-2, rel=2e-3)
    assert porous.face_cut_on(box.nodes, np.concatenate([box.tagged_faces["x0"], box.tagged_faces["x1"]]), AIR.c) is None
    assert porous.face_cut_on(box.nodes, np.concatenate([box.tagged_faces["x0"], box.tagged_faces["y0"]]), AIR.c) is None


def test_the_shipped_file_is_the_example():
    text = (ROOT / "examples" / "simcase" / "porous_lined_duct.json").read_text(encoding="utf-8")
    assert json.loads(text) == examples.EXAMPLES["porous_lined_duct"]


# ---- review 2026-12-23: the absorption coefficient with a second source -------------------------------------

@pytest.mark.parametrize("make,other", [
    (lambda v: tube(**{f"{SOUND}.outward_normal_velocity": {"z0": "-1 mm/s", "z1": v}}), "outward_normal_velocity.z1"),
    (lambda v: layer("2d", **{f"{SOUND}.slip_walls": ["right", "left"],
                              f"{SOUND}.outward_normal_velocity": {"bottom": "-1 mm/s", "top": v}}),
     "outward_normal_velocity.top")])
@pytest.mark.parametrize("value", ["1 mm/s", "-1 mm/s"])
def test_a_second_source_refuses_the_absorption_coefficient(make, other, value):
    """With 1 mm/s more at the tube's far end the coefficient read 0.660, 0.665, 0.679 for 0.207, 0.464, 0.797; with
    -1 mm/s, 0.023, -0.013, -1.079; no diagnostic. A second nonzero drive is refused before meshing."""
    error = refusal(make(value))
    assert error.code == "E-CONTRACT" and error.path == f"{SOUND}.absorption.at", (error.code, error.path)
    assert other in str(error) and "the only source" in str(error)


def test_a_pressure_release_elsewhere_keeps_the_absorption_coefficient():
    """0 Pa is a boundary condition, not a source: the layer behind a pressure-release top still gives its number."""
    result = solve(layer("2d", **{f"{SOUND}.slip_walls": ["right", "left"],
                                  f"{SOUND}.prescribed_acoustic_pressure": {"top": "0 Pa"}}))
    assert all(a is not None for a in coefficients(result))


# ---- review 2026-12-23: a pressure-driven absorption boundary checks the normal velocity --------------------

def _uneven(**changes):
    tree = wide(60, "2 kHz", **changes)
    tree["geometry"]["components"]["layer"]["features"][0]["w"] = 30
    tree["mesh"]["element_size"] = "4 mm"
    return tree


PRESSED = {f"{SOUND}.outward_normal_velocity": None, f"{SOUND}.prescribed_acoustic_pressure": {"bottom": "1 Pa"}}


def test_a_pressure_driven_boundary_before_half_a_lining_gives_no_number():
    """A prescribed pressure is uniform by definition, so the pressure check could not fire: with foam over half the
    width the coefficient read 0.502, and with the drive 2 mm before it 0.235 and 0.500 at 1 and 2 kHz, no warning (the
    velocity-driven document gives null). The normal velocity is checked there instead."""
    near = _uneven(**PRESSED)
    component = near["geometry"]["components"]["layer"]
    component["domain"]["ymax"], component["features"][0]["y"] = 26, 2
    near = edited(near, {f"{SOUND}.frequency": {"unit": "kHz", "values": [1, 2]}, "mesh.element_size": "1 mm"})
    for tree, count in ((_uneven(**PRESSED), 1), (near, 2)):
        result = solve(tree)
        assert coefficients(result) == [None] * count
        found = [str(d.message) for d in result.doc.diagnostics if d.code == "W-ABSORPTION-PLANE-WAVE"]
        assert len(found) == count and all("normal velocity on 'bottom' differs from its mean" in m for m in found)


def test_a_coarse_mesh_is_named_as_a_reason_for_an_uneven_velocity():
    """A plane wave in a plain duct: at 8 kHz elements of 4 mm leave the velocity 1.7 % uneven, which was called "not a plane
    wave". What the message advises works: a finer mesh, or a velocity drive on the same mesh."""
    def duct(size, drive):
        component = "geometry.components.layer"
        return solve(layer("2d", **{f"{component}.domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 84}, f"{component}.features.0.y": 60,
                                    f"{component}.features.0.w": 20, "mesh.element_size": size, f"{SOUND}.frequency": "8 kHz", **drive}))
    coarse = duct("4 mm", PRESSED)
    (message,) = [str(d.message) for d in coarse.doc.diagnostics if d.code == "W-ABSORPTION-PLANE-WAVE"]
    assert coefficients(coarse) == [None]
    assert "or the mesh is too coarse" in message and "refine the mesh, or drive it with outward_normal_velocity" in message
    air = AIR.at(frequency=8000.0)
    exact = share(stack_impedance([(*plain(air), 60 * MM), (*FOAM.fluid(air), 24 * MM)], air))
    for result in (duct("2 mm", PRESSED), duct("4 mm", {})):
        assert not [d for d in result.doc.diagnostics if d.code == "W-ABSORPTION-PLANE-WAVE"]
        assert coefficients(result)[0]["value"] == pytest.approx(exact, rel=1e-3)


def test_the_normal_velocity_along_a_pressure_boundary_is_the_engines_mean():
    """The velocity the check reads, grad p / (i omega rho) of the P2 pressure, has the engine's mean volume velocity
    (measured: 4e-4 relative at 2 kHz on the 3 mm layer), and is within 1e-3 of the plane wave's at every point."""
    from simcase import acoustics_thermoviscous2d as kind
    result = solve(layer("2d", **PRESSED))
    b = kind._kernel(result.mesh, result.entry, result.axisymmetric)
    index = next(v for (_k, name), v in b.groups.items() if name == "bottom")
    points, weight = result.normal_velocity_into(b, index), b.measure[index].ravel()
    engine = -result.boundary_means()["bottom"][1]
    for j in range(len(result.frequency)):
        mean = points[j] @ weight / weight.sum()
        assert abs(mean / engine[j] - 1) <= 1e-3, (result.frequency[j], mean, engine[j])
        assert np.abs(points[j] - mean).max() <= 1e-3 * abs(mean)


def test_the_resolved_model_says_that_a_pressure_driven_boundary_is_not_checked():
    """With no-slip walls the velocity across a pressure-driven end has the wall profile, so the velocity check cannot
    tell a plane wave there: the number is kept, with a warning that the check was not made."""
    tree = json.loads((ROOT / "examples" / "simcase" / "thermoviscous_slit.json").read_text(encoding="utf-8"))
    name = next(iter(tree["physics"]))
    tree["physics"][name]["absorption"] = {"at": "left"}
    tree["physics"][name].pop("transmission")
    result = solve(tree)
    assert all(a is not None for a in coefficients(result))
    (found,) = [str(d.message) for d in result.doc.diagnostics if d.code == "W-ABSORPTION-PLANE-WAVE"]
    assert "is not checked" in found and "outward_normal_velocity" in found


# ---- review 2026-12-23: the command line prints and counts the run's warnings ---------------------------------

def test_the_command_line_prints_the_coefficient_and_counts_the_runs_warnings(tmp_path, capsys):
    """`simcase run` printed neither the 3D coefficient nor the warnings the run raised, and --strict ended with 0
    (only W-P1-LOCKING was counted as a warning of the run). Above the tube's cut-on the run warns. (These warnings sit
    on `absorption` and the porous region, where a 0.3 document has no `accept`.)"""
    from simcase.cli import main
    tree = tube(**{f"{SOUND}.frequency": "18 kHz"})
    checked = Document.from_dict(tree)
    checked.validate()
    raised = sorted({d.code for d in solve(tree).doc.diagnostics if d.severity == "warning"}
                    - {d.code for d in checked.diagnostics if d.severity == "warning"})
    assert "W-ABSORPTION-PLANE-WAVE" in raised
    plain = tmp_path / "plain.json"
    plain.write_text(json.dumps(tree), encoding="utf-8")
    assert main(["run", str(plain), "--out", str(tmp_path / "plain_out")]) == 0
    out = capsys.readouterr().out
    assert "absorption coefficient " in out and "porous dissipation " in out
    assert "warnings raised by the run:" in out and "W-ABSORPTION-PLANE-WAVE" in out
    assert main(["run", "--strict", str(plain), "--out", str(tmp_path / "strict_out")]) == 3
    assert (tmp_path / "strict_out" / "summary.json").exists()


# ---- review 2026-12-23: the plane-wave check at a node of the standing wave ---------------------------------

@pytest.mark.parametrize("quarter,drive", [(1, {}), (2, PRESSED)])
def test_a_plane_wave_at_a_node_still_gives_its_number(quarter, drive):
    """54 mm of air on a rigid end, no foam: at c / 4L the velocity-driven boundary is a pressure node, at c / 2L the
    pressure-driven one a velocity node. The spread was divided by the near-zero mean (27,200 % at the pressure node)
    and gave null with "not a plane wave"; over the incident amplitude |p + rho c v| / 2 the wave is plane, and
    nothing is absorbed."""
    tree = layer("2d", **{f"{SOUND}.porous_regions": None, **drive,
                          f"{SOUND}.frequency": f"{quarter * AIR.c / (4 * 0.054):.6f} Hz"})
    tree["geometry"]["components"]["layer"]["features"] = []
    result = solve(tree)
    (a,) = coefficients(result)
    assert a is not None and abs(a["value"]) <= 1e-9, a
    assert [d.code for d in result.doc.diagnostics if d.code == "W-ABSORPTION-PLANE-WAVE"] == []


# ---- review 2026-12-23: what the coefficient counts as absorbed ----------------------------------------------

def test_the_coefficient_counts_every_loss_beyond_the_boundary():
    """1 - |R|^2 counts all the sound that does not come back, not only the foam's: 300 mm of empty 6 mm channel
    absorbs 0.131 at 500 Hz through its no-slip walls (0 with slip walls), and a rho c end absorbs all of it."""
    def empty(**changes):
        tree = layer("2d", **{f"{SOUND}.porous_regions": None, f"{SOUND}.frequency": "500 Hz",
                              "mesh.element_size": "2 mm", **changes})
        component = tree["geometry"]["components"]["layer"]
        component["features"], component["domain"]["ymax"] = [], 300
        return tree
    walls = coefficients(solve(empty(**{f"{SOUND}.slip_walls": ["top"]})))[0]["value"]
    slip = coefficients(solve(empty()))[0]["value"]
    open_end = coefficients(solve(empty(**{f"{SOUND}.slip_walls": ["right", "left"],
                                           f"{SOUND}.specific_acoustic_impedance": {"top": f"{ZC} Pa s/m"}})))[0]["value"]
    assert walls == pytest.approx(0.131, abs=1e-3) and abs(slip) <= 1e-9 and open_end == pytest.approx(1, abs=1e-9)


# ---- review 2026-12-23: accept on absorption and on a porous region ------------------------------------------

def test_accept_on_absorption_and_on_a_porous_region_acknowledges_their_warnings(tmp_path):
    """The run's warnings on `absorption` and on a porous region had no accept, so --strict could never pass them.
    Each object takes `accept` {code: reason} as other objects do; --strict passes once both are acknowledged."""
    from simcase.cli import main
    tree = tube(**{f"{SOUND}.frequency": "18 kHz"})
    plain = solve(tree)
    late = {d.code: d.path for d in plain.doc.diagnostics if d.severity == "warning"}
    assert {"W-ABSORPTION-PLANE-WAVE", "W-POROUS-MESH"} <= set(late)
    accepted = edited(tree, {f"{SOUND}.absorption.accept": {"W-ABSORPTION-PLANE-WAVE": "above the cut-on on purpose"},
                             f"{P3}.accept": {"W-POROUS-MESH": "a coarse check of the route"},
                             f"{SOUND}.accept": {"W-WAVELENGTH-MESH": "the gas beside it is as coarse"}})
    result = solve(accepted)
    reasons = {d.code: d.acknowledged for d in result.doc.diagnostics if d.severity == "warning"}
    assert reasons["W-ABSORPTION-PLANE-WAVE"] == "above the cut-on on purpose"
    assert reasons["W-POROUS-MESH"] == "a coarse check of the route"
    for name, data, code in (("plain", tree, 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert main(["run", "--strict", str(path), "--out", str(tmp_path / f"{name}_out")]) == code, name


# ---- a frame that a wall would move ----------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["2d", "axisymmetric", "3d"])
def test_a_wall_that_drives_an_absorber_is_reported(name):
    """The driven end moved from the gas to the foam; a second, resting end on the foam says nothing. The shipped documents do not
    warn."""
    region = P3 if name == "3d" else f"{SOUND}.porous_regions.lining"
    gas, foam = ("z0", "z1") if name == "3d" else ("bottom", "top")
    base = {f"{SOUND}.absorption": None}
    make = tube if name == "3d" else lambda **changes: layer(name, **changes)
    slip = {} if name == "3d" else {f"{SOUND}.slip_walls": [w for w in make()["physics"]["sound"]["slip_walls"] if w != "top"]}
    found = lambda tree: [(d.path, d.acknowledged) for d in solve(tree).doc.diagnostics if d.code == "W-POROUS-FRAME"]
    assert found(make()) == []
    assert found(make(**base, **slip, **{f"{SOUND}.outward_normal_velocity": {gas: "-1 mm/s", foam: "0 m/s"}})) == []
    driven = make(**base, **slip, **{f"{SOUND}.outward_normal_velocity": {foam: "-1 mm/s"}})
    if name != "3d":
        driven["physics"]["sound"]["slip_walls"].append("bottom")
    assert found(driven) == [(region, None)]
    assert found(edited(driven, {f"{region}.accept": {"W-POROUS-FRAME": "gas is blown in"}})) == [(region, "gas is blown in")]


def test_the_shipped_documents_do_not_warn_of_a_frame():
    for tree in (lined(), tube(), examples.EXAMPLES["perforated_lined_duct"]):
        assert not [d for d in solve(tree).doc.diagnostics if d.code == "W-POROUS-FRAME"]
