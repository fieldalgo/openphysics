# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.thin_film2d``: the registered criteria T1 to T13 of the document kind (docs/packages/simcase/thin_film2d.md)."""
import copy
import json
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

from galerkin import thin_film as tf
from simcase import Document, examples, run
from simcase import thin_film2d as kind
from simcase.diagnostics import DocumentError

ROOT = Path(__file__).resolve().parents[2]
SIDES = ("left", "right", "bottom", "top")
P = "physics.f"


def document(entry, domain=(0, 10, 0, 6), unit="mm", size="1 mm", features=None, materials=None, controls=None, **fluid):
    """A film document; every region is ``oil`` unless ``features`` say otherwise."""
    x0, x1, y0, y1 = domain
    comp = {"dimension": "2d", "length_unit": unit, "depth": None, "domain": {"xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1},
            "background": {"material": "oil"}}
    if features:
        comp["features"] = features
    mesh = {"element_size": size}
    if controls:
        mesh["controls"] = controls
    return {"openphysics": "0.3", "name": "film", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"oil": {"source": "test", "dynamic_viscosity": "0.02 Pa s", **fluid}, **(materials or {})},
            "physics": {"f": {"type": "flow.thin_film2d", **entry}}, "mesh": mesh, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


SLEEVE = [{"name": "sleeve", "type": "rect", "x": 4, "y": 0, "w": 6, "h": 6, "material": "thin"}]
THIN = {"thin": {"source": "test", "dynamic_viscosity": "0.01 Pa s"}}
UNIFORM = {"type": "uniform", "gap": "20 um"}
LINEAR = {"type": "linear", "gap": "40 um", "gradient": [-0.002, 0.0005]}
JOURNAL = {"type": "journal", "radius": "2 mm", "radial_clearance": "20 um", "eccentricity_ratio": 0.6, "smallest_gap_at": "6 mm"}
MOVING = {"lower": ["2 m/s", "0.1 m/s"], "upper": ["-0.5 m/s", "0 m/s"]}
OPEN = dict.fromkeys(SIDES, "0 Pa")


def liquid(gap=LINEAR, **more):
    return {"film": "liquid", "gap": gap, "wall_velocity": MOVING, "prescribed_pressure": OPEN, "cavitation_pressure": "0 Pa", **more}


def gas(gap=LINEAR, **more):
    return {"film": "gas", "gap": gap, "wall_velocity": MOVING, "absolute_pressure": "1 bar",
            "prescribed_pressure": {"left": "1 bar", "right": "1.2 bar", "top": "1 bar"}, **more}


def squeeze(gap=UNIFORM, **more):
    return {"film": "squeeze", "gap": gap, "absolute_pressure": "1 bar", "displacement": "10 nm", "frequency": "2 kHz",
            "vented_boundaries": ["left", "top"], **more}


def quiet(doc):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", tf.ThinFilmWarning)
        return run(Document.from_dict(doc), verbose=False)


# ---- T1 the document against the engine -------------------------------------------------------------------

def nodal_gap(gap, x, y):
    if gap["type"] == "uniform":
        return np.full(len(x), 20e-6)
    if gap["type"] == "linear":
        return 40e-6 + -0.002 * (x - 0.0) + 0.0005 * (y - 0.0)
    return 20e-6 * (1.0 - 0.6 * np.cos((x - 6e-3) / 2e-3))


WALLS = {"lower": (2.0, 0.1), "upper": (-0.5, 0.0)}
ZERO = dict.fromkeys(SIDES, 0.0)
LIQUID_SI = dict(wall_velocity=WALLS, prescribed_pressure=ZERO)
GAS_SI = dict(wall_velocity=WALLS, absolute_pressure=1e5, prescribed_pressure={"left": 1e5, "right": 1.2e5, "top": 1e5})
SQUEEZE_SI = dict(absolute_pressure=1e5, displacement=1e-8, frequency=2e3, vented_tags=("left", "top"))
SLIP = {"slip_model": "first-order", "mean_free_path": "68 nm", "accommodation_coefficient": 0.8}
SLIP_SI = dict(slip_model="first-order", mean_free_path=6.8e-8, accommodation_coefficient=0.8)
VEIJOLA, VEIJOLA_SI = {"slip_model": "veijola", "mean_free_path": "68 nm"}, dict(slip_model="veijola", mean_free_path=6.8e-8)
AIR = {"dynamic_viscosity": "1.8e-5 Pa s"}
CASES = {
    "liquid linear, default cavitation": (liquid(), {}, tf.solve_liquid_film, dict(LIQUID_SI, cavitation="mass-conserving", cavitation_pressure=0.0)),
    "liquid uniform, reynolds": (liquid(UNIFORM, cavitation="reynolds"), {}, tf.solve_liquid_film,
                                 dict(LIQUID_SI, cavitation="reynolds", cavitation_pressure=0.0)),
    "liquid journal, none": ({k: v for k, v in liquid(JOURNAL, cavitation="none").items() if k != "cavitation_pressure"}, {}, tf.solve_liquid_film,
                             dict(LIQUID_SI, cavitation="none")),
    "liquid journal, starved": (liquid(JOURNAL, prescribed_film_fraction={"left": 0.5}), {}, tf.solve_liquid_film,
                                dict(LIQUID_SI, cavitation="mass-conserving", cavitation_pressure=0.0, prescribed_film_fraction={"left": 0.5})),
    "gas linear": (gas(), AIR, tf.solve_gas_film, GAS_SI),
    "gas uniform, first order": (gas(UNIFORM, **SLIP), AIR, tf.solve_gas_film, dict(GAS_SI, **SLIP_SI)),
    "gas journal, veijola": (gas(JOURNAL, **VEIJOLA), AIR, tf.solve_gas_film, dict(GAS_SI, **VEIJOLA_SI)),
    "squeeze uniform": (squeeze(), AIR, tf.solve_squeeze_film, SQUEEZE_SI),
    "squeeze linear, first order": (squeeze(LINEAR, **SLIP), AIR, tf.solve_squeeze_film, dict(SQUEEZE_SI, **SLIP_SI)),
    "squeeze uniform, veijola": (squeeze(**VEIJOLA), AIR, tf.solve_squeeze_film, dict(SQUEEZE_SI, **VEIJOLA_SI)),
}


def equal(a, b):
    """Every field of two engine results, bit for bit."""
    for name in type(a).__dataclass_fields__:
        x, y = getattr(a, name), getattr(b, name)
        if hasattr(x, "items"):
            assert list(x) == list(y), name
            assert all(np.array_equal(x[k], y[k]) if x[k] is not None else y[k] is None for k in x), name
        else:
            assert (x is None and y is None) or np.array_equal(x, y), name


def direct(solve, mesh, gap, **arguments):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", tf.ThinFilmWarning)
        return solve(mesh, gap=gap, **arguments)


@pytest.mark.parametrize("case", CASES)
def test_t1_equals_the_engine(case):
    entry, fluid, solve, arguments = CASES[case]
    r = quiet(document(entry, **fluid))
    mu = 1.8e-5 if fluid else 0.02
    want = direct(solve, r.mesh, nodal_gap(entry["gap"], *r.mesh.nodes.T), dynamic_viscosity=mu, **arguments)
    equal(r.solved, want)
    s = r.summary()
    if entry["film"] == "squeeze":
        assert s["film_stiffness"]["value"] == want.film_stiffness and s["film_damping_coefficient"]["value"] == want.film_damping_coefficient
    else:
        assert s["force"]["value"] == want.force
        assert {t: v["value"] for t, v in s["outward_volumetric_flow_rate"].items()} == dict(want.outward_volumetric_flow_rate)


def test_t1_regions_have_their_own_gap_and_viscosity():
    gap = {"type": "per_region", "gap_per_region": {"background": "36 um", "sleeve": "20 um"}}
    r = quiet(document(liquid(gap), features=SLEEVE, materials=THIN))
    want = direct(tf.solve_liquid_film, r.mesh, {"background": 36e-6, "sleeve": 20e-6}, dynamic_viscosity={"background": 0.02, "sleeve": 0.01},
                  cavitation="mass-conserving", cavitation_pressure=0.0, **LIQUID_SI)
    equal(r.solved, want)
    assert r.solved.force > 0


# ---- T2, T3, T12 against references ------------------------------------------------------------------------

def bearing(first, last, smallest, half_length, size, cavitation, pressures, speed="1 m/s", eps=0.65):
    """R = 1 m, C = 1 mm, mu = 1e-6 Pa s, U = 1 m/s: pressures in mu omega (R/C)^2 = 1 Pa."""
    gap = {"type": "journal", "radius": "1 m", "radial_clearance": "1 mm", "eccentricity_ratio": eps, "smallest_gap_at": f"{smallest:.12f} m"}
    entry = {"film": "liquid", "gap": gap, "wall_velocity": {"lower": [speed, "0 m/s"]}, "prescribed_pressure": pressures,
             "cavitation": cavitation, "cavitation_pressure": "0 Pa"}
    return document(entry, domain=(round(first, 11), round(last, 11), 0, half_length), unit="m", size=f"{size:.12f} m", dynamic_viscosity="1e-6 Pa s")


def test_t2_published_bearing_from_two_documents():
    """Lund and Thomsen, two axial grooves, L/D = 1, eps = 0.650: S = 0.108, attitude 39.72 deg, side flow 0.516."""
    attitude = math.radians(39.72)
    ends = {"left": "0 Pa", "right": "0 Pa", "top": "0 Pa"}                                 # y = 0 is mid-length, sealed by symmetry
    pads = [quiet(bearing(a, b, attitude, 1, 0.04, "reynolds", ends))
            for a, b in ((math.radians(-80), math.radians(80)), (attitude + math.pi, math.radians(260)))]
    found = [r.bearing() for r in pads]
    along, across = (sum(b[k] for b in found) for k in ("load_along", "load_across"))
    load = math.hypot(along, across)
    number = 1e-6 / (2 * math.pi) * 2 * 1 / load * 1e6
    assert abs(number - 0.108) <= 0.03 * 0.108 + 0.0005
    assert math.degrees(-math.atan2(across, along)) == pytest.approx(39.72, abs=1.0)
    side = 2 * sum(r.solved.outward_volumetric_flow_rate["top"] for r in pads)
    assert side / 1e-3 == pytest.approx(0.516, rel=0.03)


def test_t12_default_cavitation_against_the_exact_front():
    """The long journal with a groove at the largest gap at 0.5, eps = 0.6. Reference: 1D quadrature, registered with the engine."""
    rupture, reformation = math.radians(213.85113463620658), math.radians(342.3557442924044)
    flow, along, across = 0.25085370125079354, -4.619137977484698, 7.542206581570777              # from the largest gap
    size = 2 * math.pi / 720
    doc = bearing(0, 2 * math.pi, math.pi, 0.035, size, "mass-conserving", {"left": "0.5 Pa", "right": "0.5 Pa"}, eps=0.6)
    r = quiet(doc)
    b, total = r.bearing(), math.hypot(along, across)
    assert abs(b["load_along"] / 0.035 + along) <= 1.2 * size * total and abs(b["load_across"] / 0.035 + across) <= 1.2 * size * total
    x = r.mesh.nodes[r.solved.cavitated, 0]
    assert abs(x.min() - rupture) <= 2 * size and abs(x.max() - reformation) <= 2 * size
    assert r.solved.outward_volumetric_flow_rate["right"] / 0.035 / 1e-3 == pytest.approx(flow, rel=5e-3)
    assert abs(r.solved.balance_residual) <= 1e-10
    assert not any("circumference" in m for m in r.film_warnings)


def blech(sigma, terms=1201):
    m2, n2 = np.meshgrid(np.arange(1, terms, 2.0) ** 2, np.arange(1, terms, 2.0) ** 2, indexing="ij")
    weight = 1 / (m2 * n2 * ((m2 + n2) ** 2 + sigma**2 / math.pi**4))
    return np.array([64 * sigma**2 / math.pi**8 * weight.sum(), 64 * sigma / math.pi**6 * ((m2 + n2) * weight).sum()])


def square_plate(sigma, size, rim=None):
    """A 1 mm square plate over 10 um at 1 bar; the frequency gives the squeeze number 12 mu omega a^2/(p_a h^2)."""
    frequency = sigma * 1e5 * 1e-10 / (12 * 1.8e-5 * 2 * math.pi * 1e-6)
    entry = squeeze({"type": "uniform", "gap": "10 um"}, vented_boundaries=list(SIDES), frequency=f"{frequency!r} Hz")
    more = {}
    if rim:
        more = {"features": [{"name": "core", "type": "rect", "x": 0.06, "y": 0.06, "w": 0.88, "h": 0.88, "material": "oil"}],
                "controls": [{"select": "background", "element_size": rim}]}
    r = quiet(document(entry, domain=(0, 1, 0, 1), size=size, **more, **AIR))
    s = r.solved
    scale = 1e-5 / (1e5 * 1e-6)
    return r, np.array([s.film_stiffness, 2 * math.pi * s.frequency * s.film_damping_coefficient]) * scale


def test_t3_squeezed_plate_against_blech():
    assert np.max(np.abs(square_plate(10.0, "0.03 mm")[1] / blech(10.0) - 1)) <= 5e-3


def test_t11_a_coarse_edge_layer_warns():
    coarse, _ = square_plate(1000.0, "0.015625 mm")
    assert any("edge layer" in m and "damping comes out low" in m for m in coarse.film_warnings)
    assert ["edge_layer"] == [w["code"] for w in coarse.summary()["film_warnings"] if "edge layer" in w["message"]]
    assert not any("edge layer" in m for m in square_plate(100.0, "0.015625 mm")[0].film_warnings)
    fine, got = square_plate(1000.0, "0.03 mm", rim="0.00390625 mm")
    assert not any("edge layer" in m for m in fine.film_warnings)
    assert np.max(np.abs(got / blech(1000.0) - 1)) <= 5e-3


@pytest.mark.parametrize("model, accommodation", [("none", None), ("first-order", None), ("first-order", 0.8), ("veijola", None)])
def test_the_edge_layer_uses_the_engines_slip_law(model, accommodation):
    gaps = np.array([1e-7, 1e-6, 1e-5])
    want = tf._Slip(model, 68e-9, accommodation, 1e5).factor(np.full(3, 1e5), gaps)[0]
    assert np.max(np.abs(kind.slip_factor(model, 68e-9 / gaps, accommodation) / want - 1)) <= 1e-14


# ---- T4 units ------------------------------------------------------------------------------------------------

def test_t4_other_units_give_the_same_film():
    a = quiet(document(gas(JOURNAL, **SLIP), **AIR))
    other = gas({"type": "journal", "radius": "0.002 m", "radial_clearance": "0.02 mm", "eccentricity_ratio": 0.6, "smallest_gap_at": "6000 um"},
                slip_model="first-order", mean_free_path="0.068 um", accommodation_coefficient=0.8, absolute_pressure="100 kPa",
                prescribed_pressure={"left": "100 kPa", "right": "0.12 MPa", "top": "100000 Pa"},
                wall_velocity={"lower": ["2000 mm/s", "100 mm/s"], "upper": ["-500 mm/s", "0 mm/s"]})
    b = quiet(document(other, domain=(0, 10000, 0, 6000), unit="um", size="1000 um", **AIR))
    assert np.max(np.abs(b.pressure / a.pressure - 1)) <= 1e-12
    assert b.solved.force == pytest.approx(a.solved.force, rel=1e-12)
    assert b.bearing()["sommerfeld_number"] == pytest.approx(a.bearing()["sommerfeld_number"], rel=1e-12)
    c = quiet(document(squeeze(), **AIR))
    d = quiet(document(squeeze({"type": "uniform", "gap": "0.02 mm"}, displacement="0.01 um", frequency="0.002 MHz", absolute_pressure="1000 hPa"), **AIR))
    assert d.solved.film_damping_coefficient == pytest.approx(c.solved.film_damping_coefficient, rel=1e-12)


# ---- T5 refusals ---------------------------------------------------------------------------------------------

def without(entry, *keys):
    return {k: v for k, v in entry.items() if k not in keys}


FULL = {"type": "journal", "radius": "1.59 mm", "radial_clearance": "20 um", "eccentricity_ratio": 0.6, "smallest_gap_at": "5 mm"}
REFUSALS = [
    *[(document({**liquid(), k: v}), f"{P}.{k}", "does not take") for k, v in
      (("absolute_pressure", "1 bar"), ("slip_model", "none"), ("mean_free_path", "68 nm"), ("accommodation_coefficient", 1), ("displacement", "1 nm"),
       ("frequency", "1 Hz"), ("vented_boundaries", ["left"]))],
    *[(document({**gas(), k: v}), f"{P}.{k}", "does not take") for k, v in
      (("cavitation", "none"), ("cavitation_pressure", "0 Pa"), ("prescribed_film_fraction", {"left": 1}), ("displacement", "1 nm"),
       ("frequency", "1 Hz"), ("vented_boundaries", ["left"]))],
    *[(document({**squeeze(), k: v}), f"{P}.{k}", "does not take") for k, v in
      (("prescribed_pressure", {"left": "1 bar"}), ("wall_velocity", MOVING), ("cavitation", "none"), ("cavitation_pressure", "0 Pa"),
       ("prescribed_film_fraction", {"left": 1}))],
    *[(document(without(entry, k)), f"{P}.{k}", "needs|equired|issing") for entry, keys in
      ((liquid(), ("gap", "film", "prescribed_pressure", "cavitation_pressure")), (gas(), ("prescribed_pressure", "absolute_pressure")),
       (squeeze(), ("absolute_pressure", "displacement", "frequency", "vented_boundaries"))) for k in keys],
    (document(liquid(prescribed_pressure={})), f"{P}.prescribed_pressure", "at least one"),
    (document(liquid(cavitation="none")), f"{P}.cavitation_pressure", "no meaning"),
    (document(liquid(cavitation="reynolds", prescribed_film_fraction={"left": 0.5})), f"{P}.prescribed_film_fraction", "mass-conserving"),
    (document(liquid(prescribed_film_fraction={"left": 0.5}, prescribed_pressure={"right": "0 Pa"})), f"{P}.prescribed_film_fraction.left", "sealed"),
    (document(liquid(prescribed_film_fraction={"left": 0.5}, prescribed_pressure={"left": "1 Pa"})), f"{P}.prescribed_film_fraction.left", "is full"),
    (document(liquid(prescribed_pressure={"left": "-1 Pa"})), f"{P}.prescribed_pressure.left", "below"),
    (document(liquid(prescribed_pressure={"side": "0 Pa"})), f"{P}.prescribed_pressure.side", "side"),
    (document(squeeze(vented_boundaries=["left", "left"])), f"{P}.vented_boundaries[1]", "twice"),
    (document(gas(prescribed_pressure={"left": "0 Pa"})), f"{P}.prescribed_pressure.left", "absolute"),
    (document(gas(slip_model="first-order")), f"{P}.mean_free_path", "needs"),
    (document(gas(mean_free_path="68 nm")), f"{P}.mean_free_path", "slip_model"),
    (document(gas(slip_model="veijola", mean_free_path="68 nm", accommodation_coefficient=0.9)), f"{P}.accommodation_coefficient", "first-order"),
    (document(liquid({"type": "uniform", "gap": "0 um"})), f"{P}.gap.gap", "> 0"),
    (document(liquid({**LINEAR, "gradient": [-0.004, 0]})), f"{P}.gap.gap", "> 0"),
    (document(liquid({**LINEAR, "gradient": [0.001]})), f"{P}.gap.gradient", "two|entries|components"),
    (document(liquid({**UNIFORM, "radius": "1 mm"})), f"{P}.gap.radius", "takes"),
    (document(liquid(without(JOURNAL, "radius"))), f"{P}.gap.radius", "needs"),
    (document(liquid({**JOURNAL, "eccentricity_ratio": 1})), f"{P}.gap.eccentricity_ratio", "1"),
    (document(liquid(FULL)), f"{P}.gap.radius", "more than the circumference"),
    (document(liquid({"type": "per_region", "gap_per_region": {"background": "20 um"}}), features=SLEEVE, materials=THIN), f"{P}.gap.gap_per_region",
     "sleeve"),
    (document(liquid({"type": "per_region", "gap_per_region": {"background": "20 um", "lid": "20 um"}})), f"{P}.gap.gap_per_region.lid", "lid"),
    (document(liquid(wall_velocity={"middle": ["1 m/s", "0 m/s"]})), f"{P}.wall_velocity.middle", "lower"),
    (document(liquid(periodic_boundaries=["left", "right"])), f"{P}.periodic_boundaries", "groove"),
    (document(liquid(film_gap_rate="1 m/s")), f"{P}.film_gap_rate", "time"),
    (document(liquid(gap_moves_with="upper")), f"{P}.gap_moves_with", "fixed in space"),
    (document(liquid(), features=SLEEVE, materials=THIN, mass_density="860 kg/m^3"), "materials.thin.mass_density", "same mass_density"),
]


@pytest.mark.parametrize("doc, path, words", REFUSALS, ids=[f"{i}-{r[1]}" for i, r in enumerate(REFUSALS)])
def test_t5_refused_by_path_before_meshing(doc, path, words, monkeypatch):
    monkeypatch.setattr(kind.common, "mesh", lambda doc: pytest.fail("meshed"))
    with pytest.raises(DocumentError, match=words) as caught:
        run(Document.from_dict(doc), verbose=False)
    assert path in str(caught.value)


@pytest.mark.parametrize("size", ["3 mm", "1.5 mm", "1.2 mm", "1 mm"])
def test_the_shipped_journal_without_its_groove_pressure_is_refused(size):
    """It used to give a load of 1e-14 to 0.05 N, a Sommerfeld number of 6e16 or a raw error, depending on the mesh."""
    d = copy.deepcopy(examples.THIN_FILM_JOURNAL_BEARING)
    held = d["physics"]["bearing"]["prescribed_pressure"]
    del held["left"], held["right"]
    d["mesh"]["element_size"] = size
    with pytest.raises(DocumentError, match="runs empty.*Prescribe a pressure above") as caught:
        run(Document.from_dict(d), verbose=False)
    assert "physics.bearing" in str(caught.value)


def test_the_shipped_pad_without_its_inlet_is_refused():
    d = copy.deepcopy(examples.THIN_FILM_THRUST_PAD)
    del d["physics"]["pad"]["prescribed_pressure"]["left"]
    with pytest.raises(DocumentError, match="runs empty"):
        run(Document.from_dict(d), verbose=False)


def test_t5_document_level_refusals():
    base = document(liquid())
    changes = {
        "depth": lambda d: d["geometry"]["components"]["c"].update(depth="10 mm"),
        "dimension": lambda d: d["geometry"]["components"]["c"].update(dimension="axisymmetric"),
        "study": lambda d: d.update(study={"type": "transient", "time": ["0 s", "1 s"]}),
        "plots": lambda d: d["results"].update(plots=True)}
    for word, change in changes.items():
        d = copy.deepcopy(base)
        change(d)
        with pytest.raises(DocumentError, match=word):
            run(Document.from_dict(d), verbose=False)


def test_t5_two_names_on_one_edge():
    d = document(liquid(prescribed_pressure={"left": "0 Pa", "inlet": "1 Pa"}))
    d["geometry"]["components"]["c"]["selections"] = {"inlet": {"boundary": "left"}}
    with pytest.raises(DocumentError, match="same mesh edge") as caught:
        run(Document.from_dict(d), verbose=False)
    assert "'left'" in str(caught.value) and "'inlet'" in str(caught.value)


# ---- T6, T7, T13 the engine's warnings and the journal ---------------------------------------------------------

def test_t6_engine_warnings_reach_the_result():
    steep = {"type": "linear", "gap": "20 um", "gradient": [0.31, 0]}
    with pytest.warns(tf.ThinFilmWarning, match="gap slope"):
        r = run(Document.from_dict(document(liquid(steep))), verbose=False)
    assert ["gap_slope"] == [w["code"] for w in r.summary()["film_warnings"] if "gap slope" in w["message"]] and any("gap slope" in line for line in r.log)


@pytest.mark.parametrize("entry, fluid", [(liquid(JOURNAL), {}), (gas(JOURNAL), AIR)])
def test_t7_journal_numbers(entry, fluid):
    r = quiet(document(entry, **fluid))
    b, s = r.bearing(), r.solved
    theta = (r.mesh.nodes[:, 0] - 6e-3) / 2e-3
    p = np.asarray(s.pressure) - (1e5 if fluid else 0.0)
    along = tf.film_resultant(r.mesh, pressure=p, direction=np.cos(theta))
    across = tf.film_resultant(r.mesh, pressure=p, direction=np.sin(theta))
    assert b["load_along"] == pytest.approx(along, rel=1e-12) and b["load_across"] == pytest.approx(across, rel=1e-12)
    assert b["attitude_angle"] == pytest.approx(-math.atan2(across, along), rel=1e-12)            # the walls' sum moves towards larger x
    mu = 1.8e-5 if fluid else 0.02
    turns = 1.5 / (2 * math.pi * 2e-3)
    assert b["sommerfeld_number"] == pytest.approx(mu * turns / (math.hypot(along, across) / (6e-3 * 4e-3)) * (2e-3 / 2e-5) ** 2, rel=1e-12)
    for wall in ("lower", "upper"):
        assert b["torque"][wall] == pytest.approx(2e-3 * s.film_friction_force[wall][0], rel=1e-12)


def test_t13_either_direction_of_motion():
    pressures = {"left": "0.1 Pa", "right": "0.1 Pa", "top": "0 Pa"}
    a = quiet(bearing(0, 2 * math.pi, 2.5, 1, 0.08, "mass-conserving", pressures))
    b = quiet(bearing(0, 2 * math.pi, 2 * math.pi - 2.5, 1, 0.08, "mass-conserving", pressures, speed="-1 m/s"))
    for r, x0, speed in ((a, 2.5, 1.0), (b, 2 * math.pi - 2.5, -1.0)):
        x0 = float(f"{x0:.12f}")
        want = direct(tf.solve_liquid_film, r.mesh, 1e-3 * (1.0 - 0.65 * np.cos((r.mesh.nodes[:, 0] - x0) / 1.0)), dynamic_viscosity=1e-6,
                      wall_velocity={"lower": (speed, 0.0)}, prescribed_pressure={"left": 0.1, "right": 0.1, "top": 0.0}, cavitation_pressure=0.0)
        equal(r.solved, want)
    a, b = a.bearing(), b.bearing()
    assert 0 < a["attitude_angle"] < math.pi / 2
    assert b["load"] == pytest.approx(a["load"], rel=0.01) and b["attitude_angle"] == pytest.approx(a["attitude_angle"], rel=0.01)
    assert a["load_across"] < 0 < b["load_across"] and b["torque"]["lower"] == pytest.approx(-a["torque"]["lower"], rel=0.01)


@pytest.mark.parametrize("short, warned", [(0.0, False), (0.005, True), (0.02, False)])
def test_t13_a_groove_that_nearly_closes_warns(short, warned):
    r = quiet(bearing(0, 2 * math.pi * (1 - short), 3.0, 1, 0.2, "reynolds", {"left": "0 Pa", "right": "0 Pa", "top": "0 Pa"}))
    assert any("nearly closes" in m for m in r.film_warnings) == warned == ("nearly_closed" in r.film_warning_codes)


# ---- T8, T9 the examples ---------------------------------------------------------------------------------------

EXAMPLES = ("thin_film_journal_bearing", "thin_film_thrust_pad", "thin_film_squeezed_plate")


@pytest.mark.parametrize("name", EXAMPLES)
def test_t8_t9_examples(name, tmp_path):
    data = json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))
    assert data == examples.EXAMPLES[name]
    r = quiet(data)
    assert not r.film_warnings
    r.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz") as saved:
        for key, value in r.arrays().items():
            assert np.array_equal(saved[key], value), key
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    if name != "thin_film_squeezed_plate":
        assert abs(summary["balance_residual"]) <= 1e-10
    assert abs(summary["expected"]["nodes"] / len(r.mesh.nodes) - 1) <= 0.3
    assert "bearing" in summary if name == "thin_film_journal_bearing" else "bearing" not in summary


def test_sealed_boundaries_are_reported():
    d = Document.from_dict(document(gas(), **AIR))
    d.validate()
    assert [x.path for x in d.diagnostics if x.code == "I-DEFAULT-BOUNDARY"] == [f"{P}.prescribed_pressure.bottom"]


@pytest.mark.parametrize("selection, sealed", [("left", {"bottom": "it is sealed", "top": "it is sealed"}),
                                               ("low.left", {"bottom": "it is sealed", "left": "that part is sealed", "top": "it is sealed"})])
def test_sealed_notes_follow_the_edges_and_not_the_names(selection, sealed):
    """A selection equal to the left side leaves nothing of it sealed; one that holds its lower half leaves the other half."""
    low = [{"name": "low", "type": "rect", "x": 0, "y": 0, "w": 4, "h": 3, "material": "thin"}]
    d = document(liquid(prescribed_pressure={"inlet": "1 bar", "right": "0 Pa"}), features=low, materials=THIN)
    d["geometry"]["components"]["c"]["selections"] = {"inlet": {"boundary": selection}}
    d = Document.from_dict(d)
    d.validate()
    notes = {x.path.rsplit(".", 1)[1]: x.message for x in d.diagnostics if x.code == "I-DEFAULT-BOUNDARY"}
    assert set(notes) == set(sealed) and all(words in notes[side] for side, words in sealed.items())


def test_the_log_says_that_forces_are_totals():
    r = quiet(document(liquid()))
    assert "forces are totals" in r.log[0] and "per metre (null)" not in r.log[0]


@pytest.mark.parametrize("cavitation", ["mass-conserving", "none"])
def test_a_centred_shaft_has_no_bearing_numbers(cavitation):
    """Eccentricity 0: the load is rounding (7e-17 N gave a Sommerfeld number of 1.8e17). A tiny eccentricity still has a load."""
    d = copy.deepcopy(examples.THIN_FILM_JOURNAL_BEARING)
    p = d["physics"]["bearing"]
    p["gap"]["eccentricity_ratio"] = 0
    p["prescribed_pressure"] = dict.fromkeys(SIDES, "0 Pa")
    p["cavitation"] = cavitation
    if cavitation == "none":
        del p["cavitation_pressure"]
    b = quiet(d).bearing()
    assert b["load"] == b["load_along"] == b["load_across"] == 0.0 and b["attitude_angle"] is None and b["sommerfeld_number"] is None
    p["gap"]["eccentricity_ratio"] = 1e-4
    b = quiet(d).bearing()
    assert b["load"] > 0 and 0 < b["sommerfeld_number"] < 1e6
