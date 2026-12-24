# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.transient_electroquasistatic3d`` and ``em.electroquasistatic3d``: the documents of
``test_em_electroquasistatic2d.py`` on a 3D component. The criteria are that file's, registered before the implementation:
K1 (same SHA-256 as a direct galerkin call), K2 (relaxation 1e-5; on seventeen decades 5e-4), K3 (dividers 1e-12, 1e-10),
K4 (impedance 1e-12), K7 (floating copper 1e-12, from the first step on), K8 (electrostatics 1e-12), K9 (length units 1e-9),
K10 (warnings), K11 (refusals) and K12 (save and read back). K5 is axisymmetric; K6 is checked in 2D alone, on the code that
both share.
"""

import cmath
import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import c as c0
from scipy.constants import epsilon_0, mu_0

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import electroquasistatic3d as engine  # noqa: E402
from refsol.electroquasistatic import layered_plate_admittance, two_layer_plate_step  # noqa: E402
from simcase import Document, DocumentError, em_electroquasistatic3d, run  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
TRANSIENT, HARMONIC = "em.transient_electroquasistatic3d", "em.electroquasistatic3d"
COPPER = {"electrical_conductivity": "5.8e7 S/m"}
LAYERS = {"below": {"relative_permittivity": 4.0, "electrical_conductivity": "1e-10 S/m"},
          "above": {"relative_permittivity": 2.0, "electrical_conductivity": "2e-9 S/m"}}
EPS, SIGMA = (4.0, 2.0), (1e-10, 2e-9)
TAU = epsilon_0 * sum(EPS) / sum(SIGMA)
P = "physics.e"
V = f"{P}.prescribed_electric_potential"


def eqs(kind, domain, potentials, *, unit="mm", size=1.0, features=(), materials=None, background="air", time=None,
        frequency=None, selections=None, **physics):
    comp = {"dimension": "3d", "length_unit": unit, "background": {"material": background},
            "domain": dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), domain))}
    if features:
        comp["features"] = list(features)
    if selections:
        comp["selections"] = selections
    entry = {"type": kind, "prescribed_electric_potential": potentials, **physics}
    if kind == HARMONIC:
        entry["frequency"] = {"unit": "Hz", "values": list(frequency)}
    return {"openphysics": "0.3", "name": "eqs", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": copy.deepcopy(materials) if materials is not None else {"air": {}},
            "physics": {"e": entry}, "mesh": {"element_size": f"{size} {unit}"},
            "study": {"type": "single"} if kind == HARMONIC else
                     {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in time]}},
            "results": {"save_fields": False, "plots": False}}


def box(name, corners, material):
    return {"name": name, "type": "box", **dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), corners)),
            "material": material}


def two_layers(kind, volts="1 V", **kwargs):
    """Two layers of 1 mm on the extrusion route, 2 x 2 mm; the regions carry their materials' names."""
    layers = [{"name": "lower", "thickness": 1, "material": "below"}, {"name": "upper", "thickness": 1, "material": "above"}]
    return eqs(kind, (0, 2, 0, 2, 0, 2), {"z0": "0 V", "z1": volts}, background=None, materials=LAYERS,
               features=[{"name": "stack", "type": "layers", "z0": 0, "layers": layers}], **kwargs)


FILLED = {"air": {"relative_permittivity": 2.5}, "copper": COPPER,
          "slab": {"relative_permittivity": 5.0, "electrical_conductivity": "3e-9 S/m"}}


def floating(kind, potentials=None, materials=FILLED, **kwargs):
    """A copper block over a slab in a box, a void electrode beside it."""
    return eqs(kind, (0, 6, 0, 4, 0, 4), potentials or {"z0": "0 V", "z1": "1 V", "pin": "-0.5 V"}, materials=materials,
               features=[box("slab", (0, 6, 0, 4, 0, 1), "slab"), box("block", (1, 3, 1, 3, 2, 3), "copper"),
                         box("pin", (4, 5, 1, 3, 2, 3), None)], **kwargs)


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


RESOLUTION = ("W-FIELD-RESOLUTION", "W-CHARGE-TIME-STEP")


def codes(result, resolution=False):
    """The warnings; those of a coarse mesh or a long step only with ``resolution``: most documents here are coarse."""
    return [(d.code, d.path) for d in result.doc.diagnostics if d.code.startswith("W-")
            and (resolution or d.code not in RESOLUTION)]


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


# ----------------------------------------------------------------------------- K1

def own_arguments(doc, mesh, signals):
    """Written apart from simcase's: each region's material by the document's names, each conductor's nodes from the mesh."""
    comp, = doc["geometry"]["components"].values()
    of = {f["name"]: f["material"] for f in comp["features"] if "material" in f}
    of.update({m: m for m in doc["materials"]})
    of["background"] = comp["background"]["material"]
    records = {r: doc["materials"][of[r]] for r in mesh.region_names}
    taken, conductors = set(), {}
    for tag, v in signals.items():
        faces = mesh.tagged_faces[tag] if tag in mesh.tagged_faces else np.concatenate(
            [np.asarray(f).reshape(-1, 3) for p, f in mesh.provenance_faces.items() if p.split(".", 1)[0] == tag])
        nodes = [n for n in sorted(set(np.asarray(faces).ravel().tolist())) if n not in taken]
        taken.update(nodes)
        conductors[tag] = (np.array(nodes), v)

    def eps(m):
        e = m.get("relative_permittivity", 1.0)
        return complex(e["re"], e["im"]) if isinstance(e, dict) else float(e)
    return {"relative_permittivity": {r: eps(m) for r, m in records.items()}, "conductors": conductors,
            "electrical_conductivity": {r: float(m.get("electrical_conductivity", "0 S/m").split()[0])
                                        for r, m in records.items()}}


GRID = np.array([0.0, 1e-3, 2e-3, 3e-3, 5e-3, 7e-3])
SINE = {"waveform": "sine", "amplitude": "2 V", "frequency": "20 Hz", "phase": "0.5 rad"}
LOSSY = {**FILLED, "slab": {"relative_permittivity": {"re": 5.0, "im": 0.1}}}
CASES_T = {
    "layers": (two_layers(TRANSIENT, "5 V", time=GRID), {"z0": 0.0, "z1": 5.0}),
    "floating": (floating(TRANSIENT, time=GRID), {"z0": 0.0, "z1": 1.0, "pin": -0.5}),
    "sine": (floating(TRANSIENT, {"z0": "0 V", "pin": SINE, "z1": "1 V"}, time=GRID, time_integration="backward_euler"),
             {"z0": 0.0, "pin": lambda t: 2.0 * math.sin(2 * math.pi * 20.0 * t + 0.5), "z1": 1.0})}
CASES_H = {
    "layers": (two_layers(HARMONIC, "5 V", frequency=[50, 1000]), {"z0": 0.0, "z1": 5.0}),
    "floating": (floating(HARMONIC, frequency=[50]), {"z0": 0.0, "z1": 1.0, "pin": -0.5}),
    "matrix": (floating(HARMONIC, {"z0": "0 V", "pin": {"amplitude": "2 V", "phase": "0.5 rad"}, "z1": "1 V"}, LOSSY,
                        frequency=[50, 2e4], admittance_matrix={"ground": ["z0"]}),
               {"z0": 0.0, "pin": cmath.rect(2.0, -0.5), "z1": 1.0})}


@pytest.mark.parametrize("name", CASES_T)
def test_k1_transient_arrays_are_those_of_a_direct_call(name):
    doc, signals = CASES_T[name]
    r = solve(doc)
    s = engine.solve_transient_electroquasistatic_3d(
        r.mesh, time=GRID, time_integration=doc["physics"]["e"].get("time_integration", "sdirk2"),
        **own_arguments(doc, r.mesh, signals))
    a = r.arrays()
    for key in ("electric_potential", "electric_field", "free_charge", "joule_power", "stored_energy"):
        assert sha(a[key]) == sha(getattr(s, key)), key
    for key in ("charge", "current"):
        assert sha(a[key]) == sha(np.stack([getattr(s, key)[n] for n in signals], axis=1)), key
    np.testing.assert_allclose(a["region_joule_power"].sum(axis=1), a["joule_power"], rtol=1e-12, atol=1e-30)


@pytest.mark.parametrize("name", CASES_H)
def test_k1_harmonic_arrays_are_those_of_a_direct_call(name):
    doc, signals = CASES_H[name]
    r = solve(doc)
    own, frequencies = own_arguments(doc, r.mesh, signals), doc["physics"]["e"]["frequency"]["values"]
    s = [engine.solve_harmonic_electroquasistatic_3d(r.mesh, frequency=float(f), **own) for f in frequencies]
    a = r.arrays()
    for key in ("electric_potential", "electric_field", "current_density"):
        assert sha(a[key]) == sha(np.stack([getattr(x, key) for x in s])), key
    assert sha(a["current"]) == sha(np.array([[x.current[n] for n in signals] for x in s]))
    np.testing.assert_allclose(a["region_joule_power"].sum(axis=1), a["joule_power"], rtol=1e-12, atol=1e-30)
    if name == "matrix":
        nodes = {n: ids for n, (ids, _v) in own["conductors"].items()}
        for k, f in enumerate(frequencies):
            y = engine.admittance_matrix_3d(r.mesh, frequency=float(f), ground=nodes["z0"],
                                            **{**own, "conductors": {n: nodes[n] for n in ("pin", "z1")}})
            assert sha(a["admittance"][k]) == sha(y)
        assert r.matrix_conductors == ["pin", "z1"]


# ----------------------------------------------------------------------------- K2 to K4

@pytest.mark.parametrize("time, bound", [(np.linspace(0.0, 5 * TAU, 401), 1e-5),
                                         (np.concatenate([[0.0], np.logspace(-13, 4, 341)]), 5e-4)], ids=["fine", "log"])
def test_k2_two_layers_relax_as_the_closed_form(time, bound):
    r = solve(two_layers(TRANSIENT, "10 V", time=time))
    u, q, delivered = two_layer_plate_step(thickness=(1e-3, 1e-3), relative_permittivity=EPS[::-1],
                                           electrical_conductivity=SIGMA[::-1], electric_potential=10.0, time=time)
    middle = np.flatnonzero(np.isclose(r.node_coordinates[:, 2], 1e-3))
    (names, charge), = r.interface_charge.items()
    assert set(names) == {"below", "above"}
    area, top = 4e-6, r.conductors.index("z1")
    assert np.max(np.abs(r.electric_potential[:, middle] - u[:, None])) <= bound * 10.0
    assert np.max(np.abs(charge / area - q)) <= bound * abs(q[-1])
    assert np.max(np.abs(r.charge[:, top] / area - delivered)) <= bound * np.max(delivered)


def test_k3_the_capacitive_and_the_resistive_divider():
    r = solve(two_layers(TRANSIENT, "10 V", time=np.linspace(0.0, 60 * TAU, 601)))
    middle = np.flatnonzero(np.isclose(r.node_coordinates[:, 2], 1e-3))
    assert np.max(np.abs(r.electric_potential[0, middle] - 10.0 * EPS[1] / sum(EPS))) <= 1e-12 * 10.0
    assert np.max(np.abs(r.electric_potential[-1, middle] - 10.0 * SIGMA[1] / sum(SIGMA))) <= 1e-10 * 10.0


@pytest.mark.parametrize("case", ["conducting", "loss_tangent", "two_layers"])
def test_k4_the_impedance_of_a_lossy_capacitor(case):
    frequencies = [1e-3, 50.0, 1e6]
    if case == "two_layers":
        doc, h, eps, sigma = two_layers(HARMONIC, "3 V", frequency=frequencies), (1e-3, 1e-3), EPS, SIGMA
    else:
        lossy = case == "loss_tangent"
        m = {"relative_permittivity": {"re": 3.0, "im": 0.06}} if lossy else {"relative_permittivity": 3.0,
                                                                             "electrical_conductivity": "1e-8 S/m"}
        h, eps, sigma = (2e-3,), (3.0 + 0.06j if lossy else 3.0,), (0.0 if lossy else 1e-8,)
        doc = eqs(HARMONIC, (0, 2, 0, 2, 0, 2), {"z0": "0 V", "z1": "3 V"}, materials={"air": m}, frequency=frequencies)
    for f, point in zip(frequencies, solve(doc).summary()["frequencies"]):
        y = 4e-6 * layered_plate_admittance(thickness=h, relative_permittivity=eps, electrical_conductivity=sigma, frequency=f)
        two = point["two_terminal"]
        assert abs(complex(two["impedance"]["re"], two["impedance"]["im"]) * y - 1.0) <= 1e-12, f
        assert abs(two["parallel_resistance"]["value"] * y.real - 1.0) <= 1e-12 * abs(y) / y.real
        assert abs(two["parallel_capacitance"]["value"] / (-y.imag / (2 * math.pi * f)) - 1.0) <= 1e-12 * abs(y / y.imag)
        assert abs(two["loss_tangent"]["value"] / (y.real / -y.imag) - 1.0) <= 1e-12 * abs(y) / min(y.real, -y.imag)
        assert abs(point["joule_power"]["value"] / (4.5 * y.real) - 1.0) <= 1e-12


# ----------------------------------------------------------------------------- K7 to K9

def test_k7_floating_copper():
    insulators = {**FILLED, "slab": {"relative_permittivity": 5.0}}
    r = solve(floating(TRANSIENT, materials=insulators, time=[0.0, 1e-3, 1.0]))
    low, high = r.region_electric_potential_range
    j = list(r.mesh.region_names).index("block")
    assert np.max(high[1:, j] - low[1:, j]) <= 1e-12 and np.all(np.abs(low[1:, j]) > 0.01) and high[0, j] - low[0, j] > 0.1
    largest = np.max(np.abs(r.charge))
    copper = sum(q for names, q in r.interface_charge.items() if "block" in names)
    assert np.max(np.abs(copper)) <= 1e-12 * largest
    assert np.max(np.abs(r.charge.sum(axis=1))) <= 1e-12 * largest
    h = solve(floating(HARMONIC, materials=insulators, frequency=[50]))
    assert h.region_electric_potential_deviation[0, j] <= 1e-12
    assert abs(h.region_electric_potential[0, j] - low[-1, j]) <= 1e-10


def test_k8_without_conductivity_it_is_electrostatics():
    insulators = {"air": {"relative_permittivity": 2.0}, "slab": {"relative_permittivity": 5.0},
                  "copper": {"relative_permittivity": 7.0}}
    volts = {"z0": "0 V", "pin": "2 V", "z1": "1 V"}
    r = solve(floating(TRANSIENT, volts, insulators, time=[0.0, 1.0]))
    h = solve(floating(HARMONIC, volts, insulators, frequency=[1e3], admittance_matrix={"ground": ["z0"]}))
    static = floating(HARMONIC, volts, insulators, frequency=[1e3])
    static["physics"]["e"] = {"type": "em.electrostatics3d", "prescribed_electric_potential": volts,
                              "capacitance_matrix": {"ground": ["z0"]}}
    e = solve(static)
    want = np.array([e.charge[n] for n in r.conductors])
    assert np.max(np.abs(r.charge - want)) <= 1e-12 * np.max(np.abs(want))
    assert np.max(np.abs(r.electric_potential - e.electric_potential)) <= 1e-12 * 2.0
    conductance, (c,) = h.conductance_capacitance
    assert h.matrix_conductors == e.matrix_conductors
    assert np.max(np.abs(c - e.capacitance_matrix)) <= 1e-12 * np.max(np.abs(c))
    assert np.max(np.abs(conductance)) <= 1e-12 * 2 * math.pi * 1e3 * np.max(np.abs(c))


def test_k9_one_shape_in_every_length_unit():
    found = {}
    for unit, metres in {"nm": 1e-9, "um": 1e-6, "mm": 1e-3, "m": 1.0}.items():
        r = solve(two_layers(TRANSIENT, "10 V", time=[0.0, 0.01, 0.02], unit=unit))
        h = solve(two_layers(HARMONIC, "10 V", frequency=[1e-3], unit=unit))
        middle = np.isclose(r.node_coordinates[:, 2], metres, atol=1e-6 * metres, rtol=0)
        found[unit] = (r.electric_potential[:, middle].min(axis=1), r.electric_potential[:, middle].max(axis=1),
                       r.charge / metres, h.two_terminal["admittance"] / metres)
    for unit in ("nm", "um", "m"):
        for mine, reference in zip(found[unit], found["mm"]):
            assert np.max(np.abs(mine - reference)) <= 1e-9 * np.max(np.abs(reference)), unit


# ----------------------------------------------------------------------------- K10

def skin_frequency(depth):
    return 1.0 / (math.pi * mu_0 * 5.8e7 * depth ** 2)


QUASISTATIC = [("W-QUASISTATIC", f"{P}.frequency")]


@pytest.mark.parametrize("part, warned", [(0.9, []), (1.1, QUASISTATIC)])
def test_k10_a_plate_against_the_skin_depth(part, warned):
    doc = eqs(HARMONIC, (0, 5, 0, 5, 0, 3), {"z0": "0 V", "z1": "1 V"}, materials={"air": {}, "copper": COPPER},
              features=[box("plate", (1, 4, 1, 4, 1, 2), "copper")], frequency=[skin_frequency(1e-3 / part)])
    assert codes(solve(doc)) == warned


@pytest.mark.parametrize("part, warned", [(0.045, []), (0.055, QUASISTATIC)])
def test_k10_a_box_against_the_wavelength(part, warned):
    doc = eqs(HARMONIC, (0, 40, 0, 10, 0, 10), {"z0": "0 V", "z1": "1 V"}, size=5,
              materials={"air": {"relative_permittivity": 4.0}}, frequency=[part * c0 / (2.0 * 40e-3)])
    assert codes(solve(doc)) == warned


@pytest.mark.parametrize("part, warned", [(0.1, []), (0.3, QUASISTATIC), (0.9, QUASISTATIC)])
def test_k10_the_inductance_of_a_current_path(part, warned):
    doc = eqs(HARMONIC, (0, 20, 0, 1, 0, 1), {"x0": "0 V", "x1": "1 V"}, materials={"copper": COPPER}, background="copper",
              frequency=[skin_frequency(1e-3 / part)])
    assert codes(solve(doc)) == warned


def test_k10_a_reversed_charge_and_potentials_that_meet():
    assert codes(solve(two_layers(TRANSIENT, time=[0.0, 1.0, 2.0]))) == [("W-CHARGE-REVERSAL", "study.time")]
    assert codes(solve(two_layers(TRANSIENT, time=[0.0, 1.0, 2.0], time_integration="backward_euler"))) == []
    cube = (0, 2, 0, 2, 0, 2)
    assert codes(solve(eqs(TRANSIENT, cube, {"x0": "0 V", "y0": SINE}, time=GRID))) == [("W-POTENTIAL-JUMP", f"{V}.y0")]
    assert codes(solve(eqs(TRANSIENT, cube, {"x0": SINE, "y0": SINE}, time=GRID))) == []
    assert codes(solve(eqs(TRANSIENT, cube, {"x0": "0 V", "x1": SINE}, time=GRID))) == []
    matrix = eqs(HARMONIC, cube, {"x0": "1 V", "y0": "1 V", "x1": "0 V"}, frequency=[50],
                 admittance_matrix={"ground": ["x1"]})
    assert codes(solve(matrix)) == [("W-POTENTIAL-JUMP", f"{V}.x1"), ("W-POTENTIAL-JUMP", f"{P}.admittance_matrix")]


def test_long_layers_and_loops_of_conductor_are_named():
    """An independent review's cases (post hoc): judged by the size of joined conducting regions across the current."""
    wet = {"wet": {"relative_permittivity": 80, "electrical_conductivity": "1 S/m"}}

    def layer(part):
        frequency = part / (2 * math.pi * mu_0 * 0.5 ** 2 / 3)
        return eqs(HARMONIC, (0, 500, 0, 20, 0, 2), {"z0": "0 V", "z1": "1 V"}, materials=wet, background="wet", size=10,
                   frequency=[frequency])
    assert codes(solve(layer(0.04))) == [] and codes(solve(layer(0.06))) == QUASISTATIC
    for second in ("copper", "same"):                               # in one region, and in two
        loop = eqs(HARMONIC, (0, 14, 0, 4, 0, 14), {"foot1": "0 V", "foot2": "1 V"}, size=2,
                   materials={"air": {}, "copper": COPPER, "same": COPPER}, frequency=[1e4],
                   features=[box("near", (4, 4.5, 1, 3, 2, 12), "copper"), box("far", (9, 9.5, 1, 3, 2, 12), second),
                             box("web", (4, 9.5, 1, 3, 12, 12.5), "copper"), box("foot1", (4, 4.5, 1, 3, 1, 2), None),
                             box("foot2", (9, 9.5, 1, 3, 1, 2), None)])
        assert codes(solve(loop)) == QUASISTATIC


def test_the_estimates_of_the_mesh_and_of_the_steps():
    """Shells of radii 1 and 2 mm (an eighth is not a document's shape, so whole) and one long step of two layers."""
    ball = eqs(HARMONIC, (-3, 3, -3, 3, -3, 3), {"core": "1 V", "shell": "0 V"}, size=0.6, background=None, frequency=[50],
               materials={"air": {}}, features=[{"name": "shell", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 2, "material": "air"},
                                                {"name": "core", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 1, "material": None}])
    r = solve(ball)
    exact = 4 * math.pi * epsilon_0 * 2e-3
    error = abs(r.two_terminal["capacitance"][0] / exact - 1)
    assert error > 0.03 < r.field_error and 0.4 * error <= r.field_error <= 4 * error
    assert sorted(codes(r, resolution=True)) == [                       # the coarse spheres lose volume too
        *(("W-CURVED-VOLUME", f"geometry.components.c.features[{i}]") for i in (0, 1)), ("W-FIELD-RESOLUTION", "mesh.element_size")]
    triangle = {"waveform": "table", "time": {"unit": "s", "values": [0, 1, 2]}, "values": {"unit": "V", "values": [0, 1, 0]}}
    ball["physics"] = {"e": {"type": TRANSIENT, "prescribed_electric_potential": {"core": triangle, "shell": "0 V"}}}
    ball["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2]}}
    wave = solve(ball)                                                  # no field at its first and last instants
    assert wave.field_error == pytest.approx(r.field_error, rel=1e-6) and "charge" in wave.field_error_of
    t = [0.0, 3 * TAU]
    step = solve(two_layers(TRANSIENT, "10 V", time=t, time_integration="backward_euler"))
    assert codes(step, resolution=True) == [("W-CHARGE-TIME-STEP", "study.time")]


# ----------------------------------------------------------------------------- K11

REFUSED = {
    "charge": (TRANSIENT, lambda d, e: e.update(free_charge_density={}), "E-CONTRACT", f"{P}.free_charge_density"),
    "order": (HARMONIC, lambda d, e: e.update(element_order=2), "E-CONTRACT", f"{P}.element_order"),
    "open": (HARMONIC, lambda d, e: e.update(open_boundary=["z0"]), "E-CONTRACT", f"{P}.open_boundary"),
    "reference": (TRANSIENT, lambda d, e: e.update(reference_electric_potential="0 V"), "E-CONTRACT",
                  f"{P}.reference_electric_potential"),
    "frequency_in_time": (TRANSIENT, lambda d, e: e.update(frequency="50 Hz"), "E-CONTRACT", f"{P}.frequency"),
    "direct_current": (HARMONIC, lambda d, e: e.update(frequency="0 Hz"), "E-DOMAIN", f"{P}.frequency"),
    "library": (HARMONIC, lambda d, e: d["geometry"]["components"]["c"]["background"].update(material="physmat:copper"),
                "E-CONTRACT", "geometry.components.c.background.material"),
    "negative_conductivity": (TRANSIENT, lambda d, e: d["materials"]["air"].update(electrical_conductivity="-1 S/m"),
                              "E-DOMAIN", "materials.air.electrical_conductivity"),
    "loss_in_time": (TRANSIENT, lambda d, e: d["materials"]["air"].update(relative_permittivity={"re": 4, "im": 0.1}),
                     "E-VALUE-FORM", "materials.air.relative_permittivity"),
    "times": (TRANSIENT, lambda d, e: d["study"]["time"].update(values=[0, 0.02, 0.01]), "E-CONTRACT", "study.time.values[2]"),
    "boundary": (HARMONIC, lambda d, e: e["prescribed_electric_potential"].update(lid="1 V"), None, f"{V}.lid"),
    "none_held": (TRANSIENT, lambda d, e: e.update(prescribed_electric_potential={}), "E-KEY-MISSING", V),
    "ground": (HARMONIC, lambda d, e: e.update(admittance_matrix={"ground": ["x0"]}), "E-SELECTION-UNKNOWN",
               f"{P}.admittance_matrix.ground[0]"),
    "plots": (HARMONIC, lambda d, e: d["results"].update(plots=True), "E-CONTRACT", "results.plots"),
    "grading": (HARMONIC, lambda d, e: d["mesh"].update(minimum_angle="20 deg"), "E-KEY-UNKNOWN", "mesh.minimum_angle"),
}


@pytest.mark.parametrize("case", REFUSED)
def test_k11_refusals_come_before_the_mesh(case, monkeypatch):
    kind, change, code, path = REFUSED[case]
    monkeypatch.setattr(em_electroquasistatic3d.t3, "build", lambda doc: pytest.fail("meshed"))
    doc = eqs(kind, (0, 2, 0, 2, 0, 2), {"z0": "0 V", "z1": "1 V"},
              **({"time": [0.0, 0.01]} if kind == TRANSIENT else {"frequency": [50]}))
    change(doc, doc["physics"]["e"])
    with pytest.raises(DocumentError) as e:
        solve(doc)
    errors = [(d.code, d.path) for d in e.value.diagnostics if d.severity == "error"]
    assert [x for x in errors if code in (None, x[0]) and path in (None, x[1])], errors


def test_k11_a_part_without_an_electrode_and_a_mesh_too_large(monkeypatch):
    doc = eqs(HARMONIC, (0, 6, 0, 2, 0, 2), {"x0": "1 V"}, features=[box("wall", (2, 3, 0, 2, 0, 2), None)], frequency=[50])
    with pytest.raises(DocumentError) as e:
        solve(doc)
    assert [(d.code, d.path) for d in e.value.diagnostics if d.severity == "error"] == [("E-CONTRACT", P)]
    monkeypatch.setattr(em_electroquasistatic3d, "MAXIMUM_NODES", 5)
    monkeypatch.setattr(engine, "solve_harmonic_electroquasistatic_3d", lambda *a, **k: pytest.fail("solved"))
    with pytest.raises(DocumentError) as e:
        solve(two_layers(HARMONIC, frequency=[50]))
    assert [(d.code, d.path) for d in e.value.diagnostics if d.severity == "error"] == [("E-MESH-COUNT", "mesh.element_size")]


# ----------------------------------------------------------------------------- K12

@pytest.mark.parametrize("name, size", [
    ("em_charging_layered_plate3d", None), ("em_electrode_pair3d", "0.8 mm"),
    pytest.param("em_electrode_pair3d", None, marks=pytest.mark.slow)])          # its own 0.33 mm take some 25 s
def test_k12_the_shipped_examples_save_and_read_back(name, size, tmp_path):
    from simcase.cli import main
    doc = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    if size:
        doc["mesh"]["element_size"] = size
    r = solve(doc)
    assert {d.code for d in r.doc.diagnostics if d.code.startswith("W-")} == (
        {"W-CURVED-VOLUME", "W-FIELD-RESOLUTION"} if size else set())
    out = r.save(tmp_path / "out")
    arrays = r.arrays()
    with np.load(out / "fields.npz") as z:
        assert set(arrays) <= set(z.files) and str(z["field_layout"]) == r.field_layout
        for key, value in arrays.items():
            assert z[key].dtype == value.dtype and sha(z[key]) == sha(value), key
    s = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert s["field_shapes"] == {k: list(v.shape) for k, v in arrays.items()} and s["result_format"] == r.result_format
    assert not [k for k in s if "_per_depth" in k] and s["mesh"]["tetrahedra"] == len(r.mesh.tets)
    assert main(["explain", str(out / "model.json")]) == 0
    if name == "em_electrode_pair3d":           # one conductivity and permittivity: G / C = sigma / eps
        conductance, capacitance = r.conductance_capacitance
        np.testing.assert_allclose(conductance, capacitance * 0.01 / (80 * epsilon_0), rtol=1e-9)
