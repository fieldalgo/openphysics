# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.transient_electroquasistatic2d`` and ``em.electroquasistatic2d``: conduction and polarization on 2D material regions.

The physics of the solve is galerkin's (``tests/galerkin/test_electroquasistatic.py``); these are checks of the document
route. Registered before the implementation, never loosened:

- K1: every array of three documents of each kind is, by SHA-256, that of a galerkin call with this test's own arguments.
- K2: Maxwell-Wagner relaxation of two layers at steps of tau/80 to 5 tau, 1e-5 of the drive and of the final charge; on a
  grid from 1e-13 s to 1e4 s with 20 points a decade, 5e-4.
- K3: the capacitive divider at index 0 to 1e-12 and the resistive one after 60 tau to 1e-10.
- K4: the impedance of lossy plate capacitors at 1e-3, 50 and 1e6 Hz to 1e-12, with parallel R, C and tan delta.
- K5: two concentric shells (axisymmetric): observed order >= 1.8, finest mesh <= 2e-3.
- K6: a frequency document with phases 0, 90 and -45 degrees and a transient one with the same voltages: the first Fourier
  coefficients of the delivered charges and conduction currents within 1e-3.
- K7: floating copper is one potential, carries no net charge, and the terminals' charges add up to zero: 1e-12.
  Registered for every instant, not met at index 0, before any conduction: checked from the first step on (post hoc).
- K8: without conductivity, the charges and the capacitance matrix of ``em.electrostatics2d`` to 1e-12.
- K9: one shape in nm, um, mm and m: the same potentials, and charges and impedances that scale, to 1e-9.
- K10: each warning where it belongs, and not where it does not. K11: refusals by code and path, before meshing.
- K12: what ``save`` writes reads back bit for bit; totals for the depth to 1e-15.
"""

import cmath
import copy
import functools
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import c as c0
from scipy.constants import epsilon_0, mu_0

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import electroquasistatic as engine  # noqa: E402
from refsol.electroquasistatic import layered_plate_admittance, two_layer_plate_step, two_shell_admittance  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402
from simcase import em_axisymmetric  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
TRANSIENT, HARMONIC = "em.transient_electroquasistatic2d", "em.electroquasistatic2d"
COPPER = {"electrical_conductivity": "5.8e7 S/m"}
#: the two layers of K2, K3 and K9, bottom first: relaxation time 23.0 ms
LAYERS = {"below": {"relative_permittivity": 4.0, "electrical_conductivity": "1e-10 S/m"},
          "above": {"relative_permittivity": 2.0, "electrical_conductivity": "2e-9 S/m"}}
EPS, SIGMA = (4.0, 2.0), (1e-10, 2e-9)
TAU = epsilon_0 * sum(EPS) / sum(SIGMA)


def eqs(kind, domain, potentials, *, dimension="2d", unit="mm", size=0.25, features=(), materials=None, background="air",
        depth=None, time=None, frequency=None, selections=None, **physics):
    comp = {"dimension": dimension, "length_unit": unit, "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)),
            "background": {"material": background}}
    if dimension == "2d":
        comp["depth"] = depth
    if features:
        comp["features"] = list(features)
    if selections:
        comp["selections"] = selections
    entry = {"type": kind, "prescribed_electric_potential": potentials, **physics}
    if kind == HARMONIC:
        entry["frequency"] = frequency if isinstance(frequency, str) else {"unit": "Hz", "values": list(frequency)}
    return {"openphysics": "0.3", "name": "eqs", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": copy.deepcopy(materials) if materials is not None else {"air": {}},
            "physics": {"e": entry}, "mesh": {"element_size": f"{size} {unit}"},
            "study": {"type": "single"} if kind == HARMONIC else
                     {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in time]}},
            "results": {"save_fields": False, "plots": False}}


def rect(name, x, y, w, h, material):
    return {"name": name, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": material}


def border(name):
    """The four sides of the void rectangle ``name`` as one conductor."""
    return {"boundary": {"any": [f"{name}.{side}" for side in ("left", "right", "bottom", "top")]}}


def circle(name, cx, cy, r, material):
    return {"name": name, "type": "circle", "cx": cx, "cy": cy, "r": r, "material": material}


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


RESOLUTION = ("W-FIELD-RESOLUTION", "W-CHARGE-TIME-STEP")


def codes(result, resolution=False):
    """The warnings; those of a coarse mesh or a long step only with ``resolution``: most documents here are coarse."""
    return [(d.code, d.path) for d in result.doc.diagnostics if d.code.startswith("W-")
            and (resolution or d.code not in RESOLUTION)]


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def two_layers(kind, volts="1 V", **kwargs):
    return eqs(kind, (0, 4, 0, 2), {"bottom": "0 V", "top": volts}, background="above", materials=LAYERS,
               features=[rect("board", 0, 0, 4, 1, "below")], size=kwargs.pop("size", 0.5), **kwargs)


def floating(kind, potentials=None, **kwargs):
    """A copper bead on the axis between plates and a ring electrode."""
    return eqs(kind, (0, 4, -3, 3), potentials or {"top": "1 V", "bottom": "0 V", "ring": "-0.5 V"},
               dimension="axisymmetric", materials={"air": {"relative_permittivity": 2.5}, "copper": COPPER},
               features=[circle("bead", 0, 0.4, 1, "copper"), rect("hoop", 2.5, -0.5, 0.5, 1, None)], size=0.5,
               selections={"ring": border("hoop")}, **kwargs)


LEAKY = {"air": {"relative_permittivity": 2.0, "electrical_conductivity": "1e-9 S/m"},
         "slab": {"relative_permittivity": 5.0, "electrical_conductivity": "3e-9 S/m"}}


def three(kind, potentials, **kwargs):
    return eqs(kind, (0, 6, 0, 3), potentials, materials=kwargs.pop("materials", LEAKY),
               features=[rect("slab", 0, 0, 6, 1, "slab"), rect("hole", 2.5, 1.6, 0.8, 0.6, None)], size=0.5,
               selections={"wire": border("hole")}, **kwargs)


# ----------------------------------------------------------------------------- K1

def own_arguments(doc, mesh, signals):
    """Written apart from simcase's: the materials from the document's JSON by feature name, the nodes of each conductor
    from the mesh, a shared node with the name written first."""
    comp, = doc["geometry"]["components"].values()
    of = {f["name"]: f["material"] for f in comp.get("features", [])}
    of["background"] = comp["background"]["material"]
    eps, sigma = {}, {}
    for region in mesh.region_names:
        m = doc["materials"][of[region]]
        e = m.get("relative_permittivity", 1.0)
        eps[region] = complex(e["re"], e["im"]) if isinstance(e, dict) else float(e)
        sigma[region] = float(str(m.get("electrical_conductivity", "0 S/m")).split()[0])
    taken, conductors = set(), {}
    for tag, v in signals.items():
        nodes = [n for n in sorted(set(np.asarray(mesh.boundary_edges[tag]).ravel().tolist())) if n not in taken]
        taken.update(nodes)
        conductors[tag] = (np.array(nodes), v)
    return {"relative_permittivity": eps, "electrical_conductivity": sigma, "conductors": conductors,
            "coordinate_system": "axisymmetric" if comp["dimension"] == "axisymmetric" else "cartesian"}


GRID = np.array([0.0, 1e-3, 2e-3, 3e-3, 5e-3, 7e-3])
SINE = {"waveform": "sine", "amplitude": "2 V", "frequency": "20 Hz", "phase": "0.5 rad"}
TABLE = {"waveform": "table", "time": {"unit": "ms", "values": [0, 4, 7]}, "values": {"unit": "V", "values": [0, 1, 0.5]}}
CASES_T = {
    "layers": (two_layers(TRANSIENT, "5 V", time=GRID), {"bottom": 0.0, "top": 5.0}),
    "floating": (floating(TRANSIENT, time=GRID), {"top": 1.0, "bottom": 0.0, "ring": -0.5}),
    "three": (three(TRANSIENT, {"bottom": "0 V", "wire": SINE, "top": TABLE}, time=GRID,
                    time_integration="backward_euler"),
              {"bottom": 0.0, "wire": lambda t: 2.0 * math.sin(2 * math.pi * 20.0 * t + 0.5),
               "top": lambda t: float(np.interp(t, [0.0, 0.004, 0.007], [0.0, 1.0, 0.5]))}),
}


@pytest.mark.parametrize("name", CASES_T)
def test_k1_transient_arrays_are_those_of_a_direct_call(name):
    doc, signals = CASES_T[name]
    r = solve(doc)
    per = "" if r.axisymmetric else "_per_depth"
    s = engine.solve_transient_electroquasistatic(
        r.mesh, time=GRID, time_integration=doc["physics"]["e"].get("time_integration", "sdirk2"),
        **own_arguments(doc, r.mesh, signals))
    a, want = r.arrays(), {"electric_potential": s.electric_potential, "electric_field": s.electric_field}
    for key in ("free_charge", "joule_power", "stored_energy"):
        want[key + per] = getattr(s, key + per)
    for key in ("charge", "current"):
        want[key + per] = np.stack([getattr(s, key + per)[n] for n in signals], axis=1)
    for key, v in want.items():
        assert sha(a[key]) == sha(v), key
    assert r.conductors == list(signals)
    np.testing.assert_allclose(a["region_joule_power" + per].sum(axis=1), a["joule_power" + per], rtol=1e-12, atol=1e-30)


CASES_H = {
    "layers": (two_layers(HARMONIC, "5 V", frequency=[50, 1000]), {"bottom": 0.0, "top": 5.0}, None),
    "floating": (floating(HARMONIC, frequency=[50]), {"top": 1.0, "bottom": 0.0, "ring": -0.5}, None),
    "three": (three(HARMONIC, {"bottom": "0 V", "wire": {"amplitude": "2 V", "phase": "0.5 rad"}, "top": "1 V"},
                    materials={"air": LEAKY["air"], "slab": {"relative_permittivity": {"re": 5.0, "im": 0.1}}},
                    frequency=[50, 2e4], admittance_matrix={"ground": ["bottom"]}),
              {"bottom": 0.0, "wire": cmath.rect(2.0, -0.5), "top": 1.0}, ["bottom"]),
}


@pytest.mark.parametrize("name", CASES_H)
def test_k1_harmonic_arrays_are_those_of_a_direct_call(name):
    doc, signals, ground = CASES_H[name]
    r = solve(doc)
    per, own = "" if r.axisymmetric else "_per_depth", own_arguments(doc, r.mesh, signals)
    frequencies = doc["physics"]["e"]["frequency"]["values"]
    s = [engine.solve_harmonic_electroquasistatic(r.mesh, frequency=float(f), **own) for f in frequencies]
    a = r.arrays()
    for key in ("electric_potential", "electric_field", "current_density"):
        assert sha(a[key]) == sha(np.stack([getattr(x, key) for x in s])), key
    assert sha(a["joule_power" + per]) == sha(np.array([getattr(x, "joule_power" + per) for x in s]))
    assert sha(a["current" + per]) == sha(np.array([[getattr(x, "current" + per)[n] for n in signals] for x in s]))
    np.testing.assert_allclose(a["region_joule_power" + per].sum(axis=1), a["joule_power" + per], rtol=1e-12, atol=1e-30)
    assert ("admittance" + per in a) == (ground is not None)
    if ground:
        nodes = {n: ids for n, (ids, _v) in own["conductors"].items()}
        rest = {n: ids for n, ids in nodes.items() if n not in ground}
        for k, f in enumerate(frequencies):
            y = engine.admittance_matrix(r.mesh, frequency=float(f), ground=np.concatenate([nodes[g] for g in ground]),
                                         **{**own, "conductors": rest})
            assert sha(a["admittance" + per][k]) == sha(y)
            conductance, capacitance = r.conductance_capacitance
            assert sha(conductance[k]) == sha(y.real) and sha(capacitance[k]) == sha(-y.imag / (2 * np.pi * float(f)))
        assert r.matrix_conductors == list(rest)


# ----------------------------------------------------------------------------- K2, K3

def relaxation_errors(time):
    """(interface potential over the drive, interface charge over its final value, delivered charge over its largest)."""
    r = solve(two_layers(TRANSIENT, "10 V", time=time))
    u, q, delivered = two_layer_plate_step(thickness=(1e-3, 1e-3), relative_permittivity=EPS[::-1],
                                           electrical_conductivity=SIGMA[::-1], electric_potential=10.0, time=time)
    middle = np.flatnonzero(np.isclose(r.node_coordinates[:, 1], 1e-3))
    (names, charge), = r.interface_charge.items()
    assert set(names) == {"board", "background"}
    width, top = 4e-3, r.conductors.index("top")
    return (np.max(np.abs(r.electric_potential[:, middle] - u[:, None])) / 10.0,
            np.max(np.abs(charge / width - q)) / abs(q[-1]),
            np.max(np.abs(r.charge[:, top] / width - delivered)) / np.max(delivered)), r


def test_k2_two_layers_relax_as_the_closed_form():
    errors, r = relaxation_errors(np.linspace(0.0, 5 * TAU, 401))
    assert max(errors) <= 1e-5, errors
    assert codes(r) == []


def test_k2_a_grid_over_seventeen_decades():
    errors, _r = relaxation_errors(np.concatenate([[0.0], np.logspace(-13, 4, 341)]))
    assert errors[0] <= 5e-4, errors


def test_k3_the_capacitive_and_the_resistive_divider():
    r = solve(two_layers(TRANSIENT, "10 V", time=np.linspace(0.0, 60 * TAU, 601)))
    middle = np.flatnonzero(np.isclose(r.node_coordinates[:, 1], 1e-3))
    assert np.max(np.abs(r.electric_potential[0, middle] - 10.0 * EPS[1] / sum(EPS))) <= 1e-12 * 10.0
    assert np.max(np.abs(r.electric_potential[-1, middle] - 10.0 * SIGMA[1] / sum(SIGMA))) <= 1e-10 * 10.0


# ----------------------------------------------------------------------------- K4, K5

@pytest.mark.parametrize("case", ["conducting", "loss_tangent", "two_layers"])
def test_k4_the_impedance_of_a_lossy_capacitor(case):
    frequencies = [1e-3, 50.0, 1e6]
    if case == "two_layers":
        doc, h, eps, sigma = two_layers(HARMONIC, "3 V", frequency=frequencies, depth="7 mm"), (1e-3, 1e-3), EPS, SIGMA
    else:
        m = {"conducting": {"relative_permittivity": 3.0, "electrical_conductivity": "1e-8 S/m"},
             "loss_tangent": {"relative_permittivity": {"re": 3.0, "im": 0.06}}}[case]
        h, eps, sigma = (2e-3,), (3.0 if case == "conducting" else 3.0 + 0.06j,), (1e-8 if case == "conducting" else 0.0,)
        doc = eqs(HARMONIC, (0, 4, 0, 2), {"bottom": "0 V", "top": "3 V"}, materials={"air": m}, size=0.5, depth="7 mm",
                  frequency=frequencies)
    s = solve(doc).summary()
    for f, point in zip(frequencies, s["frequencies"]):
        y = 4e-3 * 7e-3 * layered_plate_admittance(thickness=h, relative_permittivity=eps, electrical_conductivity=sigma,
                                                   frequency=f)
        two = point["two_terminal"]
        z = complex(two["impedance"]["re"], two["impedance"]["im"])
        assert abs(z * y - 1.0) <= 1e-12, f
        assert abs(two["parallel_resistance"]["value"] * y.real - 1.0) <= 1e-12 * abs(y) / y.real
        assert abs(two["parallel_capacitance"]["value"] / (-y.imag / (2 * math.pi * f)) - 1.0) <= 1e-12 * abs(y / y.imag)
        assert abs(two["loss_tangent"]["value"] / (y.real / -y.imag) - 1.0) <= 1e-12 * abs(y) / min(y.real, -y.imag)
        assert abs(point["joule_power"]["value"] / (0.5 * 9.0 * y.real) - 1.0) <= 1e-12


def test_k5_two_concentric_shells():
    a, b, c = 1.0, 2.0, 3.0
    materials = {"inner": {"relative_permittivity": 2.0, "electrical_conductivity": "4e-8 S/m"},
                 "outer": {"relative_permittivity": 5.0, "electrical_conductivity": "1e-8 S/m"}}
    y = two_shell_admittance(position=(1e-3, 2e-3, 3e-3), relative_permittivity=(2.0, 5.0),
                             electrical_conductivity=(4e-8, 1e-8), frequency=100.0)
    errors = []
    for size in (0.2, 0.1, 0.05):
        doc = eqs(HARMONIC, (0, 3.5, -3.5, 3.5), {"core": "1 V", "case": "0 V"}, dimension="axisymmetric", size=size,
                  materials=materials, background="outer", frequency=[100],
                  features=[rect("rest", 0, -3.5, 3.5, 7, None), circle("far", 0, 0, c, "outer"),
                            circle("near", 0, 0, b, "inner"), circle("hole", 0, 0, a, None)],
                  selections={"core": {"boundary": "hole.boundary"}, "case": {"boundary": "far.boundary"}})
        r = solve(doc)
        errors.append(abs(r.two_terminal["admittance"][0] / y - 1.0))
    orders = [math.log2(errors[k] / errors[k + 1]) for k in range(2)]
    assert errors[-1] <= 2e-3 and min(orders) >= 1.8, (errors, orders)


# ----------------------------------------------------------------------------- K6 to K9

def test_k6_a_frequency_and_the_periodic_state_in_time_are_one_field():
    tau = epsilon_0 * 5.0 / 1e-9
    f, volts, phases = 1.0 / tau, {"bottom": 1.0, "wire": 2.0, "top": 1.5}, {"bottom": 0.0, "wire": 90.0, "top": -45.0}
    h = solve(three(HARMONIC, {n: {"amplitude": f"{v} V", "phase": f"{phases[n]} deg"} for n, v in volts.items()},
                    frequency=[f]))
    # the harmonic kinds give the phase of a cosine, the waveform that of a sine
    drive = {n: {"waveform": "sine", "amplitude": f"{v} V", "frequency": f"{f!r} Hz", "phase": f"{phases[n] + 90.0} deg"}
             for n, v in volts.items()}
    t = np.arange(10 * 200 + 201) / 200.0 / f
    r = solve(three(TRANSIENT, drive, time=t))
    last, omega = t[-200:], 2 * math.pi * f
    coefficient = 2.0 / 200 * np.exp(1j * omega * last)          # of exp(-i omega t)
    charge, conduction = coefficient @ r.charge[-200:], coefficient @ r.current[-200:]
    total = h.current[0]
    assert np.max(np.abs(-1j * omega * charge - total)) <= 1e-3 * np.max(np.abs(total))
    x, tri = h.node_coordinates, np.asarray(h.mesh.triangles)
    sigma = np.array([h.solver_arguments["electrical_conductivity"][n] for n in h.mesh.region_names])[h.mesh.regions]
    p = x[tri]
    edge = np.roll(p, -1, axis=1) - np.roll(p, 1, axis=1)        # grad phi_i = (edge_y, -edge_x) / (2 area)
    area2 = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1])
    grad = np.stack([edge[..., 1], -edge[..., 0]], axis=2) / area2[:, None, None]
    np.testing.assert_allclose(-np.einsum("tad,ta->td", grad, h.electric_potential[0][tri]), h.electric_field[0],
                               atol=1e-9 * np.max(np.abs(h.electric_field[0])))
    nodal = np.zeros(len(x), dtype=complex)
    np.add.at(nodal, tri, -np.einsum("tad,td->ta", grad, h.electric_field[0]) * (sigma * np.abs(area2) / 2)[:, None])
    want = np.array([nodal[ids].sum() for ids, _v in h.solver_arguments["conductors"].values()])
    assert np.max(np.abs(conduction - want)) <= 1e-3 * np.max(np.abs(want))
    assert np.max(np.abs(np.conj(total) - total)) > 0.1 * np.max(np.abs(total))      # a flipped phase would show


def test_k7_floating_copper():
    r = solve(floating(TRANSIENT, time=[0.0, 1e-3, 1.0]))
    low, high = r.region_electric_potential_range
    j = list(r.mesh.region_names).index("bead")
    # index 0 is before any conduction, so the copper is one potential from the first step on
    assert np.max(high[1:, j] - low[1:, j]) <= 1e-12 and np.all(np.abs(low[1:, j]) > 0.01) and high[0, j] - low[0, j] > 0.1
    largest = np.max(np.abs(r.charge))
    copper = sum(q for names, q in r.interface_charge.items() if "bead" in names)
    assert np.max(np.abs(copper)) <= 1e-12 * largest
    assert np.max(np.abs(r.charge.sum(axis=1))) <= 1e-12 * largest
    h = solve(floating(HARMONIC, frequency=[50]))
    assert h.region_electric_potential_deviation[0, j] <= 1e-12
    assert abs(h.region_electric_potential[0, j] - low[-1, j]) <= 1e-10
    assert abs(h.current[0].sum()) <= 1e-12 * np.max(np.abs(h.current))


def test_an_interface_that_electrodes_hold_whole_is_not_listed():
    """Two materials meet across a gap between two electrodes with no node of their own: no charge of theirs to give."""
    doc = eqs(TRANSIENT, (0, 6, 0, 3), {"one": "0 V", "two": "1 V"}, materials=LEAKY, size=0.5, time=[0.0, 1e-3],
              features=[rect("slab", 0, 0, 6, 1.5, "slab"), rect("a", 0, 1, 2.9, 1, None), rect("b", 3.1, 1, 2.9, 1, None)],
              selections={"one": border("a"), "two": border("b")})
    r = solve(doc)
    held = np.concatenate([ids for ids, _v in r.solver_arguments["conductors"].values()])
    tri, regions = np.asarray(r.mesh.triangles), np.asarray(r.mesh.regions)
    common = np.intersect1d(tri[regions == 0], tri[regions == 1])
    assert len(common) >= 2 and np.isin(common, held).all()
    assert r.interface_charge == {} and r.arrays()["interface_free_charge_per_depth"].shape == (2, 0)
    r.summary()


def test_k8_without_conductivity_it_is_electrostatics():
    insulators = {"air": {"relative_permittivity": 2.0}, "slab": {"relative_permittivity": 5.0}}
    volts = {"bottom": "0 V", "wire": "2 V", "top": "1 V"}
    r = solve(three(TRANSIENT, volts, materials=insulators, time=[0.0, 1.0]))
    static = three(TRANSIENT, volts, materials=insulators, time=[0.0, 1.0])
    static["physics"]["e"]["type"], static["study"] = "em.electrostatics2d", {"type": "single"}
    e = solve(static)
    want = np.array([e.solved.charge_per_depth[n] for n in r.conductors])
    assert np.max(np.abs(r.charge - want)) <= 1e-12 * np.max(np.abs(want))
    assert np.max(np.abs(r.electric_potential - e.solved.electric_potential)) <= 1e-12 * 2.0
    h = solve(three(HARMONIC, volts, materials=insulators, frequency=[1e3], admittance_matrix={"ground": ["bottom"]}))
    conductance, (c,) = h.conductance_capacitance
    applied = np.array([h.voltages[n].real for n in h.matrix_conductors])
    assert np.max(np.abs(c @ applied - want[1:])) <= 1e-12 * np.max(np.abs(want))
    assert np.max(np.abs(conductance)) <= 1e-12 * 2 * math.pi * 1e3 * np.max(np.abs(c))


@pytest.mark.parametrize("dimension", ["2d", "axisymmetric"])
def test_k9_one_shape_in_every_length_unit(dimension):
    scale, found = {"nm": 1e-9, "um": 1e-6, "mm": 1e-3, "m": 1.0}, {}
    for unit, metres in scale.items():
        by = metres if dimension == "axisymmetric" else 1.0
        r = solve(two_layers(TRANSIENT, "10 V", time=[0.0, 0.01, 0.02], unit=unit, dimension=dimension))
        h = solve(two_layers(HARMONIC, "10 V", frequency=[1e-3], unit=unit, dimension=dimension))
        middle = np.isclose(r.node_coordinates[:, 1], metres, atol=1e-6 * metres)      # nm meshes differ: nodes sit on 1 pm steps
        low, high = r.electric_potential[:, middle].min(axis=1), r.electric_potential[:, middle].max(axis=1)
        found[unit] = (low, high, r.charge / by, h.two_terminal["admittance"] / by)
    for unit in ("nm", "um", "m"):
        for mine, reference in zip(found[unit], found["mm"]):
            assert np.max(np.abs(mine - reference)) <= 1e-9 * np.max(np.abs(reference)), unit


# ----------------------------------------------------------------------------- K10

def brute_worst(time, materials):
    """(factor, step, tau) of the largest reversal over every step and every material, one at a time."""
    gamma = 1.0 - 1.0 / math.sqrt(2.0)
    worst = (1.0, None, None)
    for dt in np.diff(time):
        for eps, sigma in materials:
            tau = epsilon_0 * eps / sigma
            z = dt / tau
            factor = (1.0 - (1.0 - 2.0 * gamma) * z) / (1.0 + gamma * z) ** 2
            worst = min(worst, (factor, dt, tau))
    return worst


@pytest.mark.parametrize("time", [np.concatenate([[0.0], np.logspace(-13, 4, 18)]),
                                  np.array([0, 1e-11, 1e-10, 2e-10, 3e-10, 1e6])], ids=["log", "six"])
@pytest.mark.parametrize("sigma", [SIGMA, (3.0, 1e-9)], ids=["slow", "fast"])
def test_k10_a_reversed_charge_is_named(time, sigma):
    doc = two_layers(TRANSIENT, time=time)
    for name, value in zip(("below", "above"), sigma):
        doc["materials"][name]["electrical_conductivity"] = f"{value} S/m"
    r = solve(doc)
    found = [d for d in r.doc.diagnostics if d.code.startswith("W-") and d.code not in RESOLUTION]
    factor, dt, tau = brute_worst(time, list(zip(EPS, sigma)))
    if factor >= -0.01:
        assert found == [] and (sigma, len(time)) == (SIGMA, 6)        # its long step is 1e8 relaxation times
        return
    d, = found
    assert (d.code, d.path) == ("W-CHARGE-REVERSAL", "study.time")
    region = "board" if tau == epsilon_0 * EPS[0] / sigma[0] else "background"
    assert d.message.startswith(f"region '{region}': ") and "'backward_euler'" in d.message
    assert f"a time step of {dt:.3g} s is {dt / tau:.3g} relaxation times eps/sigma ({tau:.3g} s)" in d.message
    assert f"(factor {factor:.2f} per step)" in d.message


def test_k10_backward_euler_and_short_steps_are_not_warned_about():
    long_steps = [0.0, 1.0, 2.0]
    assert codes(solve(two_layers(TRANSIENT, time=long_steps))) == [("W-CHARGE-REVERSAL", "study.time")]
    assert codes(solve(two_layers(TRANSIENT, time=long_steps, time_integration="backward_euler"))) == []
    assert codes(solve(two_layers(TRANSIENT, time=[0.0, 0.01, 0.02]))) == []


def test_k10_potentials_that_meet():
    at = "physics.e.prescribed_electric_potential.left"
    apart = {"bottom": "0 V", "left": SINE}
    assert codes(solve(eqs(TRANSIENT, (0, 4, 0, 2), apart, time=GRID))) == [("W-POTENTIAL-JUMP", at)]
    assert codes(solve(eqs(TRANSIENT, (0, 4, 0, 2), {"bottom": SINE, "left": SINE}, time=GRID))) == []
    turned = {"bottom": "1 V", "left": {"amplitude": "1 V", "phase": "90 deg"}}
    assert codes(solve(eqs(HARMONIC, (0, 4, 0, 2), turned, frequency=[50]))) == [("W-POTENTIAL-JUMP", at)]
    same = {"bottom": "1 V", "left": {"amplitude": "1 V", "phase": "0 deg"}}
    assert codes(solve(eqs(HARMONIC, (0, 4, 0, 2), same, frequency=[50]))) == []


def test_k10_conductors_of_the_matrix_that_meet_at_one_potential():
    """The matrix holds 'left' 1 V from 'bottom' though both are written at 1 V; two grounds that meet are one conductor."""
    volts = {"bottom": "1 V", "left": "1 V", "top": "0 V"}
    doc = eqs(HARMONIC, (0, 4, 0, 2), {"bottom": "1 V", "left": "1 V"}, frequency=[50],
              admittance_matrix={"ground": ["bottom"]})
    assert codes(solve(doc)) == [("W-POTENTIAL-JUMP", "physics.e.admittance_matrix")]
    three_names = eqs(HARMONIC, (0, 4, 0, 2), volts, frequency=[50], admittance_matrix={"ground": ["bottom", "left"]})
    message = [d.message for d in solve(three_names).doc.diagnostics if d.path == "physics.e.admittance_matrix"]
    assert len(message) == 1 and "'left' and 'top'" in message[0] and "'bottom' and 'left'" not in message[0]


QUASISTATIC = [("W-QUASISTATIC", "physics.e.frequency")]


def skin_frequency(depth):
    return 1.0 / (math.pi * mu_0 * 5.8e7 * depth ** 2)


@pytest.mark.parametrize("part, warned", [(0.9, []), (1.1, QUASISTATIC)])
def test_k10_a_plate_against_the_skin_depth(part, warned):
    doc = eqs(HARMONIC, (0, 6, 0, 3), {"bottom": "0 V", "top": "1 V"}, materials={"air": {}, "copper": COPPER}, size=0.5,
              features=[rect("plate", 1, 1, 4, 1, "copper")], frequency=[skin_frequency(1e-3 / part)])
    r = solve(doc)
    assert codes(r) == warned
    if warned:
        assert "region 'plate'" in r.doc.diagnostics[-1].message and "1.1 skin depths" in r.doc.diagnostics[-1].message


@pytest.mark.parametrize("part, warned", [(0.045, []), (0.055, QUASISTATIC)])
def test_k10_a_box_against_the_wavelength(part, warned):
    f = part * c0 / (math.sqrt(4.0) * 40e-3)
    doc = eqs(HARMONIC, (0, 40, 0, 10), {"bottom": "0 V", "top": "1 V"}, materials={"air": {"relative_permittivity": 4.0}},
              size=2, frequency=[f / 10, f])
    r = solve(doc)
    assert codes(r) == warned
    if warned:
        assert f"at {f:.6g} Hz" in r.doc.diagnostics[-1].message


@pytest.mark.parametrize("part, warned", [(0.1, []), (0.3, QUASISTATIC), (0.9, QUASISTATIC)])
def test_k10_the_inductance_of_a_current_path(part, warned):
    doc = eqs(HARMONIC, (0, 20, 0, 1), {"left": "0 V", "right": "1 V"}, materials={"copper": COPPER}, background="copper",
              size=0.5, frequency=[skin_frequency(1e-3 / part)])
    r = solve(doc)
    assert codes(r) == warned
    if warned:
        assert "inductance" in r.doc.diagnostics[-1].message


# ----------------------------------------------------------------------------- an independent review's findings (post hoc)

def inductive_part(r, k=0):
    """The estimated part of the terminals' impedance that the missing induction makes."""
    return r.inductive_part()(r.solved[k], float(r.frequency[k])) / r.apparent_power(k)


def wet_layer(sigma, frequency=1e7):
    wet = {"wet": {"relative_permittivity": 80, "electrical_conductivity": f"{sigma!r} S/m"}}
    return eqs(HARMONIC, (0, 500, 0, 1), {"bottom": "0 V", "top": "1 V"}, materials=wet, background="wet", size=1,
               frequency=[frequency])


def test_a_long_conducting_layer_between_electrodes_is_a_line():
    """Fed at one end, its admittance is that of a line, tanh(g L)/(g L) of the quasistatic one with g^2 = -i omega mu0
    (sigma - i omega eps): the first-order part |g L|^2/3 is the estimate, below and above the 5 % limit."""
    omega_eps = 2 * math.pi * 1e7 * 80 * epsilon_0
    r = solve(wet_layer(1.05 * omega_eps))
    first = 2 * math.pi * 1e7 * mu_0 * abs(1.05 * omega_eps - 1j * omega_eps) * 0.5 ** 2 / 3
    assert abs(inductive_part(r) / first - 1.0) <= 1e-2 and codes(r) == QUASISTATIC
    per_hertz = 2 * math.pi * mu_0 * 1.0 * 0.5 ** 2 / 3                                       # at 1 S/m
    assert codes(solve(wet_layer(1.0, 0.04 / per_hertz))) == []
    assert codes(solve(wet_layer(1.0, 0.06 / per_hertz))) == QUASISTATIC


def hairpin(dimension, second="copper"):
    """Two copper sheets (tubes) 0.1 mm thick, about 4 mm apart and 20 mm long, joined at the top; electrodes at the feet."""
    x = 10 if dimension == "axisymmetric" else 5
    gap = 4 if dimension == "axisymmetric" else 4.1
    feet = {k: {"boundary": {"any": [f"{v}.{side}" for side in ("left", "right", "top")]}} for k, v in
            (("one", "foot1"), ("two", "foot2"))}
    return eqs(HARMONIC, (0, 2 * x + gap, 0, 26), {"one": "0 V", "two": "1 V"}, dimension=dimension, size=1,
               materials={"air": {}, "copper": COPPER, "same": COPPER}, frequency=[1e4], selections=feet,
               features=[rect("near", x, 1, 0.1, 20, "copper"), rect("far", x + gap, 1, 0.1, 20, second),
                         rect("web", x, 21, gap + 0.1, 0.1, "copper"), rect("foot1", x, 0, 0.1, 1, None),
                         rect("foot2", x + gap, 0, 0.1, 1, None)])


@pytest.mark.parametrize("dimension, reviewed", [("axisymmetric", 0.82), ("2d", 0.83)])
def test_the_field_between_go_and_return_counts(dimension, reviewed):
    r = solve(hairpin(dimension))
    assert abs(inductive_part(r) / reviewed - 1.0) <= 0.2 and codes(r) == QUASISTATIC
    parted = solve(hairpin(dimension, "same"))                     # the same copper in two regions
    assert abs(inductive_part(parted) / inductive_part(r) - 1.0) <= 1e-9 and codes(parted) == QUASISTATIC


def test_opposite_charges_on_two_faces_are_both_given():
    t = np.arange(0.0, 0.06 + 1e-9, 2.5e-4)
    materials = {"oil": {"relative_permittivity": 2.2, "electrical_conductivity": "3e-9 S/m"},
                 "board": {"relative_permittivity": 4.4, "electrical_conductivity": "1e-10 S/m"}}
    r = solve(eqs(TRANSIENT, (0, 4, 0, 3), {"bottom": "0 V", "top": "1 kV"}, materials=materials, background="oil",
                  features=[rect("board", 0, 1, 4, 1, "board")], time=t))
    (names, total), = r.interface_charge.items()
    plus, minus = r.interface_charge_by_sign[names]
    # two oil layers in series are one of 2 mm: the charge of one face is the free charge between it and the board
    _u, face, _q = two_layer_plate_step(thickness=(2e-3, 1e-3), relative_permittivity=(2.2, 4.4),
                                        electrical_conductivity=(3e-9, 1e-10), electric_potential=1000.0, time=t)
    face = 4e-3 * face
    assert np.max(np.abs(plus - face)) <= 1e-4 * face[-1] and np.max(np.abs(minus + face)) <= 1e-4 * face[-1]
    assert face[-1] == pytest.approx(1.2365e-7, rel=1e-4)
    assert np.max(np.abs(plus + minus - total)) <= 1e-12 * face[-1]
    entry, = r.summary()["interfaces"]
    assert entry["positive_free_charge_per_depth_at_end"]["value"] == plus[-1]
    assert entry["negative_free_charge_per_depth_at_end"]["value"] == minus[-1]


def test_warnings_of_a_run_can_be_accepted(tmp_path):
    from simcase.cli import main

    def end(name, doc):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(doc), encoding="utf-8")
        return main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / name)])
    long_steps = two_layers(TRANSIENT, time=[0.0, 1.0, 2.0])
    assert end("refused", long_steps) == 3
    at_entry = copy.deepcopy(long_steps)
    at_entry["physics"]["e"]["accept"] = {code: "only the end counts" for code in ("W-CHARGE-REVERSAL", "W-CHARGE-TIME-STEP")}
    assert end("accepted_at_the_entry", at_entry) == 0
    long_steps["study"]["time"] = {"value": long_steps["study"]["time"], "accept": {
        code: "only the end counts" for code in ("W-CHARGE-REVERSAL", "W-CHARGE-TIME-STEP")}}
    assert end("accepted", long_steps) == 0
    coarse = two_layers(TRANSIENT, SINE, time=[0.0, 0.004, 0.008])
    assert end("coarse", coarse) == 3 and not (tmp_path / "coarse" / "summary.json").exists()          # before the solve
    coarse["study"]["time"] = {"value": coarse["study"]["time"], "accept": {
        code: "a first look" for code in ("W-WAVEFORM-SAMPLING", "W-CHARGE-TIME-STEP")}}
    assert end("coarse_accepted", coarse) == 0
    layer = wet_layer(1.0)
    assert end("layer", layer) == 3
    layer["physics"]["e"]["frequency"] = {"value": layer["physics"]["e"]["frequency"],
                                          "accept": {"W-QUASISTATIC": "a check of the static limit"}}
    assert end("layer_accepted", layer) == 0


@pytest.mark.parametrize("volts", [("0 V", "1 V"), ("0 V", "0 V"), ("1 V", "1 V")])
def test_a_matrix_is_judged_by_its_columns(volts):
    """The matrix does not depend on the written potentials, so its warning does not either."""
    doc = eqs(HARMONIC, (0, 200, 0, 4), dict(zip(("bottom", "top"), volts)), background="wet", size=2, frequency=[100, 4e4],
              materials={"wet": {"electrical_conductivity": "2e4 S/m"}}, admittance_matrix={"ground": ["bottom"]})
    r = solve(doc)
    assert codes(r) == QUASISTATIC and "at 40000 Hz" in r.doc.diagnostics[-1].message
    assert ("'top' alone at 1 V" in r.doc.diagnostics[-1].message) == (volts[0] == volts[1])
    del doc["physics"]["e"]["admittance_matrix"]
    assert codes(solve(doc)) == ([] if volts[0] == volts[1] else QUASISTATIC)


def test_permeability_and_dielectric_loss_count():
    layer = wet_layer(1.0, 100.0)
    assert codes(solve(layer)) == []
    layer["materials"]["wet"]["relative_permeability"] = 1000
    magnetic = solve(layer)
    assert codes(magnetic) == QUASISTATIC
    assert inductive_part(magnetic) == pytest.approx(1000 * 2 * math.pi * 100.0 * mu_0 * 0.25 / 3, rel=1e-3)
    # one rod, its loss written as a conductivity and as a complex permittivity: 1.3 skin depths wide
    f, loss = 1e9, 200.0
    rod = {"conductivity": {"electrical_conductivity": f"{2 * math.pi * f * epsilon_0 * loss!r} S/m"},
           "permittivity": {"relative_permittivity": {"re": 1.0, "im": loss}}}
    for record in rod.values():
        r = solve(eqs(HARMONIC, (0, 8, 0, 8), {"bottom": "0 V", "top": "1 V"}, materials={"air": {}, "rod": record}, size=1,
                      features=[circle("rod", 4, 4, 3, "rod")], frequency=[f]))
        assert ["region 'rod'" in d.message and "skin depths" in d.message for d in r.doc.diagnostics
                if d.code == "W-QUASISTATIC"].count(True) == 1


@pytest.mark.parametrize("steps, warned", [(20, []), (19, [("W-WAVEFORM-SAMPLING", "study.time")])])
def test_a_sine_needs_twenty_steps_in_a_period(steps, warned):
    doc = eqs(TRANSIENT, (0, 4, 0, 2), {"bottom": "0 V", "top": SINE}, time=np.arange(steps + 1) / (20.0 * steps))
    assert codes(solve(doc)) == warned


# the search for silent errors (docs, "Validation"): two estimates, each against closed forms

@pytest.mark.parametrize("scheme, steps, warned", [("backward_euler", 3, True), ("backward_euler", 60, False), ("sdirk2", 1, True),
                                                   ("sdirk2", 8, False)])
def test_long_steps_are_told_with_their_error(scheme, steps, warned):
    t = np.linspace(0.0, 3 * TAU, steps + 1)
    errors, r = None, solve(two_layers(TRANSIENT, "10 V", time=t, time_integration=scheme))
    _u, q, delivered = two_layer_plate_step(thickness=(1e-3, 1e-3), relative_permittivity=EPS[::-1],
                                            electrical_conductivity=SIGMA[::-1], electric_potential=10.0, time=t)
    (charge,), top = r.interface_charge.values(), r.conductors.index("top")
    errors = [np.max(np.abs(mine / 4e-3 - exact)) / np.max(np.abs(exact)) for mine, exact in ((charge, q), (r.charge[:, top], delivered))]
    assert (("W-CHARGE-TIME-STEP", "study.time") in codes(r, resolution=True)) == warned == (max(errors) > 0.03)
    if r.time_error is None:
        assert max(errors) < 0.03 and r.time_check.startswith("not repeated")
    else:
        assert 0.5 * max(errors) <= r.time_error <= 2.5 * max(errors)
    s = r.summary()
    assert s["estimated_time_error"] == r.time_error and s["time_error_check"] == r.time_check


@pytest.mark.parametrize("size, warned", [(4, True), (1, False)])
def test_a_coarse_mesh_is_told_with_its_error(size, warned):
    """A coaxial section, radii 1 and 20 mm."""
    doc = eqs(HARMONIC, (1, 20, 0, 19), {"left": "1 V", "right": "0 V"}, dimension="axisymmetric", size=size, frequency=[50],
              materials={"air": {"electrical_conductivity": "1e-6 S/m"}})
    r = solve(doc)
    y = 2 * math.pi * 19e-3 / math.log(20) * (1e-6 - 2j * math.pi * 50 * epsilon_0)
    error = abs(r.two_terminal["admittance"][0] / y - 1)
    assert 0.3 * error <= r.field_error <= 2.5 * error and (r.field_error > 0.02) == warned
    assert (("W-FIELD-RESOLUTION", "mesh.element_size") in codes(r, resolution=True)) == warned
    assert r.summary()["estimated_mesh_error"] == r.field_error


def coaxial(kind, **kwargs):
    return eqs(kind, (1, 20, 0, 19), {"left": kwargs.pop("volts", "1 V"), "right": "0 V"}, dimension="axisymmetric", size=4,
               materials={"air": {"electrical_conductivity": "1e-6 S/m"}}, **kwargs)


def test_a_mesh_is_judged_when_the_potentials_begin_and_end_at_zero():
    """EQ-2 of review 84: a triangle in time has no field at its first and last instants."""
    triangle = {"waveform": "table", "time": {"unit": "s", "values": [0, 1e-3, 2e-3]}, "values": {"unit": "V", "values": [0, 1, 0]}}
    r = solve(coaxial(TRANSIENT, volts=triangle, time=np.linspace(0, 2e-3, 9)))
    exact = 2 * math.pi * 19e-3 / math.log(20) * (epsilon_0 + 1e-6 * 0.5e-3)          # polarization and conduction at 1 ms
    error = abs(r.charge[4, r.conductors.index("left")] / exact - 1)
    assert error > 0.05 and 0.4 * error < r.field_error < 2.5 * error
    assert ("W-FIELD-RESOLUTION", "mesh.element_size") in codes(r, resolution=True)


def test_a_sign_of_a_charge_that_shows_in_one_run_alone_is_no_failure():
    """EQ-1 of review 84: with every step halved one sign of an interface's charge was zero throughout, 0/0."""
    from simcase.results_common import dumps_summary
    heights, eps, sigma = (0.5682, 0.4254, 0.5094, 0.9587), (4.8, 16.0, 7.3, 9.5), (4.7e-8, 4.1e-7, 2e-8, 1e-8)
    table = {"waveform": "table", "time": {"unit": "s", "values": [0.0, 0.00099, 0.0016, 0.0026, 0.0033]},
             "values": {"unit": "V", "values": [0, 1, -0.7, 0.4, 0]}}
    r = solve(eqs(TRANSIENT, (0, 1, 0, 2.4617), {"bottom": "0 V", "top": table}, background="m3", size=0.5,
                  materials={f"m{i}": {"relative_permittivity": e, "electrical_conductivity": f"{s} S/m"}
                             for i, (e, s) in enumerate(zip(eps, sigma))},
                  features=[rect(f"l{i}", 0, round(sum(heights[:i]), 4), 1, heights[i], f"m{i}") for i in range(3)],
                  time=[0.0, 2.9e-05, 0.00014, 0.00068, 0.00099, 0.0016, 0.0026, 0.0033], time_integration="sdirk2"))
    assert 0.05 < r.time_error < 1.5 and ("W-CHARGE-TIME-STEP", "study.time") in codes(r, resolution=True)
    assert "NaN" not in dumps_summary(r.summary())


def probe(size, **kwargs):
    """A small electrode at a potential close to the one it would float at, between plates."""
    return eqs(HARMONIC, (0, 4, 0, 3), {"bottom": "0 V", "top": "1 V", "pin": kwargs.pop("volts", "0.45 V")}, size=size,
               features=[rect("hole", 1.9, 1.4, 0.2, 0.2, None)], selections={"pin": border("hole")}, frequency=[50],
               materials={"air": {"electrical_conductivity": "1e-9 S/m"}}, **kwargs)


@functools.lru_cache(maxsize=1)
def fine_probe():
    """The reference of ``probe``, solved once: its currents at 0.45 V, and its matrix, which holds at any potentials."""
    return solve(probe(0.03, admittance_matrix={"ground": ["bottom"]}))


def lossy_speck(size, kind=HARMONIC, **kwargs):
    """A small square that conducts a little, in a dielectric of a high permittivity that does not."""
    return eqs(kind, (0, 6, 0, 6), {"bottom": "0 V", "top": "1 V"}, size=size, background="water",
               features=[rect("speck", 2.4, 2.4, 1.2, 1.2, "speck")], **kwargs,
               materials={"water": {"relative_permittivity": 80}, "speck": {"relative_permittivity": 3, "electrical_conductivity": "1e-9 S/m"}})


def test_the_current_of_a_small_electrode_is_judged_by_itself():
    """EQ-3: the energy of the whole field hardly sees it."""
    r, fine = solve(probe(0.3)), fine_probe()
    j = r.conductors.index("pin")
    error = abs(r.current[0, j] / fine.current[0, j] - 1)
    assert error > 0.05 and 0.5 * error < r.field_error < 2 * error and "current of 'pin'" in r.field_error_of
    assert abs(r.current[0, 1] / fine.current[0, 1] - 1) < 0.02


@pytest.mark.parametrize("kind, series", [(HARMONIC, {"frequency": [50]}), (TRANSIENT, {"time": np.linspace(0, 1e-3, 5)})])
def test_the_loss_of_a_small_body_is_judged_by_itself(kind, series):
    """EQ-3; in time the run is short against the relaxation times, so that the permittivity shapes the field."""
    r, fine = solve(lossy_speck(0.6, kind, **series)), solve(lossy_speck(0.06, kind, **series))
    error = abs(r.joule_power[-1] / fine.joule_power[-1] - 1)
    assert error > 0.1 and 0.5 * error < r.field_error < 2 * error and "loss" in r.field_error_of
    whole = "current" if kind == HARMONIC else "charge"
    assert abs(getattr(r, whole)[-1, 0] / getattr(fine, whole)[-1, 0] - 1) < 0.02
    assert r.summary()["estimated_mesh_error_of"] == r.field_error_of


def test_the_loss_at_the_first_instant_is_judged():
    """EQ-2 of the review of b517a6fdcd: the loss is the largest before any charge has gathered. The run is long, so the later
    instants are shaped by conduction."""
    time = np.concatenate([[0.0], np.geomspace(1e-3, 30, 7)])                     # the speck relaxes in some 0.1 s
    r, fine = (solve(lossy_speck(size, TRANSIENT, time=time)) for size in (0.6, 0.1))
    assert fine.joule_power.argmax() == 0
    error = np.max(np.abs(r.joule_power - fine.joule_power)) / fine.joule_power[0]
    assert error > 0.1 and 0.5 * error < r.field_error < 2 * error and r.field_error_of == "the loss at the first time"
    assert ("W-FIELD-RESOLUTION", "mesh.element_size") in codes(r, resolution=True)


def near_wire(size, near, **mesh):
    """A wire in a square whose elements have a size of their own."""
    doc = eqs(HARMONIC, (0, 10, 0, 10), {"wire": "1 V", "bottom": "0 V", "top": "0 V"}, size=size, frequency=[50],
              materials={"air": {"electrical_conductivity": "1e-9 S/m"}}, selections={"wire": {"boundary": "hole.boundary"}},
              features=[{**rect("near", 3, 3, 4, 4, "air"), "element_size": f"{near} mm"}, circle("hole", 5, 5, 0.5, None)])
    doc["mesh"].update(mesh)
    return doc


def test_the_sizes_that_shapes_have_of_their_own_are_named():
    """EQ-1 of the review of b517a6fdcd: a smaller mesh.element_size alone does nothing for them."""
    (warning,) = [d for d in solve(near_wire(1, 0.6)).doc.diagnostics if d.code == "W-FIELD-RESOLUTION"]
    assert warning.path == "geometry.components.c.features[0].element_size" and "Region 'near' makes" in warning.message
    size, near = re.search(r"An element_size of about (\S+) m, and in the same proportion 'near' (\S+) m \(some", warning.message).groups()
    assert float(near) == pytest.approx(0.6 * float(size), rel=0.1)
    assert codes(solve(near_wire(float(size) * 1e3, 0.6)), resolution=True) != []
    assert codes(solve(near_wire(float(size) * 1e3, float(near) * 1e3)), resolution=True) == []
    control = {"select": {"feature": "near"}, "near": "0.5 mm", "far": "2 mm", "refinement_distance": "3 mm"}
    (warning,) = [d for d in solve(near_wire(1, 0.6, controls=[control])).doc.diagnostics if d.code == "W-FIELD-RESOLUTION"]
    assert "'near' " in warning.message and "mesh.controls[0].near " in warning.message and "mesh.controls[0].far " in warning.message


def test_a_loss_is_judged_however_small_it_is_beside_the_power():
    """A speck that conducts so well that its loss is 1e-10 of the terminals' power; only a field of rounding is left out."""
    def make(size):
        doc = lossy_speck(size, frequency=[0.04])
        doc["materials"]["speck"]["electrical_conductivity"] = "7e-3 S/m"
        return solve(doc)
    r, fine = make(0.6), make(0.06)
    error = abs(r.joule_power[0] / fine.joule_power[0] - 1)
    assert r.joule_power[0] < 1e-8 * r.apparent_power(0) and error > 0.05
    assert 0.5 * error < r.field_error < 2 * error and "loss" in r.field_error_of


@pytest.mark.parametrize("volts", ["0.5 V", "1 V"])
def test_the_entries_of_a_matrix_are_judged_whatever_the_potentials(volts):
    ask = {"admittance_matrix": {"ground": ["bottom"]}}
    r, fine = solve(probe(0.3, volts=volts, **ask)), fine_probe()
    error = np.max(np.abs(r.admittance[0] / fine.admittance[0] - 1))
    message, = [d.message for d in r.doc.diagnostics if d.code == "W-FIELD-RESOLUTION"]
    said = float(re.search(r"entry '\w+', '\w+' at 50 Hz is off by about ([\d.]+) %", message).group(1)) / 100
    assert error > 0.05 and 0.5 * error < said < 2 * error


def test_the_named_size_and_the_named_steps_are_enough():
    r, fine = solve(probe(0.3)), fine_probe()
    message, = [d.message for d in r.doc.diagnostics if d.code == "W-FIELD-RESOLUTION"]
    size = 1e3 * float(re.search(r"An element_size of about (\S+) m", message).group(1))
    assert 0.03 < size < 0.2 and np.max(np.abs(solve(probe(size)).current / fine.current - 1)) < 0.05
    t = np.linspace(0.0, 3 * TAU, 3)
    for scheme in ("sdirk2", "backward_euler"):
        r = solve(two_layers(TRANSIENT, "10 V", time=t, time_integration=scheme))
        message, = [d.message for d in r.doc.diagnostics if d.code == "W-CHARGE-TIME-STEP"]
        n = int(re.search(r"steps (\d+) times shorter", message).group(1))
        more = np.linspace(0.0, 3 * TAU, 2 * n + 1)
        _u, q, _d = two_layer_plate_step(thickness=(1e-3, 1e-3), relative_permittivity=EPS[::-1],
                                         electrical_conductivity=SIGMA[::-1], electric_potential=10.0, time=more)
        (charge,) = solve(two_layers(TRANSIENT, "10 V", time=more, time_integration=scheme)).interface_charge.values()
        assert np.max(np.abs(charge / 4e-3 - q)) < 0.05 * np.max(np.abs(q)), scheme


@pytest.mark.parametrize("frequency", [50, 1e-3])
def test_the_estimate_beside_floating_copper(frequency):
    """Copper conducts 1e16 to 1e21 times what the air does: the estimate must not be the rounding of it."""
    r = solve(floating(HARMONIC, frequency=[frequency]))
    assert r.field_error == pytest.approx(0.0378, rel=0.2)                     # against the same document at 0.06 mm


def test_two_floating_pieces_of_copper_do_not_halve_the_estimate():
    """Without a limit on the contrast rounding set their potentials in the second solutions, and the estimate was 0.07."""
    def piece(size):
        return eqs(HARMONIC, (0, 6, 0, 4), {"bottom": "0 V", "top": "1 V", "pin": "0.7 V"}, size=size, background="air", frequency=[50],
                   selections={"pin": border("hole")}, materials={"air": {}, "copper": COPPER, "oil": {
                       "relative_permittivity": 2, "electrical_conductivity": "1e-13 S/m"}},
                   features=[rect("bar", 0.5, 1.6, 3, 0.5, "copper"), circle("dot", 4.5, 1.2, 0.5, "copper"),
                             rect("oil", 0, 0, 6, 0.6, "oil"), rect("hole", 4.4, 2.8, 0.3, 0.3, None)])
    r, fine = solve(piece(0.5)), solve(piece(0.05))
    j = r.conductors.index("pin")
    error = abs(r.current[0, j] / fine.current[0, j] - 1)
    assert "'pin'" in r.field_error_of and 0.7 * error < r.field_error < 1.4 * error


def test_the_loss_and_the_current_of_one_material_are_off_alike():
    """Between two electrodes the loss is that current times the voltage; its error is all of second order in the potential's."""
    from simcase._electroquasistatic_errors import harmonic_mesh_errors
    found = harmonic_mesh_errors(solve(coaxial(HARMONIC, frequency=[50])))
    assert found["loss"][0] == pytest.approx(found["current"][0], rel=1e-9) and found["loss"][0] > 0.02


def test_the_check_of_the_steps_takes_what_the_second_run_gives():
    """A charge that only one of the two runs has is an error of its whole size; a refused second run ends no first one."""
    from dataclasses import replace
    from galerkin.electroquasistatic import solve_transient_electroquasistatic as engine
    from simcase.em_electroquasistatic2d import _time_error
    r = solve(two_layers(TRANSIENT, "10 V", time=np.linspace(0.0, 3 * TAU, 7)))

    def without(mesh, **kwargs):
        solved = engine(mesh, **kwargs)
        return replace(solved, free_charge_per_depth=np.zeros_like(solved.free_charge_per_depth))

    def refused(mesh, **kwargs):
        raise ValueError("no such step")
    assert _time_error(r, without)[0] == pytest.approx(4 / 3)
    assert _time_error(r, refused) == (None, "not checked: the run with half the steps was refused: no such step")


def test_a_field_that_is_rounding_is_not_judged():
    """Floating copper carries a field of rounding, and conductors at one potential leave nothing but that."""
    r = solve(floating(TRANSIENT, time=[0.0, 1e-3, 2e-3]))
    air = solve(floating(TRANSIENT, time=[0.0, 1e-3, 2e-3]) | {"name": "again"})
    assert r.field_error == air.field_error < 0.5
    still = solve(eqs(HARMONIC, (0, 4, 0, 2), {"bottom": "1 V", "top": "1 V"}, frequency=[50]))
    assert still.field_error == 0.0 and codes(still, resolution=True) == []


def test_edges_under_two_names_take_one_potential():
    doc = eqs(HARMONIC, (0, 4, 0, 2), {"bottom": "0 V", "floor": "1 V", "top": "2 V"}, frequency=[50],
              selections={"floor": {"boundary": "domain.bottom"}})
    with pytest.raises(DocumentError) as e:
        solve(doc)
    assert "different values" in str(e.value) and e.value.path == "physics.e.prescribed_electric_potential.floor"


# ----------------------------------------------------------------------------- K11

def edited(kind, change):
    doc = two_layers(kind, **({"time": [0.0, 0.01]} if kind == TRANSIENT else {"frequency": [50]}))
    change(doc, doc["physics"]["e"])
    return doc


P = "physics.e"
V = f"{P}.prescribed_electric_potential"
M = "materials.below"
REFUSED = {
    "charge": (TRANSIENT, lambda d, e: e.update(free_charge_density={}), "E-CONTRACT", f"{P}.free_charge_density"),
    "order": (HARMONIC, lambda d, e: e.update(element_order=2), "E-CONTRACT", f"{P}.element_order"),
    "open": (HARMONIC, lambda d, e: e.update(open_boundary=["left"]), "E-CONTRACT", f"{P}.open_boundary"),
    "reference": (TRANSIENT, lambda d, e: e.update(reference_electric_potential="0 V"), "E-CONTRACT",
                  f"{P}.reference_electric_potential"),
    "frequency_in_time": (TRANSIENT, lambda d, e: e.update(frequency="50 Hz"), "E-CONTRACT", f"{P}.frequency"),
    "scheme_at_a_frequency": (HARMONIC, lambda d, e: e.update(time_integration="sdirk2"), "E-CONTRACT",
                              f"{P}.time_integration"),
    "scheme": (TRANSIENT, lambda d, e: e.update(time_integration="bdf2"), None, f"{P}.time_integration"),
    "direct_current": (HARMONIC, lambda d, e: e.update(frequency="0 Hz"), "E-DOMAIN", f"{P}.frequency"),
    "library": (HARMONIC, lambda d, e: d["geometry"]["components"]["c"]["background"].update(material="physmat:copper"),
                None, "geometry.components.c.background.material"),
    "negative_conductivity": (TRANSIENT, lambda d, e: d["materials"]["below"].update(electrical_conductivity="-1 S/m"),
                              "E-DOMAIN", f"{M}.electrical_conductivity"),
    "tensor": (HARMONIC, lambda d, e: d["materials"]["below"].update(electrical_conductivity={"unit": "S/m",
                                                                                              "values": [1, 2, 3]}),
               None, f"{M}.electrical_conductivity"),
    "loss_in_time": (TRANSIENT, lambda d, e: d["materials"]["below"].update(relative_permittivity={"re": 4, "im": 0.1}),
                     "E-VALUE-FORM", f"{M}.relative_permittivity"),
    "gain": (HARMONIC, lambda d, e: d["materials"]["below"].update(relative_permittivity={"re": 4, "im": -0.1}),
             "E-GAIN", f"{M}.relative_permittivity.im"),
    "times": (TRANSIENT, lambda d, e: d["study"]["time"].update(values=[0, 0.02, 0.01]), "E-CONTRACT", "study.time.values[2]"),
    "too_many_times": (TRANSIENT, lambda d, e: d["study"]["time"].update(values=list(range(20002))), "E-DOMAIN",
                       "study.time"),
    "study": (TRANSIENT, lambda d, e: d.update(study={"type": "single"}), "E-CONTRACT", "study.type"),
    "boundary": (HARMONIC, lambda d, e: e["prescribed_electric_potential"].update(lid="1 V"), "E-SELECTION-UNKNOWN",
                 f"{V}.lid"),
    "none_held": (TRANSIENT, lambda d, e: e.update(prescribed_electric_potential={}), "E-KEY-MISSING", V),
    "ground": (HARMONIC, lambda d, e: e.update(admittance_matrix={"ground": ["left"]}), "E-SELECTION-UNKNOWN",
               f"{P}.admittance_matrix.ground[0]"),
    "all_ground": (HARMONIC, lambda d, e: e.update(admittance_matrix={"ground": ["bottom", "top"]}), "E-CONTRACT",
                   f"{P}.admittance_matrix.ground"),
    "plots": (HARMONIC, lambda d, e: d["results"].update(plots=True), "E-CONTRACT", "results.plots"),
}


@pytest.mark.parametrize("case", REFUSED)
def test_k11_refusals_come_before_the_mesh(case, monkeypatch):
    kind, change, code, path = REFUSED[case]
    monkeypatch.setattr(em_axisymmetric, "mesh", lambda doc: pytest.fail("meshed"))
    with pytest.raises(DocumentError) as e:
        solve(edited(kind, change))
    errors = [d for d in e.value.diagnostics if d.severity == "error"]
    assert path in [d.path for d in errors], [(d.code, d.path) for d in errors]
    if code is not None:
        assert code in [d.code for d in errors if d.path == path]


@pytest.mark.parametrize("kind", [TRANSIENT, HARMONIC])
def test_k11_a_part_without_an_electrode(kind):
    """An insulating wall of void cuts the body in two, and only one side has an electrode."""
    more = {"time": [0.0, 1.0]} if kind == TRANSIENT else {"frequency": [50]}
    doc = eqs(kind, (0, 6, 0, 3), {"left": "1 V"}, features=[rect("wall", 2.5, 0, 1, 3, None)], size=0.5, **more)
    with pytest.raises(DocumentError) as e:
        solve(doc)
    assert [(d.code, d.path) for d in e.value.diagnostics if d.severity == "error"] == [("E-CONTRACT", P)]


# ----------------------------------------------------------------------------- K12

@pytest.mark.parametrize("name", ["em_charging_two_layer_insulation", "em_lossy_bead_axisymmetric"])
def test_k12_the_shipped_examples_save_and_read_back(name, tmp_path):
    from simcase.cli import main
    r = solve(json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8")))
    assert codes(r, resolution=True) == []
    out = r.save(tmp_path / "out")
    with np.load(out / "fields.npz") as z:
        arrays = r.arrays()
        assert set(arrays) <= set(z.files) and str(z["field_layout"]) == r.field_layout
        for key, value in arrays.items():
            assert z[key].dtype == value.dtype and sha(z[key]) == sha(value), key
    s = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert s["field_shapes"] == {k: list(v.shape) for k, v in arrays.items()} and s["result_format"] == r.result_format
    assert "no magnetic induction" in s["limits"]
    if r.kind == TRANSIENT:
        assert s["current_meaning"].startswith("current is the conduction current alone")
        for n in r.conductors:
            both = [s["conductors"][n][k]["value"] for k in ("charge_per_depth_at_end", "charge_at_end")]
            assert abs(both[1] - 0.1 * both[0]) <= 1e-15 * abs(both[1])
            assert both[0] == r.charge[-1, r.conductors.index(n)]
    with pytest.raises(FileExistsError):
        r.save(out)
    model = out / "model.json"
    assert main(["explain", str(model)]) == 0
    assert solve(json.loads(model.read_text(encoding="utf-8"))).arrays()["electric_field"].tobytes() \
        == arrays["electric_field"].tobytes()


def test_k12_totals_need_a_depth():
    with_depth = solve(two_layers(HARMONIC, frequency=[50], depth="7 mm")).summary()["frequencies"][0]
    without = solve(two_layers(HARMONIC, frequency=[50])).summary()["frequencies"][0]
    assert "impedance" in with_depth["two_terminal"] and "impedance" not in without["two_terminal"]
    a, b = with_depth["joule_power"]["value"], 7e-3 * with_depth["joule_power_per_depth"]["value"]
    assert abs(a - b) <= 1e-15 * abs(b) and "joule_power" not in without
    assert re.fullmatch(r"\d.*", str(without["two_terminal"]["capacitance_per_depth"]["value"]))


# the first look (docs, "Input"): metal before its charge has moved, terminals, zeros

def metal_plate(volts, time, floating=False, **kwargs):
    """1 mm of a dielectric with 1 mm of copper on it, or between its halves."""
    return eqs(TRANSIENT, (0, 2, 0, 2), {"bottom": "0 V", "top": volts}, time=time, background="film",
               materials={"film": {"relative_permittivity": 4.0, "electrical_conductivity": "1e-11 S/m"}, "copper": COPPER},
               features=[rect("sheet", 0, 0.5 if floating else 1, 2, 1, "copper")], **kwargs)


@pytest.mark.parametrize("floating", [False, True])
def test_the_first_values_of_metal_are_named(floating):
    r = solve(metal_plate("100 V", np.linspace(0, 0.5, 11), floating))
    steady = 1e-11 * 100 / 1e-3 * 2e-3
    top, bottom = (r.conductors.index(n) for n in ("top", "bottom"))
    assert r.metal_start == (["sheet"], {} if floating else {"top": 2}) and ("W-METAL-START", "study.time") in codes(r)
    named = 1 if floating else 2
    assert np.allclose(r.current[named:, top], steady, rtol=1e-6) and np.allclose(r.current[1:, bottom], -steady, rtol=1e-6)
    assert np.allclose(r.joule_power[1:], 100 * steady, rtol=1e-6) and r.joule_power[0] > 1e6 * r.joule_power[1]
    assert all(abs(abs(r.current[k, top]) / steady - 1) > 0.05 for k in range(named)) and abs(-r.current[0, bottom] / steady - 1) > 0.05


@pytest.mark.parametrize("scheme, steps", [("sdirk2", 10), ("sdirk2", 200), ("backward_euler", 10)])
def test_a_capacitor_with_metal_has_no_current_to_judge(scheme, steps):
    """Without conductivity the current of the electrode on copper is rounding after the first step; the charge is right from there on."""
    doc = metal_plate("100 V", np.linspace(0, 0.5, steps + 1), time_integration=scheme)
    del doc["materials"]["film"]["electrical_conductivity"]
    r = solve(doc)
    assert [c for c, _path in codes(r, resolution=True)] == ["W-METAL-START"] and r.time_error < 1e-9
    charge = 4 * epsilon_0 * 2e-3 / 1e-3 * 100
    top = r.conductors.index("top")
    assert np.allclose(r.charge[1:, top], charge, rtol=1e-9) and r.charge[0, top] < 0.5 * charge


@pytest.mark.parametrize("conductivity, permittivity, step", [
    ("3e4 S/m", 1, 1e-6), ("5.8e7 S/m", 1, 1e-9), ("1.5 S/m", 78, 1e-5), ("1.5 S/m", 78, 1e-2)])
@pytest.mark.parametrize("film", [0, 1e-12])
def test_what_a_poorer_conductor_still_carries_is_not_judged(conductivity, permittivity, step, film):
    """Graphite, copper on steps of 1 ns and salt water: their charge is right from index 1 on, their current later."""
    doc = metal_plate("100 V", np.arange(11) * step)
    doc["materials"]["copper"] = {"electrical_conductivity": conductivity, "relative_permittivity": permittivity}
    doc["materials"]["film"]["electrical_conductivity"] = f"{film} S/m"
    r = solve(doc)
    assert [c for c, _path in codes(r, resolution=True)] == ["W-METAL-START"]
    named, (message,) = r.metal_start[1]["top"], [d.message for d in r.doc.diagnostics if d.code == "W-METAL-START"]
    assert ("'top' at index 1" if named == 2 else f"'top' up to index {named - 1}") in message and (film or named > 2)
    assert np.allclose(r.charge[1:, r.conductors.index("top")], 4 * epsilon_0 * 2e-3 / 1e-3 * 100, rtol=2e-3)


def test_a_rise_from_zero_has_no_first_peak():
    rise = {"waveform": "table", "time": {"unit": "s", "values": [0, 0.1, 9]}, "values": {"unit": "V", "values": [0, 100, 100]}}
    r = solve(metal_plate(rise, np.linspace(0, 0.5, 11)))
    assert r.metal_start == ([], {}) and "W-METAL-START" not in [c for c, _path in codes(r)] and not r.current[0].any()


def test_the_first_values_of_metal_do_not_hide_long_steps():
    period, drive = 0.02, {"waveform": "sine", "amplitude": "100 V", "frequency": "50 Hz", "phase": "90 deg"}
    t = np.linspace(0, 2 * period, 41)
    r = solve(metal_plate(drive, t, time_integration="backward_euler"))
    w = 2 * np.pi / period
    exact = 2.0 * 100 * (1e-11 * np.cos(w * t) - 4 * epsilon_0 * w * np.sin(w * t))
    error = np.max(np.abs(r.current[2:, r.conductors.index("top")] - exact[2:])) / np.max(np.abs(exact))
    assert error > 0.1 and 0.7 * error < r.time_error < 1.5 * error
    assert ("W-CHARGE-TIME-STEP", "study.time") in codes(r, resolution=True)


def rimmed(kind, potentials, **kwargs):
    """``three`` with its four sides as one selection, ``rim``."""
    doc = three(kind, potentials, **kwargs)
    doc["geometry"]["components"]["c"]["selections"]["rim"] = {"boundary": {"any": ["left", "right", "bottom", "top"]}}
    return doc


def test_conductors_at_one_potential_are_one_terminal():
    sides = {s: "0 V" for s in ("left", "right", "bottom", "top")}
    one = solve(rimmed(HARMONIC, {"wire": "2 V", "rim": "0 V"}, frequency=[50]))
    own = solve(rimmed(HARMONIC, {"wire": "2 V", **sides}, frequency=[50]))
    assert abs(own.two_terminal["admittance"][0] / one.two_terminal["admittance"][0] - 1) < 1e-12
    assert own.summary()["frequencies"][0]["two_terminal"]["between"] == ["wire", list(sides)] and "two_terminal_note" not in own.summary()
    turn = {"amplitude": "1 V", "phase": "360 deg"}
    near = solve(rimmed(HARMONIC, {"wire": "0 V", **dict.fromkeys(sides, "1 V"), "left": turn}, frequency=[50]))
    assert [len(names) for names in near.terminals.values()] == [1, 4]
    apart = solve(rimmed(HARMONIC, {"wire": "0 V", **dict.fromkeys(sides, "1 V"), "left": "1.000001 V"}, frequency=[50]))
    assert len(apart.terminals) == 3
    more = solve(rimmed(HARMONIC, {"wire": "2 V", **sides, "left": "1 V"}, frequency=[50]))
    assert more.two_terminal is None and "3 different potentials" in more.summary()["two_terminal_note"]
    same = solve(rimmed(HARMONIC, {"wire": "2 V", "rim": "2 V"}, frequency=[50]))
    assert "same potential" in same.summary()["two_terminal_note"]


def test_a_loss_free_capacitor_has_no_negative_zero():
    r = solve(rimmed(HARMONIC, {"wire": "2 V", "rim": "0 V"}, frequency=[50], depth="10 mm",
                    materials={"air": {"relative_permittivity": 2.0}, "slab": {"relative_permittivity": 5.0}}))
    two = r.summary()["frequencies"][0]["two_terminal"]
    assert math.copysign(1, two["loss_tangent"]["value"]) == math.copysign(1, two["impedance"]["re"]) == 1
    assert two["loss_tangent"]["value"] == 0
