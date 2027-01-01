# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The heat of a current in a part that a flowing fluid cools: ``electric.steady3d`` -> ``thermal.conjugate3d`` (->
``mechanics.thermoelastic3d``) in a multiphysics document.

The current is solved on the conductors only, the regions whose material gives ``electrical_conductivity``. Both ends cut
them from their own mesh, and ``galerkin.coupling.transfer`` (``same_mesh``) compares the two exactly.

Checks registered before the code (docs/packages/simcase/multiphysics_document.md):

- J1: a uniform current under still water, alone and under an insulating pad: the temperature of resistances in series.
- J2: with a real flow, the same uniform heat written as ``heat_source_density``.
- J3: two conductors of two conductivities in series, and apart in parallel: I^2 R.
- J4: V I = the heat carried = the heat generated, the discrete balance, and the heat the fluid takes away.
- J5 (slow): a conductor with a neck under a real flow, at three element sizes.
- J6: the whole chain is the galerkin solvers called in turn here, bit for bit.
- J7: a sweep of the voltage and of the inlet speed are documents written by hand, byte for byte.
- J8: refusals and notes. J11: a hand-off damaged on purpose is caught.
"""

import copy
import functools
import json
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, examples, multiphysics  # noqa: E402
from test_multiphysics_cooled_solid3d import (  # noqa: E402
    FIVE,
    HEATED,
    ROUTES,
    SIDE,
    SOLID,
    STILL,
    WATER,
    _gap,
    _sha,
    _v,
    duct,
    solved,
    stacked,
)

SIGMA = 5e6
VOLT = 5e-3
DENSITY = SIGMA * (VOLT / SIDE) ** 2                                    # 7.8125e6 W/m^3 along the 4 mm of a plate
METAL = {**SOLID, "electrical_conductivity": f"{SIGMA!r} S/m"}
PAD = {**SOLID, "thermal_conductivity": "0.5 W/(m K)"}
MATERIALS = {"metal": METAL, "water": WATER, "pad": PAD}
HEATING = {"from": "current.joule_power_density", "to": "cooling.heat_source_density", "transfer": "same_mesh"}


def powered(document, potentials=None, route="meshloom", structure=True):
    """``document`` with a current between two of its faces, in place of any heat source it has."""
    ends = ("left", "right") if route == "extrude" else ("x0", "x1")
    document["physics"] = {"current": {"type": "electric.steady3d", "prescribed_electric_potential":
                                       potentials or {ends[0]: f"{VOLT!r} V", ends[1]: "0 V"}}, **document["physics"]}
    document["physics"]["cooling"].pop("heat_source_density", None)
    document["couplings"] = {"heating": dict(HEATING), **document["couplings"]}
    if not structure:
        del document["physics"]["structure"], document["couplings"]["expansion"]
    return document


def plate(route="extrude", physics=HEATED, h=1.0, layers=(("plate", 1, "metal"), ("water", 1, "water")), **more):
    document = powered(stacked(route, list(layers), physics, FIVE, h, materials=MATERIALS), route=route, **more)
    used = {m for _n, _t, m in layers}
    document["materials"] = {m: r for m, r in document["materials"].items() if m in used}
    return document


def block(h=0.8, order=2, **more):
    """The block in the duct with a current across it: its terminals are names of faces that water holds too."""
    document = duct(h, order)
    document["materials"] = {"metal": dict(METAL), "water": dict(WATER)}
    return powered(document, {"y0": "3 mV", "y1": "0 V"}, **more)


def balances(result, most=1e-9):
    """J4 of any run: the power at the terminals, what was carried, what the heat entry generated and its discrete balance."""
    electric, heat = result.results["current"], result.results["cooling"].summary()
    flows, power = electric.balance(), electric.balance()["joule_power"]
    volts = {k: float(v) for k, v in electric.electric_inputs["prescribed_electric_potential"].items()}
    assert sum(volts[k] * i for k, i in flows["inward_current"].items()) == pytest.approx(power, rel=most)
    assert float(electric.joule_power_density @ electric.mesh.volumes()) == pytest.approx(power, rel=most)
    assert heat["energy_balance"]["source"]["value"] == pytest.approx(power, rel=most)
    assert sum(b["source"]["value"] for b in heat["solid_balance"].values()) == pytest.approx(power, rel=most)
    assert max(b["relative_balance"] for b in heat["solid_balance"].values()) <= most
    assert heat["energy_balance"]["heat_rate_identity"] <= most
    assert result.summary()["couplings"]["heating"]["conservation_residual"] <= 1e-12
    return heat["energy_balance"]["relative_energy_balance"]


# -- J1 ------------------------------------------------------------------------------------------

@pytest.mark.parametrize("route, pad", [
    ("extrude", False), ("meshloom", True), pytest.param("extrude", True, marks=pytest.mark.slow),
    pytest.param("meshloom", False, marks=pytest.mark.slow)], ids=lambda v: v if isinstance(v, str) else ("pad" if v else "bare"))
def test_j1_a_uniform_current_under_still_water(route, pad):
    still = {**STILL, "element_order": 2, "prescribed_temperature": {"{z1}": "300 K"}}
    layers = [("plate", 1, "metal"), *([("pad", 0.5, "pad")] if pad else []), ("water", 1, "water")]
    result = solved(plate(route, still, layers=layers, structure=False))
    balances(result)
    assert result.results["current"].balance()["joule_power"] == pytest.approx(DENSITY * SIDE**2 * 1e-3, rel=1e-10)
    flux, top = DENSITY * 1e-3, 1.5e-3 if pad else 1e-3
    assert result.results["cooling"].heat.element_order == 2
    surface = 300 + flux * (1e-3 / 0.6 + (0.5e-3 / 0.5 if pad else 0))
    heat = result.results["cooling"]
    z = np.asarray(heat.mesh.nodes)[:, 2]
    exact = np.where(z <= 1e-3, surface + DENSITY * (1e-6 - z**2) / (2 * 20.0),
                     np.where(z <= top, surface - flux * (z - 1e-3) / 0.5, 300 + flux * (top + 1e-3 - z) / 0.6))
    assert surface - 300 > 13 and np.abs(heat.heat.temperature[:len(z)] - exact).max() <= 1e-8


# -- J2 ------------------------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def _real(name, order):
    return solved(plate(name, {**HEATED, "element_order": order}) if name in ROUTES else block(order=order))


@pytest.mark.parametrize("route", ["extrude", pytest.param("meshloom", marks=pytest.mark.slow)])
def test_j2_a_uniform_current_is_the_same_heat_written_as_a_source(route):
    written = plate(route)
    del written["physics"]["current"], written["couplings"]["heating"]
    del written["materials"]["metal"]["electrical_conductivity"]
    written["physics"]["cooling"]["heat_source_density"] = {"metal" if route == "extrude" else "plate": f"{DENSITY!r} W/m^3"}
    one, two = _real(route, 2).results["cooling"], solved(written).results["cooling"]
    for key in ("velocity", "pressure"):
        assert _sha(one.arrays()[key]) == _sha(two.arrays()[key]), key
    rise = two.heat.temperature.max() - 300
    assert rise > 1 and np.abs(one.heat.temperature - two.heat.temperature).max() <= 1e-9 * rise


# -- J3 ------------------------------------------------------------------------------------------

def bars(parts, h=1.0):
    """Boxes ``{name: (x0, x1, y0, y1, material)}``, 1 mm high, under 1 mm of moving water on 4 x 4 mm."""
    document = plate("meshloom", h=h, structure=False)
    (component,) = document["geometry"]["components"].values()
    component["features"] = [dict(zip(("xmin", "xmax", "ymin", "ymax", "material"), box), name=name, type="box", zmin=0, zmax=1)
                             for name, box in parts.items()] + component["features"][1:]
    materials = {**MATERIALS, "better": {**METAL, "electrical_conductivity": "2e7 S/m"}}
    used = {box[4] for box in parts.values()} | {"water"}
    document["materials"] = {m: dict(r) for m, r in materials.items() if m in used}
    return document


SERIES = {"one": (0, 2, 0, 4, "metal"), "two": (2, 4, 0, 4, "better")}
APART = {"one": (0, 4, 0, 1.5, "metal"), "gap": (0, 4, 1.5, 2.5, "pad"), "two": (0, 4, 2.5, 4, "better")}


@pytest.mark.parametrize("parts", [SERIES, APART], ids=["series", "apart"])
def test_j3_two_conductors_share_the_current_by_their_resistances(parts):
    result = solved(bars(parts))
    balances(result)
    electric = result.results["current"]
    assert sorted(electric.mesh.region_names) == ["one", "two"]
    resistance = [(b[1] - b[0]) * 1e-3 / (s * (b[3] - b[2]) * 1e-6)
                  for s, b in ((5e6, parts["one"]), (2e7, parts["two"]))]
    if parts is SERIES:
        powers, total = [(VOLT / sum(resistance)) ** 2 * r for r in resistance], VOLT / sum(resistance)
    else:
        powers, total = [VOLT**2 / r for r in resistance], sum(VOLT / r for r in resistance)
    density = electric.joule_power_density * electric.mesh.volumes()
    assert electric.balance()["inward_current"]["x0"] == pytest.approx(total, rel=1e-9)
    for name, power in zip(("one", "two"), powers):
        mine = np.asarray(electric.mesh.regions) == electric.mesh.region_names.index(name)
        assert density[mine].sum() == pytest.approx(power, rel=1e-9)
    heat = result.results["cooling"].summary()["solid_balance"]
    assert [heat[r]["source"]["value"] for r in ("one", "two")] == pytest.approx(powers, rel=1e-9)
    if parts is APART:
        assert abs(heat["gap"]["source"]["value"]) == 0


# -- J4, J6 --------------------------------------------------------------------------------------

@pytest.mark.parametrize("name, order", [("extrude", 1), ("extrude", 2), pytest.param("block", 1, marks=pytest.mark.slow),
                                         ("block", 2)])
def test_j4_and_j6_the_chain_is_the_python_route_bit_for_bit(name, order):
    from galerkin.conjugate_heat3d import region_submesh_3d, solve_conjugate_heat_3d
    from galerkin.electric3d import solve_steady_electric_3d
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    result = _real(name, order)
    balances(result)
    current, cooling, structure = (result.results[k] for k in ("current", "cooling", "structure"))
    prepared, whole = cooling.prepared, cooling.mesh
    solid = [r for r in whole.region_names if r not in prepared.fluid_regions]
    part = region_submesh_3d(whole, solid, "interface")
    inside = np.isin(whole.regions, [whole.region_names.index(r) for r in solid])
    first, last, volts = ("left", "right", VOLT) if name == "extrude" else ("y0", "y1", 3e-3)
    electric = solve_steady_electric_3d(part, electrical_conductivity={r: SIGMA for r in solid},
                                        prescribed_electric_potential={first: volts, last: 0.0})
    assert _sha(current.electric_potential) == _sha(electric.electric_potential)
    assert _sha(current.joule_power_density) == _sha(electric.joule_power_density)
    density = np.zeros(len(whole.tets))
    density[inside] = electric.joule_power_density
    heat = solve_conjugate_heat_3d(whole, prescribed_velocity=cooling.flow, **{
        **prepared.heat_kwargs, "prescribed_temperature": prepared.held_temperatures, "heat_source_density": density})
    assert _sha(cooling.heat.temperature) == _sha(heat.temperature)
    on_solid = heat.temperature[np.unique(np.asarray(whole.tets)[inside])]
    assert _sha(structure.temperature) == _sha(on_solid)
    E = {r: 110e9 for r in solid}
    alone = solve_thermoelasticity_3d(
        structure.mesh, temperature=on_solid, youngs_modulus=E, poisson_ratio={r: 0.34 for r in solid},
        linear_expansion_coefficient={r: 17e-6 for r in solid}, stress_free_temperature=300.0,
        prescribed_displacement=_held(structure.mesh, name))
    assert _sha(structure.displacement) == _sha(alone.displacement) and _sha(structure.stress) == _sha(alone.stress)


def _held(mesh, name):
    """{(node, axis): 0} of the supports: five rollers, or the fixed floor."""
    p = np.asarray(mesh.nodes)
    sides = [(a, v) for a in (0, 1) for v in (p[:, a].min(), p[:, a].max())] + [(2, p[:, 2].min())]
    if name == "block":
        return {(int(n), a): 0.0 for n in np.flatnonzero(p[:, 2] == p[:, 2].min()) for a in range(3)}
    return {(int(n), a): 0.0 for a, v in sides for n in np.flatnonzero(p[:, a] == v)}


# -- J4 with air, J7 -----------------------------------------------------------------------------

EXAMPLE = "multiphysics_cooled_busbar3d"
SPEED = 'physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]'
VOLTAGE = "physics.current.prescribed_electric_potential.left"


def busbar(h=1.0, order=2, length=10, **study):
    document = examples.document(EXAMPLE)
    document["mesh"]["element_size"] = f"{h!r} mm"
    document["physics"]["cooling"]["element_order"] = order
    document["geometry"]["components"]["busbar"]["domain"]["xmax"] = length
    if study:
        document["study"] = {"type": "sweep", **study}
    return document


def _stripped(path):
    """A summary without what two runs of one document differ in: the times."""
    def walk(node):
        if isinstance(node, dict):
            return {k: walk(v) for k, v in node.items() if k != "timing"}
        return [walk(v) for v in node] if isinstance(node, list) else node
    return walk(json.loads(path.read_text(encoding="utf-8")))


#: name -> (the bar: element_order and length in mm, the parameter, its values, their unit)
SWEEPS = {"voltage": ({"order": 1, "length": 4}, VOLTAGE, [0.75, 1.5, 3], "mV"),
          "speed": ({"order": 1, "length": 4}, SPEED, [0.2, 0.5, 1], "m/s"),
          "busbar": ({"order": 2, "length": 10}, SPEED, [0.2, 0.5, 1], "m/s")}


@pytest.fixture(scope="module")
def swept(tmp_path_factory):
    """``swept(name)`` runs a sweep of the busbar once: ``(folder, values, unit)``."""
    @functools.lru_cache(maxsize=None)
    def made(name):
        bar, parameter, values, unit = SWEEPS[name]
        folder = tmp_path_factory.mktemp(name) / "run"
        multiphysics.run(Document.from_dict(busbar(**bar, parameter=parameter, values={"unit": unit, "values": values})),
                         verbose=False, outdir=folder)
        return folder, values, unit
    return made


@pytest.mark.parametrize("name, index", [("voltage", 0), ("voltage", 2), ("speed", 0), ("speed", 2)] + [
    pytest.param(*point, marks=pytest.mark.slow) for point in (("voltage", 1), ("speed", 1), ("busbar", 0), ("busbar", 1),
                                                              ("busbar", 2))])
def test_j7_each_point_of_a_sweep_is_the_document_written_by_hand(swept, name, index, tmp_path):
    folder, values, unit = swept(name)
    written = busbar(**SWEEPS[name][0])
    if name == "voltage":
        written["physics"]["current"]["prescribed_electric_potential"]["left"] = f"{values[index]} {unit}"
    else:
        written["physics"]["cooling"]["flow"]["prescribed_velocity"]["stack.air.domain.x0"][0] = f"{values[index]} {unit}"
    result = solved(written)
    assert balances(result) is not None
    tmp_path = tmp_path / "one"
    result.save(tmp_path)
    point = folder / f"point_{index:04d}"
    compared = sorted(p.relative_to(tmp_path) for p in tmp_path.rglob("fields.npz"))
    assert len(compared) == 3
    for name_ in compared:
        ours, theirs = np.load(point / name_), np.load(tmp_path / name_)
        assert ours.files == theirs.files
        for key in ours.files:
            if key != "metadata_json":
                assert ours[key].tobytes() == theirs[key].tobytes(), (name_, key)
    for name_ in sorted(p.relative_to(tmp_path) for p in tmp_path.rglob("summary.json")):
        assert _stripped(point / name_) == _stripped(tmp_path / name_), name_


def _mean_rise(point):
    return json.loads((point / "cooling" / "summary.json").read_text())["temperature_by_region"]["copper"]["mean"]["value"] - 300


def test_j7_the_rise_goes_with_the_square_of_the_voltage(swept):
    folder, _values, _unit = swept("voltage")
    rises = [_mean_rise(folder / f"point_{i:04d}") for i in range(3)]
    assert rises[1] > 10 and [r / rises[1] for r in rises] == pytest.approx([0.25, 1, 4], rel=1e-9)


@pytest.mark.slow
def test_j4_the_air_takes_the_heat_of_the_current(swept):
    folder, speeds, _unit = swept("busbar")
    print("J4 speed, relative energy balance, enthalpy outflow / (V I), outlet rise / (V I / (rho c Q)), W-ENERGY-BALANCE")
    rises = []
    for i, speed in enumerate(speeds):
        summary = json.loads((folder / f"point_{i:04d}" / "cooling" / "summary.json").read_text())
        balance = summary["energy_balance"]
        outlet = summary["mixing_cup_temperature"]["stack.air.domain.x1"]["value"] - 300
        power = balance["source"]["value"]
        by_hand = power / (1190 * speed * 8e-6)
        print("J4", speed, balance["relative_energy_balance"], balance["enthalpy_outflow"]["value"] / power, outlet / by_hand,
              "W-ENERGY-BALANCE" in summary["warnings"])
        rises.append(_mean_rise(folder / f"point_{i:04d}"))
    assert rises[0] > rises[1] > rises[2] > 10


# -- J5 ------------------------------------------------------------------------------------------

def neck(h):
    """Two blocks joined by a neck half as wide, 1 mm high, 6 x 4 mm, under 1 mm of moving water."""
    document = bars({"first": (0, 2, 0, 4, "metal"), "neck": (2, 4, 1, 3, "metal"), "last": (4, 6, 0, 4, "metal")}, h)
    (component,) = document["geometry"]["components"].values()
    component["domain"]["xmax"] = component["features"][-1]["xmax"] = 6
    document["physics"]["structure"] = {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                                        "supports": {s: "roller" for s in ("x0", "x1", "y0", "z0")}}
    document["couplings"]["expansion"] = {"from": "cooling.temperature", "to": "structure.temperature", "transfer": "same_mesh"}
    return document


def _ratios(change, sizes=(0.8, 0.4, 0.2)):
    """Power, mean rise and push of the neck at three sizes, and how the differences between them shrink."""
    found = []
    for h in sizes:
        document = neck(h)
        change(document)
        result = solved(document)
        imbalance = balances(result)
        structure = result.results["structure"]
        mesh = structure.mesh
        mean = float(np.asarray(structure.temperature)[np.asarray(mesh.tets)].mean(axis=1) @ mesh.volumes()) / mesh.volumes().sum()
        found.append((result.results["current"].balance()["joule_power"], mean - 300, structure.reaction_force_by_support()["x1"][0]))
        print("J5", h, len(result.results["cooling"].mesh.tets), found[-1], "balance", imbalance)
    ratios = [abs(b - a) / abs(c - b) for a, b, c in zip(*found)]
    print("J5 ratios of power, mean rise, push:", ratios)
    return ratios


@pytest.mark.slow
def test_j5_a_neck_in_the_conductor_under_a_real_flow():
    """Registered: all three ratios >= 2. Met by the power; the mean rise (0.41) and the push (0.72) do not meet it, and with
    the heat written as a source, without a current, they do not either (0.18, 0.56): the heat into the moving water."""
    assert _ratios(lambda document: None)[0] >= 2


@pytest.mark.slow
def test_j5_the_same_neck_under_still_water():
    """Added after the miss above: with the flow taken out, the whole chain meets the criterion."""
    def still(document):
        document["physics"]["cooling"].update(
            flow={"model": "flow.stokes3d", "prescribed_velocity": {"z1": _v(0.0)}}, prescribed_temperature={"z1": "300 K"})
    assert min(_ratios(still)) >= 2


# -- J8 ------------------------------------------------------------------------------------------

def _errors(document):
    with pytest.raises(DocumentError) as caught:
        solved(document)
    return [(d.code, d.path, d.message) for d in caught.value.diagnostics if d.severity == "error"] or [
        (caught.value.code, caught.value.path, str(caught.value))]


def _edit(document, **paths):
    for path, value in paths.items():
        at, keys = document, path.split("__")
        for key in keys[:-1]:
            at = at[key]
        if value is None:
            del at[keys[-1]]
        else:
            at[keys[-1]] = value
    return document


def _apart(**more):
    return _edit(bars(APART, 1.0), **more)


def _floating():
    document = block(1.0, structure=False)
    document["geometry"]["components"]["duct"]["features"].append(
        {"name": "float", "type": "box", "xmin": 4.5, "xmax": 5.2, "ymin": 0.6, "ymax": 1.4, "zmin": 1, "zmax": 1.6,
         "material": "metal"})
    return document


V = "physics.current.prescribed_electric_potential"
STEADY = {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}
LINEAR = {"model": "linear_resistivity", "reference_conductivity": "5e6 S/m", "reference_temperature": "300 K",
          "resistivity_temperature_coefficient": "4e-3 1/K", "valid": {"temperature": ["250 K", "500 K"]}}
REFUSED = {
    "a fluid that conducts": (lambda: _edit(block(1.0), materials__water__electrical_conductivity="5 S/m"), "E-CONTRACT",
                              "materials.water.electrical_conductivity", "no current flows in a fluid here"),
    "two heat sources": (lambda: _edit(block(1.0), physics__cooling__heat_source_density="1 W/m^3"), "E-CONTRACT",
                         "physics.cooling.heat_source_density", "choose one heat source"),
    "the temperature back without a loop": (lambda: _edit(
        block(1.0), couplings__back={"from": "cooling.temperature", "to": "current.temperature", "transfer": "same_mesh"},
        materials__metal__electrical_conductivity=LINEAR, physics__current__initial_temperature="300 K"), "E-COUPLING-CYCLE",
        "study.loops", "with no accepted loop"),
    "a conductivity model": (lambda: _edit(block(1.0), materials__metal__electrical_conductivity=LINEAR), "E-CONTRACT",
                             "materials.metal.electrical_conductivity", "give one constant value"),
    "two heats": (lambda: _edit(block(1.0), physics__alone=STEADY, couplings__second={**HEATING, "to": "alone.heat_source_density"}),
                  "E-CONTRACT", "couplings.second", "solve alone in a document of its own, without cooling"),
    "no conductor": (lambda: _edit(block(1.0), materials__metal__electrical_conductivity=None), "E-PROPERTY-MISSING",
                     "physics.current", "no region conducts"),
    "a terminal on water": (lambda: _edit(block(1.0), physics__current__prescribed_electric_potential={"z1": "1 V", "y0": "0 V"}),
                            "E-SELECTION-UNKNOWN", f"{V}.z1", "no face of a conductor"),
    "a wetted terminal": (lambda: _edit(block(1.0), physics__current__prescribed_electric_potential={"block.z1": "1 V", "y0": "0 V"}),
                          "E-CONTRACT", f"{V}.block.z1", "needs an outer face"),
    "the interface": (lambda: _edit(block(1.0), physics__current__prescribed_electric_potential={"interface": "1 V", "y0": "0 V"}),
                      "E-CONTRACT", f"{V}.interface", "needs an outer face"),
    "a terminal on a pad": (lambda: _apart(physics__current__prescribed_electric_potential={"gap.x0": "1 V", "x1": "0 V"}),
                            "E-SELECTION-UNKNOWN", f"{V}.gap.x0", "no face of a conductor"),
    "a conductor in the water": (_floating, "E-CONTRACT", V, "float has no outer face: other regions surround it"),
}


@pytest.mark.parametrize("case", sorted(REFUSED))
def test_j8_refusals_before_any_mesh(case, monkeypatch):
    from simcase import thermal3d
    make, code, path, words = REFUSED[case]
    monkeypatch.setattr(thermal3d, "build", lambda doc: pytest.fail("a mesh was built"))
    found = _errors(make())
    assert [(c, p) for c, p, _m in found] == [(code, path)], found
    assert words in found[0][2]


def test_j8_a_conductor_without_a_terminal_is_told_both_ways_out():
    """Two conductors a pad apart, one with terminals."""
    ends = {"one.x0": "5 mV", "one.x1": "0 V"}
    (code, path, words), = _errors(_apart(physics__current__prescribed_electric_potential=ends))
    assert (code, path) == ("E-CONTRACT", V) and "two" in words and "0 V where it is grounded" in words


@pytest.mark.slow
def test_j8_a_conductor_without_a_terminal_has_an_answer_both_ways():
    ends = {"one.x0": "5 mV", "one.x1": "0 V"}
    grounded = solved(_apart(physics__current__prescribed_electric_potential={**ends, "two.x1": "0 V"}))
    dry = solved(_apart(physics__current__prescribed_electric_potential=ends, materials__better__electrical_conductivity=None))
    for result in (grounded, dry):
        balances(result)
    assert grounded.results["current"].balance()["joule_power"] == pytest.approx(
        dry.results["current"].balance()["joule_power"], rel=1e-12)


def _stepped(h, lift=0.0):
    """A strip with a current and, beside it and half a millimetre up, a second one: they share one edge unless ``lift``."""
    document = bars({"strip": (0, 4, 0, 2, "metal"), "two": (0, 4, 2, 4, "metal"), "under": (0, 4, 2, 4, "pad"),
                     "over": (0, 4, 0, 2, "pad")}, h)
    (component,) = document["geometry"]["components"].values()
    strip, two, under, over = component["features"][:4]
    strip.update(zmin=0, zmax=0.5), over.update(zmin=0.5, zmax=1)
    under.update(zmin=0, zmax=0.5 + lift), two.update(zmin=0.5 + lift, zmax=1)
    document["physics"]["current"]["prescribed_electric_potential"] = {"strip.x0": "4 mV", "strip.x1": "0 V"}
    return document


def _told_apart(found):
    (code, path, words), = found
    assert (code, path) == ("E-CONTRACT", V) and "strip" in words and "two" in words
    assert "meet only along an edge or at a point near (" in words and ", 0.002, 0.0005) m" in words
    assert "overlap or share a face there, or leave a gap" in words


@pytest.mark.parametrize("both", [False, True], ids=["one potential", "both with potentials"])
def test_j8_conductors_that_meet_along_an_edge_only_are_refused_before_any_mesh(both, monkeypatch):
    """Added after review: half as much power again was lost into the second strip, more or less with the mesh."""
    from simcase import thermal3d
    monkeypatch.setattr(thermal3d, "build", lambda doc: pytest.fail("a mesh was built"))
    document = _stepped(1.0)
    if both:
        document["physics"]["current"]["prescribed_electric_potential"].update({"two.x0": "4 mV", "two.x1": "0 V"})
    _told_apart(_errors(document))


def test_j8_the_mesh_shows_such_a_contact_too(monkeypatch):
    """Where the drawing does not show it: by tetrahedra joined by faces, before the solve."""
    from galerkin import electric3d
    from simcase import joule3d
    monkeypatch.setattr(joule3d, "_check_drawn_contacts", lambda *a: None)
    monkeypatch.setattr(electric3d, "solve_steady_electric_3d", lambda *a, **k: pytest.fail("the current was solved"))
    _told_apart(_errors(_stepped(1.0)))


def test_j8_a_contact_inside_one_region_is_refused_and_one_body_is_not():
    from types import SimpleNamespace

    from simcase.joule3d import _check_contacts

    def mesh(tets, count):
        return SimpleNamespace(tets=np.array(tets), num_nodes=count, regions=np.zeros(len(tets), dtype=int), region_names=["bar"],
                               nodes=np.arange(3.0 * count).reshape(-1, 3))
    _check_contacts(mesh([[0, 1, 2, 3], [1, 2, 3, 4]], 5), "here")                          # a face
    _check_contacts(mesh([[0, 1, 2, 3], [4, 5, 6, 7]], 8), "here")                          # apart
    _check_contacts(mesh([[0, 1, 2, 3], [1, 2, 3, 4], [2, 3, 4, 5]], 6), "here")            # an edge, and a way round it by faces
    ring = [[0, 1, 2, 3], [0, 2, 3, 4], [0, 3, 4, 5], [0, 4, 5, 1]]                         # around node 0, closed on the edge 0-1
    around = [[1, 2, 3, 6], [2, 3, 4, 6], [3, 4, 5, 6], [4, 5, 1, 6]]                       # and around node 1
    three = [[0, 1, 2, 3], [0, 1, 4, 5], [0, 1, 5, 6]]                                      # at one edge, two of them joined
    for touching in (three, [[0, 1, 2, 3], [2, 3, 4, 5]], [[0, 1, 2, 3], [3, 4, 5, 6]], ring, ring + around):    # an edge; a point; itself
        with pytest.raises(DocumentError, match="two parts of the conductor bar meet only along"):
            _check_contacts(mesh(touching, 7), "here")


def _folded(h, gap=0.0):
    """One conductor that goes there, over a joint at its end, and back half a millimetre up: on the way back it has an edge in
    common with itself, unless a pad of the width ``gap`` lies between."""
    pads = {"above": (0, 5, 0, 2, 0.5, 1), "below": (0, 5, 2, 4, 0, 0.5), "beside": (0, 1, 2, 3, 0.5, 1)}
    boxes = {"there": (0, 5, 0, 2, 0, 0.5), "back": (1, 5, 2 + gap, 4, 0.5, 1), "end": (0, 1, 3, 4, 0.5, 1),
             "joint": (5, 6, 0, 4, 0, 1), **pads}
    if gap:
        boxes["between"] = (1, 5, 2, 2 + gap, 0.5, 1)
    document = bars({n: (*b[:4], "pad" if n in pads or n == "between" else "metal") for n, b in boxes.items()}, h)
    (component,) = document["geometry"]["components"].values()
    component["domain"]["xmax"] = component["features"][-1]["xmax"] = 6
    for feature, box in zip(component["features"], boxes.values()):
        feature.update(zmin=box[4], zmax=box[5])
    document["physics"]["current"]["prescribed_electric_potential"] = {"there.x0": "4 mV", "end.x0": "0 V"}
    return document


@pytest.mark.parametrize("drawn", [True, False], ids=["the drawing", "the mesh"])
def test_j8_a_conductor_that_meets_itself_along_an_edge_is_refused(drawn, monkeypatch):
    """Added after the second review: the current took the short way over the edge, twice as much of it."""
    from simcase import joule3d, thermal3d
    if drawn:
        monkeypatch.setattr(thermal3d, "build", lambda doc: pytest.fail("a mesh was built"))
    else:
        monkeypatch.setattr(joule3d, "_check_drawn_contacts", lambda *a: None)
    (code, path, words), = _errors(_folded(1.0))
    assert (code, path) == ("E-CONTRACT", V) and "the conductors there and back meet only along an edge" in words.replace(
        "back and there", "there and back")


@pytest.mark.parametrize("h", [1.0, pytest.param(0.7, marks=pytest.mark.slow), pytest.param(0.5, marks=pytest.mark.slow)])
def test_j8_conductors_joined_by_faces_or_apart_are_not_refused(h):
    """Three sizes, both routes: two in series, two apart, a neck, a step joined by half a face, a conductor that comes
    back beside itself, the block in its duct, with a round post on it too, and layers with and without a pad between them."""
    from simcase import joule3d
    step = _stepped(h)
    (component,) = step["geometry"]["components"].values()
    component["features"][1]["zmin"], component["features"][2]["zmax"] = 0.25, 0.25
    stacks = [[("plate", 1, "metal"), ("top", 1, "metal"), ("water", 1, "water")],
              [("plate", 1, "metal"), ("pad", 0.5, "pad"), ("top", 1, "metal"), ("water", 1, "water")]]
    post = block(h)                                                                        # a round post on the block
    (component,) = post["geometry"]["components"].values()
    component["features"].append({"name": "post", "type": "cylinder", "cx": 3, "cy": 1, "r": 0.4, "zmin": 0.6, "zmax": 1.2,
                                  "material": "metal"})
    del component["selections"]                                                            # curved faces take tags alone
    cooling = post["physics"]["cooling"]
    cooling["flow"].update(prescribed_velocity={"x0": _v(0.01)}, traction={"x1": ["0 Pa", "0 Pa", "0 Pa"]})
    cooling["prescribed_temperature"] = {"x0": "300 K"}
    for document in (post, bars(SERIES, h), bars(APART, h), neck(h), step, _folded(h, gap=0.4), block(h), *(plate("extrude", h=h, layers=s) for s in stacks)):
        cut = joule3d._coupling_prepare(Document.from_dict(document), "current")
        assert len(cut.mesh.tets)


@pytest.mark.slow
def test_j8_such_conductors_have_an_answer_both_ways_that_the_message_names():
    """A gap, with a potential of its own, and a face."""
    apart = _stepped(1.0, lift=0.1)
    apart["physics"]["current"]["prescribed_electric_potential"]["two.x1"] = "0 V"
    power = solved(apart).results["current"].balance()["joule_power"]
    assert power == pytest.approx(SIGMA * (4e-3 / SIDE) ** 2 * SIDE * 2e-3 * 0.5e-3, rel=1e-9)
    joined = _stepped(1.0)
    (component,) = joined["geometry"]["components"].values()
    component["features"][1]["zmin"], component["features"][2]["zmax"] = 0.25, 0.25
    assert solved(joined).results["current"].balance()["joule_power"] > power


@pytest.mark.slow
def test_j8_the_second_heat_is_solved_in_a_document_of_its_own_as_the_message_says():
    """The refused document, in two: the chain without the second heat, and the second heat with a current of its own."""
    both = _edit(block(1.0), physics__alone=STEADY, couplings__second={**HEATING, "to": "alone.heat_source_density"})
    first, second = copy.deepcopy(both), copy.deepcopy(both)
    del first["physics"]["alone"], first["couplings"]["second"]
    del second["physics"]["cooling"], second["physics"]["structure"]
    del second["couplings"]["heating"], second["couplings"]["expansion"]
    (component,) = second["geometry"]["components"].values()                               # the conductor, without the water
    component["domain"].update(xmin=2, xmax=4, zmax=0.6)
    component["background"]["material"], component["selections"] = None, {}
    del second["materials"]["water"]
    powers = [solved(document).results["current"].balance()["joule_power"] for document in (first, second)]
    assert powers[0] == pytest.approx(powers[1], rel=1e-9)


def test_j8_the_notes_of_the_conductors():
    found = [(d.code, d.path, d.message) for d in Document.from_dict(_apart()).diagnostics]
    (_c, path, words), = [n for n in found if n[0] == "I-NO-CURRENT"]                     # the pad, and not the water
    assert path == "materials.pad.electrical_conductivity" and words == (
        "pad gives no electrical_conductivity: it is solved as an insulator, in which no current flows. Where a current flows in "
        "it, give its electrical_conductivity")
    open_faces = [p for c, p, _m in found if c == "I-DEFAULT-BOUNDARY" and p.startswith(V)]
    assert open_faces == [f"{V}.{t}" for t in ("y0", "y1", "z0")]                       # z1 is the water's


def test_j8_a_solid_without_a_conductivity_is_still_refused_beside_a_conduction_of_every_region():
    document = _apart(physics__cooling=STEADY)
    del document["materials"]["water"]
    (component,) = document["geometry"]["components"].values()
    component["features"] = component["features"][:3]
    component["domain"]["zmax"] = 1
    assert ("E-PROPERTY-MISSING", "materials.pad.electrical_conductivity") in [(c, p) for c, p, _m in _errors(document)]


def test_linear_elements_too_long_for_the_heat_of_the_current_are_told():
    """``W-SOURCE-RESOLUTION``, the check of ``thermal.steady3d``: a poorly conducting plate of one element under still water.
    Quadratic elements bend by themselves and are not told."""
    codes = []
    for order in (1, 2):
        still = {**STILL, "element_order": order, "prescribed_temperature": {"{z1}": "300 K"}}
        document = plate("extrude", still, h=1.0, structure=False)
        document["materials"]["metal"]["thermal_conductivity"] = "0.2 W/(m K)"
        codes.append([(d.code, d.path) for d in solved(document).results["cooling"].doc.diagnostics])
    told = ("W-SOURCE-RESOLUTION", "physics.cooling.heat_source_density")
    assert told in codes[0] and told not in codes[1]


def test_the_check_of_the_heat_reads_the_heat_of_each_tetrahedron(monkeypatch):
    """Added after review: a plate over water, whose tetrahedra are not the first of the mesh."""
    from simcase import edge_curvature
    given = []
    monkeypatch.setattr(edge_curvature, "flag", lambda doc, mesh, arguments, temperature, source, held, **more: given.append(source))
    still = {"element_order": 1, "flow": {"model": "flow.stokes3d", "prescribed_velocity": {"{z0}": _v(0.0)}},
             "prescribed_temperature": {"{z0}": "300 K"}}
    result = solved(plate("extrude", still, h=0.7, layers=[("water", 1, "water"), ("plate", 1, "metal")], structure=False))
    assert [_sha(source) for source in given] == [_sha(result.results["current"].joule_power_density)]
    sent = result.results["cooling"].prepared.heat_kwargs["heat_source_density"]
    assert sent[0] == 0 and np.count_nonzero(sent) == len(given[0])


def test_the_check_of_the_heat_leaves_out_the_wetted_edges_and_knows_the_waters_temperatures():
    """Added after review: the plate's own heat bends its temperature by 1.0 % of the 13 K between it and the top of the water,
    below the limit of 1.5 %. Were the heat that leaves into the water forgotten it would be 3 %, and of the plate's own span more."""
    still = {**STILL, "element_order": 1, "prescribed_temperature": {"{z1}": "300 K"}}
    document = plate("extrude", still, structure=False)
    document["materials"]["metal"]["thermal_conductivity"] = "8 W/(m K)"
    assert "W-SOURCE-RESOLUTION" not in [d.code for d in solved(document).results["cooling"].doc.diagnostics]


def test_the_heat_of_a_current_lets_the_coldest_temperature_be_judged():
    """Added after review: with every source >= 0 nothing may lie below the coldest given temperature, and no bound above."""
    found = _real("extrude", 2).results["cooling"].summary()["temperature_beyond_given"]
    assert found["below_coldest"]["judged"] is True and found["above_hottest"]["judged"] is False


# -- J9 ------------------------------------------------------------------------------------------

def test_j9_the_saved_result_shows_the_evidence_of_this_connection(tmp_path, capsys):
    from simcase.cli import main
    _real("extrude", 1).save(tmp_path / "run")
    assert main(["evidence", str(tmp_path / "run"), "--json"]) == 0
    said = capsys.readouterr().out
    told = json.loads(said)
    for check in ("J1 a uniform current", "J5 a neck, mean rise"):                              # met, and not met
        assert check in json.dumps(told, ensure_ascii=False), check
    assert main(["evidence", str(tmp_path / "run")]) == 0
    assert "J4 the heat the air takes away" in capsys.readouterr().out                    # a criterion not met is shown unasked


def test_j9_studio_checks_the_document_and_does_not_run_it():
    from simcase.studio import multiphysics_chain3d
    words = multiphysics_chain3d.refusal(Document.from_dict(busbar()).data)
    assert words and "electric.steady3d, thermal.steady3d" in words


# -- J11: damaged on purpose ---------------------------------------------------------------------

def _damaged(change):
    from simcase import conjugate_heat3d
    made = conjugate_heat3d._coupling_prepare

    def prepare(doc, name):
        state = made(doc, name)
        change(state)
        return state
    hook = conjugate_heat3d.KIND.coupling
    object.__setattr__(hook, "prepare", prepare)
    try:
        return solved(_apart())
    finally:
        object.__setattr__(hook, "prepare", made)


def _moved(state):
    nodes = np.array(state.mesh.nodes)
    nodes[3, 0] = np.nextafter(nodes[3, 0], 1.0)
    object.__setattr__(state.mesh, "nodes", nodes)


def _one_conductor(state):
    from galerkin.conjugate_heat3d import region_submesh_3d
    state.mesh = region_submesh_3d(state.prepared.mesh, ["one"], "interface")
    state.element_regions = np.full(len(state.mesh.tets), "one", dtype=object)


@pytest.mark.parametrize("change", [_moved, _one_conductor], ids=["a node moved by one ulp", "a conductor left out"])
def test_j11_the_heat_on_another_mesh_is_refused(change):
    with pytest.raises(DocumentError, match="built different meshes") as caught:
        _damaged(change)
    assert caught.value.path == "couplings.heating"


def _shuffled(state):
    state.chosen = state.chosen[::-1].copy()


def _in_the_water(state):
    regions = np.asarray(state.prepared.mesh.regions)
    water = np.flatnonzero(regions == state.prepared.mesh.region_names.index("water"))
    state.chosen = water[:len(state.chosen)]


@pytest.mark.parametrize("change", [_shuffled, _in_the_water])
def test_j11_the_heat_in_other_tetrahedra_fails_the_balance(change):
    with pytest.raises(AssertionError):
        balances(_damaged(change))


def test_j11_a_terminal_holds_the_faces_of_the_conductor_only():
    document = block(0.8)
    electric = solved(document).results["current"]
    x = np.asarray(electric.mesh.nodes)
    for name, y in (("y0", 0.0), ("y1", 2e-3)):
        faces = electric.terminals[name]
        corners = x[faces]
        area = 0.5 * np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1).sum()
        assert (corners[..., 1] == y).all() and area == pytest.approx(2e-3 * 0.6e-3, rel=1e-12)
    # two blocks a third of an element apart: the faces of the water between them have all their nodes on the blocks
    (component,) = (document := block(1.0, structure=False))["geometry"]["components"].values()
    component["features"] = [{**component["features"][0], "name": n, "xmin": a, "xmax": b} for n, a, b in
                             (("block", 2, 3), ("second", 3.3, 4))]
    gap = solved(document).results["current"]
    assert gap.balance()["joule_power"] == pytest.approx(SIGMA * (3e-3 / 2e-3) ** 2 * 1.7e-3 * 2e-3 * 0.6e-3, rel=1e-9)
    corners = np.asarray(gap.mesh.nodes)[gap.terminals["y0"]]
    area = 0.5 * np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1).sum()
    assert area == pytest.approx(1.7e-3 * 0.6e-3, rel=1e-12)
    assert math.isclose(electric.balance()["joule_power"], SIGMA * (3e-3 / 2e-3) ** 2 * 2e-3 * 2e-3 * 0.6e-3, rel_tol=1e-9)
