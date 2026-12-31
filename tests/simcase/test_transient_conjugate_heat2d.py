# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.transient_conjugate2d``: the steady conjugate document with a transient study, the flow solved once and
the heat by galerkin.transient_conjugate_heat. The criteria K1 to K8 were registered before the kind was written
(docs/packages/simcase/transient_conjugate_heat.md#validation)."""
import copy
import itertools
import warnings

import numpy as np
import pytest

import simcase
from simcase import Document
from simcase.diagnostics import DocumentError

TYPE = "thermal.transient_conjugate2d"
WATER = {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3", "thermal_conductivity": "0.6 W/(m K)",
         "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"}
ALUMINIUM = {"thermal_conductivity": "237 W/(m K)", "volumetric_heat_capacity": "2.42e6 J/(m^3 K)"}
INLET, WALL, OPEN = ["5 mm/s", "0 m/s"], ["0 m/s", "0 m/s"], ["0 Pa", "0 Pa"]


def channel(order=2, times=(0, 5, 20, 60), element="0.5 mm", **entry):
    """K1: water 2 mm high between two 1 mm aluminium walls, 20 mm long; 310 K water enters at 5 mm/s on the left,
    2e4 W/m^2 enters the lower wall, everything starts at 310 K."""
    return {"openphysics": "0.3", "name": "water channel between two aluminium walls",
            "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4}, "background": {"material": "water"},
                "features": [{"name": "lower", "type": "rect", "x": 0, "y": 0, "w": 20, "h": 1, "material": "aluminium"},
                             {"name": "upper", "type": "rect", "x": 0, "y": 3, "w": 20, "h": 1,
                              "material": "aluminium"}]}}},
            "materials": {"water": dict(WATER), "aluminium": dict(ALUMINIUM)},
            "physics": {"cooling": {"type": TYPE,
                                    "flow": {"prescribed_velocity": {"left": INLET}, "traction": {"right": OPEN}},
                                    "prescribed_temperature": {"left": "310 K"},
                                    "inward_heat_flux": {"bottom": "2e4 W/m^2"},
                                    "initial_temperature": "310 K", "element_order": order, **entry}},
            "mesh": {"element_size": element},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}},
            "results": {"save_fields": True, "plots": False}}


def block(velocity, times=(0, 1, 3), heat=None, element="0.5 mm"):
    """K3, K4: a heated aluminium block on the floor of a 3 mm water channel; ``velocity``: {boundary: vector}."""
    entry = {"type": TYPE, "flow": {"prescribed_velocity": dict(velocity), "traction": {"right": OPEN}},
             "initial_temperature": "300 K", "element_order": 2}
    entry.update(heat or {"prescribed_temperature": {"left": "300 K"}, "heat_source_density": {"block": "1e7 W/m^3"}})
    return {"openphysics": "0.3", "name": "heated block in a water channel",
            "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 3}, "background": {"material": "water"},
                "features": [{"name": "block", "type": "rect", "x": 6, "y": 0, "w": 3, "h": 1,
                              "material": "aluminium"}]}}},
            "materials": {"water": dict(WATER), "aluminium": dict(ALUMINIUM)},
            "physics": {"cooling": entry}, "mesh": {"element_size": element},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}},
            "results": {"save_fields": True, "plots": False}}


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


# -- K1: the kind is the engine ------------------------------------------------------------------------------------

@pytest.mark.parametrize("order", [1, 2])
def test_k1_the_run_is_a_direct_engine_call(order):
    """Bit for bit at every output time against solve_transient_conjugate_heat with arguments written here."""
    from galerkin.navier_stokes import solve_navier_stokes
    from galerkin.transient_conjugate_heat import solve_transient_conjugate_heat
    from simcase.transient_conjugate_heat2d import prepare
    doc = Document.from_dict(channel(order))
    result = simcase.run(doc, verbose=False)
    prep = prepare(Document.from_dict(channel(order)))
    flow = solve_navier_stokes(prep.fluid_mesh, dynamic_viscosity={"background": 1e-3},
                               mass_density={"background": 1000.0},
                               prescribed_velocity=prep.flow_kwargs["prescribed_velocity"], traction={"right": (0.0, 0.0)})
    n = len(prep.mesh.nodes) if order == 1 else len(prep.mesh.nodes) + len(result.heat.edges)
    direct = solve_transient_conjugate_heat(
        prep.mesh, thermal_conductivity={"background": 0.6, "lower": 237.0, "upper": 237.0},
        volumetric_heat_capacity={"background": 4.18e6, "lower": 2.42e6, "upper": 2.42e6}, prescribed_velocity=flow,
        prescribed_temperature={"left": 310.0}, inward_heat_flux={"bottom": 2e4}, time=np.array([0.0, 5, 20, 60]),
        initial_temperature=np.full(n, 310.0), element_order=order)
    assert np.array_equal(result.heat.temperature, direct.temperature)
    assert np.array_equal(result.flow.velocity, flow.velocity)
    assert result.heat.accepted_steps == direct.accepted_steps > 3


def test_k1b_a_document_in_mm_degc_and_minutes_is_the_engine_with_si_numbers_written_here():
    """Amendment 1: every number of the direct call in SI by hand; the flow is driven by a traction (no prescribed inlet,
    so no midpoint correction), and the test solves it itself on the kind's fluid sub-mesh."""
    from galerkin.navier_stokes import solve_navier_stokes
    from galerkin.transient_conjugate_heat import solve_transient_conjugate_heat
    tree = block({"bottom": WALL, "top": WALL}, heat={"prescribed_temperature": {"left": "37 degC"},
                                                      "heat_source_density": {"block": "1 W/cm^3"}})
    entry = tree["physics"]["cooling"]
    entry["flow"]["traction"] = {"left": ["0.1 Pa", "0 Pa"], "right": OPEN}
    entry["initial_temperature"] = "37 degC"
    tree["materials"]["water"]["thermal_conductivity"] = "0.006 W/(cm K)"
    tree["study"]["time"] = {"unit": "min", "values": [0, 0.05, 0.1]}
    result = solved(tree)
    mesh, fluid = result.prepared.mesh, result.prepared.fluid_mesh
    assert np.ptp(np.asarray(mesh.nodes), axis=0) == pytest.approx([0.020, 0.003], rel=1e-12)
    flow = solve_navier_stokes(fluid, dynamic_viscosity={"background": 1e-3}, mass_density={"background": 1000.0},
                               prescribed_velocity={"interface": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)},
                               traction={"left": (0.1, 0.0), "right": (0.0, 0.0)})
    n = len(mesh.nodes) + len(result.heat.edges)
    direct = solve_transient_conjugate_heat(
        mesh, thermal_conductivity={"background": 0.6, "block": 237.0},
        volumetric_heat_capacity={"background": 4.18e6, "block": 2.42e6}, prescribed_velocity=flow,
        prescribed_temperature={"left": 310.15}, heat_source_density={"background": 0.0, "block": 1e6},
        time=np.array([0.0, 3.0, 6.0]), initial_temperature=np.full(n, 310.15), element_order=2)
    assert np.array_equal(result.flow.velocity, flow.velocity)
    assert np.mean(np.asarray(flow.velocity)[:, 0]) > 1e-3                # it flows: not water at rest
    assert np.array_equal(result.heat.temperature, direct.temperature)


# -- K2: the steady limit ------------------------------------------------------------------------------------------

@pytest.mark.slow                    # with the rest of the file in the default run it would pass its 60 s budget
@pytest.mark.parametrize("relative_tolerance", [1e-4, 1e-6])
def test_k2_a_long_run_ends_at_the_steady_kind(relative_tolerance):
    """t_end = 20 L^2 / alpha_min = 557.3 s: L = 2 mm the height of the water gap, alpha_min = 0.6 / 4.18e6 m^2/s
    (water; aluminium's is 9.8e-5). temperature_tolerance is the engine's default, 1e-6 K. The steady kind's own order
    rule gives the same corner values here (one inlet; the interface is first in both). Amendment 1 (K6): the long
    run's closure against its largest total."""
    t_end = 20 * 2e-3 ** 2 / (0.6 / 4.18e6)
    tree = channel(2, times=(0, t_end / 8, t_end / 2, t_end), relative_tolerance=relative_tolerance)
    run = solved(tree)
    energy = run.energy()
    assert energy["relative_closure"] <= 1e-9 and energy["largest_total"] > 1e4
    final = run.heat.temperature[-1]
    still = copy.deepcopy(tree)
    still["physics"]["cooling"]["type"] = "thermal.conjugate2d"
    for key in ("initial_temperature", "element_order", "relative_tolerance"):
        still["physics"]["cooling"].pop(key)
    still["study"] = {"type": "single"}
    steady = solved(still).heat.temperature
    assert np.max(np.abs(final - steady)) <= 1e-3 * np.ptp(steady)


# -- K3, K4: the flow of the document ------------------------------------------------------------------------------

def test_k3_an_unnamed_fluid_border_is_a_wall():
    result = solved(block({"left": INLET}))                       # "bottom" and "top" of the water are not named
    flows = {tag: v["flow"] for tag, v in result.boundary_flows().items()}
    inlet = abs(flows["left"])
    assert flows["right"] == pytest.approx(inlet, rel=1e-9)
    nodes, map_ = result.mesh.nodes, result.flow_node_map()
    speed = np.linalg.norm(np.asarray(result.flow.velocity)[:len(map_)], axis=1)
    y = np.asarray(nodes)[map_][:, 1]
    x = np.asarray(nodes)[map_][:, 0]
    border = ((np.abs(y - 3e-3) < 1e-12) | ((np.abs(y) < 1e-12) & ((x < 6e-3) | (x > 9e-3))))
    assert border.sum() > 20 and np.max(speed[border]) <= 1e-12 * np.max(speed)
    notes = [d for d in result.doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY"
             and d.path == "physics.cooling.flow.prescribed_velocity"]
    assert len(notes) == 1 and "no-slip wall" in notes[0].message


def test_k4_no_key_order_decides_the_run():
    """Every order of the inlet and the two walls, and of the heat maps: the inlet carries what it asks for, and every
    temperature is the same."""
    heat_orders = [{"prescribed_temperature": {"left": "300 K"}, "heat_source_density": {"block": "1e7 W/m^3"},
                    "inward_heat_flux": {"top": "-1e3 W/m^2", "right": "0 W/m^2"}},
                   {"inward_heat_flux": {"right": "0 W/m^2", "top": "-1e3 W/m^2"},
                    "heat_source_density": {"block": "1e7 W/m^3"}, "prescribed_temperature": {"left": "300 K"}}]
    first = None
    for i, keys in enumerate(itertools.permutations(["left", "bottom", "top"])):
        heat = heat_orders[i % 2]                                   # each velocity order once, both heat orders
        result = solved(block({k: INLET if k == "left" else WALL for k in keys}, times=(0, 1), heat=heat))
        carried = result.prescribed_flow()["left"]
        assert carried["actual"] == pytest.approx(carried["requested"], rel=1e-9), keys
        assert carried["corrected_points"] > 0                  # flow2d's midpoint correction beside the walls
        if first is None:
            first = result.heat.temperature
        assert np.array_equal(result.heat.temperature, first), (keys, list(heat))


def test_k4_two_inlets_that_meet_at_a_point_are_refused():
    """Amendment 1: a document's inlet is uniform per name; two names with different non-zero velocities that share a
    point (here the lower left corner) would be settled by name order, so they are refused, naming both."""
    tree = block({"left": INLET, "bottom": ["0 m/s", "3 mm/s"], "top": WALL},
                 heat={"prescribed_temperature": {"left": "300 K", "bottom": "300 K"},
                       "heat_source_density": {"block": "1e7 W/m^3"}})
    with pytest.raises(DocumentError) as error:
        solved(tree)
    assert "'left'" in str(error.value) and "'bottom'" in str(error.value) and "velocities" in str(error.value)


def test_k4_two_temperatures_that_meet_at_a_point_are_refused_in_any_order():
    """Amendment 1: an inlet at 310 K beside a wall at 350 K; the same refusal for both key orders."""
    texts = []
    for order in (("left", "bottom"), ("bottom", "left")):
        values = {"left": "310 K", "bottom": "350 K"}
        tree = block({"left": INLET, "bottom": WALL, "top": WALL},
                     heat={"prescribed_temperature": {k: values[k] for k in order},
                           "heat_source_density": {"block": "1e7 W/m^3"}})
        with pytest.raises(DocumentError) as error:
            solved(tree)
        texts.append(str(error.value))
    assert texts[0] == texts[1] and "left" in texts[0] and "bottom" in texts[0]          # main's corner rule of sides


# -- K5: warnings ------------------------------------------------------------------------------------------------

def coded(tree):
    """The codes at physics.cooling after a run inside engine_warnings.collecting, as the command line runs it."""
    from simcase.engine_warnings import collecting
    doc = Document.from_dict(copy.deepcopy(tree))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with collecting(doc):
            simcase.run(doc, verbose=False)
    return doc


def test_k5_a_heat_capacity_outside_its_range_is_coded():
    tree = channel(1, times=(0, 1))
    tree["materials"]["aluminium"]["volumetric_heat_capacity"] = "2.42e9 J/(m^3 K)"     # kJ written as J
    doc = coded(tree)
    assert [d.code for d in doc.diagnostics if d.path == "physics.cooling"] == ["W-HEAT-CAPACITY-RANGE"]


def test_k5_an_excursion_is_coded_and_accepted():
    """400 K water enters 310 K water at 0.5 m/s, on a 1 mm mesh without stabilization: it oscillates (58 K out)."""
    tree = channel(1, times=(0, 0.01, 0.02), stabilization="none", element="1 mm")
    entry = tree["physics"]["cooling"]
    entry["flow"]["prescribed_velocity"]["left"] = ["0.5 m/s", "0 m/s"]
    entry["prescribed_temperature"] = {"left": "400 K"}
    del entry["inward_heat_flux"]
    doc = coded(tree)
    assert "W-TEMPERATURE-EXCURSION" in [d.code for d in doc.diagnostics if d.path == "physics.cooling"]
    tree["physics"]["cooling"]["accept"] = {"W-TEMPERATURE-EXCURSION": "the coarse mesh of a test, on purpose"}
    doc = coded(tree)
    found = [d for d in doc.diagnostics if d.code == "W-TEMPERATURE-EXCURSION"]
    assert found and all(d.acknowledged for d in found)


@pytest.mark.parametrize("name, code", [("LoadResolutionWarning", "W-LOAD-RESOLUTION"),
                                        ("AdvectedRegionsWarning", "W-ADVECTED-REGIONS"),
                                        ("ExcursionWarning", "W-TEMPERATURE-EXCURSION"),
                                        ("HeatCapacityRangeWarning", "W-HEAT-CAPACITY-RANGE")])
def test_k5_each_engine_warning_has_its_own_code(name, code):
    """A document's data are constant in time and its flow is solved on the fluid alone, so LoadResolutionWarning and
    AdvectedRegionsWarning come only from a direct engine call: the code is the class's, never W-ENGINE."""
    from simcase.engine_warnings import CODES
    import galerkin.transient_conjugate_heat as engine
    assert CODES[name] == code and hasattr(engine, name)


def test_k5_an_unknown_engine_warning_arrives_as_w_engine(monkeypatch):
    """Amendment 1: a warning class the table does not know still reaches the document, as W-ENGINE with its name."""
    import galerkin.transient_conjugate_heat as engine

    class NewEngineWarning(UserWarning):
        pass
    solve = engine.solve_transient_conjugate_heat

    def warned(*args, **kwargs):
        warnings.warn("a warning no table knows yet", NewEngineWarning)
        return solve(*args, **kwargs)
    monkeypatch.setattr(engine, "solve_transient_conjugate_heat", warned)
    doc = coded(channel(1, times=(0, 1)))
    found = [d for d in doc.diagnostics if d.code == "W-ENGINE" and d.path == "physics.cooling"]
    assert len(found) == 1 and "NewEngineWarning" in found[0].message


def test_k5_the_steady_kinds_notes():
    tree = channel(1, times=(0, 1))
    result = solved(tree)
    assert "W-CELL-PECLET-P1-SUPG" in [d.code for d in result.doc.diagnostics]
    tree["physics"]["cooling"]["stabilization"] = "none"
    assert "W-CELL-PECLET-UNSTABILIZED" in [d.code for d in solved(tree).doc.diagnostics]


# -- K6: energy ----------------------------------------------------------------------------------------------------

def test_k6_the_run_totals_close_and_add_up_by_interval():
    result = solved(channel(2))
    energy = result.energy()
    assert energy["relative_closure"] <= 1e-9
    for name, total in energy["totals"].items():
        assert sum(row[name] for row in energy["intervals"]) == pytest.approx(total, rel=1e-12, abs=1e-12)
    summary = result.summary()
    assert len(summary["energy"]["intervals_per_depth"]) == 3 and len(summary["temperature_by_region"]) == 4


# -- K7: refusals --------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("key, value", [("transient_flow", {}), ("buoyancy", True), ("radiation", {}),
                                        ("turbulence", "k-epsilon"), ("natural_convection", {}),
                                        ("time_step_limit", "1 s"), ("breakpoint_times", ["1 s"])])
def test_k7_a_key_outside_the_kind_is_refused_by_name(key, value):
    tree = channel(1)
    tree["physics"]["cooling"][key] = value
    with pytest.raises(DocumentError) as error:
        Document.from_dict(tree)
    assert key in str(error.value)


def test_k7_a_steady_study_and_a_missing_initial_temperature_are_refused():
    tree = channel(1)
    tree["study"] = {"type": "single"}
    with pytest.raises(DocumentError) as error:
        Document.from_dict(tree).validate()
    assert "transient" in str(error.value)
    tree = channel(1)
    del tree["physics"]["cooling"]["initial_temperature"]
    with pytest.raises(DocumentError) as error:
        Document.from_dict(tree).validate()
    assert "initial_temperature" in str(error.value)
    assert any(d.code == "E-KEY-MISSING" for d in error.value.diagnostics)


def test_k7_a_solid_without_a_heat_capacity_is_refused():
    tree = channel(1)
    del tree["materials"]["aluminium"]["volumetric_heat_capacity"]
    with pytest.raises(DocumentError) as error:
        Document.from_dict(tree).validate()
    assert "materials.aluminium.volumetric_heat_capacity" in str(error.value) and "aluminium" in str(error.value)
    assert "thermal.conjugate2d" in str(error.value)            # amendment 1: the steady kind runs without it


def test_the_p2_dofs_are_the_engines():
    from galerkin.kernels import p2_space
    result = solved(channel(2, times=(0, 1)))
    assert np.array_equal(result.heat.edges, p2_space(result.mesh).edges)


# -- K9 (amendment 1): a closed form at document level ------------------------------------------------------------

def test_k9_water_at_rest_heated_at_its_floor_follows_the_slab_series():
    """Water at rest fills 20 x 2 mm; at t = 0 its floor is set to 320 K from 300 K, the other sides insulated. The
    slab insulated at y = L: T = 320 - 20 sum 4/((2n+1) pi) sin((2n+1) pi y/(2L)) exp(-((2n+1) pi/(2L))^2 alpha t).
    Gate: 1e-2 of the 20 K step at t = 2, 5 and 10 s, every node (t = 0 holds the jump), and no node below 300 K by more
    than that at any output. The jump is told (I-INITIAL-JUMP). A fluid alone, without a solid, is a document of the
    kind."""
    alpha, L = 0.6 / 4.18e6, 2e-3
    tree = {"openphysics": "0.3", "name": "water at rest heated at its floor",
            "geometry": {"version": 1, "components": {"layer": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2}, "background": {"material": "water"}}}},
            "materials": {"water": dict(WATER)},
            "physics": {"still": {"type": TYPE, "flow": {"model": "flow.stokes2d", "prescribed_velocity": {
                side: WALL for side in ("left", "right", "bottom", "top")}},
                "prescribed_temperature": {"bottom": "320 K"}, "initial_temperature": "300 K", "element_order": 2}},
            "mesh": {"element_size": "0.25 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 2, 5, 10]}},
            "results": {"save_fields": False, "plots": False}}
    result = solved(tree)
    y = np.asarray(result.mesh.nodes)[:, 1]
    k = 2 * np.arange(200) + 1
    for i, t in enumerate(result.time):
        if t == 0:
            continue
        series = 320.0 - 20.0 * np.sum(4 / (k * np.pi) * np.sin(np.outer(y, k) * np.pi / (2 * L))
                                       * np.exp(-(k * np.pi / (2 * L)) ** 2 * alpha * t), axis=1)
        assert np.max(np.abs(result.temperature[i] - series)) <= 1e-2 * 20.0, t
    assert np.min(result.temperature) >= 300.0 - 1e-2 * 20.0
    assert [d.path for d in result.doc.diagnostics if d.code == "I-INITIAL-JUMP"] == ["physics.still.initial_temperature"]

