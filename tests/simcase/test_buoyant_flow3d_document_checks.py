# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.buoyant3d: the checks that tell a wrong answer, on small meshes.

Each test fails when its fix is taken out: the corner warning and the temperature outside the data (a held face beside
a convective one), the solved inlet flow (W-PRESCRIBED-FLOW), gravity or beta 0 as conduction, the at-rest warning only
where a rest state exists, and a stalled solve after Newton refused with a code.
"""

import copy

import numpy as np
import pytest

import simcase
from simcase import Document, examples
from simcase.diagnostics import DocumentError

CUBE = examples.EXAMPLES["buoyant_cube3d"]
AIR = {"mass_density": "1.204 kg/m^3", "dynamic_viscosity": "1.82e-5 Pa s", "specific_heat_capacity": "1006 J/(kg K)",
       "thermal_conductivity": "0.0257 W/(m K)", "isobaric_expansion_coefficient": "0.003411 1/K", "source": "test"}
SIDES = ("left", "right", "bottom", "top", "z0", "z1")
ZERO = ["0 m/s"] * 3


def box(X, Y, layers, materials, es, g=9.80665, walls=SIDES, velocity=None, traction=None, **physics):
    tree = copy.deepcopy(CUBE)
    component = tree["geometry"]["components"]["cube"]
    component["domain"].update(xmin=0, xmax=X, ymin=0, ymax=Y, zmin=0, zmax=sum(t for _m, t in layers))
    component["features"][0]["layers"] = [{"name": f"l{i}", "thickness": t, "material": m}
                                          for i, (m, t) in enumerate(layers)]
    tree["materials"] = materials
    entry = tree["physics"]["convection"]
    entry.pop("prescribed_temperature")
    entry["gravitational_acceleration"] = ["0 m/s^2", f"{-g!r} m/s^2", "0 m/s^2"]
    entry["flow"] = {"prescribed_velocity": {w: ZERO for w in walls}}
    entry["flow"]["prescribed_velocity"].update(velocity or {})
    if traction:
        entry["flow"]["traction"] = traction
    entry.update(physics)
    tree["mesh"]["element_size"] = f"{es!r} mm"
    tree["results"]["mesh_check"] = False                 # the tests of the check turn it on
    return tree


def kelvin(**temperatures):
    return {t: f"{v!r} K" for t, v in temperatures.items()}


def solved(tree):
    result = simcase.run(Document.from_dict(tree), verbose=False)
    return result, result.summary()


def warned(summary):
    return [d["code"] for d in summary["diagnostics"] if d["severity"] == "warning"]


@pytest.fixture(scope="module")
def corner():
    """A 20 mm air box held at 303.15 K on 'left' and cooled through 'top' (h = 500 W/(m^2 K)), at 6 mm."""
    return solved(box(20, 20, [("air", 20)], {"air": AIR}, 6.0, prescribed_temperature=kelvin(left=303.15),
                      convection={"top": {"heat_transfer_coefficient": "500 W/(m^2 K)",
                                          "ambient_temperature": "288.15 K"}}))


def test_a_held_face_beside_a_convective_one_warns_twice(corner):
    """The corner lets 3.3 times the heat through at 6 mm: the corner warning, with the 3D lower bound, and the
    temperature below the coldest datum."""
    _result, summary = corner
    codes = warned(summary)
    assert "W-CONVECTION-CORNER" in codes and "W-TEMPERATURE-OUTSIDE-DATA" in codes
    (said,) = [d["message"] for d in summary["diagnostics"] if d["code"] == "W-CONVECTION-CORNER"]
    assert "read it as a lower bound" in said
    (where,) = [d["path"] for d in summary["diagnostics"] if d["code"] == "W-TEMPERATURE-OUTSIDE-DATA"]
    assert where == "mesh.element_size"


def test_a_run_again_keeps_one_of_each(corner):
    result, _summary = corner
    result.add_warnings()
    codes = [d.code for d in result.doc.diagnostics]
    assert codes.count("W-CONVECTION-CORNER") == 1 and codes.count("W-TEMPERATURE-OUTSIDE-DATA") == 1


def duct(es, g=9.80665):
    """A 40 mm duct, 10 mm wide, 4 mm of fluid between two 4 mm solids; 0.1 m/s in through 'left'."""
    return box(40, 10, [("s", 4), ("f", 4), ("s2", 4)],
               {"f": AIR, "s": {"thermal_conductivity": "0.2 W/(m K)", "source": "test"},
                "s2": {"thermal_conductivity": "0.2 W/(m K)", "source": "test"}}, es, g=g, walls=("bottom", "top"),
               velocity={"left": ["0.1 m/s", "0 m/s", "0 m/s"]}, traction={"right": ["0 Pa"] * 3},
               prescribed_temperature=kelvin(left=293.15), inward_heat_flux={"z0": "30 W/m^2"})


def test_an_inlet_left_short_is_warned_and_its_flow_reported():
    """At 10 mm one cell spans the fluid layer and a third of the inlet's flow comes through."""
    _result, summary = solved(duct(10.0))
    assert "W-PRESCRIBED-FLOW" in warned(summary)
    flow = summary["prescribed_flow"]["left"]
    assert flow["requested"]["value"] == pytest.approx(-4e-6, rel=1e-12)
    assert abs(flow["actual"]["value"] / flow["requested"]["value"] - 1) > 0.5


def side_heated(es, g=9.80665, beta="0.003411 1/K"):
    return box(30, 20, [("air", 20)], {"air": {**AIR, "isobaric_expansion_coefficient": beta}}, es, g=g,
               prescribed_temperature=kelvin(left=297.15, right=289.15))


@pytest.mark.parametrize("tree", [side_heated(10.0, g=0.0), side_heated(10.0, beta="0 1/K")], ids=["g0", "beta0"])
def test_nothing_to_drive_the_flow_is_conduction(tree):
    """The velocity is exactly 0 and the heat k A dT / L exactly (the temperature is linear: P2 holds it)."""
    result, summary = solved(tree)
    assert not np.any(np.asarray(result.engine.velocity))
    assert summary["inward_heat_rate"]["left"]["value"] == pytest.approx(0.0257 * 0.02 * 0.02 * 8 / 0.03, rel=1e-8)
    assert [c for c in warned(summary) if c != "W-ROUNDING-RESOLUTION"] == []


def test_gravity_0_with_an_inlet_keeps_its_flow():
    result, _summary = solved(duct(10.0, g=0.0))
    assert float(np.max(np.abs(np.asarray(result.engine.velocity)))) > 0.05


def test_a_side_heated_box_is_not_called_at_rest():
    """Held at 298.15 K on 'left' and cooled through 'top' (h = 2000): the flow moves, and the corner makes the wall
    heat that of conduction. No rest state exists, so no W-REST-ABOVE-ONSET."""
    _result, summary = solved(box(20, 20, [("air", 20)], {"air": AIR}, 6.0, prescribed_temperature=kelvin(left=298.15),
                                  convection={"top": {"heat_transfer_coefficient": "2000 W/(m^2 K)",
                                                      "ambient_temperature": "293.15 K"}}))
    assert "W-REST-ABOVE-ONSET" not in warned(summary)
    assert summary["maximum_speed"]["value"] > 1e-3


def test_a_stalled_solve_after_newton_is_refused_with_its_code(monkeypatch):
    from galerkin import _navier_stokes3d_krylov as krylov
    from galerkin import buoyant_flow3d as engine

    def stalled(*_args, **_kwargs):
        raise krylov.LinearStall(59, 1.449e-11, 1e-12)
    monkeypatch.setattr(engine, "_result", stalled)
    with pytest.raises(DocumentError) as error:
        solved(side_heated(10.0))
    assert error.value.code == "E-CONTINUATION-STOPPED" and error.value.path == "mesh.element_size"
    assert "GMRES solve of the checks" in str(error.value) and "larger mesh.element_size" in str(error.value)


def test_one_cell_across_the_gap_beside_a_heated_plate_is_warned():
    """A copper plate between two 9 mm air gaps at 12 mm: one cell spans each gap and the plate runs 15 % hot. The
    fluid-solid interface is one of the walls the gap lies between."""
    _result, summary = solved(box(20, 20, [("air", 9), ("cu", 2), ("air2", 9)],
                                  {"air": AIR, "air2": AIR, "cu": {"thermal_conductivity": "20 W/(m K)", "source": "test"}},
                                  12.0, prescribed_temperature=kelvin(z0=293.15, z1=293.15),
                                  heat_source_density={"cu": "5e4 W/m^3"}))
    said = [d for d in summary["diagnostics"] if d["code"] == "W-CELLS-ACROSS"]
    assert [d["path"] for d in said] == ["mesh.element_size"] * 2                # one per gap, each named
    assert all("of the fluid part with regions" in d["message"] for d in said)


def side_heated_cube(es, **results):
    tree = box(20, 20, [("air", 20)], {"air": AIR}, es, prescribed_temperature=kelvin(left=299.15, right=287.15))
    tree["results"].pop("mesh_check")
    tree["results"].update(results)
    return tree


def test_a_coarse_mesh_is_caught_by_the_flow_solved_again():
    """The side-heated cube at 16 mm is 15 % low and every one-solve sign is quiet; the flow solved again with the
    temperature held, on the mesh split into eight, moves the heat by 20 %."""
    from simcase import buoyant3d as kind
    _result, summary = solved(side_heated_cube(16.0))
    (said,) = [d for d in summary["diagnostics"] if d["code"] == "W-MESH-CHANGE"]
    assert said["path"] == "mesh.element_size" and "temperature held" in said["message"] and "0.008 m" in said["message"]
    check = summary["mesh_check"]
    assert check["checked"] and check["refinement"] == "octasect"
    assert check["largest_change"] > kind.MESH_CHECK_LIMIT


def test_the_check_turned_off_or_too_large_says_so_as_information(monkeypatch):
    from simcase import buoyant3d as kind
    _result, summary = solved(side_heated_cube(16.0, mesh_check=False))
    codes = [d["code"] for d in summary["diagnostics"]]
    assert "W-MESH-CHANGE" not in codes and "I-MESH-CHECK-OFF" in codes
    assert summary["mesh_check"] == {"checked": False, "reason": "results.mesh_check is false"}
    monkeypatch.setattr(kind, "MESH_CHECK_UNKNOWNS", 1000)
    _result, summary = solved(side_heated_cube(16.0))
    (said,) = [d for d in summary["diagnostics"] if d["code"] == "I-MESH-CHECK-OFF"]
    assert "above the check's 1,000" in said["message"] and "mesh.element_size 0.008 m" in said["message"]
    assert "W-MESH-CHANGE" not in [d["code"] for d in summary["diagnostics"]]


def channel(t_ref):
    """An open vertical channel, 10 mm wide and 40 mm high along -g: inflow through the open bottom at 293.15 K, the
    left wall heated by 100 W/m^2, open top; at 8 mm."""
    tree = box(10, 40, [("air", 20)], {"air": AIR}, 8.0, walls=("left", "right", "z0", "z1"),
               traction={"bottom": ["0 Pa"] * 3, "top": ["0 Pa"] * 3}, prescribed_temperature=kelvin(bottom=293.15),
               inward_heat_flux={"left": "100 W/m^2"})
    tree["physics"]["convection"]["reference_temperature"] = f"{t_ref!r} K"
    return tree


@pytest.mark.parametrize("t_ref, warns", [(293.15, False), (298.15, True)])
def test_open_boundaries_away_from_the_reference_temperature_are_warned(t_ref, warns):
    """With reference_temperature 5 K above the entering air the flow through the channel was 48 % low at 2.5 mm,
    with no warning; at the inflow's temperature it is the right flow."""
    _result, summary = solved(channel(t_ref))
    said = [d for d in summary["diagnostics"] if d["code"] == "W-OPEN-REFERENCE"]
    assert bool(said) == warns
    if warns:
        assert said[0]["path"] == "physics.convection.reference_temperature"
        assert 'Write reference_temperature: "293.15 K"' in said[0]["message"]


def heated_from_below(dt, open_side=False):
    """The 20 mm air cube heated from below at 6 mm, its Rayleigh number about 834 per kelvin of dt; with
    ``open_side`` its 'z1' face is open (traction 0) instead of a wall."""
    walls = tuple(s for s in SIDES if not (open_side and s == "z1"))
    return box(20, 20, [("air", 20)], {"air": AIR}, 6.0, walls=walls,
               traction={"z1": ["0 Pa"] * 3} if open_side else None,
               prescribed_temperature=kelvin(bottom=293.15 + dt / 2, top=293.15 - dt / 2))


@pytest.mark.parametrize("dt, open_side, warns", [(2.4, False, False), (7.2, False, True)],
                         ids=["closed-Ra2000", "closed-Ra6000"])
def test_the_rest_warning_takes_the_onset_of_a_closed_box(dt, open_side, warns):
    """A closed cube starts to move near Ra 3393 (its walls hold it), not at the unbounded layer's 1708: at Ra 2000
    its rest state is the answer and is not warned; at 6000 it is. With one face open the layer's 1708 holds."""
    from galerkin import buoyant_flow3d as engine
    result, summary = solved(heated_from_below(dt, open_side))
    said = [d["message"] for d in summary["diagnostics"] if d["code"] == "W-REST-ABOVE-ONSET"]
    assert bool(said) is warns, summary["diagnostics"]
    if warns:
        assert ("closed box 1 times as wide as tall" in said[0]) is (not open_side)
    assert max(a for a, _ in engine.CLOSED_BOX_ONSET) == 4.0


def test_a_uniform_temperature_has_no_balance_or_mesh_change_to_judge():
    """Both held walls at 293.15 K: every heat rate is round-off (the mesh check read "+2.9e277 %"). A range of
    1 mK is not round-off and is judged."""
    tree = box(20, 20, [("air", 20)], {"air": AIR}, 10.0, prescribed_temperature=kelvin(left=293.15, right=293.15))
    tree["results"].pop("mesh_check")
    _result, summary = solved(tree)
    codes = [d["code"] for d in summary["diagnostics"]]
    assert "W-MESH-CHANGE" not in codes and "W-ENERGY-BALANCE" not in codes and "I-MESH-CHECK-OFF" not in codes
    assert summary["mesh_check"]["reason"].startswith("the temperature is uniform to its rounding")
    duct = box(40, 12, [("air", 12)], {"air": AIR}, 8.0, walls=("bottom", "top", "z0", "z1"),
               velocity={"left": ["0.06 m/s", "0 m/s", "0 m/s"]}, traction={"right": ["0 Pa"] * 3},
               prescribed_temperature=kelvin(left=293.15))
    _result, summary = solved(duct)                          # its relative balance read 0.405 of round-off heat
    assert "W-ENERGY-BALANCE" not in warned(summary)
    tree = box(20, 20, [("air", 20)], {"air": AIR}, 16.0, prescribed_temperature=kelvin(left=293.1505, right=293.1495))
    tree["results"].pop("mesh_check")
    _result, summary = solved(tree)
    assert summary["mesh_check"]["checked"] and summary["mesh_check"]["heat_change"] != 0


def test_a_difference_of_one_millikelvin_that_moves_the_heat_is_warned():
    """A 100 mm water cube side-heated by 1 mK at 50 mm (Ra 1.4e4, 2 cells across): the check measures a heat change
    of 4.3 %, above its 2.3 %, so a small but real difference is warned, not floored."""
    water = {"mass_density": "998.2 kg/m^3", "dynamic_viscosity": "1.002e-3 Pa s",
             "specific_heat_capacity": "4182 J/(kg K)", "thermal_conductivity": "0.598 W/(m K)",
             "isobaric_expansion_coefficient": "2.07e-4 1/K", "source": "t"}
    tree = box(100, 100, [("w", 100)], {"w": water}, 50.0,
               prescribed_temperature=kelvin(left=293.1505, right=293.1495))
    tree["results"].pop("mesh_check")
    _result, summary = solved(tree)
    assert "W-MESH-CHANGE" in warned(summary)
    assert summary["mesh_check"]["heat_change"] == pytest.approx(0.0429, abs=5e-3)


def test_a_tall_box_at_rest_below_its_onset_is_not_warned():
    """10 x 20 x 10 mm heated from below at Ra 8300: its onset is near 1.2e4 (the table read log-log between A = 0.5
    and 0.75), so its rest state is the answer."""
    from galerkin import buoyant_flow3d as engine
    dt = 8300 / 834.3
    tree = box(10, 20, [("air", 10)], {"air": AIR}, 10.0,
               prescribed_temperature=kelvin(bottom=293.15 + dt / 2, top=293.15 - dt / 2))
    _result, summary = solved(tree)
    assert "W-REST-ABOVE-ONSET" not in warned(summary)
    assert engine._closed_box_onset(0.5) == pytest.approx(17181.0, rel=1e-12)
    assert engine._closed_box_onset(0.1) == pytest.approx(201250.0, rel=1e-12)
    assert engine._closed_box_onset(10.0) == pytest.approx(1761.0, rel=1e-12)
    assert engine._closed_box_onset(1 / 3) == pytest.approx(72495, rel=1e-3)


@pytest.mark.parametrize("ra, code", [(3500, "I-REST-BETWEEN-ONSETS")])
def test_a_box_of_unequal_widths_at_rest_is_judged_by_its_own_mesh_s_onset(ra, code):
    """30 x 20 x 10 mm heated from below, at 5 mm: between the square boxes of its widths (2674 and 17181) the onset
    measured on its own mesh (about 5400) decides. At Ra 3500 the rest state is stable on this mesh and only noted
    (a rest above that onset is warned: the engine's onset test and the extrapolated case below)."""
    dt = ra / 834.3
    _result, summary = solved(box(30, 20, [("air", 10)], {"air": AIR}, 5.0,
                                  prescribed_temperature=kelvin(bottom=293.15 + dt / 2, top=293.15 - dt / 2)))
    codes = [d["code"] for d in summary["diagnostics"]]
    other = ({"W-REST-ABOVE-ONSET", "I-REST-BETWEEN-ONSETS"} - {code}).pop()
    assert code in codes and other not in codes


def test_a_rest_state_below_conduction_on_a_coarse_mesh_is_warned():
    """40 x 20 x 40 mm at Ra 3115 with 2 elements per height: the spurious flow takes the wall heat 1.7 % below
    conduction, which is mesh error where a rest state exists, so the rest is still recognized and warned."""
    dt = 3115 / 834.3
    _result, summary = solved(box(40, 20, [("air", 40)], {"air": AIR}, 10.0,
                                  prescribed_temperature=kelvin(bottom=293.15 + dt / 2, top=293.15 - dt / 2)))
    assert "W-REST-ABOVE-ONSET" in warned(summary)


@pytest.mark.parametrize("ra, code", [(6340, "W-REST-ABOVE-ONSET"), (4490, "I-REST-BETWEEN-ONSETS")])
def test_a_box_of_unequal_widths_on_a_coarse_mesh_takes_the_extrapolated_onset(ra, code):
    """20 x 20 x 10 mm at 10 mm (fewer than 4 cells along g): the mesh's own onset (about 8100) is high, so it is
    extrapolated with the mesh split into eight. Its onset is 5282 by bisection: Ra 6340 (1.2 times) is warned, and
    without the extrapolation it would only be noted; Ra 4490 (0.85 times) is only noted."""
    dt = ra / 834.3
    _result, summary = solved(box(20, 20, [("air", 10)], {"air": AIR}, 10.0,
                                  prescribed_temperature=kelvin(bottom=293.15 + dt / 2, top=293.15 - dt / 2)))
    found = [(d["code"], d["message"]) for d in summary["diagnostics"] if "REST" in d["code"]]
    assert [c for c, _m in found] == [code] and "split into eight" in found[0][1], found


def test_a_finer_solid_beside_the_fluid_gives_a_mesh_counted_by_its_coarse_bulk():
    """A 26 x 13 x 26 mm air box at 4.3 mm over a 2 mm metal plate meshed at 1 mm: one air region, finer beside the
    plate. The plain mean edge reads about 8 cells along g, above the 4-cell gate, though the bulk has about 3; the
    count weighted by volume reads the bulk. Prepared only, not solved."""
    from galerkin import buoyant_flow3d as bf
    from simcase import buoyant3d as kind

    tree = box(26, 15, [("air", 26)], {"air": AIR, "metal": {"thermal_conductivity": "20 W/(m K)", "source": "test"}},
               4.3, walls=("x0", "x1", "z0", "z1", "y1"), prescribed_temperature=kelvin(y0=294.15, y1=292.15))
    tree["geometry"]["components"]["cube"]["features"].append(
        {"name": "plate", "type": "box", "xmin": 0, "xmax": 26, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 26,
         "material": "metal"})
    tree["mesh"]["controls"] = [{"select": "plate", "element_size": "1 mm"}]
    doc = Document.from_dict(tree)
    doc.validate()
    prepared = kind.prepare(doc)
    fluid = prepared.fluid_mesh
    assert prepared.fluid_regions == ["air"]
    nodes, tets = np.asarray(fluid.nodes), np.asarray(fluid.tets)
    pairs = np.unique(np.sort(tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), axis=1), axis=0)
    edges = np.linalg.norm(nodes[pairs[:, 0]] - nodes[pairs[:, 1]], axis=1)
    height = np.ptp(nodes[:, 1])                          # gravity is along y
    plain, weighted = height / edges.mean(), height / bf._mean_edge(fluid, np.arange(len(tets)))
    assert edges.max() / edges.min() > 10
    assert plain > 1.5 * bf.MESH_ONSET_CELLS and 2 < weighted < bf.MESH_ONSET_CELLS, (plain, weighted)


def test_a_box_heated_from_above_has_no_thermal_layer_warning():
    """A 20 mm air cube held 30 K warmer at its top, at 10 mm: a stable layer (its conduction field falls along g,
    curl-free). The coarse mesh's spurious flow makes its heat 7 % high, and the mesh check says so."""
    _result, summary = solved(box(20, 20, [("air", 20)], {"air": AIR}, 10.0,
                                  prescribed_temperature=kelvin(bottom=278.15, top=308.15)))
    assert "W-THERMAL-LAYER" not in warned(summary)
