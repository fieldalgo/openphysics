# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.conjugate2d / conjugate3d results that lead on to thermal stress (checks registered 2026-12-24 before the
code was written).

- G1: the summary's interface heat-transfer coefficients satisfy h A (T_w - T_ref) = Q within 1e-12, both
  references, 2D and 3D; the 3D interface area and heat rate of the block are exact.
- G2: a laminar channel heated through a thin strip after an insulated entry of 5 D_h (Pe 100, Re 14), against an
  independent finite-difference solution of the same problem (written outside galerkin and simcase; full elliptic
  energy equation, the strip a thin fin): Nu_Dh = h D_h / k within 2 % of it, against the bulk mean and the inlet.
  The flux limit (k_s t_s / (k_f D_h) = 0.01, heated 100 D_h): its local Nu at the end is 5.384 (Shah & London, one
  wall at uniform flux, the other insulated: 5.385), and the length mean against the bulk mean, 5.4292, is also
  asserted within 5 % of 5.385. The isothermal limit (1e5, heated 20 D_h): local 4.867 (isothermal wall: 4.861); the
  length mean against the arithmetic bulk mean is 3.8674.
- G3: the solid part of a conjugate 3D run and its temperature go to galerkin.thermoelasticity3d: the sub-mesh
  nodes and temperatures equal the parent's bit for bit; a uniform rise on rollers gives no stress.
- G4: a 2D feature side (water.left) through a selection; the refusal of the bare name points to that form.
- G5: temperature_beyond_given: the held-out cases fixed before the measurement, HW (P1, no stabilization, inflow
  x 20: warns) and HN (the G2 flux-limit channel: does not); a sink is not judged.
"""
import copy

import numpy as np
import pytest
import simcase
from simcase.conjugate_examples import (
    CONJUGATE_HEAT_BLOCK_DUCT3D,
    CONJUGATE_HEAT_CHIP_CHANNEL,
)
from simcase.diagnostics import DocumentError

K, RHO_C, Q, DH, T_S_MM, L0_MM, H_MM = 0.6, 4.18e6, 1000.0, 2e-3, 0.2, 10.0, 1.0
U = 100 * (K / RHO_C) / DH
FD = {"flux_limit": {"bulk_mean": 5.429212966577290, "inlet": 0.8444599665311183},       # fd_reference, 31500 x 40
      "isothermal_limit": {"bulk_mean": 3.8674093608519384, "inlet": 2.180687280507131}}   # 7500 x 40
CASES = {"flux_limit": (100 * DH * 1e3, 0.01 * K * DH / (T_S_MM * 1e-3)),
         "isothermal_limit": (20 * DH * 1e3, 1e5 * K * DH / (T_S_MM * 1e-3))}


def channel(heated_mm, k_strip):
    total = L0_MM + heated_mm
    return {"openphysics": "0.3", "name": "heated channel",
            "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": total, "ymin": -T_S_MM, "ymax": H_MM},
                "background": {"material": "insulator"},
                "features": [{"name": "water", "type": "rect", "x": 0, "y": 0, "w": total, "h": H_MM,
                              "material": "water"},
                             {"name": "strip", "type": "rect", "x": L0_MM, "y": -T_S_MM, "w": heated_mm, "h": T_S_MM,
                              "material": "strip"}],
                "selections": {"inlet": {"boundary": "water.left"}, "outlet": {"boundary": "water.right"},
                               "lid": {"boundary": "water.top"}, "heated": {"boundary": "strip.bottom"}}}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": f"{K} W/(m K)",
                                    "volumetric_heat_capacity": f"{RHO_C} J/(m^3 K)", "source": "test"},
                          "strip": {"thermal_conductivity": f"{k_strip} W/(m K)", "source": "test"},
                          "insulator": {"thermal_conductivity": "1e-6 W/(m K)", "source": "test"}},
            "physics": {"cooling": {"type": "thermal.conjugate2d",
                                    "flow": {"model": "flow.navier_stokes2d",
                                             "prescribed_velocity": {"lid": ["0 m/s", "0 m/s"],
                                                                     "inlet": [f"{U} m/s", "0 m/s"]},
                                             "traction": {"outlet": ["0 Pa", "0 Pa"]}},
                                    "prescribed_temperature": {"inlet": "300 K"},
                                    "inward_heat_flux": {"heated": f"{Q} W/m^2"},
                                    "element_order": 2, "stabilization": "supg"}},
            "mesh": {"element_size": "0.2 mm"}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def run(doc):
    return simcase.run(simcase.Document(doc), verbose=False)


@pytest.fixture(scope="module")
def flux_channel():
    return run(channel(*CASES["flux_limit"]))                                     # 13 to 20 s: slow tests only


@pytest.fixture(scope="module")
def isothermal_channel():
    return run(channel(*CASES["isothermal_limit"]))


@pytest.fixture(scope="module")
def duct3d():
    d = copy.deepcopy(CONJUGATE_HEAT_BLOCK_DUCT3D)
    d["mesh"]["element_size"] = "1 mm"
    d["physics"]["cooling"]["element_order"] = 1
    d["results"]["save_fields"] = False
    return run(d)


def _identity(summary, rate_key, measure_key):
    for i in summary["interface_by_solid"].values():
        for ref in ("inlet", "bulk_mean"):
            h = i[f"heat_transfer_coefficient_against_{ref}"]["value"]
            if h is None:
                assert ref in i["heat_transfer_coefficient_note"]
                continue
            lhs = h * i[measure_key]["value"] * (i["mean_wall_temperature"]["value"]
                                                 - i["reference_temperatures"][ref]["value"])
            assert lhs == pytest.approx(i[rate_key]["value"], rel=1e-12)


def test_g1_identity_2d():
    s = run(copy.deepcopy(CONJUGATE_HEAT_CHIP_CHANNEL)).summary()
    assert set(s["interface_by_solid"]) == {"chip"}
    _identity(s, "heat_rate_per_depth", "length_per_depth")
    assert s["interface_by_solid"]["chip"]["length_per_depth"]["value"] == pytest.approx(5e-3, rel=1e-12)  # 1+3+1 mm


def test_g1_identity_3d_area_and_rate(duct3d):
    s = duct3d.summary()
    i = s["interface_by_solid"]["block"]
    _identity(s, "heat_rate", "area")
    assert i["area"]["value"] == pytest.approx(6.4e-6, rel=1e-12)                    # 2 x 2 top, 2 x (2 x 0.6) sides
    assert i["heat_rate"]["value"] == pytest.approx(1e8 * 2.4e-9, rel=1e-9)            # all the block's source
    assert "length" in s["heat_transfer_coefficient_definition"]


@pytest.mark.parametrize("case", [pytest.param("flux_limit", marks=pytest.mark.slow), "isothermal_limit"])
def test_g2_channel_against_the_independent_solution(request, case, record_property):
    result = request.getfixturevalue("flux_channel" if case == "flux_limit" else "isothermal_channel")
    i = result.summary()["interface_by_solid"]["strip"]
    for ref, expected in FD[case].items():
        nu = i[f"heat_transfer_coefficient_against_{ref}"]["value"] * DH / K
        record_property(f"Nu_{ref}", nu)
        assert nu == pytest.approx(expected, rel=0.02)
    if case == "flux_limit":
        nu = i["heat_transfer_coefficient_against_bulk_mean"]["value"] * DH / K
        assert nu == pytest.approx(5.385, rel=0.05)


def test_g2_no_backflow_warning_for_a_selection_of_held_edges(isothermal_channel):
    # the side tag 'left' and the selection 'inlet' hold the same fluid edges
    assert "W-BACKFLOW-TEMPERATURE" not in isothermal_channel.summary()["warnings"]


def test_g2_an_insulating_solid_has_a_coefficient_near_zero(isothermal_channel):
    by = isothermal_channel.summary()["interface_by_solid"]
    insulator = by["background"]["heat_transfer_coefficient_against_inlet"]["value"]   # under the entry, k 1e-6
    strip = by["strip"]["heat_transfer_coefficient_against_inlet"]["value"]
    assert abs(insulator) < 1e-2 * strip


def test_g3_solid_part_to_thermal_stress(duct3d):
    from galerkin.conjugate_heat3d import region_submesh_3d
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    mesh = duct3d.mesh
    block = list(mesh.region_names).index("block")
    kept = np.unique(np.asarray(mesh.tets)[np.asarray(mesh.regions) == block])
    solid = region_submesh_3d(mesh, ["block"])
    np.testing.assert_array_equal(solid.nodes, np.asarray(mesh.nodes)[kept])
    temperature = np.asarray(duct3d.heat.temperature)[kept]
    assert temperature.min() > 300.0
    nodes = np.asarray(solid.nodes)
    low = np.flatnonzero(np.isclose(nodes[:, 2], nodes[:, 2].min()))
    corner = low[np.argmin(nodes[low, 0] + nodes[low, 1])]
    rollers = {(int(n), 2): 0.0 for n in low}
    rollers.update({(int(corner), 0): 0.0, (int(corner), 1): 0.0})
    edge = low[np.argmax(nodes[low, 0] - nodes[low, 1])]
    rollers[(int(edge), 1)] = 0.0
    kw = {"stress_free_temperature": 300.0, "linear_expansion_coefficient": 17e-6, "youngs_modulus": 110e9,
          "poisson_ratio": 0.34, "prescribed_displacement": rollers}
    hot = solve_thermoelasticity_3d(solid, temperature=temperature, **kw)
    assert np.isfinite(hot.stress).all() and np.abs(hot.stress).max() > 0
    uniform = solve_thermoelasticity_3d(solid, temperature=np.full(len(nodes), 320.0), **kw)
    assert np.abs(uniform.stress).max() <= 1e-6 * 110e9 * 17e-6 * 20


def test_g4_feature_side_through_a_selection():
    d = copy.deepcopy(CONJUGATE_HEAT_CHIP_CHANNEL)
    d["physics"]["cooling"]["inward_heat_flux"] = {"chip.left": "0 W/m^2"}
    with pytest.raises(DocumentError, match=r"chip\.left: no side, boundary tag or selection of that name.*selection"):
        run(d)
    d = copy.deepcopy(CONJUGATE_HEAT_CHIP_CHANNEL)
    d["geometry"]["components"]["channel"]["selections"] = {"entry": {"boundary": "domain.left"}}
    c = d["physics"]["cooling"]                  # one name for the inlet's velocity and temperature
    c["flow"]["prescribed_velocity"]["entry"] = c["flow"]["prescribed_velocity"].pop("left")
    c["prescribed_temperature"] = {"entry": "300 K"}
    s = run(d).summary()
    reference = run(copy.deepcopy(CONJUGATE_HEAT_CHIP_CHANNEL)).summary()
    assert s["temperature_by_region"]["chip"]["maximum"]["value"] == pytest.approx(
        reference["temperature_by_region"]["chip"]["maximum"]["value"], rel=1e-12)


def _hw():
    d = copy.deepcopy(CONJUGATE_HEAT_CHIP_CHANNEL)
    c = d["physics"]["cooling"]
    c["element_order"], c["stabilization"] = 1, "none"
    c["flow"]["prescribed_velocity"]["left"] = ["100 mm/s", "0 m/s"]
    return d


def test_g5_held_out_warns():
    hw = run(_hw()).summary()
    b = hw["temperature_beyond_given"]["below_coldest"]
    assert b["judged"] and b["warned"] and b["share_of_range"] > 0.01
    assert "W-TEMPERATURE-OUTSIDE-DATA" in hw["warnings"]


@pytest.mark.slow
def test_g5_held_out_does_not_warn(flux_channel):
    hn = flux_channel.summary()
    b = hn["temperature_beyond_given"]["below_coldest"]
    assert b["judged"] and not b["warned"] and b["share_of_range"] < 1e-6
    assert "W-TEMPERATURE-OUTSIDE-DATA" not in hn["warnings"]
    assert not hn["temperature_beyond_given"]["above_hottest"]["judged"]


def test_g5_a_sink_is_not_judged():
    d = copy.deepcopy(CONJUGATE_HEAT_CHIP_CHANNEL)
    d["physics"]["cooling"]["heat_source_density"] = {"chip": "-1e7 W/m^3"}
    b = run(d).summary()["temperature_beyond_given"]["below_coldest"]
    assert not b["judged"] and "removes heat" in b["reason"]


def test_g1_no_coefficient_when_the_flow_enters_at_two_temperatures():
    # review finding CA1: the cup of all entering flow mixes the inlets; the chip's h would follow the second one
    d = copy.deepcopy(CONJUGATE_HEAT_CHIP_CHANNEL)
    c = d["physics"]["cooling"]
    flow = c["flow"]
    del flow["prescribed_velocity"]["top"]
    flow["prescribed_velocity"]["right"] = ["-1 mm/s", "0 m/s"]                 # a second inlet, at 310 K
    flow["traction"] = {"top": ["0 Pa", "0 Pa"]}                                   # both leave through the top
    c["prescribed_temperature"] = {"left": "300 K", "right": "310 K"}
    i = run(d).summary()["interface_by_solid"]["chip"]
    for ref in ("inlet", "bulk_mean"):
        assert i[f"heat_transfer_coefficient_against_{ref}"]["value"] is None
        assert "enters at 300 K to 310 K" in i["heat_transfer_coefficient_note"][ref]


@pytest.mark.parametrize("dimension", [2, 3])
def test_g1_one_inlet_beside_a_solid_gives_a_coefficient(dimension):
    # review finding CA5: the inlet's points on the plate are free, so the solution there is not the inlet's
    # temperature; the entering range and the inlet cup take the written 300 K
    from test_conjugate_heat_inlet_edges import SIDE, channel
    name = "entry" if dimension == 2 else SIDE
    s = run(channel(dimension, name, {name: "300 K"}, "0.5 mm" if dimension == 2 else "1 mm")).summary()
    (i,) = s["interface_by_solid"].values()
    assert i["reference_temperatures"]["inlet"]["value"] == pytest.approx(300.0, rel=1e-12)
    for ref in ("inlet", "bulk_mean"):
        assert i[f"heat_transfer_coefficient_against_{ref}"]["value"] > 0
