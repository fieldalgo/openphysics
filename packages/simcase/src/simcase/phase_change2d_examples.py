# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``thermal.phase_change2d`` examples: the two-phase Neumann melting problem on a 1D strip, and a
paraffin slab in an aluminium wall (the region form).

T_m = 273.15 K, the wall held at 283.15 K from t = 0 (sampled 263.15 K at t = 0, the initial temperature, and
283.15 K after), the solid starting at 263.15 K; k_l = c_l = 1, k_s = 2, c_s = 1.5, L = 10 (nondimensional values
in SI units, not a material); X = 4 m, 400 cells, 800 steps to 0.25 s. The similarity solution is its reference
(tests/simcase/test_thermal_phase_change2d.py, D2).
"""

_N, _STEPS, _X = 400, 800, 4.0


def _benchmark(value):
    return {"value": value, "accept": {"W-MAGNITUDE": "nondimensional benchmark values"}}


PHASE_CHANGE_NEUMANN_STRIP = {
    "openphysics": "0.3", "name": "Melting of a strip, Neumann's solution",
    "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": _X, "ymin": 0, "ymax": _X / _N}},
    "materials": {"pcm": {"source": "the two-phase Neumann problem's nondimensional values (not a material)",
                          "phase_change": {
                              "solid": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": _benchmark("1.5 J/(m^3 K)")},
                              "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": _benchmark("1 J/(m^3 K)")},
                              "volumetric_latent_heat": _benchmark("10 J/m^3"), "melting_temperature": "273.15 K"}}},
    "physics": {"pc": {"type": "thermal.phase_change2d", "material": "pcm", "initial_temperature": "263.15 K",
                       "prescribed_temperature": {"left": {"unit": "K", "values": [263.15] + [283.15] * _STEPS}}}},
    "mesh": {"subdivision_count": [_N, 1]},
    "study": {"type": "transient", "time": {"unit": "s", "values": [0.25 * i / _STEPS for i in range(_STEPS + 1)]}},
    "results": {"save_fields": True, "plots": False}}

# -- the region form --------------------------------------------------------------------------------------------

_REGION_STEPS, _REGION_END = 240, 600.0


def paraffin_in_aluminium(unit_set="si", *, steps=_REGION_STEPS, t_end=_REGION_END, flux=2000.0):
    """A paraffin slab (20 mm by 6 mm, mushy from 300 K to 302 K) inside a 30 mm by 10 mm aluminium wall, from 295 K,
    heated by a constant flux on the left side; the right, top and bottom are insulated. Illustrative values, not
    measured data. ``unit_set="mm_degC_MJ"`` writes the same document in mm, degC, ms, W/(cm K) and MJ."""
    times = [t_end * i / steps for i in range(steps + 1)]
    if unit_set == "si":
        lengths, element = ("m", {"xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.01},
                            {"x": 0.005, "y": 0.002, "w": 0.02, "h": 0.006}), "0.001 m"
        wall = {"thermal_conductivity": "200 W/(m K)", "volumetric_heat_capacity": "2.4e6 J/(m^3 K)"}
        solid = {"thermal_conductivity": "0.24 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"}
        liquid = {"thermal_conductivity": "0.15 W/(m K)", "volumetric_heat_capacity": "1.9e6 J/(m^3 K)"}
        melt = {"volumetric_latent_heat": "1.9e8 J/m^3", "solidus_temperature": "300 K",
                "liquidus_temperature": "302 K"}
        start, heat, study = "295 K", f"{flux!r} W/m^2", {"unit": "s", "values": times}
    else:
        lengths, element = ("mm", {"xmin": 0, "xmax": 30, "ymin": 0, "ymax": 10},
                            {"x": 5, "y": 2, "w": 20, "h": 6}), "1 mm"
        wall = {"thermal_conductivity": "2 W/(cm K)", "volumetric_heat_capacity": "2.4 MJ/(m^3 K)"}
        solid = {"thermal_conductivity": "0.0024 W/(cm K)", "volumetric_heat_capacity": "1.8 MJ/(m^3 K)"}
        liquid = {"thermal_conductivity": "0.0015 W/(cm K)", "volumetric_heat_capacity": "1.9 MJ/(m^3 K)"}
        melt = {"volumetric_latent_heat": "190 MJ/m^3", "solidus_temperature": "26.85 degC",
                "liquidus_temperature": "28.85 degC"}
        start, heat = "21.85 degC", f"{flux / 1e4!r} W/cm^2"
        study = {"unit": "ms", "values": [1000 * t for t in times]}
    unit, domain, slab = lengths
    return {
        "openphysics": "0.3", "name": "Paraffin melting in an aluminium wall",
        "geometry": {"version": 1, "components": {"wall": {
            "dimension": "2d", "length_unit": unit, "depth": None, "domain": domain,
            "background": {"material": "aluminium"},
            "features": [{"name": "paraffin", "type": "rect", **slab, "material": "paraffin"}]}}},
        "materials": {
            "aluminium": {**wall, "source": "illustrative values for an aluminium alloy (not measured data)"},
            "paraffin": {"source": "illustrative values for a paraffin wax (not measured data)",
                         "phase_change": {"solid": solid, "liquid": liquid, **melt}}},
        "physics": {"pc": {"type": "thermal.phase_change2d", "initial_temperature": start,
                           "inward_heat_flux": {"left": heat}}},
        "mesh": {"element_size": element},
        "study": {"type": "transient", "time": study},
        "results": {"save_fields": True, "plots": False}}


PHASE_CHANGE_PARAFFIN_IN_ALUMINIUM = paraffin_in_aluminium()
