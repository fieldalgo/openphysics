# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``thermal.phase_change2d`` example: the two-phase Neumann melting problem on a 1D strip.

T_m = 273.15 K, the wall held at 283.15 K from t = 0 (sampled 263.15 K at t = 0, the initial temperature, and
283.15 K after), the solid starting at 263.15 K; k_l = c_l = 1, k_s = 2, c_s = 1.5, L = 10 (nondimensional values
in SI units, not a material); X = 4 m, 400 cells, 800 steps to 0.25 s. The similarity solution is its reference
(tests/simcase/test_thermal_phase_change2d.py, D2).
"""

_N, _STEPS, _X = 400, 800, 4.0

PHASE_CHANGE_NEUMANN_STRIP = {
    "openphysics": "0.3", "name": "neumann_strip",
    "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": _X, "ymin": 0, "ymax": _X / _N}},
    "materials": {"pcm": {"source": "the two-phase Neumann problem's nondimensional values (not a material)",
                          "phase_change": {
                              "solid": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1.5 J/(m^3 K)"},
                              "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1 J/(m^3 K)"},
                              "volumetric_latent_heat": "10 J/m^3", "melting_temperature": "273.15 K"}}},
    "physics": {"pc": {"type": "thermal.phase_change2d", "material": "pcm", "initial_temperature": "263.15 K",
                       "prescribed_temperature": {"left": {"unit": "K", "values": [263.15] + [283.15] * _STEPS}}}},
    "mesh": {"subdivision_count": [_N, 1]},
    "study": {"type": "transient", "time": {"unit": "s", "values": [0.25 * i / _STEPS for i in range(_STEPS + 1)]}},
    "results": {"save_fields": True, "plots": False}}
