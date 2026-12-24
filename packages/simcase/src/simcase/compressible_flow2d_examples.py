# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``flow.compressible2d`` examples (``examples/simcase/compressible_*.json``), as ``simcase.examples``
lists them."""

#: M = 2 air (p 100 kPa, T 300 K) onto a 10 deg wedge that starts at x = 0.1 m, in a 0.8 m x 1 m domain, marched to
#: 3.456 ms (1.2 L/c): the oblique shock of the engine page's W1 in SI (exact beta = 39.31 deg, p2/p1 = 1.7066)
COMPRESSIBLE_WEDGE_OBLIQUE_SHOCK = {
    "openphysics": "0.3",
    "name": "Mach 2 air onto a 10 degree wedge (oblique shock)",
    "geometry": {"version": 1, "components": {"duct": {
        "dimension": "2d", "length_unit": "m", "depth": None,
        "domain": {"xmin": 0, "xmax": 0.8, "ymin": 0, "ymax": 1},
        "background": {"material": "air"},
        # the wedge is a void: its border is the boundary outer; 0.123429 m = 0.7 m x tan(10 deg)
        "features": [{"name": "wedge", "type": "polygon", "points": [[0.1, 0], [0.8, 0], [0.8, 0.123429]],
                      "material": None}]}}},
    "materials": {"air": {"heat_capacity_ratio": 1.4, "specific_gas_constant": "287.05 J/(kg K)",
                          "source": "calorically perfect air"}},
    "physics": {"gas": {
        "type": "flow.compressible2d",
        "initial": {"mass_density": "1.1614 kg/m^3", "velocity": ["694.4 m/s", "0 m/s"], "pressure": "100 kPa"},
        "supersonic_inflow": {
            "left": {"mass_density": "1.1614 kg/m^3", "prescribed_velocity": ["694.4 m/s", "0 m/s"],
                     "pressure": "100 kPa"},
            "top": {"mass_density": "1.1614 kg/m^3", "prescribed_velocity": ["694.4 m/s", "0 m/s"],
                    "pressure": "100 kPa"}},
        "supersonic_outflow": ["right"],
        "slip_wall": ["bottom", "outer"],
        "end_time": "3.456 ms",
        "accept": {"W-NOT-STEADY": "a short demonstration run (3.6 acoustic transits): the oblique shock is in place, "
                                   "and its steadiness is not judged"}}},
    "mesh": {"element_size": "25 mm"},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}
