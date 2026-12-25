# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped example of ``thermal.low_mach_buoyant2d`` (``examples/simcase/low_mach_hot_wall_gap.json``).

A sealed air gap of 20 mm between a 500 K wall and a glass pane 3 mm thick held at 300 K outside, 40 mm tall. The air was sealed
at 20 C and 1 atm; its density varies by a factor of 1.7 across the gap, far outside the Boussinesq range, and the summary gives
the pressure it reaches. Radiation between the walls is not in the result; the run says how large it can be."""

LOW_MACH_HOT_WALL_GAP = {
    "openphysics": "0.3",
    "name": "Sealed air gap beside a hot wall: 500 K to 300 K (natural convection of an ideal gas)",
    "geometry": {"version": 1, "components": {"gap": {
        "dimension": "2d", "length_unit": "mm", "depth": "1 m",
        "domain": {"xmin": 0, "xmax": 23, "ymin": 0, "ymax": 40},
        "background": {"material": "air"},
        "features": [{"name": "pane", "type": "rect", "x": 20, "y": 0, "w": 3, "h": 40, "material": "glass"}]}}},
    "materials": {
        "air": {"dynamic_viscosity": "physmat:dry_air_vs_temperature",
                "specific_gas_constant": "287 J/(kg K)", "specific_heat_capacity": "1013 J/(kg K)", "prandtl_number": 0.7,
                "source": "viscosity: physmat dry air at 1 atm, at the solved temperature; gas constant, specific heat near 400 K "
                          "and Prandtl number: document values"},
        "glass": {"thermal_conductivity": "1.4 W/(m K)", "source": "document value"}},
    "physics": {"convection": {
        "type": "thermal.low_mach_buoyant2d",
        "fill_absolute_pressure": "1 atm", "fill_temperature": "20 degC",
        "gravitational_acceleration": ["0 m/s^2", "-9.80665 m/s^2"],
        "flow": {"prescribed_velocity": {t: ["0 m/s", "0 m/s"] for t in ("left", "bottom", "top")}},
        "prescribed_temperature": {"left": "500 K", "right": "300 K"}}},
    "mesh": {"element_size": "1.8 mm"},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}
