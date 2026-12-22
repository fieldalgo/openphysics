# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Examples of ``mechanics.explicit_dynamics3d`` (``simcase.mechanics_explicit3d``); each is also
``examples/simcase/<name>.json``. Material numbers are example inputs, not a library."""

#: a free 1 m steel bar thrown at 1 m/s against a rigid wall (the elastic impact: contact for 2 L/c, rebound at 1 m/s)
EXPLICIT_BAR_IMPACT = {
    "openphysics": "0.3", "name": "Steel bar thrown against a rigid wall",
    "geometry": {"version": 1, "components": {"bar": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 50},
        "background": {"material": None},
        "features": [{"name": "bar", "type": "layers", "z0": 0,
                      "layers": [{"name": "steel", "thickness": 50, "material": "steel"}]}]}}},
    "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.0, "mass_density": "7800 kg/m^3",
                            "source": "example values (steel)"}},
    "physics": {"impact": {
        "type": "mechanics.explicit_dynamics3d",
        "initial_velocity": {"steel": ["-1 m/s", "0 m/s", "0 m/s"]},
        "contact": {"wall": {"boundary": "left",
                             "rigid_plane": {"point": ["-0.001 mm", "0 mm", "0 mm"], "normal": [1, 0, 0]}}}}},
    "study": {"type": "transient", "time": {"unit": "ms", "values": [round(k * 0.005, 3) for k in range(121)]}},
    "mesh": {"element_size": "25 mm"},
}

#: a rigid sphere pressed 2 mm into a rubber block held on its base, with Coulomb friction
EXPLICIT_SPHERE_INDENTATION = {
    "openphysics": "0.3", "name": "Rigid sphere pressed into a rubber block",
    "geometry": {"version": 1, "components": {"block": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 10},
        "background": {"material": None},
        "features": [{"name": "block", "type": "layers", "z0": 0,
                      "layers": [{"name": "rubber", "thickness": 10, "material": "rubber"}]}]}}},
    "materials": {"rubber": {"youngs_modulus": "1 MPa", "poisson_ratio": 0.3, "mass_density": "1100 kg/m^3",
                             "source": "example values (a soft rubber)"}},
    "physics": {"indent": {
        "type": "mechanics.explicit_dynamics3d",
        "supports": {"z0": "fixed"},
        "contact": {"ball": {"boundary": "z1", "friction_coefficient": 0.3,
                             "rigid_sphere": {"center": ["10 mm", "10 mm", "20.5 mm"], "radius": "10 mm"},
                             "displacement": {"value": ["0 mm", "0 mm", "-2.5 mm"],
                                              "factor": {"waveform": "table",
                                                         "time": {"unit": "ms", "values": [0, 20]},
                                                         "values": {"values": [0, 1]}}}}},
        "mass_proportional_damping_coefficient": "50 1/s"}},
    "study": {"type": "transient", "time": {"unit": "ms", "values": list(range(21))}},
    "mesh": {"element_size": "2.5 mm"},
}
