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
        "mass_proportional_damping_coefficient": "50 1/s",
        "accept": {"W-P1-LOCKING": "the force is about 6 % above that of elements of half the size, which take 13 times as long"}}},
    "study": {"type": "transient", "time": {"unit": "ms", "values": list(range(21))}},
    "mesh": {"element_size": "2.5 mm"},
}

#: the engine page's copper Taylor bar (32.4 mm long, radius 3.2 mm, 227 m/s onto a rigid wall, bilinear hardening
#: E_T = 100 MPa as H = E E_T / (E - E_T)), as a whole cylinder on a 3.2 mm mesh: a coarse example, not a validation
#: (the judged bar is the engine page's P5)
EXPLICIT_TAYLOR_BAR = {
    "openphysics": "0.3", "name": "Copper Taylor bar against a rigid wall",
    "geometry": {"version": 1, "components": {"bar": {
        "dimension": "3d", "length_unit": "mm",
        "accept": {"W-CURVED-VOLUME": "a quick example: one element across the radius makes the bar 8-sided, with "
                                      "7.5 % less mass than drawn; 2.5 mm elements lose 1.9 % and take about 14 times as long"},
        "domain": {"xmin": -4, "xmax": 4, "ymin": -4, "ymax": 4, "zmin": 0, "zmax": 32.4},
        "background": {"material": None},
        "features": [{"name": "bar", "type": "cylinder", "cx": 0, "cy": 0, "r": 3.2, "zmin": 0, "zmax": 32.4,
                      "material": "copper"}]}}},
    "materials": {"copper": {"youngs_modulus": "117 GPa", "poisson_ratio": 0.35, "mass_density": "8930 kg/m^3",
                             "yield_stress": "400 MPa", "isotropic_hardening_modulus": "100.0855 MPa",
                             "source": "example values (the engine page's Taylor bar copper)"}},
    "physics": {"impact": {
        "type": "mechanics.explicit_dynamics3d",
        "model": {"type": "j2_plasticity", "hardening": "linear"},
        "initial_velocity": {"bar": ["0 m/s", "0 m/s", "-227 m/s"]},
        "contact": {"wall": {"boundary": "z0",
                             "rigid_plane": {"point": ["0 mm", "0 mm", "-0.000001 mm"], "normal": [0, 0, 1]}}},
        "contact_step_limit": 0.25,
        "accept": {"W-EXPLICIT-PLASTIC-SHOCK":
                   "an example on one element across the radius: the engine's default artificial viscosity, "
                   "which a document cannot ask for, changes the largest plastic strain from 1.79 to 1.60 "
                   "(-11 %), the foot radius from 7.38 to 6.91 mm (-6 %) and the length from 21.83 to 21.99 mm "
                   "(+0.7 %); the mesh costs more, with 1.6 mm elements the largest plastic strain is 2.46"}}},
    "study": {"type": "transient", "time": {"unit": "us", "values": [10 * k for k in range(9)]}},
    "mesh": {"element_size": "3.2 mm"},
}
