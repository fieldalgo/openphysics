# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Example documents of the axisymmetric EM kinds (``em.eddy_current_axisymmetric``, ``em.tm0_axisymmetric``)."""

# A one-turn winding (2 to 2.2 mm) around a copper rod of radius 1 mm, 0.5 mm of an infinitely long
# solenoid (natural top and bottom): the impedance against refsol.eddy_current_axisymmetric's
# coil_on_cylinder_impedance (docs/packages/simcase/em_axisymmetric.md).
COIL_CYLINDER_IMPEDANCE = {
    "openphysics": "0.3", "name": "Coil around a copper rod",
    "geometry": {"version": 1, "components": {"rod_and_coil": {
        "dimension": "axisymmetric", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 0.5},
        "background": {"material": "air"},
        "features": [{"name": "rod", "type": "rect", "x": 0, "y": 0, "w": 1, "h": 0.5, "material": "copper"},
                     {"name": "winding", "type": "rect", "x": 2, "y": 0, "w": 0.2, "h": 0.5, "material": "wire"}]}}},
    "materials": {"air": {}, "copper": {"electrical_conductivity": "58 MS/m"}, "wire": {}},
    "physics": {"coil": {"type": "em.eddy_current_axisymmetric", "frequency": {"unit": "kHz", "values": [0, 1, 10, 100]},
                         "coils": {"winding": {"region": "winding", "turn_count": 1}}}},
    "mesh": {"element_size": "0.1 mm", "minimum_angle": "28 deg",
             "controls": [{"select": "rod", "element_size": "0.025 mm"}]},
}

# A coaxial line (0.2 to 0.5 mm, 10 mm long) with a 3 mm section of eps_r 4: the ports are its two ends,
# the conductors its inner and outer sides (refsol.axisymmetric_tm0.coax_cascade gives S).
TM0_COAX_SLAB = {
    "openphysics": "0.3", "name": "Coaxial line with a dielectric section",
    "geometry": {"version": 1, "components": {"coax": {
        "dimension": "axisymmetric", "length_unit": "mm",
        "domain": {"xmin": 0.2, "xmax": 0.5, "ymin": 0, "ymax": 10},
        "background": {"material": "air"},
        "features": [{"name": "section", "type": "rect", "x": 0.2, "y": 3.5, "w": 0.3, "h": 3,
                      "material": "dielectric"}]}}},
    "materials": {"air": {}, "dielectric": {"relative_permittivity": 4}},
    "physics": {"line": {"type": "em.tm0_axisymmetric", "frequency": {"unit": "GHz", "values": [10, 20, 30]},
                         "ports": ["bottom", "top"]}},
    "mesh": {"element_size": "0.05 mm", "minimum_angle": "28 deg"},
    "results": {"save_fields": False},
}
