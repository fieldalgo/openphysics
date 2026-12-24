# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Supplied electroquasistatics documents, 2D and 3D (the JSON files of ``examples/simcase``)."""

import copy

#: two leaky layers under a voltage step (Maxwell-Wagner): the capacitive divider turns into the resistive one with a
#: relaxation time of 18.9 ms, and charge gathers where the layers meet
CHARGING_TWO_LAYER_INSULATION = {
    "openphysics": "0.3", "name": "Charge gathering between two insulation layers after a voltage step",
    "geometry": {"version": 1, "components": {"insulation": {
        "dimension": "2d", "length_unit": "mm", "depth": "100 mm",
        "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2}, "background": {"material": "oil"},
        "features": [{"name": "board", "type": "rect", "x": 0, "y": 0, "w": 4, "h": 1, "material": "pressboard"}]}}},
    "materials": {
        "oil": {"relative_permittivity": 2.2, "electrical_conductivity": "3e-9 S/m", "source": "document value"},
        "pressboard": {"relative_permittivity": 4.4, "electrical_conductivity": "1e-10 S/m", "source": "document value"}},
    "physics": {"field": {"type": "em.transient_electroquasistatic2d",
                          "prescribed_electric_potential": {"bottom": "0 V", "top": "1 kV"}}},
    "mesh": {"element_size": "0.25 mm"},
    "study": {"type": "transient", "time": {"unit": "ms", "values": [0, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 25, 30, 35, 40, 50, 60, 70,
                                                                 80, 90, 100, 110, 120]}},
    "results": {"save_fields": True, "plots": False},
}

#: a glass bead of weak conductivity in an insulating liquid between plates, from 50 Hz to 1 MHz
LOSSY_BEAD_AXISYMMETRIC = {
    "openphysics": "0.3", "name": "Impedance of a cell with a conducting bead in an insulating liquid",
    "geometry": {"version": 1, "components": {"cell": {
        "dimension": "axisymmetric", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 4, "ymin": -3, "ymax": 3}, "background": {"material": "liquid"},
        "features": [{"name": "bead", "type": "circle", "cx": 0, "cy": 0, "r": 1.5, "material": "bead"}]}}},
    "materials": {
        "liquid": {"relative_permittivity": 2.5, "source": "document value"},
        "bead": {"relative_permittivity": 6, "electrical_conductivity": "1e-6 S/m", "source": "document value"}},
    "physics": {"field": {"type": "em.electroquasistatic2d",
                          "frequency": {"unit": "Hz", "values": [50, 1000, 10000, 100000, 1000000]},
                          "prescribed_electric_potential": {"top": "1 V", "bottom": "0 V"},
                          "admittance_matrix": {"ground": ["bottom"]}}},
    "mesh": {"element_size": "0.3 mm"},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False},
}

#: the two layers of the 2D example as a plate, 4 x 4 mm: the same relaxation in totals
CHARGING_LAYERED_PLATE3D = {
    "openphysics": "0.3", "name": "Charge gathering in a two-layer insulating plate after a voltage step (3D)",
    "geometry": {"version": 1, "components": {"plate": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 2}, "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": "board", "thickness": 1, "material": "pressboard"},
            {"name": "oil", "thickness": 1, "material": "oil"}]}]}}},
    "materials": copy.deepcopy(CHARGING_TWO_LAYER_INSULATION["materials"]),
    "physics": {"field": {"type": "em.transient_electroquasistatic3d",
                          "prescribed_electric_potential": {"z0": "0 V", "z1": "1 kV"}}},
    "mesh": {"element_size": "0.5 mm"},
    "study": copy.deepcopy(CHARGING_TWO_LAYER_INSULATION["study"]),
    "results": {"save_fields": True, "plots": False},
}

#: two round electrodes in a weakly conducting liquid between grounded plates: conductances and capacitances at two frequencies
ELECTRODE_PAIR3D = {
    "openphysics": "0.3", "name": "Conductance and capacitance of two electrodes between grounded plates (3D)",
    "geometry": {"version": 1, "components": {"cell": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": -6, "xmax": 6, "ymin": -4, "ymax": 4, "zmin": -4, "zmax": 4}, "background": {"material": "liquid"},
        "features": [{"name": "near_west", "type": "box", "xmin": -3.7, "xmax": -1.3, "ymin": -1.2, "ymax": 1.2,
                      "zmin": -1.2, "zmax": 1.2, "material": "liquid", "element_size": "0.2 mm"},
                     {"name": "near_east", "type": "box", "xmin": 1.3, "xmax": 3.7, "ymin": -1.2, "ymax": 1.2,
                      "zmin": -1.2, "zmax": 1.2, "material": "liquid", "element_size": "0.2 mm"},
                     {"name": "west_electrode", "type": "sphere", "cx": -2.5, "cy": 0, "cz": 0, "r": 1, "material": None},
                     {"name": "east_electrode", "type": "sphere", "cx": 2.5, "cy": 0, "cz": 0, "r": 1, "material": None}]}}},
    "materials": {"liquid": {"relative_permittivity": 80, "electrical_conductivity": "0.01 S/m",
                             "source": "document value (dilute salt water)"}},
    "physics": {"field": {"type": "em.electroquasistatic3d", "frequency": {"unit": "Hz", "values": [1000, 1000000]},
                          "prescribed_electric_potential": {"west_electrode": "1 V", "east_electrode": "-1 V",
                                                          "z0": "0 V", "z1": "0 V"},
                          "admittance_matrix": {"ground": ["z0", "z1"]}}},
    "mesh": {"element_size": "1 mm"},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False},
}
