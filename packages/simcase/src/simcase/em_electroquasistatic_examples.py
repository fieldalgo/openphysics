# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Supplied ``em.transient_electroquasistatic2d`` and ``em.electroquasistatic2d`` documents (the JSON files of
``examples/simcase``)."""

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
