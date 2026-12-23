# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Examples of ``semiconductor.steady2d`` (``simcase.semiconductor2d``); each is also
``examples/simcase/<name>.json``. Material numbers are example inputs, not a library."""

SILICON = {"relative_permittivity": 11.7, "intrinsic_carrier_concentration": "1e10 1/cm^3",
           "electron_mobility": "1400 cm^2/(V s)", "hole_mobility": "450 cm^2/(V s)",
           "electron_lifetime": "1 us", "hole_lifetime": "1 us", "source": "example values (silicon near 300 K)"}

#: an abrupt silicon pn diode, 2 um long, and its current-voltage points
SEMICONDUCTOR_PN_DIODE = {
    "openphysics": "0.3", "name": "Abrupt silicon pn diode",
    "geometry": {"version": 1, "components": {"diode": {
        "dimension": "2d", "length_unit": "um", "depth": None,
        "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 0.1},
        "background": {"material": "si"},
        "features": [{"name": "n_side", "type": "rect", "x": 1, "y": 0, "w": 1, "h": 0.1, "material": "si"}]}}},
    "materials": {"si": dict(SILICON)},
    "physics": {"diode": {
        "type": "semiconductor.steady2d", "temperature": "300 K", "statistics": "boltzmann",
        "recombination": ["srh"],
        "doping": {"background": {"donor_concentration": "0 1/cm^3", "acceptor_concentration": "1e16 1/cm^3"},
                   "n_side": {"donor_concentration": "1e16 1/cm^3", "acceptor_concentration": "0 1/cm^3"}},
        "contacts": {"anode": {"type": "ohmic", "boundary": "left",
                               "voltage": {"unit": "V", "values": [-0.5, 0, 0.2, 0.4, 0.6]}},
                     "cathode": {"type": "ohmic", "boundary": "right", "voltage": "0 V"}}}},
    "mesh": {"element_size": "0.01 um"},
}

#: a MOS capacitor: a 10 nm oxide on p-type silicon, the gate on top and the body contact below. A 20 nm surface layer
#: of 0.5 nm cells resolves the accumulation layer at -1 V (the solved-density W-DEBYE-MESH); the strip is 0.025 um
#: wide so that the grid stays within Studio's node-step bound (the physics is one-dimensional)
SEMICONDUCTOR_MOS_CAPACITOR = {
    "openphysics": "0.3", "name": "MOS capacitor, 10 nm oxide",
    "geometry": {"version": 1, "components": {"mos": {
        "dimension": "2d", "length_unit": "um", "depth": None,
        "domain": {"xmin": 0, "xmax": 0.025, "ymin": 0, "ymax": 1.01},
        "background": {"material": "si"},
        "features": [{"name": "surface", "type": "rect", "x": 0, "y": 0.98, "w": 0.025, "h": 0.02, "material": "si",
                      "element_size": "0.0005 um"},
                     {"name": "oxide", "type": "rect", "x": 0, "y": 1, "w": 0.025, "h": 0.01, "material": "sio2",
                      "element_size": "0.001 um"}]}}},
    "materials": {"si": dict(SILICON), "sio2": {"relative_permittivity": 3.9, "source": "example value"}},
    "physics": {"mos": {
        "type": "semiconductor.steady2d", "temperature": "300 K", "statistics": "boltzmann",
        "recombination": ["srh"], "insulator_regions": ["oxide"],
        "doping": {"background": {"donor_concentration": "0 1/cm^3", "acceptor_concentration": "1e17 1/cm^3"},
                   "surface": {"donor_concentration": "0 1/cm^3", "acceptor_concentration": "1e17 1/cm^3"}},
        "contacts": {"gate": {"type": "gate", "boundary": "top", "gate_work_function_from_midgap": "0 V",
                              "voltage": {"unit": "V", "values": [-1, -0.5, 0, 0.3]}},
                     "body": {"type": "ohmic", "boundary": "bottom", "voltage": "0 V"}}}},
    "mesh": {"element_size": "0.01 um"},
}
