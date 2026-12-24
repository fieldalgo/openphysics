# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Example documents of the state-space kinds (``simcase.examples``)."""

#: a silicon layer on an aluminium plate: heating power and coolant temperature in, chip temperatures out
STATE_SPACE_CHIP_PLATE = {
    "openphysics": "0.3",
    "name": "Chip on a plate, state-space model",
    "geometry": {"version": 1, "components": {"module": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 7},
        "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": "plate", "thickness": 5, "material": "aluminium", "region": "plate"},
            {"name": "chip", "thickness": 2, "material": "silicon", "region": "chip"}]}]}}},
    "materials": {
        "aluminium": {"thermal_conductivity": "200 W/(m K)", "volumetric_heat_capacity": "2.4e6 J/(m^3 K)"},
        "silicon": {"thermal_conductivity": "130 W/(m K)", "volumetric_heat_capacity": "1.66e6 J/(m^3 K)"}},
    "physics": {"heat": {
        "type": "thermal.state_space3d",
        "initial_temperature": "300 K",
        "convection": {"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}},
        "inputs": {
            "power": {"type": "heat_rate", "region": "chip"},
            "coolant": {"type": "ambient_temperature", "boundary": "z0", "heat_transfer_coefficient": "500 W/(m^2 K)",
                        "start": "300 K"}},
        "outputs": {
            "chip": {"type": "mean_temperature", "region": "chip"},
            "corner": {"type": "temperature", "position": ["0 mm", "0 mm", "7 mm"]}},
        "time_range": ["0.1 s", "1000 s"]}},
    "mesh": {"element_size": "1 mm"},
    "study": {"type": "single"},
    "results": {"model_files": ["npz", "mat", "fmu"]}}
