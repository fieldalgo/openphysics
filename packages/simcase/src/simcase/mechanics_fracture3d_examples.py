# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped 3D phase-field fracture example (``examples/simcase/phase_field_edge_crack3d.json``), as
``simcase.examples`` lists it. Material numbers are example inputs, not a library."""

#: an edge-cracked glass slab, held on its bottom face and in z on both faces (plane strain), its top raised in two
#: steps below the load at which the crack runs
PHASE_FIELD_EDGE_CRACK3D = {
    "openphysics": "0.3", "name": "Edge-cracked glass slab pulled below its crack's onset",
    "geometry": {"version": 1, "components": {"slab": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 0.1},
        "background": {"material": None},
        "features": [{"name": "slab", "type": "layers", "z0": 0,
                      "layers": [{"name": "glass", "thickness": 0.1, "material": "glass"}]}]}}},
    "materials": {"glass": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.22,
                            "critical_energy_release_rate": "8 N/m", "source": "example values (a soda-lime glass)"}},
    "physics": {"crack": {
        "type": "mechanics.phase_field_fracture3d",
        "crack_density": "AT2", "split": "volumetric-deviatoric", "length_scale": "0.2 mm",
        "supports": {"bottom": "fixed", "z0": "roller", "z1": "roller"},
        "prescribed_displacement": {"top": {"y": "20 nm"}},
        "initial_cracks": [{"polygon": [["0 mm", "0 mm", "0 mm"], ["0.3 mm", "0 mm", "0 mm"],
                                        ["0.3 mm", "0 mm", "0.1 mm"], ["0 mm", "0 mm", "0.1 mm"]]}],
        "load_factors": {"values": [0.5, 1.0]},
        "save_history": "damage"}},
    "mesh": {"element_size": "0.07 mm"},
}
