# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped 3D liquid-metal examples (``examples/simcase/mhd_magnet_*3d.json``), as ``simcase.examples`` lists them.

The liquid is that of ``simcase.mhd2d_examples``: document values of the size of those of hot liquid lithium.

Both take ``grid_refinement`` 0.5 to answer within seconds, and warn about it: their pressure drops are within 0.5 % of
those of the default grid, which take one and four minutes. Leave the key out for a result to be used.

- ``mhd_magnet_exit3d``: a quarter of a 100 mm square duct with conducting walls that leaves a magnet at Ha 50.
- ``mhd_magnet_entry3d``: a quarter of a duct twice as wide as high that enters a magnet at Ha 20, with inertia.
"""
from .mhd2d_examples import _lithium


def _document(name, domain, physics, density):
    return {"openphysics": "0.3", "name": name,
            "geometry": {"version": 1, "components": {"duct": {
                "dimension": "3d", "length_unit": "mm", "domain": domain, "background": {"material": "lithium"}}}},
            "materials": {"lithium": _lithium(density)}, "physics": {"flow": {"type": "flow.mhd3d", **physics}},
            "study": {"type": "single"}, "results": {"save_fields": True, "plots": False}}


MHD_MAGNET_EXIT3D = _document(
    "Liquid lithium leaves a magnet in a square duct with conducting walls (Ha 50, a quarter)",
    {"xmin": -200, "xmax": 200, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 50},
    {"flow_axis": "x", "volumetric_flow_rate": "1.25e-5 m^3/s", "inertia": False,
     "magnet_end": {"direction": "y", "upstream": "12.247 mT", "downstream": "0.12247 mT",
                    "transition_length": "80 mm", "center": "0 mm"},
     "wall_sheet_conductance": {"top": "7500 S", "z1": "7500 S"}, "velocity_symmetry": ["bottom", "z0"],
     "grid_refinement": 0.5}, False)

MHD_MAGNET_ENTRY3D = _document(
    "Liquid lithium enters a magnet in a wide insulated duct, with inertia (Ha 20, a quarter)",
    {"xmin": -200, "xmax": 200, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 100},
    {"flow_axis": "x", "volumetric_flow_rate": "5e-6 m^3/s", "inertia": True,
     "magnet_end": {"direction": "y", "upstream": "0 T", "downstream": "4.899 mT",
                    "transition_length": "80 mm", "center": "0 mm"},
     "velocity_symmetry": ["bottom", "z0"], "grid_refinement": 0.5}, True)
