# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The built-in ``mechanics.crack3d`` example (``simcase.examples``)."""

#: half of a steel plate 60 x 10 x 60 mm with a surface crack 3 mm deep and 10 mm long, under 100 MPa tension; the
#: plane x = 0 through the middle of the crack is its symmetry plane
SURFACE_CRACK_PLATE = {
    "openphysics": "0.3",
    "name": "Surface crack in a plate under tension",
    "geometry": {"version": 1, "components": {"plate": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 30, "ymin": 0, "ymax": 10, "zmin": -30, "zmax": 30},
        "background": {"material": "steel"}}}},
    "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
    "physics": {"crack": {
        "type": "mechanics.crack3d",
        "crack": {"shape": "elliptical", "normal": "z", "position": ["0 mm", "0 mm", "0 mm"],
                  "semi_axes": {"x": "5 mm", "y": "3 mm"}},
        "supports": {"x0": "roller"},
        "traction": {"z1": ["0 MPa", "0 MPa", "100 MPa"], "z0": ["0 MPa", "0 MPa", "-100 MPa"]}}},
    "mesh": {"element_size": "0.4 mm"},
}
