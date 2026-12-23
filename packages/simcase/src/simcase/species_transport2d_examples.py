# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``species.transport2d`` examples (``examples/simcase/species_*.json``), as ``simcase.examples`` lists
them."""

#: A -> B -> C in a 100 mm x 5 mm tube at 1 mm/s, the inlet a Danckwerts condition (mass transfer with k_m = u and
#: the feed's bulk concentrations), the outlet natural (zero diffusive flux)
SPECIES_TUBULAR_REACTOR = {
    "openphysics": "0.3",
    "name": "Series reactions A -> B -> C in a tubular reactor",
    "geometry": {"version": 1, "components": {"tube": {
        "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
        "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 5},
        "background": {"material": "water"}}}},
    "materials": {"water": {"source": "document value: the medium names the region; the species carry their own "
                                      "diffusion coefficients"}},
    "physics": {"reactor": {
        "type": "species.transport2d",
        "species": {"A": {"diffusion_coefficient": "1 cm^2/s"},
                    "B": {"diffusion_coefficient": "1 cm^2/s"},
                    "C": {"diffusion_coefficient": "1 cm^2/s"}},
        "reactions": [{"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "0.6 1/min"},
                      {"stoichiometry": {"B": -1, "C": 1}, "forward_rate_constant": "0.3 1/min"}],
        "advection_velocity": ["1 mm/s", "0 mm/s"],
        "mass_transfer": {"left": {
            "A": {"mass_transfer_coefficient": "1 mm/s", "bulk_concentration": "1 mol/m^3"},
            "B": {"mass_transfer_coefficient": "1 mm/s", "bulk_concentration": "0 mol/m^3"},
            "C": {"mass_transfer_coefficient": "1 mm/s", "bulk_concentration": "0 mol/m^3"}}}}},
    "mesh": {"element_size": "1 mm"},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}

#: A + B -> C in a 20 mm x 2 mm channel whose Stokes flow the document solves (amendment 1: the ``flow`` block):
#: the walls are written first, so the inlet's corner points keep no-slip; the feed enters through Danckwerts
#: conditions (mass transfer with k_m = 1 mm/s, the inlet speed) and leaves through a stress-free outlet
SPECIES_CHANNEL_STOKES_REACTOR = {
    "openphysics": "0.3",
    "name": "A + B -> C in a channel with its Stokes flow",
    "geometry": {"version": 1, "components": {"channel": {
        "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
        "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
        "background": {"material": "water"}}}},
    "materials": {"water": {"source": "document value: water near 20 degC, constant (the flow is one way)",
                            "dynamic_viscosity": "1e-3 Pa s"}},
    "physics": {"reactor": {
        "type": "species.transport2d",
        "species": {"A": {"diffusion_coefficient": "1e-8 m^2/s"},
                    "B": {"diffusion_coefficient": "1e-8 m^2/s"},
                    "C": {"diffusion_coefficient": "1e-8 m^2/s"}},
        "reactions": [{"stoichiometry": {"A": -1, "B": -1, "C": 1}, "forward_rate_constant": "0.2 m^3/(mol s)"}],
        "flow": {"model": "flow.stokes2d",
                 "prescribed_velocity": {"bottom": ["0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s"],
                                         "left": ["1 mm/s", "0 mm/s"]}},
        "mass_transfer": {"left": {
            "A": {"mass_transfer_coefficient": "1 mm/s", "bulk_concentration": "1 mol/m^3"},
            "B": {"mass_transfer_coefficient": "1 mm/s", "bulk_concentration": "1 mol/m^3"},
            "C": {"mass_transfer_coefficient": "1 mm/s", "bulk_concentration": "0 mol/m^3"}}},
        "stabilization": "supg"}},
    "mesh": {"element_size": "0.25 mm"},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}
