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
