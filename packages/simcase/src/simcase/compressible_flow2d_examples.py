# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``flow.compressible2d`` examples (``examples/simcase/compressible_*.json``), as ``simcase.examples``
lists them."""

#: M = 2 air (p 100 kPa, T 300 K) onto a 10 deg wedge that starts at x = 0.1 m, in a 0.8 m x 1 m domain, marched to
#: 3.456 ms (1.2 L/c): the oblique shock of the engine page's W1 in SI (exact beta = 39.31 deg, p2/p1 = 1.7066)
COMPRESSIBLE_WEDGE_OBLIQUE_SHOCK = {
    "openphysics": "0.3",
    "name": "Mach 2 air onto a 10 degree wedge (oblique shock)",
    "geometry": {"version": 1, "components": {"duct": {
        "dimension": "2d", "length_unit": "m", "depth": None,
        "domain": {"xmin": 0, "xmax": 0.8, "ymin": 0, "ymax": 1},
        "background": {"material": "air"},
        # the wedge is a void: its border is the boundary outer; 0.123429 m = 0.7 m x tan(10 deg)
        "features": [{"name": "wedge", "type": "polygon", "points": [[0.1, 0], [0.8, 0], [0.8, 0.123429]],
                      "material": None}]}}},
    "materials": {"air": {"heat_capacity_ratio": 1.4, "specific_gas_constant": "287.05 J/(kg K)",
                          "source": "calorically perfect air"}},
    "physics": {"gas": {
        "type": "flow.compressible2d",
        "initial": {"mass_density": "1.1614 kg/m^3", "velocity": ["694.4 m/s", "0 m/s"], "pressure": "100 kPa"},
        "supersonic_inflow": {
            "left": {"mass_density": "1.1614 kg/m^3", "prescribed_velocity": ["694.4 m/s", "0 m/s"],
                     "pressure": "100 kPa"},
            "top": {"mass_density": "1.1614 kg/m^3", "prescribed_velocity": ["694.4 m/s", "0 m/s"],
                    "pressure": "100 kPa"}},
        "supersonic_outflow": ["right"],
        "slip_wall": ["bottom", "outer"],
        "end_time": "3.456 ms",
        "accept": {"W-NOT-STEADY": "a short demonstration run (3.6 acoustic transits): the oblique shock is in place, "
                                   "and its steadiness is not judged"}}},
    "mesh": {"element_size": "25 mm"},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}


#: Axisymmetric, a coarse mesh to see the shape (not an accuracy check): Mach 2 air (100 kPa, 300 K) onto a 15 deg
#: cone (a void polygon on the axis, tip at z = 0.2 m, length 1 m) in a [0, 1] x [0, 1.2] m domain, 50 mm elements,
#: 10.5 acoustic transits. Against Taylor-Maccoll (cone pressure 1.5663 p_inf, shock 33.91 deg) the cone pressure is
#: 2.2 % low and the shock about 1.4 deg low on this mesh; on R_base/40 the study measures -0.45 % and -0.13 deg.
COMPRESSIBLE_CONE_TAYLOR_MACCOLL = {
    "openphysics": "0.3",
    "name": "Mach 2 air onto a 15 degree cone (axisymmetric; a coarse mesh to see the shape)",
    "geometry": {
        "version": 1,
        "components": {
            "cone": {
                "dimension": "axisymmetric",
                "length_unit": "m",
                "domain": {
                    "xmin": 0,
                    "xmax": 1,
                    "ymin": 0,
                    "ymax": 1.2
                },
                "background": {
                    "material": "air"
                },
                "features": [
                    {
                        "name": "cone",
                        "type": "polygon",
                        "material": None,
                        "points": [
                            [
                                0.0,
                                0.2
                            ],
                            [
                                0.267949,
                                1.2
                            ],
                            [
                                0.0,
                                1.2
                            ]
                        ]
                    }
                ]
            }
        }
    },
    "materials": {
        "air": {
            "heat_capacity_ratio": 1.4,
            "specific_gas_constant": "287.05 J/(kg K)",
            "source": "calorically perfect air"
        }
    },
    "physics": {
        "gas": {
            "type": "flow.compressible2d",
            "initial": {
                "mass_density": "1.1612 kg/m^3",
                "velocity": [
                    "0 m/s",
                    "694.44 m/s"
                ],
                "pressure": "100 kPa"
            },
            "supersonic_inflow": {
                "bottom": {
                    "mass_density": "1.1612 kg/m^3",
                    "prescribed_velocity": [
                        "0 m/s",
                        "694.44 m/s"
                    ],
                    "pressure": "100 kPa"
                }
            },
            "supersonic_outflow": [
                "top",
                "right"
            ],
            "slip_wall": [
                "outer"
            ],
            "end_time": "0.0121 s"
        }
    },
    "mesh": {
        "element_size": "50 mm"
    },
    "study": {
        "type": "single"
    },
    "results": {
        "save_fields": True,
        "plots": False
    }
}

#: Axisymmetric, a coarse mesh to see the shape (not an accuracy check): a conical converging-diverging nozzle
#: (inlet radius 0.15 m, throat 0.10 m with a 0.10 m arc, exit 0.15 m; 15 deg in, 10 deg out), p0 = 5 bar, T0 = 300 K
#: in, a supersonic exit, started from 1 bar at rest so that it starts quickly, 30 mm elements (9 points on the throat
#: arc), to 14.63 ms (10.3 acoustic transits). The choked mass flow is 36.65 kg/s and the exit Mach number of the
#: area-Mach relation 2.33; this mesh gives 36.34 kg/s (-0.86 %) and 2.31; the study's 5 mm mesh -0.9 % and -0.8 %.
COMPRESSIBLE_CONICAL_NOZZLE = {
    "openphysics": "0.3",
    "name": "A conical converging-diverging nozzle started from a low pressure (axisymmetric; a coarse mesh to see the shape)",
    "geometry": {
        "version": 1,
        "components": {
            "nozzle": {
                "dimension": "axisymmetric",
                "length_unit": "m",
                "domain": {
                    "xmin": 0,
                    "xmax": 0.16,
                    "ymin": 0,
                    "ymax": 0.492081
                },
                "background": {
                    "material": "air"
                },
                "features": [
                    {
                        "name": "outside",
                        "type": "polygon",
                        "material": None,
                        "points": [
                            [
                                0.15,
                                0.0
                            ],
                            [
                                0.103407,
                                0.173886
                            ],
                            [
                                0.10214,
                                0.17919
                            ],
                            [
                                0.101164,
                                0.184555
                            ],
                            [
                                0.100482,
                                0.189966
                            ],
                            [
                                0.100095,
                                0.195406
                            ],
                            [
                                0.100006,
                                0.200859
                            ],
                            [
                                0.100214,
                                0.206308
                            ],
                            [
                                0.100719,
                                0.211738
                            ],
                            [
                                0.101519,
                                0.217133
                            ],
                            [
                                0.15,
                                0.492081
                            ],
                            [
                                0.16,
                                0.492081
                            ],
                            [
                                0.16,
                                0.0
                            ]
                        ]
                    }
                ]
            }
        }
    },
    "materials": {
        "air": {
            "heat_capacity_ratio": 1.4,
            "specific_gas_constant": "287.05 J/(kg K)",
            "source": "calorically perfect air"
        }
    },
    "physics": {
        "gas": {
            "type": "flow.compressible2d",
            "initial": {
                "mass_density": "1.1612 kg/m^3",
                "velocity": [
                    "0 m/s",
                    "0 m/s"
                ],
                "pressure": "100 kPa"
            },
            "subsonic_inflow": {
                "bottom": {
                    "total_pressure": "500 kPa",
                    "total_temperature": "300 K",
                    "flow_direction": [
                        0,
                        1
                    ]
                }
            },
            "supersonic_outflow": [
                "top"
            ],
            "slip_wall": [
                "right",
                "outer"
            ],
            "end_time": "0.01463 s"
        }
    },
    "mesh": {
        "element_size": "30 mm"
    },
    "study": {
        "type": "single"
    },
    "results": {
        "save_fields": True,
        "plots": False
    }
}
