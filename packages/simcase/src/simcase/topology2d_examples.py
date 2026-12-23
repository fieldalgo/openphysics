# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped 2D topology optimization example (``examples/simcase/topology_cantilever2d.json``), as
``simcase.examples`` lists it."""

TOPOLOGY_CANTILEVER2D = {'openphysics': '0.3',
 'name': 'Cantilever plate with a bolt hole, minimum compliance with 40 % of the material',
 'geometry': {'version': 1,
              'components': {'plate': {'dimension': '2d',
                                       'length_unit': 'mm',
                                       'depth': '5 mm',
                                       'domain': {'xmin': 0, 'xmax': 200, 'ymin': 0, 'ymax': 100},
                                       'background': {'material': 'steel'},
                                       'features': [{'name': 'hole',
                                                     'type': 'circle',
                                                     'cx': 60,
                                                     'cy': 50,
                                                     'r': 15,
                                                     'material': None}]}}},
 'materials': {'steel': {'youngs_modulus': '200 GPa', 'poisson_ratio': 0.3}},
 'physics': {'design': {'type': 'mechanics.topology2d',
                        'plane': 'stress',
                        'prescribed_displacement': {'left': {'x': '0 mm', 'y': '0 mm'}},
                        'traction': {'right': ['0 MPa', '-10 MPa']},
                        'volume_fraction': 0.4,
                        'filter_radius': '8 mm',
                        'iteration_limit': 60}},
 'mesh': {'element_size': '4 mm'},
 'study': {'type': 'single'},
 'results': {'save_fields': True, 'plots': False}}
