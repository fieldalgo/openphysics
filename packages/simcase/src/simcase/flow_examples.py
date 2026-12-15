# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped 2D flow examples (``examples/simcase/flow_*.json``), as ``simcase.examples`` lists them.

The walls are written before the inlet, so the corners where they meet keep the walls' zero velocity
(the shared-point rule of ``simcase.flow2d``)."""

FLOW_CHANNEL_POST = {'openphysics': '0.3',
 'name': 'Creeping flow past a post in a channel',
 'geometry': {'version': 1,
              'components': {'channel': {'dimension': '2d',
                                         'length_unit': 'mm',
                                         'depth': '1 mm',
                                         'domain': {'xmin': 0, 'xmax': 20, 'ymin': 0, 'ymax': 4},
                                         'background': {'material': 'glycerol'},
                                         'features': [{'name': 'post',
                                                       'type': 'circle',
                                                       'cx': 6,
                                                       'cy': 2,
                                                       'r': 0.6,
                                                       'material': None}]}}},
 'materials': {'glycerol': {'dynamic_viscosity': '1.41 Pa s',
                            'source': 'document value (glycerol near 20 C)'}},
 'physics': {'flow': {'type': 'flow.stokes2d',
                      'prescribed_velocity': {'bottom': ['0 mm/s', '0 mm/s'],
                                              'top': ['0 mm/s', '0 mm/s'],
                                              'outer': ['0 mm/s', '0 mm/s'],
                                              'left': ['1 mm/s', '0 mm/s']},
                      'traction': {'right': ['0 Pa', '0 Pa']}}},
 'mesh': {'element_size': '0.5 mm'},
 'study': {'type': 'single'},
 'results': {'save_fields': True, 'plots': False}}

FLOW_PIPE_AXISYMMETRIC = {'openphysics': '0.3',
 'name': 'Creeping flow into a pipe (axisymmetric)',
 'geometry': {'version': 1,
              'components': {'pipe': {'dimension': 'axisymmetric',
                                      'length_unit': 'mm',
                                      'domain': {'xmin': 0, 'xmax': 2, 'ymin': 0, 'ymax': 20},
                                      'background': {'material': 'oil'}}}},
 'materials': {'oil': {'dynamic_viscosity': '0.1 Pa s', 'source': 'document value'}},
 'physics': {'flow': {'type': 'flow.stokes2d',
                      'prescribed_velocity': {'right': ['0 mm/s', '0 mm/s'], 'bottom': ['0 mm/s', '1 mm/s']},
                      'traction': {'top': ['0 Pa', '0 Pa']}}},
 'mesh': {'element_size': '0.4 mm'},
 'study': {'type': 'single'},
 'results': {'save_fields': True, 'plots': False}}
