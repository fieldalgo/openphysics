# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped 2D electrostatics examples (``examples/simcase/em_electrostatics_*.json``), as
``simcase.examples`` lists them."""

ELECTROSTATICS_TWO_LAYER_CAPACITOR = {'openphysics': '0.3',
 'name': 'Parallel-plate capacitor with two dielectric layers',
 'geometry': {'version': 1,
              'components': {'capacitor': {'dimension': '2d',
                                           'length_unit': 'mm',
                                           'depth': '10 mm',
                                           'domain': {'xmin': 0, 'xmax': 4, 'ymin': 0, 'ymax': 2},
                                           'background': {'material': 'air'},
                                           'features': [{'name': 'substrate',
                                                         'type': 'rect',
                                                         'x': 0,
                                                         'y': 0,
                                                         'w': 4,
                                                         'h': 1,
                                                         'material': 'substrate'}]}}},
 'materials': {'air': {'relative_permittivity': 1},
               'substrate': {'relative_permittivity': 4.4,
                             'source': 'document value (a glass-epoxy laminate)'}},
 'physics': {'field': {'type': 'em.electrostatics2d',
                       'prescribed_electric_potential': {'bottom': '0 V', 'top': '5 V'}}},
 'mesh': {'element_size': '0.25 mm'},
 'study': {'type': 'single'},
 'results': {'save_fields': True, 'plots': False}}

ELECTROSTATICS_COAX_AXISYMMETRIC = {'openphysics': '0.3',
 'name': 'Coaxial capacitor section',
 'geometry': {'version': 1,
              'components': {'coax': {'dimension': 'axisymmetric',
                                      'length_unit': 'mm',
                                      'domain': {'xmin': 1, 'xmax': 2, 'ymin': 0, 'ymax': 4},
                                      'background': {'material': 'ptfe'}}}},
 'materials': {'ptfe': {'relative_permittivity': 2.1, 'source': 'document value (PTFE)'}},
 'physics': {'field': {'type': 'em.electrostatics2d',
                       'prescribed_electric_potential': {'left': '1 V', 'right': '0 V'}}},
 'mesh': {'element_size': '0.1 mm'},
 'study': {'type': 'single'},
 'results': {'save_fields': True, 'plots': False}}
