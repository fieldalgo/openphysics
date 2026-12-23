# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped phase-field fracture example (``examples/simcase/phase_field_edge_crack.json``), as
``simcase.examples`` lists it."""

PHASE_FIELD_EDGE_CRACK = {'openphysics': '0.3',
 'name': 'Edge-cracked steel plate pulled until the crack runs',
 'geometry': {'version': 1,
              'components': {'plate': {'dimension': '2d',
                                       'length_unit': 'mm',
                                       'depth': None,
                                       'domain': {'xmin': 0, 'xmax': 1, 'ymin': -1, 'ymax': 1},
                                       'background': {'material': 'steel'},
                                       'features': [{'name': 'path', 'type': 'segment',
                                                     'points': [[0, 0], [1, 0]]}]}}},
 'materials': {'steel': {'youngs_modulus': '210 GPa', 'poisson_ratio': 0.3,
                         'critical_energy_release_rate': '2.7 kJ/m^2'}},
 'physics': {'crack': {'type': 'mechanics.phase_field_fracture2d',
                       'plane': 'strain',
                       'crack_density': 'AT2',
                       'split': 'volumetric-deviatoric',
                       'length_scale': '0.1 mm',
                       'prescribed_displacement': {'bottom': {'x': '0 mm', 'y': '0 mm'}, 'top': {'y': '5 um'}},
                       'initial_cracks': [{'from': ['0 mm', '0 mm'], 'to': ['0.3 mm', '0 mm']}],
                       'load_factors': {'values': [0.4, 0.8, 1.2, 1.3, 1.4, 1.5, 1.6]}}},
 'mesh': {'element_size': '0.045 mm',
          'controls': [{'select': {'provenance': 'path.line'}, 'near': '0.01 mm', 'far': '0.045 mm',
                        'refinement_distance': '0.25 mm'}]}}
