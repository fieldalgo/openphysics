# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped nonlinear 3D solid examples (``examples/simcase/plasticity_*.json``), as ``simcase.examples`` lists
them."""

PLASTICITY_BAR_CYCLE = {'openphysics': '0.3',
 'name': 'Steel bar pulled past yield, unloaded and reversed',
 'geometry': {'version': 1,
              'components': {'bar': {'dimension': '3d',
                                     'length_unit': 'mm',
                                     'domain': {'xmin': 0,
                                                'xmax': 40,
                                                'ymin': 0,
                                                'ymax': 10,
                                                'zmin': 0,
                                                'zmax': 10},
                                     'background': {'material': None},
                                     'features': [{'name': 'bar',
                                                   'type': 'layers',
                                                   'z0': 0,
                                                   'layers': [{'name': 'steel',
                                                               'thickness': 10,
                                                               'material': 'steel'}]}]}}},
 'materials': {'steel': {'youngs_modulus': '200 GPa',
                         'poisson_ratio': 0.3,
                         'yield_stress': '250 MPa',
                         'isotropic_hardening_modulus': '10 GPa',
                         'kinematic_hardening_modulus': '5 GPa'}},
 'physics': {'cycle': {'type': 'mechanics.plasticity3d',
                       'supports': {'left': 'roller', 'bottom': 'roller', 'z0': 'roller'},
                       'prescribed_displacement': {'right': {'x': '0.2 mm'}},
                       'load_factors': {'values': [0.25, 0.5, 0.75, 1, 0.5, 0, -0.5, -1, 0]}}},
 'mesh': {'element_size': '5 mm'}}
