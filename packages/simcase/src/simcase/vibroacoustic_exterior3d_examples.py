# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The shipped ``mechanics.vibroacoustic_exterior3d`` example, as in ``examples/simcase/vibrating_block_in_water.json``.
"""

VIBRATING_BLOCK_IN_WATER = {'openphysics': '0.3',
 'name': 'Polymer block driven in water, vibration and radiated sound',
 'geometry': {'version': 1,
              'components': {'block': {'dimension': '3d',
                                       'length_unit': 'mm',
                                       'domain': {'xmin': 0,
                                                  'xmax': 1000,
                                                  'ymin': 0,
                                                  'ymax': 800,
                                                  'zmin': 0,
                                                  'zmax': 300},
                                       'background': {'material': None},
                                       'features': [{'name': 'block',
                                                     'type': 'layers',
                                                     'z0': 0,
                                                     'layers': [{'name': 'block',
                                                                 'thickness': 300,
                                                                 'material': 'polymer'}]}]}}},
 'materials': {'polymer': {'youngs_modulus': '3 GPa', 'poisson_ratio': 0.35, 'mass_density': '1200 kg/m^3'},
               'water': {'speed_of_sound': '1500 m/s', 'mass_density': '1000 kg/m^3'}},
 'physics': {'response': {'type': 'mechanics.vibroacoustic_exterior3d',
                          'surrounding_material': 'water',
                          'gauge_pressure': {'z0': '100 Pa'},
                          'frequency': {'unit': 'Hz', 'values': [50, 100]},
                          'observation_points': {'above': ['0.5 m', '0.4 m', '3 m']}}},
 'mesh': {'element_size': '250 mm'},
 'study': {'type': 'single'},
 'results': {'save_fields': True, 'plots': False}}
