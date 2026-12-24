# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped conjugate heat examples (``examples/simcase/conjugate_*.json``), as ``simcase.examples`` lists them.

The walls are written before the inlet, so the corners where they meet keep the walls' zero velocity (the
shared-point rule of the flow kinds); the fluid–solid interface is a no-slip wall the kinds add by themselves."""

CONJUGATE_HEAT_CHIP_CHANNEL = {'openphysics': '0.3',
 'name': 'Chip cooled by water in a channel (2D conjugate heat)',
 'geometry': {'version': 1,
              'components': {'channel': {'dimension': '2d',
                                         'length_unit': 'mm',
                                         'depth': '10 mm',
                                         'domain': {'xmin': 0, 'xmax': 20, 'ymin': 0, 'ymax': 3},
                                         'background': {'material': 'water'},
                                         'features': [{'name': 'chip',
                                                       'type': 'rect',
                                                       'x': 6,
                                                       'y': 0,
                                                       'w': 3,
                                                       'h': 1,
                                                       'material': 'silicon'}]}}},
 'materials': {'water': {'dynamic_viscosity': '1e-3 Pa s',
                         'mass_density': '1000 kg/m^3',
                         'thermal_conductivity': '0.6 W/(m K)',
                         'volumetric_heat_capacity': '4.18e6 J/(m^3 K)',
                         'source': 'document value (water near 20 C)'},
               'silicon': {'thermal_conductivity': '150 W/(m K)',
                           'source': 'document value (silicon near room temperature)'}},
 'physics': {'cooling': {'type': 'thermal.conjugate2d',
                         'flow': {'model': 'flow.navier_stokes2d',
                                  'prescribed_velocity': {'bottom': ['0 m/s', '0 m/s'],
                                                          'top': ['0 m/s', '0 m/s'],
                                                          'left': ['5 mm/s', '0 m/s']},
                                  'traction': {'right': ['0 Pa', '0 Pa']}},
                         'prescribed_temperature': {'left': '300 K'},
                         'heat_source_density': {'chip': '1e7 W/m^3'},
                         'accept': {
                             'W-PRESSURE-DROP-MESH':
                                 'the example shows temperatures; its pressure drop of 0.23 Pa grows by about 2.4 % with '
                                 'every halving of the mesh'}}},
 'mesh': {'element_size': '0.25 mm'},
 'study': {'type': 'single'},
 'results': {'save_fields': True, 'plots': False}}

CONJUGATE_HEAT_BLOCK_DUCT3D = {'openphysics': '0.3',
 'name': 'Heated copper block cooled by water in a duct (3D conjugate heat)',
 'geometry': {'version': 1,
              'components': {'duct': {'dimension': '3d',
                                      'length_unit': 'mm',
                                      'domain': {'xmin': 0, 'xmax': 10, 'ymin': 0, 'ymax': 2, 'zmin': 0, 'zmax': 2},
                                      'background': {'material': 'water'},
                                      'features': [{'name': 'block',
                                                    'type': 'box',
                                                    'xmin': 3,
                                                    'xmax': 5,
                                                    'ymin': 0,
                                                    'ymax': 2,
                                                    'zmin': 0,
                                                    'zmax': 0.6,
                                                    'material': 'copper'}],
                                      'selections': {'inlet': {'boundary': 'domain.x0'},
                                                     'outlet': {'boundary': 'domain.x1'},
                                                     'walls': {'boundary': {'any': ['domain.y0',
                                                                                    'domain.y1',
                                                                                    'domain.z0',
                                                                                    'domain.z1']}}}}}},
 'materials': {'water': {'dynamic_viscosity': '1e-3 Pa s',
                         'mass_density': '1000 kg/m^3',
                         'thermal_conductivity': '0.6 W/(m K)',
                         'volumetric_heat_capacity': '4.18e6 J/(m^3 K)',
                         'source': 'document value (water near 20 C)'},
               'copper': {'thermal_conductivity': '400 W/(m K)',
                          'source': 'document value (copper near room temperature)'}},
 'physics': {'cooling': {'type': 'thermal.conjugate3d',
                         'flow': {'model': 'flow.navier_stokes3d',
                                  'prescribed_velocity': {'walls': ['0 m/s', '0 m/s', '0 m/s'],
                                                          'inlet': ['10 mm/s', '0 m/s', '0 m/s']},
                                  'traction': {'outlet': ['0 Pa', '0 Pa', '0 Pa']}},
                         'prescribed_temperature': {'inlet': '300 K'},
                         'heat_source_density': {'block': '1e8 W/m^3'},
                         'accept': {
                             'W-PRESSURE-DROP-MESH':
                                 'the example shows temperatures; its pressure drop of 1.09 Pa grows by about 3.6 % with '
                                 'every halving of the mesh',
                             'W-TEMPERATURE-OUTSIDE-DATA':
                                 "1,302 of 9,499 temperatures dip below the inlet's 300 K, by 0.9 K at most (6 % of the "
                                 "block's rise of 16.2 K), at the edge of the warm layer over the block's front; 0.3 mm "
                                 'elements dip by 1.4 K'}}},
 'mesh': {'element_size': '0.4 mm'},
 'study': {'type': 'single'},
 'results': {'save_fields': True, 'plots': False}}
