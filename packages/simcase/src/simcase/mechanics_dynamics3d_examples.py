# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped base-excitation example (``examples/simcase/response_spectrum_cantilever.json``), as
``simcase.examples`` lists it."""

RESPONSE_SPECTRUM_CANTILEVER = {'openphysics': '0.3',
 'name': 'Cantilever, response spectrum',
 'geometry': {'version': 1,
              'components': {'beam': {'dimension': '3d',
                                      'length_unit': 'mm',
                                      'domain': {'xmin': 0,
                                                 'xmax': 1000,
                                                 'ymin': 0,
                                                 'ymax': 50,
                                                 'zmin': 0,
                                                 'zmax': 100},
                                      'background': {'material': 'steel'}}}},
 'materials': {'steel': {'youngs_modulus': '200 GPa', 'poisson_ratio': 0.3, 'mass_density': '7800 kg/m^3'}},
 'physics': {'quake': {'type': 'mechanics.response_spectrum3d',
                       'supports': {'x0': 'fixed'},
                       'excitation_direction': [0, 1, 0],
                       'design_spectrum': {'modal_damping_ratio': 0.05,
                                           'period': {'unit': 's', 'values': [0.0001, 0.03, 0.1, 0.5, 4.0]},
                                           'spectral_acceleration': {'unit': 'm/s^2',
                                                                     'values': [3.0, 3.0, 7.5, 7.5, 0.9]}},
                       'mode_count': 8,
                       'combination': 'cqc',
                       'zero_period_acceleration': '3 m/s^2'}},
 'mesh': {'element_size': '25 mm'}}
