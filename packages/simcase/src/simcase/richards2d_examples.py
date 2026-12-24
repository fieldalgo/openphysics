# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped variably saturated flow example (``examples/simcase/richards_rain_ditch.json``), as
``simcase.examples`` lists it: rain on a block of the Celia et al. (1990) sand above a water table, draining to an empty
ditch through a seepage face."""

RICHARDS_RAIN_DITCH = {
    'openphysics': '0.3',
    'name': 'Rain on a soil block draining to a ditch (2D Richards equation)',
    'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 2, 'ymin': 0, 'ymax': 1}},
    'materials': {},
    'physics': {'flow': {
        'type': 'flow.richards2d',
        'soil_model': {'type': 'van_genuchten_mualem', 'residual_water_content': 0.102,
                       'saturated_water_content': 0.368, 'van_genuchten_alpha': '3.35 1/m',
                       'van_genuchten_exponent': 2, 'pore_connectivity': 0.5,
                       'saturated_hydraulic_conductivity': '9.22e-5 m/s'},
        'gravity_direction': [0, -1],
        'initial_water_table': ['0 m', '0.4 m'],
        'rainfall_rate': {'top': {'waveform': 'table', 'time': {'unit': 'min', 'values': [0, 120, 125, 360]},
                                  'values': {'unit': 'mm/h', 'values': [10, 10, 0, 0]}}},
        'seepage_face': ['right']}},
    'mesh': {'subdivision_count': [20, 10]},
    'study': {'type': 'transient', 'time': {'unit': 'min', 'values': list(range(0, 361, 5))}},
    'results': {'save_fields': True, 'plots': False}}
