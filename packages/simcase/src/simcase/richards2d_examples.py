# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped variably saturated flow examples, as ``simcase.examples`` lists them:
``examples/simcase/richards_rain_ditch.json``, rain on a block of the Celia et al. (1990) sand above a water table,
draining to an empty ditch through a seepage face; and ``examples/simcase/richards_dam_rain.json``, a loam dam between
a pool and a tailwater (water levels) with rain and then evaporation on its crest and its 1:1 slope (atmospheric
names: rain per horizontal area, projected onto the slope by the kind; evaporation per area of the surface; the crest
and the slope take the same rates); and ``examples/simcase/richards_column_salt.json``, a salty column of the Celia
sand over a water table, leached by clean rain for two days and then salted again by evaporation for ten (the solute
block)."""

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


def _hours(values, unit="mm/h"):
    return {'waveform': 'table', 'time': {'unit': 'h', 'values': [0, 2, 2.01]}, 'values': {'unit': unit,
                                                                                         'values': values}}


RICHARDS_DAM_RAIN = {
    'openphysics': '0.3',
    'name': 'Rain and evaporation on a dam with a sloped crest (2D Richards equation)',
    'geometry': {'version': 1, 'components': {'dam': {
        'dimension': '2d', 'length_unit': 'm', 'depth': None,
        'domain': {'xmin': 0, 'xmax': 4, 'ymin': 0, 'ymax': 2}, 'background': {'material': 'loam'},
        'features': [{'name': 'cut', 'type': 'polygon', 'points': [[3, 2], [4, 2], [4, 1]], 'material': None},
                     {'name': 'crest_line', 'type': 'segment', 'points': [[0, 2], [3, 2]]}],
        'boundary_tags': [{'tag': 'slope', 'select': {'boundary': {'feature': 'cut'}}},
                          {'tag': 'crest', 'select': {'boundary': {'feature': 'crest_line'}}}]}}},
    'materials': {'loam': {
        'soil_model': {'type': 'van_genuchten_mualem', 'residual_water_content': 0.078,
                       'saturated_water_content': 0.43, 'van_genuchten_alpha': '3.6 1/m',
                       'van_genuchten_exponent': 1.56, 'pore_connectivity': 0.5,
                       'saturated_hydraulic_conductivity': '0.2496 m/day', 'air_entry_head': '-2 cm'},
        'source': 'Carsel and Parrish (1988) loam, with an air-entry head of -2 cm'}},
    'physics': {'dam': {
        'type': 'flow.richards2d', 'gravity_direction': [0, -1],
        'initial_water_table': ['0 m', '1.8 m'],
        'water_level_elevation': {'left': '1.8 m', 'right': '0.3 m'},
        'atmospheric_boundary': {
            'crest': {'rainfall_rate': _hours([10, 10, 0]), 'potential_outward_volumetric_flux': _hours([0, 0, 0.3])},
            'slope': {'rainfall_rate': _hours([10, 10, 0]), 'potential_outward_volumetric_flux': _hours([0, 0, 0.3])}},
        # post hoc (review): the runoff on this coarse surface is not judged, and the example says so
        'accept': {'W-RICHARDS-RUNOFF-NOT-JUDGED': ('an illustration on 0.1 m elements: its runoff is not judged and '
                                                   'can be tens of percent low; set resolution_check: true or smaller '
                                                   'surface elements before reading it')}}},
    'mesh': {'element_size': '0.1 m'},
    'study': {'type': 'transient', 'time': {'unit': 'min', 'values': [*range(0, 121, 30), 120.6, *range(150, 1441, 30)]}},
    'results': {'save_fields': True, 'plots': False}}


RICHARDS_COLUMN_SALT = {
    'openphysics': '0.3',
    'name': 'Salt in a soil column: leaching by rain, then accumulation under evaporation (2D Richards equation)',
    'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 0.1, 'ymin': 0, 'ymax': 1}},
    'materials': {},
    'physics': {'column': {
        'type': 'flow.richards2d',
        'soil_model': {'type': 'van_genuchten_mualem', 'residual_water_content': 0.102,
                       'saturated_water_content': 0.368, 'van_genuchten_alpha': '3.35 1/m',
                       'van_genuchten_exponent': 2, 'pore_connectivity': 0.5,
                       'saturated_hydraulic_conductivity': '9.22e-5 m/s'},
        'gravity_direction': [0, -1],
        'initial_water_table': ['0 m', '0 m'],
        'prescribed_pressure_head': {'bottom': '0 m'},
        'atmospheric_boundary': {'top': {
            'rainfall_rate': {'waveform': 'table', 'time': {'unit': 'day', 'values': [0, 2, 2.125]},
                              'values': {'unit': 'mm/day', 'values': [10, 10, 0]}},
            'potential_outward_volumetric_flux': {
                'waveform': 'table', 'time': {'unit': 'day', 'values': [0, 2.125, 2.25]},
                'values': {'unit': 'mm/day', 'values': [0, 0, 3]}}}},
        'solute': {
            'species': {'salt': {'diffusion_coefficient': '2e-9 m^2/s', 'longitudinal_dispersivity': '5 cm',
                                 'transverse_dispersivity': '5 mm'}},
            'initial_concentration': {'salt': '2 mol/m^3'},
            'inflow_concentration': {'top': {'salt': '0 mol/m^3'}, 'bottom': {'salt': '1 mol/m^3'}}}}},
    'mesh': {'subdivision_count': [2, 100]},
    'study': {'type': 'transient', 'time': {'unit': 'h', 'values': list(range(0, 12 * 24 + 1, 3))}},
    'results': {'save_fields': True, 'plots': False}}
