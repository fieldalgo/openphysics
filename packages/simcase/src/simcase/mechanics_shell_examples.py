# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped plate and shell examples (``examples/simcase/plate_*.json`` and ``shell_*.json``), as
``simcase.examples`` lists them."""

PLATE_MINDLIN_SQUARE = {'openphysics': '0.3',
 'name': 'Clamped steel square plate under pressure',
 'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 1, 'ymin': 0, 'ymax': 1}},
 'materials': {},
 'mesh': {'subdivision_count': [32, 32]},
 'physics': {'plate': {'type': 'mechanics.plate2d',
                       'youngs_modulus': '200 GPa',
                       'poisson_ratio': 0.3,
                       'thickness': '10 mm',
                       'supports': {'left': 'clamped', 'right': 'clamped', 'bottom': 'clamped', 'top': 'clamped'},
                       'gauge_pressure': '10 kPa'}}}

PLATE_ANGLE_PLY_CLAMPED = {'openphysics': '0.3',
 'name': 'Clamped [45/-45] angle-ply plate under pressure',
 'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 1, 'ymin': 0, 'ymax': 1}},
 'materials': {'m1': {'orthotropic': {'youngs_modulus': ['25 MPa', '1 MPa'],
                                      'poisson_ratio': 0.25,
                                      'shear_modulus': ['0.5 MPa', '0.5 MPa', '0.2 MPa'],
                                      'linear_expansion_coefficient': ['1e-6 1/K', '3e-6 1/K']}}},
 'mesh': {'subdivision_count': [64, 64]},
 'physics': {'plate': {'type': 'mechanics.plate2d',
                       'layers': [{'material': 'm1', 'thickness': '50 mm', 'rotation': '45 deg'},
                                  {'material': 'm1', 'thickness': '50 mm', 'rotation': '-45 deg'}],
                       'supports': {'left': 'clamped', 'right': 'clamped', 'bottom': 'clamped', 'top': 'clamped'},
                       'membrane_supports': {'left': 'fixed', 'right': 'fixed', 'bottom': 'fixed', 'top': 'fixed'},
                       'gauge_pressure': '1 Pa'}}}

SHELL_SCORDELIS_LO_ROOF = {'openphysics': '0.3',
 'name': 'Scordelis-Lo roof under self-weight',
 'geometry': {'length_unit': 'm',
              'depth': None,
              'domain': {'xmin': 0, 'xmax': 25, 'ymin': 0, 'ymax': 17.453292519943}},
 'materials': {},
 'mesh': {'subdivision_count': [32, 32]},
 'physics': {'roof': {'type': 'mechanics.shell3d',
                      'surface': {'type': 'cylinder', 'radius': '25 m'},
                      'youngs_modulus': '432 MPa',
                      'poisson_ratio': 0,
                      'thickness': '0.25 m',
                      'traction': ['0 Pa', '0 Pa', '-90 Pa'],
                      'held': {'left': ['uy', 'uz'], 'right': ['ux', 'ry', 'rz'], 'bottom': ['uy', 'rx', 'rz']},
                      'accept': {'W-SMALL-STRAIN': 'a linear benchmark: its deflection is 1.2 thicknesses, and'
                                                   ' a finite-deformation model gives 0.843 of it'}}}}

SHELL_CROSS_PLY_PANEL = {'openphysics': '0.3',
 'name': 'Clamped cross-ply cylindrical panel under pressure',
 'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 0.2, 'ymin': -0.05, 'ymax': 0.05}},
 'materials': {'cfrp': {'orthotropic': {'youngs_modulus': ['140 GPa', '10 GPa'],
                                        'poisson_ratio': 0.3,
                                        'shear_modulus': ['5 GPa', '5 GPa', '3.5 GPa']}}},
 'mesh': {'subdivision_count': [32, 32]},
 'physics': {'panel': {'type': 'mechanics.shell3d',
                       'surface': {'type': 'cylinder', 'radius': '0.1 m'},
                       'layers': [{'material': 'cfrp', 'thickness': '0.25 mm', 'rotation': '0 deg'},
                                  {'material': 'cfrp', 'thickness': '0.25 mm', 'rotation': '90 deg'}],
                       'material_axis': [1, 0.5, 0],
                       'gauge_pressure': '20 kPa',
                       'held': {'left': ['clamped'],
                                'right': ['clamped'],
                                'bottom': ['clamped'],
                                'top': ['clamped']}}}}

_GRAPHITE = {'orthotropic': {'youngs_modulus': ['181 GPa', '10.3 GPa'], 'poisson_ratio': 0.28,
                             'shear_modulus': ['7.17 GPa', '7.17 GPa', '3 GPa'],
                             'linear_expansion_coefficient': ['0.02 ppm/K', '22.5 ppm/K']},
             'strength': {'longitudinal_tensile_strength': '1500 MPa', 'longitudinal_compressive_strength': '1500 MPa',
                          'transverse_tensile_strength': '40 MPa', 'transverse_compressive_strength': '246 MPa',
                          'in_plane_shear_strength': '68 MPa'}}


def _plies(*angles, thickness='0.125 mm'):
    return [{'material': 'graphite_epoxy', 'thickness': thickness, 'rotation': f'{a} deg'} for a in angles]


PLATE_LAMINATE_RESERVE = {'openphysics': '0.3',
 'name': 'Quasi-isotropic plate under pressure: reserve factors',
 'geometry': {'length_unit': 'mm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 100, 'ymin': 0, 'ymax': 100}},
 'materials': {'graphite_epoxy': _GRAPHITE,
               'skin': {'laminate': {'symmetry': 'symmetric', 'plies': _plies(0, 45, -45, 90)}}},
 'mesh': {'subdivision_count': [24, 24]},
 'physics': {'plate': {'type': 'mechanics.plate2d', 'laminate': 'skin', 'failure': {'criterion': 'tsai_wu'},
                       'supports': {'left': 'clamped', 'right': 'clamped', 'bottom': 'clamped', 'top': 'clamped'},
                       'membrane_supports': {'left': 'fixed', 'right': 'fixed', 'bottom': 'fixed', 'top': 'fixed'},
                       'gauge_pressure': '20 kPa', 'temperature_change': '-100 K'}}}

SHELL_LAMINATE_CYLINDER = {'openphysics': '0.3',
 'name': 'Pressurised [0/90] cylinder panel: governing ply',
 'geometry': {'length_unit': 'mm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 200, 'ymin': -50, 'ymax': 50}},
 'materials': {'graphite_epoxy': _GRAPHITE,
               'wall': {'laminate': {'symmetry': 'symmetric', 'plies': _plies(0, 90)}}},
 'mesh': {'subdivision_count': [48, 32]},
 'physics': {'panel': {'type': 'mechanics.shell3d', 'surface': {'type': 'cylinder', 'radius': '100 mm'},
                       'laminate': 'wall', 'material_axis': [1, 0, 0], 'failure': {'criterion': 'maximum_stress'},
                       'gauge_pressure': '-100 kPa',
                       'held': {'left': ['clamped'], 'right': ['clamped'], 'bottom': ['clamped'],
                                'top': ['clamped']}}}}

SHELL_PLY_DISCOUNT_PANEL = {'openphysics': '0.3',
 'name': 'Clamped [0/90] sheet under pressure: first ply to collapse',
 'geometry': {'length_unit': 'mm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 50, 'ymin': 0, 'ymax': 50}},
 'materials': {'graphite_epoxy': _GRAPHITE,
               'sheet': {'laminate': {'symmetry': 'symmetric', 'plies': _plies(0, 90, thickness='0.5 mm')}}},
 'mesh': {'subdivision_count': [8, 8]},
 'physics': {'sheet': {'type': 'mechanics.shell3d', 'surface': {'type': 'plane'}, 'laminate': 'sheet',
                       'material_axis': [1, 0, 0], 'failure': {'criterion': 'maximum_stress'}, 'gauge_pressure': '1 MPa',
                       'held': {'left': ['clamped'], 'right': ['clamped'], 'bottom': ['clamped'],
                                'top': ['clamped']},
                       'accept': {
                           'W-ULTIMATE-LOAD-MESH': 'a coarse mesh to show the order in which plies fail: 24 x 24 '
                                                   'cells give an ultimate load factor of 4.74 instead of 5.93, '
                                                   '20 % less, so the value is no strength',
                           'W-DEFLECTION-LARGE': 'at collapse the sheet moves by 3.4 thicknesses; the example '
                                                 'shows the ply-discount path, not the pressure a real sheet carries',
                           'W-PLATE-MESH': 'the same coarse mesh: 32 x 32 cells make the sheet 20 % stiffer before '
                                           'its first ply fails',
                           'W-EDGE-STRESS': 'the same coarse mesh: beside the clamped sides the first ply fails at '
                                            'about 1.2 times the load instead of 1.64, 29 % lower'}}},
 'study': {'type': 'ply_discount', 'matrix_stiffness_retention': 0.3, 'fiber_stiffness_retention': 0.001,
           'load_factor_window': 0.02}}
