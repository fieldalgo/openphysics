# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped plate and shell examples (``examples/simcase/plate_*.json`` and ``shell_*.json``), as
``simcase.examples`` lists them."""

PLATE_MINDLIN_SQUARE = {'openphysics': '0.3',
 'name': 'Clamped steel square plate under pressure',
 'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 1, 'ymin': 0, 'ymax': 1}},
 'materials': {},
 'mesh': {'subdivision_count': [16, 16]},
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
                      'held': {'left': ['uy', 'uz'], 'right': ['ux', 'ry', 'rz'], 'bottom': ['uy', 'rx', 'rz']}}}}

SHELL_CROSS_PLY_PANEL = {'openphysics': '0.3',
 'name': 'Clamped cross-ply cylindrical panel under pressure',
 'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 0.2, 'ymin': -0.05, 'ymax': 0.05}},
 'materials': {'cfrp': {'orthotropic': {'youngs_modulus': ['140 GPa', '10 GPa'],
                                        'poisson_ratio': 0.3,
                                        'shear_modulus': ['5 GPa', '5 GPa', '3.5 GPa']}}},
 'mesh': {'subdivision_count': [16, 16]},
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
