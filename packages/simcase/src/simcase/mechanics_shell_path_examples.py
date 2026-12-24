# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped shell load path (``examples/simcase/shell_roof_snap_through.json``), as ``simcase.examples`` lists it."""

#: a quarter of the hinged roof of Sze, Liu and Lo (2004): 1500 N at its middle, a quarter of that on this quarter
SHELL_ROOF_SNAP_THROUGH = {'openphysics': '0.3',
 'name': 'Snap-through of a hinged cylindrical roof',
 'geometry': {'length_unit': 'mm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 254, 'ymin': 0, 'ymax': 254}},
 'materials': {},
 'mesh': {'subdivision_count': [12, 12]},
 'physics': {'roof': {'type': 'mechanics.shell_large_displacement3d',
                      'surface': {'type': 'cylinder', 'radius': '2540 mm'},
                      'youngs_modulus': '3.10275 GPa',
                      'poisson_ratio': 0.3,
                      'thickness': '6.35 mm',
                      'held': {'left': ['ux', 'ry', 'rz'], 'bottom': ['uy', 'rx', 'rz'],
                               'top': ['ux', 'uy', 'uz', 'ry', 'rz']},
                      'point_forces': [{'position': ['0 mm', '0 mm', '2540 mm'], 'force': ['0 N', '0 N', '-375 N']}],
                      'path': {'control': 'arc_length',
                               'arc_length': {'initial_load_factor': 0.1, 'stop_load_factor': 1}},
                      'accept': {'W-LOAD-ABOVE-LIMIT': 'the published test of the snap: the roof is loaded past its '
                                                       'limit on purpose'}}}}
