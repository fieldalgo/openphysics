# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped 3D flow examples (``examples/simcase/flow_duct_*3d*.json``), as ``simcase.examples`` lists them.

A square duct along z, side 1 mm, meshed on the meshine.extrude route (its sides are left, right, bottom, top, z0 and
z1). The inlet z0 is written before the walls, so the edges where they meet carry the inlet velocity (the shared-point
rule of ``simcase.flow3d``) and the inlet carries the full flow rate U a^2; the outlet z1 is a zero traction."""

_WALL = ['0 m/s', '0 m/s', '0 m/s']


def _duct(name, length, physics, materials):
    return {'openphysics': '0.3',
            'name': name,
            'geometry': {'version': 1,
                         'components': {'duct': {'dimension': '3d',
                                                 'length_unit': 'mm',
                                                 'domain': {'xmin': 0, 'xmax': 1, 'ymin': 0, 'ymax': 1,
                                                            'zmin': 0, 'zmax': length},
                                                 'background': {'material': None},
                                                 'features': [{'name': 'fluid', 'type': 'layers', 'z0': 0,
                                                               'layers': [{'name': 'fluid', 'thickness': length,
                                                                           'material': 'water'}]}]}}},
            'materials': materials,
            'physics': {'flow': physics},
            'mesh': {'element_size': '0.25 mm'},
            'study': {'type': 'single'},
            'results': {'save_fields': True, 'plots': False}}


FLOW_DUCT_STOKES3D = _duct(
    'Creeping flow in a square duct (3D)', 6,
    {'type': 'flow.stokes3d',
     'prescribed_velocity': {'z0': ['0 m/s', '0 m/s', '1 mm/s'], 'left': _WALL, 'right': _WALL, 'bottom': _WALL,
                             'top': _WALL},
     'traction': {'z1': ['0 Pa', '0 Pa', '0 Pa']}},
    {'water': {'dynamic_viscosity': '1e-3 Pa s', 'source': 'document value'}})

FLOW_DUCT_NAVIER_STOKES3D = _duct(
    'Entry flow in a square duct at Re 10 (3D steady Navier-Stokes)', 8,
    {'type': 'flow.navier_stokes3d',
     'prescribed_velocity': {'z0': ['0 m/s', '0 m/s', '10 mm/s'], 'left': _WALL, 'right': _WALL, 'bottom': _WALL,
                             'top': _WALL},
     'traction': {'z1': ['0 Pa', '0 Pa', '0 Pa']}},
    {'water': {'dynamic_viscosity': '1e-3 Pa s', 'mass_density': '1000 kg/m^3', 'source': 'document value'}})

#: the Navier-Stokes duct with the iterative solver (GMRES with an AMG velocity block); it needs PyAMG
FLOW_DUCT_NAVIER_STOKES3D_GMRES = _duct(
    'Entry flow in a square duct at Re 10, iterative solve (3D steady Navier-Stokes, GMRES)', 8,
    {**FLOW_DUCT_NAVIER_STOKES3D['physics']['flow'], 'solver': 'gmres'},
    FLOW_DUCT_NAVIER_STOKES3D['materials'])
