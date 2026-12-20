# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped driven 3D guide example (``examples/simcase/em_driven3d_dielectric_slab.json``), as
``simcase.examples`` lists it."""

EM_DRIVEN3D_DIELECTRIC_SLAB = {'openphysics': '0.3',
 'name': 'Rectangular waveguide with a lossy dielectric slab, TE10 scattering',
 'geometry': {'version': 1,
              'components': {'guide': {'dimension': '3d',
                                       'length_unit': 'mm',
                                       'domain': {'xmin': 0, 'xmax': 20, 'ymin': 0, 'ymax': 10, 'zmin': 0, 'zmax': 40},
                                       'background': {'material': 'physmat:vacuum'},
                                       'features': [{'name': 'slab',
                                                     'type': 'box',
                                                     'xmin': 0,
                                                     'xmax': 20,
                                                     'ymin': 0,
                                                     'ymax': 10,
                                                     'zmin': 15,
                                                     'zmax': 25,
                                                     'material': 'dielectric'}],
                                       'selections': {'port_in': {'boundary': 'domain.z0'},
                                                      'port_out': {'boundary': 'domain.z1'}}}}},
 'materials': {'dielectric': {'relative_permittivity': {'re': 2.2, 'im': 0.02}}},
 'physics': {'guide': {'type': 'em.driven3d',
                       'frequency': '10 GHz',
                       'ports': ['port_in', 'port_out'],
                       'element_order': 2}},
 'mesh': {'element_size': '5 mm'}}
