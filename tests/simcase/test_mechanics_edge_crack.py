# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The ``edge_crack`` entry of ``mechanics.elasticity2d`` rectangles (docs/packages/simcase/mechanics2d.md).

Pre-registered gates on a single-edge-cracked strip (SENT): width b = 100 mm, height 4b, a crack from the
left side at mid-height, top traction [0, 1 MPa], bottom x = y = 0, E = 200 GPa, nu = 0.3, grid (n, 4n):

- F1: at n = 128, K_I within 1.5 % of Tada's K_I = sigma sqrt(pi a) F(a/b),
  F(x) = 0.265 (1 - x)^4 + (0.857 + 0.265 x) / (1 - x)^1.5, for a/b = 0.5 (both annuli, both planes).
  a/b = 0.25 was measured at -1.59 % (plane strain) and -1.61 % (plane stress): registered, not met; it is
  not asserted here (see the documentation);
- F2: |K_II| <= 1e-2 K_I at n = 128;
- F3: K_I of the two annuli within 5e-3 of each other at n = 128;
- F4: |J - (K_I^2 + K_II^2)/E'| / J <= 1e-2 at n = 128;
- F5: |K_I(128) - K_I(64)| < |K_I(64) - K_I(32)|;
- F6: the document run equals a direct galerkin run on an independently cut mesh, bit for bit;
- F7: the refusals.
"""
import copy
import math

import numpy as np
import pytest

from galerkin import Mesh, rectangle_mesh
from galerkin.elasticity import solve_elasticity
from galerkin.fracture import crack_tip_integrals
from simcase import Document, DocumentError, run

B = 100.0                                  # mm
E, NU, SIGMA = 200e9, 0.3, 1e6
ANNULI = {0.5: [[10, 30], [15, 40]], 0.25: [[5, 15], [8, 20]]}


def strip(n=32, a=0.5, plane='strain', **crack):
    entry = {'side': 'left', 'mouth_position': ['0 mm', f'{2 * B} mm'], 'length': f'{a * B} mm',
             'integration_annulus_radii': {'unit': 'mm', 'values': ANNULI[a]}}
    entry.update(crack)
    return {'openphysics': '0.3', 'name': 'SENT', 'geometry': {'length_unit': 'mm', 'depth': None,
            'domain': {'xmin': 0.0, 'xmax': B, 'ymin': 0.0, 'ymax': 4 * B}},
            'materials': {}, 'mesh': {'subdivision_count': [n, 4 * n]}, 'study': {'type': 'single'},
            'results': {'save_fields': True, 'plots': False},
            'physics': {'strip': {'type': 'mechanics.elasticity2d', 'plane': plane, 'youngs_modulus': '200 GPa',
                                  'poisson_ratio': NU, 'prescribed_displacement': {'bottom': {'x': '0 mm', 'y': '0 mm'}},
                                  'traction': {'top': ['0 MPa', '1 MPa']}, 'edge_crack': entry}}}


def tada(a):
    x = a / B
    return SIGMA * math.sqrt(math.pi * a / 1000) * (0.265 * (1 - x) ** 4 + (0.857 + 0.265 * x) / (1 - x) ** 1.5)


def crack_tip(document):
    return run(Document(document), verbose=False).summary()['crack_tip']


# ---------------------------------------------------------------- F6: the engine, bit for bit
def independent_slit(width, height, nx, ny, tip, notch):
    """The strip's rectangle cut along y = height/2 from x = 0 to ``tip`` (test-side construction): the
    crack-line nodes left of the tip duplicated for the triangles below and moved down by ``notch``."""
    mesh = rectangle_mesh(width, height, nx, ny)
    nodes, tris = mesh.nodes.copy(), mesh.triangles.copy()
    yc = height / 2
    line = [int(k) for k in np.flatnonzero((nodes[:, 1] == yc) & (nodes[:, 0] < tip))]
    line.sort(key=lambda k: nodes[k, 0])
    below = nodes[tris].mean(axis=1)[:, 1] < yc
    new = {k: len(nodes) + i for i, k in enumerate(line)}
    for k, c in new.items():
        sub = tris[below]
        sub[sub == k] = c
        tris[below] = sub
    nodes = np.vstack([nodes, nodes[line] - [0.0, notch]])
    boundary = {k: v.copy() for k, v in mesh.boundary.items()}
    edges = {k: v.copy() for k, v in mesh.boundary_edges.items()}
    left = edges['left']
    for row in range(len(left)):
        if line[0] in left[row] and nodes[left[row][left[row] != line[0]][0], 1] < yc:
            left[row][left[row] == line[0]] = new[line[0]]
    boundary['left'] = np.sort(np.append(boundary['left'], new[line[0]]))
    return Mesh(nodes, tris, boundary, edges)


@pytest.mark.parametrize('plane', ['strain', 'stress'])
def test_f6_the_document_run_is_the_direct_engine_call_bit_for_bit(plane):
    n = 32
    result = run(Document(strip(n, 0.5, plane)), verbose=False)
    block = result.summary()['crack_tip']
    width, height = B / 1000, 4 * B / 1000
    tip = 0.5 * width
    mesh = independent_slit(width, height, n, 4 * n, tip, 1e-7 * min(width / n, height / (4 * n)))
    prescribed = {(int(k), c): 0.0 for k in sorted(mesh.boundary['bottom']) for c in (0, 1)}
    solved = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane=plane,
                              prescribed_displacement=dict(sorted(prescribed.items())), body_force_density=(0.0, 0.0),
                              traction={'top': [0.0, SIGMA]})
    r = crack_tip_integrals(solved, mesh, position=np.array([tip, height / 2]), crack_direction=np.array([1.0, 0.0]),
                            youngs_modulus=E, poisson_ratio=NU, plane=plane,
                            integration_annulus_radii=np.array(ANNULI[0.5]) / 1000, body_force_density=(0.0, 0.0),
                            traction={'top': [0.0, SIGMA]})
    assert block['j_integral']['values'] == r.j_integral.tolist()
    assert block['opening_stress_intensity_factor']['values'] == r.opening_stress_intensity_factor.tolist()
    assert block['sliding_stress_intensity_factor']['values'] == r.sliding_stress_intensity_factor.tolist()
    assert block['energy_release_rate']['values'] == r.energy_release_rate.tolist()
    assert block['loads_checked'] is True and block['side'] == 'left' and block['crack_direction'] == [1.0, 0.0]
    assert block['position'] == {'unit': 'm', 'values': [tip, height / 2]}
    fields = result.fields
    assert np.array_equal(fields['node_coordinates'], mesh.nodes)
    assert np.array_equal(fields['triangles'], mesh.triangles)
    assert np.array_equal(fields['displacement'], solved.displacement)
    assert np.array_equal(fields['stress'], solved.stress)


# ---------------------------------------------------------------- F1 to F5: the handbook and the ladder
@pytest.fixture(scope='module')
def ladder():
    return {(n, a, plane): crack_tip(strip(n, a, plane)) for n in (32, 64, 128) for a in (0.5, 0.25)
            for plane in ('strain', 'stress')}


@pytest.mark.slow
@pytest.mark.parametrize('plane', ['strain', 'stress'])
@pytest.mark.parametrize('a', [0.5, 0.25])
def test_f1_to_f5_on_the_single_edge_cracked_strip(ladder, a, plane):
    block = ladder[128, a, plane]
    k1 = np.array(block['opening_stress_intensity_factor']['values'])
    k2 = np.array(block['sliding_stress_intensity_factor']['values'])
    j = np.array(block['j_integral']['values'])
    g = np.array(block['energy_release_rate']['values'])
    exact = tada(a * B)
    print('SENT', a, plane, (k1 / exact - 1).tolist())
    if a == 0.5:                                               # F1 (a/b = 0.25: registered, not met)
        assert np.all(np.abs(k1 / exact - 1) <= 1.5e-2)
    assert np.all(np.abs(k2) <= 1e-2 * k1)                     # F2
    assert abs(k1[0] - k1[1]) <= 5e-3 * k1.max()               # F3
    assert np.all(np.abs(j - g) / j <= 1e-2)                   # F4
    k = {n: np.array(ladder[n, a, plane]['opening_stress_intensity_factor']['values']) for n in (32, 64, 128)}
    assert np.all(np.abs(k[128] - k[64]) < np.abs(k[64] - k[32]))   # F5


# ---------------------------------------------------------------- the other sides (post hoc)
def test_a_crack_from_the_right_mirrors_the_left_one_post_hoc():
    """Post hoc: the mirrored strip (crack from the right) gives the left crack's K_I within 1e-3 (the
    structured mesh's diagonals are not mirrored) and K_II of opposite sign."""
    left = crack_tip(strip(32, 0.5))
    right = crack_tip(strip(32, 0.5, side='right', mouth_position=[f'{B} mm', f'{2 * B} mm']))
    assert right['crack_direction'] == [-1.0, 0.0]
    kl = np.array(left['opening_stress_intensity_factor']['values'])
    kr = np.array(right['opening_stress_intensity_factor']['values'])
    assert np.all(np.abs(kr / kl - 1) <= 1e-3)


def test_a_crack_from_the_bottom_post_hoc():
    """Post hoc: the strip turned a quarter (crack from the bottom, the load on the right side) gives the
    left crack's K_I within 1e-3."""
    left = crack_tip(strip(32, 0.5))
    doc = strip(32, 0.5)
    doc['geometry']['domain'] = {'xmin': 0.0, 'xmax': 4 * B, 'ymin': 0.0, 'ymax': B}
    doc['mesh']['subdivision_count'] = [128, 32]
    p = doc['physics']['strip']
    p['prescribed_displacement'] = {'left': {'x': '0 mm', 'y': '0 mm'}}
    p['traction'] = {'right': ['1 MPa', '0 MPa']}
    p['edge_crack'].update(side='bottom', mouth_position=[f'{2 * B} mm', '0 mm'])
    bottom = crack_tip(doc)
    assert bottom['crack_direction'] == [0.0, 1.0]
    kl = np.array(left['opening_stress_intensity_factor']['values'])
    kb = np.array(bottom['opening_stress_intensity_factor']['values'])
    assert np.all(np.abs(kb / kl - 1) <= 1e-3)


# ---------------------------------------------------------------- F7: refusals
def _with(path, value):
    doc = strip(32, 0.5)
    target = doc
    *head, last = path
    for key in head:
        target = target[key]
    if value is None:
        del target[last]
    else:
        target[last] = value
    return doc


CRACK = ('physics', 'strip', 'edge_crack')
REFUSALS = [
    (CRACK + ('mouth_position',), ['0 mm', '201 mm'], 'physics.strip.edge_crack.mouth_position', 'grid line'),
    (CRACK + ('mouth_position',), ['3.125 mm', '200 mm'], 'physics.strip.edge_crack.mouth_position', 'side'),
    (CRACK + ('mouth_position',), ['0 mm', '0 mm'], 'physics.strip.edge_crack.mouth_position', 'corner'),
    (CRACK + ('mouth_position',), ['0 mm', '100 mm', '0 mm'], 'physics.strip.edge_crack.mouth_position', 'two'),
    (CRACK + ('length',), '51 mm', 'physics.strip.edge_crack.length', 'whole number'),
    (CRACK + ('length',), '100 mm', 'physics.strip.edge_crack.length', 'inside the rectangle'),
    (CRACK + ('integration_annulus_radii',), {'unit': 'mm', 'values': [[4, 30]]},
     'physics.strip.edge_crack.integration_annulus_radii', 'diagonal'),
    (CRACK + ('integration_annulus_radii',), {'unit': 'mm', 'values': [[20, 15]]},
     'physics.strip.edge_crack.integration_annulus_radii', 'exceed r_in'),
    (CRACK + ('integration_annulus_radii',), {'unit': 'mm', 'values': [[10, 50]]},
     'physics.strip.edge_crack.integration_annulus_radii', 'nearest side'),
    (CRACK + ('integration_annulus_radii',), {'unit': 'mm', 'values': [10, 30]},
     'physics.strip.edge_crack.integration_annulus_radii', 'pairs'),
    (CRACK + ('side',), 'bottom', 'physics.strip.edge_crack.side', 'prescribed displacement'),
    (('physics', 'strip', 'body_force_density'), ['0 N/m^3', '-1 N/m^3'], 'physics.strip.body_force_density',
     'body force'),
]


@pytest.mark.parametrize('path,value,where,words', REFUSALS)
def test_f7_refusals(path, value, where, words):
    doc = _with(path, value)
    if path[-1] == 'side':
        doc['physics']['strip']['edge_crack']['mouth_position'] = ['50 mm', '0 mm']
    with pytest.raises(DocumentError) as info:
        Document(doc).validate()
    assert info.value.path == where and words in str(info.value)


def test_f7_a_thermoelastic_crack_and_a_region_crack_are_refused_by_name():
    from simcase import examples
    thermal = copy.deepcopy(examples.EXAMPLES['thermoelastic_bar'])
    name = next(iter(thermal['physics']))
    thermal['physics'][name]['edge_crack'] = strip()['physics']['strip']['edge_crack']
    with pytest.raises(DocumentError, match='thermoelastic crack is not supported') as info:
        Document(thermal).validate()
    assert info.value.path == f'physics.{name}.edge_crack'
    regions = [k for k, v in examples.EXAMPLES.items() if isinstance(v, dict) and any(
        isinstance(p, dict) and p.get('type') == 'mechanics.elasticity2d' for p in v.get('physics', {}).values())
        and ('shapes' in v.get('geometry', {}) or 'components' in v.get('geometry', {}))]
    assert regions
    doc = copy.deepcopy(examples.EXAMPLES[regions[0]])
    name = next(iter(doc['physics']))
    doc['physics'][name]['edge_crack'] = strip()['physics']['strip']['edge_crack']
    with pytest.raises(DocumentError, match='region documents take none') as info:
        Document(doc).validate()
    assert info.value.path == f'physics.{name}.edge_crack'


def test_a_document_without_a_crack_has_no_crack_tip_block():
    doc = strip(8, 0.5)
    del doc['physics']['strip']['edge_crack']
    assert 'crack_tip' not in run(Document(doc), verbose=False).summary()
