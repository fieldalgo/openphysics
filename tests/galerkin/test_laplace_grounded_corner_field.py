# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Grounded-bottom corner-power panels: volume references, extrapolation, invariants and refusals.

The volume references are the stored values of ``benchmarks/panel_edge_currents_volume.md``
(scikit-fem quadratic structured grid, corner-tail fit and level extrapolation; not rerun here):
each face value ``v`` with its uncertainty ``U_vol``. The pass criterion of the openphysics-lab
study (grounded corner panel, 2026-12-06), fixed before its results, is that every one of the 28
microstrip face entries at 64 subdivisions lies within ``U_vol`` of ``v``; the extrapolated solve
(the default) met it with the largest error/U_vol ratio 0.48 (Linux, Python 3.13.18, NumPy 2.5.3),
the single solve did not (wide faces up to 2.0e-3, one entry outside ``U_vol``).
"""
from functools import lru_cache
from pathlib import Path
import re

import numpy as np
import pytest

from galerkin.laplace_boundary import solve_grounded_corner_rectangle_edges as solve

MM, T = 1e-3, 35e-6
BOX = (6 * MM, 3 * MM)
FACES = ('bottom', 'right', 'top', 'left')
BENCHMARK = Path(__file__).resolve().parents[2] / 'benchmarks' / 'panel_edge_currents_volume.md'


def rect(x0, y0, width):
    return np.array([[x0, y0], [x0 + width, y0], [x0 + width, y0 + T], [x0, y0 + T]])


CASES = {'microstrip': [rect(BOX[0] / 2 - .15 * MM, .2 * MM, .3 * MM)],
         'coupled microstrip': [rect(BOX[0] / 2 - .4 * MM, .2 * MM, .3 * MM),
                                rect(BOX[0] / 2 + .1 * MM, .2 * MM, .3 * MM)]}


def relative(a, b):
    a, b = np.asarray(a), np.asarray(b)
    delta, scale = abs(a - b), np.maximum(abs(a), abs(b))
    assert np.isfinite(delta).all()
    return float(np.max(np.divide(delta, scale, out=np.zeros_like(delta), where=scale != 0)))


def references():
    """Face entries of the benchmark's Results tables: (case, conductor, face, i, j) -> (v, U_vol)."""
    out, section = {}, None
    for line in BENCHMARK.read_text(encoding='utf-8').splitlines():
        if line.startswith('### '):
            section = line[4:].strip()
        m = re.match(r'\| (\d) (bottom|right|top|left) \((\d), (\d)\) \|(.*)', line)
        if m and section in CASES:
            cells = [c.strip() for c in m.group(5).split('|')]
            out[(section, int(m.group(1)), m.group(2), int(m.group(3)), int(m.group(4)))] = (
                float(cells[2]), float(cells[3].split()[0]))
    return out


def calculated(name, count=64, extrapolate=True):
    # Normalize the cache key: calculated(n) and calculated(n, 64, True) are the same solve.
    return _calculated(name, count, extrapolate)


@lru_cache(maxsize=16)
def _calculated(name, count, extrapolate):
    return solve(CASES[name], width=BOX[0], height=BOX[1], panels_per_edge=count, extrapolate=extrapolate)


@pytest.mark.parametrize('name', list(CASES))
def test_extrapolated_faces_within_stored_volume_uncertainty(name, record_property):
    refs = {k: v for k, v in references().items() if k[0] == name}
    assert len(refs) == {'microstrip': 4, 'coupled microstrip': 24}[name]
    result, worst = calculated(name), 0.0
    for (_, conductor, face, i, j), (v, u) in refs.items():
        value = result.edge_current_gram[4 * conductor + FACES.index(face), i, j]
        assert abs(value - v) <= u, (conductor, face, i, j, value, v, u)
        worst = max(worst, abs(value - v) / u)
    assert worst <= .6                                    # measured 0.30 (single), 0.48 (coupled)
    record_property('grounded_corner_volume', f'{name}: largest |G64 - v|/U_vol {worst:.3f}')


@pytest.mark.parametrize('name', list(CASES))
def test_extrapolation_is_two_fine_minus_coarse_of_the_single_solves(name):
    combined = calculated(name)
    coarse, fine = calculated(name, 64, False), calculated(name, 128, False)
    for get in (lambda r: r.whole.capacitance_per_permittivity, lambda r: r.whole.current_gram,
                lambda r: r.whole.current_integrals, lambda r: r.edge_current_gram,
                lambda r: r.edge_current_integrals):
        np.testing.assert_allclose(get(combined), 2 * get(fine) - get(coarse), rtol=1e-14, atol=1e-14)
    assert np.array_equal(combined.edge_starts, coarse.edge_starts)
    assert np.array_equal(combined.edge_ends, fine.edge_ends)
    assert combined.whole.panel_count == fine.whole.panel_count


def test_extrapolated_change_with_subdivisions():
    a, b = calculated('microstrip', 64), calculated('microstrip', 128)
    # the lab study's criterion 2 (1e-3) on the single microstrip; measured 1.2e-4
    assert relative(a.edge_current_gram, b.edge_current_gram) <= 1e-3
    assert relative(a.whole.capacitance_per_permittivity, b.whole.capacitance_per_permittivity) <= 1e-5


@pytest.mark.parametrize('name', list(CASES))
@pytest.mark.parametrize('extrapolate', [True, False])
def test_partition_conservation_gates_and_psd(name, extrapolate):
    r = calculated(name, 64, extrapolate)
    n = len(CASES[name])
    assert r.whole.panel_count == 4 * n * ((128 if extrapolate else 64) - 6)
    assert r.whole.condition_bound < 1e10
    for field in ('reciprocity_error', 'residual_error', 'current_error',
                  'matrix_refinement_error', 'ground_refinement_error'):
        assert getattr(r.whole, field) <= 1e-10, field
    assert r.partition_error <= 1e-10
    assert r.whole.current_gram.shape == (n + 1, n, n) and r.edge_current_gram.shape == (4 * n, n, n)
    for owner in range(n):
        selected = r.edge_owners == owner
        assert relative(r.edge_current_gram[selected].sum(axis=0), r.whole.current_gram[owner]) <= 1e-10
        np.testing.assert_allclose(r.edge_current_integrals[selected].sum(axis=0), np.eye(n)[owner],
                                   rtol=0, atol=1e-10)
    np.testing.assert_allclose(r.whole.current_integrals.sum(axis=0), 0, rtol=0, atol=1e-10)
    for part in np.concatenate((r.whole.current_gram, r.edge_current_gram)):
        assert relative(part, part.T) <= 1e-10
        assert np.min(np.linalg.eigvalsh(part)) >= -1e-10 * np.max(abs(part))
    np.linalg.cholesky(r.whole.capacitance_per_permittivity)


def test_mirror_faces_of_the_centred_strip():
    r = calculated('microstrip')
    assert relative(r.edge_current_gram[1], r.edge_current_gram[3]) <= 1e-10


def test_coupled_pair_reflection_swaps_conductors_and_faces():
    polygons = [np.column_stack((BOX[0] - p[::-1, 0], p[::-1, 1]))[[1, 0, 3, 2]]
                for p in CASES['coupled microstrip'][::-1]]
    a = calculated('coupled microstrip', 16)
    b = solve(polygons, width=BOX[0], height=BOX[1], panels_per_edge=16)
    # reflected conductor 1 is original conductor 0; its right/left faces are the original left/right
    order = [4 + f for f in (0, 3, 2, 1)] + [f for f in (0, 3, 2, 1)]
    assert relative(b.whole.capacitance_per_permittivity[::-1, ::-1], a.whole.capacitance_per_permittivity) <= 1e-10
    assert relative(b.edge_current_gram[order][:, ::-1, ::-1], a.edge_current_gram) <= 1e-10


@pytest.mark.parametrize('scale', [2. ** -20, 2. ** 20])
def test_physical_scale(scale):
    expected = calculated('microstrip', 16)
    r = solve([p * scale for p in CASES['microstrip']], width=BOX[0] * scale, height=BOX[1] * scale,
              panels_per_edge=16)
    assert relative(r.whole.capacitance_per_permittivity, expected.whole.capacitance_per_permittivity) <= 1e-10
    assert relative(scale * r.edge_current_gram, expected.edge_current_gram) <= 1e-10
    assert relative(scale * r.whole.current_gram, expected.whole.current_gram) <= 1e-10
    assert relative(r.edge_starts / scale, expected.edge_starts) <= 1e-12


def test_immutable_result():
    r = calculated('microstrip', 16)
    for value in (r.edge_current_gram, r.edge_current_integrals, r.edge_starts, r.whole.current_gram,
                  r.whole.capacitance_per_permittivity):
        with pytest.raises(ValueError):
            value[...] = 0


@pytest.mark.parametrize('option, value, message', [
    ('extrapolate', 1, 'extrapolate must be True or False'),
    ('extrapolate', None, 'extrapolate must be True or False'),
    ('panels_per_edge', 258, r'panels_per_edge must be an integer in \[16, 256\]'),
    ('panels_per_edge', 14, r'panels_per_edge must be an integer in \[16, 256\]'),
    ('panels_per_edge', 18.0, 'panels_per_edge must be an integer'),
    ('panels_per_edge', 17, 'must be even'),
    ('ground_modes', 63, r'ground_modes must be an integer in \[64, 4096\]'),
    ('ground_modes', 130, 'corner ground refinement/current conservation failed'),   # gate, no fallback
    ('ground_modes', 65, 'must be even'),
    ('interpolation_degree', 20, r'interpolation_degree must be an integer in \[24, 24\]'),
])
def test_invalid_options(option, value, message):
    kwargs = dict(width=BOX[0], height=BOX[1], panels_per_edge=16)
    kwargs[option] = value
    with pytest.raises(ValueError, match=message):
        solve(CASES['microstrip'], **kwargs)


def test_single_solve_admits_512_subdivisions_but_not_more():
    with pytest.raises(ValueError, match=r'panels_per_edge must be an integer in \[16, 512\]'):
        solve(CASES['microstrip'], width=BOX[0], height=BOX[1], panels_per_edge=514, extrapolate=False)


@pytest.mark.parametrize('polygons', [
    [],
    [rect(.1 * MM, .2 * MM, .3 * MM)],                                       # too close to the side wall
    [rect(BOX[0] / 2 - .15 * MM, 2.9 * MM, .3 * MM)],                        # too close to the top wall
    [rect(1 * MM + .5 * MM * k, .2 * MM, .3 * MM) for k in range(17)],       # 17 conductors
])
def test_invalid_geometry(polygons):
    with pytest.raises(ValueError):
        solve(polygons, width=BOX[0], height=BOX[1], panels_per_edge=16)


def test_panel_budget_of_the_finer_level_before_any_assembly(monkeypatch):
    from galerkin import _laplace_corner_field

    def assembled(*args, **kwargs):
        raise AssertionError('field assembled before the panel budget was checked')
    monkeypatch.setattr(_laplace_corner_field, 'half', assembled)
    four = [rect(2.65 * MM + .2 * MM * k, .2 * MM, .1 * MM) for k in range(4)]
    # coarse 4*4*(256-6) = 4000 panels is admitted, the 512-subdivision level (8096) is not
    with pytest.raises(ValueError, match='panel budget exceeds 4096'):
        solve(four, width=BOX[0], height=BOX[1], panels_per_edge=256)
    with pytest.raises(AssertionError, match='field assembled'):
        solve(four, width=BOX[0], height=BOX[1], panels_per_edge=256, extrapolate=False)


def test_coarse_extrapolation_that_loses_psd_is_refused_not_repaired():
    # A signal between two ground strips (grounded coplanar, 12 mm x 6 mm box). Some face Grams
    # are nearly rank one (scaled smallest eigenvalue about 1e-8); at 16 subdivisions the
    # extrapolated combination of 16 and 32 falls below -1e-10 and the gate refuses it.
    # Measured 2026-12-06: single solves at 16, 32, 64 and extrapolated 32 and 64 all pass.
    strips = [rect(x * MM, .2 * MM, w * MM) for x, w in ((5.85, .3), (5.15, .5), (6.35, .5))]
    box = (12 * MM, 6 * MM)
    with pytest.raises(ValueError, match='positive semidefinite'):
        solve(strips, width=box[0], height=box[1], panels_per_edge=16)
    solve(strips, width=box[0], height=box[1], panels_per_edge=16, extrapolate=False)
    r = solve(strips, width=box[0], height=box[1], panels_per_edge=32)
    assert r.partition_error <= 1e-10

