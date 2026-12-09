# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Both grounded planes of the two-ground rectangle split into x bands.

Bit identity of the edges result, closed relations per plane and refusals. The volume comparison
of the band values is the openphysics-lab study "ground bands of the two-ground planes"
(2026-12-09); these tests check only relations that hold for any correct implementation.
"""
from functools import cache

import numpy as np
import pytest
from galerkin import laplace_two_ground as tg
from galerkin import panel_electrostatics as pe

MM, T = 1e-3, 35e-6
BOX = (6 * MM, 3 * MM)


def rect(x0, y0, width):
    return np.array([[x0, y0], [x0 + width, y0], [x0 + width, y0 + T], [x0, y0 + T]])


SINGLE = [rect(BOX[0] / 2 - .15 * MM, .2 * MM, .3 * MM)]
PAIR = [rect(BOX[0] / 2 - .4 * MM, .2 * MM, .3 * MM), rect(BOX[0] / 2 + .1 * MM, .2 * MM, .3 * MM)]
SINGLE_BREAKS = np.array([2.25, 2.65, 2.85, 3.15, 3.35, 3.75]) * MM
PAIR_BREAKS = np.array([2.0, 2.4, 2.6, 2.9, 3.1, 3.4, 3.6, 4.0]) * MM


def case(name):
    return (SINGLE, SINGLE_BREAKS) if name == 'single' else (PAIR, PAIR_BREAKS)


@cache
def constant(name):
    polygons, breaks = case(name)
    kwargs = {'width': BOX[0], 'height': BOX[1], 'panels_per_edge': 32}
    return (tg.solve_two_ground_rectangle_ground_bands(polygons, ground_breaks=breaks, **kwargs),
            tg.solve_two_ground_rectangle_edges(polygons, **kwargs))


@cache
def corner(name):
    polygons, breaks = case(name)
    kwargs = {'width': BOX[0], 'height': BOX[1], 'panels_per_edge': 64}
    return (tg.solve_two_ground_corner_rectangle_ground_bands(polygons, ground_breaks=breaks, **kwargs),
            tg.solve_two_ground_corner_rectangle_edges(polygons, ground_modes=512, **kwargs))


RESULTS = [(constant, 'single'), (constant, 'pair'), (corner, 'single'), (corner, 'pair')]


def assert_same(left, right):
    for name in left.whole.__dataclass_fields__:
        assert np.array_equal(getattr(left.whole, name), getattr(right.whole, name)), name
    for name in ('edge_owners', 'edge_starts', 'edge_ends', 'edge_current_gram', 'edge_current_integrals'):
        assert np.array_equal(getattr(left, name), getattr(right, name)), name
    assert left.partition_error == right.partition_error


@pytest.mark.parametrize('solver,name', RESULTS)
def test_edges_result_is_bit_identical_and_bands_partition_each_plane(solver, name):
    bands, edges = solver(name)
    assert_same(bands.edges, edges)
    n = len(edges.whole.capacitance_per_permittivity)
    count = len(case(name)[1]) + 1
    assert bands.band_current_gram.shape == (2, count, n, n)
    assert bands.band_current_integrals.shape == (2, count, n)
    for plane in range(2):
        whole = edges.whole.current_gram[n + plane]
        scale = np.sqrt(np.outer(np.diag(whole), np.diag(whole)))
        assert np.max(abs(bands.band_current_gram[plane].sum(axis=0) - whole) / scale) <= 1e-12
        assert np.max(abs(bands.band_current_integrals[plane].sum(axis=0)
                          - edges.whole.current_integrals[n + plane])) <= 1e-12
        for gram in bands.band_current_gram[plane]:
            assert np.array_equal(gram, gram.T)
            assert np.linalg.eigvalsh(gram).min() >= -1e-10 * np.trace(gram)
    assert np.allclose(bands.band_current_integrals.sum(axis=(0, 1)), -1, rtol=0, atol=1e-10)
    assert bands.band_partition_error <= 1e-12 and bands.band_refinement_error <= 1e-10
    assert bands.band_starts[0] == 0 and bands.band_ends[-1] == pytest.approx(BOX[0], rel=1e-15)
    assert np.array_equal(bands.band_starts[1:], bands.band_ends[:-1])
    assert not bands.band_current_gram.flags.writeable


@pytest.mark.parametrize('solver', [constant, corner])
def test_mirror_bands_of_the_centred_strip_agree(solver):
    bands, _ = solver('single')
    gram = bands.band_current_gram[:, :, 0, 0]
    assert np.max(abs(gram - gram[:, ::-1]) / gram) <= 1e-8
    integral = bands.band_current_integrals[:, :, 0]
    assert np.max(abs(integral - integral[:, ::-1])) <= 1e-10


def test_constant_and_corner_bands_agree_far_from_the_corners():
    # The planes are far from the strip corners: the two discretizations agree on every band.
    fine, coarse = corner('single')[0].band_current_gram, constant('single')[0].band_current_gram
    assert np.max(abs(fine - coarse) / fine) <= 1e-4


def test_coarse_corner_series_is_refused_not_returned():
    # 256 modes checked against 128 leave about 1e-7 of a band's scale for this strip: refused.
    with pytest.raises(ValueError, match='refinement did not converge'):
        tg.solve_two_ground_corner_rectangle_ground_bands(SINGLE, width=BOX[0], height=BOX[1], panels_per_edge=64,
                                                          ground_modes=256, ground_breaks=SINGLE_BREAKS)


def test_public_box_size_wrappers_match_the_internal_functions():
    bands = pe.solve_two_ground_rectangle_ground_bands(SINGLE, box_size=BOX, ground_breaks=SINGLE_BREAKS,
                                                       panels_per_edge=32)
    assert np.array_equal(bands.band_current_gram, constant('single')[0].band_current_gram)
    corner_bands = pe.solve_two_ground_corner_rectangle_ground_bands(SINGLE, box_size=BOX,
                                                                     ground_breaks=SINGLE_BREAKS, panels_per_edge=64)
    assert np.array_equal(corner_bands.band_current_gram, corner('single')[0].band_current_gram)


@pytest.mark.parametrize('breaks', [
    [], [0.0], [BOX[0]], [3 * MM, 2 * MM], [3 * MM, 3 * MM], [np.nan], 'abc', [[1 * MM]], [1 * MM] * 65,
    list(np.linspace(.1, 5.9, 65) * MM)])
def test_invalid_breaks_are_refused(breaks):
    with pytest.raises(ValueError, match='ground_breaks'):
        tg.solve_two_ground_rectangle_ground_bands(SINGLE, width=BOX[0], height=BOX[1], ground_breaks=breaks,
                                                   panels_per_edge=8)
    with pytest.raises(ValueError, match='ground_breaks'):
        tg.solve_two_ground_corner_rectangle_ground_bands(SINGLE, width=BOX[0], height=BOX[1], ground_breaks=breaks,
                                                          panels_per_edge=16)
