# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Grounded bottom split into x bands: bit identity of the edges result, closed relations and refusals.

The volume comparison of the band values is the openphysics-lab study "ground-plane bands"
(2026-12-08); these tests check only relations that hold for any correct implementation.
"""
from functools import cache

import numpy as np
import pytest
from galerkin import laplace_boundary as lb
from galerkin import panel_electrostatics as pe
from galerkin._laplace_ground_bands import band_values

MM, T = 1e-3, 35e-6
BOX = (6 * MM, 3 * MM)


def rect(x0, y0, width):
    return np.array([[x0, y0], [x0 + width, y0], [x0 + width, y0 + T], [x0, y0 + T]])


SINGLE = [rect(BOX[0] / 2 - .15 * MM, .2 * MM, .3 * MM)]
PAIR = [rect(BOX[0] / 2 - .4 * MM, .2 * MM, .3 * MM), rect(BOX[0] / 2 + .1 * MM, .2 * MM, .3 * MM)]
SINGLE_BREAKS = np.array([2.25, 2.65, 2.85, 3.15, 3.35, 3.75]) * MM
PAIR_BREAKS = np.array([2.0, 2.4, 2.6, 2.9, 3.1, 3.4, 3.6, 4.0]) * MM


@cache
def constant(case):
    polygons, breaks = (SINGLE, SINGLE_BREAKS) if case == 'single' else (PAIR, PAIR_BREAKS)
    bands = lb.solve_grounded_rectangle_ground_bands(polygons, width=BOX[0], height=BOX[1], ground_breaks=breaks,
                                                     panels_per_edge=32)
    edges = lb.solve_grounded_rectangle_edges(polygons, width=BOX[0], height=BOX[1], panels_per_edge=32)
    return bands, edges


@cache
def corner(case, stages):
    polygons, breaks = (SINGLE, SINGLE_BREAKS) if case == 'single' else (PAIR, PAIR_BREAKS)
    kwargs = {'width': BOX[0], 'height': BOX[1], 'panels_per_edge': 32, 'extrapolation_stages': stages}
    return (lb.solve_grounded_corner_rectangle_ground_bands(polygons, ground_breaks=breaks, **kwargs),
            lb.solve_grounded_corner_rectangle_edges(polygons, **kwargs))


def results():
    for case in ('single', 'pair'):
        yield constant(case)
        yield corner(case, 2)
        yield corner(case, 3)


def assert_same(left, right):
    for name in ('capacitance_per_permittivity', 'current_gram', 'current_integrals'):
        assert np.array_equal(getattr(left.whole, name), getattr(right.whole, name))
    for name in ('edge_owners', 'edge_starts', 'edge_ends', 'edge_current_gram', 'edge_current_integrals'):
        assert np.array_equal(getattr(left, name), getattr(right, name))
    assert left.partition_error == right.partition_error


@pytest.mark.parametrize('index', range(6))
def test_edges_result_is_bit_identical_and_bands_partition_the_bottom(index):
    bands, edges = list(results())[index]
    assert_same(bands.edges, edges)
    n = len(edges.whole.capacitance_per_permittivity)
    whole = edges.whole.current_gram[n]
    scale = np.sqrt(np.outer(np.diag(whole), np.diag(whole)))
    assert np.max(abs(bands.band_current_gram.sum(axis=0) - whole) / scale) <= 1e-12
    assert np.max(abs(bands.band_current_integrals.sum(axis=0) - edges.whole.current_integrals[n])) <= 1e-12
    assert np.allclose(bands.band_current_integrals.sum(axis=0), -1, rtol=0, atol=1e-10)
    assert bands.band_partition_error <= 1e-12 and bands.band_refinement_error <= 1e-10
    assert bands.band_starts[0] == 0 and bands.band_ends[-1] == pytest.approx(BOX[0], rel=1e-15)
    assert np.array_equal(bands.band_starts[1:], bands.band_ends[:-1])
    for gram in bands.band_current_gram:
        assert np.array_equal(gram, gram.T)
        assert np.linalg.eigvalsh(gram).min() >= -1e-10 * np.trace(gram)
    assert not bands.band_current_gram.flags.writeable


@pytest.mark.parametrize('index', [0, 1, 2])
def test_mirror_bands_of_the_centred_strip_agree(index):
    bands, _ = list(results())[index]
    gram = bands.band_current_gram[:, 0, 0]
    assert np.max(abs(gram - gram[::-1]) / gram) <= 1e-8
    integral = bands.band_current_integrals[:, 0]
    assert np.max(abs(integral - integral[::-1])) <= 1e-10


def test_band_values_reproduce_quadrature_of_a_known_series():
    # sigma(x) = 1 + 2 cos(pi x / w) - cos(3 pi x / w) on [0.1, 0.35] of w = 0.8, against Gauss-Legendre.
    w, unit = .8, 1.0
    c = np.zeros((6, 1))
    c[0], c[1], c[3] = 1, 2, -1
    edges = np.array([0, .1, .35, w])
    grams, integrals = band_values(c, edges, w, unit)
    x, weights = np.polynomial.legendre.leggauss(40)
    a, b = .1, .35
    points = a + (x + 1) / 2 * (b - a)
    sigma = 1 + 2 * np.cos(np.pi * points / w) - np.cos(3 * np.pi * points / w)
    assert grams[1, 0, 0] == pytest.approx((b - a) / 2 * weights @ sigma ** 2, rel=1e-14)
    assert integrals[1, 0] == pytest.approx((b - a) / 2 * weights @ sigma, rel=1e-14)
    assert grams.sum(axis=0)[0, 0] == pytest.approx(w * (1 + (4 + 1) / 2), rel=1e-14)


def test_public_box_size_wrappers_match_the_internal_functions():
    bands = pe.solve_grounded_rectangle_ground_bands(SINGLE, box_size=BOX, ground_breaks=SINGLE_BREAKS,
                                                     panels_per_edge=32)
    assert np.array_equal(bands.band_current_gram, constant('single')[0].band_current_gram)
    corner_bands = pe.solve_grounded_corner_rectangle_ground_bands(SINGLE, box_size=BOX, ground_breaks=SINGLE_BREAKS,
                                                                   panels_per_edge=32, extrapolation_stages=2)
    assert np.array_equal(corner_bands.band_current_gram, corner('single', 2)[0].band_current_gram)


@pytest.mark.parametrize('breaks', [
    [], [0.0], [BOX[0]], [3 * MM, 2 * MM], [3 * MM, 3 * MM], [np.nan], 'abc', [[1 * MM]], [1 * MM] * 65,
    list(np.linspace(.1, 5.9, 65) * MM)])
def test_invalid_breaks_are_refused(breaks):
    with pytest.raises(ValueError, match='ground_breaks'):
        lb.solve_grounded_rectangle_ground_bands(SINGLE, width=BOX[0], height=BOX[1], ground_breaks=breaks,
                                                 panels_per_edge=8)
    with pytest.raises(ValueError, match='ground_breaks'):
        lb.solve_grounded_corner_rectangle_ground_bands(SINGLE, width=BOX[0], height=BOX[1], ground_breaks=breaks,
                                                        panels_per_edge=32)
