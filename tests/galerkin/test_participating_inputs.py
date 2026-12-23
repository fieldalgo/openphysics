# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Directions and input checks of radiation in participating media (galerkin._participating_inputs)."""
from types import SimpleNamespace

import numpy as np
import pytest

from galerkin._participating_inputs import (AngularQuadrature, check_method, medium_boundary,
                                            medium_coefficients)

SETS = [(1, 4), (2, 8), (4, 16), (4, 32), (8, 32), (8, 64), (3, 12)]
ROUNDING = 1e-14


def _square(n=2, shear=0.0):
    x = np.linspace(0.0, 1.0, n+1)
    p = np.array([(a+shear*b, b) for b in x for a in x])
    i = np.array([r*(n+1)+c for r in range(n) for c in range(n)])
    t = np.concatenate([np.column_stack([i, i+1, i+n+2]), np.column_stack([i, i+n+2, i+n+1])])
    k = np.arange(n)
    edges = {"bottom": np.column_stack([k, k+1]), "top": np.column_stack([k, k+1])+n*(n+1),
             "left": np.column_stack([k, k+1])*(n+1), "right": np.column_stack([k, k+1])*(n+1)+n}
    return SimpleNamespace(nodes=p, triangles=t, boundary_edges=edges, regions=np.r_[
        np.zeros(n*n, dtype=int), np.ones(n*n, dtype=int)], region_names=("lower", "upper"))


def _boundary(mesh, walls, symmetry=(), with_temperature=False):
    return medium_boundary(mesh, mesh.nodes, mesh.triangles, walls, symmetry, with_temperature=with_temperature)


@pytest.mark.parametrize("polar, azimuthal", SETS)
def test_the_moments_are_exact(polar, azimuthal):
    q = AngularQuadrature(polar=polar, azimuthal=azimuthal)
    s, w = q.directions, q.weights
    assert s.shape == (polar*azimuthal, 3) and np.all(s[:, 2] > 0) and np.all(w > 0)
    assert np.max(abs(np.sum(s**2, axis=1)-1)) < ROUNDING
    assert abs(w.sum()/(4*np.pi)-1) < ROUNDING
    assert np.max(abs(w@s[:, :2]))/(4*np.pi) < ROUNDING
    second = np.einsum("d,di,dj->ij", w, s, s)/(4*np.pi/3)
    # the products with sz cancel between a direction and its image, which the folded set leaves out
    assert np.max(abs(second[:2, :2]-np.eye(2))) < ROUNDING and abs(second[2, 2]-1) < ROUNDING


@pytest.mark.parametrize("polar, azimuthal", SETS)
def test_mirror_images_are_in_the_set_bit_for_bit(polar, azimuthal):
    q = AngularQuadrature(polar=polar, azimuthal=azimuthal)
    for axis in (0, 1):
        image, sign = q.mirrored(axis), np.ones(3)
        sign[axis] = -1
        assert np.array_equal(q.directions[image], q.directions*sign)
        assert np.array_equal(q.weights[image], q.weights)
    assert np.all(q.directions[:, :2] != 0)
    with pytest.raises(ValueError, match="axis"):
        q.mirrored(2)


def test_the_half_range_flux_is_the_closed_sum_and_tends_to_pi():
    normals = np.array([[1.0, 0.0], [0.0, -1.0], [0.6, 0.8]])
    errors = []
    for polar, azimuthal in ((2, 8), (4, 16), (8, 32), (16, 64)):
        q = AngularQuadrature(polar=polar, azimuthal=azimuthal)
        value = q.half_range(normals)
        z, wz = np.polynomial.legendre.leggauss(2*polar)
        half_step = np.pi/azimuthal
        # on an axis the cosines of the midpoint angles sum to 1/sin(half step)
        closed = np.sum(wz*np.sqrt(1-z**2))*2*half_step/np.sin(half_step)
        assert np.allclose(value[:2], closed, rtol=ROUNDING, atol=0)
        errors.append(np.max(abs(value/np.pi-1)))
    assert np.all(np.diff(errors) < 0) and errors[-1] < 1e-3


@pytest.mark.parametrize("polar, azimuthal, text", [
    (0, 8, "polar"), (2.0, 8, "integer"), (True, 8, "integer"), (2, 6, "multiple of 4"), (2, 0, "multiple of 4")])
def test_bad_direction_counts_are_refused(polar, azimuthal, text):
    with pytest.raises(ValueError, match=text):
        AngularQuadrature(polar=polar, azimuthal=azimuthal)


def test_the_method_has_no_default_and_owns_its_quadrature():
    q = AngularQuadrature(polar=2, azimuthal=8)
    assert check_method("p1", None) == ("p1", None)
    assert check_method("discrete-ordinates", q) == ("discrete-ordinates", q)
    for method, quadrature, text in ((None, None, "one of"), ("P1", None, "one of"), ("p1", q, "only"),
                                     ("discrete-ordinates", None, "needs"), ("discrete-ordinates", (2, 8), "needs")):
        with pytest.raises(ValueError, match=text):
            check_method(method, quadrature)


def test_coefficients_per_region_and_their_refusals():
    mesh = _square()
    kappa, sigma = medium_coefficients(mesh, {"lower": 1.5, "upper": 0.0}, 2, "p1")
    assert np.array_equal(kappa, [1.5]*4+[0.0]*4) and np.array_equal(sigma, [2.0]*8)
    transparent = medium_coefficients(mesh, 0.0, 0.0, "discrete-ordinates")
    assert not np.any(transparent)
    with pytest.raises(ValueError, match="transparent"):
        medium_coefficients(mesh, {"lower": 1.0, "upper": 0.0}, 0.0, "p1")
    with pytest.raises(ValueError, match="absorption_coefficient must be >= 0"):
        medium_coefficients(mesh, -1.0, 0.0, "p1")
    with pytest.raises(ValueError, match="scattering_coefficient"):
        medium_coefficients(mesh, 1.0, {"lower": 1.0, "upper": -1.0}, "p1")
    for bad in (np.nan, True, [1.0]):
        with pytest.raises(ValueError, match="absorption_coefficient"):
            medium_coefficients(mesh, bad, 0.0, "p1")
    with pytest.raises(ValueError):
        medium_coefficients(mesh, {"lower": 1.0}, 0.0, "p1")
    with pytest.raises(TypeError, match="absorption_coefficient"):
        medium_coefficients(mesh, "1/m", 0.0, "p1")


def test_the_boundary_has_outward_normals_and_mirror_axes():
    mesh = _square(3)
    b = _boundary(mesh, {"left": (1.0, 400.0), "right": (0.3, 1.0)}, ("bottom", "top"), with_temperature=True)
    assert b.walls == 6 and len(b.edges) == 12
    expected = {"left": (-1, 0), "right": (1, 0), "bottom": (0, -1), "top": (0, 1)}
    for normal, tag in zip(b.normal, b.tag):
        assert np.array_equal(normal, expected[b.tags[tag]])
    assert np.array_equal(b.emissivity, [1.0]*3+[0.3]*3) and np.array_equal(b.temperature, [400.0]*3+[1.0]*3)
    assert np.array_equal(b.mirror_axis, [1]*6) and np.allclose(b.length, 1/3)
    assert np.max(abs(b.length@b.normal)) < ROUNDING
    sides = _boundary(mesh, {"bottom": 1.0, "top": 1.0}, ["left", "right"])
    assert np.array_equal(sides.mirror_axis, [0]*6) and sides.temperature is None


def test_boundary_refusals():
    mesh, black = _square(), {"left": 1.0, "right": 1.0, "bottom": 1.0, "top": 1.0}
    three = {tag: 1.0 for tag in ("left", "right", "bottom")}
    cases = [(three, (), "2 are in neither.*tags 'top'"), (black, ("top",), "both tag"),
             ({**black, "x": 1.0}, (), "unknown"),
             ({**black, "top": 1.1}, (), r"\[0, 1\]"), ({**black, "top": -0.1}, (), r"\[0, 1\]"),
             ({**black, "top": (1.0, 300.0)}, (), "emissivity"), (three, "top", "tuple or list"),
             (list(black), (), "must map")]
    for walls, symmetry, text in cases:
        with pytest.raises(ValueError, match=text):
            _boundary(mesh, walls, symmetry)
    with pytest.raises(ValueError, match="pair"):
        _boundary(mesh, black, with_temperature=True)
    with pytest.raises(ValueError, match="absolute"):
        _boundary(mesh, {tag: (1.0, 0.0) for tag in black}, with_temperature=True)
    with pytest.raises(TypeError, match="wall_radiation"):
        _boundary(mesh, {**black, "top": "0.5"})
    mesh.boundary_edges["inside"] = np.array([[0, 4]])
    with pytest.raises(ValueError, match="not an exterior edge"):
        _boundary(mesh, {**black, "inside": 1.0})
    with pytest.raises(ValueError, match="neither horizontal nor vertical"):
        _boundary(_square(shear=0.3), {"bottom": 1.0, "top": 1.0, "right": 1.0}, ("left",))
