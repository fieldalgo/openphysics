# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rans: 2D steady RANS with the Spalart–Allmaras model (SA-neg, noft2), code verification.

Checks registered 2026-12-20 (with amendment 1 to the SUPG parameter; criteria unchanged):

- V1a: manufactured solution with nt > 0 (the S-tilde limiter inactive and r < 10, asserted), unit square, nu = 0.01,
  P2 meshes n = 8, 16, 32: L2 errors fall; observed order over the last pair u, v, nt >= 2.7 and p >= 1.8.
- V1b (tests/galerkin/test_rans_spalart_allmaras_negative.py): the negative branch.
- V2: the wall distance against the exact point-to-segment distance, <= 1e-13 of the domain size.
- I: input refusals naming the argument. N2 (fast part): two runs of V1a at n = 16 are bit-identical.

The sources are computed by sympy from the model typed again in rans_cases.py from the publications.
"""
import hashlib

import numpy as np
import pytest

import rans_cases as rc
import stokes_cases as sc
from rans_cases import orders, solve_mms
from galerkin.mesh import Mesh
from galerkin.rans import CONSTANTS, solve_rans_spalart_allmaras_2d, wall_distance


@pytest.fixture(scope="module")
def case_a():
    return orders("a")


def test_v1a_the_manufactured_case_stays_on_the_positive_branch():
    exact = rc.manufactured("a")
    x, y = np.meshgrid(np.linspace(0, 1, 41), np.linspace(0, 1, 41))
    assert np.all(exact["limiter_margin"](x, y) >= 0)          # S-bar >= -c_v2 S: the limiter is inactive
    assert np.all(exact["r"](x, y) < 10)                       # the cap of r is never reached
    assert np.all(exact["nt"](x, y) > 0)


def test_v1a_orders_with_positive_nt(case_a, record_property):
    errors, order = case_a
    record_property("errors", errors)
    record_property("orders", order)
    for key in ("u", "v", "nt", "p"):
        assert errors[0][key] > errors[1][key] > errors[2][key], (key, errors)
    assert order["u"] >= 2.7 and order["v"] >= 2.7 and order["nt"] >= 2.7, order
    assert order["p"] >= 1.8, order


def test_n2_two_runs_are_bit_identical():
    def digest():
        r, _e, _m = solve_mms("a", 16)
        h = hashlib.sha256()
        for a in (r.velocity, r.pressure, r.spalart_allmaras_working_variable, r.eddy_viscosity):
            h.update(np.ascontiguousarray(a).tobytes())
        return h.hexdigest()
    assert digest() == digest()


# ----------------------------------------------------------------------------- V2

def _segments_distance(points, segments):
    out = []
    for p in points:
        best = np.inf
        for a, b in segments:
            a, b, p_ = np.asarray(a, float), np.asarray(b, float), np.asarray(p, float)
            t = min(max(np.dot(p_ - a, b - a) / np.dot(b - a, b - a), 0.0), 1.0)
            best = min(best, float(np.linalg.norm(p_ - (a + t * (b - a)))))
        out.append(best)
    return np.array(out)


def test_v2_wall_distance_is_the_exact_distance_to_the_wall_segments():
    # an L-shaped wall (the bottom and the left side) and, separately, an inclined wall on a skewed quadrilateral
    mesh = sc.box_mesh(2.0, 1.0, 8, 4)
    rng = np.random.default_rng(1)
    points = rng.uniform([0, 0], [2, 1], size=(400, 2))
    got = wall_distance(mesh, ("bottom", "left"), points)
    want = _segments_distance(points, [((0, 0), (2, 0)), ((0, 0), (0, 1))])
    assert np.max(np.abs(got - want)) <= 1e-13 * 2.0
    nodes = mesh.nodes.copy()
    nodes[:, 1] = nodes[:, 1] + 0.3 * nodes[:, 0]                       # the bottom becomes y = 0.3 x
    skew = Mesh(nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges)
    points = np.column_stack([rng.uniform(0, 2, 400), rng.uniform(0, 1, 400)])
    points[:, 1] += 0.3 * points[:, 0]
    got = wall_distance(skew, "bottom", points)
    want = _segments_distance(points, [((0, 0), (2, 0.6))])
    assert np.max(np.abs(got - want)) <= 1e-13 * 2.0


def test_constants_are_the_published_ones():
    assert CONSTANTS["c_b1"] == 0.1355 and CONSTANTS["c_b2"] == 0.622 and CONSTANTS["kappa"] == 0.41
    assert abs(CONSTANTS["sigma"] - 2 / 3) <= 1e-16 and CONSTANTS["c_v1"] == 7.1 and CONSTANTS["c_n1"] == 16.0
    assert abs(CONSTANTS["c_w1"] - (0.1355 / 0.41 ** 2 + 1.622 / (2 / 3))) <= 1e-15 * CONSTANTS["c_w1"]


# ----------------------------------------------------------------------------- I

def _plate(**kw):
    mesh = sc.box_mesh(1.0, 0.5, 4, 2)
    base = dict(mass_density=1.0, dynamic_viscosity=1e-3, wall_tags=("bottom",),
                prescribed_velocity={"top": (1.0, 0.0)}, prescribed_spalart_allmaras_working_variable={"top": 3e-3}, max_steps=0)
    base.update(kw)
    return lambda: solve_rans_spalart_allmaras_2d(mesh, **base)


@pytest.mark.parametrize("kw,error,words", [
    (dict(wall_tags=("nowhere",)), ValueError, "wall_tags"),
    (dict(wall_tags=()), ValueError, "wall_tags"),
    (dict(prescribed_spalart_allmaras_working_variable={"top": -1e-3}), ValueError, "prescribed_spalart_allmaras_working_variable"),
    (dict(mass_density=0.0), ValueError, "mass_density"),
    (dict(dynamic_viscosity=-1.0), ValueError, "dynamic_viscosity"),
    (dict(mass_density="1 kg/m^3"), TypeError, "mass_density"),
    (dict(wall_distance=lambda x, y: -1.0 + 0 * x, wall_tags=()), ValueError, "wall_distance"),
    (dict(wall_distance=lambda x, y: np.nan + 0 * x, wall_tags=()), ValueError, "wall_distance"),
], ids=["unknown-wall", "no-wall", "negative-nt", "density", "viscosity", "text", "negative-distance",
        "nonfinite-distance"])
def test_inputs_are_refused(kw, error, words):
    with pytest.raises(error) as err:
        _plate(**kw)()
    assert words in str(err.value)


def test_a_mesh_that_is_not_a_galerkin_mesh_is_refused():
    with pytest.raises(ValueError, match="mesh"):
        solve_rans_spalart_allmaras_2d(object(), mass_density=1.0, dynamic_viscosity=1e-3, wall_tags=("bottom",))
