# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Straight-edge currents of the grounded-bottom and open-box panel solvers.

``solve_grounded_rectangle_edges`` and ``solve_open_rectangle_edges`` split each conductor's current
Gram over its edges from the panel currents of the plain solve. Checked here: the whole result is
the plain solver's bit for bit and comes from one solve; closed relations (edge sums, mirror
symmetries); and three paths through other kernels or resolutions (the two-ground solver with its
top plane moved away, the open box against a pair moved away from the grounded bottom, and 64
against 128 panels per edge).

Every tolerance below is followed by the value measured on 2026-11-29 (Linux, Python 3.12.14,
NumPy 2.5.4, SciPy 1.18.1). A straight microstrip edge list is bottom, right, top, left: the
admitted counter-clockwise order of ``_rect``.
"""
import dataclasses

import numpy as np
import pytest

from galerkin import laplace_boundary, laplace_open_box
from galerkin import panel_electrostatics as pe

BOTTOM, RIGHT, TOP, LEFT = range(4)
WIDTH, HEIGHT = 6e-3, 3e-3
EDGE_FIELDS = ("edge_owners", "edge_starts", "edge_ends", "edge_current_gram", "edge_current_integrals")


def _rect(x0, y0, width, thickness):
    return np.array([[x0, y0], [x0 + width, y0], [x0 + width, y0 + thickness], [x0, y0 + thickness]])


def _microstrip(width=0.3e-3, thickness=35e-6, gap=0.2e-3, box=(WIDTH, HEIGHT)):
    """One strip centred in x, ``gap`` above the grounded bottom."""
    return [_rect(box[0] / 2 - width / 2, gap, width, thickness)]


def _coupled():
    return [_rect(WIDTH / 2 - 0.4e-3, 0.2e-3, 0.3e-3, 35e-6), _rect(WIDTH / 2 + 0.1e-3, 0.2e-3, 0.3e-3, 35e-6)]


def _coplanar(box=(4e-3, 2e-3)):
    """A signal between two equal grounds, mirror symmetric about both box centre lines."""
    x, y = box[0] / 2, box[1] / 2
    return [_rect(x - 0.1e-3, y - 0.02e-3, 0.2e-3, 0.04e-3), _rect(x - 0.6e-3, y - 0.02e-3, 0.3e-3, 0.04e-3),
            _rect(x + 0.3e-3, y - 0.02e-3, 0.3e-3, 0.04e-3)]


def _change(a, b):
    a, b = np.asarray(a), np.asarray(b)
    difference, scale = abs(a - b), np.maximum(abs(a), abs(b))
    return np.divide(difference, scale, out=np.zeros_like(difference), where=scale != 0)


def _grounded(polygons, box=(WIDTH, HEIGHT), **kwargs):
    return pe.solve_grounded_rectangle_edges(polygons, box_size=box, **kwargs)


def _open(polygons, box=(4e-3, 2e-3), grounds=(1, 2), **kwargs):
    return pe.solve_open_rectangle_edges(polygons, box_size=box, ground_indices=grounds, **kwargs)


CASES = {
    "grounded": (laplace_boundary, lambda **k: _grounded(_coupled(), **k),
                 lambda **k: pe.solve_grounded_rectangle(_coupled(), box_size=(WIDTH, HEIGHT), **k), _coupled),
    "open": (laplace_open_box, lambda **k: _open(_coplanar(), **k),
             lambda **k: pe.solve_open_rectangle(_coplanar(), box_size=(4e-3, 2e-3), ground_indices=(1, 2), **k),
             _coplanar),
}


@pytest.fixture(scope="module", params=list(CASES))
def solved(request):
    module, edges, plain, polygons = CASES[request.param]
    return request.param, edges(panels_per_edge=16), polygons()


# ---- the whole result is unchanged, and nothing is solved twice

@pytest.mark.parametrize("name", list(CASES))
def test_whole_is_the_plain_result_bit_for_bit_from_one_solve(name, monkeypatch):
    module, edges, plain, _ = CASES[name]
    old = plain(panels_per_edge=16)
    original, calls = module.cho_factor, []
    monkeypatch.setattr(module, "cho_factor", lambda *a, **k: calls.append(1) or original(*a, **k))
    new = edges(panels_per_edge=16)
    assert calls == [1] and type(new.whole) is type(old)
    for field in dataclasses.fields(old):
        a, b = getattr(new.whole, field.name), getattr(old, field.name)
        if isinstance(a, np.ndarray):
            assert a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes(), field.name
        else:
            assert a == b, field.name


def test_results_share_the_two_ground_edge_fields():
    names = [f.name for f in dataclasses.fields(pe.TwoGroundRectangleEdgesResult)]
    assert names == ["whole", *EDGE_FIELDS, "partition_error"]
    for cls in (pe.RectangleBoundaryEdgesResult, pe.OpenRectangleEdgesResult):
        assert [f.name for f in dataclasses.fields(cls)] == names


def test_the_three_edge_solvers_share_edge_order_and_owners():
    """One polygon list through all three wall conditions: the same owners and endpoints, edge for edge.

    The second conductor is given clockwise and the third starts at another vertex, so the admitted
    order (counter-clockwise, first vertex kept) is what is compared, not the input order.
    """
    box = (4e-3, 2e-3)
    first, second, third = _coplanar(box)
    polygons = [first, second[::-1], np.roll(third, -1, axis=0)]
    results = [pe.solve_grounded_rectangle_edges(polygons, box_size=box, panels_per_edge=8),
               pe.solve_two_ground_rectangle_edges(polygons, box_size=box, panels_per_edge=8),
               pe.solve_open_rectangle_edges(polygons, box_size=box, ground_indices=(1, 2), panels_per_edge=8)]
    expected = [first, second, np.roll(third, -1, axis=0)]                   # the clockwise one reversed
    for result in results:
        np.testing.assert_array_equal(result.edge_owners, np.repeat([0, 1, 2], 4))
        assert result.edge_owners.dtype == np.int64
        np.testing.assert_allclose(result.edge_starts, np.concatenate(expected), rtol=0, atol=1e-18)
        np.testing.assert_allclose(result.edge_ends, np.concatenate([np.roll(p, -1, axis=0) for p in expected]),
                                   rtol=0, atol=1e-18)
        np.testing.assert_allclose(result.edge_starts, results[0].edge_starts, rtol=0, atol=1e-18)
        np.testing.assert_allclose(result.edge_ends, results[0].edge_ends, rtol=0, atol=1e-18)
    # the basis differs: three conductor currents with a wall return, or one signal with conductor returns
    assert [r.edge_current_gram.shape for r in results] == [(12, 3, 3), (12, 3, 3), (12, 1, 1)]
    assert results[2].whole.ground_indices == (1, 2)                         # their edges are rows 4..11


# ---- closed relations

def test_edges_partition_each_conductor(solved):
    name, result, polygons = solved
    whole = result.whole
    conductors = len(polygons)
    np.testing.assert_array_equal(result.edge_owners, np.repeat(np.arange(conductors), 4))
    np.testing.assert_allclose(result.edge_starts, np.concatenate(polygons), rtol=0, atol=1e-18)
    np.testing.assert_allclose(result.edge_ends, np.concatenate([np.roll(p, -1, axis=0) for p in polygons]),
                               rtol=0, atol=1e-18)
    assert result.edge_current_gram.shape == (4 * conductors, *whole.current_gram.shape[1:])
    assert result.partition_error <= 1e-13                                   # measured <= 2.9e-15
    for owner in range(conductors):
        use = result.edge_owners == owner
        np.testing.assert_allclose(result.edge_current_gram[use].sum(axis=0), whole.current_gram[owner],
                                   rtol=1e-13, atol=0)                       # measured <= 2.9e-15
        np.testing.assert_allclose(result.edge_current_integrals[use].sum(axis=0), whole.current_integrals[owner],
                                   rtol=0, atol=1e-13)                       # measured <= 4.5e-16
    np.testing.assert_allclose(result.edge_current_gram, result.edge_current_gram.swapaxes(1, 2),
                               rtol=1e-13, atol=0)                           # measured <= 2.7e-16
    scale = np.max(abs(result.edge_current_gram), axis=(1, 2))
    assert np.min(np.linalg.eigvalsh(result.edge_current_gram) / scale[:, None]) >= -1e-13   # measured >= 5.5e-4
    if name == "grounded":                                                   # the ground plane is not an edge
        assert len(whole.current_gram) == conductors + 1


@pytest.mark.parametrize("field", EDGE_FIELDS)
def test_edges_are_immutable_snapshots(solved, field):
    value = getattr(solved[1], field)
    with pytest.raises(ValueError):
        value.setflags(write=True)
    with pytest.raises(ValueError):
        value.flat[0] = 0
    with pytest.raises(dataclasses.FrozenInstanceError):
        setattr(solved[1], field, value.copy())


@pytest.mark.parametrize("panels", [32, 128])
def test_left_and_right_faces_of_a_centred_microstrip_are_equal(panels):
    result = _grounded(_microstrip(), panels_per_edge=panels)
    gram, current = result.edge_current_gram[:, 0, 0], result.edge_current_integrals[:, 0]
    assert _change(gram[LEFT], gram[RIGHT]) <= 1e-9                          # measured 1.0e-13 (32), 1.5e-11 (128)
    assert abs(current[LEFT] - current[RIGHT]) <= 1e-12                      # measured <= 6.4e-15
    assert gram[BOTTOM] > gram[TOP] and current[BOTTOM] > current[TOP] > 0   # the face towards the ground carries more


def test_mirrored_coupled_microstrips_exchange_their_faces():
    gram = _grounded(_coupled(), panels_per_edge=64).edge_current_gram
    swapped = gram[4:, ::-1, ::-1]
    # bottom and top map to themselves; conductor 0's right (inner) face is conductor 1's left
    for mine, other in ((BOTTOM, BOTTOM), (TOP, TOP), (RIGHT, LEFT), (LEFT, RIGHT)):
        assert np.max(_change(gram[mine], swapped[other])) <= 1e-9           # measured 8.8e-13 (1.4e-11 at 128 panels)


@pytest.mark.parametrize("panels", [16, 64])
def test_open_box_faces_follow_both_mirror_symmetries(panels):
    result = _open(_coplanar(), panels_per_edge=panels)
    gram = result.edge_current_gram[:, 0, 0]
    assert _change(gram[BOTTOM], gram[TOP]) <= 1e-9                          # signal top = bottom: measured <= 6.1e-12
    assert _change(gram[LEFT], gram[RIGHT]) <= 1e-9                          # measured <= 9.5e-12
    for ground in (4, 8):
        assert _change(gram[ground + BOTTOM], gram[ground + TOP]) <= 1e-9    # measured <= 1.8e-12
    # the two grounds mirror each other: the left ground's right face is the right ground's left face
    assert np.max(_change(gram[[4, 5, 6, 7]], gram[[8, 11, 10, 9]])) <= 1e-9   # measured <= 2.1e-12
    current = result.edge_current_integrals[:, 0]
    assert np.all(current[:4] > 0) and np.all(current[4:] < 0)               # the grounds carry the return
    assert abs(current[5]) > abs(current[7])                                 # mostly on the face towards the signal


# ---- limits

def test_bottom_face_share_grows_with_strip_width():
    """Towards a parallel plate the current moves to the face that looks at the ground."""
    shares, products = [], []
    for width in (0.05e-3, 0.2e-3, 0.8e-3, 1.6e-3):                          # width/gap = 0.5, 2, 8, 16
        result = _grounded(_microstrip(width=width, gap=0.1e-3), panels_per_edge=32)
        gram = result.edge_current_gram[:, 0, 0]
        shares.append(gram / gram.sum())
        products.append([width * gram[BOTTOM], width * result.whole.current_gram[-1, 0, 0]])
    shares, products = np.asarray(shares), np.asarray(products)
    assert np.all(np.diff(shares[:, BOTTOM]) > 0)                            # measured 0.356, 0.520, 0.762, 0.858
    assert np.all(np.diff(shares[:, TOP]) < 0) and np.all(np.diff(shares[:, LEFT]) < 0)
    assert shares[-1, BOTTOM] > 0.8
    # a uniform sheet of width w has Gram 1/w: both facing sheets approach it from below
    assert np.all(np.diff(products, axis=0) > 0) and np.all(products < 1)    # measured up to 0.74 and 0.71


def test_pair_far_from_the_grounded_bottom_approaches_the_open_box():
    """Equal and opposite currents on a pair, against the open box with the second conductor as return.

    Only the bottom wall differs (grounded against zero normal flux), and the pair's dipole field at
    the wall falls as (pair size / distance)**2.
    """
    box, side, gap = (4e-3, 4e-3), 0.1e-3, 0.1e-3
    odd = np.array([1.0, -1.0])
    errors = []
    for distance in (0.2e-3, 0.4e-3, 0.8e-3, 1.6e-3):
        pair = [_rect(box[0] / 2 - gap / 2 - side, distance, side, side), _rect(box[0] / 2 + gap / 2, distance, side, side)]
        grounded = np.einsum("i,kij,j->k", odd, _grounded(pair, box=box, panels_per_edge=16).edge_current_gram, odd)
        opened = _open(pair, box=box, grounds=(1,), panels_per_edge=16).edge_current_gram[:, 0, 0]
        errors.append(np.max(_change(grounded, opened)))
    errors = np.asarray(errors)
    assert np.all(np.diff(errors) < 0) and errors[-1] <= 0.02                # measured 0.35, 0.15, 0.049, 0.0124
    assert 1.5 <= np.log2(errors[-2] / errors[-1]) <= 2.5                    # measured order 2.00


def test_two_ground_edges_approach_the_grounded_bottom_as_the_top_plane_recedes():
    """The two-ground solver (another kernel) with the same strip, same box and a far top plane.

    Between zero-flux side walls a top plane at height H takes the fraction (strip height)/H of the
    return current however far it is, so the difference falls only as 1/H: first order.
    """
    box_width, strip = 4e-3, _microstrip(box=(4e-3, None))
    errors = []
    for height in (4e-3, 8e-3, 16e-3):
        grounded = _grounded(strip, box=(box_width, height), panels_per_edge=32)
        two = pe.solve_two_ground_rectangle_edges(strip, box_size=(box_width, height), panels_per_edge=32)
        assert two.whole.current_integrals[2, 0] == pytest.approx(-0.2175e-3 / height, rel=0.03)   # measured 2.0 % below
        errors.append(_change(two.edge_current_gram[:, 0, 0], grounded.edge_current_gram[:, 0, 0]))
    errors = np.asarray(errors)
    assert np.all(errors[-1] <= 0.01)                                        # measured 4.0e-3, 1.8e-4, 6.3e-3, 1.8e-4 (bottom, right, top, left)
    orders = np.log2(errors[:-1] / errors[1:])
    assert np.all((orders >= 0.9) & (orders <= 1.1))                         # measured 0.984 .. 0.999
    # the strip's faces towards the two planes move the most; the side faces barely change
    assert errors[-1, TOP] > errors[-1, BOTTOM] > errors[-1, LEFT]


def test_edge_gram_change_from_64_to_128_panels():
    """Not a convergence proof: the size of the last change, per face.

    An edge Gram converges more slowly than the whole conductor's because the corner density, which
    constant panels resolve slowly, is divided between two edges.
    """
    for polygons in (_microstrip(), _coupled()):
        coarse, fine = (_grounded(polygons, panels_per_edge=n) for n in (64, 128))
        edge = _change(coarse.edge_current_gram, fine.edge_current_gram)
        assert np.max(edge) <= 0.01                                          # measured 6.8e-3 (single), 7.0e-3 (pair)
        # the whole conductors change by 7.1e-4 (single) and up to 4.0e-3 (the pair's mutual entry)
        assert np.max(_change(coarse.whole.current_gram, fine.whole.current_gram)) <= 5e-3
        assert np.max(abs(coarse.edge_current_integrals - fine.edge_current_integrals)) <= 1e-4   # measured 2.4e-5
    assert np.max(edge) >= 1e-3                                              # still resolution limited, say so


# ---- geometry and refusals

def test_triangle_and_clockwise_input():
    triangle = np.array([[2.7e-3, 0.7e-3], [3.3e-3, 0.7e-3], [3.0e-3, 1.3e-3]])
    result = _grounded([triangle], panels_per_edge=16)
    assert result.edge_current_gram.shape == (3, 1, 1)
    np.testing.assert_allclose(result.edge_starts, triangle, rtol=0, atol=1e-18)
    np.testing.assert_allclose(result.edge_current_integrals.sum(axis=0), 1.0, rtol=0, atol=1e-10)
    # a clockwise input is reversed on admission, here back to the same vertex list
    reverse = _grounded([triangle[::-1]], panels_per_edge=16)
    for field in EDGE_FIELDS:
        np.testing.assert_array_equal(getattr(reverse, field), getattr(result, field))
    # another first vertex moves the edge list with it
    rolled = _grounded([np.roll(triangle, -1, axis=0)], panels_per_edge=16)
    np.testing.assert_allclose(rolled.edge_starts, np.roll(triangle, -1, axis=0), rtol=0, atol=1e-18)
    np.testing.assert_allclose(rolled.edge_current_gram, np.roll(result.edge_current_gram, -1, axis=0),
                               rtol=1e-9, atol=0)                            # measured 4.9e-14


def test_input_edit_does_not_change_the_snapshot():
    polygons = _microstrip()
    result = _grounded(polygons, panels_per_edge=8)
    before = result.edge_starts.copy()
    polygons[0][:] = 0
    np.testing.assert_array_equal(result.edge_starts, before)


def test_edges_keep_the_plain_solvers_refusals():
    with pytest.raises(ValueError, match=r"^box_size: width/height must lie in"):
        _grounded(_microstrip(), box=(WIDTH, 1.0))
    with pytest.raises(ValueError, match=r"^panels_per_edge must be an integer"):
        _grounded(_microstrip(), panels_per_edge=257)
    with pytest.raises(ValueError, match=r"^ground_indices must hold distinct conductor indices in \[0, 2\]$"):
        _open(_coplanar(), grounds=(5,))
    with pytest.raises(TypeError, match=r"^box_size: SI numbers only"):
        _open(_coplanar(), box="4 mm, 2 mm")


def test_a_broken_partition_is_refused(monkeypatch):
    """The gate compares the edge sums with the whole result the same call returns."""
    original = laplace_boundary._rectangle_result

    def scaled(*args, **kwargs):
        whole, raw = original(*args, **kwargs)
        return whole, dict(raw, current=raw["current"] * (1 + 1e-9))

    monkeypatch.setattr(laplace_boundary, "_rectangle_result", scaled)
    with pytest.raises(ValueError, match="edge partition does not preserve whole-surface currents"):
        _grounded(_microstrip(), panels_per_edge=8)
