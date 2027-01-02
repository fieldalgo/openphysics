# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``max_points`` raises a typed error, and holds for the input domain as built.

``generate`` refused an insertion that would pass ``max_points`` with a plain
``RuntimeError``, so a caller could tell the cap from any other failure only by the
message. It now raises ``meshine.MeshSizeLimitError``, a ``RuntimeError`` subclass with
the same message. The cap is also checked right after ``Domain.build``: an input with
more points was refused only at its first insertion, after the corner analysis, the
lattice splits and a Delaunay round, and one that needed no insertion came back over
the cap.

The pass criteria were fixed before the change. Nothing is stored: the mesh each cap is
compared with is computed here, uncapped, and the node count it gives is not written
down (it is a property of this platform's Qhull, not of the cap).
"""

import math

import numpy as np
import pytest
from scipy.spatial import cKDTree

import meshine
from meshine import Domain, MeshSizeLimitError, box_sides, generate, rectangle
from meshine import refine


def polygon(n, radius=1.0):
    return [(radius * math.cos(2 * math.pi * k / n), radius * math.sin(2 * math.pi * k / n)) for k in range(n)]


def sixty_four_gon():
    d = Domain(size=0.5)
    d.add_region("disc", polygon(64))
    return d


def built_points(domain, boundary_names="outer"):
    """The number of points ``Domain.build`` gives, which ``generate`` starts from."""
    return len(domain.build(boundary_names)[0])


class Calls:
    """What ``generate`` called before it raised."""

    def __init__(self):
        self.delaunay = 0
        self.sharp_corners = 0
        self.trees = 0


def spy(monkeypatch) -> Calls:
    """Count the first triangulation, the corner analysis and every tree ``generate`` builds.
    ``cKDTree`` is an extension type whose methods cannot be patched, so ``meshine.refine``
    gets a counting subclass instead."""
    calls = Calls()
    delaunay, sharp_corners = refine.Delaunay, refine._sharp_corners

    def counting_delaunay(*args, **kwargs):
        calls.delaunay += 1
        return delaunay(*args, **kwargs)

    def counting_sharp_corners(*args, **kwargs):
        calls.sharp_corners += 1
        return sharp_corners(*args, **kwargs)

    class CountingTree(cKDTree):
        def __init__(self, *args, **kwargs):
            calls.trees += 1
            super().__init__(*args, **kwargs)

    monkeypatch.setattr(refine, "Delaunay", counting_delaunay)
    monkeypatch.setattr(refine, "_sharp_corners", counting_sharp_corners)
    monkeypatch.setattr(refine, "cKDTree", CountingTree)
    return calls


def assert_same_mesh(new, old):
    for field in ("nodes", "triangles", "regions"):
        assert np.array_equal(getattr(new, field), getattr(old, field)), field
        assert getattr(new, field).dtype == getattr(old, field).dtype, field
    assert new.region_names == old.region_names
    for field in ("boundary_edges", "boundary_nodes", "interfaces"):
        a, b = getattr(new, field), getattr(old, field)
        assert list(a) == list(b), field
        assert all(np.array_equal(a[k], b[k]) for k in a), field


# ---- B1a: the type -----------------------------------------------------------------------

def test_b1a_the_cap_error_is_a_public_runtime_error_with_the_old_message():
    assert issubclass(MeshSizeLimitError, RuntimeError)
    assert "MeshSizeLimitError" in meshine.__all__
    assert meshine.MeshSizeLimitError is refine.MeshSizeLimitError
    # the insertion cap: a unit square of size 0.1 needs far more than 20 points
    d = Domain(size=0.1)
    d.add_region("sq", rectangle(0, 0, 1, 1))
    with pytest.raises(MeshSizeLimitError) as insertion:
        generate(d, box_sides(0, 1, 0, 1), min_angle=28, max_points=20)
    assert str(insertion.value) == "more than 20 points; check sizes / min_angle"
    # the input cap: the 64-gon is built from 64 points
    with pytest.raises(MeshSizeLimitError) as built:
        generate(sixty_four_gon(), max_points=40)
    assert str(built.value).startswith("more than 40 points")
    # callers that catch RuntimeError keep working
    with pytest.raises(RuntimeError, match="more than 40 points"):
        generate(sixty_four_gon(), max_points=40)


# ---- B1b: the input domain is checked before any refinement work ---------------------------

def test_b1b_an_input_over_the_cap_is_refused_before_the_corners_and_the_first_triangulation(monkeypatch):
    n = built_points(sixty_four_gon())
    assert n > 40
    calls = spy(monkeypatch)
    with pytest.raises(MeshSizeLimitError) as refused:
        generate(sixty_four_gon(), max_points=40)
    assert str(refused.value) == f"more than 40 points; the input domain has {n}"
    assert (calls.delaunay, calls.sharp_corners, calls.trees) == (0, 0, 0)


def test_b1b_the_input_check_is_exactly_at_the_cap(monkeypatch):
    """One point over the cap is refused as input; exactly at the cap the input passes, and
    this input then needs insertions, which the per-insertion cap refuses after a Delaunay
    round."""
    n = built_points(sixty_four_gon())
    calls = spy(monkeypatch)
    with pytest.raises(MeshSizeLimitError, match=f"the input domain has {n}$"):
        generate(sixty_four_gon(), max_points=n - 1)
    assert calls.delaunay == 0
    with pytest.raises(MeshSizeLimitError, match="check sizes / min_angle$"):
        generate(sixty_four_gon(), max_points=n)
    assert calls.delaunay >= 1 and calls.sharp_corners == 1


def test_b1b_an_input_that_needs_no_insertion_no_longer_comes_back_over_the_cap():
    """A square at a size far above its own needs no insertion. Before, ``max_points=3``
    returned its 4-node mesh, over the cap, because only insertions were checked."""
    def square():
        d = Domain(size=100.0)
        d.add_region("sq", rectangle(0, 0, 1, 1))
        return d
    mesh = generate(square(), box_sides(0, 1, 0, 1), min_angle=28, max_points=4)
    assert mesh.num_nodes == 4
    with pytest.raises(MeshSizeLimitError, match="the input domain has 4$"):
        generate(square(), box_sides(0, 1, 0, 1), min_angle=28, max_points=3)


# ---- B1c: a cap at the node count changes nothing ------------------------------------------

def plate_and_background():
    """The loops simcase builds for its shipped transient region example (a 10 x 5 mm steel
    plate beside a 20 x 5 mm background, mesh size 0.7 mm), in micrometres as simcase meshes
    region documents, in the vertex order shapely gives."""
    d = Domain(size=700.0)
    d.add_region("steel_plate", [(10000.0, 0.0), (0.0, 0.0), (0.0, 5000.0), (10000.0, 5000.0)])
    d.add_region("background", [(30000.0, 5000.0), (30000.0, 0.0), (10000.0, 0.0), (10000.0, 5000.0)])
    return d


def test_b1c_a_cap_at_the_node_count_gives_the_same_mesh_and_one_less_raises():
    sides = box_sides(0, 30000, 0, 5000)
    uncapped = generate(plate_and_background(), sides, min_angle=28)
    n = uncapped.num_nodes
    assert n > built_points(plate_and_background(), sides)          # refinement inserted points
    capped = generate(plate_and_background(), sides, min_angle=28, max_points=n)
    assert_same_mesh(capped, uncapped)
    with pytest.raises(MeshSizeLimitError, match=f"more than {n - 1} points; check sizes / min_angle"):
        generate(plate_and_background(), sides, min_angle=28, max_points=n - 1)

def test_uncapped_progress_reports_actual_rounds_without_changing_the_mesh():
    events = []
    domain = Domain(size=0.19)
    domain.add_region("core", rectangle(0., 0., 1., 1.))
    mesh = generate(domain, max_points=None, on_progress=lambda r, n: events.append((r, n)))
    original = generate(domain)
    np.testing.assert_array_equal(mesh.nodes, original.nodes)
    np.testing.assert_array_equal(mesh.triangles, original.triangles)
    assert events[0] == (1, 4)
    assert [r for r, _ in events] == list(range(1, len(events) + 1))
    counts = [n for _, n in events]
    assert counts == sorted(counts) and counts[-1] == len(mesh.nodes) > 4


def test_progress_and_point_cap_defaults_are_unchanged():
    import inspect
    params = inspect.signature(generate).parameters
    assert params["max_points"].default == 300_000
    assert params["on_progress"].default is None
    assert params["candidate_order"].default == "stable"


@pytest.mark.parametrize("order", ["legacy", "stable", "canonical"])
def test_a_progress_callback_does_not_change_the_mesh(order):
    sides = box_sides(0, 30000, 0, 5000)
    events = []
    plain = generate(plate_and_background(), sides, min_angle=28, candidate_order=order)
    observed = generate(plate_and_background(), sides, min_angle=28, candidate_order=order,
                        on_progress=lambda r, n: events.append((r, n)))
    assert_same_mesh(observed, plain)
    assert [r for r, _ in events] == list(range(1, len(events) + 1))
    assert events[0][1] == built_points(plate_and_background(), sides)


def test_no_cap_gives_the_capped_mesh_and_only_removes_the_refusal():
    sides = box_sides(0, 30000, 0, 5000)
    capped = generate(plate_and_background(), sides, min_angle=28)
    n = capped.num_nodes
    with pytest.raises(MeshSizeLimitError):
        generate(plate_and_background(), sides, min_angle=28, max_points=n - 1)
    uncapped = generate(plate_and_background(), sides, min_angle=28, max_points=None)
    assert_same_mesh(uncapped, capped)


def test_an_input_over_any_cap_is_meshed_without_one():
    domain = Domain(size=0.19)
    domain.add_region("core", rectangle(0., 0., 1., 1.))
    with pytest.raises(MeshSizeLimitError, match="the input domain has 4"):
        generate(domain, max_points=3)
    assert generate(domain, max_points=None).num_nodes > 4


@pytest.mark.parametrize("bad", [1, "report", [print]])
def test_a_progress_callback_must_be_callable(bad):
    with pytest.raises(ValueError, match="generate: on_progress must be None or a callable"):
        generate(plate_and_background(), box_sides(0, 30000, 0, 5000), on_progress=bad)


def test_an_exception_from_the_progress_callback_stops_meshing():
    def stop(round_, vertices):
        raise KeyboardInterrupt
    with pytest.raises(KeyboardInterrupt):
        generate(plate_and_background(), box_sides(0, 30000, 0, 5000), on_progress=stop)


# ---- a region too narrow for the cap ---------------------------------------------------------

def slab(length, width, turn=0.0, size=None):
    """A length x width rectangle turned by ``turn`` radians."""
    c, s = math.cos(turn), math.sin(turn)
    d = Domain(size=length if size is None else size)
    d.add_region("slab", [(c * x - s * y, s * x + c * y) for x, y in rectangle(0, 0, length, width)])
    return d


def least(domain, cap, min_angle=28.0):
    P, segs, regions = domain.build("outer")
    return refine._least_points(P, segs, regions, math.radians(min_angle), cap, 80)


@pytest.mark.parametrize("turn, width", [(0.0, 0.001), (0.7, 0.01)])
def test_a_region_too_narrow_for_the_cap_is_refused_in_the_first_round(monkeypatch, turn, width):
    """A 5000 x 0.001 slab filled the cap of 50,000 round by round: 32,770 points on two nearly touching rows,
    which Qhull triangulates in a time that grows as their square or faster."""
    calls = spy(monkeypatch)
    with pytest.raises(MeshSizeLimitError) as refused:
        generate(slab(5000.0, width, turn), max_points=50_000)
    assert str(refused.value).startswith(f"more than 50000 points; region 'slab' is {width:g} wide")
    assert calls.delaunay == 1


@pytest.mark.parametrize("min_angle", [15.0, 28.0, 30.0])
def test_the_bound_never_rules_out_a_mesh_that_can_be_made(min_angle):
    """Every mesh made without a cap has at least as many points as the bound asks for, whatever the shape. Only the
    number of points is looked at, so the meshes do not pass conftest.py's Delaunay gate: a thin film's edges are off
    by rounding, -7e-12 relative, with and without the bound."""
    generate = getattr(refine.generate, "__wrapped__", refine.generate)
    rng = np.random.default_rng(7)
    asked = 0
    for k in range(40):
        length, width = 1.0, 2.0 ** -int(rng.integers(0, 10))
        d = slab(length, width)
        if k % 4 == 1:                                      # a band with a step in it
            d = Domain(size=1.0)
            d.add_region("band", [(0, 0), (1, 0), (1, 2 * width), (0.5, 2 * width), (0.5, width), (0, width)])
        elif k % 4 == 2:                                    # a frame: its hull is wide, so the bound has little to say
            d = Domain(size=1.0)
            d.add_region("frame", rectangle(0, 0, 1, 0.5), holes=[rectangle(0.01, 0.01, 0.99, 0.49)])
        elif k % 4 == 3:                                    # a film between two layers
            d = Domain(size=1.0)
            d.add_region("below", rectangle(0, 0, 1, 0.25))
            d.add_region("film", rectangle(0, 0.25, 1, 0.25 + width))
            d.add_region("above", rectangle(0, 0.25 + width, 1, 1.5))
        n = generate(d, min_angle=min_angle, max_points=None, smooth=0).num_nodes
        assert least(d, n, min_angle) is None
        asked += least(d, 4, min_angle) is not None         # the bound is not silent on these shapes
        assert_same_mesh(generate(d, min_angle=min_angle, max_points=n, smooth=0), generate(d, min_angle=min_angle, max_points=None, smooth=0))
    assert asked >= 15


def test_the_bound_is_not_asked_where_it_does_not_hold():
    # an acute corner keeps its angle, and a side on a circle moves out as it is split
    wedge = Domain(size=10.0)
    wedge.add_region("wedge", [(0, 0), (1000, 0), (1000, 0.01)])
    with pytest.raises(MeshSizeLimitError, match="check sizes / min_angle$"):
        generate(wedge, max_points=300)
    P, segs, regions = slab(5000.0, 0.001).build("outer")
    assert refine._least_points(P, segs, regions, math.radians(28), 50_000, 80) is not None
    segs[0].curve = object()
    assert refine._least_points(P, segs, regions, math.radians(28), 50_000, 80) is None
    assert refine._least_points(P, segs, regions, 0.0, 50_000, 80) is None


def placed(points, **sizes):
    d = Domain(**{"size": 1.0, **sizes})
    d.add_region("slab", points)
    return d


#: {name: (region, generate keywords, the error it has always had)}: inputs too narrow for the cap that end before it
OTHER_ENDS = {
    # 1 x 1e-5 at (1000, 1000): the triangulation loses points there, though the slab is 1e-5 of its own extent wide
    "far from the origin": (rectangle(1000, 1000, 1001, 1000 + 1e-5), {"max_points": 20_000}, "cannot resolve"),
    "5 rounds": (rectangle(0, 0, 5000, 0.001), {"max_points": 50_000, "max_rounds": 5}, "did not converge in 5 rounds"),
    "12 rounds": (rectangle(0, 0, 5000, 0.001), {"max_points": 50_000, "max_rounds": 12}, "did not converge in 12 rounds"),
    # a step narrower than the region; on which side of the cap it ends depends on Qhull's rounding
    "a narrow step": ([(0, 0), (0.18671, 0), (0.18671, 2.89e-8), (0.093355, 2.89e-8), (0.093355, 1.445e-8), (0, 1.445e-8)],
                      {"min_angle": 20.0, "max_points": 281}, None),
}


@pytest.mark.parametrize("name", list(OTHER_ENDS))
def test_an_input_that_ends_before_the_cap_keeps_its_error(monkeypatch, name):
    """The early refusal replaces the cap's own error only. Each input is also run with the bound off, for the same words."""
    points, kwargs, words = OTHER_ENDS[name]
    with pytest.raises(refine.MeshingError, match=words) as now:
        generate(placed(points), **kwargs)
    monkeypatch.setattr(refine, "_least_points", lambda *args: None)
    with pytest.raises(refine.MeshingError, match=words) as before:
        generate(placed(points), **kwargs)
    assert type(now.value) is type(before.value) and str(now.value) == str(before.value)
    assert not words or type(now.value) is refine.MeshingError


def test_a_bad_size_is_named_before_a_narrow_region():
    with pytest.raises(ValueError, match="finite positive lengths"):
        generate(slab(5000.0, 0.001), max_points=50_000, size_fn=lambda x, y: -1.0)


def test_the_width_of_a_region():
    for turn in (0.0, 0.3, 1.9):
        assert refine._width(np.array(slab(7.0, 2.0, turn).build("outer")[0])) == pytest.approx(2.0, rel=1e-12)
    assert refine._width(np.array([(0, 0), (2, 0), (1, math.sqrt(3)), (1, 0.5)], dtype=float)) == pytest.approx(math.sqrt(3))
