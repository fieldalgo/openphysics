# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""meshine's final mesh is conforming Delaunay: the gates registered for the smoothing's Delaunay condition.

* M1 every interior edge's opposite cotangents sum to >= -1e-12 of the largest cotangent, and every boundary and
  region-interface edge's opposite cotangent is >= that bound, on all elements and on each region's elements:
  here for the ``generate`` docstring example, a disk in a box (an interface circle), the two-region diode, four
  regions meeting at one node, a T junction, a plate with two holes, a graded block and an acute wedge, at scales
  1e-6, 1 and 1e3, with the default smoothing and with ``smooth=0``; the meshine tests' own ``generate`` calls
  are checked by ``conftest.py``;
* M3 node and triangle counts, triangle order and connectivity equal to the smoothing without the condition;
* M4 the smallest angle not below min(today's, min_angle) - 1e-9 degrees, the mean smallest angle within 1 % of
  today's; the size transitions (largest area ratio of two triangles sharing an edge, largest ratio of a node's
  longest to shortest edge) are reported, not gated;
* M5 a mesh whose smoothing creates no violation today is byte-identical;
* M8 injections: (i) the condition disabled: M1 fails on the docstring example; (ii) only interior edges checked:
  M1 fails on a segment edge;
* M9 ``generate`` time within +20 % of the smoothing without the condition (median of 3, slow).

Post hoc: M1 is registered, not met on two inputs of ``test_refine_cost.py`` whose unsmoothed mesh (Qhull's own
triangulation) already violates the condition by rounding; there the measured behaviour is checked: the smoothing
neither creates nor deepens a violation. The acceptance once let a triangle that was already bad get worse; the
last two tests below fail on that rule.

"Today's" mesh is the smoothing with the new condition switched off (``meshine.refine._KEEP_DELAUNAY``), the
behaviour before the change.
"""
import statistics
import time

import numpy as np
import pytest

import meshine.refine as refine
from meshine import Circle, Domain, box_sides, rectangle, shapes
from delaunay_check import violations, worst

GENERATE = refine.generate.__wrapped__ if hasattr(refine.generate, "__wrapped__") else refine.generate
SCALES = (1e-6, 1.0, 1e3)


def docstring(s, **kw):
    d = Domain(size=0.2 * s)
    d.add_region("core", rectangle(-1 * s, 0, 1 * s, 0.5 * s), size=0.05 * s)
    d.add_region("clad", [(-3 * s, -2 * s), (3 * s, -2 * s), (3 * s, 0.5 * s), (1 * s, 0.5 * s), (1 * s, 0),
                          (-1 * s, 0), (-1 * s, 0.5 * s), (-3 * s, 0.5 * s)])
    d.add_region("clad", rectangle(-3 * s, 0.5 * s, 3 * s, 2 * s))
    return GENERATE(d, box_sides(-3 * s, 3 * s, -2 * s, 2 * s), min_angle=28, **kw)


def disk_in_box(s, **kw):
    d = Domain(size=0.3 * s)
    d.add_region("disk", Circle((0, 0), 1 * s), size=0.1 * s)
    d.add_region("box", [(-3 * s, -3 * s), (3 * s, -3 * s), (3 * s, 3 * s), (-3 * s, 3 * s)], holes=[Circle((0, 0), 1 * s)])
    return GENERATE(d, box_sides(-3 * s, 3 * s, -3 * s, 3 * s), min_angle=28, **kw)


def diode(s, **kw):
    w, h = 4 * s, 2 * s
    d = Domain(size=0.15 * s)
    d.add_region("n", [(0, 1.5 * s), (1.5 * s, 1.5 * s), (1.5 * s, h), (1.0 * s, h), (0.2 * s, h), (0, h)], size=0.05 * s)
    d.add_region("p", [(0, 0), (w, 0), (w, h), (1.5 * s, h), (1.5 * s, 1.5 * s), (0, 1.5 * s)])
    return GENERATE(d, box_sides(0, w, 0, h), min_angle=28, **kw)


def four_corner(s, **kw):
    """Four regions of different sizes meeting at one node."""
    d = Domain(size=0.25 * s)
    d.add_region("a", rectangle(0, 0, 1 * s, 1 * s), size=0.05 * s)
    d.add_region("b", rectangle(1 * s, 0, 2 * s, 1 * s), size=0.15 * s)
    d.add_region("c", rectangle(0, 1 * s, 1 * s, 2 * s), size=0.2 * s)
    d.add_region("d", rectangle(1 * s, 1 * s, 2 * s, 2 * s), size=0.08 * s)
    return GENERATE(d, box_sides(0, 2 * s, 0, 2 * s), min_angle=28, **kw)


def t_junction(s, **kw):
    d = Domain(size=0.2 * s)
    d.add_region("top", rectangle(0, 1 * s, 3 * s, 2 * s), size=0.1 * s)
    d.add_region("left", rectangle(0, 0, 1.5 * s, 1 * s), size=0.05 * s)
    d.add_region("right", rectangle(1.5 * s, 0, 3 * s, 1 * s), size=0.2 * s)
    return GENERATE(d, box_sides(0, 3 * s, 0, 2 * s), min_angle=28, **kw)


def holes(s, **kw):
    """A plate with a square and a round hole (no region inside either)."""
    d = Domain(size=0.15 * s)
    d.add_region("plate", rectangle(0, 0, 4 * s, 2 * s),
                 holes=[rectangle(0.5 * s, 0.5 * s, 1.2 * s, 1.5 * s), Circle((2.8 * s, 1.0 * s), 0.5 * s)])
    return GENERATE(d, box_sides(0, 4 * s, 0, 2 * s), min_angle=28, **kw)


def graded(s, **kw):
    d = Domain(size=0.4 * s)
    d.add_region("block", rectangle(-2 * s, -2 * s, 2 * s, 2 * s))
    return GENERATE(d, box_sides(-2 * s, 2 * s, -2 * s, 2 * s), min_angle=28,
                    size_fn=shapes.size_graded(0.03 * s, 0.4 * s, 1.5 * s), **kw)


def acute(s, **kw):
    d = Domain(size=0.2 * s)
    d.add_region("wedge", [(0, 0), (3 * s, 0), (3 * s, 0.4 * s)])
    d.add_region("rest", [(0, 0), (3 * s, 0.4 * s), (3 * s, 2 * s), (0, 2 * s)])
    return GENERATE(d, box_sides(0, 3 * s, 0, 2 * s), min_angle=25, **kw)


CASES = {"docstring": docstring, "disk_in_box": disk_in_box, "diode": diode, "four_corner": four_corner,
         "t_junction": t_junction, "holes": holes, "graded": graded, "acute": acute}
MIN_ANGLE = {"acute": 25.0}


def today(build, s, monkeypatch, **kw):
    """The mesh as the smoothing made it before the change."""
    with monkeypatch.context() as m:
        m.setattr(refine, "_KEEP_DELAUNAY", False)
        return build(s, **kw)


def angles(mesh):
    p = mesh.nodes[mesh.triangles]
    a = np.linalg.norm(p[:, 1] - p[:, 2], axis=1)
    b = np.linalg.norm(p[:, 2] - p[:, 0], axis=1)
    c = np.linalg.norm(p[:, 0] - p[:, 1], axis=1)

    def at(x, y, z):
        return np.degrees(np.arccos(np.clip((y * y + z * z - x * x) / (2 * y * z), -1, 1)))
    return np.stack([at(a, b, c), at(b, c, a), at(c, a, b)], axis=1)


def size_transitions(mesh):
    """(largest area ratio of two triangles sharing an edge, largest ratio of a node's longest to shortest edge)."""
    X, T = mesh.nodes, mesh.triangles
    p = X[T]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    pairs = np.sort(np.stack([T[:, [1, 2, 0]], T[:, [2, 0, 1]]], -1), -1).reshape(-1, 2)
    edges, inverse = np.unique(pairs, axis=0, return_inverse=True)
    owner = np.repeat(np.arange(len(T)), 3)
    order = np.argsort(inverse.ravel(), kind="stable")
    e_sorted, t_sorted = inverse.ravel()[order], owner[order]
    twin = e_sorted[1:] == e_sorted[:-1]
    a1, a2 = area[t_sorted[:-1][twin]], area[t_sorted[1:][twin]]
    area_ratio = float(np.max(np.maximum(a1, a2) / np.minimum(a1, a2))) if len(a1) else 1.0
    length = np.linalg.norm(X[edges[:, 0]] - X[edges[:, 1]], axis=1)
    lo, hi = np.full(len(X), np.inf), np.zeros(len(X))
    for k in (0, 1):
        np.minimum.at(lo, edges[:, k], length)
        np.maximum.at(hi, edges[:, k], length)
    used = np.isfinite(lo)
    return area_ratio, float(np.max(hi[used] / lo[used]))


@pytest.mark.parametrize("smooth", [2, 0])
@pytest.mark.parametrize("scale", SCALES)
@pytest.mark.parametrize("name", sorted(CASES))
def test_m1_the_final_mesh_is_conforming_delaunay(name, scale, smooth):
    mesh = CASES[name](scale, smooth=smooth)
    assert violations(mesh) == (0, 0)


@pytest.mark.parametrize("name", sorted(CASES))
def test_m3_m4_m5_counts_quality_and_unchanged_meshes(name, monkeypatch):
    for scale in SCALES:
        new = CASES[name](scale)
        old = today(CASES[name], scale, monkeypatch)
        # M3: only node positions may move
        assert new.num_nodes == old.num_nodes and np.array_equal(new.triangles, old.triangles)
        assert np.array_equal(new.regions, old.regions)
        # M4
        a_new, a_old = angles(new), angles(old)
        floor = min(float(a_old.min()), MIN_ANGLE.get(name, 28.0)) - 1e-9
        assert float(a_new.min()) >= floor, (name, scale, float(a_new.min()), floor)
        mean_new, mean_old = float(a_new.min(axis=1).mean()), float(a_old.min(axis=1).mean())
        assert abs(mean_new / mean_old - 1.0) <= 1e-2, (name, scale, mean_new, mean_old)
        area_new, edge_new = size_transitions(new)
        area_old, edge_old = size_transitions(old)
        moved = int(np.sum(np.any(new.nodes != old.nodes, axis=1)))
        print(f"M4 {name} @ {scale:g}: smallest angle {a_old.min():.3f} -> {a_new.min():.3f} deg, mean smallest "
              f"{mean_old:.3f} -> {mean_new:.3f}; largest adjacent area ratio {area_old:.3f} -> {area_new:.3f}, "
              f"node edge ratio {edge_old:.3f} -> {edge_new:.3f}; {moved} of {new.num_nodes} nodes moved; "
              f"today's violations {violations(old)}")
        # M5: a mesh whose smoothing creates no violation today is unchanged, bit for bit
        if violations(old) == (0, 0):
            assert np.array_equal(new.nodes, old.nodes) and np.array_equal(new.triangles, old.triangles)


def test_m5_a_mesh_without_violations_today_is_byte_identical(monkeypatch):
    """The acute wedge's smoothing creates no violation today (the survey), so it must not move."""
    for scale in SCALES:
        old = today(acute, scale, monkeypatch)
        assert violations(old) == (0, 0)
        new = acute(scale)
        assert new.nodes.tobytes() == old.nodes.tobytes() and new.triangles.tobytes() == old.triangles.tobytes()


def test_m8_i_without_the_condition_the_docstring_example_fails(monkeypatch):
    assert violations(today(docstring, 1.0, monkeypatch)) != (0, 0)


def test_m8_ii_checking_interior_edges_only_misses_a_segment_edge(monkeypatch):
    found = []
    with monkeypatch.context() as m:
        m.setattr(refine, "_CHECK_SEGMENTS", False)
        for build in (disk_in_box, diode):
            for scale in SCALES:
                found.append(violations(build(scale)))
    print("M8 (ii) violations (all elements, per region):", found)
    assert any(v != (0, 0) for v in found)


def strip():
    """``test_refine_cost``'s strip 0.2 / 0.06: 639 interior edges at -1.3e-10 relative before any smoothing."""
    import test_refine_cost
    return test_refine_cost.CORPUS["strip 0.2 / 0.06"]()


def _no_worse_than_unsmoothed():
    domain, kwargs = strip()
    smoothed, unsmoothed = GENERATE(domain, **kwargs), GENERATE(domain, **{**kwargs, "smooth": 0})
    counts, counts0 = violations(smoothed), violations(unsmoothed)
    print("strip: violations", counts, "worst", worst(smoothed), "| smooth=0:", counts0, worst(unsmoothed))
    return counts[0] <= counts0[0] and counts[1] <= counts0[1] and worst(smoothed) >= worst(unsmoothed)


def test_m1_post_hoc_the_smoothing_does_not_deepen_a_rounding_violation():
    assert _no_worse_than_unsmoothed()


def test_m1_post_hoc_injection_the_old_acceptance_deepens_it(monkeypatch):
    """The rule before the fix: reject only violations a move creates, so an edge already bad by rounding can be
    driven far below the bound (measured -0.094 against -1.3e-10)."""
    def created_only(self, old, new):
        return self.bad_triangles(new) & ~self.bad_triangles(old)
    monkeypatch.setattr(refine._DelaunayEdges, "worsened_triangles", created_only)
    assert not _no_worse_than_unsmoothed()


@pytest.mark.slow
def test_m9_generate_costs_at_most_20_percent_more(monkeypatch):
    def timed(fn):
        times = []
        for _ in range(3):
            t = time.perf_counter()
            for build in CASES.values():
                fn(build)
            times.append(time.perf_counter() - t)
        return statistics.median(times)

    new = timed(lambda build: build(1.0))
    old = timed(lambda build: today(build, 1.0, monkeypatch))
    print(f"M9: generate over the M1 inputs at scale 1: {old:.3f} s -> {new:.3f} s ({new / old - 1:+.1%})")
    assert new <= 1.2 * old
