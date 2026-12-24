# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.mesh_check`` of ``mechanics.elasticity3d`` on hexahedra: the gates HM1 to HM8, registered before the code (2026-12-24)."""
from __future__ import annotations

import copy
import dataclasses
import functools

import numpy as np
import pytest

import hexahedra_mesh_check_cases as cases
import solid_mesh_check_documents as documents
from simcase import Document, DocumentError, hexahedra_mesh_check as check, run
from simcase.listed_lines import ListedLine
from simcase.mechanics_mesh_check import CHANGE_LIMIT, compare
from simcase.mesh_check_peaks import CORNER_STRESS, MEAN_STRESS, judge, judge_corners

#: grids of each case by order, in every run and marked slow; the finest of order 2 (minutes) were run once, for the page of the check
FAST, SLOWER = {1: 2, 2: 1}, {1: 3, 2: 2}


def hexahedral(d, order=1, **mesh):
    d = copy.deepcopy(d)
    d["mesh"].update(element_type="hexahedron", **mesh)
    d["physics"]["p"]["element_order"] = order
    return d


def solved(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def entry(result):
    return result.summary()["mesh_check"]


def measure(pair):
    """(error, change) of the coarser grid's displacement, and the ``Peak`` of the corners and of the means."""
    a, b = pair.meshes
    volumes = np.asarray((b if b.hexes.shape[1] == 8 else b.linear_mesh).volumes())
    weights = np.bincount(np.asarray(b.hexes)[:, :8].ravel(), np.repeat(volumes / 8, 8), b.num_nodes)
    own = lambda v: compare(a.nodes, pair.displacement[0], b.nodes, v, None, weights=weights)              # noqa: E731
    got, true = own(pair.displacement[1]), own(pair.exact(b.nodes))
    lines = []
    if pair.exponent is not None:
        ends = ((0.0, 0.0, 0.0), (0.0, 0.0, cases.HEIGHT))
        lines = [ListedLine(ends, cases.HEIGHT, "the re-entrant edge", "strong", pair.exponent, segments=np.array([ends]))]
    grids = [(m.nodes, np.asarray(m.hexes)[:, :8]) for m in pair.meshes]
    return (true.deformation, max(got.deformation, got.total),
            judge_corners(CORNER_STRESS, lines, *((*g, v) for g, v in zip(grids, pair.corner))),
            judge(MEAN_STRESS, lines, *((*g, v) for g, v in zip(grids, pair.mean))))


@functools.cache
def measured(table, every):
    return [(name, order, n, *measure(pair), pair.peak) for name, (solve, grids) in getattr(cases, table).items()
            for order in cases.ORDERS for n in grids[:SLOWER[order] if every or table == "FINITE" else FAST[order]]
            for pair in [solve(n, order)]]


SLOW = [False, pytest.param(True, marks=pytest.mark.slow)]


@pytest.mark.parametrize("every", SLOW, ids=["fast", "every grid"])
def test_hm1_to_hm3_what_a_change_says_about_the_error(every):
    """Too few pairs have a large error for a verdict (fewer than the 15 registered), so the change is a number only."""
    found = [(e, c) for *_, e, c, _corner, _mean, _peak in measured("SMOOTH", every) + measured("LINES", every)]
    assert all(c > CHANGE_LIMIT for e, c in found if e > 0.15) and sum(e > 0.15 for e, _c in found) in range(1, 15)          # HM1
    right, settled = [c for e, c in found if e < 0.05], [e for e, c in found if c <= CHANGE_LIMIT]
    assert sum(c > CHANGE_LIMIT for c in right) <= 0.10 * len(right) and len(right) >= 15                                   # HM2
    assert max(settled) <= 0.15 and sum(e < 0.10 for e in settled) >= 0.95 * len(settled)                                   # HM3


@pytest.mark.parametrize("every", SLOW, ids=["fast", "every grid"])
def test_hm4_a_peak_along_a_line_without_limit(every):
    corners, means = zip(*[(c.rule, m.rule) for *_, c, m, _peak in measured("LINES", every)])
    for rules in (corners, means):
        assert rules.count("unbounded") >= 0.90 * len(rules) and "elsewhere" not in rules


@pytest.mark.parametrize("every", SLOW, ids=["fast", "every grid"])
def test_hm5_a_finite_peak_is_never_called_unlimited(every):
    found = measured("FINITE", every)
    assert {q.rule for *_, c, m, _peak in found for q in (c, m)} == {"elsewhere"}
    settled = [abs(1 - c.values[0] / peak) for *_, c, _m, peak in found if c.change <= CHANGE_LIMIT]
    assert settled and max(settled) < 0.15


def test_hm5_a_bounded_field_at_a_clamped_end():
    d = documents.elastic([], 1.0, {"x0": "fixed"}, {"x1": ["0 Pa", "0 Pa", "-1 MPa"]}, domain=(0, 10, -1, 1, 0, 2))
    d["materials"]["steel"]["poisson_ratio"] = 0.0
    result = solved(hexahedral(d))
    e = entry(result)
    assert e["listed_lines"] == [] and e["corner_von_mises_stress_peak"]["rule"] == "elsewhere"
    # the means still rise where the corner value has settled: told, without a warning of their own
    assert e["corner_von_mises_stress_peak"]["settled"] and e["von_mises_stress_peak"]["change"] > 0.2
    assert "read the value at the corners" in e["statement"]
    assert not [x for x in result.doc.diagnostics if x.code in ("W-MESH-CHANGE", "W-PEAK-UNBOUNDED")]


BOXES = ["L prism", "L prism, thin", "clamped bar", "inclusion", "two layers", "roller on a re-entrant face"]


@pytest.mark.parametrize("name, order", [(name, 1) for name in BOXES] + [      # all six held at order 2 too (2026-12-24, 1 min each)
    pytest.param(name, 2, marks=pytest.mark.slow) for name in ("L prism", "clamped bar")])
def test_hm6_documents(name, order):
    d, rules, lines = documents.DOCUMENTS[name]
    result = solved(hexahedral(d, order))
    e = entry(result)
    ends = lambda pair: tuple(sorted(tuple(round(float(c), 6) + 0.0 for c in p) for p in pair))              # noqa: E731
    found = sorted(ends(1e3 * np.asarray(q["ends"]["values"])) for q in e["listed_lines"])
    assert found == sorted(ends(pair) for pair, _angles in lines)
    assert e["corner_von_mises_stress_peak"]["rule"] in rules and e["von_mises_stress_peak"]["rule"] in ("unbounded", "at_point")
    codes = [x.code for x in result.doc.diagnostics]
    assert codes.count("W-PEAK-UNBOUNDED") == (e["corner_von_mises_stress_peak"]["rule"] == "unbounded")
    assert e["verdict"] == "not_judged" and e["second_hexahedra"] == 8 * e["hexahedra"]


SMALL = documents.elastic([documents.box("i", (-2.5, 2.5), (-2.5, 2.5), (0, 2.5), "soft")], 2.5, {"x0": "fixed"},
                          {"x1": ["1 MPa", "0 Pa", "-1 MPa"]})


@pytest.mark.parametrize("order", cases.ORDERS)
def test_hm7_the_results_stay_and_the_change_is_that_of_a_run_with_half_the_cells(order):
    d = hexahedral(SMALL, order)
    own, plain = solved(d), solved({**d, "results": {}})
    for key, value in plain.arrays().items():
        assert np.array_equal(value, own.arrays()[key]), key
    other = solved({**d, "results": {}, "mesh": {**d["mesh"], "element_size": "1.25 mm"}})
    e = entry(own)
    assert e["second_hexahedra"] == len(other.hexahedra) and e["second_nodes"] == other.mesh.num_nodes
    at = {tuple(p): i for i, p in enumerate(np.round(1e6 * other.mesh.nodes).astype(int).tolist())}
    same = [at[tuple(p)] for p in np.round(1e6 * own.mesh.nodes).astype(int).tolist()]
    fine = np.asarray(other.displacement)
    change = np.linalg.norm(np.asarray(own.displacement) - fine[same], axis=1).max() / np.linalg.norm(fine, axis=1)[same].max()
    assert e["displacement_change_with_rigid_motion"] == pytest.approx(change, rel=1e-10)
    for key, largest in (("von_mises_stress_peak", other.von_mises_stress.max()),
                         ("corner_von_mises_stress_peak", other.corner_von_mises_stress.max())):
        assert e[key]["second_value"]["value"] == pytest.approx(float(largest), rel=1e-10)


def test_hm7_a_rigid_motion_does_not_count():
    pair = cases.SMOOTH["bending 5"][0](2, 1)
    turn = np.array([[0, -3, 2], [3, 0, -1], [-2, 1, 0]]) * 1000 * np.abs(pair.displacement[0]).max()
    moved = dataclasses.replace(pair, displacement=tuple(u + m.nodes @ turn.T + turn[0] for u, m in zip(pair.displacement, pair.meshes)))
    b = pair.meshes[1]
    weights = np.bincount(np.asarray(b.hexes).ravel(), np.repeat(np.asarray(b.volumes()) / 8, 8), b.num_nodes)
    still, turned = (compare(q.meshes[0].nodes, q.displacement[0] * [1, 1, 1.01], b.nodes, q.displacement[1], None, weights=weights).deformation
                     if q is pair else compare(q.meshes[0].nodes, q.displacement[0] + 0.01 * pair.displacement[0] * [0, 0, 1], b.nodes,
                                               q.displacement[1], None, weights=weights).deformation for q in (pair, moved))
    assert still > 1e-3 and turned == pytest.approx(still, rel=1e-6)


def test_hm7_a_document_in_metres():
    metres = hexahedral(SMALL)
    c = metres["geometry"]["components"]["c"]
    c["length_unit"] = "m"
    for table in (c["domain"], *c["features"]):
        for key in table:
            if key[1:] in ("min", "max"):
                table[key] = table[key] * 1e-3
    a, b = entry(solved(hexahedral(SMALL))), entry(solved(metres))
    assert a["displacement_change"] == pytest.approx(b["displacement_change"], rel=1e-6)
    assert a["corner_von_mises_stress_peak"]["change"] == pytest.approx(b["corner_von_mises_stress_peak"]["change"], rel=1e-6)
    assert '"1.25 mm"' in solved(hexahedral(SMALL)).mesh_check._peak_text()


@pytest.fixture
def no_finer_grid(monkeypatch):
    def never(*_a):
        raise AssertionError("the finer grid was solved")
    monkeypatch.setattr(check, "_second", never)


def not_compared(d) -> str:
    result = solved(d)
    e, (warning,) = entry(result), [x for x in result.doc.diagnostics if x.code == "W-MESH-CHANGE"]
    assert e == {"checked": False, "verdict": "not_compared", "statement": warning.message} and len(result.displacement)
    return warning.message


def test_hm8_a_grid_that_is_too_large_is_told_before_the_finer_one_exists(monkeypatch, no_finer_grid):
    from simcase import mechanics_hexahedra3d as kind
    monkeypatch.setitem(kind.MAXIMUM_UNKNOWNS, 1, 1000)
    text = not_compared(hexahedral(SMALL))
    assert "every cell halved each way" in text and "above the limit of 1,000" in text and "can be checked (this one has" in text
    monkeypatch.undo()
    monkeypatch.setattr(check, "_second", None)
    monkeypatch.setattr(check.solid, "available_megabytes", lambda: 200.0)
    assert "80 % of the 200 MB available here" in not_compared(hexahedral(SMALL))


def test_hm8_the_way_of_the_second_solve(monkeypatch):
    class Blocks:
        def __init__(self, nodes):
            self.nodes = nodes

        def node_count(self, order):
            return self.nodes

        def count(self):
            return self.nodes
    monkeypatch.setattr(check.solid, "available_megabytes", lambda: None)
    assert check.plan(Blocks(3000), 1, 400).way == "factorisation"
    compact, large = check.plan(Blocks(8000), 2, 1000), check.plan(Blocks(100_000), 2, 12_500)
    assert (compact.way, compact.direct, large.way, large.direct) == ("iteration", True, "iteration", False)
    assert check.plan(Blocks(8000), 2, 1000, reach=5.0).way == "factorisation"
    assert check.plan(Blocks(100_000), 2, 12_500, reach=5.0).way == "iteration"
    with pytest.raises(DocumentError, match="reaches 20 thicknesses from its supports"):
        check.plan(Blocks(100_000), 2, 12_500, reach=20.0)
    assert check.plan(Blocks(100_000), 2, 12_500, slender=0.02, reach=20.0).way == "factorisation"


def test_hm8_a_second_solve_that_does_not_converge_is_refused_at_the_key():
    def solve(_doc, _blocks, direct):
        assert direct is False
        raise DocumentError("not solved", path="mesh.element_size", code="E-MESH-COUNT")
    size = check.Plan(2, 100_000, 12_000, 300_000, "iteration", False, 3000.0, 100.0, 4096.0, True)
    with pytest.raises(DocumentError, match="did not converge by iteration") as caught:
        check._second(solve, None, None, size)
    assert caught.value.path == "results.mesh_check"


def test_the_fill_is_counted_where_the_estimate_by_size_does_not_fit(monkeypatch):
    """HM-1: a slender body was refused by an estimate up to 3.5 times its memory."""
    class Blocks:
        def node_count(self, order):
            return 100_000

        def count(self):
            return 90_000
    monkeypatch.setattr(check.solid, "available_megabytes", lambda: None)
    asked = []

    def entries():
        asked.append(1)
        return 150_000_000
    size = check.plan(Blocks(), 1, 12_500, 0.8, 20.0, entries)
    assert size.way == "factorisation" and size.megabytes == pytest.approx(check.counted(1, 300_000, 150_000_000)) and asked == [1]
    assert size.megabytes < size.limit < check.megabytes(1, "factorisation", 300_000, 0.8)
    with pytest.raises(DocumentError, match=r"about 6,5\d\d MB by factorisation"):
        check.plan(Blocks(), 1, 12_500, 0.8, 20.0, lambda: 450_000_000)
    del asked[:]
    check.plan(Blocks(), 1, 12_500, 0.8, 0.0, entries)                        # a compact body iterates: nothing is counted
    assert not asked
    monkeypatch.setattr(check.solid, "available_megabytes", lambda: 100.0)
    with pytest.raises(DocumentError, match="No grid can be checked in so little memory"):
        check.plan(Blocks(), 1, 12_500)


@pytest.mark.parametrize("order", [1, 2])
def test_the_counted_fill_is_that_of_the_solve(order, monkeypatch):
    import galerkin._elasticity3d as engine
    own, found = engine.splu, []

    def factor(*args, **kwargs):
        found.append(own(*args, **kwargs))
        return found[-1]
    monkeypatch.setattr(engine, "splu", factor)
    result = solved({**hexahedral(documents.elastic([], 1.0, {"x0": "fixed"}, {"x1": ["1 MPa", "0 Pa", "0 Pa"]}, domain=(0, 16, 0, 4, 0, 4)), order), "results": {}})
    count = check.factor_entries(result.mesh.hexes, result.mesh.num_nodes)
    assert 0.98 * found[-1].nnz < count < 1.25 * found[-1].nnz
