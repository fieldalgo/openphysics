"""The memory count before a contact solve (cad_document_v17.md section 11.10), against its measurements
(data/cad_memory_contact.json): the count refuses no measured run, its bytes per entry sit just under the smallest
measured, the two sides of a pair are counted as one node, and a count over the limit is refused with
``contact_memory``."""
import json
import math
import types
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_fill, cad_structure

DATA = json.loads((Path(__file__).parent / "data" / "cad_memory_contact.json").read_text(encoding="utf-8"))
MB = 2.0 ** 20


@pytest.mark.parametrize("run", DATA["runs"], ids=lambda r: f"{r['model'][:10]} h={r['h_mm']}")
def test_the_count_refuses_no_measured_run(run):
    """What the run held before the solve plus the low side per counted entry is at most its peak."""
    assert run["unknowns"] > cad_fill.CONTACT_UNCOUNTED
    assert cad_fill.contact_mb(run, run["held_mb"]) <= run["peak_mb"]


def test_the_low_side_is_close_under_the_smallest_measured():
    per = [(r["peak_mb"] - r["held_mb"]) * MB / r["entries"] for r in DATA["runs"]]
    assert cad_fill.CONTACT_LOW_BYTES <= min(per) < cad_fill.CONTACT_LOW_BYTES + 1


def split_box(n=16):
    """A unit box of n³ cubes, six tetrahedra each, split at x = 1/2 into two bodies whose nodes on that plane are
    doubled (the split of a pair, ``source`` each node's number before it), held at x = 0 and x = 1."""
    g = np.linspace(0.0, 1.0, n + 1)
    nodes = np.array(np.meshgrid(g, g, g, indexing="ij")).reshape(3, -1).T
    at = lambda i, j, k: (i * (n + 1) + j) * (n + 1) + k                           # noqa: E731
    cube = [(0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7)]
    cells = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                c = [at(i + a, j + b, k + d) for a in (0, 1) for b in (0, 1) for d in (0, 1)]
                cells += [[c[v] for v in t] for t in cube]
    cells = np.array(cells)
    mid = np.flatnonzero(np.isclose(nodes[:, 0], 0.5))
    twin = np.arange(len(nodes))
    twin[mid] = len(nodes) + np.arange(len(mid))
    right = nodes[cells].mean(axis=1)[:, 0] > 0.5
    split = cells.copy()
    split[right] = twin[cells[right]]
    all_nodes = np.vstack([nodes, nodes[mid]])
    source = np.concatenate([np.arange(len(nodes)), mid])
    held = [(int(v), c) for v in np.flatnonzero(np.isclose(nodes[:, 0], 0.0) | np.isclose(nodes[:, 0], 1.0)) for c in range(3)]
    return dict(nodes=nodes, cells=cells, split_nodes=all_nodes, split_cells=split, source=source, held=held)


@pytest.mark.parametrize("run", DATA["iterative_runs"], ids=lambda r: f"h={r['h_mm']}")
def test_the_iterative_count_refuses_no_measured_run(run):
    """Section 11.10's second step at order 2: what the run held before the solve plus CONTACT_ITERATIVE_BYTES per entry
    of the split ten-node stiffness is at least the run's peak."""
    assert run["held_mb"] + cad_fill.CONTACT_ITERATIVE_BYTES * run["entries"] / MB >= run["peak_mb"]


def test_the_iterative_bytes_are_close_over_the_largest_measured():
    per = [(r["peak_mb"] - r["held_mb"]) * MB / r["entries"] for r in DATA["iterative_runs"]]
    assert max(per) <= cad_fill.CONTACT_ITERATIVE_BYTES < max(per) + 5


def test_the_two_sides_of_a_pair_are_counted_as_one_node():
    """The joined count of the split box is the count of the box that was never split."""
    box = split_box()
    joined = cad_fill.contact_check(box["split_nodes"], box["split_cells"], box["source"], box["held"])
    whole = cad_fill.contact_check(box["nodes"], box["cells"], np.arange(len(box["nodes"])), box["held"])
    assert joined["method"] == whole["method"] == "count" and joined["fits"]
    assert joined["unknowns"] == whole["unknowns"] + 3 * (len(box["split_nodes"]) - len(box["nodes"]))
    assert joined["counts"]["entries"] == whole["counts"]["entries"] > 0


def test_a_count_over_the_limit_is_refused_before_any_factor(monkeypatch):
    """Under a limit smaller than what the run holds, the count does not fit, and the refusal says so with the params
    of section 11.9."""
    box = split_box()
    monkeypatch.setenv("OPENPHYSICS_CAD_MEMORY_LIMIT_MB", "64")
    check = cad_fill.contact_check(box["split_nodes"], box["split_cells"], box["source"], box["held"])
    assert not check["fits"] and check["method"] in ("count", "count_capped", "count_failed")
    refusal = cad_structure.contact_memory_refusal(check, 289)
    assert refusal["ok"] is False and refusal["code"] == "CAD_STRUCTURE"
    assert list(refusal["params"]) == ["reason", "unknowns", "contact_vertices", "need_mb", "limit_mb", "element_order"]
    assert refusal["params"]["reason"] == "contact_memory" and refusal["params"]["limit_mb"] == 64
    assert refusal["params"]["contact_vertices"] == 289 and refusal["params"]["element_order"] == 1


def _counted(monkeypatch, answers, resident=100.0, limit=443):
    """contact_check on the split box with the referee answering ``answers`` in turn (recording each share asked)."""
    from simcase.studio import cad_memory
    shares, queue = [], list(answers)
    monkeypatch.setenv("OPENPHYSICS_CAD_MEMORY_LIMIT_MB", str(limit))
    monkeypatch.setattr(cad_memory, "resident_mb", lambda: resident)
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: (shares.append(a[3]), queue.pop(0))[1])
    box = split_box()
    return cad_fill.contact_check(box["split_nodes"], box["split_cells"], box["source"], box["held"]), shares


def test_a_count_stopped_at_its_share_is_counted_again_with_the_memory_left(monkeypatch):
    """Section 11.10: a count stopped at its share of the limit does not refuse a run that fits; it is counted again with
    all the memory the run has left, and that count decides."""
    check, shares = _counted(monkeypatch, [dict(capped="watchdog"), dict(entries=1_000_000)])
    assert shares == [int(cad_fill.REFEREE_SHARE * 443), 443 - 100]
    assert check["method"] == "count" and check["fits"]


def test_a_count_not_finished_refuses_only_over_the_limit(monkeypatch):
    """Stopped with all the memory left, the count alone is over the limit: refused, its count above it. Failed for
    another reason, the run starts where the compact bound fits (the watchdog stays), and is refused where it does not."""
    check, shares = _counted(monkeypatch, [dict(capped="watchdog"), dict(capped="watchdog")])
    assert len(shares) == 2 and check["method"] == "count_capped" and not check["fits"] and check["factor_mb"] > 443
    check, shares = _counted(monkeypatch, [dict(error="boom")])
    assert shares == [int(cad_fill.REFEREE_SHARE * 443)] and check["method"] == "count_failed"
    assert check["fits"] == (check["factor_mb"] <= 443)
    check, _ = _counted(monkeypatch, [dict(error="boom")], limit=1)
    assert not check["fits"]


@pytest.mark.parametrize("answers", [[dict(entries=10**9)], [dict(capped="watchdog")] * 2, [dict(error="boom")],
                                     [dict(capped="watchdog"), dict(entries=10**9)]])
@pytest.mark.parametrize("order", [1, 2])
def test_every_contact_memory_refusal_needs_more_than_its_limit(monkeypatch, answers, order):
    """Whatever the count answered, at either order and with PyAMG or without, a refused run's need_mb is over its
    limit_mb, so that no refusal turns away a run it counted as fitting."""
    import simcase
    for limit in (2, 443):
        for amg in (False, True):
            monkeypatch.setattr(simcase, "amg_available", lambda amg=amg: amg)
            check, _ = _counted(monkeypatch, list(answers), limit=limit, resident=1.0)
            if order == 2 and not check["fits"]:
                lifted = types.SimpleNamespace(nodes=np.zeros((20, 3)), tets=np.arange(10)[None], unknowns=60)
                check = cad_structure.contact_second_check(check, lifted, {})
            if not check["fits"]:
                params = cad_structure.contact_memory_refusal(check, 40, order)["params"]
                assert params["need_mb"] > params["limit_mb"] == limit


def test_at_order_2_the_two_sides_edge_nodes_are_counted_as_one_node():
    """Section 11.10 at order 2: the ten-node mesh's nodes numbered as before the split (cad_structure.quadratic_source),
    so that the joined count of the split box is that of the ten-node box that was never split."""
    import types
    from galerkin.mesh3d import Mesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    box = split_box(8)
    split = QuadraticMesh3D(Mesh3D(box["split_nodes"], box["split_cells"]))
    whole = QuadraticMesh3D(Mesh3D(box["nodes"], box["cells"]))
    source = cad_structure.quadratic_source(types.SimpleNamespace(source=box["source"]), split)
    assert len(np.unique(source)) == whole.num_nodes
    held = lambda q: [(int(v), c) for v in np.flatnonzero(np.isclose(q.nodes[:, 0], 0.0) | np.isclose(q.nodes[:, 0], 1.0))   # noqa: E731
                      for c in range(3)]
    joined = cad_fill.contact_check(np.asarray(split.nodes), np.asarray(split.tets), source, held(split))
    alone = cad_fill.contact_check(np.asarray(whole.nodes), np.asarray(whole.tets), np.arange(whole.num_nodes), held(whole))
    assert joined["method"] == alone["method"] == "count"
    assert joined["counts"]["entries"] == alone["counts"]["entries"] > 0


def test_an_order_2_contact_run_stopped_at_the_memory_limit_is_solved_again_without_a_factor(monkeypatch):
    """Section 11.10: an order 2 structural run stopped by the memory watchdog is solved once more with the iteration
    alone (version 16 section 15.4); one that solves a pair in contact is solved once more without a factor where PyAMG
    loads, and its stop stands at order 1 or without PyAMG, where the contact solve has no route without a factor."""
    import simcase
    from simcase.studio import cad_structure_p2
    stop = dict(ok=False, code="CAD_RESULT_LIMIT", params=dict(reason="memory", limit=588, mechanism="rss_watchdog"))
    study = dict(id="study91", kind="structural", element_order=2)
    plain = dict(kind="structural", study=study, structure=dict(contacts=[]))
    assert cad_structure_p2.retry_after_memory_stop(stop, plain)
    contact = dict(plain, structure=dict(contacts=[dict(tag="~body3|body6", slave="body3", master="body6")]))
    monkeypatch.setattr(simcase, "amg_available", lambda: True)
    assert cad_structure_p2.retry_after_memory_stop(stop, contact)
    assert not cad_structure_p2.retry_after_memory_stop(stop, dict(contact, **{cad_structure_p2.RETRY_KEY: True}))
    assert not cad_structure_p2.retry_after_memory_stop(stop, dict(contact, study=dict(study, element_order=1)))
    monkeypatch.setattr(simcase, "amg_available", lambda: False)
    assert not cad_structure_p2.retry_after_memory_stop(stop, contact)


def test_the_stiffness_entries_are_nine_per_pair_of_nodes_sharing_an_element():
    one = np.array([[0, 1, 2, 3]])
    assert cad_fill.stiffness_entries(4, one) == 9 * 16
    two = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])                  # a shared face of three nodes
    assert cad_fill.stiffness_entries(5, two) == 9 * (16 + 16 - 9)
    assert cad_fill.stiffness_entries(10, np.arange(10)[None]) == 9 * 100


def test_at_order_2_the_second_step_needs_pyamg_and_says_so(monkeypatch):
    """Section 11.10: where the factor does not fit at order 2, the iteration without a factor is counted where PyAMG
    loads; without it the refusal names PyAMG, and a count over the limit even without a factor names both."""
    import simcase
    direct = dict(fits=False, factor_mb=900.0, method="count", unknowns=60000)
    lifted = types.SimpleNamespace(nodes=np.zeros((20, 3)), tets=np.arange(10)[None], unknowns=60)
    monkeypatch.setattr(simcase, "amg_available", lambda: False)
    check = cad_structure.contact_second_check(direct, lifted, {})
    assert check["fits"] is False and check["iterative"] == "unavailable"
    refusal = cad_structure.contact_memory_refusal(check, 40, 2)
    assert "PyAMG" in refusal["refused"] and refusal["params"]["need_mb"] == 900
    assert list(refusal["params"]) == ["reason", "unknowns", "contact_vertices", "need_mb", "limit_mb", "element_order", "direct_mb", "iterative"]
    assert refusal["params"]["direct_mb"] == 900 and refusal["params"]["iterative"] == "unavailable"
    monkeypatch.setattr(simcase, "amg_available", lambda: True)
    monkeypatch.setenv("OPENPHYSICS_CAD_MEMORY_LIMIT_MB", "64")
    check = cad_structure.contact_second_check(direct, lifted, {})
    assert check["method"] == "iterative" and check["entries"] == 900 and check["direct_mb"] == 900.0
    assert check["fits"] is False                                   # the run already holds more than 64 MB
    refusal = cad_structure.contact_memory_refusal(check, 40, 2)
    assert "even without a factor" in refusal["refused"] and refusal["params"]["need_mb"] == math.ceil(check["factor_mb"])
    assert list(refusal["params"]) == ["reason", "unknowns", "contact_vertices", "need_mb", "limit_mb", "element_order", "direct_mb"]
    assert refusal["params"]["direct_mb"] == 900


def test_at_order_2_a_screen_tells_a_missing_pyamg_from_neither_fitting_by_the_params(monkeypatch):
    """Section 11.9: the two order 2 refusals differ in their params alone, not only in the message: ``iterative``
    "unavailable" only where PyAMG is missing, ``direct_mb`` in both; an order 1 refusal has neither."""
    import simcase
    direct = dict(fits=False, factor_mb=899.2, method="count", unknowns=60000)
    lifted = types.SimpleNamespace(nodes=np.zeros((20, 3)), tets=np.arange(10)[None], unknowns=60)
    monkeypatch.setenv("OPENPHYSICS_CAD_MEMORY_LIMIT_MB", "64")
    params = {}
    for amg in (False, True):
        monkeypatch.setattr(simcase, "amg_available", lambda amg=amg: amg)
        check = cad_structure.contact_second_check(direct, lifted, {})
        params[amg] = cad_structure.contact_memory_refusal(check, 40, 2)["params"]
    assert params[False]["iterative"] == "unavailable" and "iterative" not in params[True]
    assert params[False]["direct_mb"] == params[True]["direct_mb"] == 900
    first = cad_structure.contact_memory_refusal(direct, 40, 1)["params"]
    assert "direct_mb" not in first and "iterative" not in first


def test_a_factored_contact_record_says_so_in_its_solver_path():
    factored = types.SimpleNamespace(factorized=True, inner_iterations=0)
    assert cad_structure.contact_solver_path(factored) == dict(preconditioner=None, iterations=0, factorized=True)
    iterated = types.SimpleNamespace(factorized=False, inner_iterations=417)
    assert cad_structure.contact_solver_path(iterated) == dict(preconditioner="amg", iterations=417, factorized=False)
