# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether an order 2 elastic system may be factored (``simcase.studio.cad_fill``, cad_document_v16.md section
15.4): the smaller of the compact bound 145 + 6.269e-7 n² MB and the referee 145 + 2.35e-5 x the estimated factor
entries, the referee run in a child process limited to 0.3 of the memory limit.

The measured factorizations (data/cad_factor_referee_p2.json) keep both bounds above them. Two deliberately awkward
shapes are kept as small meshes here: a rod at 45 degrees, which a cut-based model underestimated (436 MB measured
against 291 MB), and a cube with a long arm, which sets the referee's coefficient (0.949 of it).
"""
import json
import math
from pathlib import Path

import numpy as np
import pytest

from galerkin.core.cholesky import CholeskyFactor
from simcase import factor_entries_estimate_p2
from simcase.studio import cad_fill, cad_limits

DATA = json.loads((Path(__file__).parent / "data" / "cad_factor_referee_p2.json").read_text())


def test_every_measured_factorization_is_under_both_bounds():
    runs = DATA["runs"]
    assert len(runs) == 37
    for run in runs:
        referee = cad_fill.referee_mb(run["estimated_entries"])
        compact = cad_limits.factor_mb_p2(run["unknowns"])
        assert run["peak_mb"] <= 0.95 * referee, run
        assert run["peak_mb"] <= compact, run
    shapes = {r["model"] for r in runs if r["source"] == "voxel mesh, adversarial"}
    assert {"rod45 h1", "cubearm h1", "heatsink h1", "ring h1", "bumps h1", "uchannel h1", "lplate h1"} <= shapes
    worst = max(runs, key=lambda r: r["peak_mb"] / cad_fill.referee_mb(r["estimated_entries"]))
    assert worst["model"] == "cubearm h1" and worst["peak_mb"] / cad_fill.referee_mb(worst["estimated_entries"]) > 0.94


def voxel_mesh(shape, h):
    """A ten-node mesh of Kuhn tetrahedra (galerkin box_mesh) on kept cubes, in metres; held on its first face."""
    from galerkin import QuadraticMesh3D
    from galerkin.mesh3d import Mesh3D, box_mesh
    box = {"rod45": (80, 4, 4), "cubearm": (48, 8, 8)}[shape]
    full = box_mesh(*box, *(max(1, int(round(b / h))) for b in box))
    tets = np.asarray(full.tets)
    centre = np.asarray(full.nodes)[tets].mean(axis=1)
    if shape == "cubearm":            # an 8 mm cube with a 2 x 2 x 40 arm
        x, y, z = centre.T
        keep = (x < 8) | ((y > 3) & (y < 5) & (z > 3) & (z < 5))
        tets = tets[keep]
    used, inverse = np.unique(tets, return_inverse=True)
    nodes = np.asarray(full.nodes)[used] * 1e-3
    if shape == "rod45":              # turned 45 degrees about z
        c = np.sqrt(0.5)
        nodes = np.column_stack([c * (nodes[:, 0] - nodes[:, 1]), c * (nodes[:, 0] + nodes[:, 1]), nodes[:, 2]])
    q = QuadraticMesh3D.from_mesh(Mesh3D(nodes, inverse.reshape(-1, 4)))
    qn = np.asarray(q.nodes)
    first = (qn[:, 0] + qn[:, 1]) if shape == "rod45" else qn[:, 0]
    held = np.flatnonzero(first <= first.min() + 1e-12)
    return q, held


@pytest.mark.parametrize("shape, h", [("rod45", 1.0), ("cubearm", 1.0)])
def test_the_estimate_follows_the_real_factor_on_the_awkward_shapes(shape, h):
    """Never far below the entries of SuperLU's factor (0.81 the lowest on the large meshes); above them is the safe side
    (the small rod: 1.33). The Cholesky factor, which larger sections take first, holds fewer than estimated; SuperLU's is still
    made when it refuses the matrix, so the estimate stays that of SuperLU's."""
    import galerkin._elasticity3d as elastic
    import galerkin._spd_solve as spd
    from galerkin._quadratic_elasticity3d import QuadraticEquilibrium
    q, held = voxel_mesh(shape, h)
    estimate = factor_entries_estimate_p2(len(q.nodes), np.asarray(q.tets), held)
    prescribed = {(int(n), c): 0.0 for n in held for c in range(3)}
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(spd, "ITERATIVE_ABOVE", 10 ** 12)     # every system factored, to count the real factors' entries

        def factored():
            return QuadraticEquilibrium(q, youngs_modulus=2e11, poisson_ratio=0.3,
                                        prescribed_displacement=prescribed).factor
        chosen = factored()
        patch.setattr(elastic, "DEFINITE_COUPLINGS", math.inf)
        factor = factored()
    real = factor.L.nnz + factor.U.nnz
    assert 0.75 <= estimate / real <= 1.5, (shape, estimate, real)
    assert isinstance(chosen, CholeskyFactor) == (shape == "cubearm")
    assert chosen.nnz <= estimate, (shape, estimate, chosen.nnz)


def test_held_nodes_are_those_held_in_all_three_components():
    prescribed = {(3, 0): 0.0, (3, 1): 0.0, (3, 2): 0.0, (5, 2): 0.0, (7, 0): 0.0, (7, 1): 0.0, (7, 2): 1e-6}
    assert cad_fill.held_nodes(prescribed) == [3, 7]


class Lifted:
    def __init__(self, q):
        self.nodes, self.tets = np.asarray(q.nodes), np.asarray(q.tets)
        self.unknowns = 3 * len(self.nodes)


def test_where_the_compact_bound_fits_no_referee_runs(monkeypatch):
    q, held = voxel_mesh("rod45", 2.0)
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: pytest.fail("the referee ran"))
    out = cad_fill.check(Lifted(q), {(int(n), c): 0.0 for n in held for c in range(3)})
    assert out == dict(fits=True, factor_mb=cad_limits.factor_mb_p2(3 * len(q.nodes)), method="n2")


def test_the_referee_child_answers_the_smaller_bound(monkeypatch):
    q, held = voxel_mesh("cubearm", 0.5)      # about 140,000 unknowns: a limit whose 0.3 the child needs is under n²
    lifted = Lifted(q)
    prescribed = {(int(n), c): 0.0 for n in held for c in range(3)}
    # a limit under the compact bound and well above the referee's own needs: the referee decides
    limit = int(cad_limits.factor_mb_p2(lifted.unknowns) * 0.9)
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(limit))
    out = cad_fill.check(lifted, prescribed)
    estimate = factor_entries_estimate_p2(len(q.nodes), np.asarray(q.tets), held)
    assert out["method"] == "referee"
    assert out["factor_mb"] == pytest.approx(min(cad_limits.factor_mb_p2(lifted.unknowns), cad_fill.referee_mb(estimate)))
    assert out["fits"] is (out["factor_mb"] <= limit)


def test_a_referee_stopped_at_its_own_limit_means_it_does_not_fit(monkeypatch):
    """A limit whose 0.3 share is below what a Python child needs at all: the referee's watchdog stops it."""
    q, held = voxel_mesh("cubearm", 1.0)
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "200")
    out = cad_fill.check(Lifted(q), {(int(n), c): 0.0 for n in held for c in range(3)})
    assert out["method"] == "referee_capped" and out["fits"] is False


def test_a_referee_that_fails_otherwise_is_told_apart():
    tets = np.array([[0, 1, 2, 3, 4, 5, 6, 7, 8, 99]])      # a node index past the nodes: the child raises
    answer = cad_fill.run_referee(10, tets, [], 4096)
    assert "error" in answer and answer["error"].startswith("IndexError")
    late = cad_fill.run_referee(10, tets[:, :10] % 10, [], 4096, timeout=0.001)
    assert late == dict(error="the referee exceeded its time limit")


@pytest.mark.parametrize("check, words", [
    (dict(fits=False, factor_mb=12_268.6, method="referee"), "factoring it would need about 12,269 MB, over"),
    (dict(fits=False, factor_mb=29_207.9, method="referee_capped"), "factoring it would need more than the 8,192 MB"),
    (dict(fits=False, factor_mb=29_207.9, method="referee_failed", reason="the referee exceeded its time limit"),
     "the check of its factorization's memory failed (the referee exceeded its time limit), so it was not factored"),
])
def test_the_unsolved_refusal_says_how_the_factorization_was_ruled_out(monkeypatch, check, words):
    from simcase.studio import cad_structure_p2
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    exc = ValueError("the elastic system of 209,000 unknowns was not solved: the iteration was not accepted (its cap, "
                     "its correction test or a check of the solve), and direct_fallback is off, so nothing was factored")
    refused = cad_structure_p2.unsolved_refusal(exc, 209_934, check)
    assert words in refused["refused"]
    params = refused["params"]
    assert params["factor_mb"] == math.ceil(check["factor_mb"])
    assert params["factor_check"] == check["method"]
    assert params.get("factor_check_reason") == check.get("reason")
