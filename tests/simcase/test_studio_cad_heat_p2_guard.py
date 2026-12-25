# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""cad_document_v16.md section 28.3: an order 2 steady heat whose iteration is not accepted is factored only when
its factorization fits the memory limit (section 15.4's rule, one unknown per node); otherwise CAD_HEAT unsolved,
and nothing is factored. The thermo-structural study's own order 2 heat takes it.

The iteration is made to refuse by a stand-in for ``galerkin._spd_solve.iterate_dirichlet`` returning None."""
import numpy as np
import pytest

from simcase.studio import cad_fill, cad_limits, cad_structure_p2

from test_studio_cad_order2 import AXIAL, LEFT, RIGHT, document, native, order, run  # noqa: F401


def _ten_node_box(n):
    from galerkin.mesh3d import box_mesh
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    space = QuadraticMesh3D(box_mesh(0.02, 0.02, 0.02, n, n, n))
    fixed = np.flatnonzero(space.nodes[:, 2] <= 1e-12)
    return space, fixed


def test_the_compact_bound_fits_without_a_count(monkeypatch):
    space, fixed = _ten_node_box(8)
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: pytest.fail("counted a factorization that fits"))
    check = cad_fill.heat_check_p2(len(space.nodes), space.tets, fixed)
    free = len(space.nodes) - len(fixed)
    assert check == dict(fits=True, factor_mb=cad_limits.factor_mb_p2(free), method="n2")


def test_over_the_compact_bound_the_referee_counts_one_unknown_per_node(monkeypatch):
    """At a limit of 150 MB the compact bound of 4,913 free unknowns (160 MB) is over it; the referee's estimate of
    the elastic factor over 9 is the heat factor's."""
    space, fixed = _ten_node_box(8)
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 150)
    seen = {}

    def referee(num_nodes, tets, held, limit_mb, **kwargs):
        seen.update(num_nodes=num_nodes, held=list(held), limit_mb=limit_mb)
        return dict(entries=9 * 200_000)
    monkeypatch.setattr(cad_fill, "run_referee", referee)
    check = cad_fill.heat_check_p2(len(space.nodes), space.tets, fixed)
    assert seen == dict(num_nodes=len(space.nodes), held=sorted(int(n) for n in fixed), limit_mb=45)
    assert check == dict(fits=True, factor_mb=pytest.approx(cad_fill.referee_mb(200_000)), method="referee")
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: dict(capped="watchdog"))
    assert cad_fill.heat_check_p2(len(space.nodes), space.tets, fixed)["method"] == "referee_capped"
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: dict(error="boom"))
    assert cad_fill.heat_check_p2(len(space.nodes), space.tets, fixed) == dict(
        fits=False, factor_mb=cad_limits.factor_mb_p2(len(space.nodes) - len(fixed)), method="referee_failed",
        reason="boom")


def test_a_real_referee_counts_the_heat_factorization(monkeypatch):
    space, fixed = _ten_node_box(8)
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 150)
    check = cad_fill.heat_check_p2(len(space.nodes), space.tets, fixed)
    assert check["method"] in ("referee", "referee_capped")


@pytest.mark.parametrize("method, words", [
    ("referee", "factoring it would need about 12,346 MB, over the 8,192 MB memory limit"),
    ("n2", "factoring it would need about 12,346 MB, over the 8,192 MB memory limit"),
    ("referee_capped", "factoring it would need more than 12,346 MB, over the 8,192 MB memory limit"),
    ("referee_failed", "its factorization's size could not be counted within the 8,192 MB memory limit")])
def test_the_refusal_says_what_was_not_solved(monkeypatch, method, words):
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 8192)
    check = dict(fits=False, factor_mb=12345.2, method=method, **({"reason": "boom"} if method == "referee_failed"
                                                                  else {}))
    out = cad_structure_p2.heat_unsolved_refusal(723_685, check, "diagonal")
    assert out["code"] == "CAD_HEAT" and out["ok"] is False
    assert out["refused"] == ("The heat system of 723,685 second-order unknowns was not solved: its iteration "
                              f"(diagonal preconditioner) was not accepted, and {words}. Use a larger mesh size or "
                              "element order 1.")
    assert list(out["params"]) == ["reason", "unknowns", "factor_mb", "limit_mb", "preconditioner", "element_order",
                                   "factor_check", *(["factor_check_reason"] if method == "referee_failed" else [])]
    assert out["params"]["factor_mb"] == 12346 and out["params"]["limit_mb"] == 8192


def _fresh():
    """No heat kept from an earlier run of the same document (cad_reuse): each run solves its own."""
    from simcase.studio import cad_reuse
    cad_reuse.STORE.clear()


@pytest.fixture
def refused_iteration(tmp_path, monkeypatch):
    """In the solve child (a ``sitecustomize`` on its path, which is the parent's sys.path): the order 2 heat
    iteration is not accepted, every factorization of it is written to a file, and with OPENPHYSICS_TEST_HEAT_OVER
    the guard's check answers "does not fit"."""
    hook = tmp_path / "hook"
    hook.mkdir()
    calls = tmp_path / "factored"
    (hook / "sitecustomize.py").write_text(
        "import os, sys\n"
        "if os.environ.get('OPENPHYSICS_TEST_NO_PYAMG'):\n"
        "    sys.modules['pyamg'] = None\n"
        "if os.environ.get('OPENPHYSICS_TEST_HEAT_CALLS'):\n"
        "    import galerkin._spd_solve as spd, galerkin._thermal3d_p2 as p2\n"
        "    spd.iterate_dirichlet = lambda *a, **k: None\n"
        "    direct = p2._solve_dirichlet\n"
        "    def counted(*a):\n"
        "        open(os.environ['OPENPHYSICS_TEST_HEAT_CALLS'], 'a').write('1')\n"
        "        return direct(*a)\n"
        "    p2._solve_dirichlet = counted\n"
        "    if os.environ.get('OPENPHYSICS_TEST_HEAT_OVER'):\n"
        "        from simcase.studio import cad_fill\n"
        "        cad_fill.heat_check_p2 = lambda *a: dict(fits=False, factor_mb=12345.2, method='referee')\n"
        "    if os.environ.get('OPENPHYSICS_TEST_NO_GUARD'):\n"
        "        from simcase.studio import cad_structure_p2\n"
        "        cad_structure_p2.heat_guard = lambda *a, **k: None\n")
    monkeypatch.syspath_prepend(str(hook))
    monkeypatch.setenv("OPENPHYSICS_TEST_HEAT_CALLS", str(calls))
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    _fresh()
    return lambda: len(calls.read_text()) if calls.exists() else 0


FIXED = dict(id="bc70", kind="fixed_temperature", kelvin=400, faces=[LEFT])
COLD = dict(id="bc71", kind="fixed_temperature", kelvin=300, faces=[RIGHT])
H_MM = 0.6                                     # 36,606 ten-node heat unknowns on the plate: iterated first


@pytest.mark.parametrize("hidden", [False, True])
def test_a_thermo_structural_heat_that_does_not_fit_is_refused_before_the_structure(native, order, refused_iteration,
                                                                                     monkeypatch, hidden):
    """The refusal names the solve child's preconditioner: AMG where PyAMG loads there, the diagonal with it hidden."""
    monkeypatch.setenv("OPENPHYSICS_TEST_HEAT_OVER", "1")
    if hidden:
        monkeypatch.setenv("OPENPHYSICS_TEST_NO_PYAMG", "1")
    used = "diagonal" if hidden else cad_structure_p2.preconditioner()
    reply = run(document([FIXED, COLD, *AXIAL], dict(kind="thermo_structural", reference_kelvin=300)), H_MM)
    assert reply["ok"] is False and reply["code"] == "CAD_HEAT", reply
    params = reply["params"]
    assert params["reason"] == "unsolved" and params["element_order"] == 2 and params["unknowns"] > 10_000
    assert params["factor_mb"] == 12346 and params["factor_check"] == "referee" and params["preconditioner"] == used
    assert refused_iteration() == 0                                               # nothing was factored


def test_a_heat_that_fits_after_a_refused_iteration_is_factored_as_before(native, order, refused_iteration,
                                                                          monkeypatch):
    doc = document([FIXED, COLD, *AXIAL], dict(kind="thermo_structural", reference_kelvin=300))
    guarded = run(doc, H_MM)
    assert guarded["ok"], guarded
    assert refused_iteration() == 1
    monkeypatch.setenv("OPENPHYSICS_TEST_NO_GUARD", "1")                          # today's path, no guard
    _fresh()
    plain = run(doc, H_MM)
    assert plain["ok"], plain
    assert refused_iteration() == 2                                               # each run factored its heat once
    a, b = guarded["record"], plain["record"]
    assert a["field"]["temperature_k"] == b["field"]["temperature_k"]
    assert a["field"]["displacement_m"] == b["field"]["displacement_m"]
    assert a["values"]["heat"] == b["values"]["heat"]
