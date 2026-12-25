# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""cad_document_v16.md section 28.3: the second-order steady heat iterates with the order 2 structure's preconditioner,
AMG where PyAMG is installed and the diagonal without it; its record and its unsolved refusal name the one used."""
import numpy as np

from simcase.studio import cad_limits, cad_structure_p2

from test_studio_cad_heat_order2 import every_node, in_process, plc, run, single_box, slab_with_source  # noqa: F401

H_MM = 0.6                                  # the slab's ten-node heat system is above 10,000 unknowns: iterated


def _without_pyamg(monkeypatch):
    import simcase
    monkeypatch.setattr(simcase, "amg_available", lambda: False)


def _heat_calls(monkeypatch, today=False):
    """galerkin's steady heat at order 2, watched: the preconditioner each call is given. ``today`` drops it from the
    call, as the run made it before this change (galerkin's default, the diagonal)."""
    from galerkin import thermal3d
    real, seen = thermal3d.solve_steady_heat_3d, []

    def watched(*args, **kwargs):
        if kwargs.get("element_order") == 2:
            seen.append(kwargs.get("preconditioner"))
            if today:
                kwargs.pop("preconditioner", None)
        return real(*args, **kwargs)
    monkeypatch.setattr(thermal3d, "solve_steady_heat_3d", watched)
    return seen


def test_without_pyamg_the_heat_keeps_the_diagonal_and_its_bits(plc, monkeypatch):
    plc.solid = single_box()
    doc = slab_with_source()
    in_process(monkeypatch)
    _without_pyamg(monkeypatch)
    seen = _heat_calls(monkeypatch)
    record = run(doc, h=H_MM, element_order=2)["record"]
    assert seen == ["diagonal"] and record["solver"]["preconditioner"] == "diagonal"
    from simcase.studio import cad_reuse
    cad_reuse.STORE.clear()
    before = _heat_calls(monkeypatch, today=True)
    today = run(doc, h=H_MM, element_order=2)["record"]
    assert before == ["diagonal"]
    assert record["field"]["temperature_k"] == today["field"]["temperature_k"]
    assert record["solver"] == today["solver"] and record["values"] == today["values"]


def test_the_heat_takes_the_structures_preconditioner_and_the_diagonals_answer(plc, monkeypatch):
    """Where PyAMG loads, AMG; its temperatures are the diagonal's within the iteration's tolerance (1e-14 to 1e-12 of
    the rise on the parts measured). Without PyAMG both runs are the diagonal's, to the bit."""
    plc.solid = single_box()
    doc = slab_with_source()
    in_process(monkeypatch)
    used = cad_structure_p2.preconditioner()
    record = run(doc, h=H_MM, element_order=2)["record"]
    assert record["solver"]["preconditioner"] == used and record["solver"]["factorized"] is False
    from simcase.studio import cad_reuse
    cad_reuse.STORE.clear()
    _without_pyamg(monkeypatch)
    diagonal = run(doc, h=H_MM, element_order=2)["record"]
    assert diagonal["solver"]["preconditioner"] == "diagonal"
    if used == "amg":
        assert record["solver"]["iterations"] < diagonal["solver"]["iterations"]
    _, T = every_node(record["field"])
    _, D = every_node(diagonal["field"])
    rise = np.abs(D - D.min()).max()
    assert np.abs(T - D).max() <= 1e-10 * rise


def test_the_unsolved_refusal_names_the_preconditioner_used(monkeypatch):
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 8192)
    monkeypatch.setattr("simcase.studio.cad_fill.heat_check_p2",
                        lambda *a, **k: dict(fits=False, factor_mb=12345.2, method="referee_capped"))
    for name in ("amg", "diagonal"):
        guard = cad_structure_p2.heat_guard(np.zeros((20, 3)), np.zeros((1, 10), dtype=int), {0: 300.0}, name)
        try:
            guard(19)
        except cad_structure_p2.HeatUnsolved as exc:
            refusal = exc.refusal
        else:
            raise AssertionError("the guard let a factorization that does not fit go on")
        assert refusal["params"]["preconditioner"] == name
        assert f"its iteration ({name} preconditioner) was not accepted" in refusal["refused"]
