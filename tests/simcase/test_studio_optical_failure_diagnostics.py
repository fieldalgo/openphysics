# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A failed optical job whose candidate record holds a non-finite number still answers its polls.

A PML search that accepts no candidate raises ``ModeSelectionError`` with the record of every
candidate searched, which keeps a NaN or infinite residual or fraction as it is (and names the
reason). The server stored that record under the job's ``open_boundary`` and returned it from
``/api/jobs/{id}``, whose JSON reply refuses non-finite numbers: every status poll was a 500, so the
page never learned the job had failed. The record is now stored with each non-finite number as
null, as the runner writes them; finite numbers are unchanged.
"""
import math

import pytest


@pytest.fixture
def server():
    pytest.importorskip("fastapi")
    from simcase.studio import server
    return server


def record():
    nan, inf = float("nan"), float("inf")
    return dict(schema="openphysics.pml-candidates/1", requested_modes=1, returned_modes=0,
                candidates=[dict(candidate=1, neff_real=2.4, neff_imag=1e-5, pencil_residual=nan,
                                 physical_l2_fraction=0.9, pml_l2_fraction=0.1, reasons=["pencil_residual"],
                                 selected=False, attenuation_status="resolved_sign"),
                            dict(candidate=2, neff_real=inf, neff_imag=-inf, pencil_residual=1e-12,
                                 physical_l2_fraction=nan, pml_l2_fraction=nan,
                                 reasons=["not_finite_forward", "low_physical_l2_fraction"],
                                 selected=False, attenuation_status="resolved_sign")],
                physical_bounds=[-1.5e-6, 1.5e-6, -1.2e-6, 1.2e-6])


def test_a_failed_search_with_non_finite_numbers_answers_its_status_polls(server, monkeypatch):
    from fastapi.testclient import TestClient
    from simcase.physics_pml_modes import ModeSelectionError

    def failing(doc, verbose=False, on_event=None):
        raise ModeSelectionError("PML search accepted 0 of 1 requested modes", record())

    monkeypatch.setattr(server, "run", failing)
    job = "0badf00d"
    monkeypatch.setitem(server._jobs, job, {"status": "running", "log": [], "result": None, "error": None, "step": None})
    server._run_job(job, None)
    client = TestClient(server.app, raise_server_exceptions=False)
    for _ in range(2):                                   # every poll, not only the first
        reply = client.get(f"/api/jobs/{job}")
        assert reply.status_code == 200, reply.text
    status = reply.json()
    assert status["status"] == "error" and status["error"].startswith("ModeSelectionError: PML search accepted 0")
    first, second = status["open_boundary"]["candidates"]
    assert first["pencil_residual"] is None and first["physical_l2_fraction"] == 0.9 and first["neff_imag"] == 1e-5
    assert [second[k] for k in ("neff_real", "neff_imag", "physical_l2_fraction", "pml_l2_fraction")] == [None] * 4
    assert second["pencil_residual"] == 1e-12 and second["reasons"] == ["not_finite_forward", "low_physical_l2_fraction"]
    assert status["open_boundary"]["physical_bounds"] == [-1.5e-6, 1.5e-6, -1.2e-6, 1.2e-6]
    # the exception's own record is left as it was
    assert math.isnan(record()["candidates"][0]["pencil_residual"])
