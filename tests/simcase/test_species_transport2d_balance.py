# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A steady species solve whose balance is open by more than 1e-10 of its largest term takes one Newton step more (criteria
registered 2026-12-24, before the code)."""
import numpy as np
import pytest

from galerkin import _species_core, species_transport
from simcase import Document, examples, run


def solved(name):
    """The solve of a shipped example, and the largest closure of a species over the largest term of its balance."""
    result = run(Document.from_dict(examples.EXAMPLES[name]), verbose=False).solved
    left = 0.0
    for species in result.concentration:
        t = result.balance[species]
        terms = [*t["diffusive_inflow"].values(), t["assembled_advection"], t["production"], t["source"]]
        left = max(left, abs(t["closure"])/max(map(abs, terms)))
    return result, left


def test_the_shipped_channel_closes(monkeypatch):
    result, left = solved("species_channel_stokes_reactor")
    monkeypatch.setattr(species_transport, "BALANCE", np.inf)
    before, open_ = solved("species_channel_stokes_reactor")
    assert open_ > 1e-10 >= left
    assert result.iteration_count == before.iteration_count + 1
    for name, value in before.concentration.items():
        assert np.max(np.abs(result.concentration[name] - value)) <= 1e-8*np.max(np.abs(value))


def test_a_solve_whose_balance_holds_is_the_same_bit_for_bit(monkeypatch):
    result, left = solved("species_tubular_reactor")
    monkeypatch.setattr(species_transport, "BALANCE", np.inf)
    before, _left = solved("species_tubular_reactor")
    assert left <= 1e-10 and result.iteration_count == before.iteration_count
    assert all(np.array_equal(result.concentration[name], value) for name, value in before.concentration.items())


@pytest.mark.parametrize("error", [ValueError, RuntimeError, MemoryError])
def test_a_further_step_that_fails_leaves_the_converged_state(error, monkeypatch):
    plain = _species_core.balanced

    def failing(problem, *state):
        def factor(matrix):
            raise error
        problem.factor = factor
        return plain(problem, *state)
    with monkeypatch.context() as patch:
        patch.setattr(species_transport, "BALANCE", np.inf)
        before, open_ = solved("species_channel_stokes_reactor")
    monkeypatch.setattr(_species_core, "balanced", failing)
    result, left = solved("species_channel_stokes_reactor")
    assert left == open_ > 1e-10
    assert all(np.array_equal(result.concentration[name], value) for name, value in before.concentration.items())
