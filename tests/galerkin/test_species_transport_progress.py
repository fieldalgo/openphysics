# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``progress`` of ``solve_species_transport`` (a run in time): a callback that only reads. The result's arrays have
the same SHA-256 with and without it; the reported time increases at every call and ends at the end time; the last
accepted count is the result's ``accepted_steps`` and the rejected count never decreases."""
import hashlib

import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin.mesh import rectangle_mesh

TIMES = [0.0, 0.4, 4.0, 40.0]


def _run(**extra):
    """Robertson in a 1 x 1 m square on 2 x 2 cells: stiff, so the adaptive steps vary in size."""
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    species = [st.DilutedSpecies(name=n, diffusion_coefficient=1e-9) for n in "ABC"]
    reactions = [st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=0.04),
                 st.MassActionReaction(stoichiometry={"B": -1, "C": 1}, forward_rate_constant=3e7,
                                       forward_orders={"B": 2}),
                 st.MassActionReaction(stoichiometry={"B": -1, "A": 1}, forward_rate_constant=1e4,
                                       forward_orders={"B": 1, "C": 1})]
    return st.solve_species_transport(mesh, species=species, reactions=reactions,
                                      initial_concentration={"A": 1.0, "B": 0.0, "C": 0.0}, time=TIMES,
                                      relative_tolerance=1e-6, concentration_tolerance=1e-12, **extra)


def _digest(result):
    h = hashlib.sha256()
    for s in result.states:
        for n in "ABC":
            h.update(np.ascontiguousarray(s.concentration[n]).tobytes())
        h.update(np.ascontiguousarray(s.reaction_rate).tobytes())
    h.update(np.ascontiguousarray(result.step_sizes).tobytes())
    return h.hexdigest()


@pytest.mark.parametrize("stepping", ["adaptive", "fixed"])
def test_progress_reads_only_and_reports_every_accepted_step(stepping):
    calls = []
    plain = _run(time_stepping=stepping)
    seen = _run(time_stepping=stepping, progress=lambda t, a, r: calls.append((t, a, r)))
    assert _digest(seen) == _digest(plain)
    assert (seen.accepted_steps, seen.rejected_steps) == (plain.accepted_steps, plain.rejected_steps)
    times = [t for t, _a, _r in calls]
    assert all(b > a for a, b in zip(times, times[1:]))
    assert times[-1] == pytest.approx(TIMES[-1], rel=1e-14)
    assert [a for _t, a, _r in calls] == list(range(1, seen.accepted_steps + 1))
    rejected = [r for _t, _a, r in calls]
    assert all(b >= a for a, b in zip(rejected, rejected[1:])) and rejected[-1] <= seen.rejected_steps
    print(f"{stepping}: {len(calls)} calls, last t = {times[-1]!r} (end {TIMES[-1]!r}), "
          f"{seen.accepted_steps} accepted, {seen.rejected_steps} rejected")


def test_progress_is_refused_when_it_is_not_callable():
    with pytest.raises(ValueError, match="progress is a callable"):
        _run(progress=3)
