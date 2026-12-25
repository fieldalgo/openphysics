# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D engine's steps count the time from the start of the run, and its step floor is measured by the run's length
when that is below 1 s, as the 2D engine's: the same problem in other time units, or starting late, is solved alike.

A well-mixed box (box_mesh(1 mm, 2 x 2 x 2)), A -> nothing at k/s, A = 1 at first, outputs t0 + s (0, 1/2, 1). The
times are powers of two, so a run that starts at t0 = 2^30 s has exactly the steps of the run from 0. Before, the 3D
engine counted the time itself: at t0 = 2^30 s and s = 2^-20 s it raised UnboundLocalError (its first interval was
within 4 ulp of 2^30 and never stepped), where the 2D engine solved it."""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh3d import box_mesh

MESH = box_mesh(1e-3, 1e-3, 1e-3, 2, 2, 2)


def decay(stepping, s, t0):
    reaction = st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1.0 / s, forward_orders={"A": 1})
    result = st3.solve_species_transport_3d(
        MESH, species=[st.DilutedSpecies(name="A", diffusion_coefficient=1e-9 / s)], reactions=[reaction],
        initial_concentration={"A": 1.0}, time=[t0, t0 + s / 2, t0 + s], time_stepping=stepping,
        **({"relative_tolerance": 1e-6} if stepping == "adaptive" else {}))
    return np.array([np.asarray(state.concentration["A"]) for state in result.states]), result


@pytest.mark.parametrize("stepping", ["adaptive", "fixed"])
def test_a_late_start_and_other_time_units_are_solved_alike(stepping):
    base, ran = decay(stepping, 1.0, 0.0)
    assert abs(float(base[-1].mean()) - np.exp(-1.0)) <= (1e-4 if stepping == "adaptive" else 2e-2) * np.exp(-1.0)
    for s, t0 in ((2.0 ** -20, 0.0), (1.0, 2.0 ** 30), (2.0 ** -20, 2.0 ** 30)):
        other, result = decay(stepping, s, t0)
        assert result.accepted_steps == ran.accepted_steps and result.rejected_steps == ran.rejected_steps
        assert np.max(np.abs(other - base)) <= 1e-12
        assert np.array_equal(result.time, [t0, t0 + s / 2, t0 + s])
