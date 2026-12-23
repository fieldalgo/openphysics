# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONCENTRATION-OVERSHOOT``: a species that nothing makes or consumes cannot leave the range of its given values."""
import copy

import numpy as np
import pytest

from simcase import Document, examples, run

SPECIES = "physics.reactor.species.A"


def channel(diffusion="1e-9 m^2/s", size="0.5 mm", **changes):
    doc = copy.deepcopy(examples.SPECIES_CHANNEL_STOKES_REACTOR)
    entry = doc["physics"]["reactor"]
    entry["species"] = {"A": {"diffusion_coefficient": diffusion}, "B": {"diffusion_coefficient": diffusion}}
    entry["reactions"] = []
    del entry["mass_transfer"], entry["flow"]
    entry["advection_velocity"] = ["1 mm/s", "0 mm/s"]
    entry["prescribed_concentration"] = {
        "left": {"A": "1 mol/m^3", "B": "2 mol/m^3"}, "bottom": {"A": "0 mol/m^3", "B": "2 mol/m^3"},
        "top": {"A": "0 mol/m^3", "B": "2 mol/m^3"}}
    entry.update(changes)
    doc["mesh"]["element_size"] = size
    return doc


def solve(doc):
    result = run(Document.from_dict(doc), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-CONCENTRATION-OVERSHOOT"]


@pytest.mark.parametrize("stabilization", ["supg", "none"])
def test_the_warning_follows_the_solved_maximum(stabilization):
    seen = set()
    for diffusion in ("1e-9 m^2/s", "1e-6 m^2/s"):
        result, warnings = solve(channel(diffusion, stabilization=stabilization))
        c = result.concentration["A"]
        beyond = max(c.max() - 1.0, -c.min()) > 0.05
        seen.add(beyond)
        assert [d.path for d in warnings] == ([SPECIES] if beyond else [])      # B is 2 mol/m^3 everywhere
        if beyond:
            assert "0 to 1 mol/m^3" in warnings[0].message
            assert f"{max(c.max() - 1.0, -c.min()):.3g} mol/m^3 outside" in warnings[0].message
            assert ('stabilization "supg"' in warnings[0].message) == (stabilization == "none")
    assert seen == {True, False}


def test_a_transient_run_names_the_time():
    doc = channel(initial_concentration={"A": "0 mol/m^3", "B": "2 mol/m^3"}, time_stepping="fixed")
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2, 3]}}
    result, warnings = solve(doc)
    peaks = [max(s.concentration["A"].max() - 1, -s.concentration["A"].min()) for s in result.solved.states]
    assert max(peaks) > 0.05
    assert [d.path for d in warnings] == [SPECIES]
    assert f"at {result.solved.time[int(np.argmax(peaks))]:.6g} s" in warnings[0].message


def test_a_species_that_reacts_or_has_a_flux_is_not_checked():
    reaction = {"stoichiometry": {"A": 1, "B": -1}, "forward_rate_constant": "0.01 1/s"}
    result, warnings = solve(channel(reactions=[reaction]))
    assert result.concentration_range("A") is result.concentration_range("B") is None and not warnings
    doc = channel(inward_species_flux={"right": {"A": "1e-6 mol/(m^2 s)"}})
    result, warnings = solve(doc)
    assert result.concentration_range("A") is None and result.concentration_range("B") == (2.0, 2.0) and not warnings


def test_the_range_takes_the_bulk_and_the_initial_values():
    doc = channel(mass_transfer={"right": {"A": {"mass_transfer_coefficient": "1 mm/s",
                                                  "bulk_concentration": "3 mol/m^3"}}},
                  initial_concentration={"A": "0.5 mol/m^3", "B": "4 mol/m^3"}, time_stepping="fixed")
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.5]}}
    result, _warnings = solve(doc)
    assert result.concentration_range("A") == (0.0, 3.0) and result.concentration_range("B") == (2.0, 4.0)


@pytest.mark.parametrize("name", ["SPECIES_TUBULAR_REACTOR", "SPECIES_CHANNEL_STOKES_REACTOR"])
def test_the_shipped_examples_give_no_warning(name):
    assert solve(copy.deepcopy(getattr(examples, name)))[1] == []
