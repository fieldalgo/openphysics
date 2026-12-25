# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi3d_transient: the energy check on the plug column at dt 0.002 (slow; about 3 minutes).

With the default (untied) transfer the plug column at dt 0.002 grows: its energy reaches 2.3 times the start by step
200 and 189 times by step 258, while the face's mean displacement stays within 1 % of its start (the alternating
midpoint mode). The run warns (EnergyBalanceWarning) at the first step whose energy excess, E(t) + the fluid's
dissipation and outflow - the work of the given loads - E(0), passes 1e-2 of the reference energy, and names the
untied transfer; the tied run stays below it. The check and its threshold were chosen after these runs.
"""
import warnings

import pytest

import fsi3d_transient_cases as fc
import galerkin.fsi3d_transient as ft

pytestmark = [pytest.mark.slow, pytest.mark.filterwarnings("ignore:the solid has a tetrahedron:UserWarning")]


def test_the_untied_plug_column_at_dt_0002_warns_during_the_run(record_property):
    with pytest.warns(ft.EnergyBalanceWarning, match="W-FSI-ENERGY: by time step .*straight_interface=True") as caught:
        result = fc.run_plug(0.002, 200)
    energy = fc.coupled_energy(result)
    record_property("energy_excess", result.energy_excess)
    record_property("warning", str(caught[0].message))
    record_property("largest_energy_over_start", float(energy.max() / energy[0]))
    assert result.energy_excess > ft.ENERGY_EXCESS


def test_the_tied_plug_column_at_dt_0002_does_not_warn(record_property):
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.EnergyBalanceWarning)
        result = fc.run_plug(0.002, 258, tied=True)
    record_property("energy_excess", result.energy_excess)
    assert result.energy_excess <= ft.ENERGY_EXCESS
