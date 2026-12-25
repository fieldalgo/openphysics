# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi3d_transient: the interface-power warning on the plug column at dt 0.002 (slow; about 4 minutes).

With the default (untied) transfer the plug column at dt 0.002 grows: its energy reaches 2.3 times the start by step
200 and 189 times by step 258, while the face's mean displacement stays within 1 % of its start (the alternating
midpoint mode). The interface work mismatch, the rule of the 2D document kind's W-FSI-INTERFACE-POWER (threshold
5e-2), was 0.21 by step 200 on that run, and at most 3.7e-3 on the tied runs at dt 0.004, 0.002 and 0.001 and 2.2e-3
on the stable plate cavity runs. Applying that rule and threshold in the engine was decided after those runs.
"""
import warnings

import pytest

import fsi3d_transient_cases as fc
import galerkin.fsi3d_transient as ft

pytestmark = [pytest.mark.slow, pytest.mark.filterwarnings("ignore:the solid has a tetrahedron:UserWarning")]


def test_the_untied_plug_column_at_dt_0002_warns(record_property):
    with pytest.warns(ft.InterfacePowerWarning, match="W-FSI-INTERFACE-POWER"):
        result = fc.run_plug(0.002, 200)
    energy = fc.coupled_energy(result)
    record_property("interface_work_mismatch", result.interface_work_mismatch)
    record_property("largest_energy_over_start", float(energy.max() / energy[0]))
    assert result.interface_work_mismatch > ft.INTERFACE_WORK_MISMATCH


def test_the_tied_plug_column_at_dt_0002_does_not_warn(record_property):
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.InterfacePowerWarning)
        result = fc.run_plug(0.002, 258, tied=True)
    record_property("interface_work_mismatch", result.interface_work_mismatch)
    assert result.interface_work_mismatch <= ft.INTERFACE_WORK_MISMATCH
