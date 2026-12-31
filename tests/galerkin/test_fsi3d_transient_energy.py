# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi3d_transient: the energy check on the plug column at dt 0.002 and on the plate under still fluid at the
default coupling tolerance (slow; about 3 minutes).

With the default (untied) transfer the plug column at dt 0.002 grows: its energy reaches 2.3 times the start by step
200 and 189 times by step 258, while the face's mean displacement stays within 1 % of its start (the alternating
midpoint mode). The run warns (EnergyBalanceWarning) at the first step whose energy excess, E(t) + the fluid's
dissipation and outflow - the work of the given loads - E(0), passes 1e-2 of the reference energy, and names the
untied transfer; the tied run stays below it. On the plate under still fluid (fc.still_plate) a tied consistent start
from the discrete static shape keeps its energy (9.2 times the start after one step before the stiffness-norm start
on the tie), a consistent start from a formula shape warns at step 1 naming the consistent start, and the default
start from that shape is silent; the plate pushed from rest by a traction does not warn. The default run has shorter
versions. The check and its thresholds were chosen after these runs.
"""
import warnings
from types import SimpleNamespace

import numpy as np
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


@pytest.fixture(scope="module")
def still():
    mesh, solid_q = fc.still_plate()
    return SimpleNamespace(mesh=mesh, solid_q=solid_q, static=fc.still_plate_static(solid_q),
                           formula=fc.still_plate_formula(solid_q))


def _energy(result):
    return (np.asarray(result.solid_kinetic_energy) + np.asarray(result.solid_strain_energy)
            + np.asarray(result.fluid_kinetic_energy))


def test_a_tied_consistent_start_from_a_static_shape_keeps_its_energy_at_1e_6(still, record_property):
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.EnergyBalanceWarning)
        result = fc.run_still_plate(still.mesh, still.static, 1, consistent_start=True, straight_interface=True)
    energy = _energy(result)
    record_property("energy_after_one_step_over_start", float(energy[1] / energy[0]))   # 9.2 before the projection
    assert energy[1] <= energy[0]
    assert np.max(np.abs(result.load_power)) <= 1e-12 * np.max(np.abs(result.interface_power_solid))


def test_a_consistent_start_from_a_formula_shape_warns_at_its_first_step(still, record_property):
    with pytest.warns(ft.EnergyBalanceWarning, match="by time step 1 .*consistent_start=True") as caught:
        result = fc.run_still_plate(still.mesh, still.formula, 1, consistent_start=True, spectral_radius=0.8)
    record_property("energy_excess", result.energy_excess)                              # 0.20
    record_property("warning", str(caught[0].message))
    assert result.energy_excess > 0.1


def test_the_default_start_from_a_formula_shape_is_silent(still):
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.EnergyBalanceWarning)
        result = fc.run_still_plate(still.mesh, still.formula, 2)
    assert result.energy_excess <= ft.ENERGY_EXCESS


def test_a_driven_run_from_rest_does_not_warn(record_property):
    # the plate held at both ends, pushed from rest by a traction at once, dt 0.005, 40 steps: the excess over the work
    # done so far is 0.024 and 0.044 in the first two steps and about 1e-4 at the end
    mesh, _solid = fc.still_plate()
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.EnergyBalanceWarning)
        result = fc.run_driven_plate(mesh, 0.005, 40)
    record_property("energy_excess", result.energy_excess)
    assert len(result.time) == 41 and result.energy_excess > ft.ENERGY_EXCESS   # above the start bound early on


@pytest.mark.parametrize("profile", ["sine", "reverse"])
def test_a_correct_inflow_run_does_not_warn(profile, record_property):
    # the plate under a channel, an inflow from rest (U 1 m/s, mu 0.01, a stiff plate), dt 0.02 to 1 s; "reverse"
    # turns the inflow back from t = 0.25 s. The kinetic energy carried through the inlet left out, the excess is
    # 0.54 (0.024 reversing); with it 1.3e-5 (0)
    mesh, _solid = fc.still_plate()
    with warnings.catch_warnings():
        warnings.simplefilter("error", ft.EnergyBalanceWarning)
        result = fc.run_inflow_plate(mesh, 0.02, 50, profile=profile)
    record_property("energy_excess", result.energy_excess)
    assert result.energy_excess <= 1e-3 and fc.excess_without_inflow(result) > 2e-2


def test_a_coarse_inflow_run_is_not_told_to_enlarge_the_step(record_property):
    # the plate under a channel, the inflow of 1 m/s at dt 0.04 (25 steps): it warns at step 9 (excess 0.027 over the
    # loads' work, the largest deflection 22 % below dt 0.005's); the transfer's share is -2.9e-5, not a part of the
    # excess, so the text names no step direction (before the floor it read as growth and named a larger step)
    mesh, _solid = fc.still_plate()
    with pytest.warns(ft.EnergyBalanceWarning, match="by time step 9 .*not the main part") as caught:
        fc.run_inflow_plate(mesh, 0.04, 25)
    text = str(caught[0].message)
    record_property("warning", text)
    assert "compare two runs" in text and "larger time step" not in text
