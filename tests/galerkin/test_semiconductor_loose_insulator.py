# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A separate insulator without a contact has no potential of its own; it used to read 0 V, or to fail by its node numbers."""
import numpy as np
import pytest

from galerkin import _drift_diffusion as dd
from galerkin.semiconductor import solve_drift_diffusion
from test_electrochemistry_loose_parts import squares

SILICON = dict(relative_permittivity=11.7, temperature=300.0, intrinsic_carrier_concentration=1e16, electron_mobility=0.1,
               hole_mobility=0.05, ohmic_contacts={"held": 0.0})


def two(mesh):
    x = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    mesh.regions, mesh.region_names = (x > mesh.nodes[:, 0].mean()).astype(int), ["silicon", "oxide"]
    return mesh


@pytest.mark.parametrize("size", [1e-9, 1e-6, 1e-3])
def test_a_loose_insulator_is_refused_by_place(size, monkeypatch):
    def solved(*_args, **_kwargs):
        raise AssertionError("solved before the refusal")
    monkeypatch.setattr(dd, "Problem", solved)
    with pytest.raises(ValueError, match=f"nothing sets the electric potential of the separate insulator about x = {2.5 * size:.6g} m"):
        solve_drift_diffusion(two(squares(size=size)), **SILICON, insulator_regions=["oxide"])


def test_what_sets_the_potential_of_a_separate_part():
    mesh = two(squares(size=1e-7))
    far = mesh.nodes[:, 0] > 1.5e-7
    gate = solve_drift_diffusion(mesh, **SILICON, insulator_regions=["oxide"], gate_contacts={"far": 0.5}).results[0]
    assert gate.electric_potential[far] == pytest.approx(0.5)
    # carriers set it in a loose semiconductor, and a shared node in an insulator
    doped = solve_drift_diffusion(mesh, **SILICON, donor_concentration=1e20).equilibrium
    assert np.ptp(doped.electric_potential[far]) < 1e-9 and doped.electric_potential[far][0] > 0.2
    joined = two(squares((2, 2), lambda i, j: i == j, 1e-7))
    assert np.isfinite(solve_drift_diffusion(joined, **SILICON, insulator_regions=["oxide"]).equilibrium.electric_potential).all()
