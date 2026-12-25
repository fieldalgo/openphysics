# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The flux density of 3D transient eddy currents where the vector potential is almost only a gradient in the conductors.

Registered before the code. A post on a voltage that nothing leads back carries no current: its potential grows with time as a
gradient without a flux density, and the field is that of the coil beside it alone."""
import warnings

import magnetostatics3d_cases as g3
import numpy as np
import pytest
from galerkin import _conductor_gradients
from galerkin.eddy_current3d import Conductor, StrandedCoil
from galerkin.magnetostatics3d import conduction_current_density, curl_current_density
from galerkin.mesh3d import Mesh3D
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d


@pytest.fixture(scope="module")
def run():
    base = g3.toroid_mesh(7)
    x, y, _ = base.nodes[base.tets].mean(axis=1).T
    mesh = Mesh3D(base.nodes, base.tets, regions=((abs(x + .2) < .1) & (abs(y) < .1)).astype(int), region_names=["air", "p"],
                  tagged_faces=base.tagged_faces)
    ring = curl_current_density(mesh, lambda p: np.stack([0*p[:, 0], 0*p[:, 0], np.clip(1 - np.maximum(
        abs(p[:, 0] - .3), abs(p[:, 1]))/.15, 0, 1)], axis=1))
    post = Conductor("p", (g3.region_faces(mesh, "p", "z0"), g3.region_faces(mesh, "p", "z1")))

    def solve(voltage, end=3e3, sigma=1.0, resistance=0.0, coil=None, **more):
        return solve_transient_eddy_current_3d(
            mesh, time=np.linspace(0, end, 4), electrical_conductivity=np.where(mesh.regions == 1, sigma, 0.0),
            flux_walls=["z0", "z1"], conductors=[post], conductor_voltage={0: voltage},
            stranded_coils=[StrandedCoil(ring, resistance=resistance)], **(coil or {"coil_current": {0: 1.0}}), **more)
    return solve


def off(got, want):
    return np.max(np.abs(got - want))/np.max(np.abs(want))


@pytest.mark.parametrize("scheme", ["bdf2", "backward_euler"])
def test_the_gradient_of_a_voltage_does_not_reach_the_flux_density(run, scheme, monkeypatch):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        alone = run(0.0, time_integration=scheme)
    with warnings.catch_warnings(record=True) as seen:                        # what is left of E beside 1 kV/m is rounding, and said to be
        warnings.simplefilter("always")
        beside = run(1e3, time_integration=scheme)
    assert [str(w.message).split(" cannot")[0].count("rounding") for w in seen] == [2] and "flux density" not in str(seen[0].message)
    assert off(beside.magnetic_flux_density[1:], alone.magnetic_flux_density[1:]) < 1e-9
    assert beside.magnetic_energy[1:] == pytest.approx(alone.magnetic_energy[1:], rel=1e-9)
    monkeypatch.setattr(_conductor_gradients, "_AGAIN", np.inf)                                   # as the potential gives it
    with pytest.warns(_conductor_gradients.ConductorPotentialWarning, match="flux density and the magnetic energy can be wrong"):
        lost = run(1e3, time_integration=scheme)
    assert off(lost.magnetic_flux_density[1:], alone.magnetic_flux_density[1:]) > 1e-6
    for name in ("vector_potential", "electric_field", "conductor_current", "coil_voltage"):
        assert np.array_equal(getattr(lost, name), getattr(beside, name))


def test_what_was_right_is_not_computed_again(run, monkeypatch):
    monkeypatch.setattr(_conductor_gradients, "Density", None)
    assert np.any(run(0.0).magnetic_flux_density)


@pytest.mark.parametrize("resistance", [1e10, 1e22])
def test_the_voltage_of_a_coil_with_a_large_resistance_does_not_hide_the_field(run, resistance):
    """A coil on a voltage in series with a large resistance is a coil on a current, up to the induced voltage, here 1e-9 of it. The
    voltage is far larger than the terms of the field's equations, and a solve of both together lost the field: 3e-5 and 1e-7."""
    want = run(0.0, end=1e-9, sigma=1e-6)
    got = run(0.0, end=1e-9, sigma=1e-6, resistance=resistance, coil={"coil_voltage": {0: resistance}})
    assert got.coil_current[1:, 0] == pytest.approx(1.0, rel=1e-8)
    assert off(got.magnetic_flux_density[1:], want.magnetic_flux_density[1:]) < 1e-8


def test_a_field_that_cancelling_coils_leave_to_rounding_is_said():
    """Two straight coils between the walls lead each other's current back; a poor post beside them carries their rounding."""
    base = g3.toroid_mesh(7)
    x, y, _ = base.nodes[base.tets].mean(axis=1).T
    regions = sum(k*((abs(x - at) < .1) & (abs(y) < .1)) for k, at in ((1, -.2), (2, .2))) + 3*((abs(x) < .1) & (abs(y - .3) < .1))
    mesh = Mesh3D(base.nodes, base.tets, regions=regions, region_names=["air", "c", "d", "p"], tagged_faces=base.tagged_faces)
    ends = {n: (g3.region_faces(mesh, n, "z0"), g3.region_faces(mesh, n, "z1")) for n in "cdp"}
    coils = [StrandedCoil(conduction_current_density(mesh, n, current=1.0, terminals=ends[n])[0]) for n in "cd"]

    def solve(second):
        return solve_transient_eddy_current_3d(
            mesh, time=np.linspace(0, 3e3, 4), electrical_conductivity=np.where(regions == 3, 1.0, 0.0), flux_walls=["z0", "z1"],
            conductors=[Conductor("p", ends["p"])], conductor_voltage={0: 0.0}, stranded_coils=coils, coil_current={0: 30.0, 1: second})
    with pytest.warns(_conductor_gradients.ConductorPotentialWarning, match="electric field in the conductors .rounding"):
        assert abs(solve(-30.0).conductor_current[-1, 0]) < 1e-12
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert solve(-29.0).conductor_current[-1, 0] == pytest.approx(-1.0, rel=1e-9)
