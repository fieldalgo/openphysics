# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D transient eddy currents: the field inside conductors that the step's equations hardly see.

Registered before the code. The vector potential's gradients in a conductor are fixed by sigma/dt alone; below the rounding
of the curl-curl matrix they were up to 360 times too large, with the electric field and the losses, without a word.
"""
import circuit_eddy3d_cases as d3
import magnetostatics3d_cases as g3
import numpy as np
import pytest
from galerkin import _conductor_gradients as gradients
from galerkin.eddy_current3d import Conductor, StrandedCoil
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import conduction_current_density, curl_current_density
from galerkin.mesh3d import Mesh3D
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d

IRON = {"iron": FrohlichBH(initial_relative_permeability=1000., saturation_flux_density=2.)}


@pytest.fixture(scope="module")
def case():
    """(mesh, coil, tetrahedra of the floating metal): a toroid around it, a post "p" and iron from wall to wall."""
    base = g3.toroid_mesh(7)
    density = curl_current_density(base, lambda p: d3._ring(p, 0.3, 0.4, 0.5, 0.6, -0.1, 0.7))
    x, y, z = base.nodes[base.tets].mean(axis=1).T
    regions = np.where((x > 0.5) & (y > 0.5), 1, np.where((x < -0.5) & (y < -0.5), 2, 0))
    mesh = Mesh3D(base.nodes, base.tets, regions=regions, region_names=["air", "p", "iron"], tagged_faces=base.tagged_faces)
    return mesh, StrandedCoil(density), (np.abs(x) < 0.1) & (np.abs(y) < 0.1) & (z > 0.0) & (z < 0.6)


def run(case, sigma, post=0.0, dt=1.0, **more):
    mesh, coil, metal = case
    r = solve_transient_eddy_current_3d(
        mesh, time=np.linspace(0, 3*dt, 4), flux_walls=g3.BOX_WALLS, stranded_coils=[coil], **{"coil_current": {0: 1.0}, **more},
        electrical_conductivity=np.where(metal, sigma, np.where(mesh.regions == 1, post, 0.0)))
    return r, np.unique(r.space.tet_edges[metal])


@pytest.mark.parametrize("post", [0.0, 1e7])
@pytest.mark.parametrize("path, conductivities", [
    ({}, (1e-5, 1e-9, 1e-14)), ({"magnetic_material": IRON}, (1e-5, 1e-14)), ({"solver": "hx-pcg", "fallback": "raise"}, (1e-5,))],
    ids=["direct", "saturable", "hx-pcg"])
def test_the_field_in_a_poor_conductor(case, path, conductivities, post):
    """Far below the skin effect A and E do not depend on the conductivity, and the losses are proportional to it."""
    if "solver" in path:
        pytest.importorskip("pyamg")
    fine, edges = run(case, 1e-2, post, **path)
    for poor in conductivities:
        r, _ = run(case, poor, post, **path)
        assert d3.off(r.electric_field[1, edges], fine.electric_field[1, edges]) < 1e-7
        if "solver" not in path:                         # the iteration has another gauge
            assert d3.off(r.vector_potential[:, edges], fine.vector_potential[:, edges]) < 1e-7
        if not post:
            assert r.joule_power[1] == pytest.approx(fine.joule_power[1]*poor/1e-2, rel=1e-6)


def _post(case, **drive):
    mesh, _, _ = case
    ends = g3.region_faces(mesh, "p", "z0"), g3.region_faces(mesh, "p", "z1")
    return run(case, 1e-9, 1e-3, dt=1e6, conductors=[Conductor("p", ends)], **drive)


def test_a_conductor_driven_by_its_current_and_by_its_voltage(case):
    """The voltage that a current needs drives the same field, and at a large voltage and a long step the potential in the
    metal beside it is still that of the coil."""
    by_current, edges = _post(case, conductor_current={0: 0.5})
    voltage = by_current.conductor_voltage[:, 0]
    by_voltage, _ = _post(case, conductor_voltage={0: lambda t: voltage[int(round(t/1e6))]})
    assert d3.off(by_voltage.vector_potential, by_current.vector_potential) < 1e-7
    assert by_voltage.conductor_current[1:, 0] == pytest.approx(0.5, rel=1e-9)


@pytest.mark.parametrize("path, sigma", [
    ({}, 1e6), ({}, 1e2), ({}, 1e-3), ({"magnetic_material": IRON}, 1e6), ({"magnetic_material": IRON}, 1e-3),
    ({"solver": "hx-pcg", "fallback": "raise"}, 1e6)])
def test_a_conductor_leads_the_current_of_a_coil_back(case, path, sigma):
    """A stranded winding from the wall z0 to the wall z1 and a post beside it, without a flux wall that joins the two: the post
    carries the whole current back, whatever drives the coil. By hand, at DC: V = (R + 1/(sigma A)) I."""
    if "solver" in path:
        pytest.importorskip("pyamg")
    base, _, _ = case
    x, y, _ = base.nodes[base.tets].mean(axis=1).T
    regions = np.where((abs(x + .2) < .1) & (abs(y) < .1), 1, np.where((abs(x - .2) < .1) & (abs(y) < .1), 3,
                                                                      np.where((x < -0.5) & (y < -0.5), 2, 0)))
    mesh = Mesh3D(base.nodes, base.tets, regions=regions, region_names=["air", "p", "iron", "coil"], tagged_faces=base.tagged_faces)
    ends = {n: (g3.region_faces(mesh, n, "z0"), g3.region_faces(mesh, n, "z1")) for n in ("p", "coil")}
    density, _ = conduction_current_density(mesh, "coil", current=1.0, terminals=ends["coil"])
    ohm = 1/(sigma*0.04)

    def solve(conductors=(), resistance=0.0, **drives):
        return solve_transient_eddy_current_3d(
            mesh, time=np.linspace(0, 0.4, 5), flux_walls=["z0", "z1"], electrical_conductivity=np.where(regions == 1, sigma, 0.0),
            conductors=conductors, stranded_coils=[StrandedCoil(density, resistance)], **drives, **path)
    post = [Conductor("p", ends["p"])]
    given = solve(coil_current={0: 1.0})                                                            # the post has no name
    assert given.joule_power[-1] == pytest.approx(ohm, rel=1e-3)
    named = solve(post, coil_current={0: 1.0}, conductor_voltage={0: 0.0})
    assert named.conductor_current[1:, 0] == pytest.approx(-1.0, rel=1e-6)
    driven = solve(post, resistance=ohm, coil_voltage={0: 2*ohm}, conductor_voltage={0: 0.0})
    assert driven.conductor_current[1:, 0] == pytest.approx(-driven.coil_current[1:, 0], rel=1e-6)
    assert driven.coil_current[-1, 0] == pytest.approx(1.0, rel=1e-3)


def test_injected_faults(case, monkeypatch):
    fine, edges = run(case, 1e-2)

    def wrong(name, change):
        with monkeypatch.context() as patch:
            patch.setattr(gradients.Steps, name, change)
            try:
                return d3.off(run(case, 1e-14, 1e7)[0].vector_potential[:, edges], fine.vector_potential[:, edges])
            except ValueError:
                return np.inf
    off = gradients.Steps._off

    def overall(self, c, x, history, *drives):
        left, short, _ = off(self, c, x, history, *drives)
        size = self.basis_size @ (self.magnitude @ (c*np.abs(x) + np.abs(history)))
        return left, short, float(np.max(np.abs(left))/max(np.max(size), 1e-300))
    assert wrong("step", lambda self, c, x, history, voltage, current, amps, volts: (x, voltage, amps)) > 1
    assert wrong("_off", overall) > 1e-6
    good = _post(case, conductor_current={0: 0.5})[0]
    with monkeypatch.context() as patch:                      # the current's own term left out
        patch.setattr(gradients.Steps, "_off", lambda self, c, x, h, v, i, *coil: off(self, c, x, h, v, 0*i, *coil))
        try:
            assert d3.off(_post(case, conductor_current={0: 0.5})[0].conductor_voltage, good.conductor_voltage) > 1e-3
        except ValueError:
            pass


def test_conductors_that_touch_with_a_huge_contrast_are_said(case, recwarn):
    mesh, coil, metal = case
    run(case, 1e-9, 1e7)                                       # 1e16 apart, but they do not touch
    assert not [w for w in recwarn if w.category is gradients.ConductorPotentialWarning]
    upper = metal & (mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > 0.3)
    for ratio, said in ((1e11, False), (1e13, True)):
        sigma = np.where(upper, ratio, 1.0)*metal
        assert gradients.contrast(mesh, sigma) == ratio
        recwarn.clear()
        solve_transient_eddy_current_3d(mesh, time=[0.0, 1.0], electrical_conductivity=sigma, flux_walls=g3.BOX_WALLS,
                                        stranded_coils=[coil], coil_current={0: 1.0})
        assert said == bool([w for w in recwarn if w.category is gradients.ConductorPotentialWarning])


def test_a_corrected_solution_is_judged_by_its_own_residual(case, monkeypatch):
    """A correction that spoils the field is refused, though what the factorization gave was right (found by an independent
    review); and one more solve that raises the residual is left out."""
    step = gradients.Steps.step

    def spoiled(self, c, x, *rest):
        x, voltage, amps = step(self, c, x, *rest)
        return x*(1 + 0.1*np.sin(np.arange(len(x)))), voltage, amps
    with monkeypatch.context() as patch:
        patch.setattr(gradients.Steps, "step", spoiled)
        with pytest.raises(ValueError, match="times the residual that is accepted|relative residual"):
            run(case, 1.0)
    good, edges = run(case, 1e-14)
    clean = gradients.Steps.clean
    with monkeypatch.context() as patch:
        patch.setattr(gradients.Steps, "clean", lambda self, residual: 1e3*np.abs(clean(self, residual)).max()*np.ones_like(residual))
        worse, _ = run(case, 1e-14)
    assert d3.off(worse.electric_field[1, edges], good.electric_field[1, edges]) < 1e-6


def test_a_singular_step_matrix_is_named(case, monkeypatch):
    from galerkin import transient_eddy_current3d as engine

    def singular(*args, **more):
        raise RuntimeError("Factor is exactly singular")
    monkeypatch.setattr(engine, "splu", singular)
    with pytest.raises(ValueError, match="the matrix of the time step is singular: "):
        run(case, 1.0)


def test_a_flux_density_lost_beside_a_gradient_is_said(case, recwarn):
    """Two halves of a post of different conductivity on a voltage: the potential between them grows with time as a gradient."""
    mesh, _, _ = case
    sigma = np.where(mesh.regions == 1, np.where(mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > 0.3, 5e7, 5e6), 0.0)
    post = [Conductor("p", (g3.region_faces(mesh, "p", "z0"), g3.region_faces(mesh, "p", "z1")))]
    fields = []
    for dt, said in ((1e3, False), (1e12, True)):
        recwarn.clear()
        r = solve_transient_eddy_current_3d(mesh, time=[0.0, dt, 2*dt], flux_walls=g3.BOX_WALLS, conductors=post, electrical_conductivity=sigma,
                                            conductor_voltage={0: 1.0}, time_integration="backward_euler")
        fields.append(r)
        assert said == any("flux density and the magnetic energy can be wrong" in str(w.message) for w in recwarn)
    assert fields[1].conductor_current[-1] == pytest.approx(fields[0].conductor_current[-1], rel=1e-6)
    assert d3.off(fields[1].magnetic_flux_density[-1], fields[0].magnetic_flux_density[-1]) > 1e-6


def test_the_magnetic_energy_under_a_long_steady_voltage(case):
    """In a post of uneven conductivity the potential grows with time as a gradient, which stores no energy. ``a^T K a`` gave
    a value of either sign; the energy settles with the currents and is never negative."""
    mesh, _, _ = case
    post = mesh.regions == 1
    sigma = np.where(post, 1e3*np.where(mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > 0.3, 1.0, 30.0), 0.0)
    ends = g3.region_faces(mesh, "p", "z0"), g3.region_faces(mesh, "p", "z1")

    def solve(dt):
        return solve_transient_eddy_current_3d(
            mesh, time=np.linspace(0, 3*dt, 4), flux_walls=g3.BOX_WALLS, conductors=[Conductor("p", ends)],
            conductor_voltage={0: 1.0}, electrical_conductivity=sigma)
    settled, long = solve(1e2), solve(1e6)
    old = 0.5*np.einsum("se,se->s", long.vector_potential, (long.stiffness @ long.vector_potential.T).T)
    assert long.magnetic_energy[1:] == pytest.approx(settled.magnetic_energy[-1], rel=1e-4)
    assert np.max(np.abs(old[1:]/settled.magnetic_energy[-1] - 1)) > 1e-3
