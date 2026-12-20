# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D induction heating (galerkin.induction_heating3d): the registered structural criteria.

Registration of 2026-12-19 (summarized in docs/packages/galerkin/induction_heating_3d.md). Here, on level 0
and 1 of the cases in induction_heating3d_cases: P1 power conservation (sum q V against the assembled
conductivity mass, 1e-12, and against the port algebra 1/2 Re(I^H Z I), 1e-10; q = 0 off the conductors,
q >= 0, read-only; voltage drive = current drive to 1e-10), H2 heat balance (1e-12 and 1e-10 of the boundary
scale, also with convection and an inward flux and no Dirichlet node), H3 bit identity with
solve_steady_heat_3d fed the same loss density (also with a k(T) model; same inputs to the same code on one
machine, so exact equality is the claim), R refusals, C3 the sigma(T) contract and T the transient long-time
limit (1e-6 of the rise). The convergence criteria are judged in the registered study and checked by
test_induction_heating3d_convergence.py.
"""
import numpy as np
import pytest

import induction_heating3d_cases as cases
from galerkin._conventions import to_public
from galerkin.core.tets import tet_gradients
from galerkin.eddy_current3d import StrandedCoil, electric_field_at_centroids, port_coefficients, solve_eddy_current_3d
from galerkin.induction_heating3d import (InductionConvergenceError, SteadyInductionHeat3DResult,
                                          induction_current_density_3d, induction_flux_density_3d,
                                          induction_loss_density_3d,
                                          induction_port_impedance_3d, solve_steady_induction_heat_3d,
                                          solve_steady_temperature_induction_heat_3d)
from galerkin.mesh3d import Mesh3D
from galerkin.temperature_joule_heating import ConductivityModel
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d


def _case(name, level=0):
    if name == "wire":
        mesh, rs, height = cases.wire_mesh(level)
        return mesh, cases.wire_eddy(mesh), cases.wire_thermal(mesh)
    mu_r, ratio = name
    mesh, rs, height = cases.xe1_mesh(ratio, level)
    return mesh, cases.xe1_eddy(mesh, mu_r, ratio), cases.xe1_thermal(mesh)


@pytest.fixture(scope="module")
def xe1_level1():
    mesh, kw, thermal = _case((1.0, 0.3), 1)
    return mesh, kw, thermal, solve_eddy_current_3d(mesh, **kw)


@pytest.mark.parametrize("name", [*cases.XE1_CASES, "wire"])
def test_power_conservation(name):
    """P1 on level 0 of every case."""
    mesh, kw, thermal = _case(name)
    eddy = solve_eddy_current_3d(mesh, **kw)
    sigma = kw["electrical_conductivity"]
    result = solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy, electrical_conductivity=sigma,
                                            current=[cases.CURRENT], **thermal)
    assert isinstance(result, SteadyInductionHeat3DResult)
    q = result.loss_density
    _, volumes = tet_gradients(mesh)
    assert q.shape == (mesh.num_tets,) and not q.flags.writeable
    assert np.all(q[sigma == 0] == 0.0) and np.all(q >= 0) and np.any(q > 0)
    I = np.array([complex(cases.CURRENT)])
    e = eddy.electric_field[:, :1] @ port_coefficients(eddy, currents=I)
    Ms = eddy.conductance
    global_route = 0.5 * (e.real @ (Ms @ e.real) + e.imag @ (Ms @ e.imag))
    port_route = 0.5 * np.real(np.conj(I) @ (eddy.impedance @ I))     # stranded R_dc = 0 here
    assert result.induced_power == pytest.approx(float(np.sum(q * volumes)), rel=1e-15, abs=0)
    assert abs(result.induced_power / global_route - 1) <= 1e-12
    assert abs(result.induced_power / port_route - 1) <= 1e-10
    assert sum(result.region_power.values()) == pytest.approx(result.induced_power, rel=1e-12, abs=0)
    voltage = to_public(eddy.impedance @ I)
    qv = induction_loss_density_3d(eddy, electrical_conductivity=sigma, electric_potential=voltage)
    assert np.max(abs(qv - q)) <= 1e-10 * np.max(q)
    # H2 with Dirichlet nodes
    assert abs(result.generated_heat_rate / result.induced_power - 1) <= 1e-12
    scale = float(np.sum(abs(np.asarray(result.thermal.reaction_heat_rate))))
    assert abs(result.outward_heat_rate - result.generated_heat_rate) <= 1e-10 * scale


def test_single_column_needs_no_drive(xe1_level1):
    mesh, kw, _, eddy = xe1_level1
    sigma = kw["electrical_conductivity"]
    bare = induction_loss_density_3d(eddy, electrical_conductivity=sigma)
    one = induction_loss_density_3d(eddy, electrical_conductivity=sigma, current=[1.0])
    assert np.max(abs(bare - one)) <= 1e-12 * np.max(one)
    ten = induction_loss_density_3d(eddy, electrical_conductivity=sigma, current=[10.0])
    assert np.max(abs(ten - 100 * one)) <= 1e-12 * np.max(ten)
    # the loss does not depend on the phase of a single port's phasor
    turned = induction_loss_density_3d(eddy, electrical_conductivity=sigma, current=[10.0j])
    assert np.max(abs(turned - ten)) <= 1e-12 * np.max(ten)


def test_public_flux_density_and_port_impedance(xe1_level1):
    """B of a port drive and Z, each converted once from the solve's exp(+j omega t) to exp(-i omega t)."""
    mesh, _, _, eddy = xe1_level1
    current = np.array([2.0 - 3.0j])
    b = induction_flux_density_3d(eddy, current=current)
    kernel = np.asarray(eddy.magnetic_flux_density)[:, :, :1] @ port_coefficients(eddy, currents=np.conj(current))
    assert b.shape == (mesh.num_tets, 3) and b.dtype == complex and not b.flags.writeable
    assert np.array_equal(b, np.conj(kernel))
    # one excitation column: no drive is the unit current, and B is linear in the phasor
    unit = induction_flux_density_3d(eddy, current=[1.0])
    assert np.max(abs(induction_flux_density_3d(eddy) - unit)) <= 1e-12 * np.max(abs(unit))
    assert np.max(abs(b - (2.0 - 3.0j) * unit)) <= 1e-12 * np.max(abs(b))
    z = induction_port_impedance_3d(eddy)
    assert z.shape == (1, 1) and not z.flags.writeable
    assert np.array_equal(z, np.conj(np.asarray(eddy.impedance, dtype=complex)))
    # passive and inductive under exp(-i omega t): Z = R - i omega L with R >= 0 and L > 0
    assert z[0, 0].real >= 0 and z[0, 0].imag < 0
    for function in (induction_flux_density_3d, induction_port_impedance_3d):
        with pytest.raises(ValueError, match="EddyCurrent3DResult"):
            function(object())
    with pytest.raises(ValueError, match="one phasor per port"):
        induction_flux_density_3d(eddy, current=[1.0, 2.0])


def test_public_current_density(xe1_level1):
    """sigma E of a port drive at the centroids, converted once to exp(-i omega t); its sigma |E|^2 / 2 integrates
    to the induced loss to the accuracy of the centroid value (E is linear on each tetrahedron)."""
    mesh, kw, _, eddy = xe1_level1
    sigma = kw["electrical_conductivity"]
    current = np.array([2.0 - 3.0j])
    j = induction_current_density_3d(eddy, electrical_conductivity=sigma, current=current)
    e = np.asarray(electric_field_at_centroids(eddy))[:, :, :1] @ port_coefficients(eddy, currents=np.conj(current))
    s = np.asarray(sigma, dtype=float)                 # one value per tetrahedron
    assert j.shape == (mesh.num_tets, 3) and j.dtype == complex and not j.flags.writeable
    assert s.shape == (mesh.num_tets,) and np.array_equal(j, np.conj(s[:, None] * e))
    unit = induction_current_density_3d(eddy, electrical_conductivity=sigma, current=[1.0])
    assert np.max(abs(j - (2.0 - 3.0j) * unit)) <= 1e-12 * np.max(abs(j))
    with pytest.raises(ValueError, match="EddyCurrent3DResult"):
        induction_current_density_3d(object(), electrical_conductivity=sigma)
    with pytest.raises(ValueError, match="differs from the conductivity"):
        induction_current_density_3d(eddy, electrical_conductivity=2 * s, current=[1.0])


def test_heat_balance_with_convection_and_flux(xe1_level1):
    """H2: convection on the side and an inward flux on z1, no Dirichlet node."""
    mesh, kw, thermal, eddy = xe1_level1
    result = solve_steady_induction_heat_3d(
        mesh, eddy_current_result=eddy, electrical_conductivity=kw["electrical_conductivity"], current=[10.0],
        thermal_conductivity=thermal["thermal_conductivity"], prescribed_temperature={},
        convection={"side": (20.0, 293.15)}, inward_heat_flux={"z1": 50.0})
    heat = result.thermal
    assert abs(result.generated_heat_rate / result.induced_power - 1) <= 1e-12
    rates = [np.asarray(heat.reaction_heat_rate), np.asarray(heat.outward_prescribed_heat_rate),
             np.asarray(heat.outward_convective_heat_rate)]
    scale = float(sum(np.sum(abs(r)) for r in rates))
    assert abs(result.outward_heat_rate - result.generated_heat_rate) <= 1e-10 * scale
    assert np.sum(heat.outward_convective_heat_rate) > result.induced_power      # the flux adds heat


def test_coupled_fields_equal_the_direct_heat_solve(xe1_level1):
    """H3, also with a linear k(T) model (Newton inside the heat solve)."""
    mesh, kw, thermal, eddy = xe1_level1
    sigma = kw["electrical_conductivity"]
    k_of_t = ThermalConductivityModel(lambda t: 50.0 * (1 + 2e-3 * (np.asarray(t) - 300.0)), (200.0, 2000.0))
    tables = [thermal["thermal_conductivity"],
              {**thermal["thermal_conductivity"], "cylinder": k_of_t}]
    for table in tables:
        result = solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy, electrical_conductivity=sigma,
                                                current=[10.0], thermal_conductivity=table,
                                                prescribed_temperature=thermal["prescribed_temperature"])
        q = induction_loss_density_3d(eddy, electrical_conductivity=sigma, current=[10.0])
        direct = solve_steady_heat_3d(mesh, thermal_conductivity=table, heat_source_density=np.asarray(q),
                                      prescribed_temperature=thermal["prescribed_temperature"])
        assert np.array_equal(result.loss_density, q)
        for name in ("temperature", "heat_flux", "generated_heat_rate", "reaction_heat_rate", "residual_heat_rate"):
            assert np.array_equal(getattr(result.thermal, name), getattr(direct, name)), name


def test_refusals(xe1_level1):
    mesh, kw, thermal, eddy = xe1_level1
    sigma = kw["electrical_conductivity"]
    base = dict(eddy_current_result=eddy, electrical_conductivity=sigma, current=[10.0], **thermal)
    with pytest.raises(ValueError, match="EddyCurrent3DResult"):
        solve_steady_induction_heat_3d(mesh, **dict(base, eddy_current_result=object()))
    with pytest.raises(ValueError, match="at most one"):
        solve_steady_induction_heat_3d(mesh, **dict(base, electric_potential=[1.0]))
    with pytest.raises(ValueError, match="shape"):
        solve_steady_induction_heat_3d(mesh, **dict(base, current=[1.0, 2.0]))
    with pytest.raises(ValueError, match="differs from the conductivity"):
        solve_steady_induction_heat_3d(mesh, **dict(base, electrical_conductivity=2 * sigma))
    with pytest.raises(ValueError, match=">= 0"):
        solve_steady_induction_heat_3d(mesh, **dict(base, electrical_conductivity=-sigma))
    with pytest.raises(TypeError):
        solve_steady_induction_heat_3d(mesh, **dict(base, current="10 A"))
    with pytest.raises(TypeError):
        solve_steady_induction_heat_3d(mesh, **dict(base, thermal_conductivity="50 W/(m K)"))
    moved = Mesh3D(mesh.nodes * 1.0000001, mesh.tets, regions=mesh.regions, region_names=mesh.region_names,
                   tagged_faces=mesh.tagged_faces)
    with pytest.raises(ValueError, match="nodes, tetrahedra and regions"):
        solve_steady_induction_heat_3d(moved, **base)
    with pytest.raises(TypeError, match="Mesh3D"):
        solve_steady_induction_heat_3d(None, **base)
    # a result with two excitation columns needs a drive. The two coils share the winding, so without resistance
    # Z = j omega L [[1, 1], [1, 1]] is exactly singular (LAPACK refuses its inverse on some platforms); the second
    # coil carries a DC resistance |Z11|, which keeps Z well conditioned (condition number 4.9 on Linux, asserted < 10).
    mesh0, kw0, thermal0 = _case((1.0, 0.3))
    one = solve_eddy_current_3d(mesh0, **kw0)
    coil = kw0["stranded_coils"][0]
    second = StrandedCoil(coil.current_density, float(abs(one.impedance[0, 0])))
    two = solve_eddy_current_3d(mesh0, **dict(kw0, stranded_coils=(coil, second)))
    assert np.linalg.cond(two.impedance) < 10.0
    with pytest.raises(ValueError, match="excitation columns"):
        induction_loss_density_3d(two, electrical_conductivity=kw0["electrical_conductivity"])
    # a region table is accepted when it names every region
    table = {"cylinder": cases.SIGMA, "gap": 0.0, "coil": 0.0, "outside": 0.0}
    q = induction_loss_density_3d(eddy, electrical_conductivity=table, current=[10.0])
    assert np.array_equal(q, induction_loss_density_3d(eddy, electrical_conductivity=sigma, current=[10.0]))
    with pytest.raises(ValueError, match="every mesh.region_names"):
        induction_loss_density_3d(eddy, electrical_conductivity={"cylinder": cases.SIGMA}, current=[10.0])


def _sigma_t_arguments(mesh, kw, law):
    return dict(frequency=cases.xe1_frequency(1.0, 0.3),
                electrical_conductivity={"cylinder": law, "gap": 0.0, "coil": 0.0, "outside": 0.0},
                stranded_coils=kw["stranded_coils"], current=[10.0], initial_temperature=cases.T_WALL,
                temperature_tolerance=1e-9, **cases.xe1_thermal(mesh))


def test_sigma_t_contract():
    """C3: without a model one pass equal to the one-way solve; the limit and range failures."""
    mesh, kw, thermal = _case((1.0, 0.3))
    constant = solve_steady_temperature_induction_heat_3d(mesh, **_sigma_t_arguments(mesh, kw, cases.SIGMA))
    assert len(constant.history) == 1
    eddy = solve_eddy_current_3d(mesh, **kw)
    one_way = solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy,
                                             electrical_conductivity=kw["electrical_conductivity"], current=[10.0],
                                             **thermal)
    assert np.array_equal(constant.loss_density, one_way.loss_density)
    assert np.array_equal(constant.thermal.temperature, one_way.thermal.temperature)
    law = ConductivityModel(cases.sigma_law(), (0.0, 5000.0))
    converged = solve_steady_temperature_induction_heat_3d(mesh, **_sigma_t_arguments(mesh, kw, law))
    last = converged.history[-1]
    assert last.temperature_change <= 1e-9 + 1e-10 * 400 and last.relative_electrical_conductivity_change <= 1e-10
    assert converged.induced_power > one_way.induced_power        # hotter copper: less sigma, more loss here
    with pytest.raises(InductionConvergenceError) as limit:
        solve_steady_temperature_induction_heat_3d(mesh, **dict(_sigma_t_arguments(mesh, kw, law), iteration_limit=1))
    assert len(limit.value.history) == 1 and limit.value.last_temperature.shape == (mesh.num_nodes,)
    narrow = ConductivityModel(cases.sigma_law(), (250.0, 305.0))
    with pytest.raises(InductionConvergenceError, match="outside"):
        solve_steady_temperature_induction_heat_3d(mesh, **_sigma_t_arguments(mesh, kw, narrow))


def test_transient_long_time_limit(xe1_level1):
    """T: the loss density as the source of solve_transient_heat_3d reaches the steady coupled state."""
    mesh, kw, thermal, eddy = xe1_level1
    steady = solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy,
                                            electrical_conductivity=kw["electrical_conductivity"], current=[10.0],
                                            **thermal)
    time = np.concatenate([[0.0], np.geomspace(1e-6, 1e6, 25)])
    transient = solve_transient_heat_3d(mesh, thermal_conductivity=thermal["thermal_conductivity"],
                                        volumetric_heat_capacity=3.4e6, time=time,
                                        initial_temperature=np.full(mesh.num_nodes, cases.T_WALL),
                                        prescribed_temperature=thermal["prescribed_temperature"],
                                        heat_source_density=np.asarray(steady.loss_density))
    final = np.asarray(transient.temperature)[-1]
    rise = float(np.max(steady.thermal.temperature)) - cases.T_WALL
    assert np.max(abs(final - steady.thermal.temperature)) <= 1e-6 * rise
    assert np.sum(transient.generated_heat_rate[-1]) == pytest.approx(steady.induced_power, rel=1e-12)


# The registered study's record at level 0 (registration section 5: a regression check of the judged series; the criteria
# themselves are judged on levels 0-3 in the registered study).
LEVEL0 = {(1.0, 0.3): (0.103698742806, 0.202004247272), (1.0, 1.0): (0.00503189163716, 0.126368721258),
          (100.0, 0.3): (0.103758728279, 0.202034111728), "wire": (0.119573853702, 0.168328642331)}


@pytest.mark.parametrize("name", list(LEVEL0))
def test_level0_loss_density_errors_match_the_lab_record(name):
    import induction_heating_cases as xe1
    mesh, kw, thermal = _case(name)
    eddy = solve_eddy_current_3d(mesh, **kw)
    q = induction_loss_density_3d(eddy, electrical_conductivity=kw["electrical_conductivity"], current=[cases.CURRENT])
    _, volumes = tet_gradients(mesh)
    density = cases.wire_loss_density if name == "wire" else (lambda r: xe1.loss_density(r, *name))
    e_mean, e_l2 = cases.loss_errors(mesh, np.asarray(q), volumes, density)
    assert e_mean == pytest.approx(LEVEL0[name][0], rel=1e-6, abs=0)
    assert e_l2 == pytest.approx(LEVEL0[name][1], rel=1e-6, abs=0)


def test_sigma_t_level0_matches_the_lab_record():
    """C1 at level 0 against the 1D radial sigma(T) reference, as recorded by the registered study (regression)."""
    mesh, rs, height = cases.xe1_mesh(cases.SIGMA_T["ratio"], 0)
    kw = cases.xe1_eddy(mesh, 1.0, cases.SIGMA_T["ratio"])
    law = ConductivityModel(cases.sigma_law(), (0.0, 5000.0))
    arguments = dict(_sigma_t_arguments(mesh, kw, law), current=[cases.SIGMA_T["current"]])
    result = solve_steady_temperature_induction_heat_3d(mesh, **arguments)
    reference = cases.SigmaTReference(cases.sigma_law(), current=cases.SIGMA_T["current"])
    centre = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]) == 0
    loss = result.induced_power / height / reference.Wa - 1
    rise = (np.mean(result.thermal.temperature[centre]) - cases.T_WALL) / (float(reference(0.0)) - cases.T_WALL) - 1
    assert loss == pytest.approx(0.019514932514058447, rel=1e-6, abs=0)
    assert rise == pytest.approx(0.0172319455202552, rel=1e-6, abs=0)
