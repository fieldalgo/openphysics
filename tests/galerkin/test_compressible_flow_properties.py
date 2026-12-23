# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow: free-stream preservation, discrete conservation, the subsonic boundary conditions
and the refusals (gates F1, C1, C2, B1 and S1 registered 2026-12-22, with amendment 1;
docs/packages/galerkin/compressible_flow.md)."""
import numpy as np
import pytest

import compressible_cases as cc
import galerkin.compressible_flow as cf
from galerkin.mesh import rectangle_mesh

needs_gmsh = pytest.mark.skipif(cc.gmsh_command() is None, reason="gmshio or Gmsh not found")

AIR = cf.AIR
P, T = 1.0e5, 300.0
RHO = P / (287.05 * T)
C = float(np.sqrt(1.4 * P / RHO))


def _steps_time(mesh, speed, steps, courant=0.5):
    """An end time reached in exactly ``steps`` steps of a uniform state with |u| + c = ``speed``."""
    q = mesh.nodes[mesh.triangles]
    a, b = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    area = 0.5 * np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
    perimeter = np.linalg.norm(q - np.roll(q, -1, axis=1), axis=2).sum(axis=1)
    return (steps - 0.5) * courant * float(np.min(2 * area / perimeter)) / speed


def _deviation(result, velocity):
    return {"rho": float(np.abs(result.density[-1] / RHO - 1).max()),
            "u": float(np.abs(result.velocity[-1][:, 0] - velocity[0]).max() / C),
            "v": float(np.abs(result.velocity[-1][:, 1] - velocity[1]).max() / C),
            "p": float(np.abs(result.pressure[-1] / P - 1).max())}


def _totals(result, mesh, k):
    area = cc.cell_areas(mesh)
    rho, u, p = result.density[k], result.velocity[k], result.pressure[k]
    energy = p / 0.4 + 0.5 * rho * (u ** 2).sum(axis=1)
    c = np.sqrt(1.4 * p / rho)
    speed = np.linalg.norm(u, axis=1) + c
    values = np.array([np.sum(area * rho), *np.sum(area[:, None] * rho[:, None] * u, axis=0), np.sum(area * energy)])
    scales = np.array([np.sum(area * rho), np.sum(area * rho * speed), np.sum(area * rho * speed),
                       np.sum(area * energy)])
    return values, scales


def _subsonic_totals(mach):
    t0 = T * (1 + 0.2 * mach ** 2)
    return P * (t0 / T) ** 3.5, t0


def _rotated_channel(angle, size):
    """A 1 x 0.4 channel along the direction ``angle`` (Gmsh, unstructured, then interior nodes jittered)."""
    d, n = np.array([np.cos(angle), np.sin(angle)]), np.array([-np.sin(angle), np.cos(angle)])
    corners = [(0.0, 0.0), tuple(d), tuple(d + 0.4 * n), tuple(0.4 * n)]
    mesh = cc.run_geo_2d(cc.polygon_geo(corners, ("wall_low", "outlet", "wall_high", "inlet"), size), size)
    return cc.perturbed(mesh, size)


@needs_gmsh
def test_f1_subsonic_free_stream_with_characteristic_conditions_and_walls(record_property):
    angle = np.pi / 6
    mesh = _rotated_channel(angle, 0.04)
    velocity = 0.5 * C * np.array([np.cos(angle), np.sin(angle)])
    p0, t0 = _subsonic_totals(0.5)
    inlet = cf.SubsonicInflow(total_pressure=p0, total_temperature=t0, flow_direction=(np.cos(angle), np.sin(angle)))
    bc = {"inlet": inlet, "outlet": cf.SubsonicOutflow(pressure=P),
          "wall_low": cf.SlipWall(), "wall_high": cf.SlipWall()}
    result = cf.solve_compressible_flow_2d(mesh, gas=AIR, initial_mass_density=RHO, initial_velocity=velocity,
                                           initial_pressure=P, boundary_conditions=bc,
                                           end_time=_steps_time(mesh, 1.5 * C, 200))
    deviation = _deviation(result, velocity)
    record_property("steps", result.step_count)
    record_property("deviation", deviation)
    assert result.step_count == 200
    assert max(deviation.values()) <= 1e-12


@needs_gmsh
def test_f1_supersonic_free_stream_at_an_angle(record_property):
    size = 0.04
    mesh = cc.perturbed(cc.unstructured_rectangle(1.0, 0.5, size), size)
    velocity = 2.0 * C * np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)])
    inflow = cf.SupersonicInflow(mass_density=RHO, prescribed_velocity=velocity, pressure=P)
    bc = {"left": inflow, "bottom": inflow, "right": cf.SupersonicOutflow(), "top": cf.SupersonicOutflow()}
    result = cf.solve_compressible_flow_2d(mesh, gas=AIR, initial_mass_density=RHO, initial_velocity=velocity,
                                           initial_pressure=P, boundary_conditions=bc,
                                           end_time=_steps_time(mesh, 3.0 * C, 200))
    deviation = _deviation(result, velocity)
    record_property("steps", result.step_count)
    record_property("deviation", deviation)
    assert result.step_count == 200
    assert max(deviation.values()) <= 1e-12


def _periodic_box(n, side=1.0, jitter=True):
    mesh = rectangle_mesh(side, side, n, n)
    if jitter:
        mesh = cc.perturbed(mesh, side / n)
    x = cf.Periodic(tags=("left", "right"), translation=(side, 0.0))
    y = cf.Periodic(tags=("bottom", "top"), translation=(0.0, side))
    return mesh, {"left": x, "right": x, "bottom": y, "top": y}


@pytest.mark.parametrize("mach", [0.5, 2.0])
def test_f1_free_stream_through_periodic_pairs(mach, record_property):
    mesh, bc = _periodic_box(20)
    velocity = mach * C * np.array([np.cos(0.4), np.sin(0.4)])
    result = cf.solve_compressible_flow_2d(mesh, gas=AIR, initial_mass_density=RHO, initial_velocity=velocity,
                                           initial_pressure=P, boundary_conditions=bc,
                                           end_time=_steps_time(mesh, (mach + 1) * C, 200))
    deviation = _deviation(result, velocity)
    record_property("deviation", deviation)
    assert result.step_count == 200
    assert max(deviation.values()) <= 1e-12


def _smooth_random_state(seed=7):
    rng = np.random.default_rng(seed)
    modes = [(kx, ky) for kx in range(3) for ky in range(3) if kx or ky]
    coefficients = rng.uniform(-1.0, 1.0, size=(4, len(modes), 2))

    def field(x, q, mean, amplitude):
        value = np.full(len(x), mean)
        for (kx, ky), (a, b) in zip(modes, coefficients[q]):
            phase = 2 * np.pi * (kx * x[:, 0] + ky * x[:, 1])
            value += amplitude / len(modes) * (a * np.cos(phase) + b * np.sin(phase))
        return value
    return (lambda x: field(x, 0, 1.0, 0.5), lambda x: np.column_stack([field(x, 1, 0.2, 0.8), field(x, 2, -0.1, 0.8)]),
            lambda x: field(x, 3, 1.0, 0.5))


def test_c1_periodic_box_conserves_to_rounding(record_property):
    mesh, bc = _periodic_box(16)
    rho, vel, p = _smooth_random_state()
    result = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=rho,
                                           initial_velocity=vel, initial_pressure=p, boundary_conditions=bc,
                                           end_time=0.8)
    end = result.step_count
    v0, scale = _totals(result, mesh, 0)
    v1, _ = _totals(result, mesh, -1)
    change = np.abs(v1 - v0) / scale
    record_property("steps", end)
    record_property("relative_change", change.tolist())
    assert end >= 200
    assert change.max() <= 1e-13


def test_c2_closed_box_conserves_and_the_momentum_change_is_the_wall_impulse(record_property):
    mesh = cc.perturbed(rectangle_mesh(1.0, 1.0, 16, 16), 1 / 16)
    rho, vel, p = _smooth_random_state(11)
    wall = cf.SlipWall()
    bc = {"left": wall, "right": wall, "bottom": wall, "top": wall}
    result = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=rho,
                                           initial_velocity=vel, initial_pressure=p, boundary_conditions=bc,
                                           end_time=0.8)
    v0, scale = _totals(result, mesh, 0)
    v1, _ = _totals(result, mesh, -1)
    impulse = result.boundary_impulse_per_depth.sum(axis=0)
    mass_energy = np.abs(v1 - v0)[[0, 3]] / scale[[0, 3]]
    momentum = np.abs(v1[1:3] - v0[1:3] + impulse) / scale[1:3]
    record_property("steps", result.step_count)
    record_property("mass_energy_change", mass_energy.tolist())
    record_property("momentum_minus_impulse", momentum.tolist())
    record_property("momentum_change", (np.abs(v1[1:3] - v0[1:3]) / scale[1:3]).tolist())
    assert result.step_count >= 200
    assert mass_energy.max() <= 1e-13
    assert momentum.max() <= 1e-12


def _channel(n):
    mesh = rectangle_mesh(1.0, 2.0 / n, n, 2)
    gas = cc.UNIT_GAS
    mach, c = 0.3, float(np.sqrt(1.4))
    t0 = 1.0 * (1 + 0.2 * mach ** 2)
    inlet = cf.SubsonicInflow(total_pressure=t0 ** 3.5, total_temperature=t0, flow_direction=(1, 0))
    bc = {"left": inlet, "right": cf.SubsonicOutflow(pressure=1.0),
          "top": cf.SlipWall(), "bottom": cf.SlipWall()}
    return mesh, gas, bc, mach * c, c


def _b1_uniform_channel(record_property):
    mesh, gas, bc, u, c = _channel(400)
    result = cf.solve_compressible_flow_2d(mesh, gas=gas, initial_mass_density=1.0, initial_velocity=(u, 0.0),
                                           initial_pressure=1.0, boundary_conditions=bc,
                                           end_time=_steps_time(mesh, u + c, 2000))
    deviation = {"rho": float(np.abs(result.density[-1] - 1).max()),
                 "u": float(np.abs(result.velocity[-1][:, 0] - u).max() / c),
                 "v": float(np.abs(result.velocity[-1][:, 1]).max() / c),
                 "p": float(np.abs(result.pressure[-1] - 1).max())}
    record_property("steps", result.step_count)
    record_property("deviation", deviation)
    assert result.step_count == 2000
    assert max(deviation.values()) <= 1e-11


def _reflection(direction, n=400, amplitude=1e-4, width=0.03):
    """Reflected-to-incident ratio of right- or left-going pressure waves at a probe between pulse and boundary."""
    mesh, gas, bc, u, c = _channel(n)
    sign, start, probe, end = (1.0, 0.5, 0.75, 1.35) if direction == "outlet" else (-1.0, 0.5, 0.25, 1.5)
    pulse = lambda x: amplitude * np.exp(-0.5 * ((x[:, 0] - start) / width) ** 2)
    result = cf.solve_compressible_flow_2d(
        mesh, gas=gas, initial_mass_density=lambda x: 1.0 + pulse(x) / c ** 2,
        initial_velocity=lambda x: np.column_stack([u + sign * pulse(x) / c, 0 * x[:, 0]]),
        initial_pressure=lambda x: 1.0 + pulse(x), boundary_conditions=bc, end_time=end,
        output_times=np.linspace(0.0, end, 601)[1:])
    column = np.abs(result.cell_centroids[:, 0] - probe) < 0.5 / n + 1e-12
    dp = result.pressure[:, column].mean(axis=1) - 1.0
    du = result.velocity[:, column, 0].mean(axis=1) - u
    right, left = 0.5 * (dp + c * du), 0.5 * (dp - c * du)
    incident, reflected = (right, left) if direction == "outlet" else (left, right)
    return float(incident[np.argmax(np.abs(incident))]), float(reflected[np.argmax(np.abs(reflected))])


@pytest.mark.slow
@pytest.mark.parametrize("boundary, exact", [("outlet", -1.0), ("inlet", -(1 - 0.3) / (1 + 0.3))])
def test_b1_reflection_coefficients(boundary, exact, record_property):
    incident, reflected = _reflection(boundary)
    ratio = reflected / incident
    record_property("incident", incident)
    record_property("reflected", reflected)
    record_property("ratio", ratio)
    record_property("exact", exact)
    assert abs(ratio - exact) <= 0.05
    if boundary == "outlet":
        # B1's uniform-channel clause runs here (below 30 s alone; the slow list)
        _b1_uniform_channel(lambda key, value: record_property(f"uniform:{key}", value))


def _small_case():
    mesh = rectangle_mesh(1.0, 0.5, 4, 2)
    wall = cf.SlipWall()
    return mesh, {"left": wall, "right": wall, "bottom": wall, "top": wall}


def _solve(mesh, bc, **changes):
    options = dict(gas=cc.UNIT_GAS, initial_mass_density=1.0, initial_velocity=(0.0, 0.0),
                   initial_pressure=1.0, boundary_conditions=bc, end_time=0.01)
    options.update(changes)
    return cf.solve_compressible_flow_2d(mesh, **options)


def test_s1_refusals_before_stepping():
    mesh, bc = _small_case()
    with pytest.raises(ValueError, match="no boundary condition|untagged|every boundary"):
        _solve(mesh, {k: v for k, v in bc.items() if k != "top"})
    with pytest.raises(TypeError, match="must be one of"):
        _solve(mesh, {**bc, "top": "wall"})
    with pytest.raises(ValueError, match="> 0"):
        _solve(mesh, bc, initial_mass_density=lambda x: np.where(x[:, 0] < 0.5, 1.0, -1.0))
    with pytest.raises(ValueError, match="> 0"):
        _solve(mesh, bc, initial_pressure=0.0)
    with pytest.raises(ValueError):
        cf.IdealGas(heat_capacity_ratio=1.0, specific_gas_constant=1.0)
    with pytest.raises(ValueError):
        cf.IdealGas(heat_capacity_ratio=0.9, specific_gas_constant=1.0)
    with pytest.raises(ValueError, match="match|periodic|Periodic"):
        pair = cf.Periodic(tags=("left", "right"), translation=(0.9, 0.0))
        _solve(mesh, {**bc, "left": pair, "right": pair})
    with pytest.raises(TypeError):
        cf.SupersonicInflow(mass_density="1.2", prescribed_velocity=(1.0, 0.0), pressure=1e5)
    with pytest.raises(TypeError):
        cf.SubsonicOutflow(pressure=True)
    with pytest.raises(TypeError):
        cf.IdealGas(heat_capacity_ratio=1.4, specific_gas_constant="287")
    with pytest.raises(TypeError):
        _solve(mesh, bc, end_time="1")
    with pytest.raises(TypeError):
        _solve(mesh, bc, carbuncle_remedy=1)


def test_s1_non_positive_state_is_refused_with_its_place(record_property):
    # a double rarefaction far past the vacuum condition: the cell averages lose positivity; nothing is clipped
    mesh = rectangle_mesh(1.0, 0.1, 40, 4)
    bc = {"left": cf.SupersonicOutflow(), "right": cf.SupersonicOutflow(), "bottom": cf.SlipWall(),
          "top": cf.SlipWall()}
    with pytest.raises(cf.CompressibleFlowPositivityError) as caught:
        _solve(mesh, bc, initial_velocity=lambda x: np.column_stack([np.where(x[:, 0] < 0.5, -20.0, 20.0),
                                                                     0 * x[:, 0]]),
               initial_pressure=0.4, end_time=0.02, courant_number=1.0, limiter="none")
    error = caught.value
    record_property("message", str(error))
    assert error.step >= 0 and error.stage in (1, 2, 3)
    assert error.quantity in ("density", "pressure")
    assert abs(error.centroid[0] - 0.5) < 0.2


def test_b1_uniform_channel_short_regression(record_property):
    # regression guard of B1's uniform-channel clause at n = 100 and 500 steps (the registered row above runs
    # n = 400 and 2,000 steps)
    mesh, gas, bc, u, c = _channel(100)
    result = cf.solve_compressible_flow_2d(mesh, gas=gas, initial_mass_density=1.0, initial_velocity=(u, 0.0),
                                           initial_pressure=1.0, boundary_conditions=bc,
                                           end_time=_steps_time(mesh, u + c, 500))
    deviation = max(float(np.abs(result.density[-1] - 1).max()), float(np.abs(result.pressure[-1] - 1).max()),
                    float(np.abs(result.velocity[-1][:, 1]).max() / c))
    record_property("deviation", deviation)
    assert result.step_count == 500
    assert deviation <= 1e-11
