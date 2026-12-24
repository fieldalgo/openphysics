# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow: the subsonic velocity inlet, SubsonicVelocityInflow, and the mass-flux inlet,
SubsonicMassFluxInflow (gates VI1-VI3, VI5, VI6 and VI8, and VI1b, VI2b, VI5b and the ghost check of amendment 1,
registered 2026-12-23; docs/packages/galerkin/compressible_flow.md)."""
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
UNIT_C = float(np.sqrt(1.4))


def _steps_time(mesh, speed, steps, courant=0.5):
    """An end time reached in exactly ``steps`` steps of a uniform state with |u| + c = ``speed``."""
    q = mesh.nodes[mesh.triangles]
    a, b = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    area = 0.5 * np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
    perimeter = np.linalg.norm(q - np.roll(q, -1, axis=1), axis=2).sum(axis=1)
    return (steps - 0.5) * courant * float(np.min(2 * area / perimeter)) / speed


def _free_stream(form="velocity"):
    """VI1 (VI1b with ``form`` "mass_flux"): a free stream at Mach 0.5 and 30 degrees through a perturbed Gmsh
    channel, 200 steps."""
    angle = np.pi / 6
    d, n = np.array([np.cos(angle), np.sin(angle)]), np.array([-np.sin(angle), np.cos(angle)])
    corners = [(0.0, 0.0), tuple(d), tuple(d + 0.4 * n), tuple(0.4 * n)]
    mesh = cc.perturbed(cc.run_geo_2d(cc.polygon_geo(corners, ("wall_low", "outlet", "wall_high", "inlet"), 0.04),
                                      0.04), 0.04)
    velocity = 0.5 * C * d
    inlet = cf.SubsonicVelocityInflow(prescribed_velocity=tuple(velocity), prescribed_temperature=T) \
        if form == "velocity" else cf.SubsonicMassFluxInflow(mass_flux=RHO * 0.5 * C, flow_direction=tuple(d),
                                                             prescribed_temperature=T)
    bc = {"inlet": inlet, "outlet": cf.SubsonicOutflow(pressure=P), "wall_low": cf.SlipWall(),
          "wall_high": cf.SlipWall()}
    result = cf.solve_compressible_flow_2d(mesh, gas=AIR, initial_mass_density=RHO, initial_velocity=velocity,
                                           initial_pressure=P, boundary_conditions=bc,
                                           end_time=_steps_time(mesh, 1.5 * C, 200))
    deviation = {"rho": float(np.abs(result.density[-1] / RHO - 1).max()),
                 "u": float(np.abs(result.velocity[-1][:, 0] - velocity[0]).max() / C),
                 "v": float(np.abs(result.velocity[-1][:, 1] - velocity[1]).max() / C),
                 "p": float(np.abs(result.pressure[-1] / P - 1).max())}
    return result, deviation


def _free_stream_across_the_inlet():
    """Post hoc (not a registered gate): a free stream at Mach 0.5 and 30 degrees to the inlet normal, through a
    channel with periodic sides, 200 steps; the velocity has a part along the inlet, which VI1's stream (along its
    channel) has not."""
    mesh = rectangle_mesh(1.0, 0.4, 20, 8)
    velocity = 0.5 * C * np.array([np.cos(np.pi / 6), np.sin(np.pi / 6)])
    side = cf.Periodic(tags=("bottom", "top"), translation=(0.0, 0.4))
    bc = {"left": cf.SubsonicVelocityInflow(prescribed_velocity=tuple(velocity), prescribed_temperature=T),
          "right": cf.SubsonicOutflow(pressure=P), "bottom": side, "top": side}
    result = cf.solve_compressible_flow_2d(mesh, gas=AIR, initial_mass_density=RHO, initial_velocity=velocity,
                                           initial_pressure=P, boundary_conditions=bc,
                                           end_time=_steps_time(mesh, 1.5 * C, 200))
    return max(float(np.abs(result.velocity[-1][:, k] - velocity[k]).max() / C) for k in (0, 1))


@needs_gmsh
def test_vi1_free_stream_at_an_angle(record_property):
    result, deviation = _free_stream()
    record_property("steps", result.step_count)
    record_property("deviation", deviation)
    assert result.step_count == 200
    assert max(deviation.values()) <= 1e-12
    assert result.velocity_inflow_backflow_edge_stages == 0


def test_post_hoc_a_free_stream_across_the_velocity_inlet(record_property):
    # post hoc, not a registered gate (written after VI8 (c) was found undetected by VI1): a free stream at 30
    # degrees to the inlet normal, so the given velocity has a part along the inlet; kept as a test so that a later
    # registration can name it
    deviation = _free_stream_across_the_inlet()
    record_property("deviation", deviation)
    assert deviation <= 1e-12


@needs_gmsh
def test_vi1b_free_stream_through_the_mass_flux_inlet(record_property):
    result, deviation = _free_stream("mass_flux")
    record_property("steps", result.step_count)
    record_property("deviation", deviation)
    assert result.step_count == 200
    assert max(deviation.values()) <= 1e-12
    assert result.velocity_inflow_backflow_edge_stages == 0


def _channel(n, mach, *, temperature=1.0, scale=None, form="velocity"):
    """B1's channel (length 1, two rows of split squares) with the velocity inlet and SubsonicOutflow; the unit gas
    at rest state rho = p = 1, or that state scaled by ``scale`` = (rho, p, length) with R from 1 to R_si."""
    rho_s, p_s, length = (1.0, 1.0, 1.0) if scale is None else scale
    r_gas = 1.0 if scale is None else 287.05
    gas = cf.IdealGas(heat_capacity_ratio=1.4, specific_gas_constant=r_gas)
    speed = float(np.sqrt(p_s / rho_s))                   # the velocity scale
    t_s = p_s / (rho_s * r_gas)                           # the temperature scale
    u = mach * UNIT_C * speed
    mesh = rectangle_mesh(length, 2.0 * length / n, n, 2)
    inlet = cf.SubsonicVelocityInflow(prescribed_velocity=(u, 0.0), prescribed_temperature=temperature * t_s) \
        if form == "velocity" else cf.SubsonicMassFluxInflow(mass_flux=rho_s * u, flow_direction=(1.0, 0.0),
                                                             prescribed_temperature=temperature * t_s)
    bc = {"left": inlet,
          "right": cf.SubsonicOutflow(pressure=p_s), "top": cf.SlipWall(), "bottom": cf.SlipWall()}
    return mesh, gas, bc, u, UNIT_C * speed, (rho_s, p_s, length, speed)


#: the registered study of VI2, VI2b and VI6 ran on 400 cells along the channel (its numbers are on the page); the suite runs 200, where
#: every reflection is within 0.01 of its formula, against the same limit of 0.05
CELLS = 200


def _reflection(mach, n=CELLS, amplitude=1e-4, width=0.03, scale=None, form="velocity"):
    """A left-going pressure pulse sent to the inlet; the incident and reflected Riemann parts at x = 0.25 L and the
    entropy part rho' - p'/c^2 there, over the incident pressure, and the result."""
    mesh, gas, bc, u, c, (rho_s, p_s, length, speed) = _channel(n, mach, scale=scale, form=form)
    pulse = lambda x: amplitude * p_s * np.exp(-0.5 * ((x[:, 0] / length - 0.5) / width) ** 2)
    end = 1.5 * length / speed
    result = cf.solve_compressible_flow_2d(
        mesh, gas=gas, initial_mass_density=lambda x: rho_s + rho_s * pulse(x) / (p_s * UNIT_C ** 2),
        initial_velocity=lambda x: np.column_stack([u - pulse(x) / (rho_s * c), 0 * x[:, 0]]),
        initial_pressure=lambda x: p_s + pulse(x), boundary_conditions=bc, end_time=end,
        output_times=np.linspace(0.0, end, 601)[1:])
    column = np.abs(result.cell_centroids[:, 0] - 0.25 * length) < 0.5 * length / n + 1e-12 * length
    dp = result.pressure[:, column].mean(axis=1) - p_s
    du = result.velocity[:, column, 0].mean(axis=1) - u
    drho = result.density[:, column].mean(axis=1) - rho_s
    right, left = 0.5 * (dp + rho_s * c * du), 0.5 * (dp - rho_s * c * du)
    incident = float(left[np.argmax(np.abs(left))])
    reflected = float(right[np.argmax(np.abs(right))])
    # the entropy wave reaches the probe after the reflected sound: take its extreme after the reflected peak
    after = np.arange(len(dp)) > np.argmax(np.abs(right)) + 10
    entropy = (drho - dp / (UNIT_C ** 2 * p_s / rho_s)) / rho_s
    entropy_peak = float(entropy[after][np.argmax(np.abs(entropy[after]))])
    return incident, reflected, entropy_peak / (incident / p_s), result


def _uniform(mach, steps=2000, form="velocity"):
    mesh, gas, bc, u, c, _scale = _channel(CELLS, mach, form=form)
    result = cf.solve_compressible_flow_2d(mesh, gas=gas, initial_mass_density=1.0, initial_velocity=(u, 0.0),
                                           initial_pressure=1.0, boundary_conditions=bc,
                                           end_time=_steps_time(mesh, u + c, steps))
    deviation = {"rho": float(np.abs(result.density[-1] - 1).max()),
                 "u": float(np.abs(result.velocity[-1][:, 0] - u).max() / c),
                 "v": float(np.abs(result.velocity[-1][:, 1]).max() / c),
                 "p": float(np.abs(result.pressure[-1] - 1).max())}
    return result, deviation


@pytest.mark.slow
def test_vi2_vi6_a_hard_inlet_reflects_with_plus_one_and_scales_to_si(record_property):
    # VI2 at Mach 0.3 and 0.1 (uniform channel to 1e-11, then the pulse: R within 0.05 of +1) and VI6 (the Mach 0.3
    # run scaled to SI matches the unit run to 1e-10); merged into one test of the slow list
    for mach in (0.3, 0.1):
        result, deviation = _uniform(mach)
        record_property(f"m{mach}:uniform_steps", result.step_count)
        record_property(f"m{mach}:uniform_deviation", deviation)
        assert result.step_count == 2000 and max(deviation.values()) <= 1e-11
        incident, reflected, entropy, run = _reflection(mach)
        record_property(f"m{mach}:incident", incident)
        record_property(f"m{mach}:ratio", reflected / incident)
        record_property(f"m{mach}:entropy_rho_over_p_incident", entropy)      # reported; predicted 0.571
        record_property(f"m{mach}:backflow", run.velocity_inflow_backflow_edge_stages)
        assert abs(reflected / incident - 1.0) <= 0.05
        if mach == 0.3:
            unit = run
    scale = (1.2, 1.0e5, 1.0e-3)
    *_r, si = _reflection(0.3, scale=scale)
    speed = np.sqrt(scale[1] / scale[0])
    errors = {"rho": float(np.abs(si.density / scale[0] - unit.density).max()),
              "u": float(np.abs(si.velocity / speed - unit.velocity).max() / UNIT_C),
              "p": float(np.abs(si.pressure / scale[1] - unit.pressure).max())}
    record_property("vi6_errors", errors)
    assert si.step_count == unit.step_count
    assert max(errors.values()) <= 1e-10


@pytest.mark.slow
def test_vi2b_the_mass_flux_inlet_reflects_with_its_formula(record_property):
    # VI2b: at Mach 0.1 and 0.3, reflected/incident within 0.05 of (1 - g M)/(1 + g M) with T fixed; the uniform
    # channel kept as in VI2
    for mach in (0.1, 0.3):
        result, deviation = _uniform(mach, form="mass_flux")
        record_property(f"m{mach}:uniform_deviation", deviation)
        assert result.step_count == 2000 and max(deviation.values()) <= 1e-11
        incident, reflected, entropy, run = _reflection(mach, form="mass_flux")
        exact = (1 - 1.4 * mach) / (1 + 1.4 * mach)
        record_property(f"m{mach}:ratio", reflected / incident)
        record_property(f"m{mach}:exact", exact)
        record_property(f"m{mach}:backflow", run.velocity_inflow_backflow_edge_stages)
        assert abs(reflected / incident - exact) <= 0.05


def _contact(mach=0.3, n=50, ratio=1.1):
    mesh, gas, bc, u, c, _scale = _channel(n, mach, temperature=ratio)
    end = 1.5 / u
    result = cf.solve_compressible_flow_2d(mesh, gas=gas, initial_mass_density=1.0, initial_velocity=(u, 0.0),
                                           initial_pressure=1.0, boundary_conditions=bc, end_time=end)
    return result, u


def test_vi3_the_given_temperature_enters_behind_a_contact(record_property):
    result, u = _contact()
    x = result.cell_centroids[:, 0]
    behind = x < 0.5                       # the contact has passed x = 1 by 1.5 flow-throughs; well behind it here
    t_error = float(np.abs(result.temperature[-1][behind] / 1.1 - 1).max())
    u_error = float(np.abs(result.velocity[-1][behind, 0] / u - 1).max())
    record_property("t_error", t_error)
    record_property("u_error", u_error)
    record_property("backflow", result.velocity_inflow_backflow_edge_stages)
    assert t_error <= 1e-3 and u_error <= 1e-3
    assert result.velocity_inflow_backflow_edge_stages == 0


def test_the_ghost_pressure_follows_the_inside_isentrope(record_property):
    # amendment 1, B3: for inside states moving unlike the given velocity, the ghost pressure is
    # p_i (c*/c_i)^(2 g/(g - 1)) with c* from the outgoing invariant J+ = u_n + 2 c/(g - 1) of the inside state
    g, r = 1.4, 287.05
    rng = np.random.default_rng(3)
    q = np.column_stack([rng.uniform(0.8, 1.4, 50), rng.uniform(-80, 120, 50), rng.uniform(-60, 60, 50),
                         rng.uniform(0.7e5, 1.3e5, 50)])
    angle = rng.uniform(0, 2 * np.pi, 50)
    nn = np.column_stack([np.cos(angle), np.sin(angle)])
    cond = cf.SubsonicVelocityInflow(prescribed_velocity=(40.0, -15.0), prescribed_temperature=310.0)
    ghost, _leaving = cf._velocity_inflow_ghost(q, nn, cond, g, r)
    c_i = np.sqrt(g * q[:, 3] / q[:, 0])
    jp = q[:, 1] * nn[:, 0] + q[:, 2] * nn[:, 1] + 2 * c_i / (g - 1)
    c_star = 0.5 * (g - 1) * (jp - nn @ np.array([40.0, -15.0]))
    expected = q[:, 3] * (c_star / c_i) ** 7
    error = float(np.abs(ghost[:, 3] / expected - 1).max())
    record_property("pressure_error", error)
    assert error <= 1e-12
    assert np.allclose(ghost[:, 1:3], [40.0, -15.0], rtol=0, atol=0)
    assert np.allclose(ghost[:, 0], ghost[:, 3] / (r * 310.0), rtol=1e-15, atol=0)


def test_the_mass_flux_ghost_carries_its_flux_on_the_inside_isentrope(record_property):
    # the mass-flux ghost: -rho_b u_n,b = m, rho_b = p_b/(R T), and (p_b, u_n,b) on the inside state's outgoing
    # invariant with its entropy, c* = c_i (p_b/p_i)^((g - 1)/(2 g)), u_n,b + 2 c*/(g - 1) = J+
    g, r = 1.4, 287.05
    rng = np.random.default_rng(5)
    q = np.column_stack([rng.uniform(0.8, 1.4, 50), rng.uniform(-80, 120, 50), rng.uniform(-60, 60, 50),
                         rng.uniform(0.7e5, 1.3e5, 50)])
    angle = rng.uniform(0, 2 * np.pi, 50)
    nn = np.column_stack([np.cos(angle), np.sin(angle)])
    d = -nn[0] + 0.3 * np.array([-nn[0, 1], nn[0, 0]])
    keep = (nn @ d) < -0.2
    q, nn = q[keep], nn[keep]
    cond = cf.SubsonicMassFluxInflow(mass_flux=60.0, flow_direction=tuple(d), prescribed_temperature=310.0)
    ghost, _leaving, supersonic = cf._mass_flux_inflow_ghost(q, nn, cond, g, r)
    dn = d / np.linalg.norm(d)
    unb = ghost[:, 1] * nn[:, 0] + ghost[:, 2] * nn[:, 1]
    c_i = np.sqrt(g * q[:, 3] / q[:, 0])
    jp = q[:, 1] * nn[:, 0] + q[:, 2] * nn[:, 1] + 2 * c_i / (g - 1)
    c_star = c_i * (ghost[:, 3] / q[:, 3]) ** ((g - 1) / (2 * g))
    errors = {"flux": float(np.abs(-ghost[:, 0] * unb / 60.0 - 1).max()),
              "invariant": float(np.abs((unb + 2 * c_star / (g - 1)) / jp - 1).max()),
              "density": float(np.abs(ghost[:, 0] * r * 310.0 / ghost[:, 3] - 1).max()),
              "direction": float(np.abs(ghost[:, 1] * dn[1] - ghost[:, 2] * dn[0]).max())}
    record_property("edges", int(keep.sum()))
    record_property("errors", errors)
    assert not supersonic.any() and keep.sum() >= 10
    assert max(errors.values()) <= 1e-12


def _small(cond, **changes):
    mesh = rectangle_mesh(1.0, 0.5, 4, 2)
    bc = {"left": cond, "right": cf.SubsonicOutflow(pressure=1.0), "top": cf.SlipWall(), "bottom": cf.SlipWall()}
    options = dict(gas=cc.UNIT_GAS, initial_mass_density=1.0, initial_velocity=(0.3, 0.0), initial_pressure=1.0,
                   boundary_conditions=bc, end_time=0.01)
    options.update(changes)
    return cf.solve_compressible_flow_2d(mesh, **options)


def test_vi5_refusals_before_stepping():
    make = cf.SubsonicVelocityInflow
    for velocity, text in (((-0.3, 0.0), "does not point into the domain at 2 of its 2 edges"),
                           ((0.0, 0.3), "does not point into the domain"), ((0.0, 0.0), "does not point into"),
                           ((1.2, 0.0), "reaches the sound speed.*use SupersonicInflow")):
        with pytest.raises(ValueError, match=f"'left'.*{text}" if "'" not in text else text):
            _small(make(prescribed_velocity=velocity, prescribed_temperature=1.0))
    # supersonic along the inlet with a subsonic normal part is allowed
    assert _small(make(prescribed_velocity=(0.3, 2.0), prescribed_temperature=1.0)).step_count > 0
    with pytest.raises(ValueError, match="> 0"):
        make(prescribed_velocity=(0.3, 0.0), prescribed_temperature=0.0)
    with pytest.raises(ValueError, match="> 0"):
        make(prescribed_velocity=(0.3, 0.0), prescribed_temperature=-1.0)
    with pytest.raises(TypeError):
        make(prescribed_velocity="0.3, 0", prescribed_temperature=1.0)
    with pytest.raises(TypeError):
        make(prescribed_velocity=(0.3, 0.0), prescribed_temperature="1")
    with pytest.raises(TypeError):
        make(prescribed_velocity=(True, False), prescribed_temperature=1.0)
    with pytest.raises(TypeError):
        make(prescribed_velocity=(0.3, 0.0), prescribed_temperature=True)
    for wrong in ((0.3,), (0.3, 0.0, 0.0)):
        with pytest.raises(TypeError, match="two real numbers"):
            make(prescribed_velocity=wrong, prescribed_temperature=1.0)
    with pytest.raises(TypeError):
        make(prescribed_velocity=(0.3, 0.0))                                   # both required
    with pytest.raises(ValueError, match="finite"):
        make(prescribed_velocity=(np.nan, 0.0), prescribed_temperature=1.0)


def test_vi5b_mass_flux_inlet_refusals():
    make = cf.SubsonicMassFluxInflow
    for direction in ((-1.0, 0.0), (0.0, 1.0)):
        with pytest.raises(ValueError, match="SubsonicMassFluxInflow 'left'.*does not point into the domain"):
            _small(make(mass_flux=0.3, flow_direction=direction, prescribed_temperature=1.0))
    with pytest.raises(ValueError, match="nonzero"):
        make(mass_flux=0.3, flow_direction=(0.0, 0.0), prescribed_temperature=1.0)
    for flux in (0.0, -0.3):
        with pytest.raises(ValueError, match="> 0"):
            make(mass_flux=flux, flow_direction=(1.0, 0.0), prescribed_temperature=1.0)
    with pytest.raises(ValueError, match="> 0"):
        make(mass_flux=0.3, flow_direction=(1.0, 0.0), prescribed_temperature=0.0)
    for wrong in (dict(mass_flux="0.3"), dict(mass_flux=True), dict(prescribed_temperature="1"),
                  dict(flow_direction=(1.0,)), dict(flow_direction=(True, False)), dict(flow_direction="1, 0")):
        with pytest.raises(TypeError):
            make(**{**dict(mass_flux=0.3, flow_direction=(1.0, 0.0), prescribed_temperature=1.0), **wrong})
    with pytest.raises(TypeError):
        make(mass_flux=0.3, flow_direction=(1.0, 0.0))                       # all required
    # a mass flux that no subsonic inflow can carry against the pressure inside: refused at its stage
    with pytest.raises(ValueError, match="SubsonicMassFluxInflow 'left' next to the cell.*stage 1 of step 0.*sound speed"):
        _small(make(mass_flux=5.0, flow_direction=(1.0, 0.0), prescribed_temperature=1.0), end_time=1e-3)


def test_vi5_a_vacuum_at_the_inlet_stops_the_solve():
    # gas inside moving away from the inlet at 6 c, the inlet supplying 0.3: c* <= 0, a vacuum, refused at its stage
    with pytest.raises(cf.CompressibleFlowPositivityError, match="SubsonicVelocityInflow 'left' ghost.*vacuum") as info:
        _small(cf.SubsonicVelocityInflow(prescribed_velocity=(0.3, 0.0), prescribed_temperature=1.0),
               initial_velocity=(6.0 * UNIT_C, 0.0), end_time=1e-3)
    assert info.value.quantity == "pressure" and info.value.stage == 1 and info.value.step == 0


def test_the_inside_gas_leaving_through_the_inlet_is_counted_and_named():
    with pytest.warns(RuntimeWarning, match="SubsonicVelocityInflow 'left': the gas next to the inlet moved outward, toward it"):
        result = _small(cf.SubsonicVelocityInflow(prescribed_velocity=(0.3, 0.0), prescribed_temperature=1.0),
                        initial_velocity=(-0.3, 0.0), end_time=0.02)
    assert result.velocity_inflow_backflow_edge_stages > 0


@pytest.mark.slow
def test_vi8_injections(monkeypatch, record_property):
    real = cf._velocity_inflow_ghost
    found = {}

    # (a) J+ sign flipped: c* = c_i - (g - 1)/2 (u_n,i - u_n,b)
    def flipped(q, nn, cond, g, R):
        out, leaving = real(q, nn, cond, g, R)
        rho, u, v, p = q.T
        c = np.sqrt(g * p / rho)
        jump = u * nn[:, 0] + v * nn[:, 1] - nn @ np.asarray(cond.prescribed_velocity)
        out[:, 3] = p * ((c - 0.5 * (g - 1) * jump) / c) ** (2 * g / (g - 1))
        out[:, 0] = out[:, 3] / (R * cond.prescribed_temperature)
        return out, leaving
    monkeypatch.setattr(cf, "_velocity_inflow_ghost", flipped)
    incident, reflected, _e, _r = _reflection(0.3, n=200)
    found["a_ratio_m0.3"] = reflected / incident
    monkeypatch.undo()

    # (b) the temperature ignored: the density from the inside entropy
    def no_temperature(q, nn, cond, g, R):
        out, leaving = real(q, nn, cond, g, R)
        out[:, 0] = q[:, 0] * (out[:, 3] / q[:, 3]) ** (1 / g)
        return out, leaving
    monkeypatch.setattr(cf, "_velocity_inflow_ghost", no_temperature)
    result, _u = _contact()
    found["b_t_error"] = float(np.abs(result.temperature[-1][result.cell_centroids[:, 0] < 0.5] / 1.1 - 1).max())
    monkeypatch.undo()

    # (c) the tangential velocity dropped. VI1's stream runs along its channel, normal to the inlet, so it has no
    # tangential part there: VI1 cannot see (c) (registered, not met; recorded on the page). A free stream across
    # the inlet sees it (post hoc, not a gate)
    found["c_post_hoc_baseline"] = _free_stream_across_the_inlet()

    def no_tangent(q, nn, cond, g, R):
        out, leaving = real(q, nn, cond, g, R)
        un = out[:, 1] * nn[:, 0] + out[:, 2] * nn[:, 1]
        out[:, 1], out[:, 2] = un * nn[:, 0], un * nn[:, 1]
        return out, leaving
    monkeypatch.setattr(cf, "_velocity_inflow_ghost", no_tangent)
    if cc.gmsh_command() is not None:
        _result, deviation = _free_stream()
        found["c_free_stream_deviation"] = max(deviation.values())
    found["c_post_hoc_injected"] = _free_stream_across_the_inlet()
    monkeypatch.undo()

    # (d) the given T used for c*: c* = sqrt(g R T_b), p_b = p_i (the ghost check of amendment 1 must see it)
    def given_t(q, nn, cond, g, R):
        out, leaving = real(q, nn, cond, g, R)
        out[:, 3] = q[:, 3]
        out[:, 0] = out[:, 3] / (R * cond.prescribed_temperature)
        return out, leaving
    monkeypatch.setattr(cf, "_velocity_inflow_ghost", given_t)
    with pytest.raises(AssertionError):
        test_the_ghost_pressure_follows_the_inside_isentrope(lambda *a: None)
    found["d_ghost_check_fails"] = True
    monkeypatch.undo()

    # (e) the direction check removed: an outward velocity runs instead of being refused
    real_init = cf._Boundary.__init__

    def no_check(self, geo, conditions, gas):
        swapped = {k: (cf.SubsonicVelocityInflow(prescribed_velocity=(1e-3, 0.0), prescribed_temperature=1.0)
                       if isinstance(v, cf.SubsonicVelocityInflow) else v) for k, v in conditions.items()}
        real_init(self, geo, swapped, gas)
        for i, (idx, cond, tag) in enumerate(self.groups):
            if isinstance(cond, cf.SubsonicVelocityInflow):
                self.groups[i] = (idx, conditions[tag], tag)
    monkeypatch.setattr(cf._Boundary, "__init__", no_check)
    try:
        _small(cf.SubsonicVelocityInflow(prescribed_velocity=(-0.3, 0.0), prescribed_temperature=1.0))
        found["e_refused"] = False
    except ValueError:
        found["e_refused"] = True
    monkeypatch.undo()

    record_property("injected", found)
    assert abs(found["a_ratio_m0.3"] - 1.0) > 0.05
    assert found["b_t_error"] > 1e-3
    # (c): VI1 does not detect it (registered, not met, no assertion); the post hoc free stream across the inlet does
    assert found["c_post_hoc_baseline"] <= 1e-12 and found["c_post_hoc_injected"] > 1e-3
    assert found["e_refused"] is False
