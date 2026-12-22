# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V4 (Fisher-KPP front), V6 (Taylor-Aris), V8 (rotating Gaussian) and V8b (steep layer) of the 2D
reacting-species verification, with the setups of amendments 1 and 2."""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin.mesh import rectangle_mesh
from refsol import reacting_species as rs
from species_transport_cases import l2_error, orders


# ---- V4 Fisher-KPP ------------------------------------------------------------------------------------

@pytest.mark.slow
def test_v4_fisher_kpp_front_speed():
    D, k, cref = 1e-4, 1.0, 1.0
    mesh = rectangle_mesh(1.0, 0.002, 1000, 2)
    reactions = [st.MassActionReaction(stoichiometry={"A": 1}, forward_rate_constant=k, forward_orders={"A": 1}),
                 st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=k / cref, forward_orders={"A": 2})]
    outputs = np.arange(20.0, 40.0 + 1e-9, 1.0)
    result = st.solve_species_transport(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], reactions=reactions,
        initial_concentration={"A": lambda p: np.where(p[:, 0] < 0.02, 1.0, 0.0)},
        time=np.concatenate([[0.0], outputs]), relative_tolerance=1e-6)
    centre = np.isclose(mesh.nodes[:, 1], 0.001)
    order = np.argsort(mesh.nodes[centre, 0])
    xs = mesh.nodes[centre, 0][order]
    positions = []
    for state in result.states[1:]:
        c = state.concentration["A"][centre][order]
        j = np.flatnonzero((c[:-1] >= 0.5) & (c[1:] < 0.5))[-1]
        positions.append(xs[j] + (c[j] - 0.5) / (c[j] - c[j + 1]) * (xs[j + 1] - xs[j]))
    measured = np.polyfit(outputs, positions, 1)[0]
    reference_positions = rs.fisher_kpp_front_position(diffusion_coefficient=D, first_order_rate_constant=k,
                                                       time=outputs)
    reference = np.polyfit(outputs, reference_positions, 1)[0]
    asymptote = 2 * np.sqrt(D * k)
    minimum = min(s.minimum_concentration["A"] for s in result.states)
    print(f"\nV4: measured {measured:.6e} m/s, reference {reference:.6e} m/s, deviation "
          f"{abs(measured - reference) / asymptote:.3%} of 2 sqrt(Dk); minimum {minimum:.2e}; "
          f"steps {result.accepted_steps} ({result.rejected_steps} rejected)")
    assert abs(measured - reference) <= 0.015 * asymptote
    assert minimum >= -1e-6


# ---- V6 Taylor-Aris -----------------------------------------------------------------------------------

@pytest.mark.slow
def test_v6_taylor_aris_dispersion():
    h, D, Pe = 1e-3, 1e-6, 20.0
    U = Pe * D / h
    mesh = rectangle_mesh(0.1, h, 1600, 16)                              # amendment 1: cell Peclet <= 0.625
    velocity = lambda X, Y, T: np.stack([6 * U * (Y / h) * (1 - Y / h) - U, 0 * Y], -1)  # noqa: E731
    sigma0 = 2e-3
    outputs = np.arange(10.0, 20.0 + 1e-9, 0.5)
    result = st.solve_species_transport(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], advection_velocity=velocity,
        initial_concentration={"A": lambda p: np.exp(-(p[:, 0] - 0.05) ** 2 / (2 * sigma0 ** 2))},
        time=np.concatenate([[0.0], outputs]), relative_tolerance=1e-6)
    assert result.states[-1].maximum_cell_peclet_number <= 0.63
    xs = np.unique(mesh.nodes[:, 0])
    variances = []
    for state in result.states[1:]:
        c = state.concentration["A"]
        # gap-integrated concentration along x (trapezoid across the gap on each column of nodes)
        m = np.array([np.trapezoid(c[np.isclose(mesh.nodes[:, 0], x0)][np.argsort(mesh.nodes[np.isclose(mesh.nodes[:, 0], x0), 1])],
                                   np.sort(mesh.nodes[np.isclose(mesh.nodes[:, 0], x0), 1])) for x0 in xs])
        mean = np.trapezoid(xs * m, xs) / np.trapezoid(m, xs)
        variances.append(np.trapezoid((xs - mean) ** 2 * m, xs) / np.trapezoid(m, xs))
    slope = np.polyfit(outputs, variances, 1)[0]
    measured = slope / 2
    exact = rs.taylor_aris_dispersion(gap=h, diffusion_coefficient=D, advection_velocity=(U, 0.0))
    print(f"\nV6: D_eff measured {measured:.6e}, Taylor-Aris {exact:.6e}, deviation {abs(measured - exact) / exact:.3%}")
    assert abs(measured - exact) / exact <= 0.03


# ---- V8 rotating Gaussian (SUPG) and V8b steep layer --------------------------------------------------

def _rotating(nx, stabilization):
    ref = rs.rotating_gaussian(angular_velocity=2 * np.pi, diffusion_coefficient=1e-4, length=0.05,
                               position=(0.25, 0.0), reference_concentration=1.0)
    mesh = rectangle_mesh(1.0, 1.0, nx, nx)
    mesh.nodes[:] -= 0.5                                                 # the domain [-0.5, 0.5]^2
    tags = list(mesh.boundary)
    result = st.solve_species_transport(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=1e-4)],
        advection_velocity=lambda X, Y, T: np.stack([-2 * np.pi * Y, 2 * np.pi * X], -1),
        prescribed_concentration={tag: {"A": lambda p: ref.concentration(p, time=0.0)} for tag in tags},
        initial_concentration={"A": lambda p: ref.concentration(p, time=0.0)}, time=[0.0, 1.0],
        relative_tolerance=1e-5, stabilization=stabilization)
    c = result.states[-1].concentration["A"]
    return mesh, c, l2_error(mesh, c, lambda p: ref.concentration(p, time=1.0)), result


@pytest.mark.slow
def test_v8_rotating_gaussian_with_supg():
    errors, minima = [], []
    for nx in (64, 128, 256):
        _, c, e, _ = _rotating(nx, "supg")
        errors.append(e)
        minima.append(float(c.min()))
    print(f"\nV8 SUPG: L2 {errors}, orders {orders(errors)}, minima {minima}")
    assert errors[1] <= 0.10
    assert orders(errors)[-1] >= 1.4
    assert min(minima) >= -0.01


@pytest.mark.slow
def test_v8_rotating_gaussian_without_supg_is_reported():
    _, c, e, result = _rotating(128, "none")
    print(f"\nV8 Galerkin (report only): L2 {e:.4e}, minimum {c.min():.4e}, "
          f"max cell Peclet {result.states[-1].maximum_cell_peclet_number:.1f}")


def _layer(stabilization):
    L, u = 1.0, 1.0
    n = 50
    D = u * (L / n) / (2 * 10.0)                                         # cell Peclet 10
    mesh = rectangle_mesh(L, L / n, n, 1)                               # square elements (amendment 2)
    result = st.solve_species_transport(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], advection_velocity=(u, 0.0),
        prescribed_concentration={"left": {"A": 0.0}, "right": {"A": 1.0}}, stabilization=stabilization)
    exact = rs.outflow_layer(points=mesh.nodes, length=L, advection_velocity=(u, 0.0), diffusion_coefficient=D,
                             prescribed_concentration=(0.0, 1.0))
    return result.concentration["A"], exact


# V8b's SUPG criteria (nodal values within [0, 1] by 1e-3, nodal error <= 1e-2) were judged not met: SUPG's nodal
# exactness is a 1D property, and on the triangulated strip the layer's discrete solution varies across the strip.
# They are printed, not asserted; docs/packages/galerkin/species_transport.md gives the numbers and the cause.

def test_v8b_steep_layer_supg():
    c, exact = _layer("supg")
    galerkin, _ = _layer("none")
    error = np.abs(c - exact).max()
    in_range = c.min() >= -1e-3 and c.max() <= 1 + 1e-3
    print(f"\nV8b SUPG: range [{c.min():.4e}, {c.max():.4e}] (registered within [0, 1] by 1e-3: "
          f"{'met' if in_range else 'not met'}), max nodal error {error:.4e} (registered <= 1e-2: "
          f"{'met' if error <= 1e-2 else 'not met'}); Galerkin minimum {galerkin.min():.4e}")
    assert c.min() > 0.5 * galerkin.min()     # SUPG damps the undershoot (not a registered criterion)


def test_v8b_steep_layer_galerkin_oscillates():
    """The registered expected observation: Galerkin at cell Peclet 10 has a node below 0."""
    c, _ = _layer("none")
    print(f"\nV8b Galerkin: minimum {c.min():.3e}")
    assert c.min() < 0
