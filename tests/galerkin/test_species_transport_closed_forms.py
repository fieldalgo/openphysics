# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V1-V3 of the 2D reacting-species verification: steady closed forms of refsol.reacting_species.

Bounds as registered; meshes as in amendment 2 (both directions refined, fixed element aspect).
"""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin.mesh import disk_mesh
from refsol import reacting_species as rs
from species_transport_cases import central_gradient, first_order, h1_error, l2_error, orders, strip


# ---- V1 Danckwerts axial-dispersion reactor ----------------------------------------------------------

V1_LEVELS = [(32, 2), (64, 4), (128, 8), (256, 16)]


@pytest.mark.parametrize("peclet", [1.0, 10.0])
def test_v1_danckwerts_reactor_converges_at_second_order(peclet):
    L, u, k = 0.1, 1e-3, 1e-2
    D = u * L / peclet
    ref = rs.danckwerts_reactor(length=L, advection_velocity=(u, 0.0), diffusion_coefficient=D,
                                first_order_rate_constant=k, reference_concentration=1.0)
    l2, h1, exit_errors = [], [], []
    for nx, ny in V1_LEVELS:
        mesh = strip(L, 0.005, nx, ny)
        result = st.solve_species_transport(
            mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], reactions=[first_order(k=k)],
            advection_velocity=(u, 0.0),
            mass_transfer={"left": {"A": st.MassTransfer(mass_transfer_coefficient=u, bulk_concentration=1.0)}})
        c = result.concentration["A"]
        l2.append(l2_error(mesh, c, ref.concentration))
        h1.append(h1_error(mesh, c, lambda p: central_gradient(ref.concentration, p, 1e-7 * L)))
        right = np.flatnonzero(np.isclose(mesh.nodes[:, 0], L))
        exit_errors.append(abs(c[right].mean() - ref.exit_ratio) / ref.exit_ratio)
        assert result.iteration_count <= 8                                                  # V11
        b = result.balance["A"]
        terms = [abs(v) for v in (*b["diffusive_inflow"].values(), *b["advective_inflow"].values(), b["production"])]
        assert abs(b["closure"]) <= 1e-10 * max(terms)                                      # V10
    print(f"\nV1 Pe={peclet}: L2 {l2}, orders {orders(l2)}; H1 {h1}, orders {orders(h1)}; exit {exit_errors}")
    assert np.all((orders(l2)[-2:] >= 1.85) & (orders(l2)[-2:] <= 2.15)), orders(l2)
    assert np.all((orders(h1)[-2:] >= 0.9) & (orders(h1)[-2:] <= 1.1)), orders(h1)
    assert l2[-1] <= 1e-3 and exit_errors[-1] <= 1e-3


# ---- V2 Thiele effectiveness factor -------------------------------------------------------------------

V2_LEVELS = [(32, 4), (64, 8), (128, 16), (256, 32)]


@pytest.mark.parametrize("phi", [0.5, 2.0, 5.0])
def test_v2_thiele_slab(phi):
    L, D = 1e-3, 1e-9
    k = D * (phi / L) ** 2
    ref = rs.thiele_slab(thickness=L, diffusion_coefficient=D, first_order_rate_constant=k, prescribed_concentration=1.0)
    eta = []
    for nx, ny in V2_LEVELS:
        mesh = strip(L, L / 10, nx, ny)
        result = st.solve_species_transport(mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)],
                                            reactions=[first_order(k=k)],
                                            prescribed_concentration={"right": {"A": 1.0}})
        assert result.iteration_count <= 8                                                  # V11
        eta.append(-result.balance["A"]["production"] / (k * L * L / 10))
    errors = np.abs(np.array(eta) - ref.effectiveness_factor) / ref.effectiveness_factor
    print(f"\nV2 slab phi={phi}: eta {eta}, exact {ref.effectiveness_factor}, errors {errors}, orders {orders(errors)}")
    assert errors[-1] <= 1e-4
    assert np.all((orders(errors)[-2:] >= 1.8) & (orders(errors)[-2:] <= 2.2)), orders(errors)


@pytest.mark.parametrize("phi", [0.5, 2.0, 5.0])
def test_v2_thiele_cylinder(phi):
    R, D = 1e-3, 1e-9
    k = D * (phi / R) ** 2
    ref = rs.thiele_cylinder(radius=R, diffusion_coefficient=D, first_order_rate_constant=k, prescribed_concentration=1.0)
    eta = []
    for level in range(4):
        n = 8 * 2 ** level                                  # radial and azimuthal divisions double together
        mesh = disk_mesh((R,), n, 4 * n)
        result = st.solve_species_transport(mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)],
                                            reactions=[first_order(k=k)],
                                            prescribed_concentration={tag: {"A": 1.0} for tag in mesh.boundary})
        p = mesh.nodes[mesh.triangles]
        d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
        area = float(np.sum(0.5 * np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])))
        assert result.iteration_count <= 8                                                  # V11
        eta.append(-result.balance["A"]["production"] / (k * area))
    errors = np.abs(np.array(eta) - ref.effectiveness_factor) / ref.effectiveness_factor
    print(f"\nV2 cylinder phi={phi}: eta {eta}, exact {ref.effectiveness_factor}, errors {errors}, orders {orders(errors)}")
    assert errors[-1] <= 2e-3
    assert np.all((orders(errors)[-2:] >= 1.7) & (orders(errors)[-2:] <= 2.3)), orders(errors)


# ---- V3 steady linear networks in a slab --------------------------------------------------------------

@pytest.mark.parametrize("network", ["series", "reversible"])
def test_v3_linear_networks(network):
    L = 1e-3
    D = {"A": 1e-9, "B": 2e-9}
    if network == "series":
        D["C"] = 1.5e-9
        rates = [[0, 4e-6, 0], [0, 0, 1e-6], [0, 0, 0]]
        reactions = [st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=4e-6,
                                           forward_orders={"A": 1}),
                     st.MassActionReaction(stoichiometry={"B": -1, "C": 1}, forward_rate_constant=1e-6,
                                           forward_orders={"B": 1})]
    else:
        rates = [[0, 3e-6], [1e-6, 0]]
        reactions = [st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=3e-6,
                                           reverse_rate_constant=1e-6, forward_orders={"A": 1},
                                           reverse_orders={"B": 1})]
    names = list(D)
    c0 = [1.0] + [0.0] * (len(names) - 1)
    ref = rs.linear_network_slab(length=L, diffusion_coefficient=[D[n] for n in names], first_order_rate_constant=rates,
                                 prescribed_concentration=c0)
    errors = {n: [] for n in names}
    for nx, ny in V2_LEVELS:
        mesh = strip(L, L / 10, nx, ny)
        result = st.solve_species_transport(
            mesh, species=[st.DilutedSpecies(name=n, diffusion_coefficient=D[n]) for n in names], reactions=reactions,
            prescribed_concentration={"left": {n: v for n, v in zip(names, c0)}})
        assert result.iteration_count <= 8                                                  # V11
        for i, n in enumerate(names):
            errors[n].append(l2_error(mesh, result.concentration[n], lambda p, i=i: ref.concentration(p)[i]))
    print(f"\nV3 {network}: " + "; ".join(f"{n} L2 {e}, orders {orders(e)}" for n, e in errors.items()))
    for n in ("A", "B"):                      # the registered bounds: species A and B of each network
        e = errors[n]
        assert np.all((orders(e)[-2:] >= 1.85) & (orders(e)[-2:] <= 2.15)), (n, orders(e))
        assert e[-1] <= 1e-3, n
