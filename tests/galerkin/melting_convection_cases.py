# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the melting-with-convection registration (galerkin.melting_convection): meshes with the registered corner
split and hot-wall grading, Case #3 of the 1999 exercise (E1) in nondimensional units, the phase_change strip and
rectangle with the flow added, the side-heated cavity, and the measures of the gates (relative differences, the step
heat balance, the Newton order of G1)."""
import numpy as np

from galerkin import melting_convection as mc
from galerkin._navier_stokes_common import NavierStokes
from galerkin.mesh import Mesh, rectangle_mesh

# Case #3: Pr = 50, Ra = 1e7, Ste = 0.1, H = k = c = rho = 1, mu = Pr, |g| = Ra Pr / beta
PR, RA, STE, BETA = 50.0, 1e7, 0.1, 1e-3
DTAU = 2.5e-5                       # the registered step in tau = Fo Ste (dFo = 2.5e-4)
TM, TW = 273.15, 283.15             # the phase_change strip and rectangle (tests/galerkin/test_phase_change.py)
T0_STRIP, T1_STRIP = 0.01, 0.25
PR_AIR = 0.71                       # the buoyant_flow side-heated cavity
HORTMANN = {1e4: 2.245, 1e5: 4.522}  # Hortmann et al. 1990, as quoted in docs/packages/galerkin/buoyant_flow.md


def split_corners(mesh):
    """The registered corner split: a triangle with all three vertices on the boundary is split at its centroid
    into (a, b, m), (b, c, m), (c, a, m)."""
    tris, nodes = mesh.triangles, mesh.nodes
    local = np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
    key = np.sort(local, axis=1)
    _unique, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    wall = np.zeros(len(nodes), dtype=bool)
    wall[local[counts[inverse.ravel()] == 1].ravel()] = True
    out, extra = [], []
    for tri in tris.tolist():
        if wall[tri].all():
            m = len(nodes) + len(extra)
            extra.append(nodes[tri].mean(axis=0))
            a, b, c = tri
            out += [[a, b, m], [b, c, m], [c, a, m]]
        else:
            out.append(tri)
    new_nodes = np.vstack([nodes] + ([np.array(extra)] if extra else []))
    return Mesh(new_nodes, np.array(out, dtype=int), mesh.boundary, mesh.boundary_edges)


def square(n, graded=False):
    """rectangle_mesh(1, 1, n, n) with split corners; ``graded`` moves x to xi - (a/pi) sin(pi xi), a = 1/2
    (amendment 1: columns 1/(2n) wide at the hot wall x = 0, 3/(2n) at the cold wall)."""
    m = rectangle_mesh(1.0, 1.0, n, n)
    if graded:
        nodes = m.nodes.copy()
        nodes[:, 0] = nodes[:, 0] - (0.5 / np.pi) * np.sin(np.pi * nodes[:, 0])
        m = Mesh(nodes, m.triangles, m.boundary, m.boundary_edges)
    return split_corners(m)


def e1(n, steps, *, stabilization="supg", delta=0.01, cstar=1e8, offset=1e-6, mu_factor=1.0, gravity=True,
       graded=False, mesh=None):
    """(mesh, keyword arguments) of E1: the hot wall x = 0 at T_h = 1, the cold wall at T_s = T_m = 0, top and
    bottom adiabatic; T_l = delta; the solid starts at T_m (H = 0) except the hot-wall nodes; C = C* mu (H = 1);
    T_ref = T_m (the registration fixes no T_ref: a constant part of the buoyancy is a pressure gradient)."""
    mesh = square(n, graded) if mesh is None else mesh
    hot = [int(i) for i in mesh.boundary["left"]]
    cold = [int(i) for i in mesh.boundary["right"]]
    T0 = np.zeros(mesh.num_nodes)
    T0[hot] = 1.0
    mu = PR * mu_factor
    return mesh, dict(
        thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=1.0 / STE,
        solidus_temperature=0.0, liquidus_temperature=delta, mass_density=1.0, dynamic_viscosity=mu,
        isobaric_expansion_coefficient=BETA, reference_temperature=0.0,
        gravitational_acceleration=(0.0, -RA * PR / BETA if gravity else 0.0), porosity_constant=cstar * mu,
        porosity_offset=offset, time=np.arange(steps + 1) * DTAU / STE, initial_temperature=T0,
        prescribed_temperature={**{i: 1.0 for i in hot}, **{i: 0.0 for i in cold}}, stabilization=stabilization)


def neumann_two_phase():
    """phase_change's P2 two-phase reference (k_s 2, c_s 1.5, L 10, T_i 263.15 K): its initial profile at t0."""
    import test_phase_change as tpc
    return tpc.TWO


def strip(mushy=0.0, n=50):
    """A1 (i) and (iii): phase_change's P2 two-phase strip at n = 50, 100 steps (rectangle_mesh(4, 4/n, n, 1), every
    triangle a corner one and so split), with no gravity; ``mushy`` the width of the melting range in K."""
    ref = neumann_two_phase()
    mesh = split_corners(rectangle_mesh(4.0, 4.0 / n, n, 1))
    x = mesh.nodes[:, 0]
    thermal = dict(thermal_conductivity={"solid": 2.0, "liquid": 1.0},
                   volumetric_heat_capacity={"solid": 1.5, "liquid": 1.0}, volumetric_latent_heat=10.0,
                   solidus_temperature=TM, liquidus_temperature=TM + mushy,
                   time=np.linspace(T0_STRIP, T1_STRIP, 2 * n + 1), initial_temperature=ref.temperature(x, T0_STRIP),
                   prescribed_temperature={int(i): TW for i in mesh.boundary["left"]})
    return mesh, thermal, dict(mass_density=1.0, dynamic_viscosity=1.0, isobaric_expansion_coefficient=1e-3,
                               reference_temperature=TM, gravitational_acceleration=(0.0, 0.0),
                               porosity_constant=1e8, porosity_offset=1e-6)


def rectangle(steps=20, gravity=True, stabilization="supg"):
    """phase_change's P4 rectangle (1 x 0.5 m, 8 x 4, convection right, inward flux on top, a source, ice at 270 K
    melting at 273.15 K) with split corners; with ``gravity`` a melt of rho = 1, mu = 1, beta = 1e-3, g = 1e6
    downward (Ra about 2e4 on the height), T_ref = T_m, C* = C H^2 / mu = 1e8, b = 1e-6."""
    mesh = split_corners(rectangle_mesh(1.0, 0.5, 8, 4))
    thermal = dict(thermal_conductivity={"solid": 2.0, "liquid": 1.0},
                   volumetric_heat_capacity={"solid": 1.5, "liquid": 1.0}, volumetric_latent_heat=10.0,
                   solidus_temperature=TM, liquidus_temperature=TM, time=np.linspace(0.0, 0.05 * steps, steps + 1),
                   initial_temperature=np.full(mesh.num_nodes, 270.0), prescribed_temperature={},
                   heat_source_density=30.0, inward_heat_flux={"top": 20.0}, convection={"right": (5.0, 293.15)})
    flow = dict(mass_density=1.0, dynamic_viscosity=1.0, isobaric_expansion_coefficient=1e-3,
                reference_temperature=TM, gravitational_acceleration=(0.0, -1e6 if gravity else 0.0),
                porosity_constant=1e8 / 0.5 ** 2, porosity_offset=1e-6, stabilization=stabilization)
    return mesh, thermal, flow


def cavity_times(steps=20):
    """B2a's geometric steps dt = 1e-3 ... 1e6 L^2/alpha."""
    return np.concatenate([[0.0], np.cumsum(np.geomspace(1e-3, 1e6, steps))])


def cavity(n, ra, stabilization="none"):
    """B2a: the buoyant_flow side-heated square (Pr 0.71: rho = 1, mu = Pr, k = c = 1, beta = 1e-3, g = Ra Pr / beta
    downward, T_ref = 1/2, the left wall at 1, the right at 0) with no phase change in reach (L = 0, T_s = T_l = -1,
    f = 1 so A = 0), from rest and the conduction profile 1 - x."""
    mesh = square(n)
    hot = [int(i) for i in mesh.boundary["left"]]
    cold = [int(i) for i in mesh.boundary["right"]]
    return mesh, dict(
        thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=0.0, solidus_temperature=-1.0,
        liquidus_temperature=-1.0, mass_density=1.0, dynamic_viscosity=PR_AIR, isobaric_expansion_coefficient=BETA,
        reference_temperature=0.5, gravitational_acceleration=(0.0, -ra * PR_AIR / BETA), porosity_constant=1.0,
        porosity_offset=1.0, time=cavity_times(), initial_temperature=1.0 - mesh.nodes[:, 0],
        prescribed_temperature={**{i: 1.0 for i in hot}, **{i: 0.0 for i in cold}}, stabilization=stabilization)


def hot_wall_nusselt(result, mesh, step=-1):
    """The hot wall's consistent reaction (k = dT = L = 1): the heat entering through x = 0."""
    hot = np.isin(result.prescribed_node_ids, mesh.boundary["left"])
    reaction = result.reaction_heat_rate_per_depth[step]
    return float(reaction[result.prescribed_node_ids[hot]].sum())


def velocity_points(result):
    nodes, edges = result.node_coordinates, result.velocity_edges
    return np.concatenate([nodes, 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])])


def rel(x, y):
    """The registration's rel(X, Y) = max|X - Y| / (max Y - min Y)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    return float(np.max(np.abs(x - y)) / (np.max(y) - np.min(y)))


def lumped_weights(mesh):
    w = np.zeros(mesh.num_nodes)
    np.add.at(w, mesh.triangles.ravel(), np.repeat(mesh.areas() / 3.0, 3))
    return w


def mean_free(mesh, pressure):
    w = lumped_weights(mesh)
    return pressure - (w @ pressure) / w.sum()


def divergence_operator(mesh):
    """B (N, 2 n2), B_kj = -int phi_k div psi_j: the Taylor–Hood operator of the result's velocity numbering."""
    flow = NavierStokes(mc._wall_mesh(mesh), 1.0, 1.0, {"wall": (0.0, 0.0)}, None, None)
    return flow.B.tocsr()


def balances(result, mesh):
    """Per step (imbalance, bound, remainder, rates): imbalance = sum storage - (generated + reaction - G - C);
    rates = sum |rates| (galerkin.phase_change's bound); bound = rates + sum_j |H_j - mean H| |(B u)_j|;
    remainder = sum_j (H_j - mean H)(B u)_j."""
    B = divergence_operator(mesh)
    G, C = result.outward_prescribed_heat_rate_per_depth, result.outward_convective_heat_rate_per_depth
    rows = []
    for i in range(len(result.time) - 1):
        v = result.velocity[i + 1]
        Bu = B @ np.concatenate([v[:, 0], v[:, 1]])
        H = result.volumetric_enthalpy[i + 1]
        gains = [result.generated_heat_rate_per_depth[i + 1], result.reaction_heat_rate_per_depth[i]]
        losses = [] if G is None else [G[i], C[i]]
        storage = result.heat_storage_rate_per_depth[i]
        imbalance = storage.sum() - (sum(g.sum() for g in gains) - sum(c.sum() for c in losses))
        rates = np.abs(storage).sum() + sum(np.abs(x).sum() for x in gains + losses)
        shifted = H - H.mean()
        rows.append((float(imbalance), float(rates + np.sum(np.abs(shifted) * np.abs(Bu))),
                     float(np.sum(shifted * Bu)), float(rates)))
    return rows


def c_gates(result, mesh):
    """(C1 worst |imbalance| / bound, C1 worst |remainder| / rates, C2 cumulative |imbalance| / rates)."""
    rows = balances(result, mesh)
    return (max(abs(a) / b for a, b, _r, _s in rows), max(abs(r) / s for _a, _b, r, s in rows),
            abs(sum(a for a, *_rest in rows)) / sum(s for *_rest, s in rows))


def g1_orders(diagnostics, first=5, last=15, post_hoc=False):
    """G1: per step from ``first`` to ``last`` whose active set (each free node's side of each kink: H < 0, = 0,
    between, = the liquidus enthalpy, above) is the same at the last three iterates, the order
    log(r3/r2) / log(r2/r1) of the last three residuals r (the largest of the three blocks' normalized residuals),
    nan where they do not fall. {step: order}.

    ``post_hoc`` (not the registered measure, chosen after the results): only the qualifying steps whose last
    residual is above 1e-13, so that the last iterate is not at the rounding floor."""
    out = {}
    for i in range(first, last + 1):
        records = [d for d in diagnostics if d["time_index"] == i]
        if len(records) < 3 or any(d["kind"] == "relax" for d in records[-3:]):
            continue
        zones = [d["zones"] for d in records[-3:]]
        if not all(np.array_equal(zones[0], z) for z in zones[1:]):
            continue
        r = [max(d["residuals"]) for d in records[-3:]]
        if post_hoc and r[2] <= 1e-13:
            continue
        out[i] = float(np.log(r[2] / r[1]) / np.log(r[1] / r[0])) if r[0] > r[1] > r[2] > 0 else float("nan")
    return out
