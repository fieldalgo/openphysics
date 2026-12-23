# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared cases of galerkin.turbulent_heat: the heated RANS flat plate and the local Stanton number.

The plate is the RANS validation plate (rans_cases.plate_mesh, nu = 2e-7, U = 1, rho = 1): air-like properties are
scaled so that Pr = 0.71 with rho = 1, c_p = 1 (k = nu / 0.71), T_inf = 0 at the inflow and T_w = 1 on the plate
from the leading edge (constant wall temperature). The wall heat flux is the consistent flux of the discrete
equation: the reactions at the plate's temperature dofs, turned into a flux per unit length by the wall's boundary
mass matrix (P1 or P2 on the plate's edges).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

import rans_cases as rc
import galerkin._electrostatics_p2 as p2
from galerkin.turbulent_heat import solve_turbulent_heat_2d

NU = 2e-7
PR = 0.71
C_P = 1.0
RHO = 1.0
K_FLUID = RHO * C_P * NU / PR


def heat_on_plate(flow, mesh, prandtl_t=0.85, order=2):
    """The heated plate on ``mesh`` with the RANS ``flow`` solved on it."""
    return solve_turbulent_heat_2d(mesh, flow=flow, thermal_conductivity=K_FLUID, volumetric_heat_capacity=RHO * C_P,
                                   specific_heat_capacity=C_P, dynamic_viscosity=RHO * NU,
                                   turbulent_prandtl_number=prandtl_t,
                                   prescribed_temperature={"inflow": 0.0, "plate": 1.0}, element_order=order)


def wall_heat_flux(result, mesh, tag="plate"):
    """(x, q_w): the consistent wall heat flux into the fluid (W/m^2) at the plate's temperature dofs, sorted by x."""
    order = result.element_order
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    nodes = np.asarray(mesh.nodes, dtype=float)
    if order == 1:
        dofs = edges
        local = np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0
    else:
        space = p2.space(mesh)
        mids = np.array([space.edge_dof[(min(a, b), max(a, b))] for a, b in edges.tolist()])
        dofs = np.concatenate([edges, mids[:, None]], axis=1)
        local = np.array([[4.0, -1.0, 2.0], [-1.0, 4.0, 2.0], [2.0, 2.0, 16.0]]) / 30.0
    length = np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)
    used = np.unique(dofs)
    index = {int(d): i for i, d in enumerate(used.tolist())}
    rows, cols, vals = [], [], []
    for e in range(len(edges)):
        for i in range(dofs.shape[1]):
            for j in range(dofs.shape[1]):
                rows.append(index[int(dofs[e, i])]); cols.append(index[int(dofs[e, j])])
                vals.append(length[e] * local[i, j])
    mass = sp.csr_matrix((vals, (rows, cols)), (len(used), len(used)))
    reaction = np.asarray(result.reaction_heat_rate_per_depth)[used]
    q = spsolve(mass.tocsc(), reaction)
    if order == 1:
        x = nodes[used, 0]
    else:
        coords = np.concatenate([nodes, 0.5 * (nodes[space.edges[:, 0]] + nodes[space.edges[:, 1]])])
        x = coords[used, 0]
    order_x = np.argsort(x)
    return x[order_x], q[order_x]


def stanton(result, mesh, xs, u_inf=1.0, delta_t=1.0):
    """St = q_w / (rho c_p U (T_w - T_inf)) at xs, linear between the plate's temperature dofs."""
    x, q = wall_heat_flux(result, mesh)
    return np.interp(xs, x, q) / (RHO * C_P * u_inf * delta_t)


def friction(flow, xs):
    """c_f at xs from the flow's wall shear on the plate (rans_cases.wall_value)."""
    return np.array([rc.wall_value(flow, "plate", x)[0] for x in xs])
