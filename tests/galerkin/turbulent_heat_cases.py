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

import rans_cases as rc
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
    """(x, q_w): the consistent wall heat flux into the fluid (W/m^2) at the plate's temperature dofs, sorted by x
    (the result's wall_heat_flux)."""
    x = np.asarray(result.wall_heat_flux_points[tag])[:, 0]
    q = np.asarray(result.wall_heat_flux[tag])
    order_x = np.argsort(x)
    return x[order_x], q[order_x]


def stanton(result, mesh, xs, u_inf=1.0, delta_t=1.0):
    """St = q_w / (rho c_p U (T_w - T_inf)) at xs, linear between the plate's temperature dofs."""
    x, q = wall_heat_flux(result, mesh)
    return np.interp(xs, x, q) / (RHO * C_P * u_inf * delta_t)


def friction(flow, xs):
    """c_f at xs from the flow's wall shear on the plate (rans_cases.wall_value)."""
    return np.array([rc.wall_value(flow, "plate", x)[0] for x in xs])
