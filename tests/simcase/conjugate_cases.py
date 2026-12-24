# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents and closed forms of the conjugate heat tests (registration of 2026-12-22, K2 and K3).

Couette flow over a solid layer: a fluid channel H = 2 mm over a solid wall t = 1 mm, L = 60 mm long; the lid moves
at U = 1 mm/s and is insulated; the channel's ends carry the tractions -/+ mu U / H of the Couette flow (exact for
Taylor–Hood); heat q = 2000 W/m^2 enters the solid's outer face; the inlet end is held at 300 K. Away from the ends
the heat is absorbed uniformly, so T = A x + f(y) + C with A = 2 q / (rho_c U H), f(y) = q y^3 / (3 k_f H^2) - q y /
k_f in the fluid (y from the interface) and slope -q / k_s in the solid. C is fitted as the mean difference over the
nodes with 0.4 L <= x <= 0.6 L; the error is the largest deviation there, relative to the span of f.
"""

import copy

import numpy as np

L, H, T_WALL = 0.06, 0.002, 0.001
U, MU, RHO, RHO_C, K_F, K_S, Q, T_IN = 0.001, 1e-3, 1000.0, 4.18e6, 0.6, 2.0, 2000.0, 300.0
WATER = {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3", "thermal_conductivity": "0.6 W/(m K)",
         "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"}


def couette(dimension, h_mm, order=2, stabilization="supg", model=None):
    """The Couette document in 2D (``thermal.conjugate2d``) or 3D (``thermal.conjugate3d``, on layers in z)."""
    tr = MU * U / H
    doc = {"openphysics": "0.3", "name": "Couette flow over a heated solid layer",
           "materials": {"water": dict(WATER), "solid": {"thermal_conductivity": "2 W/(m K)"}},
           "mesh": {"element_size": f"{h_mm} mm"}}
    if dimension == 2:
        doc["geometry"] = {"version": 1, "components": {"slab": {
            "dimension": "2d", "length_unit": "mm", "depth": None,
            "domain": {"xmin": 0, "xmax": 60, "ymin": 0, "ymax": 3}, "background": {"material": "water"},
            "features": [{"name": "wall", "type": "rect", "x": 0, "y": 0, "w": 60, "h": 1, "material": "solid"}]}}}
        doc["physics"] = {"heat": {"type": "thermal.conjugate2d",
                                   "flow": {"model": model or "flow.stokes2d",
                                            "prescribed_velocity": {"top": ["1 mm/s", "0 m/s"]},
                                            "traction": {"left": ["0 Pa", f"{-tr} Pa"], "right": ["0 Pa", f"{tr} Pa"]}},
                                   "prescribed_temperature": {"left": "300 K"},
                                   "inward_heat_flux": {"bottom": "2000 W/m^2"},
                                   "element_order": order, "stabilization": stabilization}}
    else:
        doc["geometry"] = {"version": 1, "components": {"slab": {
            "dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 60, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 3},
            "background": {"material": None},
            "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                {"name": "wall", "thickness": 1, "material": "solid"},
                {"name": "fluid", "thickness": 2, "material": "water"}]}]}}}
        doc["physics"] = {"heat": {"type": "thermal.conjugate3d",
                                   "flow": {"model": model or "flow.stokes3d",
                                            "prescribed_velocity": {"z1": ["1 mm/s", "0 m/s", "0 m/s"]},
                                            "traction": {"left": ["0 Pa", "0 Pa", f"{-tr} Pa"],
                                                         "right": ["0 Pa", "0 Pa", f"{tr} Pa"],
                                                         "bottom": ["0 Pa"] * 3, "top": ["0 Pa"] * 3}},
                                   "prescribed_temperature": {"left": "300 K"},
                                   "inward_heat_flux": {"z0": "2000 W/m^2"},
                                   "element_order": order, "stabilization": stabilization}}
    return doc


def profile(y):
    """f(y) of the closed form, y measured from the interface (negative in the solid)."""
    y = np.asarray(y, dtype=float)
    return np.where(y >= 0, Q * y ** 3 / (3 * K_F * H ** 2) - Q * y / K_F, -Q * y / K_S)


def closed_form_error(result, dimension):
    """The largest deviation from the closed form over the vertices with 0.4 L <= x <= 0.6 L, relative to the span
    of f (the constant C fitted as the mean deviation)."""
    nodes = np.asarray(result.mesh.nodes, dtype=float)
    T = np.asarray(result.heat.temperature, dtype=float)[:len(nodes)]
    x = nodes[:, 0]
    y = nodes[:, 1 if dimension == 2 else 2] - T_WALL
    A = 2 * Q / (RHO_C * U * H)
    window = (x >= 0.4 * L) & (x <= 0.6 * L)
    deviation = T[window] - (A * x[window] + profile(y[window]))
    deviation -= deviation.mean()
    span = np.ptp(profile(np.linspace(-T_WALL, H, 4001)))
    return float(np.abs(deviation).max() / span)


def with_(doc, change):
    out = copy.deepcopy(doc)
    change(out)
    return out
