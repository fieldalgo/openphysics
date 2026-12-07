# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A heated cylinder radiating across a gap to a ring, then the ring cooled by natural convection.

Run from the repository root. The cylinder (radius 0.03 m, k = 5 W/(m K), 2e5 W/m^3) sits in a ring
(0.05 to 0.08 m, k = 2 W/(m K)); the gap's two sides exchange grey diffuse radiation (emissivity 0.6
and 0.8) as a closed enclosure with the cylinder as its obstacle.

1. The ring's outside held at 300 K: the validated case O4 of
   docs/packages/galerkin/thermal_radiation.md, compared here with its closed form.
2. The same with the ring's outside losing heat by natural convection h0 |T - T_amb|^n to 300 K
   (h0 = 5 W/(m^2 K^(5/4)), n = 1/4) instead: enclosure radiation and natural convection in one
   Newton solve. Only the heat balance is printed for this part; it has no closed form here.
"""
import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

from galerkin.mesh import Mesh, annulus_mesh, disk_mesh
from galerkin.thermal import solve_steady_heat

R1, R2, R3 = 0.03, 0.05, 0.08            # cylinder, ring inside, ring outside (m)
K1, K2, Q = 5.0, 2.0, 2e5               # W/(m K), W/(m K), W/m^3
EPS1, EPS2, T_OUT = 0.6, 0.8, 300.0
ENCLOSURE = {"surfaces": {"cylinder": EPS1, "ring_inside": EPS2}, "ambient_temperature": None}


def cylinder_in_ring(sides=64, rings=8):
    """Two separate components: the cylinder and the ring, with the same number of sides."""
    disk, ring = disk_mesh([R1], [rings], sides), annulus_mesh(R2, R3, rings, sides)
    off = disk.num_nodes
    edges = {"cylinder": np.asarray(disk.boundary_edges["outer"]),
             "ring_inside": np.asarray(ring.boundary_edges["inner"]) + off,
             "ring_outside": np.asarray(ring.boundary_edges["outer"]) + off}
    return Mesh(np.vstack([disk.nodes, ring.nodes]), np.vstack([disk.triangles, ring.triangles + off]),
                boundary={tag: np.unique(e) for tag, e in edges.items()}, boundary_edges=edges,
                regions=np.r_[np.zeros(len(disk.triangles), int), np.ones(len(ring.triangles), int)],
                region_names=["cylinder", "ring"]), off


def closed_form():
    """Centre, cylinder-surface and ring-inside temperatures of the ideal circles (K)."""
    heat = Q * np.pi * R1 ** 2                                   # W per metre of depth
    t2 = T_OUT + heat * np.log(R3 / R2) / (2 * np.pi * K2)
    resistance = 1 / EPS1 + (R1 / R2) * (1 / EPS2 - 1)
    t1 = brentq(lambda t: heat - 2 * np.pi * R1 * SIGMA * (t ** 4 - t2 ** 4) / resistance, t2, 5000.0)
    return t1 + Q * R1 ** 2 / (4 * K1), t1, t2


def main():
    mesh, off = cylinder_in_ring()
    common = dict(thermal_conductivity={"cylinder": K1, "ring": K2},
                  heat_source_density={"cylinder": Q, "ring": 0.0}, enclosure_radiation=ENCLOSURE)
    centre = int(np.argmin(np.linalg.norm(mesh.nodes[:off], axis=1)))
    surface, inside = mesh.boundary["cylinder"], mesh.boundary["ring_inside"]

    held = solve_steady_heat(mesh, prescribed_temperature={int(i): T_OUT for i in mesh.boundary["ring_outside"]},
                             **common)
    T = held.temperature
    exact = closed_form()
    print("1. Ring outside held at 300 K (64 sides)")
    for name, value, reference in zip(("centre", "cylinder surface", "ring inside"),
                                      (T[centre], T[surface].mean(), T[inside].mean()), exact):
        print(f"   {name:17s} {value:8.2f} K   closed form {reference:8.2f} K")
    print(f"   heat crossing the gap {held.outward_radiative_heat_rate_per_depth[:off].sum():.3f} W/m, "
          f"generated in the cylinder {held.generated_heat_rate_per_depth[:off].sum():.3f} W/m")

    # no fixed temperature: natural convection holds the ring, and the enclosure then holds the cylinder
    cooled = solve_steady_heat(mesh, prescribed_temperature={}, natural_convection={"ring_outside": (5.0, T_OUT)},
                               **common)
    T = cooled.temperature
    generated = cooled.generated_heat_rate_per_depth.sum()
    convected = cooled.outward_natural_convective_heat_rate_per_depth.sum()
    print("2. Ring outside cooled by natural convection to 300 K instead")
    print(f"   centre {T[centre]:.2f} K, cylinder surface {T[surface].mean():.2f} K, "
          f"ring outside {T[mesh.boundary['ring_outside']].mean():.2f} K")
    print(f"   generated {generated:.3f} W/m, convected away {convected:.3f} W/m, "
          f"Newton iterations {len(cooled.newton_residuals)}")


if __name__ == "__main__":
    main()
