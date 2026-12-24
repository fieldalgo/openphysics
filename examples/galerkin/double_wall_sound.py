# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sound at 45 degrees on a double wall of two 10 kg/m^2 boards, 100 mm apart: empty and filled with wool.

The closed form of galerkin.layered_acoustics stands beside a solve on a mesh. In a duct with hard side walls H apart the mode cos(pi y / H) is a pair
of plane waves at the angle sin(t) = pi / (k H), and an end of impedance rho c / cos(t) lets it out. So a duct of the right width, driven with +1 and
-1 on the two halves of its end, tests a wall at an angle.

Run: python examples/galerkin/double_wall_sound.py
"""
import warnings

import numpy as np

from galerkin.layered_acoustics import AcousticLayer, AcousticSheet, AcousticStack
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.porous_acoustics import DelanyBazleyMiki, PorousMaterialWarning
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics

AIR = dict(mass_density=1.2043, speed_of_sound=343.2)
GAS = dict(dynamic_viscosity=1.814e-5, thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
MASS, GAP, ANGLE = 10.0, 0.1, np.radians(45.0)
WOOL = DelanyBazleyMiki(airflow_resistivity=10000.0)


def on_a_mesh(frequency, filling):
    """Transmission loss (dB) of the wall at ANGLE."""
    omega = 2 * np.pi * frequency
    height = np.pi * AIR["speed_of_sound"] / (omega * np.sin(ANGLE))
    # 50 mm of air, the cavity, 50 mm of air: 8 columns of 25 mm
    mesh = rectangle_mesh(2 * GAP, height, 8, 16)
    nodes, triangles, tags = mesh.nodes, mesh.triangles, dict(mesh.boundary_edges)
    left = np.asarray(tags.pop("left"))
    upper = nodes[left].mean(axis=1)[:, 1] > height / 2
    edges = np.unique(np.sort(triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    tags.update(low=left[~upper], high=left[upper])
    for name, x in (("board 1", 0.5 * GAP), ("board 2", 1.5 * GAP)):
        tags[name] = edges[np.all(np.isclose(nodes[edges][:, :, 0], x), axis=1)]
    cavity = np.abs(nodes[triangles].mean(axis=1)[:, 0] - GAP) < GAP / 2
    mesh = Mesh(nodes, triangles, mesh.boundary, tags, regions=cavity.astype(int), region_names=["air", "cavity"])
    out = AIR["mass_density"] * AIR["speed_of_sound"] / np.cos(ANGLE)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PorousMaterialWarning)             # the boards are not glued to the wool
        r = solve_boundary_layer_acoustics(
            mesh, frequency=frequency, **AIR, **GAS, outward_normal_velocity={"low": -1.0, "high": 1.0}, specific_acoustic_impedance={"right": out},
            slip_walls=("top", "bottom"), porous_regions={"cavity": filling} if filling else None,
            interior_impedances={name: -1j * omega * MASS for name in ("board 1", "board 2")})

    def mode(x):
        """The part of cos(pi y / height) in the pressure at x, by the trapezoidal rule, which keeps the cosines apart."""
        at = np.flatnonzero(np.isclose(r.mesh.nodes[:, 0], x))
        y = r.mesh.nodes[at, 1]
        weight = np.where(np.isclose(y, 0) | np.isclose(y, height), 0.5, 1.0) / 16
        return 2 * np.sum(weight * r.acoustic_pressure[at] * np.cos(np.pi * y / height))
    incident = (mode(0.0) + out * 4 / np.pi) / 2                           # 4/pi: the part of the mode in the drive of +1 and -1
    return 20 * np.log10(abs(incident / mode(2 * GAP)))


def closed(filling):
    board = AcousticSheet(surface_mass_density=MASS)
    return AcousticStack(layers=[board, AcousticLayer(thickness=GAP, material=filling), board], **AIR)


def main():
    print("transmission loss (dB)     at 45 degrees          diffuse field to 78 degrees")
    print("frequency  cavity    closed form   on a mesh      closed form")
    for frequency in (100.0, 200.0, 500.0):
        for name, filling in (("empty", None), ("wool", WOOL)):
            wall = closed(filling)
            print(f"{frequency:6.0f} Hz  {name:8s}{wall.transmission_loss(frequency=frequency, incidence_angle=ANGLE):10.2f}  {on_a_mesh(frequency, filling):10.2f}"
                  f"      {wall.diffuse_transmission_loss(frequency=frequency, incidence_angle_limit=np.radians(78.0)):10.2f}")


if __name__ == "__main__":
    main()
