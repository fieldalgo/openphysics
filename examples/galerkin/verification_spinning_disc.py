# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Critical speed of a spinning disc clamped at its centre.

A steel disc (E = 203 GPa, nu = 0.3, 7850 kg/m^3), 24 in across and 0.12 in thick, is clamped on a hub of 6 in and spins in its plane. A load that stands still
in space passes the disc backwards. It excites the mode with two nodal diameters when that mode has twice the speed as its frequency in the
rotating frame. Published: D. S. Dugdale (1966), 2650 rpm, as quoted by the Ansys Verification Manual 2026 R1, VM301.

This is not a speed of ``critical_speeds_3d``, where the rotating-frame frequency is zero.

    python examples/galerkin/verification_spinning_disc.py [--quick | --smoke]
"""
import numpy as np

from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import solve_rotating_modes_3d
from verification_common import extruded, run

TITLE = "Critical speed of a spinning disc"
REFERENCE = {"critical speed": (2650.0, "rpm")}
LADDER = ((4, 24), (8, 48), (16, 96))       # cells along the radius and around
CI_LADDER = LADDER[:2]
INCH, RPM, WAVES = 0.0254, 2*np.pi/60, 2
HUB, RIM, THICK = 3*INCH, 12*INCH, 0.12*INCH
STEEL = dict(youngs_modulus=203e9, poisson_ratio=0.3, mass_density=7850.0)


def disc(radial, around):
    """The ring between hub and rim, one quadratic tetrahedron thick; the diagonals alternate."""
    r, angle = np.linspace(HUB, RIM, radial + 1), 2*np.pi*np.arange(around)/around
    nodes = np.stack([np.outer(r, np.cos(angle)), np.outer(r, np.sin(angle))], axis=-1).reshape(-1, 2)
    i, j = (v.ravel() for v in np.meshgrid(np.arange(radial), np.arange(around), indexing='ij'))
    at = lambda i, j: i*around + j % around
    quad = np.column_stack([at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)])
    flip = (i + j) % 2 == 1
    quad[flip] = np.roll(quad[flip], 1, axis=1)
    space, tets, _ = extruded(nodes, np.vstack([quad[:, [0, 1, 2]], quad[:, [0, 2, 3]]]), np.array([-THICK/2, THICK/2]))
    return QuadraticMesh3D.from_mesh(Mesh3D(space, tets))


def frequency(mesh, held, speed):
    """Rotating-frame frequency (Hz) of the lowest bending mode with two nodal diameters."""
    result = solve_rotating_modes_3d(mesh, prescribed_displacement=held, angular_velocity=speed, rotation_axis=(0.0, 0.0, 1.0),
                                     position=(0.0, 0.0, 0.0), mode_count=6, **STEEL)
    x = mesh.nodes
    rim = np.flatnonzero((np.hypot(x[:, 0], x[:, 1]) > RIM*(1 - 1e-9)) & (x[:, 2] > THICK/2*(1 - 1e-9)))
    angle = np.arctan2(x[rim, 1], x[rim, 0])
    for value, shape in zip(result.frequency, result.mass_normalized_displacement[:, rim, 2]):
        waves = [np.abs(np.exp(1j*k*angle) @ shape) + np.abs(np.exp(-1j*k*angle) @ shape) for k in range(6)]
        if int(np.argmax(waves)) == WAVES:
            return float(value)
    raise RuntimeError("the mode with two nodal diameters is not among the lowest six")


def solve(level):
    mesh = disc(*level)
    held = {(int(i), axis): 0.0 for i in np.flatnonzero(np.hypot(*mesh.nodes[:, :2].T) < HUB*(1 + 1e-9)) for axis in range(3)}
    # f^2 = f0^2 + B W^2 holds nearly: the crossing from two speeds, then a solution at the crossing itself
    rest, speed = frequency(mesh, held, 0.0), 2650*RPM
    for _ in range(2):
        stiffening = ((2*np.pi*frequency(mesh, held, speed))**2 - (2*np.pi*rest)**2)/speed**2
        speed = 2*np.pi*rest/np.sqrt(WAVES**2 - stiffening)
    return {"critical speed": float(speed/RPM), "frequency at rest": rest, "stiffening coefficient": float(stiffening)}


if __name__ == '__main__':
    run(globals())
