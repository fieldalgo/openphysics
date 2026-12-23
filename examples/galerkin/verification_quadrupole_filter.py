# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tip of the first stability region of a quadrupole mass filter.

Ions of 40 u fly between four rods that carry +-(U - V cos(2 pi f t)), 4 MHz, inscribed radius 2.42 mm. Published: S. U. A. H. Syed et al.,
J. Am. Soc. Mass Spectrom. 24 (2013) 1493: the first stability region ends at a = 0.23699, q = 0.70600, with a = 8 e U/(m r^2 w^2) and q = 4 e V/(m r^2 w^2).

Two ions over one period of the field give the 2 x 2 map of position and velocity in each direction. A direction is stable while the trace of its map
lies between -2 and 2; at the tip x stands at -2 and y at 2. The field is that of ideal (hyperbolic) rods, without ends.

    python examples/galerkin/verification_quadrupole_filter.py [--quick | --smoke]
"""
import numpy as np
from scipy.optimize import brentq, fsolve

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.particle_tracing import trace_charged_particles_3d
from verification_common import run

TITLE = "Stability of a quadrupole mass filter"
REFERENCE = {"a at the tip": (0.23699, ""), "q at the tip": (0.70600, "")}
LADDER = (50, 100, 200)                     # steps per period of the field
CI_LADDER = LADDER[:2]
RADIUS, FREQUENCY, CHARGE, MASS = 2.42e-3, 4e6, 1.602176634e-19, 40*1.66053906660e-27
SLOPE = 0.2/0.7                             # a/q on the scan line


def channel():
    box = box_mesh(2*RADIUS, 2*RADIUS, 2*RADIUS, 4, 4, 4)
    return Mesh3D(box.nodes - RADIUS, box.tets, tagged_faces=box.tagged_faces)


def trace(a, q, position, velocity, periods, steps):
    w = 2*np.pi*FREQUENCY
    scale = MASS*w**2/(4*CHARGE)            # 2 U/r^2 = scale a, 2 V/r^2 = scale 2 q

    def field(points, time):
        strength = scale*(a - 2*q*np.cos(w*time))
        return np.column_stack([-strength*points[:, 0], strength*points[:, 1], np.zeros(len(points))])
    return trace_charged_particles_3d(channel(), position=position, initial_velocity=velocity, particle_charge=CHARGE, particle_mass=MASS,
                                      time=np.linspace(0, periods/FREQUENCY, periods + 1), electric_field=field, steps_per_interval=steps)


def map_traces(a, q, steps):
    """Traces of the maps of x and y over one period."""
    d = 1e-3*RADIUS
    v = d*np.pi*FREQUENCY
    path = trace(a, q, [[d, d, 0], [0, 0, 0]], [[0, 0, 0], [v, v, 0]], 1, steps)
    return path.position[-1, 0, :2]/d + path.velocity[-1, 1, :2]/v


def solve(steps):
    q, a = fsolve(lambda p: map_traces(p[1], p[0], steps) - [-2, 2], [0.7, 0.23], xtol=1e-9)
    ends = [brentq(lambda q: map_traces(SLOPE*q, q, steps)[axis] - limit, *bracket, xtol=1e-8)
            for axis, limit, bracket in ((1, 2, (0.5, 0.65)), (0, -2, (0.68, 0.8)))]
    start = np.zeros((100, 3))
    start[:, :2] = np.random.default_rng(0).uniform(-0.1*RADIUS, 0.1*RADIUS, (100, 2))
    left = {q: int(np.count_nonzero(trace(SLOPE*q, q, start, np.zeros((100, 3)), 40, steps).status == "completed")) for q in (0.5, 0.66, 0.8)}
    return {"a at the tip": float(a), "q at the tip": float(q), "scan line, lower end": float(ends[0]), "scan line, upper end": float(ends[1]),
            **{f"ions left of 100 at q = {q}": n for q, n in left.items()}}


if __name__ == '__main__':
    run(globals())
