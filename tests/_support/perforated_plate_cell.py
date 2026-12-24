"""One hole of a perforated plate in a round cell of gas, solved in full: the friction and the mass of its ends.

phi Z = Z_hole(h) + R_end - i omega rho m_end, exp(-i omega t); Z_hole is the exact impedance of a length h of a long tube.
x = d sqrt(omega rho / (4 eta)); beta = R_end / Rs with Rs = sqrt(2 eta omega rho) / 2, both ends together."""
from dataclasses import dataclass
import warnings

import numpy as np
from scipy.special import jv

from galerkin.mesh import Mesh
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics, solve_thermoviscous_acoustics
from thermoviscous_meshes import grid_mesh
from thermoviscous_reference import Air


def halved(x):
    return np.sort(np.concatenate([x, (x[1:] + x[:-1]) / 2]))


def away(length, first, growth, largest):
    """Points from 0 to ``length``, the first cell ``first`` long, growing by at most ``growth`` up to ``largest``."""
    cells = [first]
    while sum(cells) < length * (1 - 1e-12):
        cells.append(min(cells[-1] * growth, largest))
    points = np.concatenate([[0.0], np.cumsum(cells)])
    return points * length / points[-1] if len(cells) > 1 else np.linspace(0, length, 3)


@dataclass
class Cell:
    x: float
    thickness: float = 1.0                       # h / d
    open_share: float = 0.01
    rounding: float = 0.0                        # radius of the edges / d
    column: float = 1.0                          # length of the gas columns over its registered value
    refinements: int = 0
    first: float = 1 / 6                         # cell at the edge over min(delta_v, d / 2)
    adiabatic: bool = False
    layer: bool = False                          # the Helmholtz equation with the boundary-layer wall condition

    def __post_init__(self):
        air = Air()
        nu = air.eta / air.rho
        cell = 0.5 / np.sqrt(self.open_share)                                # radius over d
        side = max(2 * cell, 3.0) * self.column
        whole = self.thickness + 2 * side
        self.d = d = max(1e-4, 4 * nu * self.x ** 2 * whole / (0.095 * air.c))
        self.air = air.at(frequency=4 * nu * self.x ** 2 / d ** 2 / (2 * np.pi))
        self.a, self.h, self.b, self.side = d / 2, self.thickness * d, cell * d, side * d
        first = self.first * min(self.air.delta_v, self.a)
        if self.layer:
            first = d / 40
        inner = self.a - away(self.a, first, 1.35, d / 12)[::-1]
        outer = self.a + away(self.b - self.a, first, 1.35, self.b / 8)[1:]
        half = away(self.h / 2, first, 1.35, d / 8)
        hole = np.concatenate([half - self.h / 2, self.h / 2 - half[::-1][1:]])
        gas = self.h / 2 + away(self.side, first, 1.35, self.b / 6)[1:]
        r, z = np.concatenate([inner, outer]), np.concatenate([-gas[::-1], hole, gas])
        for _ in range(self.refinements):
            r, z = halved(r), halved(z)
        middle = lambda v: (v[1:] + v[:-1]) / 2
        keep = (middle(r)[:, None] < self.a) | (np.abs(middle(z))[None, :] > self.h / 2)
        mesh = grid_mesh(r, z, keep)
        if self.rounding:
            mesh = Mesh(self._rounded(mesh.nodes), mesh.triangles, {}, mesh.boundary_edges)
        self.mesh = mesh

    def _rounded(self, nodes):
        """The nodes with both edges of the plate rounded: the walls within ``e`` of an edge move onto its arc, the gas
        around it follows, by the angle about the edge."""
        e, out = self.rounding * self.d, nodes.copy()
        for side in (1, -1):
            at = np.column_stack([nodes[:, 0] - self.a, side * nodes[:, 1] - self.h / 2])
            far = np.hypot(*at.T)
            near = far < e
            angle = np.arctan2(at[near, 1], at[near, 0])
            angle = np.where(angle < -1e-9, angle + 2 * np.pi, np.maximum(angle, 0.0))     # 0 on the face, 3 pi / 2 in the hole
            share, turn = angle / (1.5 * np.pi), far[near] / e * np.pi / 4
            centre = np.array([e, -e])
            on = lambda t: centre + e * np.column_stack([np.cos(t), np.sin(t)])
            face = on(0.75 * np.pi - turn) - np.column_stack([far[near], 0 * turn])
            wall = on(0.75 * np.pi + turn) - np.column_stack([0 * turn, -far[near]])
            move = (1 - share)[:, None] * face + share[:, None] * wall
            out[near] += move * [1, side]
        return out

    def solve(self):
        air = self.air
        plate = {"adiabatic_walls": ("inner",)} if self.adiabatic else {}
        solver = solve_boundary_layer_acoustics if self.layer else solve_thermoviscous_acoustics
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            r = solver(self.mesh, **air.arguments(self.layer), coordinate_system="axisymmetric", slip_walls=("right",),
                       prescribed_acoustic_pressure={"bottom": 1.0, "top": -1.0}, **plate)
        self.messages, self.result = [str(w.message) for w in caught], r
        area, zc, turn = np.pi * self.b ** 2, air.rho * air.c, air.omega / air.c * self.side
        into, out = -r.acoustic_volume_velocity["bottom"] / area, r.acoustic_volume_velocity["top"] / area
        ahead = lambda p, v, s: (p * np.cos(turn) + s * 1j * zc * v * np.sin(turn), v * np.cos(turn) + s * 1j * p / zc * np.sin(turn))
        (p1, v1), (p2, v2) = ahead(1.0, into, 1), ahead(-1.0, out, -1)
        self.impedance = 2 * (p1 - p2) / (v1 + v2)
        b = np.sqrt(1j * air.omega * air.rho / air.eta) * self.a
        self.hole = -1j * air.omega * air.rho * self.h / (1 - 2 * jv(1, b) / (b * jv(0, b)))
        ends = self.open_share * self.impedance - self.hole
        self.end_resistance = ends.real
        self.end_mass = -ends.imag / (air.omega * air.rho * self.d)          # over d
        self.beta = ends.real / (0.5 * np.sqrt(2 * air.eta * air.omega * air.rho))
        self.steady = ends.real * self.d / air.eta                           # 6 pi for slow flow through one hole
        self.balance = (r.viscous_dissipation + r.thermal_dissipation) / r.acoustic_input_power - 1
        self.thermal = r.thermal_dissipation / r.viscous_dissipation
        return self
