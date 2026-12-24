# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The fields of a ThermalLineContactResult against the equations, by second-order differences on the returned arrays; no code of the solver is used."""
import math

import numpy as np


def density(p, rise, heat):
    """Dowson and Higginson, with the expansion where the oil has it."""
    rho = heat.mass_density * (5.9e8 + 1.34 * p) / (5.9e8 + p)
    return rho * (1 - heat.isobaric_expansion_coefficient * rise) if heat.density_follows_temperature else rho


def roelands(p, rise, mu, alpha, heat):
    lift, above = math.log(mu) + 9.67, heat.temperature - 138
    z = alpha * 1.9608e8 / lift
    s = heat.temperature_viscosity_coefficient * above / lift
    return np.exp(lift * (1 + p / 1.9608e8) ** z * ((above + rise) / above) ** -s - 9.67)


def barus(p, rise, mu, alpha, heat):
    return mu * np.exp(alpha * p - heat.temperature_viscosity_coefficient * rise)


class Fields:
    """Everything on columns (x) and layers with both walls added, by the returned temperature, pressure, gap and wall speeds only."""

    def __init__(self, r, heat, law, mu, alpha, speeds):
        c = r.contact
        self.x, self.heat, self.speeds = r.position, heat, speeds
        self.p, self.h = np.interp(self.x, c.position, c.pressure), np.interp(self.x, c.position, c.gap)
        self.s = np.concatenate([[0.0], r.layer_position, [1.0]])
        self.t = np.column_stack([r.wall_temperature_rise[0], r.temperature_rise, r.wall_temperature_rise[1]])
        pressure = self.p[:, None]
        self.eta, self.rho = law(pressure, self.t, mu, alpha, heat), density(pressure, self.t, heat)
        self.px = np.gradient(self.p, self.x)
        z = self.s[None, :] * self.h[:, None]
        ds = np.diff(self.s)[None, :] * self.h[:, None]

        def up(f):                                                                                 # integral from the lower wall
            return np.concatenate([np.zeros((len(z), 1)), np.cumsum(0.5 * (f[:, 1:] + f[:, :-1]) * ds, axis=1)], axis=1)
        one, two = up(1 / self.eta), up(z / self.eta)
        stress = (speeds[1] - speeds[0] - self.px * two[:, -1]) / one[:, -1]
        self.rate = (stress[:, None] + self.px[:, None] * z) / self.eta
        self.u = speeds[0] + stress[:, None] * one + self.px[:, None] * two
        self.stream = up(self.rho * self.u)
        self.across = lambda f: np.trapezoid(f, self.s, axis=1) * self.h

    def heat_terms(self):
        """The terms of the oil's energy equation, W/m^3: (carried, conducted, sheared, compressed); the first equals the sum of the others."""
        heat, h = self.heat, self.h[:, None]
        along = lambda f: np.gradient(f, self.x, axis=0)
        layer = lambda f: np.gradient(f, self.s, axis=1)
        carried = heat.specific_heat_capacity / h * (self.rho * self.u * h * along(self.t) - along(self.stream) * layer(self.t))
        s, t = self.s, self.t
        left, right = np.diff(s)[:-1], np.diff(s)[1:]
        bend = np.zeros_like(t)
        bend[:, 1:-1] = 2 * ((t[:, 2:] - t[:, 1:-1]) / right - (t[:, 1:-1] - t[:, :-2]) / left) / (left + right)
        squeezed = heat.isobaric_expansion_coefficient * (heat.temperature + t) * self.u * self.px[:, None]
        return carried, heat.thermal_conductivity * bend / h**2, self.eta * self.rate**2, squeezed

    def balance(self, bodies, start=1):
        """(made, lost) in W/m from the column ``start`` to the outlet: shear and compression, against the heat into both walls and out with the oil.

        The first column is left out: the pressure slope there is one-sided on the coarsest cell. What a wall took up is found from its returned rise by
        inverting Abel's equation of the moving half-space, not from the slope of the oil's temperature: from layer means that slope is of first order only.
        """
        made = sum(np.trapezoid(self.across(q)[start:], self.x[start:]) for q in self.heat_terms()[2:])
        carried = self.heat.specific_heat_capacity * self.across(self.rho * self.u * self.t)
        walls = 0.0
        for rise, body, speed in zip((self.t[:, 0], self.t[:, -1]), bodies, self.speeds):
            taken = [self._taken(i, rise, body, speed) for i in (start, len(self.x) - 1)]
            walls += taken[1] - taken[0]
        return made, walls + carried[-1] - carried[start]

    def _taken(self, i, rise, body, speed):
        """Heat a half-space has taken up between the inlet and the column ``i``; its rise is linear between the columns."""
        x, t = self.x[:i + 1], rise[:i + 1]
        a, b, slope = x[-1] - x[:-1], x[-1] - x[1:], np.diff(t) / np.diff(x)
        root = 2 * (np.sqrt(a) - np.sqrt(b))
        whole = np.sum(t[:-1] * root + slope * (a * root - 2 / 3 * (a**1.5 - b**1.5)))
        return math.sqrt(body.thermal_conductivity * body.mass_density * body.specific_heat_capacity * speed / math.pi) * whole
