# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heat of a lubricated line contact, for galerkin.elastohydrodynamic: viscosity and density of the warm oil, its temperature on layers across the
film with both walls, and the film and the heat in turn. docs/packages/galerkin/thermal_elastohydrodynamic.md has the equations and the checks."""
from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse.linalg import LinearOperator, gmres, splu

ROELANDS_ZERO = 138.0                                                     # K, where Roelands' law ends
MIXED, NEWTON_TURNS, FACTOR_TURNS = 6, 12, 6
THINNED_TURNS, SLOPE_TURNS, STRIDE = 60, 8, 3.0                                                        # of the film and its factors, where the oil thins
KEPT = 10                                                                 # turns the next step is mixed from


class WarmOil:
    """Viscosity (Pa s) and density of pressures (Pa) and temperature rises (K)."""

    def __init__(self, cold, heat, thinning=None):
        self.cold, self.heat, self.thinning = cold, heat, thinning                  # an _Oil in units of 1 Pa, an OilHeat, a CarreauThinning
        self.gamma = float(heat.temperature_viscosity_coefficient)
        self.beta = float(heat.isobaric_expansion_coefficient)
        if self.cold.z is not None:
            self.high = math.log(self.cold.mu) + 9.67
            self.power = self.gamma * (heat.temperature - ROELANDS_ZERO) / self.high

    def viscosity(self, p, rise):
        """(viscosity, -d ln(viscosity)/dT)."""
        log_cold = self.cold.log_viscosity(p, 1.0)[0]
        if self.cold.z is None:
            return self.cold.mu * np.exp(log_cold - self.gamma * rise), np.full(np.broadcast(p, rise).shape, self.gamma)
        above = self.heat.temperature - ROELANDS_ZERO
        scale = np.maximum(1 + rise / above, 1e-6) ** -self.power                                  # of ln(mu) + 9.67
        whole = (log_cold + self.high) * scale
        return self.cold.mu * np.exp(whole - self.high), whole * self.power / (above + rise)

    def density(self, p, rise):
        rho = self.heat.mass_density * self.cold.density(p)[0]
        return rho * (1 - self.beta * rise) if self.heat.density_follows_temperature else rho + 0 * rise


# -- across the film -----------------------------------------------------------------------------------------------

def layers(count):
    """Faces of the layers from 0 to 1, thinner at both walls."""
    s = np.linspace(-1, 1, count + 1)
    return 0.5 * (1 + np.tanh(1.5 * s) / np.tanh(1.5))


def layer_flows(eta, rho, h, faces, lower, upper):
    """For columns of layers: (mass flow of the walls' motion in each layer, that of a unit pressure gradient, resistance int dz/eta, int z dz/eta)."""
    dz = np.diff(faces)[None, :] * h[:, None]
    centre = 0.5 * (faces[1:] + faces[:-1])[None, :] * h[:, None]
    zero = np.zeros((len(h), 1))
    first = np.concatenate([zero, np.cumsum(dz / eta, axis=1)], axis=1)
    second = np.concatenate([zero, np.cumsum(centre * dz / eta, axis=1)], axis=1)
    share = first / first[:, -1:]
    drawn, pressed = lower + (upper - lower) * share, second - second[:, -1:] * share
    # inside a layer the velocity is a parabola: the mean of its ends less gradient dz^2/(12 eta)
    middle = lambda f: 0.5 * (f[:, 1:] + f[:, :-1])
    return rho * dz * middle(drawn), rho * dz * (middle(pressed) - dz**2 / (12 * eta)), first[:, -1], second[:, -1]


def thinned(eta, gradient, h, faces, slip, thinning):
    """(stress, eta of the thinned oil, d ln(that)/d ln(eta) at a fixed shear rate) in the layers of columns whose low-shear viscosity is ``eta``, under a
    pressure ``gradient`` and between walls whose speeds differ by ``slip``: the stress is a straight line over the height, and its level the one root of a
    function that only rises, found by Newton's method between bounds."""
    limit, power = thinning.critical_shear_stress, 0.5 * (1 / thinning.exponent - 1)
    dz = np.diff(faces)[None, :] * h[:, None]
    part = gradient[:, None] * 0.5 * (faces[1:] + faces[:-1])[None, :] * h[:, None]                 # of the stress, by the pressure
    ease = dz / eta
    level = (slip - np.sum(ease * part, axis=1)) / ease.sum(axis=1)                                # of the oil that does not thin
    reach = abs(slip) / ease.sum(axis=1)
    low, high = -part.max(axis=1) - reach, -part.min(axis=1) + reach
    # without a gradient a thinned oil needs less stress than that; a power law gives the first guess
    level = np.clip(np.where(np.abs(level) > limit, np.sign(level) * limit * (np.abs(level) / limit) ** thinning.exponent, level), low, high)
    for _ in range(200):
        stress = level[:, None] + part
        square = (stress / limit) ** 2
        eased = ease * (1 + square) ** power
        off = np.sum(eased * stress, axis=1) - slip
        low, high = np.where(off < 0, level, low), np.where(off < 0, high, level)
        new = level - off / np.sum(eased * (1 + 2 * power * square / (1 + square)), axis=1)
        near = np.abs(new - level) <= 1e-9 * np.maximum(np.abs(level), np.abs(part).max(axis=1))        # the error falls as the square of the step
        level = np.where(near | ((new > low) & (new < high)), new, 0.5 * (low + high))
        if np.all(near):
            break
    else:                                                                                          # the step fails, as where the matrix is not finite
        level = np.where(near, level, np.nan)
    stress = level[:, None] + part
    square = (stress / limit) ** 2
    return stress, eta * (1 + square) ** -power, 1 / (1 + 2 * power * square / (1 + square))


def wall_matrix(x, edges, body, speed):
    """Rises of a wall at ``x`` by unit heat fluxes on the cells between ``edges``: a half-space that moves with ``speed`` under them."""
    root = lambda s: np.sqrt(np.maximum(s, 0.0))
    towards = x[:, None] - edges[None, :] if speed > 0 else edges[None, :] - x[:, None]
    parts = root(towards[:, :-1]) - root(towards[:, 1:])
    return 2 / math.sqrt(math.pi * body.thermal_conductivity * body.mass_density * body.specific_heat_capacity * abs(speed)) * np.abs(parts)


class Heat:
    """The temperature of the film between the inlet and the outlet, on the columns of the contact's nodes; SI."""

    def __init__(self, x, last, oil, bodies, speeds, faces):
        self.last, self.oil, self.speeds, self.faces = last, oil, speeds, faces
        self.strength = 1.0                                                     # share of the heat, on the way to the answer
        self.x = x[:last + 1]
        self.edges = np.concatenate([[x[0]], 0.5 * (self.x[1:] + self.x[:-1]), [self.x[-1]]])
        self.walls = [wall_matrix(self.x, self.edges, b, u) for b, u in zip(bodies, speeds)]

    def fields(self, p, h, rise):
        """Viscosity, its slope, and the shear stress and rate in every layer of the columns."""
        d = np.gradient(p, self.x)
        eta, slope = self.oil.viscosity(p[:, None], rise)
        if self.oil.thinning is not None:
            _, eta, felt = thinned(eta, d, h, self.faces, self.speeds[1] - self.speeds[0], self.oil.thinning)
            slope = slope * felt
        _, _, first, second = layer_flows(eta, np.ones_like(eta), h, self.faces, *self.speeds)
        stress = (self.speeds[1] - self.speeds[0] - d * second) / first
        centre = 0.5 * (self.faces[1:] + self.faces[:-1])[None, :] * h[:, None]
        return eta, slope, d, stress, (stress[:, None] + d[:, None] * centre) / eta

    def thin(self, eta, d, h):
        """The viscosity ``eta`` of the layers as the shear leaves it."""
        return eta if self.oil.thinning is None else thinned(eta, d, h, self.faces, self.speeds[1] - self.speeds[0], self.oil.thinning)[1]

    def carried(self, p, h, rise, total):
        """Mass flow through the layers of the faces between the columns, and of the first and the last edge; every face carries ``total``."""
        middle = lambda f: np.concatenate([f[:1], 0.5 * (f[1:] + f[:-1]), f[-1:]])
        pm, hm, tm = middle(p), middle(h), middle(rise)
        eta, rho = self.oil.viscosity(pm[:, None], tm)[0], self.oil.density(pm[:, None], tm)
        d = np.diff(p) / np.diff(self.x)
        d = np.concatenate([d[:1], d, d[-1:]])
        drawn, pressed, _, _ = layer_flows(self.thin(eta, d, hm), rho, hm, self.faces, *self.speeds)
        flow = drawn + d[:, None] * pressed
        return flow + (total - flow.sum(axis=1))[:, None] * np.diff(self.faces)[None, :]

    def system(self, p, h, rise, total):
        """The linear equations of the rises in the layers: viscosity and velocity those of ``rise``, the shear heat linear in the rise."""
        oil, heat, (n, m) = self.oil, self.oil.heat, rise.shape
        eta, slope, d, stress, rate = self.fields(p, h, rise)
        dz, width = np.diff(self.faces)[None, :] * h[:, None], np.diff(self.edges)[:, None]
        k, c = heat.thermal_conductivity, heat.specific_heat_capacity
        along = self.carried(p, h, rise, total)                                                    # (n + 1, m)
        across = np.concatenate([np.zeros((n, 1)), np.cumsum(along[:-1] - along[1:], axis=1)], axis=1)    # up, through the faces of the layers
        shear = self.strength * eta * rate**2 * dz * width
        flow_here = 0.5 * (along[1:] + along[:-1]) / oil.density(p[:, None], rise)
        squeezed = self.strength * oil.beta * flow_here * d[:, None] * width                                       # times the absolute temperature
        node = np.arange(n * m).reshape(n, m)
        rows, columns, values = [], [], []

        def put(i, j, v):
            rows.append(i.ravel()), columns.append(j.ravel()), values.append(np.broadcast_to(v, i.shape).ravel())
        right = shear * (1 + slope * rise) + squeezed * heat.temperature
        put(node, node, shear * slope - squeezed)
        out, into = np.maximum(c * along, 0.0), np.maximum(-c * along, 0.0)                         # rise 0 enters at both ends
        put(node, node, out[1:] + into[:-1])
        put(node[1:], node[:-1], -out[1:-1])
        put(node[:-1], node[1:], -into[1:-1])
        # between two layers, conduction and flow by the exponential scheme
        lead = k * width / (0.5 * (dz[:, 1:] + dz[:, :-1]))
        push = c * across[:, 1:-1] / lead
        low = np.where(np.abs(push) < 1e-6, 1 - 0.5 * push, push / np.expm1(np.where(np.abs(push) < 1e-6, 1.0, np.clip(push, -600, 600))))
        up, down = lead * (low + push), lead * low                                                 # flux up = up T_below - down T_above
        put(node[:, :-1], node[:, :-1], up)
        put(node[:, :-1], node[:, 1:], -down)
        put(node[:, 1:], node[:, 1:], down)
        put(node[:, 1:], node[:, :-1], -up)
        touch = [k * width[:, 0] / (0.5 * dz[:, j]) for j in (0, -1)]                                # W/(m K) of a column to a wall
        for j, g in zip((0, -1), touch):
            put(node[:, j], node[:, j], g)
        matrix = sparse.csc_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))), shape=(n * m, n * m))
        return SimpleNamespace(matrix=matrix, right=right, touch=touch, width=width[:, 0], shear=shear, slope=slope, squeezed=squeezed,
                               ends=(into[0], out[-1]), shape=(n, m))

    def _warmed(self, system, factors, wall, base):
        """(rises of the film, of the walls) that rises ``wall`` of the walls make, added to the film ``base``."""
        n, m = system.shape
        source = np.zeros((n, m))
        source[:, 0] += system.touch[0] * wall[:n]
        source[:, -1] += system.touch[1] * wall[n:]
        film = factors.solve(source.ravel()).reshape(n, m) + base
        return film, self._heated(system, film, wall)

    def _heated(self, system, film, wall):
        n = len(film)
        return np.concatenate([a @ q for a, q in zip(self.walls, self._fluxes(system, film, (wall[:n], wall[n:])))])

    def _fluxes(self, system, film, walls):
        return [g * (film[:, j] - w) / system.width for j, g, w in zip((0, -1), system.touch, walls)]

    def _coupled(self, system, factors, right, extra, start, accuracy):
        """(film, walls) of the linear system with the walls: A film - C walls = right, walls - heated(film, walls) = extra."""
        n, m = system.shape
        plain = factors.solve(right.ravel()).reshape(n, m)
        ready = self._warmed(system, factors, np.zeros(2 * n), plain)[1] + extra
        operator = LinearOperator((2 * n, 2 * n), lambda t: t - self._warmed(system, factors, t, 0.0)[1])
        wall = gmres(operator, ready, x0=start, rtol=accuracy, atol=0.0, restart=80, maxiter=5)[0]
        return self._warmed(system, factors, wall, plain)[0], wall

    def turn(self, p, h, rise, wall, total):
        """(rise, wall rises, balance, system, factors) of one linear step from ``rise``: viscosity and velocity as they are, the shear heat linear in the
        rise. None where that step has no finite answer: the oil is far too warm."""
        system, absolute = self.system(p, h, rise, total), self.oil.heat.temperature
        if not (np.all(np.isfinite(system.matrix.data)) and np.all(np.isfinite(system.right))):    # SuperLU may crash the process on them
            return None
        try:
            factors = splu(system.matrix)
        except RuntimeError:                                                                       # singular
            return None
        film, wall = self._coupled(system, factors, system.right, 0.0, wall, 1e-12)
        if not (np.all(np.isfinite(film)) and np.all(np.isfinite(wall))):
            return None
        n = len(film)
        shear = float(np.sum(system.shear * (1 + system.slope * (rise - film))))
        gone = [float(q @ system.width) for q in self._fluxes(system, film, (wall[:n], wall[n:]))]
        balance = {"shear": shear, "made": shear + float(np.sum(system.squeezed * (absolute + film))), "lower": gone[0], "upper": gone[1],
                   "carried": float(np.sum(system.ends[1] * film[-1]) + np.sum(system.ends[0] * film[0]))}
        return film, wall, balance, system, factors

    def nearly(self, p, h, rise, total, film, wall, factors, system):
        """The change of ``film``, the answer of ``turn``, for slightly other fields, with the factors of that turn."""
        there = self.system(p, h, rise, total)
        n = len(film)
        left = there.right.copy()
        left[:, 0] += there.touch[0] * wall[:n]
        left[:, -1] += there.touch[1] * wall[n:]
        left = left - (there.matrix @ film.ravel()).reshape(film.shape)
        return self._coupled(system, factors, left, self._heated(there, film, wall) - wall, None, 1e-3)[0]

    def factors(self, p, h, rise):
        """(eased, swept): how much more a pressure gradient moves through the cells between the columns, and the walls through the columns, by the heat
        and the thinning."""
        middle = lambda f: 0.5 * (f[1:] + f[:-1])
        none = np.zeros_like(rise)

        def flows(p, h, rise, part, d=None):
            eta = self.oil.viscosity(p[:, None], rise)[0]
            eta = eta if d is None else self.thin(eta, d, h)
            return layer_flows(eta, self.oil.density(p[:, None], rise), h, self.faces, *self.speeds)[part].sum(axis=1)
        eased = flows(middle(p), middle(h), middle(rise), 1, np.diff(p) / np.diff(self.x)) / flows(middle(p), middle(h), middle(none), 1)
        return eased, flows(p, h, rise, 0, np.gradient(p, self.x)) / flows(p, h, none, 0)


# -- the film and the heat in turn ---------------------------------------------------------------------------------

def outlet(p):
    return int(np.flatnonzero(p > 0)[-1]) + 1


class Pair:
    """The film and the heat on fixed nodes: ``step(rise)`` finds the film of an oil that is that warm, and the rise that this film makes."""

    def __init__(self, line, contact, p, h0, oil, bodies, speeds, faces, strength):
        self.strength = strength
        self.line, self.contact, self.p, self.h0, self.oil, self.bodies, self.speeds, self.faces = line, contact, p, h0, oil, bodies, speeds, faces
        self.x, self.heats, self.wall, self.turns = contact.x * line.c, {}, None, 0

    def heat(self, last):
        if last not in self.heats:
            self.heats = {**dict(list(self.heats.items())[-3:]), last: Heat(self.x, last, self.oil, self.bodies, self.speeds, self.faces)}
            self.heats[last].strength = self.strength
        return self.heats[last]

    def scaled(self, p, h0):
        last = outlet(p)
        film, flow = self.contact.flow(p, h0, 1.0, self.line.drag)
        total = float(flow[last - 1]) * self.oil.heat.mass_density * self.line.speed * self.line.thickness
        return last, p[:last + 1] * self.line.unit, film[:last + 1] * self.line.thickness, total

    def step(self, rise):
        """The rise made by the film of ``rise``, or None where Newton's method does not find that film."""
        contact, old = self.contact, (self.contact.eased, self.contact.swept)
        p, h0 = self.p, self.h0
        thinning = self.oil.thinning
        for _ in range(FACTOR_TURNS if thinning is None else THINNED_TURNS):                       # the factors hang on the film a little
            last, pressure, gap, _ = self.scaled(p, h0)
            eased, swept = np.ones(contact.n - 1), np.ones(contact.n)
            eased[:last], swept[:last + 1] = self.heat(last).factors(pressure, gap, rise[:last + 1])
            swept[last + 1:] = swept[last]
            moved = max(float(np.max(np.abs(eased / contact.eased - 1))), float(np.max(np.abs(swept / contact.swept - 1))))
            if thinning is not None and np.all(eased > 0) and np.all(swept > 0):                    # right at once for a power law under a gradient alone
                eased, swept = (a * np.clip((b / a) ** thinning.exponent, 1 / STRIDE, STRIDE) for a, b in (
                    (contact.eased, eased), (contact.swept, swept)))
            contact.eased, contact.swept = eased, swept
            state = contact.solve(p, h0, 1.0, self.line.drag) if np.all(eased > 0) and np.all(swept > 0) else None
            if state is None:
                contact.eased, contact.swept = old
                return None
            p, h0 = state[:2]
            if moved < (1e-12 if thinning is None else 1e-11):
                break
        self.moved = moved
        last, pressure, gap, total = self.scaled(p, h0)
        wall = self.wall if self.wall is not None and len(self.wall) == 2 * last + 2 else np.zeros(2 * last + 2)
        new = np.empty_like(rise)
        made = self.heat(last).turn(pressure, gap, rise[:last + 1], wall, total)
        if made is None:
            contact.eased, contact.swept = old
            return None
        new[:last + 1], wall, balance, system, factors = made
        new[last + 1:] = new[last]
        self.turns += 1
        self.p, self.h0, self.wall, self.balance, self.last = p, h0, wall, balance, (rise, new, last, system, factors)
        return new

    def slopes(self):
        """The derivative of ``step`` at its last call along a change of the rise, as a function: the film by one step of Newton's method with the
        matrix of that call, the heat with its factors. None where the film's matrix is not finite."""
        contact, drag, p, h0 = self.contact, self.line.drag, self.p, self.h0
        rise, new, last, system, factors = self.last
        _, flow, J, by_h0 = contact.flow(p, h0, 1.0, drag, True)
        index = np.arange(1, last)
        block = np.zeros((last, last))
        block[:-1, :-1], block[:-1, -1], block[-1, :-1] = np.diff(J, axis=0)[np.ix_(index - 1, index)], np.diff(by_h0)[index - 1], contact.weight[index]
        if not np.all(np.isfinite(block)):
            return None
        scale = 1 / np.max(np.abs(block), axis=1)
        lu, eased, swept, heat = lu_factor(block * scale[:, None]), contact.eased, contact.swept, self.heat(last)
        film = new[:last + 1]

        def along(change):
            small = 1e-5 * max(1.0, float(np.max(np.abs(rise)))) / float(np.max(np.abs(change)))
            there, q, h, thinning = rise + small * change, p, h0, self.oil.thinning
            pushed, carried = eased, swept
            for _ in range(2 if thinning is None else SLOPE_TURNS):
                _, pressure, gap, _ = self.scaled(q, h)
                before, pushed, carried = (pushed, carried), eased.copy(), swept.copy()
                pushed[:last], carried[:last + 1] = heat.factors(pressure[:last + 1], gap[:last + 1], there[:last + 1])
                carried[last + 1:] = carried[last]
                if thinning is not None:
                    pushed, carried = (a * (b / a) ** thinning.exponent for a, b in zip(before, (pushed, carried)))
                contact.eased, contact.swept = pushed, carried
                balance = np.diff(contact.flow(q, h, 1.0, drag)[1])[index - 1]
                z = lu_solve(lu, -scale * np.append(balance, contact.weight @ q - 0.5 * math.pi))
                q = q.copy()
                q[index] += z[:-1]
                h = h + z[-1]
            moved, flow = contact.flow(q, h, 1.0, drag)
            contact.eased, contact.swept = eased, swept
            total = float(flow[last - 1]) * self.oil.heat.mass_density * self.line.speed * self.line.thickness
            made = np.empty_like(rise)
            made[:last + 1] = heat.nearly(q[:last + 1] * self.line.unit, moved[:last + 1] * self.line.thickness, there[:last + 1], total, film,
                                          self.wall, factors, system) / small
            made[last + 1:] = made[last]
            return made
        return along


def settle(pair, rise, limit, mixed, newton):
    """(rise, settled) where a turn of ``pair`` changes the rise by less than ``limit`` K: Anderson's mixing first, then Newton's method with GMRES."""
    size = lambda f: float(np.max(np.abs(f)))
    tried, gained, best, new = [], [], None, pair.step(rise)
    for turn in range(mixed):
        if new is None:
            return rise, False
        gain = new - rise
        if best is None or size(gain) < best[1]:
            best = rise, size(gain)
        if size(gain) < limit:
            return rise, True
        tried, gained = (tried + [rise.ravel()])[-KEPT:], (gained + [gain.ravel()])[-KEPT:]
        step = gain
        if len(tried) > 2:                                                                         # the mix of the last turns that gains least
            rises, gains = np.diff(np.array(tried), axis=0).T, np.diff(np.array(gained), axis=0).T
            mix = np.linalg.lstsq(gains, gain.ravel(), rcond=1e-10)[0]
            step = (gain.ravel() - gains @ mix - rises @ mix).reshape(rise.shape)
        for _ in range(12):
            new = pair.step(rise + step)
            if new is not None:
                rise = rise + step
                break
            step, tried, gained = 0.5 * step, tried[-1:], gained[-1:]
    if not newton:
        return rise, False
    rise = best[0]
    new = pair.step(rise)
    for _ in range(newton):
        if new is None:
            return rise, False
        gain = new - rise
        if size(gain) < limit:
            return rise, True
        along, n = pair.slopes(), rise.size
        if along is None:
            return rise, False
        towards = lambda v: v - along(v.reshape(rise.shape)).ravel() if np.any(v) else 0 * v
        step = gmres(LinearOperator((n, n), towards), gain.ravel(), rtol=0.03, atol=0.0, restart=120, maxiter=1)[0].reshape(rise.shape)
        for part in (1.0, 0.5, 0.25, 0.1, 0.03):
            there = pair.step(rise + part * step)
            if there is not None and np.linalg.norm(there - rise - part * step) < np.linalg.norm(gain):
                rise, new = rise + part * step, there
                break
        else:
            return rise, False
    return rise, False
