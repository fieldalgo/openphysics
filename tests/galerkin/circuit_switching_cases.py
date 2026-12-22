# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and exact references of the registered diode and switch criteria (shared by the test files).

H: the half solenoid S of circuit_eddy_cases with 10 Ohm behind one diode, 10 V at 50 Hz. F: 2 Ohm and a freewheeling
diode. E: H with a copper core. K: a buck converter whose choke is S. G: a full bridge. X: the primary of S's two
windings is cut and a diode lets the secondary take over. References are exact on every interval between events; the events are
located by root finding.
"""
import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq

import circuit_eddy_cases as c
from galerkin.assembly import assemble_load, assemble_mass, assemble_stiffness
from galerkin.circuit_eddy_current import Capacitor, Diode, FieldBranch, Resistor, Switch, VoltageSource
from galerkin.magnetostatics import solve_magnetostatics

VOLTS, OMEGA, PERIOD, ON, OFF = 10.0, 2*np.pi*50, 0.02, 0.01, 1e7
STEP_COUNTS = (150, 211, 300, 422, 600, 844, 1200)


def sine(t):
    return VOLTS*np.sin(OMEGA*t)


def diode(name, positive, negative, threshold=0.0):
    return Diode(name, positive, negative, resistance=ON, blocking_resistance=OFF, electric_potential=threshold)


# -- H ---------------------------------------------------------------------------------------------------------------

def half_wave(steps, threshold=0.0, *, core=False, nx=64, scheme="bdf2", periods=3):
    return c.solenoid(nx, [VoltageSource("source", "a", "0", electric_potential=sine), diode("d", "a", "b", threshold),
                           Resistor("r", "b", "e", resistance=10.0), FieldBranch("w", "e", "0")],
                      np.linspace(0.0, periods*PERIOD, periods*steps + 1), core=core, scheme=scheme)


def half_wave_exact(t, threshold, inductance, load=10.0):
    """(current, load voltage at the diode, turn-on angle, extinction angle) of H."""
    r = load + ON
    z, phi, tau = np.hypot(r, OMEGA*inductance), np.arctan2(OMEGA*inductance, r), inductance/r
    start = np.arcsin(threshold/VOLTS)

    def current(angle):
        return (VOLTS/z*np.sin(angle - phi) - threshold/r
                - (VOLTS/z*np.sin(start - phi) - threshold/r)*np.exp(-(angle - start)/(OMEGA*tau)))
    end = brentq(current, np.pi - start + 1e-9, 2*np.pi + start - 1e-12, xtol=1e-14)
    angle = np.mod(OMEGA*np.asarray(t), 2*np.pi)
    on = (angle > start) & (angle < end)
    i = np.where(on, current(angle), 0.0)
    return i, np.where(on, VOLTS*np.sin(angle) - threshold - ON*i, 0.0), start, end


# -- F ---------------------------------------------------------------------------------------------------------------

def freewheel(steps, threshold=0.7, periods=3):
    return c.solenoid(64, [VoltageSource("source", "a", "0", electric_potential=sine), diode("d", "a", "b", threshold),
                           diode("f", "0", "b", threshold), Resistor("r", "b", "e", resistance=2.0),
                           FieldBranch("w", "e", "0")], np.linspace(0.0, periods*PERIOD, periods*steps + 1))


def freewheel_exact(t, threshold, inductance, load=2.0):
    """The current of F: the scalar equation L i' = v_b(i, v_s) - R i, solved in closed form while the same diodes
    conduct (one, both or none) with the changes located. Blocking currents (1e-7 of the load's) are left out."""
    # mode: (resistance in series, part of the source seen, constant drop)
    modes = {"d": (ON, 1.0, threshold), "both": (ON/2, 0.5, threshold), "f": (ON, 0.0, threshold)}

    def mode_of(i, v):
        if i <= 0 and v <= threshold:
            return "off"
        return "d" if v > ON*i else ("f" if v < -ON*i else "both")

    def solution(mode, t0, i0):
        if mode == "off":
            return lambda s: 0.0*s
        extra, part, drop = modes[mode]
        r = load + extra
        z, phi = np.hypot(r, OMEGA*inductance), np.arctan2(OMEGA*inductance, r)

        def forced(s):
            return part*VOLTS/z*np.sin(OMEGA*s - phi) - drop/r
        return lambda s: forced(s) + (i0 - forced(t0))*np.exp(-(s - t0)*r/inductance)

    def guards(mode, i):
        if mode == "off":
            return [lambda s: sine(s) - threshold]
        return [lambda s: sine(s) - ON*i(s), lambda s: sine(s) + ON*i(s)] + ([i] if mode == "f" else [])
    out, now, value, end = np.zeros(len(t)), 0.0, 0.0, t[-1]
    nudge = 1e-12*PERIOD
    while now < end:
        mode = mode_of(value, sine(now + nudge))
        i = solution(mode, now, value)
        grid = np.linspace(now + nudge, min(now + PERIOD, end + nudge), 4001)
        event = np.inf
        for guard in guards(mode, i):
            g = np.array([guard(s) for s in grid])
            k = np.flatnonzero(np.sign(g[1:]) != np.sign(g[:-1]))
            if len(k):
                event = min(event, brentq(guard, grid[k[0]], grid[k[0] + 1], xtol=1e-18, rtol=1e-15))
        event = min(event, now + PERIOD)
        inside = (t >= now) & (t <= event)
        out[inside] = i(t[inside])
        value, now = max(float(i(event)), 0.0) if event < now + PERIOD or mode != "off" else 0.0, event
        if mode == "f" and abs(value) < 1e-12:
            value = 0.0
    return out


# -- E ---------------------------------------------------------------------------------------------------------------

def core_exact(t, threshold, nx, load=10.0):
    """The current of E for the semi-discrete field (the mesh's own matrices), exact in time: E y' + G y = s sin(w t)
    + g with y = (A, i) by its finite eigenmodes on each interval; conduction ends at i = 0 and starts where the source
    reaches the threshold plus the induced voltage of the decaying core current."""
    mesh = c.solenoid_mesh(nx)
    x = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    k = assemble_stiffness(mesh, 1/c.mu_0).toarray()
    m = assemble_mass(mesh, np.where(x < c.D, c.SIGMA, 0.0)).toarray()
    p = np.asarray(assemble_load(mesh, np.where(x > c.D + c.GAP, c.TURNS/(c.WIDTH*c.HEIGHT), 0.0)))
    free = np.flatnonzero(mesh.nodes[:, 0] > 1e-12)
    k, m, p = k[np.ix_(free, free)], m[np.ix_(free, free)], p[free]
    n = len(free)
    size = c.LENGTH
    e_on = np.block([[m, np.zeros((n, 1))], [size*p[None, :], np.zeros((1, 1))]])
    g_on = np.block([[k, -p[:, None]], [np.zeros((1, n)), np.array([[load + ON]])]])

    class Pencil:
        def __init__(self, e, g, amplitude, constant):
            w, left, right = la.eig(-g, e, left=True, right=True)
            keep = np.isfinite(w) & (np.abs(w) < 1e12)
            self.w, self.v, self.e = w[keep], right[:, keep], e
            # the pencil is defective only at infinity; coefficients by least squares on E v
            self.ev = e @ self.v
            self.phasor = np.linalg.solve(1j*OMEGA*e + g, amplitude.astype(complex))      # Im(phasor e^{i w t})
            self.constant = np.linalg.solve(g, constant)

        def forced(self, s):
            return np.imag(self.phasor*np.exp(1j*OMEGA*s)) + self.constant

        def start(self, t0, ey0):
            coefficients = np.linalg.lstsq(self.ev, ey0 - self.e @ self.forced(t0), rcond=None)[0]

            def state(s, derivative=False):
                grow = coefficients*np.exp(self.w*(s - t0))
                if derivative:
                    return np.real(self.v @ (self.w*grow)) + np.imag(1j*OMEGA*self.phasor*np.exp(1j*OMEGA*s))
                return np.real(self.v @ grow) + self.forced(s)
            return state
    drive = np.zeros(n + 1)
    drive[-1] = 1.0
    on = Pencil(e_on, g_on, VOLTS*drive, -threshold*drive)
    off = Pencil(m, k, np.zeros(n), np.zeros(n))
    out, now, a, conducting = np.zeros(len(t)), 0.0, np.zeros(n), False
    while now < t[-1]:
        grid = np.linspace(now + 1e-9*PERIOD, now + PERIOD, 2001)
        if conducting:
            state = on.start(now, np.concatenate([m @ a, [size*p @ a]]))

            def margin(s, state=state):
                return state(s)[-1]
        else:
            state = off.start(now, m @ a)

            def margin(s, state=state):
                return threshold + size*p @ state(s, True) - sine(s)
        g = np.array([margin(s) for s in grid])
        cross = np.flatnonzero((g[1:] <= 0) & (g[:-1] > 0))
        event = brentq(margin, grid[cross[0]], grid[cross[0] + 1], xtol=1e-18, rtol=1e-15) if len(cross) else grid[-1]
        if conducting:
            inside = (t >= now) & (t <= event)
            out[inside] = [state(s)[-1] for s in t[inside]]
        a = state(event)[:n]
        now = event
        conducting = conducting != bool(len(cross))
    return out


# -- K ---------------------------------------------------------------------------------------------------------------

BUCK = dict(volts=24.0, duty=0.4, period=1e-5, inductance=1e-4, capacitance=1e-5, load=5.0, on=0.05)


def _affine(matrix, vector, time):
    n = len(vector)
    m = la.expm(np.block([[matrix, vector[:, None]], [np.zeros((1, n + 1))]])*time)
    return m[:n, :n], m[:n, n]


def buck_maps():
    b = BUCK
    matrix = np.array([[-b["on"]/b["inductance"], -1/b["inductance"]],
                       [1/b["capacitance"], -1/(b["load"]*b["capacitance"])]])
    return (_affine(matrix, np.array([b["volts"]/b["inductance"], 0.0]), b["duty"]*b["period"]),
            _affine(matrix, np.zeros(2), (1 - b["duty"])*b["period"]))


def buck_orbit():
    """(current, output voltage) of the periodic orbit where the switch closes and where it opens."""
    (p1, q1), (p2, q2) = buck_maps()
    first = np.linalg.solve(np.eye(2) - p2 @ p1, p2 @ q1 + q2)
    return first, p1 @ first + q1


def buck(steps, periods, volts0):
    b = BUCK
    turns = c.TURNS*np.sqrt(b["inductance"]/c.magnetostatic_inductance(64))
    time = np.arange(periods*steps + 1)*(b["period"]/steps)
    edge = int(round(b["duty"]*steps))
    instants = [time[k*steps + s] for k in range(periods) for s in ((edge,) if k == 0 else (0, edge))]
    return c.solenoid(64, [
        VoltageSource("source", "a", "0", electric_potential=b["volts"]),
        Switch("q", "a", "b", resistance=b["on"], blocking_resistance=OFF, time=instants, closed=True),
        Diode("d", "0", "b", resistance=b["on"], blocking_resistance=OFF), FieldBranch("w", "b", "o"),
        Capacitor("c", "o", "0", capacitance=b["capacitance"], electric_potential=volts0),
        Resistor("r", "o", "0", resistance=b["load"])], time, windings={"w": {"winding": turns}})


# -- G, X, I ---------------------------------------------------------------------------------------------------------

def bridge(steps, threshold=0.7, load=10.0):
    """The field model is an idle winding: G is a circuit case."""
    return c.solenoid(8, [
        VoltageSource("source", "a", "b", electric_potential=sine), diode("d1", "a", "p", threshold),
        diode("d2", "b", "p", threshold), diode("d3", "0", "a", threshold), diode("d4", "0", "b", threshold),
        Resistor("r", "p", "0", resistance=load), FieldBranch("w", "y", "0")], np.linspace(0.0, PERIOD, steps + 1))


def pair_inductances():
    """L1, L2, M of S's windings of 100 turns (winding) and 30 turns (gap) from galerkin.magnetostatics."""
    def energy(i1, i2):
        field = solve_magnetostatics(c.solenoid_mesh(64), relative_permeability=1.0,
                                     conductors={"w": ("winding", 100.0*i1), "u": ("gap", 30.0*i2)},
                                     prescribed_magnetic_vector_potential=c.WALL)
        return c.LENGTH*field.magnetic_energy_per_depth
    l1, l2 = 2*energy(1.0, 0.0), 2*energy(0.0, 1.0)
    return l1, l2, energy(1.0, 1.0) - (l1 + l2)/2


def takeover(step_ratio, inductances):
    """X: a constant voltage raises the primary current to about 1 A in 40 steps, then the switch opens and the
    secondary takes the flux over through its diode. Returns the result and the index of the opening step."""
    l1, l2, _ = inductances
    load = 1.0
    dt = step_ratio*l2/load
    time = np.arange(61)*dt
    return c.solenoid(64, [
        VoltageSource("source", "a", "0", electric_potential=l1/(40*dt)),
        Switch("q", "a", "b", resistance=ON, blocking_resistance=OFF, time=[time[40]], closed=True),
        FieldBranch("w", "b", "0"), FieldBranch("u", "s", "0"), diode("d", "o", "s"),
        Resistor("r", "0", "o", resistance=load)], time, windings={"w": {"winding": 100.0}, "u": {"gap": 30.0}}), 41


def interrupted(kind):
    """I: 10 V through a switch and 1 Ohm into S; the switch opens after 200 of 220 steps."""
    dt = 1e-4
    time = np.arange(221)*dt
    elements = [VoltageSource("source", "a", "0", electric_potential=10.0),
                Switch("q", "a", "b", resistance=ON, blocking_resistance=OFF, time=[time[200]], closed=True),
                Resistor("r", "b", "e", resistance=1.0), FieldBranch("w", "e", "0")]
    if kind == "diode":
        elements.append(diode("d", "0", "b"))
    return c.solenoid(64, elements, time, core=kind == "core")


# -- identities ------------------------------------------------------------------------------------------------------

def step_identity(result, energy_of, *, capacitors=(), dissipative):
    """circuit_eddy_cases.power_identity for a run that mixes the schemes: every step by its own kind."""
    dt = result.time[1] - result.time[0]
    a = result.magnetic_vector_potential
    states = []
    for name, stored in result.stored_energy.items():
        x = (result.electric_potential if name in capacitors else result.current)[name]
        k = int(np.argmax(np.abs(x)))
        states.append((x, 2*stored[k]/x[k]**2))

    def energy(combine):
        return energy_of(combine(a)) + sum(0.5*w*combine(x)**2 for x, w in states)
    e = energy(lambda x: x)
    change, q = np.diff(e), energy(lambda x: x[1:] - x[:-1])
    g = 0.5*(e[1:] + energy(lambda x: 2*x[1:] - x[:-1]))                            # G_1, G_2, ...
    second = 0.5*energy(lambda x: x[2:] - 2*x[1:-1] + x[:-2])
    bdf2 = ~result.backward_euler_step[2:]
    change[1:][bdf2] = np.diff(g)[bdf2]
    q[1:][bdf2] = second[bdf2]
    supplied = -dt*(sum(result.electric_power[n] for n in dissipative) + result.joule_power)[1:]
    d, top = supplied - change, np.max(e)
    return abs(np.sum(d - q))/top, float(np.max(np.abs(d - q)))/top, float(np.min(d))/top
