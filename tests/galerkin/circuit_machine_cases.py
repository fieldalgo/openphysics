# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and references of the registered criteria for circuits coupled to a turning machine (shared by the test files).

SL and SV are the slotless machines of rotating_machine_cases on alternating diagonals. SL3 is SL with twelve
30-degree sides in three phases (a, -c, b, -a, c, -b); SLP is SL with four iron poles between its magnets (salient).
G1: SL on R and L. G3: SL3 in star on a diode bridge with R and C. S6: SL3 on six switches with freewheeling diodes,
120-degree blocks locked to the rotor. IM: a solid copper rotor in a three-phase winding fed through R and C.

A slotless linear machine is a set of windings Psi = L i + Psi_m(angle) with a constant L. ``Lumped`` steps that model
with its own nodal equations and finds the diode states by trying all of them; it uses no code of the circuit modules.
"""
import itertools

import numpy as np

import rotating_machine_cases as m
from galerkin import circuit_rotating_machine as crm
from galerkin.circuit_eddy_current import (Capacitor, Circuit, CurrentSource, Diode, FieldBranch, Inductor, Resistor,
                                           Switch, VoltageSource)
from galerkin.rotating_machine import solve_rotating_machine_static

SPEED = 50*np.pi                                                   # 50 Hz electrical with two pole pairs
ON, OFF, DROP = 0.01, 1e6, 0.7
PHASES = "abc"
ORDER = (("a", 1), ("c", -1), ("b", 1), ("a", -1), ("c", 1), ("b", -1))


# -- machines --------------------------------------------------------------------------------------------------------

def sl3_meshes(n):
    rotor, stator = m.sl_meshes(n, "alternating")
    base = m.layered_annulus_mesh(25*m.MM, [26*m.MM, 30*m.MM, 40*m.MM], [2*(n//96), 4*(n//96), 5*(n//96)], n,
                                  ["stator_gap", "band", "yoke"], diagonals="alternating")

    def side(old, r, th):
        return old if old != "band" else f"side{int(np.floor(np.mod(th + np.pi/12, 2*np.pi)/(np.pi/6)))}"
    assert np.array_equal(base.nodes, stator.nodes)
    return rotor, m.regioned(base, side)


def three_phase(poles_order):
    """{phase: {side: signed turns}} of twelve sides from the sequence of (phase, sign) of consecutive sides."""
    table = {p: {} for p in PHASES}
    for k in range(12):
        phase, sign = poles_order[k % len(poles_order)]
        table[phase][f"side{k}"] = m.TURNS*sign
    return table


SL3_WINDINGS = three_phase(ORDER)
SIDES = {f"side{k}": 1.0 for k in range(12)}
SL3_MU = {"rotor_iron": m.IRON, "rotor_gap": 1.0, "stator_gap": 1.0, "yoke": m.IRON, **SIDES}


def common(mu, windings, magnet=True, **more):
    return dict(relative_permeability=mu, length=m.LENGTH, integration_annulus_radii=(24*m.MM, 26*m.MM),
                windings=windings, permanent_magnet=(m.SL_MAGNET if magnet else m.SL_NO_MAGNET),
                prescribed_magnetic_vector_potential=m.WALLS, **more)


def turning(n, periods):
    """(time, rotor angle) of one pitch per step over electrical periods of SL (two pole pairs)."""
    steps = int(round(periods*n/2))
    return np.linspace(0.0, steps*2*np.pi/n/SPEED, steps + 1), 2*np.pi/n*np.arange(steps + 1)


def solve(meshes, setup, elements, time, angle, **more):
    return crm.solve_circuit_rotating_machine(*meshes, time=time, rotor_angle=angle, circuit=Circuit(elements),
                                              **dict(setup, **more))


def flux_model(meshes, setup, n):
    """(L (w, w), Psi_m at the N angles (N, w)) from the magnetostatic sweep of the existing solver."""
    names = list(setup["windings"])
    angles = 2*np.pi/n*np.arange(n)
    magnets = solve_rotating_machine_static(*meshes, rotor_angle=angles, **setup)
    psi = np.stack([magnets.flux_linkage[w] for w in names], axis=1)
    bare = dict(setup, permanent_magnet=m.SL_NO_MAGNET)
    unit = [solve_rotating_machine_static(*meshes, rotor_angle=[0.0], current={w: 1.0}, **bare) for w in names]
    return np.array([[u.flux_linkage[w][0] for u in unit] for w in names]), psi


# -- G1, G3, S6 as element lists (kind, name, positive, negative, values) --------------------------------------------

G1_R, G1_L = 1.0, 1e-3


def g1():
    return [("W", "a", "x", "0"), ("R", "r", "x", "y", G1_R), ("L", "l", "y", "0", G1_L)]


def g3():
    bridge = [("D", f"u{p}", p, "p") for p in PHASES] + [("D", f"d{p}", "q", p) for p in PHASES]
    return [("W", p, p, "n") for p in PHASES] + bridge + [("R", "load", "p", "q", 10.0), ("C", "bank", "p", "q", 2e-4),
                                                          ("R", "bias", "q", "0", 1.0)]


def s6(n, steps, diodes=True):
    """Each phase in series with 0.5 Ohm and 1 mH; 8 V bus. An upper switch conducts for 120 electrical degrees around
    the crest of its phase's back-EMF, the lower one half a period later."""
    out = [("V", "bus", "p", "0", 8.0)]
    for m_, p in enumerate(PHASES):
        out += [("W", p, p, "n"), ("R", f"r{p}", f"m{p}", f"h{p}", 0.5), ("L", f"l{p}", f"h{p}", p, 1e-3)]
        for half, (name, ends) in enumerate(((f"u{p}", ("p", f"m{p}")), (f"d{p}", (f"m{p}", "0")))):
            # the back-EMF of phase a, d/dt cos, crests at 3/4 of the period
            centre = 0.75 + m_/3 + half/2
            k = (np.arange(1, steps + 1) - 0.5)/(n/2)                   # the middle of each step, in periods
            state = np.concatenate([[False], np.abs(np.mod(k - centre + 0.5, 1.0) - 0.5) < 1/6 - 1e-9])
            state[0] = state[1]
            out.append(("S", f"s{name}", *ends, state))
            if diodes:
                out.append(("D", f"f{name}", ends[1], ends[0]))
    return out


def circuit_elements(elements, time):
    """The element objects of a list."""
    out = []
    for kind, name, p, q, *value in elements:
        if kind == "W":
            out.append(FieldBranch(name, p, q))
        elif kind == "D":
            out.append(Diode(name, p, q, resistance=ON, blocking_resistance=OFF, electric_potential=DROP))
        elif kind == "S":
            state = value[0]
            instants = [time[k - 1] for k in range(2, len(state)) if state[k] != state[k - 1]]
            out.append(Switch(name, p, q, resistance=ON, blocking_resistance=OFF, time=instants, closed=bool(state[1])))
        else:
            cls, key = {"R": (Resistor, "resistance"), "L": (Inductor, "inductance"), "C": (Capacitor, "capacitance"),
                        "V": (VoltageSource, "electric_potential")}[kind]
            out.append(cls(name, p, q, **{key: value[0]}))
    return out


class Lumped:
    """The windings as Psi = L i + psi(k), stepped with backward Euler or BDF2 and the registered restart rule."""

    def __init__(self, elements, inductance, names):
        self.elements = elements
        nodes = sorted({n for e in elements for n in e[2:4]} - {"0"})
        self.node = {n: k for k, n in enumerate(nodes)}
        carriers = [e for e in elements if e[0] in "VLW"]
        self.at = {e[1]: len(nodes) + k for k, e in enumerate(carriers)}
        self.n = len(nodes) + len(carriers)
        self.e, self.g = np.zeros((self.n, self.n)), np.zeros((self.n, self.n))
        self.diodes = [e for e in elements if e[0] == "D"]
        self.switches = [e for e in elements if e[0] == "S"]
        self.windings = [self.at[w] for w in names]
        for e in elements:
            d = self.ends(e)
            if e[0] == "R":
                self.g += np.outer(d, d)/e[4]
            elif e[0] == "C":
                self.e += e[4]*np.outer(d, d)
            elif e[0] in "VLW":
                j = self.at[e[1]]
                self.g[:, j] += d
                self.g[j] += d
                if e[0] == "L":
                    self.e[j, j] -= e[4]
        for i, wi in enumerate(self.windings):
            for j, wj in enumerate(self.windings):
                self.e[wi, wj] -= inductance[i, j]

    def ends(self, e):
        d = np.zeros(self.n)
        for node, sign in ((e[2], 1.0), (e[3], -1.0)):
            if node != "0":
                d[self.node[node]] += sign
        return d

    def _solve(self, c, rhs, k, last):
        g = c*self.e + self.g
        for e in self.switches:
            d = self.ends(e)
            g = g + np.outer(d, d)/(ON if e[4][k] else OFF)
        ports = [self.ends(e) for e in self.diodes]
        crossing = DROP*OFF/(OFF - ON)
        best = None
        for states in itertools.chain([last], itertools.product((False, True), repeat=len(ports))):
            a, b = g.copy(), rhs.copy()
            for d, on in zip(ports, states):
                a += np.outer(d, d)/(ON if on else OFF)
                if on:
                    b += d*DROP/ON
            x = np.linalg.solve(a, b)
            wrong = max([(crossing - d @ x if on else d @ x - crossing) for d, on in zip(ports, states)], default=-1.0)
            if best is None or wrong < best[0]:
                best = wrong, x, tuple(states)
            if wrong <= 1e-13:
                break
        return best[1], best[2]

    def run(self, dt, psi, scheme="bdf2", sub=1):
        """(unknowns (S+1, n), diode states) for the magnet linkages psi (S+1, w); ``sub`` steps per switch state."""
        steps = len(psi)
        x = np.zeros((steps, self.n))
        full = np.zeros((steps, self.n))                              # E x with the magnets' part
        full[0][self.windings] = -psi[0]
        states = [(False,)*len(self.diodes)]*steps
        wait = 0

        def at(k):
            return (k - 1)//sub + 1

        def advance(k, euler):
            c = 1/dt if euler else 1.5/dt
            h = full[k - 1]/dt if euler else (2*full[k - 1] - 0.5*full[k - 2])/dt
            rhs = h.copy()
            rhs[self.windings] += c*psi[k]
            for e in self.elements:
                if e[0] == "V":
                    rhs[self.at[e[1]]] += e[4]
            return self._solve(c, rhs, at(k), states[k - 1])
        for k in range(1, steps):
            toggled = k > 1 and any(e[4][at(k)] != e[4][at(k - 1)] for e in self.switches)
            euler = k == 1 or scheme == "backward_euler" or toggled or wait > 0
            wait = max(wait - 1, 0)
            solution, found = advance(k, euler)
            if found != states[k - 1]:
                if not euler:
                    solution, found = advance(k, True)
                wait = 1
            x[k], states[k] = solution, found
            full[k] = self.e @ solution
            full[k][self.windings] -= psi[k]
        return x, np.array(states)

    def current(self, x, name):
        return x[:, self.at[name]]

    def potential(self, x, name):
        return x[:, self.node[name]]


def refined_linkage(psi, factor):
    """psi on a grid finer by ``factor`` by trigonometric interpolation over the full turn."""
    n = len(psi)
    spectrum = np.fft.rfft(psi, axis=0)
    wide = np.zeros((n*factor//2 + 1, psi.shape[1]), dtype=complex)
    wide[:n//2] = spectrum[:n//2]
    return np.fft.irfft(wide, n*factor, axis=0)*factor


# -- IM ----------------------------------------------------------------------------------------------------------------

IM_ORDER = (("a", 1), ("a", 1), ("c", -1), ("c", -1), ("b", 1), ("b", 1), ("a", -1), ("a", -1), ("c", 1), ("c", 1),
            ("b", -1), ("b", -1))
IM_WINDINGS = three_phase(IM_ORDER)
IM_MU = {"copper": 1.0, "rotor_gap": 1.0, "stator_gap": 1.0, "yoke": m.IRON, **SIDES}
IM_OMEGA, IM_RATIO = 2*np.pi*50, 0.875                              # source frequency; rotor speed over it
IM_R, IM_C, IM_VOLTS = 0.02, 0.05, 1.0


def im_meshes(n):
    s = n//96
    rotor, _ = m.sv_meshes(n, "alternating")
    base = m.layered_annulus_mesh(23*m.MM, [26*m.MM, 30*m.MM, 40*m.MM], [3*s, 4*s, 5*s], n,
                                  ["stator_gap", "band", "yoke"], diagonals="alternating")

    def side(old, r, th):
        return old if old != "band" else f"side{int(np.floor(np.mod(th + np.pi/12, 2*np.pi)/(np.pi/6)))}"
    return rotor, m.regioned(base, side)


def im_run(n, periods):
    per = int(round(n*IM_RATIO))                                     # steps per electrical period, one pitch each
    dt = 2*np.pi/IM_OMEGA/per
    time = np.linspace(0.0, periods*per*dt, periods*per + 1)
    elements = [Resistor("bias", "n", "0", resistance=1.0)]
    for k, p in enumerate(PHASES):
        elements += [VoltageSource(f"v{p}", f"s{p}", "0",
                                   electric_potential=lambda t, k=k: IM_VOLTS*np.cos(IM_OMEGA*t - 2*np.pi*k/3)),
                     Resistor(f"r{p}", f"s{p}", f"c{p}", resistance=IM_R),
                     Capacitor(f"k{p}", f"c{p}", p, capacitance=IM_C), FieldBranch(p, p, "n")]
    result = crm.solve_circuit_rotating_machine(
        *im_meshes(n), time=time, rotor_angle=2*np.pi/n*np.arange(len(time)), circuit=Circuit(elements),
        relative_permeability=IM_MU, length=m.LENGTH, integration_annulus_radii=(20*m.MM, 26*m.MM),
        windings=IM_WINDINGS, electrical_conductivity={"copper": m.SV_SIGMA},
        prescribed_magnetic_vector_potential=m.WALLS)
    return per, result


def im_exact(n_max=199):
    """(current phasor of phase a, exp(+j w t); mean torque) from the Bessel closed form of every space harmonic."""
    speed = IM_RATIO*IM_OMEGA
    sides = {p: [(int(name[4:])*np.pi/6, np.pi/6, turns) for name, turns in IM_WINDINGS[p].items()] for p in PHASES}
    shift = {p: np.exp(-2j*np.pi*k/3) for k, p in enumerate(PHASES)}
    x, w = np.polynomial.legendre.leggauss(60)
    r = m.MM*(28 + 2*x)
    w = 2*m.MM*w
    inductance, fields = 0j, []
    for n in range(1, n_max + 1, 2):
        unit = {p: m.winding_harmonic(sides[p], n, 1.0, 26*m.MM, 30*m.MM) for p in PHASES}
        for sign in (1, -1):
            j = 0.5*sum(unit[p]*(shift[p] if sign > 0 else np.conj(shift[p])) for p in PHASES)
            if abs(j) < 1e-9*max(abs(v) for v in unit.values()):
                continue
            layers = [m.Layer(0, 20*m.MM, 1.0, m.SV_SIGMA, speed + sign*IM_OMEGA/n), m.Layer(20*m.MM, 26*m.MM, 1.0),
                      m.Layer(26*m.MM, 30*m.MM, 1.0), m.Layer(30*m.MM, 40*m.MM, m.IRON)]
            a = m.harmonic(layers, n, lambda i, nn, j=j: m.current_particular(j)(nn) if i == 2 else None)
            radial = np.sum(w*r*a(r))
            linkage = 0j
            for centre, width, turns in sides["a"]:
                area = 0.5*width*((30*m.MM)**2 - (26*m.MM)**2)
                linkage += turns/area*radial*np.exp(1j*n*centre)*2*np.sin(n*width/2)/n
            inductance += m.LENGTH*(linkage if sign > 0 else np.conj(linkage))
            fields.append((n, a))
    current = IM_VOLTS/(IM_R + 1j*IM_OMEGA*inductance + 1/(1j*IM_OMEGA*IM_C))
    torque = abs(current)**2*sum(m.gap_torque({n: a}, 24.5*m.MM) for n, a in fields)
    return current, torque


# -- SLP, CB -----------------------------------------------------------------------------------------------------------

def slp_meshes(n):
    rotor, stator = m.sl_meshes(n, "alternating")

    def pole(old, r, th):
        return "pole" if old == "magnet" and any(m._sector(th, k*np.pi/2, np.pi/4) for k in range(4)) else old
    return m.regioned(rotor, pole), stator


SLP_MU = {**m.SL_MU, "pole": m.IRON}


def slp_extremes(n=96):
    """The positions (pitches) of the largest and the smallest inductance of SLP's winding, and the two values."""
    pitches = np.arange(n//2)
    found = solve_rotating_machine_static(*slp_meshes(n), rotor_angle=2*np.pi/n*pitches, current={"a": 1.0},
                                          **common(SLP_MU, m.SL_WINDING, magnet=False)).flux_linkage["a"]
    return int(np.argmax(found)), int(np.argmin(found)), float(np.max(found)), float(np.min(found))


def slp_interrupted(position, diode, n=96):
    """A winding of SLP on 10 V and 1 Ohm, cut after 100 of 104 steps with the rotor at rest at ``position`` pitches."""
    time = np.linspace(0.0, 104e-6*2, 105)
    elements = [VoltageSource("v", "s", "0", electric_potential=10.0),
                Switch("q", "s", "x", resistance=ON, blocking_resistance=OFF, time=[time[100]], closed=True),
                Resistor("r", "x", "y", resistance=1.0), FieldBranch("a", "y", "0")]
    if diode:
        elements.append(Diode("d", "0", "x", resistance=ON, blocking_resistance=OFF))
    setup = common(SLP_MU, m.SL_WINDING)
    return solve(slp_meshes(n), setup, elements, time, np.full(105, position*2*np.pi/n), initial_state="magnetostatic")


def cage_meshes(n=96):
    """SV's rotor as two copper bars (60 degrees each) in air."""
    rotor, stator = m.sv_meshes(n, "alternating")

    def bar(old, r, th):
        if old != "copper" or r < 10*m.MM:
            return "core" if old == "copper" else old
        return next((f"bar{k}" for k in range(2) if m._sector(th, k*np.pi, np.pi/3)), "core")
    return m.regioned(rotor, bar), stator


CAGE = dict(relative_permeability={**{k: v for k, v in m.SV_MU.items() if k != "copper"}, "core": 1.0, "bar0": 1.0,
                                   "bar1": 1.0}, length=m.LENGTH, integration_annulus_radii=(20*m.MM, 26*m.MM),
            windings=m.SV_WINDING, electrical_conductivity={"bar0": m.SV_SIGMA, "bar1": m.SV_SIGMA},
            prescribed_magnetic_vector_potential=m.WALLS)


def cage(steps=48, n=96, **more):
    """CB: the two bars joined by an end ring of R and L, turning in the field of a constant winding current."""
    time, angle = turning(n, 2*steps/n)
    ring = [CurrentSource("i", "0", "x", current=100.0), FieldBranch("a", "x", "0"), FieldBranch("bar0", "e", "0"),
            FieldBranch("bar1", "g", "0"), Resistor("ring", "e", "h", resistance=1e-4),
            Inductor("leakage", "h", "g", inductance=1e-7)]
    return crm.solve_circuit_rotating_machine(*cage_meshes(n), time=time, rotor_angle=angle, circuit=Circuit(ring),
                                              **dict(CAGE, **more))


# -- identity ----------------------------------------------------------------------------------------------------------

def coupled_identity(result, captured, capacitors=(), inductors=(), values=None):
    """(|sum|, largest step) of supplied - losses - energy change - coupling work - squared dissipation, over the
    largest field energy; the energies by the kind of each step, the magnets' linear part included."""
    field, a = captured
    dt = result.time[1] - result.time[0]
    lumped = [(result.electric_potential[n], values[n]) for n in capacitors] \
        + [(result.current[n], values[n]) for n in inductors]

    def square(f):
        x = f(a)
        return field.depth*0.5*np.einsum("si,si->s", x, (field.stiffness @ x.T).T) \
            + sum(0.5*v*f(y)**2 for y, v in lumped)

    def linear(f):
        return field.depth*(f(a) @ field.magnet)
    e = square(lambda x: x) - linear(lambda x: x)
    change, q = np.diff(e), square(lambda x: x[1:] - x[:-1])
    g = 0.5*(square(lambda x: x[1:]) + square(lambda x: 2*x[1:] - x[:-1])) - linear(lambda x: 1.5*x[1:] - 0.5*x[:-1])
    second = 0.5*square(lambda x: x[2:] - 2*x[1:-1] + x[:-2])
    bdf2 = ~result.backward_euler_step[2:]
    change[1:][bdf2] = np.diff(g)[bdf2]
    q[1:][bdf2] = second[bdf2]
    kept = set(capacitors) | set(inductors) | set(result.flux_linkage) | {"bar0", "bar1"}
    absorbed = sum(p for n, p in result.electric_power.items() if n not in kept) + result.joule_power
    rest = (-dt*absorbed - result.coupling_work)[1:] - change - q
    top = np.max(result.magnetic_energy)
    return float(abs(np.sum(rest))/top), float(np.max(np.abs(rest))/top)
