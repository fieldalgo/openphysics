# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases, closed forms and power identities of the registered circuit-coupling criteria (shared by the test files).

S: a half solenoid (planar, exact 1D field): A = 0 at x = 0, core 0 < x < D, gap GAP, winding of width WIDTH with
TURNS turns, natural elsewhere, height HEIGHT, model length LENGTH. T: two coils in air (axisymmetric). P: the coil of
transient_eddy_cases over its copper plate. B: its two copper bars, go and return. M: S with a second winding, a lumped
inductor, a capacitor and both kinds of source.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.linalg import expm
from scipy.optimize import brentq

import transient_eddy_cases as eddy
from galerkin.circuit_eddy_current import (Capacitor, Circuit, CurrentSource, FieldBranch, Inductor, Resistor,
                                           VoltageSource, solve_circuit_axisymmetric_eddy_current,
                                           solve_circuit_eddy_current)
from galerkin.eddy_current import impedance_matrix
from galerkin.eddy_current_axisymmetric import coil_impedance_matrix
from galerkin.magnetostatics import solve_magnetostatics
from galerkin.mesh import Mesh, rectangle_mesh

SIGMA = 5.8e7
D, GAP, WIDTH, HEIGHT, TURNS, LENGTH = 0.01, 0.002, 0.004, 0.002, 100.0, 0.5
SCALE = LENGTH*TURNS**2*mu_0/HEIGHT                              # H per metre of flux width
L_EXACT = SCALE*(D + GAP + WIDTH/3)
CAPACITANCE = 1e-6
OMEGA0 = 1/np.sqrt(L_EXACT*CAPACITANCE)
TAU = mu_0*SIGMA*D**2
WALL = {"left": 0.0}


# -- S ---------------------------------------------------------------------------------------------------------------

def solenoid_mesh(nx):
    base = rectangle_mesh(D + GAP + WIDTH, HEIGHT, nx, 1)          # nx a multiple of 8
    x = base.nodes[base.triangles].mean(axis=1)[:, 0]
    regions = np.where(x < D, 0, np.where(x < D + GAP, 1, 2))
    return Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions=regions,
                region_names=["core", "gap", "winding"])


def solenoid(nx, elements, time, *, core=False, scheme="bdf2", windings=None):
    """S with the given circuit elements; a copper core is a solid conductor shorted on the ground node."""
    elements = list(elements)
    metal = {}
    if core:
        elements.append(FieldBranch("core", "0", "0"))
        metal = dict(conductors={"core": "core"}, electrical_conductivity=SIGMA)
    return solve_circuit_eddy_current(
        solenoid_mesh(nx), time=time, length=LENGTH, circuit=Circuit(elements),
        windings=windings or {"w": {"winding": TURNS}}, prescribed_magnetic_vector_potential=WALL,
        time_integration=scheme, **metal)


def magnetostatic_inductance(nx):
    """The mesh's own inductance of S with an air core from galerkin.magnetostatics (not from the circuit solver)."""
    field = solve_magnetostatics(solenoid_mesh(nx), relative_permeability=1.0, conductors={"w": ("winding", TURNS)},
                                 prescribed_magnetic_vector_potential=WALL)
    return 2*LENGTH*field.magnetic_energy_per_depth


def resistance(damping):
    return 2*damping*np.sqrt(L_EXACT/CAPACITANCE)


def series_rlc(damping, volts=1.0, charge=None):
    return [VoltageSource("source", "a", "0", electric_potential=volts),
            Resistor("r", "a", "b", resistance=resistance(damping)), FieldBranch("w", "b", "c"),
            Capacitor("c", "c", "0", capacitance=CAPACITANCE, electric_potential=charge)]


def rlc_time(steps):
    return np.linspace(0.0, 4*np.pi/OMEGA0, steps + 1)


def rlc_exact(t, volts, r, inductance, c, v0=0.0):
    """Series R-L-C from rest with the capacitor at v0, the source stepped to volts: current, capacitor voltage."""
    a, w2, u = r/(2*inductance), 1/(inductance*c), volts - v0
    w = np.sqrt(complex(a*a - w2))
    if abs(w)**2 <= 1e-9*w2:
        return u/inductance*t*np.exp(-a*t), volts - u*np.exp(-a*t)*(1 + a*t)
    p, m = -a + w, -a - w
    i = u/(2*inductance*w)*(np.exp(p*t) - np.exp(m*t))
    q = (p*np.exp(m*t) - m*np.exp(p*t))/(p - m)
    return i.real, volts - u*q.real


def core_resistance():
    return L_EXACT/(0.1*TAU)


def core_current_exact(t, r, terms=4000):
    """Current of a 1 V step through r into S with a copper core: the residue series of 1/(s (r + s L(s))), one pole
    s = -q^2/tau on each branch of tan q."""
    rest = GAP + WIDTH/3

    def f(q):
        return SCALE/TAU*(D*q*np.sin(q) + q*q*rest*np.cos(q)) - r*np.cos(q)
    total = np.full(len(t), 1/r)
    for k in range(terms):
        low, high = max(k*np.pi - np.pi/2, 0.0) + 1e-12, k*np.pi + np.pi/2 - 1e-12
        q = brentq(f, low, high, xtol=1e-15, rtol=1e-14)
        slope = SCALE*(D*np.tan(q) + D*q/np.cos(q)**2 + 2*q*rest)/(2*q)
        s = -q*q/TAU
        total += np.exp(s*t)/(s*slope)
        if q*q/TAU*np.min(t) > 60:
            break
    return total


# -- T ---------------------------------------------------------------------------------------------------------------

R_PRIMARY, R_SECONDARY, C_SECONDARY = 0.1, 0.4, 1e-3


def transformer_setup():
    mesh, _, _ = eddy.coil_mesh(False)
    c = mesh.nodes[mesh.triangles].mean(axis=1)
    side = (c[:, 0] > 0.010) & (c[:, 0] < 0.014)
    coils = {"p": (np.flatnonzero(side & (c[:, 1] > 0.002) & (c[:, 1] < 0.006)), 20.0),
             "s": (np.flatnonzero(side & (c[:, 1] > -0.004) & (c[:, 1] < 0.0)), 40.0)}
    sigma = {"air": 0.0, "coil": 0.0, "plate": 0.0}
    matrix = np.asarray(coil_impedance_matrix(mesh, frequency=0.0, electrical_conductivity=sigma, coils=coils,
                        prescribed_magnetic_vector_potential=eddy.AXIS_WALLS).inductance).reshape(2, 2)
    return mesh, sigma, coils, matrix


def transformer(load, steps, setup):
    """1 V through R_PRIMARY; the secondary on a resistor ("r"), a resistor and a capacitor ("rc") or "open"."""
    mesh, sigma, coils, matrix = setup
    tau = matrix[0, 0]/R_PRIMARY
    elements = [VoltageSource("source", "a", "0", electric_potential=1.0),
                Resistor("rp", "a", "b", resistance=R_PRIMARY), FieldBranch("p", "b", "0"), FieldBranch("s", "d", "0")]
    if load == "r":
        elements.append(Resistor("rs", "d", "0", resistance=R_SECONDARY))
    elif load == "rc":
        elements += [Resistor("rs", "d", "e", resistance=R_SECONDARY),
                     Capacitor("cs", "e", "0", capacitance=C_SECONDARY)]
    t = np.linspace(0.0, 3*tau, steps + 1)
    return tau, solve_circuit_axisymmetric_eddy_current(
        mesh, time=t, electrical_conductivity=sigma, coils=coils, circuit=Circuit(elements),
        prescribed_magnetic_vector_potential=eddy.AXIS_WALLS)


def transformer_exact(load, t, matrix):
    """(len(t), 2) winding currents of the equivalent circuit by the matrix exponential."""
    e, g, b = matrix.copy(), np.diag([R_PRIMARY, R_SECONDARY]), np.array([1.0, 0.0])
    if load == "rc":                                               # the capacitor carries -i_s: C u' + i_s = 0
        e = np.block([[matrix, np.zeros((2, 1))], [np.zeros((1, 2)), np.array([[C_SECONDARY]])]])
        g = np.array([[R_PRIMARY, 0, 0], [0, R_SECONDARY, -1.0], [0, 1.0, 0]])
        b = np.array([1.0, 0.0, 0.0])
    m = np.linalg.solve(e, -g)
    final = np.linalg.solve(g, b)
    return np.array([final - expm(m*s) @ final for s in t])[:, :2]


# -- P and B ---------------------------------------------------------------------------------------------------------

def plate(steps_per_period, periods=20, frequency=1000.0, scheme="bdf2"):
    """P: the relative error of the last period's current against the phasor, and the result."""
    mesh, sigma, coils = eddy.coil_mesh(True)
    z = np.asarray(coil_impedance_matrix(mesh, frequency=frequency, electrical_conductivity=sigma, coils=coils,
                   prescribed_magnetic_vector_potential=eddy.AXIS_WALLS).impedance).ravel()[0]
    w = 2*np.pi*frequency
    r, c = 0.1, 1/(2*w*abs(z.imag))
    t = np.linspace(0.0, periods/frequency, periods*steps_per_period + 1)
    result = solve_circuit_axisymmetric_eddy_current(
        mesh, time=t, electrical_conductivity=sigma, coils=coils, time_integration=scheme,
        prescribed_magnetic_vector_potential=eddy.AXIS_WALLS,
        circuit=Circuit([VoltageSource("source", "a", "0", electric_potential=lambda s: np.cos(w*s)),
                         Resistor("r", "a", "b", resistance=r), FieldBranch("coil", "b", "c"),
                         Capacitor("c", "c", "0", capacitance=c)]))
    exact = 1/(r + z + 1j/(w*c))                                   # exp(-i w t)
    got, _ = eddy.last_period(result.current["coil"], t, frequency, steps_per_period)
    return abs(got - exact)/abs(exact), result


def bars(steps_per_period, periods=10, scheme="bdf2"):
    """B: likewise for the two bars in series, over LENGTH; the errors of both bar currents."""
    frequency = eddy.F_FREQUENCY
    mesh, conductors = eddy.bars_mesh(40)
    z = LENGTH*np.asarray(impedance_matrix(mesh, frequency=frequency, electrical_conductivity=SIGMA,
                          conductors=conductors, prescribed_magnetic_vector_potential=eddy.WALLS)
                          .impedance_per_length).reshape(2, 2)
    z = z[0, 0] - z[0, 1] - z[1, 0] + z[1, 1]
    w = 2*np.pi*frequency
    r, c = abs(z), 1/(2*w*abs(z.imag))
    t = np.linspace(0.0, periods/frequency, periods*steps_per_period + 1)
    result = solve_circuit_eddy_current(
        mesh, time=t, length=LENGTH, electrical_conductivity=SIGMA, conductors=conductors, time_integration=scheme,
        prescribed_magnetic_vector_potential=eddy.WALLS,
        circuit=Circuit([VoltageSource("source", "a", "0", electric_potential=lambda s: np.cos(w*s)),
                         Resistor("r", "a", "b", resistance=r), FieldBranch("a", "b", "c"),
                         FieldBranch("b", "d", "c"), Capacitor("c", "d", "0", capacitance=c)]))
    exact = 1/(r + z + 1j/(w*c))
    errors = [abs(eddy.last_period(result.current[n], t, frequency, steps_per_period)[0] - sign*exact)/abs(exact)
              for n, sign in (("a", 1), ("b", -1))]
    return max(errors), result


# -- M ---------------------------------------------------------------------------------------------------------------

def mixed(steps=400, scheme="bdf2"):
    """M: two windings (one in the gap), a copper core, R, L, C, a voltage step and a sinusoidal current source."""
    t = rlc_time(steps)
    return solenoid(32, [
        VoltageSource("source", "a", "0", electric_potential=1.0), Resistor("r1", "a", "b", resistance=20.0),
        FieldBranch("w", "b", "c"), Capacitor("c1", "c", "0", capacitance=CAPACITANCE, electric_potential=0.2),
        Inductor("l1", "c", "d", inductance=0.02), Resistor("r2", "d", "0", resistance=50.0),
        CurrentSource("drive", "0", "e", current=lambda s: 0.01*np.sin(OMEGA0*s)),
        FieldBranch("w2", "e", "0"), Resistor("r3", "e", "0", resistance=100.0)],
        t, core=True, scheme=scheme, windings={"w": {"winding": TURNS}, "w2": {"gap": -30.0}})


# -- identities ------------------------------------------------------------------------------------------------------

def power_identity(result, energy_of, scheme, *, capacitors, dissipative):
    """The scheme's exact power balance per step, over the largest stored energy E of the run: (|sum of d - q|, largest
    |d - q|, smallest d).

    d is the dissipation by subtraction, dt (sources - resistor loss - joule power) - energy change, so its sign is a
    check; q is the same quantity from squared differences (never negative), its independent comparison. The energy
    is counted per segment: a backward-Euler step changes E(x_n), with q = E(x_n - x_n-1); a BDF2 step changes
    G_n = (E(x_n) + E(2 x_n - x_n-1))/2, with q = E(x_n - 2 x_n-1 + x_n-2)/2. The difference G_1 - E(x_1) at the
    switch after the first step belongs to neither and is not dissipation.

    energy_of(A) is the field energy of a set of nodal potentials (S, N); capacitors names those among the
    energy-storing elements (the others are inductors); dissipative names the sources and resistors."""
    dt = result.time[1] - result.time[0]
    a = result.magnetic_vector_potential
    states = []                                                    # (x, coefficient) of the energy coefficient x^2/2
    for name, stored in result.stored_energy.items():
        x = (result.electric_potential if name in capacitors else result.current)[name]
        k = int(np.argmax(np.abs(x)))
        states.append((x, 2*stored[k]/x[k]**2))

    def energy(combine):
        return energy_of(combine(a)) + sum(0.5*c*combine(x)**2 for x, c in states)
    e = energy(lambda x: x)
    change, q = np.diff(e), energy(lambda x: x[1:] - x[:-1])       # steps 1, 2, ... as backward Euler
    if scheme != "backward_euler":
        g = 0.5*(e[1:] + energy(lambda x: 2*x[1:] - x[:-1]))       # G_1, G_2, ...
        change[1:] = np.diff(g)
        q[1:] = 0.5*energy(lambda x: x[2:] - 2*x[1:-1] + x[:-2])
    supplied = -dt*(sum(result.electric_power[n] for n in dissipative) + result.joule_power)[1:]
    d = supplied - change
    top = np.max(e)
    return abs(np.sum(d - q))/top, float(np.max(np.abs(d - q)))/top, float(np.min(d))/top


def planar_energy(mesh):
    from galerkin.assembly import assemble_stiffness
    k = assemble_stiffness(mesh, 1/mu_0).tocsr()
    return lambda a: 0.5*LENGTH*np.einsum("si,si->s", a, (k @ a.T).T)


def axisymmetric_energy(mesh):
    from galerkin import _magnetostatics_common, magnetostatics
    held = _magnetostatics_common.prescribed_potential(mesh, eddy.AXIS_WALLS, True)
    k = magnetostatics.MagnetostaticSystem(mesh, np.ones(len(mesh.triangles)), True, held, {},
                                           require_anchor_only=True).K
    return lambda a: 0.5*np.einsum("si,si->s", a, (k @ a.T).T)
