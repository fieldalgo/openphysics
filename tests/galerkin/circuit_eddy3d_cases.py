# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and references of the registered criteria for circuits coupled to 3D eddy currents (shared by the test files).

A1: a toroid coil in air. A2: two toroid coils of different section on one mesh, a half bridge on the first and a diode
bridge on the second. W: a solid wire with a coaxial return on R and C. T: the wire inside a stranded toroid of 100
turns (Gmsh mesh). B: two solid blocks between walls inside a toroid, a second toroid beside it, on a box mesh. Loop: a
coil in a uniform field that the walls ramp. All-stranded models are Psi = L i with the mesh's own inductances and are
stepped by circuit_machine_cases.Lumped, which uses no code of the circuit modules.
"""
import circuit_machine_cases as q
import magnetostatics3d_cases as g3
import numpy as np
import transient_eddy_current3d_cases as t3
from galerkin.circuit_eddy_current import Capacitor, Circuit, FieldBranch, Resistor, VoltageSource
from galerkin.circuit_eddy_current3d import solve_circuit_eddy_current_3d
from galerkin.eddy_current3d import Conductor, StrandedCoil, region_conductivity
from galerkin.magnetostatics3d import curl_current_density, inductance_matrix_3d
from galerkin.mesh3d import Mesh3D
from scipy.constants import mu_0


def off(new, old, scale=None):
    return float(np.max(np.abs(new - old))/(scale or np.max(np.abs(old))))


# -- A1, A2 --------------------------------------------------------------------------------------------------------

def toroid(n=4, section=None):
    """(mesh, current density per ampere) of the toroid coil of ``section`` (a, b, c, t, h)."""
    mesh = g3.toroid_mesh(n)
    return mesh, curl_current_density(mesh, lambda p: g3.toroid_field(p, **(section or g3.TOROID)))


def inductance(mesh, densities):
    return inductance_matrix_3d(mesh, current_densities=densities, currents=np.ones(len(densities)),
                                flux_walls=g3.BOX_WALLS)[0]


def in_air(mesh, elements, time, densities, **more):
    """A run of element tuples (circuit_machine_cases) or element objects with coils in air."""
    if isinstance(elements[0], tuple):
        elements = q.circuit_elements(elements, time)
    return solve_circuit_eddy_current_3d(mesh, time=time, circuit=Circuit(elements), flux_walls=g3.BOX_WALLS,
                                         coils={n: StrandedCoil(j) for n, j in densities.items()}, **more)


def chopper(own, diode=True):
    """(time, elements): 10 V chopped into the coil "a" of inductance ``own`` and 1 Ohm, time constant 40 steps."""
    time = np.linspace(0.0, 4*own, 161)
    state = np.array([(max(k - 1, 0)//20) % 2 == 0 for k in range(161)])
    out = [("V", "v", "s", "0", 10.0), ("S", "q", "s", "x", state), ("R", "r", "x", "y", 1.0), ("W", "a", "y", "0")]
    return time, out + [("D", "d", "0", "x")]*diode


A2_SECTIONS = {"a": dict(a=0.2, b=0.5, c=0.6, t=0.1, h=0.6), "b": dict(a=0.2, b=0.35, c=0.6, t=0.1, h=0.4)}


def converter(own):
    """(time, elements): +-20 V half bridge on coil "a", coil "b" on a diode bridge with R and C; ``own``: L of "a"."""
    step = own/40
    time = np.linspace(0.0, 160*step, 161)
    high = np.array([(max(k - 1, 0)//20) % 2 == 0 for k in range(161)])
    out = [("V", "vp", "p", "0", 20.0), ("V", "vn", "0", "m", 20.0), ("S", "sh", "p", "x", high),
           ("S", "sl", "x", "m", ~high), ("D", "fh", "x", "p"), ("D", "fl", "m", "x"), ("R", "r", "x", "y", 1.0),
           ("W", "a", "y", "0"), ("W", "b", "u", "w"), ("R", "bias", "g", "0", 1e3), ("R", "load", "k", "g", 1.0),
           ("C", "bank", "k", "g", 40*step)]
    return time, out + [("D", "d1", "u", "k"), ("D", "d2", "w", "k"), ("D", "d3", "g", "u"), ("D", "d4", "g", "w")]


# -- W, T ----------------------------------------------------------------------------------------------------------

def wire(part):
    """(mesh, field inputs, length) of the wire with elements of a/part at its surface."""
    mesh, terminals, length = t3.wire_case(t3.WIRE["a"]/part)
    return mesh, dict(electrical_conductivity=region_conductivity(mesh, {"wire": t3.SIGMA}),
                      flux_walls=["z0", "z1", "side"], conductors={"w": Conductor("wire", terminals)}), length


def wire_values(length):
    """(R, C) in series with the wire: R its own DC resistance, damping ratio sqrt(1/2) with its DC inductance."""
    r = length/(t3.SIGMA*np.pi*t3.WIRE["a"]**2)
    own = mu_0*length/(2*np.pi)*(np.log(t3.WIRE["b"]/t3.WIRE["a"]) + 0.25)
    return r, 2*own/r**2


def wire_run(part, steps, taus=2.0, **more):
    mesh, field, length = wire(part)
    r, c = wire_values(length)
    return solve_circuit_eddy_current_3d(
        mesh, time=np.linspace(0.0, taus*t3.wire_tau(), steps + 1), circuit=Circuit([
            VoltageSource("v", "s", "0", electric_potential=1.0), Resistor("r", "s", "x", resistance=r),
            Capacitor("bank", "x", "y", capacitance=c), FieldBranch("w", "y", "0")]), **field, **more), length


def wire_exact(times, length):
    r, c = wire_values(length)

    def current(s):
        return 1/(s*(length*g3.wire_impedance_per_length(t3.WIRE["a"], t3.WIRE["b"], t3.SIGMA, s/1j) + r + 1/(s*c)))
    return np.array([t3.talbot(current, t) for t in times])


def transformer(scale):
    g = g3.TRANSFORMER
    mesh = g3.transformer_mesh(scale)
    terminals = (g3.region_faces(mesh, "wire", "z0"), g3.region_faces(mesh, "wire", "z1"))
    length = float(np.ptp(mesh.nodes[:, 2]))
    return mesh, dict(electrical_conductivity=region_conductivity(mesh, {"wire": g["sigma"]}),
                      flux_walls=["z0", "z1", "side"], conductors={"w": Conductor("wire", terminals)}), \
        curl_current_density(mesh, g3.transformer_winding_field), length


def transformer_load(length):
    g = g3.TRANSFORMER
    return 1e4*length/(g["sigma"]*np.pi*g["r_w"]**2)


def transformer_run(scale, steps=200, sense=1.0, **more):
    g = g3.TRANSFORMER
    mesh, field, density, length = transformer(scale)
    time = np.linspace(0.0, 2*mu_0*g["sigma"]*g["r_w"]**2, steps + 1)
    return solve_circuit_eddy_current_3d(mesh, time=time, coils={"c": StrandedCoil(sense*density)}, circuit=Circuit([
        VoltageSource("v", "s", "0", electric_potential=1.0), FieldBranch("w", "s", "0"), FieldBranch("c", "y", "0"),
        Resistor("r", "y", "0", resistance=transformer_load(length))]), **field, **more), length


def transformer_exact(times, length):
    """(primary, secondary) currents of the exact two-port [[Z, s M], [s M, s L]] on 1 V and the load."""
    g, load = g3.TRANSFORMER, transformer_load(length)
    mutual = g3.transformer_mutual_per_length()*length
    own = g3.transformer_self_inductance_per_length()*length

    def determinant(s):
        z = length*g3.wire_impedance_per_length(g["r_w"], g["b"], g["sigma"], s/1j)
        return z*(s*own + load) - (s*mutual)**2
    return (np.array([t3.talbot(lambda s: (s*own + load)/(s*determinant(s)), t) for t in times]),
            np.array([t3.talbot(lambda s: -mutual/determinant(s), t) for t in times]))


# -- B -------------------------------------------------------------------------------------------------------------

def _ring(p, a, b, c, d, low, high):
    """(1/2 pi r) phi_hat f(r) g(z) per ampere: f rises over (a, b), falls over (c, d), g likewise at low and high."""
    x, y, z = p.T
    r2 = np.maximum(x*x + y*y, 1e-30)
    r = np.sqrt(r2)
    f = np.clip(np.minimum((r - a)/(b - a), (d - r)/(d - c)), 0.0, 1.0)
    g = np.clip(np.minimum((z - low)/0.2, (high - z)/0.2), 0.0, 1.0)
    return (f*g/(2*np.pi*r2))[:, None]*np.stack([-y, x, 0*x], axis=1)


B_SIGMA = 5.8e7


def blocks():
    """(mesh, field inputs, {coil: density}): copper posts p, q (0.1 m square, 0.1 m apart) along z between walls."""
    base = g3.toroid_mesh(14)
    x, y = base.nodes[base.tets].mean(axis=1).T[:2]
    regions = np.zeros(base.num_tets, dtype=int)
    for k, low in ((1, -0.2), (2, 0.0)):
        regions[(np.abs(y) < 0.05) & (x > low) & (x < low + 0.1)] = k
    mesh = Mesh3D(base.nodes, base.tets, regions=regions, region_names=["air", "p", "q"],
                  tagged_faces=base.tagged_faces)
    ends = {n: (g3.region_faces(mesh, n, "z0"), g3.region_faces(mesh, n, "z1")) for n in "pq"}
    densities = {"a": curl_current_density(mesh, lambda p: _ring(p, 0.3, 0.4, 0.5, 0.6, -0.1, 0.4)),
                 "b": curl_current_density(mesh, lambda p: _ring(p, 0.3, 0.4, 0.5, 0.6, 0.2, 0.7))}
    return mesh, dict(electrical_conductivity=region_conductivity(mesh, {"p": B_SIGMA, "q": B_SIGMA}),
                      flux_walls=g3.BOX_WALLS, conductors={n: Conductor(n, ends[n]) for n in "pq"}), densities


# -- the loop in a field ramped by the walls -----------------------------------------------------------------------

def loop(n=7):
    """(mesh, density per ampere): turns around z inside the box of the toroid."""
    mesh = g3.toroid_mesh(n)

    def moment(p):
        x, y, z = p.T
        inside = np.clip(np.minimum((0.5 - np.maximum(np.abs(x), np.abs(y)))/0.2,
                                    np.minimum(z + 0.2, 0.8 - z)/0.2), 0.0, 1.0)
        return np.stack([0*x, 0*x, inside], axis=1)
    return mesh, curl_current_density(mesh, moment)


def core():
    """The loop around a copper block that fills it: (mesh, conductivity, density)."""
    mesh, density = loop()
    x, y, z = mesh.nodes[mesh.tets].mean(axis=1).T
    return mesh, np.where((np.maximum(np.abs(x), np.abs(y)) < 0.3) & (z > 0) & (z < 0.6), B_SIGMA, 0.0), density


def ramp(rate):
    """A = (-y, x, 0) rate t / 2 on the walls: a uniform field rate t along z."""
    return lambda p, t: 0.5*rate*t*np.stack([-p[:, 1], p[:, 0], 0*p[:, 0]], axis=1)


# -- identity ------------------------------------------------------------------------------------------------------

def step_identity(result, stiffness, stored=(), conductors=()):
    """(|sum|, largest step) of supplied - losses - energy change - squared dissipation over the largest energy, every
    step by its own scheme; ``stored``: (element, value, "current" or "electric_potential"); ``conductors``: the
    solid ones, whose loss is in joule_power."""
    a = result.vector_potential

    def energy(f):
        x = f(a)
        return 0.5*np.einsum("se,se->s", x, (stiffness @ x.T).T) \
            + sum(0.5*value*f(getattr(result, kind)[name])**2 for name, value, kind in stored)
    e = energy(lambda x: x)
    change, square = np.diff(e), energy(lambda x: x[1:] - x[:-1])
    g = 0.5*(e[1:] + energy(lambda x: 2*x[1:] - x[:-1]))
    second = 0.5*energy(lambda x: x[2:] - 2*x[1:-1] + x[:-2])
    bdf2 = ~result.backward_euler_step[2:]
    change[1:][bdf2] = np.diff(g)[bdf2]
    square[1:][bdf2] = second[bdf2]
    kept = {name for name, _, _ in stored} | set(result.flux_linkage) | set(conductors)
    absorbed = result.joule_power + sum((p for n, p in result.electric_power.items() if n not in kept), 0*result.time)
    rest = -result.time[1]*absorbed[1:] - change - square
    return float(abs(np.sum(rest))/np.max(e)), float(np.max(np.abs(rest))/np.max(e))
