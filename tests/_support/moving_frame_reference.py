"""Closed forms and cases for the moving frame of a porous absorber, from Biot's own displacement form (Biot 1956; the notation of
Allard and Atalla), so that a wrong coefficient of the displacement-pressure form of ``galerkin._moving_frame2d`` shows.

exp(-i omega t); u the frame's displacement, U the pore air's, z into the layer. Partial stresses s_frame = [(P - 2N) div u +
Q div U] I + 2 N e(u), -phi p = Q div u + R div U; momentum div s_frame = -w^2 (r11 u + r12 U), grad(-phi p) = -w^2 (r12 u + r22 U).
Rigid grains: P = 4N/3 + Kb + (1 - phi)^2 Kf / phi, Q = (1 - phi) Kf, R = phi Kf; r12 = -phi rho0 (a - 1), r11 = rho1 - r12, r22 = phi
rho0 - r12, a the dynamic tortuosity and Kf the bulk modulus of the air in the pores, both written out below from the Johnson and
Champoux-Allard formulas and not taken from ``porous_reference``."""
from dataclasses import dataclass, replace

import numpy as np

from porous_reference import MM, Foam, with_regions
from thermoviscous_meshes import grid_mesh


@dataclass(frozen=True)
class Frame:
    """A foam with the bulk density of its dry frame, and the frame's Young's modulus, loss factor and Poisson's ratio."""
    foam: Foam
    young: float
    loss: float
    poisson: float

    def with_(self, **changes):
        return replace(self, **changes)


#: Doutres, Dauchez, Genevaux, Dazel, Acta Polytechnica 48(3), 2008 (arXiv 0810.3126), table 1, measured; E at 5 Hz
FIBROUS = Frame(Foam(0.95, 23e3, 1.0, 54.1e-6, 162.3e-6, None, 58.0), 17e3, 0.1, 0.0)
STIFF = Frame(Foam(0.97, 57e3, 1.54, 24.6e-6, 73.8e-6, None, 46.0), 214e3, 0.115, 0.3)


def air_in_pores(foam, air):
    w, j = air.omega, 1j                                                    # exp(+j w t) as printed, conjugated at the end
    g = np.sqrt(1 + 4j * foam.turn ** 2 * air.eta * air.rho * w / (foam.sigma * foam.viscous * foam.phi) ** 2)
    tortuosity = foam.turn + foam.sigma * foam.phi * g / (j * w * air.rho)
    gamma = 1 + air.c ** 2 / (air.cp * air.t0)
    prandtl = air.eta * air.cp / air.kappa
    x = 8 * air.eta / (j * foam.thermal ** 2 * prandtl * w * air.rho) * np.sqrt(
        1 + 1j * air.rho * w * prandtl * foam.thermal ** 2 / (16 * air.eta))
    return np.conj(tortuosity), np.conj(air.rho * air.c ** 2 / (gamma - (gamma - 1) / (1 + x)))


def layer(m, L, air, kx=0.0, film=None, wall=False, cloth=None, plate=None, glued=True):
    """(p / v at the face, {(where, what): amplitude for p = 1 at the face}) of a layer that is bonded to a hard wall, for fields like
    exp(i ``kx`` x). ``film``: kg/m^2 of an airtight limp sheet bonded to its face. With ``wall``: |v at the face / v of the wall|^2 of a
    wall that vibrates along z with free air (rho c) in front. ``cloth`` (R in Pa s/m, kg/m^2): glued to the face, it moves with the frame, the air
    passes it relative to the frame and the frame carries the pressure difference and its mass. ``plate``: Z in Pa s/m of a layer at rest before the
    face, which is ``glued`` to it, or free with a gap between them. Both are p / v outside of them."""
    phi, w = m.foam.phi, air.omega
    tortuosity, kf = air_in_pores(m.foam, air)
    e = m.young * (1 - 1j * m.loss)
    n, kb = e / (2 * (1 + m.poisson)), e / (3 * (1 - 2 * m.poisson))
    p, q, r = 4 * n / 3 + kb + (1 - phi) ** 2 * kf / phi, (1 - phi) * kf, phi * kf
    r12 = -phi * air.rho * (tortuosity - 1)
    r11, r22 = m.foam.frame - r12, phi * air.rho - r12
    squares, ratio = np.linalg.eig(np.linalg.solve(np.array([[p, q], [q, r]]), w ** 2 * np.array([[r11, r12], [r12, r22]])))
    columns = []

    def wave(k3, frame, fluid):                                             # amplitudes of (x, z)
        (ux, uz), (vx, vz) = frame, fluid
        du, dv = 1j * (kx * ux + k3 * uz), 1j * (kx * vx + k3 * vz)
        szz, sxz, sf = (p - 2 * n) * du + q * dv + 2 * n * 1j * k3 * uz, n * 1j * (k3 * ux + kx * uz), q * du + r * dv
        near, far = (1.0, np.exp(1j * k3 * L)) if k3.imag >= 0 else (np.exp(-1j * k3 * L), 1.0)      # decays from its own face
        columns.append([szz * near, sxz * near, sf * near, ux * far, uz * far, vz * far, ((1 - phi) * uz + phi * vz) * near,
                        ux * near, uz * near, vz * near])

    for k2, (a, b) in zip(squares, ratio.T):
        k3 = np.sqrt(k2 - kx ** 2 + 0j)
        for s in (k3, -k3):
            wave(s, (a * kx, a * s), (b * kx, b * s))
    drag = -r12 / r22
    k3 = np.sqrt(w ** 2 * (r11 - r12 ** 2 / r22) / n - kx ** 2 + 0j)
    for s in (k3, -k3):
        wave(s, (s, -kx + 0j), (drag * s, -drag * kx))
    a = np.array(columns).T
    solve = lambda rows, right: np.linalg.solve(np.array(rows) / np.abs(rows).max(axis=1)[:, None], np.array(right) / np.abs(rows).max(axis=1))
    if wall:                                                                # p = i w rho0 c W of the sound that leaves
        load = 1j * w * air.rho * air.c * a[6]
        return abs(a[6] @ solve([a[0] + (1 - phi) * load, a[1], a[2] + phi * load, a[3], a[4], a[5]], [0, 0, 0, 0, 1, 1])) ** 2
    if cloth is not None:
        resistance, mass = cloth
        x = solve([a[0] + a[2] + w ** 2 * mass * a[8], a[1] + w ** 2 * mass * a[7], -a[2] / phi - 1j * w * resistance * (a[6] - a[8]), a[3], a[4], a[5]],
                  [-1, 0, 1, 0, 0, 0])
        return 1 / (-1j * w * (a[6] @ x)), (a[7] @ x, a[8] @ x)
    if plate is not None:                                                    # a free frame carries no stress of its own: S = s_frame + (1 - phi) p
        face = [a[7], a[8]] if glued else [a[1], a[0] - (1 - phi) * a[2] / phi]
        x = solve([*face, -a[2] / phi - 1j * w * plate * a[6], a[3], a[4], a[5]], [0, 0, 1, 0, 0, 0])
        return 1 / (-1j * w * (a[6] @ x)), (a[7] @ x, a[8] @ x)
    if film is None:
        x = solve(a[:6], [-(1 - phi), 0, -phi, 0, 0, 0])
        return 1 / (-1j * w * (a[6] @ x)), (a[7] @ x, a[8] @ x)
    # frame and air move with the sheet, and the whole stress of the layer pulls it against the pressure 1 outside
    x = solve([a[0] + a[2] + w ** 2 * film * a[8], a[1] + w ** 2 * film * a[7], a[9] - a[8], a[3], a[4], a[5]], [-1, 0, 0, 0, 0, 0])
    return 1 / (-1j * w * (a[8] @ x)), (a[7] @ x, a[8] @ x)


def lined_duct(thickness, gas, height, cells, rows):
    """A strip along y: ``gas`` metres of gas, then the layer, ``cells`` = (in the gas, in the layer) elements and ``rows`` across
    ``height``. Tags bottom, top, left:gas, left:foam, right:gas, right:foam, face, and every edge of the bottom ``drive:i``."""
    y = np.concatenate([np.linspace(0, gas, cells[0] + 1), gas + np.linspace(0, thickness, cells[1] + 1)[1:]])
    mesh = with_regions(grid_mesh(np.linspace(0, height, rows + 1), y), ["gas", "foam"], lambda c: (c[:, 1] > gas).astype(int),
                        split=("left", "right"))
    on = np.flatnonzero(np.abs(mesh.nodes[:, 1] - gas) < 1e-12)
    on = on[np.argsort(mesh.nodes[on, 0])]
    mesh.boundary_edges["face"] = np.column_stack([on[:-1], on[1:]])
    bottom = np.asarray(mesh.boundary_edges["bottom"])
    bottom = bottom[np.argsort(mesh.nodes[bottom, 0].mean(axis=1))]
    mesh.boundary_edges.update({f"drive:{i}": bottom[i:i + 1] for i in range(len(bottom))})
    return mesh


def through_gas(z, length, air, kx=0.0):
    """The impedance p / v ``length`` further on in the gas, from ``z`` = p / v (v towards the layer), for fields like exp(i kx x)."""
    k = np.sqrt((air.omega / air.c) ** 2 - kx ** 2 + 0j)
    own, turn = air.omega * air.rho / k, -1j * np.tan(k * length)
    return (z - own * turn) / (1 - z * turn / own)


def corner(cells=1):
    """V8: 60 x 40 mm of gas with 20 x 20 mm of foam in the far lower corner, elements of 4 mm / ``cells``."""
    return with_regions(grid_mesh(np.linspace(0, 60 * MM, 15 * cells + 1), np.linspace(0, 40 * MM, 10 * cells + 1)), ["gas", "foam"],
                        lambda c: ((c[:, 0] > 40 * MM) & (c[:, 1] < 20 * MM)).astype(int), split=("right", "bottom"))
