# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Duct ports for 3D sound: scattering matrix and transmission loss of silencers and duct parts, exp(-i omega t).

A port is a flat end of the mesh behind which a rigid straight duct of the same section goes on for ever, filled with the same gas. The section's
modes, -div grad phi_n = kappa_n^2 phi_n with a rigid rim, are those of the port's own elements, all of them. Mode n runs with k_n = sqrt(k^2 - kappa_n^2), Im k_n >= 0,
so with an incoming wave a phi_m the port has

    (1/rho) dp/dn = sum_n (i k_n / rho) p_n phi_n - 2 (i k_m / rho) a phi_m,      p_n = int p phi_n / int phi_n^2,

a dense symmetric block on its nodes. Nothing is cut off: fields that do not travel leave through it as well, so a port may stand next to a change of section."""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh

from ._duct_sections import section_matrices
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from .acoustics3d import DrivenSystem
from .core.checks import refuse_live
from .mesh3d import face_owners

__all__ = ["AcousticPorts3DResult", "PortCutOnWarning", "solve_acoustic_ports_3d"]

#: relative distance of the wavenumber from a cut-on of the mesh below which the solve is refused, and at least warned
SINGULAR, NEAR = 1e-6, 2e-3
#: the estimated error of the pressure by the cells from which it is reported: the scattering matrix was then off by 6 to 13 %, most of it in phase
CELLS = 0.03
#: modes whose kappa differ by less than this share are reported as one group
ALIKE = 1e-3
#: the angle between a port and the walls beside it may differ from 90 degrees by so much
SQUARE = np.sin(np.radians(0.1))
#: the most nodes on all ports together: with 4,800 a frequency took 40 s and 3 GB on one core, for the ports alone
MOST_NODES = 5000


class PortCutOnWarning(UserWarning):
    """A frequency lies so close to the cut-on of a port's mode that the mesh may count the mode on the wrong side; the result is unchanged."""


@dataclass(frozen=True, eq=False)
class AcousticPorts3DResult(ResultSurface):
    """What a duct part does to the waves of its ports. F frequencies, M modes: those of every port that travel at the highest frequency, port after
    port, in each by ascending cut-on.

    port_names; mode_port (M,): the number of each mode's port; mode_number (M,): its number there, 0 the plane wave; mode_group (M,): equal for modes of
    one port whose cut-ons differ by less than 1e-3, whose split among them depends on the choice of the pair; cut_on_frequency (M,) Hz.
    scattering_matrix (F, M, M): [f, n, m], the amplitude of the outgoing mode n over that of the incoming m, at the planes of the ports, scaled so that its squared modulus is power over
    power; nan where a mode does not travel. absorbed_power_fraction (F, M): what absorbers, layers and faces with an impedance take of the incoming power of m, from their own
    loss. power_balance_error (F, M): 1 less that and all outgoing power; it does not show the error of the mesh. wave_speed_error (F,): as in AcousticPressure3DResult, the largest
    of the incoming modes.
    acoustic_pressure (F, N) Pa for ``incident`` with a mean square of 1 Pa^2 over its port, or None; node_origin (N,): the mesh's node behind each value with interior_impedances."""
    frequency: np.ndarray
    port_names: tuple
    mode_port: np.ndarray
    mode_number: np.ndarray
    mode_group: np.ndarray
    cut_on_frequency: np.ndarray
    scattering_matrix: np.ndarray
    absorbed_power_fraction: np.ndarray
    power_balance_error: np.ndarray
    wave_speed_error: np.ndarray
    acoustic_pressure: np.ndarray = None
    node_origin: np.ndarray = None

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "cut_on_frequency": "Hz", "scattering_matrix": "1", "absorbed_power_fraction": "1", "power_balance_error": "1", "wave_speed_error": "1",
                              "acoustic_pressure": "Pa"})

    def mode(self, port, number=0):
        """The place of a port's mode in the M modes."""
        if port not in self.port_names:
            raise ValueError(f"unknown port {port!r}; the ports are {list(self.port_names)}")
        found = np.flatnonzero((self.mode_port == self.port_names.index(port)) & (self.mode_number == number))
        if not len(found):
            raise ValueError(f"mode {number} of port {port!r} does not travel at any of the frequencies")
        return int(found[0])

    def transmission_loss(self, inlet, outlet, number=0):
        """(F,) dB: 10 log10 of the incoming power of the inlet's mode ``number`` over the power that leaves through the outlet in all its modes."""
        column = self.scattering_matrix[:, self.mode_port == self.port_names.index(self.port_names[self.mode_port[self.mode(outlet)]]), self.mode(inlet, number)]
        with np.errstate(divide="ignore"):
            loss = -10 * np.log10(np.nansum(np.abs(column) ** 2, axis=1))
        return np.where(np.isnan(column).all(axis=1), np.nan, loss)


class _Port:
    """The section of one port: its nodes, modes and frame."""

    def __init__(self, tag, system):
        self.tag, name = tag, f"ports: {tag!r}"
        linear = system.linear
        self.faces = system.faces(tag, "ports")
        self.nodes, local = np.unique(self.faces, return_inverse=True)
        local = local.reshape(self.faces.shape)
        points = system.nodes[self.nodes]
        corner = points[local[:, :3]]
        normal = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
        total = normal.sum(axis=0)
        self.normal = total/np.linalg.norm(total)
        extent = float(np.ptp(points, axis=0).max())
        if np.ptp(points @ self.normal) > 1e-6*extent:
            raise ValueError(f"{name} is not flat")
        edges, count = np.unique(np.sort(self.faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0, return_counts=True)
        links = sp.coo_matrix((np.ones(2*len(local)), (np.repeat(local[:, 0], 2), local[:, 1:3].ravel())), shape=(len(points),)*2)
        if len(np.unique(sp.csgraph.connected_components(links, directed=False)[1][local[:, 0]])) > 1:
            raise ValueError(f"{name} is in several pieces: give each opening a port of its own")
        self._beside(name, system, edges[count == 1])
        owner = face_owners(linear.tets, linear.num_nodes, self.faces[:, :3])[0].max(axis=1)//4
        gas = np.unique(np.stack([system.rho[owner], system.c[owner]], axis=1), axis=0)
        touching = np.isin(system.cells, self.nodes).any(axis=1)
        for region, (cells, *_fluid) in system.fluids.items():
            if touching[cells].any():
                raise ValueError(f"{name} touches the absorber {region!r}: its modes are those of a rigid duct with one gas and no loss. Let the duct go on for a piece without the absorber")
        for region in system.narrow:
            if touching[system.region(region)].any():
                raise ValueError(f"{name} touches the narrow region {region!r}: its modes are those of a gas without loss")
        if system.cut is not None and (np.bincount(system.cut.origin)[system.cut.origin[self.nodes]] > 1).any():
            raise ValueError(f"{name} touches a layer of interior_impedances")
        if len(gas) > 1:
            raise ValueError(f"{name} lies before more than one gas")
        self.density, self.speed = map(float, gas[0])
        self.stiffness, self.mass = section_matrices(points, local)
        square, shape = eigh(self.stiffness.toarray(), self.mass.toarray())
        self.kappa2 = np.where(np.arange(len(square)) == 0, 0.0, np.clip(square, 0, None))
        self.area = float(self.mass.sum())
        # how far the elements put a kappa off: (kappa h)^4/1440 or (kappa h)^2/24
        longest = np.linalg.norm(corner - np.roll(corner, 1, axis=1), axis=2).max()
        self.error = lambda kappa: (kappa*longest)**4/1440 if self.faces.shape[1] == 6 else (kappa*longest)**2/24
        self.points, self.local = points, local
        self.shape, self.group = self._ordered(shape)
        self.weighted = self.mass @ self.shape

    def _beside(self, name, system, rim):
        """The walls that meet the rim stand square on the port and are rigid."""
        linear, limited = system.linear, {tag: np.unique(np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0) for tag, (faces, _z) in system.impedance.items()}
        size = system.linear.num_nodes
        key = rim[:, 0]*size + rim[:, 1]
        for tag, edges in limited.items():
            if np.isin(edges[:, 0]*size + edges[:, 1], key).any():
                raise ValueError(f"{name} meets the face {tag!r}, which has an impedance: its modes are those of a duct with rigid sides")
        every, both = linear.faces()
        walls = every[both == 1]
        side = np.sort(walls[:, [[0, 1], [1, 2], [2, 0]]], axis=2)
        mine = np.isin(side[..., 0]*size + side[..., 1], key).any(axis=1) & ~np.isin(walls, self.nodes).all(axis=1)
        p = linear.nodes[walls[mine]]
        n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        lean = np.abs(n @ self.normal)/np.linalg.norm(n, axis=1)
        lean = lean[lean < np.sqrt(1 - SQUARE**2)]                             # a wall in the plane of the port: an opening in a flat end
        if len(lean) and lean.max() > SQUARE:
            raise ValueError(f"{name}: a wall beside it is {np.degrees(np.arcsin(lean.max())):.2g} degrees off the direction of the duct: end the mesh with a straight piece")

    def _ordered(self, shape):
        """The modes in the documented basis and with the documented sign, and the number of each mode's group."""
        kappa = np.sqrt(self.kappa2)
        lengths = np.linalg.norm(np.eye(3) - np.outer(self.normal, self.normal), axis=1)
        first = np.eye(3)[int(np.argmax(lengths > lengths.max() - 1e-6))]
        self.first = first - (first @ self.normal)*self.normal
        self.first /= np.linalg.norm(self.first)
        second = np.cross(self.normal, self.first)                             # both ways round for two ports that face each other: its largest part is positive
        self.second = second if second[int(np.argmax(np.abs(np.round(second, 9))))] > 0 else -second
        middle = (self.mass @ self.points).sum(axis=0)/self.area
        u, v = (self.points - middle) @ self.first, (self.points - middle) @ self.second
        apart = np.diff(kappa) > ALIKE*np.maximum(kappa[1:], 1e-300)
        group = np.concatenate([[0], np.cumsum(apart)])
        slope = self._slopes_along(self.first)
        place = self._at(middle + 0.9*u.max()*self.first)
        far = int(np.argmax(np.round((u + 0.618*v)/np.ptp(u), 9)))
        shape = shape.copy()
        for number in np.unique(group[:400]):
            mine = np.flatnonzero(group == number)
            part = shape[:, mine]
            if len(mine) > 1:                                                # by the share of the slope along the first direction, the largest first
                value, turn = np.linalg.eigh(-(part.T @ (slope @ part)))
                part = part @ turn
                if len(mine) == 2 and value[1] - value[0] < ALIKE*abs(value).max():   # alike: the first has the whole value at the point, the other none
                    a, b = place @ part
                    if np.hypot(a, b) > 0:
                        part = part @ np.array([[a, -b], [b, a]])/np.hypot(a, b)
            sign = np.where(part[far] < 0, -1.0, 1.0)
            shape[:, mine] = part*sign
        return shape, group

    def _slopes_along(self, direction):
        """int (d phi_i / du) (d phi_j / du)."""
        return section_matrices(self.points, self.local, along=direction)[0]

    def _at(self, point):
        """(N,) weights of the nodes' values in the value at ``point``."""
        corner = self.points[self.local[:, :3]]
        one, two, to = corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0], point - corner[:, 0]
        a, b, c, d, e = (np.einsum("fd,fd->f", x, y) for x, y in ((one, one), (one, two), (two, two), (to, one), (to, two)))
        s, t = (c*d - b*e)/(a*c - b*b), (a*e - b*d)/(a*c - b*b)
        lam = np.stack([1 - s - t, s, t], axis=1)
        best = int(np.argmax(lam.min(axis=1)))
        lam = lam[best]
        value = lam if self.local.shape[1] == 3 else np.concatenate([lam*(2*lam - 1), 4*lam*np.roll(lam, -1)])
        out = np.zeros(len(self.points))
        out[self.local[best]] = value
        return out

    def along(self, omega):
        """k_n of every mode."""
        k = np.sqrt((omega/self.speed)**2 - self.kappa2 + 0j)
        return np.where(k.imag < 0, -k, k)

    def check(self, frequency):
        kappa, k = np.sqrt(self.kappa2[1:]), 2*np.pi*frequency/self.speed
        near = int(np.argmin(np.abs(kappa - k))) if len(kappa) else None
        if near is None:
            return
        apart, cut = abs(k/kappa[near] - 1), kappa[near]*self.speed/2/np.pi
        if apart < SINGULAR:
            raise ValueError(f"frequency: {frequency:.8g} Hz is the cut-on of mode {near + 1} of port {self.tag!r} on this mesh, where the mode carries no power")
        if apart < max(NEAR, self.error(kappa[near])):
            warnings.warn(f"{frequency:.6g} Hz is within {100*apart:.2g} % of the cut-on of mode {near + 1} of port {self.tag!r}, {cut:.6g} Hz on this mesh: "
                          "the mode may be counted on the wrong side of it, and the scattering matrix and the powers change fast there. Refine the port or move the frequency",
                          PortCutOnWarning, stacklevel=4)


def solve_acoustic_ports_3d(mesh, *, frequency, mass_density, speed_of_sound, ports, incident=None, specific_acoustic_impedance=None, narrow_regions=None,
                            porous_regions=None, interior_impedances=None):
    """The scattering matrix of a duct part between its ``ports``, with all their modes that travel.

    mesh: QuadraticMesh3D or Mesh3D. frequency (Hz): one or a sequence. ports: names of exterior face tags; each is flat, in one piece, square to
    the rigid walls beside it, and lies before one gas without loss. incident: None, or (port, mode number) of the wave whose pressure field is
    returned. mass_density, speed_of_sound, specific_acoustic_impedance, narrow_regions, porous_regions and interior_impedances as in
    ``solve_acoustic_pressure_3d``; no MovingFrame. Every other exterior face is rigid. Returns an AcousticPorts3DResult. PortCutOnWarning close to a cut-on."""
    refuse_text("frequency", frequency)
    refuse_live(frequency, "frequency")
    f = np.atleast_1d(np.asarray(frequency, dtype=float))
    if f.ndim != 1 or not len(f) or not np.all(np.isfinite(f) & (f > 0)):
        raise ValueError("frequency must be a positive number or a sequence of them")
    if isinstance(ports, (str, Mapping)) or not len(tuple(ports)) or len(set(ports)) != len(tuple(ports)):
        raise ValueError("ports must be a sequence of different names of exterior faces")
    ports = tuple(ports)
    for tag in ports:
        if tag in (specific_acoustic_impedance or {}):
            raise ValueError(f"ports: {tag!r} has a specific_acoustic_impedance as well")
    given = dict(mass_density=mass_density, speed_of_sound=speed_of_sound, specific_acoustic_impedance=specific_acoustic_impedance, narrow_regions=narrow_regions,
                 porous_regions=porous_regions, interior_impedances=interior_impedances, taken=dict.fromkeys(ports, "ports"))
    system = DrivenSystem(mesh, frequency=f[0], **given)
    size = sum(len(np.unique(system.faces(tag, "ports"))) for tag in ports)
    if size > MOST_NODES:
        raise ValueError(f"ports: they hold {size:,} nodes together, more than the {MOST_NODES:,} that their dense blocks allow: use larger faces on them")
    sections = [_Port(tag, system) for tag in ports]
    last = np.concatenate([s.nodes for s in sections])
    if len(np.unique(last)) != len(last):
        raise ValueError("ports: two of them touch each other")
    highest = 2*np.pi*f.max()
    kept = [int((np.sqrt(s.kappa2) < highest/s.speed).sum()) for s in sections]
    port, number = np.repeat(np.arange(len(ports)), kept), np.concatenate([np.arange(n) for n in kept])
    many = len(port)
    scattering = np.full((len(f), many, many), complex(np.nan, np.nan))
    absorbed, balance, cells = np.full((len(f), many), np.nan), np.full((len(f), many), np.nan), np.zeros(len(f))
    source, field = None, None
    if incident is not None:
        if not isinstance(incident, (tuple, list)) or len(incident) != 2 or incident[0] not in ports:
            raise ValueError(f"incident must be (a port of {list(ports)}, the number of a mode)")
        source = np.flatnonzero((port == ports.index(incident[0])) & (number == incident[1]))
        if not len(source):
            raise ValueError(f"incident: mode {incident[1]!r} of port {incident[0]!r} does not travel at any of the frequencies")
        source, field = int(source[0]), np.full((len(f), len(system.nodes)), complex(np.nan, np.nan))
    for i, value in enumerate(f):
        if i:
            order = system.elimination
            system = DrivenSystem(mesh, frequency=value, **given)
            system.elimination = order
        omega, rows, columns, blocks, start = 2*np.pi*value, [], [], [], 0
        loads, scale = np.zeros((len(system.nodes), many), dtype=complex), np.full(many, np.nan)
        for j, s in enumerate(sections):
            s.check(value)
            k = s.along(omega)/s.density
            rows.append(np.repeat(s.nodes, len(s.nodes)))
            columns.append(np.tile(s.nodes, len(s.nodes)))
            block = (s.weighted*(1j*k)) @ s.weighted.T
            blocks.append(((block + block.T)/2).ravel())
            travels = np.flatnonzero(k[:kept[j]].real > 0)
            scale[start + travels] = np.sqrt(k[travels].real)                # the power of an amplitude A of a mode with int phi^2 = 1 is k |A|^2 / (2 rho omega)
            loads[np.ix_(s.nodes, start + travels)] = -2j*k[travels]*s.weighted[:, travels]/scale[start + travels]
            start += kept[j]
        block = sp.coo_matrix((np.concatenate(blocks), (np.concatenate(rows), np.concatenate(columns))), shape=(len(system.nodes),)*2).tocsr()
        on = np.flatnonzero(~np.isnan(scale))
        pressure = system.solve(block, last, loads[:, on])
        if not np.all(np.isfinite(pressure)):
            raise ValueError(f"the solve gave no finite field at {value:.6g} Hz")
        out, start = np.zeros((many, len(on)), dtype=complex), 0
        for j, s in enumerate(sections):
            out[start:start + kept[j]] = s.weighted[:, :kept[j]].T @ pressure[s.nodes]
            start += kept[j]
        out[on, np.arange(len(on))] -= 1/scale[on]
        scattering[i][np.ix_(on, on)] = out[on]*scale[on, None]
        with warnings.catch_warnings(record=True) as caught:                  # of all incoming modes the one that the cells serve worst speaks
            warnings.simplefilter("always")
            cells[i] = max(system.cells_error(pressure[:, column], stacklevel=1, limit=CELLS) for column in range(len(on)))
        if caught:
            worst = max((w.message for w in caught), key=lambda message: getattr(message, "error", 0.0))
            warnings.warn(worst, stacklevel=2)
        for column, m in enumerate(on):
            absorbed[i, m] = 2*omega*sum(system.dissipation(pressure[:, column], column))
        balance[i, on] = 1 - absorbed[i, on] - (np.abs(scattering[i][np.ix_(on, on)])**2).sum(axis=0)
        if source is not None and source in on:
            field[i] = pressure[:, int(np.flatnonzero(on == source)[0])]*scale[source]*np.sqrt(sections[port[source]].area)
    cut_on = np.concatenate([np.sqrt(s.kappa2[:n])*s.speed/2/np.pi for s, n in zip(sections, kept)])
    arrays = (f.copy(), port, number, np.concatenate([s.group[:n] for s, n in zip(sections, kept)]), cut_on, scattering, absorbed, balance, cells)
    origin = None if system.cut is None else system.cut.origin
    for array in (*arrays, field, origin):
        if array is not None:
            array.flags.writeable = False
    return AcousticPorts3DResult(arrays[0], ports, *arrays[1:], field, origin)
