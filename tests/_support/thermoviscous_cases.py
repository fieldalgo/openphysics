"""Duct cases of the thermoviscous acoustics tests: meshes, station extraction and segment dissipation."""
from dataclasses import dataclass
import warnings

import numpy as np

from galerkin import _thermoviscous2d as kernel
from galerkin.mesh import Mesh
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics, solve_thermoviscous_acoustics
from thermoviscous_meshes import graded, grid_mesh
from thermoviscous_reference import errors_of, low_reduced_frequency

_G, _W = np.polynomial.legendre.leggauss(4)
_G, _W = (_G + 1) / 2, _W / 2


def halved(x):
    return np.sort(np.concatenate([x, (x[1:] + x[:-1]) / 2]))


@dataclass
class Duct:
    """x is the distance from the centre plane (slip) or the axis, the wall is ``right``, the wave runs along y. The
    stations are at y0, y0 + d, y0 + 2 d with d = 1 / |K| and y0 >= 8 a from both ends."""
    shape: str
    a: float
    air: object
    wall_ratio: float = 0.5
    axial: float = 0.05
    wall_refinements: int = 0
    refinements: int = 0
    layer: bool = False
    adiabatic: bool = False

    def __post_init__(self):
        air, a = self.air, self.a
        thin = min(air.delta_v, air.delta_t)
        self.k0, self.z0 = low_reduced_frequency(self.shape, a, air)
        self.d = 1 / abs(self.k0)
        y0 = 8 * a
        cells = lambda length, least: max(least, int(np.ceil(length / (self.axial * self.d) - 1e-9)))
        end, span = cells(y0, 12), cells(2 * self.d, 2)
        span += span % 2
        x = np.linspace(0, a, 5) if self.layer else graded(a, self.wall_ratio * thin, 1.5, 5 * thin)
        y = np.concatenate([np.linspace(0, y0, end + 1), y0 + np.linspace(0, 2 * self.d, span + 1)[1:],
                            y0 + 2 * self.d + np.linspace(0, y0, end + 1)[1:]])
        for _ in range(self.wall_refinements + self.refinements):
            x = halved(x)
        for _ in range(self.refinements):
            y = halved(y)
        self.x, self.y = x, y
        self.stations = [y0 + n * self.d for n in range(3)]
        self.mesh = grid_mesh(x, y)

    def solve(self):
        args = dict(self.air.arguments(self.layer), prescribed_acoustic_pressure={"bottom": 1.0},
                    specific_acoustic_impedance={"top": complex(self.z0)},
                    coordinate_system="axisymmetric" if self.shape == "circle" else "cartesian")
        if self.shape == "slit":
            args["slip_walls"] = ("left",)
        if self.adiabatic:
            args["adiabatic_walls"] = ("right",)
        self.result = (solve_boundary_layer_acoustics if self.layer else solve_thermoviscous_acoustics)(self.mesh,
                                                                                                         **args)
        return self

    def _means(self, y):
        """The section means of p and of the axial velocity at a mesh line."""
        mesh, r = self.mesh, self.result
        on = np.flatnonzero(np.abs(mesh.nodes[:, 1] - y) < 1e-9 * self.y[-1])
        on = on[np.argsort(mesh.nodes[on, 0])]
        x, a, b = mesh.nodes[on, 0], on[:-1], on[1:]
        mids = {tuple(e): len(mesh.nodes) + i for i, e in enumerate(r.edges.tolist())}
        m = np.array([mids[min(i, j), max(i, j)] for i, j in zip(a.tolist(), b.tolist())])
        at = x[:-1, None] + np.diff(x)[:, None] * _G
        w = np.diff(x)[:, None] * _W * (at if self.shape == "circle" else 1.0)
        quad = np.stack([(1 - _G) * (1 - 2 * _G), _G * (2 * _G - 1), 4 * _G * (1 - _G)])
        p2 = lambda v: v[a, None] * quad[0] + v[b, None] * quad[1] + v[m, None] * quad[2]
        p = r.acoustic_pressure
        p = p2(p) if self.layer else p[a, None] * (1 - _G) + p[b, None] * _G
        u = None if self.layer else np.sum(w * p2(r.particle_velocity[:, 1])) / np.sum(w)
        return np.sum(w * p) / np.sum(w), u

    def extract(self):
        """(K, Zc): K from cos(K d) = (p1 + p3) / (2 p2) on the branch Re K > 0."""
        (p1, _), (p2, u2), (p3, _) = (self._means(y) for y in self.stations)
        wave = np.arccos((p1 + p3) / (2 * p2)) / self.d
        wave = wave if wave.real > 0 else -wave
        e = np.exp(1j * wave * 2 * self.d)
        self.backward = (p3 - p1 * e) / (1 / e - e)
        self.forward = p1 - self.backward
        half = np.exp(1j * wave * self.d)
        return wave, None if self.layer else (self.forward * half - self.backward / half) / u2

    def dissipation(self):
        """(viscous, thermal) between the first and the last station, from the solver's fields on those elements."""
        mesh, r, air = self.mesh, self.result, self.air
        centre = mesh.nodes[mesh.triangles][:, :, 1].mean(axis=1)
        inside = mesh.triangles[(centre > self.stations[0]) & (centre < self.stations[2])]
        used, tri = np.unique(inside, return_inverse=True)
        part = Mesh(mesh.nodes[used], tri.reshape(-1, 3), {})
        b = kernel.Boundary(part, self.shape == "circle", {}, ())
        mids = {tuple(e): len(mesh.nodes) + i for i, e in enumerate(r.edges.tolist())}
        dofs = np.concatenate([used, [mids[tuple(e)] for e in used[b.space.edges].tolist()]])
        vol = kernel._volume(b)
        viscous = kernel._viscous(b, vol, air.eta, air.eta_b)
        _mass, stiff = kernel._scalar_matrices(b, vol)
        u = r.particle_velocity[dofs].T.ravel()
        return (0.5 * kernel._energy(u, viscous),
                0.5 * air.kappa / air.t0 * kernel._energy(r.temperature_change[dofs], stiff))


errors = errors_of


def polar_mesh(inner, outer, n):
    """The half annulus r = R sin t, z = R cos t, 0 <= t <= pi: ``n`` cells across, 3 n round; tags ``inner``,
    ``outer``."""
    radius, angle = np.linspace(inner, outer, n + 1), np.linspace(0, np.pi, 3 * n + 1)
    sin = np.sin(angle)
    sin[[0, -1]] = 0.0
    nodes = np.array([(q * s, q * c) for s, c in zip(sin, np.cos(angle)) for q in radius])
    i, j = (v.ravel() for v in np.meshgrid(np.arange(n), np.arange(3 * n), indexing="ij"))
    a = j * (n + 1) + i
    tri = np.concatenate([np.stack([a, a + 1, a + n + 2], 1), np.stack([a, a + n + 2, a + n + 1], 1)])
    start = np.arange(3 * n) * (n + 1)
    return Mesh(nodes, tri, {}, {"inner": np.stack([start, start + n + 1], 1),
                                 "outer": np.stack([start + n, start + 2 * n + 1], 1)})


def resonator_mesh(layer, refinements=0):
    """Half of a planar Helmholtz resonator in metres: cavity 10 x 20 mm, neck 1.15 mm x 5 mm on top; ``left`` is the
    symmetry line and ``top`` the neck's outer end. The wall cells are ``layer`` high."""
    def between(a, b, low, high):
        """Points from a to b, graded towards the ends that are walls."""
        if low and high:
            half = graded((b - a) / 2, layer, 1.5, 1e-3)
            return np.concatenate([a + (b - a) / 2 - half[::-1], a + (b - a) / 2 + half[1:]])
        points = graded(b - a, layer, 1.5, 1e-3)
        return a + points if high else b - points[::-1]

    neck, wide, tall, end = 1.15e-3, 10e-3, 20e-3, 25e-3
    x = np.concatenate([between(0, neck, False, True), between(neck, wide, True, True)[1:]])
    y = np.concatenate([between(0, tall, True, True), between(tall, end, True, False)[1:]])
    for _ in range(refinements):
        x, y = halved(x), halved(y)
    centre = np.meshgrid((x[1:] + x[:-1]) / 2, (y[1:] + y[:-1]) / 2, indexing="ij")
    return grid_mesh(x, y, (centre[1] < tall) | (centre[0] < neck))


def back_wall_pressure(mesh, pressure):
    """The mean pressure on the cavity's back wall y = 0."""
    on = np.flatnonzero(mesh.nodes[:, 1] == 0.0)
    on = on[np.argsort(mesh.nodes[on, 0])]
    x, p = mesh.nodes[on, 0], pressure[on]
    return np.sum((p[1:] + p[:-1]) / 2 * np.diff(x)) / (x[-1] - x[0])


def resonance(frequency, pressure):
    """(resonant frequency, Q) from the complex zero of a quadratic fitted to 1 / p."""
    frequency = np.asarray(frequency)
    middle, half = frequency.mean(), np.ptp(frequency) / 2
    zeros = np.roots(np.polyfit((frequency - middle) / half, 1 / np.asarray(pressure), 2)) * half + middle
    zero = zeros[np.argmin(np.abs(zeros - middle))]
    return zero.real, zero.real / (2 * abs(zero.imag))


def slit_wall_loss(end_cell, air, cells=24):
    """(wall loss in W/m, end ratio, messages) of a 1 x 20 mm slit whose axial cells start ``end_cell`` long at both ends,
    grow by at most 1.5 and are at most 0.5 mm; graded to both walls."""
    half = graded(10e-3, end_cell, 1.5, 0.5e-3)
    x = np.concatenate([10e-3 - half[::-1], 10e-3 + half[1:]])
    y = 0.5e-3 * (1 - np.cos(np.pi * np.linspace(0, 1, cells + 1)))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_thermoviscous_acoustics(grid_mesh(x, y), **air.arguments(), prescribed_acoustic_pressure={"left": 1.0},
                                          specific_acoustic_impedance={"right": air.rho * air.c})
    return (r.viscous_dissipation_per_depth + r.thermal_dissipation_per_depth,
            max(r.boundary_layer_end_resolution.values()), [str(w.message) for w in caught])


def resonator_document(model, wall_layers, points=5, distance="3 mm"):
    """(frequencies, back-wall pressure) of the shipped resonator document about its peak, with ``wall_model`` ``model``;
    the resolved model's wall elements are ``wall_layers`` thinner layers high at 1.6 kHz."""
    import copy
    from simcase import Document, examples, run
    tree = copy.deepcopy(examples.EXAMPLES["thermoviscous_resonator"])
    frequency = np.linspace(1472.1, 1594.0, points)
    tree["physics"]["sound"].update(wall_model=model, frequency={"unit": "Hz", "values": frequency.tolist()})
    if model == "resolved":
        near = f"{wall_layers * 54.0:.4g} um"
        tree["mesh"] = {"element_size": "1 mm", "controls": [
            {"select": side, "near": near, "far": "1 mm", "refinement_distance": distance}
            for side in ("right", "bottom", "outer")]}
    result = run(Document.from_dict(tree), verbose=False)
    n = len(result.mesh.nodes)
    print(model, len(result.mesh.triangles), "triangles", result.engine_warnings[:1], result.timings)
    return frequency, [back_wall_pressure(result.mesh, p[:n]) for p in result.acoustic_pressure]


def slit_wavenumbers(kilohertz, known=None):
    """[(Hz, K, the determinants of the two transfer matrices)] of the shipped slit document from lengths of 5 and 3 mm,
    each closed by two impedances (``known``: the boundary means of the 5 mm slit closed by the first, if solved): T(L1) T(L2)^-1 = E T(L1 - L2) E^-1 has the eigenvalues exp(+-i K (L1 - L2))."""
    import copy
    from simcase import Document, examples, run

    def matrix(length):
        ends = []
        for impedance in ("413.32 Pa s/m", "1239.96 Pa s/m"):
            if known is not None and length == 5 and not ends:
                ends.append(known)
                continue
            tree = copy.deepcopy(examples.EXAMPLES["thermoviscous_slit"])
            tree["geometry"]["components"]["slit"]["domain"]["xmax"] = length
            tree["physics"]["sound"].update(specific_acoustic_impedance={"right": impedance},
                                            frequency={"unit": "kHz", "values": list(kilohertz)})
            ends.append(run(Document.from_dict(tree), verbose=False).boundary_means())
        first = np.array([[m["left"][0], -m["left"][1]] for m in ends]).transpose(2, 1, 0)
        last = np.array([[m["right"][0], m["right"][1]] for m in ends]).transpose(2, 1, 0)
        return first @ np.linalg.inv(last)

    long, short, out = matrix(5), matrix(3), []
    for j, f in enumerate(kilohertz):
        wave = 1j * np.log(np.linalg.eigvals(long[j] @ np.linalg.inv(short[j]))) / 2e-3
        out.append((1e3 * f, wave[np.argmax(wave.real)], np.array([np.linalg.det(long[j]), np.linalg.det(short[j])])))
    return out
