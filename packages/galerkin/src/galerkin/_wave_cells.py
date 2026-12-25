# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether the cells resolve the waves of an acoustic solution or the skin depth of an eddy-current one, and what an absorbing
face at the end of a guide reflects.

Acoustics: the cells make a wave run ahead by a part e of its wavenumber (``mesh_dispersion``). The change dp of
the computed pressure p for that change of the speed of sound is its error, with the length of the path, bends, reflections
and resonance in it. A(c) p = b gives A dp = -2 omega^2 M_e p, M_e the mass matrix with every cell's part times e: one more
right-hand side of the factorization for every fluid. See docs/packages/galerkin/wave_cells.md.
"""
import warnings

import numpy as np
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components

from .core.tets import tet_gradients

JUDGED_TIMES, JUDGED_CELLS = 50, 2000

#: the estimated part of the pressure in error (rms) from which a driven solution is reported, and from which no number is given
PRESSURE_ERROR, UNUSABLE = 0.1, 0.5
#: that a mesh as the warning advises leaves
_AIM = 0.05
#: |dp/d ln k|/|p| over the wavenumber times the size of the domain from which the drive is close to a resonance
RESONANCE = 3.0
#: the estimated relative error of a mode's frequency from which it is reported
MODE_SHIFT = 0.05
#: the median height of a conductor's surface cells over its skin depth from which it is reported
SKIN_CELLS = 0.5
#: the reflection of an absorbing face that ends a guide from which it is reported
REFLECTION = 0.05


class AcousticCellsWarning(UserWarning):
    """The cells are too large for the waves of a driven acoustic result or of a mode; the result is unchanged. ``error``: the estimated
    relative error of the pressure, or of the mode's frequency."""

    def __init__(self, message, error):
        super().__init__(message)
        self.error = error


class SkinDepthWarning(UserWarning):
    """The cells on a conductor's surface are too large for the skin depth of an eddy-current result; the result is unchanged."""


def mesh_dispersion(linear, corners, order, rho, c, pressure, part=None, gradients=None, rule=None):
    """b with which the cells make a wave of angular frequency w run ahead by the phase b w^(2 order + 1) per second.

    A Rayleigh quotient is too high by the energy of the error of the discrete wave, here the error of the nodal
    interpolant of the plane wave's first term that the cell does not hold: (d.x)^2/2 on linear and (d.x)^3/6 on
    quadratic tetrahedra. In 1D that is the known lead (k h)^2/24 or (k h)^4/1440 per radian. The directions d are those
    of the computed pressure: its gradients' principal axes with their shares, and every combination of signs, which is
    exact for one plane wave and for the modes of a box. Up to 2000 cells count by the gradient energy that passed them. part: a mask of the cells to judge.
    gradients: ``tet_gradients(linear)``, when it is known; rule: for quadratic tetrahedra, barycentric points and weights exact to
    degree 5.
    """
    grad, volume = tet_gradients(linear) if gradients is None else gradients                # (T, 4, 3), (T,)
    times = np.unique(np.linspace(0, len(pressure) - 1, JUDGED_TIMES).astype(int))
    second, passed = np.zeros((3, 3)), np.zeros(len(volume))
    for p in pressure[times]:
        if part is not None:
            p = np.where(part[:, None], p[corners], 0.0)
        else:
            p = p[corners]
        g = np.einsum("ti,tid->td", p, grad)
        g_energy = volume/rho*np.sum(g*g, axis=1)
        passed += g_energy
        second += (g*(volume/rho)[:, None]).T @ g
    if not passed.sum() > 0:
        return 0.0
    share, axes = np.linalg.eigh(second/np.trace(second))
    share = np.sqrt(np.maximum(share, 0))
    cells = np.arange(len(volume)) if part is None else np.flatnonzero(part)
    cells = cells[np.unique(np.linspace(0, len(cells) - 1, JUDGED_CELLS).astype(int))]
    x, grad, passed, c = linear.nodes[linear.tets[cells]], grad[cells], passed[cells], c[cells]
    if not passed.sum() > 0:
        return 0.0
    lead = np.zeros(len(cells))
    signs = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]
    for sign in signs:
        direction = axes @ (share*np.array(sign))
        s = (x - x.mean(axis=1, keepdims=True)) @ direction                                       # (T, 4)
        if order == 1:
            v = (s[:, :, None] - s[:, None])**2 @ grad
            lead += (np.sum(v.sum(axis=1)**2, axis=1) + np.sum(v**2, axis=(1, 2)))/80
            continue
        for point, weight in zip(*rule):
            slope = np.einsum("ti,i,tid->td", s**3/6, 4*point - 1, grad)
            for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
                middle = ((s[:, a] + s[:, b])/2)**3/6
                slope += 4*middle[:, None]*(point[a]*grad[:, b] + point[b]*grad[:, a])
            lead += weight*np.sum(((s @ point)[:, None]**2/2*direction - slope)**2, axis=1)
    return float(np.sum(passed*lead/len(signs)/2/c**(2*order))/passed.sum())


class AbsorbingFaceWarning(UserWarning):
    """An absorbing face ends a guide and reflects part of its mode, on any mesh; the result is unchanged. ``error``: the reflection."""

    def __init__(self, message, error):
        super().__init__(message)
        self.error = error


def _shift(linear, cells, order, rho, c, omega, pressure, part, gradients, rule):
    if np.iscomplexobj(pressure):
        waves = [w for w in (pressure.real, pressure.imag) if np.any(w)]
    else:
        waves = [pressure]
    return max((mesh_dispersion(linear, cells[:, :4], order, rho, c, w[None], part, gradients, rule) for w in waves), default=0.0)*omega**(2*order)


def _path(nodes, cells):
    """The sum over the connected parts of the three sides of the box around each."""
    links = coo_array((np.ones(3*len(cells)), (np.repeat(cells[:, 0], 3), cells[:, 1:].ravel())), shape=(len(nodes),)*2)
    part = connected_components(links, directed=False)[1][cells[:, 0]]
    return sum(float(np.ptp(nodes[cells[part == number]].reshape(-1, 3), axis=0).sum()) for number in np.unique(part))


def note_pressure(linear, cells, order, rho, c, omega, pressure, judged, unit_mass, rule, solve, stacklevel, limit=PRESSURE_ERROR):
    """(the relative error of the driven ``pressure`` that the wrong speed of its waves makes, estimated; the largest part of it that one fluid makes alone), and one
    AcousticCellsWarning when the first is above ``limit``.

    cells: the nodes of every cell, corners first; judged: a mask of the cells in ordinary fluid (not in an absorbing layer nor in a narrow duct); unit_mass: a cell's mass matrix
    over its volume; rule: as in ``mesh_dispersion``; solve(load): the solution for a nodal load with zero prescribed pressure, or None without a factorization,
    and then the path is judged."""
    if not np.any(pressure) or not judged.any():
        return 0.0, 0.0
    gradients = tet_gradients(linear)
    volume = gradients[1]

    def rms(p):
        return float(np.sqrt(sum(np.sum(volume*np.sum((part[cells] @ unit_mass)*part[cells], axis=1)) for part in (p.real, p.imag))))

    fluid, whole, local = rho + 1j*c, rms(pressure), pressure[cells] @ unit_mass
    change, parts, length, largest = 0.0, [], 0.0, 0.0
    for kind in np.unique(fluid[judged]):
        part = judged & (fluid == kind)
        shift = _shift(linear, cells, order, rho, c, omega, pressure, part, gradients, rule)
        turn = omega/kind.imag*_path(linear.nodes, linear.tets[part])
        length, largest = length + turn, max(largest, shift)
        if solve is None:
            parts.append(shift*turn)
            continue
        load, at = -2*omega**2*shift*(volume/(rho*c*c))[part, None]*local[part], cells[part].ravel()
        moved = solve(np.bincount(at, load.real.ravel(), len(pressure)) + 1j*np.bincount(at, load.imag.ravel(), len(pressure)))
        change = change + moved
        parts.append(rms(moved)/whole)
    error = sum(parts) if solve is None else rms(change)/whole
    near = solve is not None and largest > 0 and error/largest > RESONANCE*length
    if not error > limit:
        return float(error), float(max(parts))
    aim = min(_AIM, limit/2)
    if error >= UNUSABLE:
        said = "the complex pressure is not usable: more than half of it is in error"
    else:
        said = f"the complex pressure is about {100*error:.0f} % off (root mean square)" + ("" if near else ", mostly in phase")
    if solve is None:
        said += (", judged by the size of the domain, since solver=\"gmres\" leaves no factorization: near a resonance or in a folded "
                 "duct it is worse")
    if near:
        said += (f". The drive is close to a resonance, which the mesh puts about {100*largest:.2g} % too high in frequency: the amplitude "
                 "is as wrong as the phase")
    warnings.warn(AcousticCellsWarning(
        f"at {omega/2/np.pi:.6g} Hz the cells are too large for the waves, which run ahead by about {100*largest:.2g} % of their "
        f"path: {said}. Cells {(aim/error)**(1/(2*order)):.2g} times as long" + (", or ten-node ones in Python," if order == 1 else "")
        + f" leave about {100*aim:.2g} %", error), stacklevel=stacklevel + 1)
    return float(error), float(max(parts))


def note_modes(linear, cells, order, rho, c, frequency, shapes, rule, stacklevel):
    """One AcousticCellsWarning when the cells put the frequency of a mode off by more than ``MODE_SHIFT``."""
    gradients = tet_gradients(linear)
    shift = np.array([_shift(linear, cells, order, rho, c, 2*np.pi*f, shape, None, gradients, rule) if f > 0 else 0.0
                      for f, shape in zip(frequency, shapes.T)])
    over = np.flatnonzero(shift > MODE_SHIFT)
    if not len(over):
        return
    worst = int(np.argmax(shift))
    named = f"mode {over[0] + 1}" if len(over) == 1 else f"{len(over)} modes, from mode {over[0] + 1} ({frequency[over[0]]:.6g} Hz) on"
    warnings.warn(AcousticCellsWarning(
        f"the cells are too large for the waves of {named}: the frequency of mode {worst + 1} ({frequency[worst]:.6g} Hz) is up to "
        f"about {100*shift[worst]:.0f} % too high from the speed of its waves alone. Cells {(_AIM/2/shift[worst])**(1/(2*order)):.2g} times as long leave up to "
        f"about {50*_AIM:.1f} %", float(shift[worst])), stacklevel=stacklevel + 1)


def skin_cells(mesh, electrical_conductivity, relative_permeability, angular_frequency):
    """{region name: (the median height of the conducting cells with a face on a non-conductor, the skin depth there)} in m. The
    properties are one per cell; the outer faces of the mesh do not count, they may be planes of symmetry."""
    tets, sigma = np.asarray(mesh.tets), np.asarray(electrical_conductivity, dtype=float)
    faces = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    order = np.lexsort(faces.T)
    pair = np.flatnonzero(np.all(faces[order[1:]] == faces[order[:-1]], axis=1))
    a, b = order[pair], order[pair + 1]
    border = np.concatenate([a[(sigma[a//4] > 0) & ~(sigma[b//4] > 0)], b[(sigma[b//4] > 0) & ~(sigma[a//4] > 0)]])
    if not len(border):
        return {}
    cell, corner = border//4, np.asarray(mesh.nodes)[faces[border]]
    area = np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1)/2
    height = 3*np.asarray(mesh.volumes())[cell]/area
    depth = np.sqrt(2/(angular_frequency*4e-7*np.pi*np.asarray(relative_permeability, dtype=float)[cell]*sigma[cell]))
    region = np.zeros(len(tets), dtype=int) if mesh.regions is None else np.asarray(mesh.regions)
    names = mesh.region_names or [""]
    out = {}
    for number in np.unique(region[cell]):
        mine = region[cell] == number
        name = names[number] if number < len(names) else str(number)
        out[name] = float(np.median(height[mine])), float(np.median(depth[mine]))
    return out


def skin_message(found):
    """The words for ``skin_cells``' worst region, or None while its cells are below ``SKIN_CELLS`` skin depths."""
    if not found:
        return None
    name = max(found, key=lambda n: found[n][0]/found[n][1])
    height, depth = found[name]
    if not height > SKIN_CELLS*depth:
        return None
    return (f"the cells on the surface of the conductor{f' {name!r}' if name else ''} are {height/depth:.2g} skin depths high "
            f"({height:.3g} m against {depth:.3g} m): on a round rod its losses and resistance come out about 5 % too large with "
            "cells of 0.6 to 1 skin depths and 40 % too small with 5. In a conductor thicker than a skin depth the error changes sign in between, so two meshes can agree and both be wrong: compare the cell with the skin "
            f"depth, not two meshes. Use cells of at most {SKIN_CELLS*depth:.2g} m on that surface, and several through a thin sheet")


def note_skin(mesh, electrical_conductivity, relative_permeability, angular_frequency, stacklevel, *, left_out=()):
    """One SkinDepthWarning when ``skin_message`` has words about a region other than those ``left_out``; the names of all regions with too large cells."""
    found = skin_cells(mesh, electrical_conductivity, relative_permeability, angular_frequency)
    said = skin_message({name: pair for name, pair in found.items() if name not in left_out})
    if said:
        warnings.warn(SkinDepthWarning(said), stacklevel=stacklevel + 1)
    return [name for name, (height, depth) in found.items() if height > SKIN_CELLS*depth]


def note_absorbing_faces(wavenumber, guides, ends, light_speed, stacklevel):
    """An AbsorbingFaceWarning for the first absorbing face that has the cross-section of a port and reflects more than
    ``REFLECTION`` of its mode: the condition is exact for a wave of the free wavenumber k0 along the normal, a guided one has
    b = sqrt(k0^2 - (pi/a)^2), and (k0 - b)/(k0 + b) comes back. guides, ends: {tag: (longer side a, shorter side) in m}."""
    for tag, end in ends.items():
        for port, size in guides.items():
            if not np.allclose(end, size, rtol=1e-3, atol=0):
                continue
            cutoff = np.pi/size[0]
            along = np.sqrt(wavenumber**2 - cutoff**2)
            back = float((wavenumber - along)/(wavenumber + along))
            if back > REFLECTION:
                passes = cutoff/np.sqrt(1 - ((1 - REFLECTION)/(1 + REFLECTION))**2)*light_speed/2/np.pi
                warnings.warn(AbsorbingFaceWarning(
                    f"the absorbing face {tag!r} ends a guide with the cross-section of port {port!r} and sends back about "
                    f"{back:.2g} of its wave amplitude, on any mesh: it absorbs a wave in free space, not a guided one. End the guide "
                    f"with a port. The reflection falls to {REFLECTION:g} only at {passes/1e9:.3g} GHz, outside the band of the port",
                    back), stacklevel=stacklevel + 1)
                return
