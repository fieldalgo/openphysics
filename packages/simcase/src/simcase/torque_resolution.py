# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TORQUE-MESH`` of the rotating machine documents: a torque that the mesh is too coarse for.

The torque is a small difference of large pulls, so linear elements put it off long before the field looks wrong; the co-energy has
the same field and the same error. After the solve the field at the largest torque, and at one of another size, is solved once more on the same
mesh with quadratic elements, with the currents and eddy currents of that instant held, and the torques are compared. The rotor turns in whole
pitches, so the meshes of the two sides meet node on node on the sliding circle and are one mesh at any angle."""
from __future__ import annotations

import math

import numpy as np

from .diagnostics import SOLVE_FAILED, not_checked

CODE = "W-TORQUE-MESH"
#: the difference of the two torques, over the largest torque, above which it is reported
LIMIT = 0.03
#: a torque smaller than this share of the shear 2 pi r^2 L <B^2>/(2 mu0) that the gap could carry is measured against that share
SHARE = 0.002
#: nodes above which nothing is compared: there it takes 11 s and 1.2 GB (0.8 s and 0.1 GB for 10,945 nodes)
MOST_NODES = 100_000
#: the advice: the error falls as the element size to this power (measured 1.1 to 1.6), to this share of the limit, by at most so much
ORDER, WANTED, FINEST = 1.5, 0.6, 4.0
#: ... and to no more angular divisions than this, which already take minutes and gigabytes
MOST = 1536

_POINTS = np.array([[2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3]])       # each weighs 1/3; exact to degree 2
_SIDES = ((0, 1), (1, 2), (2, 0))


def _functions():
    """((Q, 6) the quadratic functions at the points, (Q, 6, 3) their derivatives by the barycentric coordinates)."""
    p = _POINTS
    values = np.column_stack([p * (2 * p - 1), *(4 * p[:, i] * p[:, j] for i, j in _SIDES)])
    slopes = np.zeros((3, 6, 3))
    for i in range(3):
        slopes[:, i, i] = 4 * p[:, i] - 1
    for k, (i, j) in enumerate(_SIDES):
        slopes[:, 3 + k, i], slopes[:, 3 + k, j] = 4 * p[:, j], 4 * p[:, i]
    return values, slopes


def quadratic_torque(rotor, stator, shift, currents, held, band, length):
    """``(torque N m, mean B^2 in the band T^2)`` with quadratic elements. ``rotor`` and ``stator`` are the engine's sides, the
    rotor turned by ``shift`` pitches; ``currents`` their current densities ((M, 3) A/m^2 at the corners); ``held`` the potential of the
    stator's walls."""
    from scipy.constants import mu_0
    from scipy.sparse import csc_matrix
    from scipy.sparse.linalg import splu
    count, first, second = len(stator.circle), len(stator.mesh.nodes), len(rotor.mesh.nodes)
    angle = 2 * np.pi * shift / count
    turn = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])              # rows are vectors
    names = first + np.arange(second)
    names[rotor.circle] = stator.circle[(np.arange(count) + shift) % count]
    triangles = np.vstack([stator.mesh.triangles, names[rotor.mesh.triangles]])
    corners = np.concatenate([stator.mesh.nodes[stator.mesh.triangles], rotor.mesh.nodes[rotor.mesh.triangles] @ turn])
    nu = np.concatenate([stator.nu, rotor.nu])
    remanence = np.vstack([stator.remanence, rotor.remanence @ turn])
    nodes = first + second
    pairs = np.sort(np.stack([triangles[:, list(side)] for side in _SIDES], axis=1), axis=2)
    found, place, shared = np.unique(pairs[..., 0] * nodes + pairs[..., 1], return_inverse=True, return_counts=True)
    unknowns = np.hstack([triangles, nodes + place.reshape(-1, 3)])
    size = nodes + len(found)

    sides = corners[:, 1:] - corners[:, :1]
    area = 0.5 * np.abs(np.linalg.det(sides))
    inner = np.swapaxes(np.linalg.inv(sides), 1, 2)
    barycentric = np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1)
    values, slopes = _functions()
    gradient = np.einsum("qbi,eid->eqbd", slopes, barycentric)
    curl = np.stack([gradient[..., 1], -gradient[..., 0]], axis=-1)                                 # B = (dA/dy, -dA/dx)
    weight = nu * area / 3
    local = np.einsum("eqbd,eqcd->ebc", gradient, gradient) * weight[:, None, None]
    density = np.concatenate(currents) @ _POINTS.T
    load = np.einsum("qb,eq->eb", values, density) * (area / 3)[:, None] + np.einsum("eqbd,ed->eb", curl, remanence) * weight[:, None]
    matrix = csc_matrix((local.ravel(), (np.repeat(unknowns, 6, axis=1).ravel(), np.tile(unknowns, (1, 6)).ravel())), shape=(size, size))
    right = np.bincount(unknowns.ravel(), load.ravel(), size)

    wall, value = np.zeros(nodes, dtype=bool), np.zeros(size)
    wall[stator.walls], value[stator.walls] = True, held
    ends = np.column_stack([found // nodes, found % nodes])
    on_wall = wall[ends].all(axis=1) & (shared == 1)
    value[nodes:][on_wall] = value[ends[on_wall]].mean(axis=1)
    free = np.zeros(size, dtype=bool)
    free[unknowns] = True
    free[:nodes][wall] = free[nodes:][on_wall] = False
    free = np.flatnonzero(free)
    right = right - matrix @ np.where(np.isin(np.arange(size), free), 0.0, value)
    value[free] = splu(matrix[free][:, free], permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                       options={"SymmetricMode": True}).solve(right[free])

    cells = np.concatenate([stator.band, len(stator.mesh.triangles) + rotor.band])
    flux = np.einsum("eqbd,eb->eqd", curl[cells], value[unknowns[cells]])
    x = np.einsum("qi,eid->eqd", _POINTS, corners[cells])
    # r B_r B_t = (B . x)(B x x) / r
    pull = np.sum(flux * x, axis=2) * (flux[..., 1] * x[..., 0] - flux[..., 0] * x[..., 1]) / np.hypot(x[..., 0], x[..., 1])
    share = area[cells, None] / 3
    return (float(length / (mu_0 * (band[1] - band[0])) * np.sum(share * pull)),
            float(np.sum(share * np.sum(flux ** 2, axis=2)) / np.sum(area[cells])))


def _rate(potential, time, index, scheme):
    """dA/dt of the engine's time integration at the saved ``index``."""
    step = float(time[1] - time[0])
    if index == 0:
        return np.zeros(potential.shape[1])
    if index == 1 or scheme == "backward_euler":
        return (potential[index] - potential[index - 1]) / step
    return (1.5 * potential[index] - 2 * potential[index - 1] + 0.5 * potential[index - 2]) / step


def looked_at(torque, first):
    """The indices to compare: the largest torque, and the largest of those that differ from it in size (a symmetric machine repeats
    its torques with the other sign), whose error is another one."""
    size = np.abs(torque)
    size[:first] = -1.0

    def largest(size):                                   # the first of those equal but for rounding
        return int(np.flatnonzero(size >= size.max() * (1.0 - 1e-6))[0])
    most = largest(size)
    other = np.where(size < 0.98 * size[most], size, -1.0)
    return [most] if other.max() < 0 else [most, largest(other)]


def compare(meshes, arguments, solved, indices=None):
    """``(index, torque, quadratic torque, scale)`` of the engine's result ``solved`` for its ``arguments`` at the ``indices``, or at
    those ``looked_at``; the scale is that of the largest torque."""
    from galerkin import rotating_machine as engine
    from scipy.constants import mu_0
    transient = "time" in arguments
    walls = arguments["prescribed_magnetic_vector_potential"]
    rotor, stator, _order, band = engine.machine_setup(
        meshes[0], meshes[1], arguments["relative_permeability"], arguments["permanent_magnet"],
        arguments.get("electrical_conductivity"), arguments["windings"], walls, arguments["integration_annulus_radii"])
    torque = np.array(solved.torque, dtype=float)
    if indices is None:
        indices = looked_at(torque.copy(), 1 if transient and arguments["initial_state"] == "rest" else 0)
    shifts = engine.band_shift(np.asarray(solved.rotor_angle, dtype=float), len(stator.circle))
    time = np.asarray(arguments["time"], dtype=float) if transient else None
    length = float(arguments["length"])
    out, scale = [], 0.0
    for index in indices:
        currents = []
        for side, potential in ((stator, solved.stator_magnetic_vector_potential), (rotor, solved.rotor_magnetic_vector_potential)):
            density = np.zeros((len(side.mesh.triangles), 3))
            for name in side.windings:
                amperes = float(np.asarray(solved.current[name])[index]) if transient else \
                    float((arguments["current"] or {}).get(name, 0.0))
                for region, turns in arguments["windings"][name].items():
                    cells = side.regions == side.names.index(region)
                    density[cells] += turns * amperes / np.sum(side.area[cells])
            if side.conductors:
                cells = side.conductor_of >= 0
                given = arguments.get("electric_field") or {}
                field = np.array([float(e(time[index])) if callable(e := given.get(name, 0.0)) else float(e) for name in side.conductors])
                change = _rate(np.asarray(potential, dtype=float), time, index, arguments["time_integration"])
                density[cells] += side.sigma[cells, None] * (field[side.conductor_of[cells], None] - change[side.mesh.triangles[cells]])
            currents.append(density)
        held = engine.wall_values_at(stator, walls, time[index] if transient else 0.0)
        quadratic, square = quadratic_torque(rotor, stator, shifts[index], currents, held, band, length)
        scale = max(scale, abs(quadratic), SHARE * 2 * math.pi * band[0] ** 2 * length * square / (2 * mu_0))
        out.append((index, float(torque[index]), quadratic))
    return [(*one, scale) for one in out]


def advice(machine, error):
    """``(angular_divisions, {layer: radial_divisions})`` that should put ``error`` well below the limit: elements between the magnets
    and the slots about as long along the radius as along the circle, and finer as ``ORDER`` asks."""
    count = int(machine["angular_divisions"])
    layers, inside = [], 0.0
    for side in ("rotor", "stator"):
        for layer in machine[side]["layers"]:
            outside = float(layer["outer_radius"])
            layers.append((layer["name"], outside - inside, int(layer["radial_divisions"]), math.pi * (outside + inside) / count))
            inside = outside
    active = layers[1:-1] or layers                       # the innermost and outermost are iron behind the magnets and the slots
    finer = min(FINEST, max(1.2, (error / (WANTED * LIMIT)) ** (1 / ORDER)))
    arc = max(arc for *_rest, arc in active)
    size = min(max(max(thick / divisions for _name, thick, divisions, _arc in active), arc), 1.4 * arc) / finer
    size = max(size, arc * count / max(MOST, count))
    times = max(1, min(math.ceil(arc / size - 0.2), MOST // count))                                    # whole multiples keep sectors and angles on nodes
    new = {}
    for i, (name, thick, divisions, _arc) in enumerate(layers):
        wanted = math.ceil(thick / (size if 0 < i < len(layers) - 1 else 2 * size) - 0.2)
        new[name] = max(divisions, wanted)
    return count * times, new


def too_large(meshes) -> bool:
    return sum(len(mesh.nodes) for mesh in meshes) > MOST_NODES


def flag(doc, meshes, arguments, solved):
    """Add the warning to ``doc`` for a solved machine document; nothing for one ``too_large``."""
    if too_large(meshes):
        return
    try:
        found = compare(meshes, arguments, solved)
    except SOLVE_FAILED as exc:
        not_checked(doc, "mesh.element_size", "the error that the mesh leaves in the torque", exc)
        return
    scale = found[0][3]
    error = max(abs(torque - quadratic) for _index, torque, quadratic, _scale in found) / scale if scale > 0 else 0.0
    if not error > LIMIT:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    machine = doc.si["geometry"]["machine"]
    count, layers = advice(machine, error)

    def place(index):
        if "time" in arguments:
            return f"time {float(arguments['time'][index]):.4g} s"
        return f"rotor angle {math.degrees(float(np.asarray(solved.rotor_angle)[index])):.4g} deg"
    pairs = " and ".join(f"{torque:.4g} N m at {place(index)} ({quadratic:.4g} N m with quadratic elements on the same mesh)"
                         for index, torque, quadratic, _scale in found if abs(torque - quadratic) > 0.5 * LIMIT * scale)
    report_late(doc, Diagnostic(CODE, "geometry.machine.angular_divisions", (
        f"the mesh is too coarse for the torque, which may be off by about {100 * error:.2g} % of its largest value: it gives {pairs}. The value of "
        f"the quadratic elements is the better one; the co-energy has the error of the first. Use angular_divisions {count} and "
        f"radial_divisions {', '.join(f'{name} {n}' for name, n in layers.items())}")))
