# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the mesh of a periodic cell leaves its effective tensor off (internal).

Two parts per macroscopic load, each a share of the diagonal entry it gives:

- ``solution``: a diagonal entry is twice the energy of its load, and linear elements make it too large by the energy of
  their error. That error is estimated by the difference between each element's stress (or flux) and its nodal average,
  taken region by region and across the cell's sides;
- ``shape``: a circle, cylinder or sphere is meshed by the flat faces between points on it, so the sliver outside each
  face has the wrong material. Its share is its size times e_out . (D_in - D_out) e_in, with the strains (or gradients) of
  the two elements at the face.

The sum estimates (entry of this mesh) / (exact entry) - 1. It does not see the field concentrate in a gap between two
curved surfaces that the flat faces widen; ``narrow_gap`` finds such a gap from the drawing.
"""
from __future__ import annotations

import itertools

import numpy as np

CODE = "W-CELL-MESH"
#: a diagonal entry estimated further off than this is warned about
LIMIT = 0.03
#: what the advised element size is to leave, and the order in the element size it takes for granted
AIM = 0.015
ORDER = 1.5
#: flat faces that lie this share of a gap away from the curve, between materials this far apart, leave the gap unresolved
GAP_SHARE = 0.07
GAP_CONTRAST = 10.0
#: from this Poisson ratio on, the message says that the advised size may not do
STIFF_POISSON = 0.45
_ROUND = 1e-6


def _laws(regions, kind, plane):
    """{region: matrix} from ``{region: (E, nu) or (k,)}``: stress = matrix . engineering strain, or flux = k gradient."""
    from galerkin.anisotropic_material import isotropic_elasticity_tensor
    dim = 3 if kind.endswith("3d") else 2
    if kind.startswith("thermal"):
        return [np.eye(dim) * k for k, in regions]
    out = []
    for young, nu in regions:
        full = isotropic_elasticity_tensor(youngs_modulus=young, poisson_ratio=nu)
        if dim == 3:
            out.append(full)
        elif plane == "strain":
            out.append(full[np.ix_([0, 1, 5], [0, 1, 5])])
        else:
            out.append(young / (1 - nu * nu) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]]))
    return out


def solution_error(mesh, cells, sizes, stress, compliance) -> np.ndarray:
    """(loads,) energy of the averaged minus the element stress over the energy of the stress."""
    from galerkin.homogenization import periodic_node_map
    regions, corners = np.asarray(mesh.regions), cells.shape[1]
    key = (np.asarray(periodic_node_map(mesh))[cells] + len(mesh.nodes) * regions[:, None]).reshape(-1)
    weight = np.bincount(key, np.repeat(sizes, corners))
    weight[weight == 0] = 1.0                                      # a node outside the region
    out = []
    for s in stress:
        average = np.stack([np.bincount(key, np.repeat(sizes * s[:, c], corners)) / weight for c in range(s.shape[1])], 1)
        off = average[key].reshape(len(cells), corners, -1) - s[:, None]
        mean = off.mean(axis=1)
        energy = (np.einsum("eki,eij,ekj->e", off, compliance, off)
                  + corners ** 2 * np.einsum("ei,eij,ej->e", mean, compliance, mean)) / (corners * (corners + 1))
        out.append(float(energy @ sizes) / float(np.einsum("ei,eij,ej->e", s, compliance, s) @ sizes))
    return np.array(out)


def _interfaces(cells, regions):
    """``(faces, one cell, the other)`` of the faces between two regions."""
    corners = cells.shape[1]
    lowest, highest = np.full(int(cells.max()) + 1, len(cells)), np.full(int(cells.max()) + 1, -1)
    np.minimum.at(lowest, cells, regions[:, None])
    np.maximum.at(highest, cells, regions[:, None])
    near = np.flatnonzero((lowest < highest)[cells].sum(axis=1) >= corners - 1)      # the others have no such face
    cells, regions = cells[near], regions[near]
    faces = np.sort(np.concatenate([np.delete(cells, i, axis=1) for i in range(corners)]), axis=1)
    owner = np.tile(np.arange(len(cells)), corners)
    unique, place, count = np.unique(faces, axis=0, return_inverse=True, return_counts=True)
    order, start = np.argsort(place.reshape(-1), kind="stable"), np.cumsum(count) - count
    inner = count == 2
    one, other = owner[order[start[inner]]], owner[order[start[inner] + 1]]
    differ = regions[one] != regions[other]
    return unique[inner][differ], near[one[differ]], near[other[differ]]


def curved_features(component, scale, mirrored) -> list:
    """``(centre, radius, axis or None)`` in metres of the circles, spheres and cylinders drawn, with their images when
    the cell is mirrored about the domain's upper sides. ``scale``: metres per unit of the feature's numbers."""
    axes = "xyz"[:3 if component.dimension == "3d" else 2]
    upper = np.array([float(component.domain[f"{a}max"]) for a in axes]) * scale
    out = []
    for f in component.features:
        if f.type not in ("circle", "sphere", "cylinder"):
            continue
        axis = axes.index(f.data.get("axis", "z")) if f.type == "cylinder" else None
        centre = np.array([float(f.data.get(f"c{a}", 0.0)) for a in axes]) * scale
        images = [centre]
        if mirrored:
            images = [np.where(turn, 2 * upper - centre, centre) for turn in itertools.product((False, True), repeat=len(axes))]
        out += [(c, float(f.data["r"]) * scale, axis) for c in images]
    return out


def _slivers(points, centre, radius, axis):
    """``(on, size, sagitta)`` per flat face with corners ``points`` (F, k, dim): whether every corner lies on the curved
    surface, the area or volume between the two, and their largest distance."""
    offset = points - centre
    if axis is not None:
        along = np.ptp(offset[:, :, axis], axis=1)
        offset = np.delete(offset, axis, axis=2)
    on = (np.abs(np.linalg.norm(offset, axis=2) - radius) < _ROUND * radius).all(axis=1)
    p = offset / radius
    if axis is None and points.shape[2] == 3:
        triple = np.abs(np.einsum("ei,ei->e", p[:, 0], np.cross(p[:, 1], p[:, 2])))
        solid = 2 * np.arctan2(triple, 1 + sum((p[:, i] * p[:, j]).sum(axis=1) for i, j in ((0, 1), (1, 2), (2, 0))))
        normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        size = np.linalg.norm(normal, axis=1)
        depth = triple / np.where(size > 0, size, 1.0)
        return on, radius ** 3 * np.maximum(solid / 3 - triple / 6, 0.0), radius * (1 - depth)
    chord = np.max([np.linalg.norm(p[:, i] - p[:, j], axis=1) for i in range(p.shape[1]) for j in range(i)], axis=0)
    angle = 2 * np.arcsin(np.minimum(chord / 2, 1.0))
    segment = radius ** 2 * (angle - np.sin(angle)) / 2
    return on, segment * (along / 2 if axis is not None else 1.0), radius * (1 - np.cos(angle / 2))


def shape_error(mesh, cells, sizes, stress, stiffness, compliance, curved, interfaces) -> np.ndarray:
    """(loads,) what the flat faces on the ``curved`` surfaces add to the entries, relative."""
    out = np.zeros(len(stress))
    nodes = np.asarray(mesh.nodes, dtype=float)
    faces, one, other = interfaces
    if not len(faces):
        return out
    points = nodes[faces]
    size, owner = np.zeros(len(faces)), np.full(len(faces), -1)
    for i, surface in enumerate(curved):
        on, part, _deep = _slivers(points, *surface)
        size, owner = np.where(on, part, size), np.where(on, i, owner)
    inside = np.zeros(len(faces), dtype=bool)
    for i, (centre, _radius, axis) in enumerate(curved):
        mine = owner == i
        away = [np.delete(nodes[cells[c[mine]]].mean(axis=1) - centre, axis, axis=1) if axis is not None else
                nodes[cells[c[mine]]].mean(axis=1) - centre for c in (one, other)]
        inside[mine] = np.linalg.norm(away[0], axis=1) < np.linalg.norm(away[1], axis=1)
    within, beyond = np.where(inside, one, other), np.where(inside, other, one)
    jump = stiffness[within] - stiffness[beyond]
    for i, s in enumerate(stress):
        e_in = np.einsum("eij,ej->ei", compliance[within], s[within])
        e_out = np.einsum("eij,ej->ei", compliance[beyond], s[beyond])
        lost = float(size @ np.einsum("ei,eij,ej->e", e_out, jump, e_in))
        out[i] = -lost / float(np.einsum("ei,eij,ej->e", s, compliance, s) @ sizes)
    return out


def _spans(count, links) -> bool:
    """Whether ``links`` ((i, j, shift): surface i touches j of the cell ``shift`` away) join a surface to its own image in
    another cell."""
    parent, offset = list(range(count)), [np.zeros(3, dtype=int) for _ in range(count)]

    def root(i):
        total = np.zeros_like(offset[i])
        while parent[i] != i:
            total, i = total + offset[i], parent[i]
        return i, total
    for i, j, shift in links:
        (a, to_a), (b, to_b) = root(i), root(j)
        apart = np.asarray(shift) + to_a - to_b                    # the cell of b's root, seen from a's
        if a != b:
            parent[b], offset[b] = a, apart
        elif apart.any():
            return True
    return False


def narrow_gap(mesh, cells, laws, curved, interfaces):
    """The smallest gap (m) between two of the ``curved`` surfaces that their flat faces leave unresolved, or None. It counts
    where surfaces of one kind, all much stiffer or all much softer than what is around them, reach a neighbouring cell
    through gaps below a tenth of their radius: a pair that stands alone carries little."""
    nodes, regions = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.regions)
    faces, one, other = interfaces
    stiffest = np.array([np.linalg.eigvalsh(law)[-1] for law in laws])
    period, dim, found = np.ptp(nodes, axis=0), nodes.shape[1], []
    for stiffer in (True, False):
        depth = []
        for surface in curved:
            on, _size, deep = _slivers(nodes[faces], *surface)
            centre, _radius, axis = surface
            away = [nodes[cells[side]].mean(axis=1) - centre for side in (one, other)]
            away = [np.linalg.norm(a if axis is None else np.delete(a, axis, axis=1), axis=1) for a in away]
            nearer = away[0] < away[1]
            ratio = stiffest[regions[np.where(nearer, one, other)]] / stiffest[regions[np.where(nearer, other, one)]]
            apart = ratio >= GAP_CONTRAST if stiffer else ratio <= 1 / GAP_CONTRAST
            depth.append(float(deep[on & apart].max(initial=0.0)))
        links, unresolved = [], []
        for i, j in itertools.combinations_with_replacement(range(len(curved)), 2):
            (a, r_a, axis), (b, r_b, other_axis) = curved[i], curved[j]
            if axis != other_axis or not min(depth[i], depth[j]) > 0:
                continue
            for shift in itertools.product((-1, 0, 1), repeat=dim):
                if axis is not None and shift[axis]:                # along a cylinder there is no gap
                    continue
                between = b + np.array(shift) * period - a
                if axis is not None:
                    between = np.delete(between, axis)
                far = float(np.linalg.norm(between))
                gap = far - r_a - r_b
                if (i != j or any(shift)) and (far < _ROUND * r_a or abs(r_a - r_b) < far and gap < 0.1 * min(r_a, r_b)):
                    links.append((i, j, (*shift, 0)[:3]))
                    if gap > _ROUND * r_a and max(depth[i], depth[j]) >= GAP_SHARE * gap:
                        unresolved.append(gap)
        if unresolved and _spans(len(curved), links):
            found.append(min(unresolved))
    return min(found) if found else None


def estimate(result, component, scale, mirrored) -> tuple:
    """``(solution, shape, gap)`` of a run result: (loads,), (loads,) and ``narrow_gap``'s length or None."""
    mesh, plane = result.mesh, result.doc.sole_physics()[1].get("plane")
    materials = result.doc.si["materials"]
    keys = ("youngs_modulus", "poisson_ratio") if result.elastic else ("thermal_conductivity",)
    table = [tuple(float(materials[result.region_materials[r]][k]) for k in keys) for r in mesh.region_names]
    laws = np.array(_laws(table, result.kind, plane))
    regions = np.asarray(mesh.regions)
    cells, sizes = np.asarray(result._cells(), dtype=np.int64), np.asarray(result._measures(), dtype=float)
    stress = np.asarray(result.solution.stress if result.elastic else result.solution.heat_flux, dtype=float)
    stiffness, compliance = laws[regions], np.linalg.inv(laws)[regions]
    curved = curved_features(component, scale, mirrored)
    solution = solution_error(mesh, cells, sizes, stress, compliance)
    if not curved:
        return solution, np.zeros(len(stress)), None
    interfaces = _interfaces(cells, regions)
    return (solution, shape_error(mesh, cells, sizes, stress, stiffness, compliance, curved, interfaces),
            narrow_gap(mesh, cells, laws, curved, interfaces))


def warn(doc, result, element_size, order) -> None:
    """Append ``W-CELL-MESH`` when an entry of the tensor is estimated further off than ``LIMIT``, or a gap is left
    unresolved. ``element_size`` in metres; ``order``: the tensor's component names."""
    from physmat.units import Diagnostic
    from ._moisture_resolution import _length
    solution, shape, gap = estimate(result, doc.component, 1e-12, doc.sole_physics()[1]["cell"] != "whole")
    total = solution + shape
    worst = int(np.argmax(np.abs(total)))
    off, what = float(total[worst]), "stiffness" if result.elastic else "conductivity"
    name = f"{order[worst]}, {order[worst]}"
    materials = doc.si["materials"]
    soft = max(float(materials[m]["poisson_ratio"]) for m in result.region_materials.values()) if result.elastic else 0.0
    if abs(off) > LIMIT:
        finer = element_size * (AIM / abs(off)) ** (1 / ORDER)
        lost = (f", {100 * abs(float(shape[worst])):.2g} % of it because flat faces stand for the curved surfaces"
                if abs(float(shape[worst])) > LIMIT / 3 else "")
        doc.diagnostics.append(Diagnostic(CODE, "mesh.element_size",
            f"the elements are large for this cell: by estimate the effective {what} is about {100 * abs(off):.2g} % too "
            f"{'high' if off > 0 else 'low'} in ({name}){lost}. Try an element_size of about {_length(finer)}, and run again: the "
            "run says so if it is not enough" + ("" if gap is None else f". The gap of {_length(gap)} between curved surfaces is "
                                                 "not resolved either, and the error can be larger than this")
            + (f". At a poisson_ratio of {soft:g} linear cells stay too stiff on much finer meshes" if soft >= STIFF_POISSON else "")))
    elif gap is not None:
        doc.diagnostics.append(Diagnostic(CODE, "mesh.element_size",
            f"the gap of {_length(gap)} between two curved surfaces is not resolved: the flat faces of the mesh lie "
            f"{100 * GAP_SHARE:.0f} % of it or more away from the curves, and the materials differ {GAP_CONTRAST:.0f} times or "
            f"more. The effective {what} can be off by 5 % to tens of per cent. Use a smaller element_size and compare two sizes"))
