# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the mesh of a periodic cell leaves its effective tensor off (internal).

Two parts per pair of macroscopic loads, each a matrix like the tensor:

- ``solution``: an entry is twice the energy of its pair of loads, and linear elements add the energy of
  their error. That error is estimated by the difference between each element's stress (or flux) and its nodal average,
  taken region by region and across the cell's sides (``galerkin.stress_recovery.recovered_cell_tensor``);
- ``shape``: a circle, cylinder or sphere is meshed by the flat faces between points on it, so the sliver outside each
  face has the wrong material. It adds minus its size times e_out . (D_in - D_out) e_in, with the strains (or gradients) of
  the two elements at the face.

A 3D elastic cell whose materials have thermal properties is judged by its conductivity and its expansion as well
(``thermal_values``). The tensor less both is compared with the tensor, on the diagonal and, in elasticity, in the moduli of the inverse. It does not see the field concentrate in a gap between two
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
#: a part of the estimate above this is told although the other part takes it away: neither is exact enough for that
PART = 0.10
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
    key = faces[:, 0]
    for column in faces.T[1:]:
        key = key * len(lowest) + column                            # in the order of the rows; far below 2^63
    order = np.argsort(key, kind="stable")
    first = np.concatenate([[True], np.diff(key[order]) > 0]) if len(key) else np.zeros(0, dtype=bool)
    start = np.flatnonzero(first)
    unique, count = faces[order[start]], np.diff(start, append=len(key))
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


def _wrong_volumes(mesh, cells, curved, interfaces) -> tuple:
    """``(size, cell within, cell beyond)`` per face between two regions: the area or volume between the face and the ``curved``
    surface that it stands for, which holds the material beyond instead of the one within."""
    nodes, regions = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.regions)
    faces, one, other = interfaces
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
    return size, np.where(inside, one, other), np.where(inside, other, one)


def shape_error(mesh, cells, sizes, stress, laws, curved, interfaces) -> np.ndarray:
    """(loads, loads) what the flat faces on the ``curved`` surfaces add to the tensor. ``laws``: a matrix per region."""
    if not len(interfaces[0]):
        return np.zeros((len(stress),) * 2)
    regions = np.asarray(mesh.regions)
    size, within, beyond = _wrong_volumes(mesh, cells, curved, interfaces)
    compliance = np.linalg.inv(laws)
    e_in = np.einsum("eij,aej->aei", compliance[regions[within]], stress[:, within])
    e_out = np.einsum("eij,aej->aei", compliance[regions[beyond]], stress[:, beyond])
    lost = np.einsum("e,aei,eij,bej->ab", size / sizes.sum(), e_out, laws[regions[within]] - laws[regions[beyond]], e_in)
    return -(lost + lost.T) / 2


def expansion_shape_error(mesh, cells, sizes, tensor, stress, free_stress, laws, alpha, curved, interfaces) -> np.ndarray:
    """(3,) what the flat faces on the ``curved`` surfaces add to the effective linear expansion along x, y and z.

    ``stress`` (6, cells, 6): of the unit strains; ``free_stress`` (cells, 6): of the free cell one kelvin warmer. An entry is the
    energy that a unit mean stress shares with the warming. A sliver with the wrong material changes it by its size times the product
    of the strains on its two sides with the differences of stiffness and of stiffness times expansion."""
    if not len(interfaces[0]):
        return np.zeros(3)
    regions = np.asarray(mesh.regions)
    size, within, beyond = _wrong_volumes(mesh, cells, curved, interfaces)
    compliance, thermal = np.linalg.inv(laws), np.outer(alpha, [1.0, 1, 1, 0, 0, 0])
    unit = np.linalg.inv(tensor)[:, :3]                                      # the strains whose mean stress is 1 along x, y or z

    def strains(side):
        law = compliance[regions[side]]
        return (np.einsum("eij,aej,ab->bei", law, stress[:, side], unit),
                np.einsum("eij,ej->ei", law, free_stress[side]) + thermal[regions[side]])
    (load_in, warm_in), (load_out, warm_out) = strains(within), strains(beyond)
    step = laws[regions[within]] - laws[regions[beyond]]
    heat = np.einsum("rij,rj->ri", laws, thermal)
    heat = heat[regions[within]] - heat[regions[beyond]]
    share = size / sizes.sum()
    return sum(np.einsum("e,aei,ei->a", share, load, np.einsum("eij,ej->ei", step, warm) - heat)
               for load, warm in ((load_out, warm_in), (load_in, warm_out))) / 2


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
    period, dim, close, found = np.ptp(nodes, axis=0), nodes.shape[1], [], []
    for i, j in itertools.combinations_with_replacement(range(len(curved)), 2):
        (a, r_a, axis), (b, r_b, other_axis) = curved[i], curved[j]
        if axis != other_axis:
            continue
        for shift in itertools.product((-1, 0, 1), repeat=dim):
            if axis is not None and shift[axis]:                    # along a cylinder there is no gap
                continue
            between = b + np.array(shift) * period - a
            if axis is not None:
                between = np.delete(between, axis)
            far = float(np.linalg.norm(between))
            gap = far - r_a - r_b
            if (i != j or any(shift)) and (far < _ROUND * r_a or abs(r_a - r_b) < far and gap < 0.1 * min(r_a, r_b)):
                close.append((i, j, (*shift, 0)[:3], gap, r_a))
    if not _spans(len(curved), [link[:3] for link in close]):
        return None                                                 # whatever the materials and the mesh
    faces, one, other = interfaces
    stiffest = np.array([np.linalg.eigvalsh(law)[-1] for law in laws])
    middles = [nodes[cells[side]].mean(axis=1) for side in (one, other)]
    depth = {True: [], False: []}
    for centre, radius, axis in curved:
        on, _size, deep = _slivers(nodes[faces], centre, radius, axis)
        away = [m - centre for m in middles]
        away = [np.linalg.norm(a if axis is None else np.delete(a, axis, axis=1), axis=1) for a in away]
        nearer = away[0] < away[1]
        ratio = stiffest[regions[np.where(nearer, one, other)]] / stiffest[regions[np.where(nearer, other, one)]]
        for stiffer, apart in ((True, ratio >= GAP_CONTRAST), (False, ratio <= 1 / GAP_CONTRAST)):
            depth[stiffer].append(float(deep[on & apart].max(initial=0.0)))
    for deep in depth.values():
        links = [link for link in close if min(deep[link[0]], deep[link[1]]) > 0]
        unresolved = [gap for i, j, _shift, gap, r_a in links if gap > _ROUND * r_a and max(deep[i], deep[j]) >= GAP_SHARE * gap]
        if unresolved and _spans(len(curved), [link[:3] for link in links]):
            found.append(min(unresolved))
    return min(found) if found else None


def estimate(result, component, scale, mirrored, given) -> tuple:
    """``(solution, shape, gap)`` of a run result: what each part adds to the tensor, (loads, loads) in its unit, and
    ``narrow_gap``'s length or None. ``given``: the material values of the solver's call, by region."""
    from galerkin.stress_recovery import recovered_cell_tensor
    mesh, elastic = result.mesh, result.elastic
    given = {k: v for k, v in given.items() if k != "plane"}
    solution = np.asarray(result.tensor) - recovered_cell_tensor(mesh, result.solution, **given)
    curved = curved_features(component, scale, mirrored)
    if not curved:
        return solution, np.zeros_like(solution), None
    keys = ("youngs_modulus", "poisson_ratio") if elastic else ("thermal_conductivity",)
    table = [tuple(given[k].get(r, 1.0 if k != "poisson_ratio" else 0.0) for k in keys) for r in mesh.region_names]
    laws = np.array(_laws(table, result.kind, result.doc.sole_physics()[1].get("plane")))
    cells, sizes = np.asarray(result._cells(), dtype=np.int64), np.asarray(result._measures(), dtype=float)
    stress = np.asarray(result.solution.stress if elastic else result.solution.heat_flux, dtype=float)
    interfaces = _interfaces(cells, np.asarray(mesh.regions))
    return (solution, shape_error(mesh, cells, sizes, stress, laws, curved, interfaces),
            narrow_gap(mesh, cells, laws, curved, interfaces))


def _thermal_shape(result, curved, given) -> tuple:
    """What the flat faces add to the conductivity (3, 3) and to the expansion (3,) of an elastic cell; 0 without a solution."""
    conductivity, expansion = getattr(result, "conductivity", None), getattr(result, "expansion", None)
    if not curved or conductivity is None and expansion is None:
        return 0.0, 0.0
    mesh, cells, sizes = result.mesh, np.asarray(result._cells(), dtype=np.int64), np.asarray(result._measures(), dtype=float)
    interfaces, names, flow, growth = _interfaces(cells, np.asarray(mesh.regions)), mesh.region_names, 0.0, 0.0
    if conductivity is not None:
        flux = np.asarray(conductivity.heat_flux, dtype=float)
        laws = np.array([np.eye(3) * given["thermal_conductivity"].get(r, 1.0) for r in names])
        flow = shape_error(mesh, cells, sizes, flux, laws, curved, interfaces)
    if expansion is not None:
        laws = np.array(_laws([(given["youngs_modulus"].get(r, 1.0), given["poisson_ratio"].get(r, 0.0)) for r in names], result.kind, None))
        growth = expansion_shape_error(
            mesh, cells, sizes, np.asarray(result.tensor, dtype=float), np.asarray(result.solution.stress, dtype=float),
            np.asarray(expansion.stress, dtype=float), laws,
            np.array([given["linear_expansion_coefficient"].get(r, 0.0) for r in names]), curved, interfaces)
    return flow, growth


def effective_values(tensor, order, elastic) -> dict:
    """``{name: value}`` of what is read off a tensor: its diagonal and, in elasticity, the moduli in its inverse."""
    what = "stiffness" if elastic else "conductivity"
    out = {f"effective {what} in ({a}, {a})": v for a, v in zip(order, np.diag(tensor))}
    if elastic:
        try:
            moduli = 1 / np.diag(np.linalg.inv(tensor))
        except np.linalg.LinAlgError:
            moduli = np.zeros(len(order))
        out.update({(f"modulus along {a[0]}" if a[0] == a[1] else f"shear modulus {a}") + ", from the inverse of the tensor,": v
                    for a, v in zip(order, moduli)})
    return out


def _off(tensor, error, order, elastic) -> dict:
    """``{name: computed over true value - 1}`` when ``error`` is what the tensor has too much; 1 at most."""
    found, left = (effective_values(t, order, elastic) for t in (tensor, tensor - error))
    return {k: min(float(found[k] / left[k]) - 1, 1.0) if left[k] > 0 else 1.0 for k in found}


def worst_value(tensor, error, order, elastic) -> tuple:
    """The name and the share of the effective value that is furthest ``_off``."""
    off = _off(tensor, error, order, elastic)
    name = max(off, key=lambda k: abs(off[k]))
    return name, off[name]


#: the part of the largest expansion of a cell's materials that its effective expansion is compared with at least: one that
#: nearly cancels is not off by 100 % for a small error
LEAST_EXPANSION = 0.1


def thermal_values(result, given, curved, own=None) -> dict:
    """``{name: share}`` for what a 3D elastic cell gives beside its stiffness, the conductivity and the free expansion of
    ``result.conductivity`` and ``result.expansion``. ``curved``: see ``curved_features``.
    ``own``: a dict that takes the same without the part of the flat faces."""
    from galerkin.stress_recovery import recovered_cell_expansion, recovered_cell_tensor
    materials, mesh, out = result.doc.si["materials"], result.mesh, {}
    value = lambda key: {region: float(materials[m][key]) for region, m in result.region_materials.items()}
    conductivity, expansion = getattr(result, "conductivity", None), getattr(result, "expansion", None)
    given = {**given, **{key: value(key) for key, there in (("thermal_conductivity", conductivity), ("linear_expansion_coefficient", expansion))
                         if there is not None}}
    flow, growth = _thermal_shape(result, curved, given)
    if conductivity is not None:
        k = given["thermal_conductivity"]
        tensor = np.asarray(conductivity.thermal_conductivity, dtype=float)
        error = tensor - recovered_cell_tensor(mesh, conductivity, thermal_conductivity=k)
        out.update(_off(tensor, error + flow, "xyz", False))
        if own is not None:
            own.update(_off(tensor, error, "xyz", False))
    if expansion is not None:
        alpha = given["linear_expansion_coefficient"]
        found = np.asarray(expansion.linear_expansion_coefficient, dtype=float)
        left = recovered_cell_expansion(mesh, (result.solution, expansion), linear_expansion_coefficient=alpha,
                                        **{k: given[k] for k in ("youngs_modulus", "poisson_ratio")})
        least = LEAST_EXPANSION * max(abs(a) for a in alpha.values())
        for into, true in ((out, left[:3] - growth), (own, left[:3])):
            if into is not None:
                into.update({f"linear expansion along {'xyz'[i]}": float((found[i] - true[i]) / max(abs(true[i]), least, 1e-300)) for i in range(3)})
    return out


def warn(doc, result, element_size, order, given) -> None:
    """Append ``W-CELL-MESH`` when an effective value is estimated further off than ``LIMIT``, one of its two parts further than ``PART``,
    or a gap is left unresolved.
    ``element_size`` in metres; ``order``: the tensor's component names; ``given``: see ``estimate``."""
    from physmat.units import Diagnostic
    from ._moisture_resolution import _length
    mirrored = doc.sole_physics()[1]["cell"] != "whole"
    solution, shape, gap = estimate(result, doc.component, 1e-12, mirrored, given)
    tensor, what = np.asarray(result.tensor), "stiffness" if result.elastic else "conductivity"
    name, off = worst_value(tensor, solution + shape, order, result.elastic)
    alone = _off(tensor, solution, order, result.elastic)                      # what the linear elements do, without the flat faces
    flat = off - alone[name]
    thermal = thermal_values(result, given, curved_features(doc.component, 1e-12, mirrored), alone)
    whole = {**_off(tensor, solution + shape, order, result.elastic), **thermal}
    parts = {k: max(abs(alone[k]), abs(whole[k] - alone[k])) for k in whole}
    most_of = max(parts, key=parts.get)
    most = parts[most_of]
    other = max(thermal, key=lambda k: abs(thermal[k]), default=None)
    if other is not None and abs(thermal[other]) > abs(off):
        name, off, flat = other, thermal[other], 0.0
    materials = doc.si["materials"]
    soft = max(float(materials[m]["poisson_ratio"]) for m in result.region_materials.values()) if result.elastic else 0.0
    if abs(off) > LIMIT:
        finer = element_size * (AIM / abs(off)) ** (1 / ORDER)
        lost = f", {100 * abs(flat):.2g} % of it because flat faces stand for the curved surfaces" if abs(flat) > LIMIT / 3 else ""
        much = f"about {100 * abs(off):.2g} %" + (" or more" if off >= 1 else "")
        doc.diagnostics.append(Diagnostic(CODE, "mesh.element_size",
            f"the elements are large for this cell: by estimate the {name} is {much} too "
            f"{'high' if off > 0 else 'low'}{lost}. Try an element_size of about {_length(finer)}, and run again: the "
            "run says so if it is not enough" + ("" if gap is None else f". The gap of {_length(gap)} between curved surfaces is "
                                                 "not resolved either, and the error can be larger than this")
            + (f". At a poisson_ratio of {soft:g} linear cells stay too stiff on much finer meshes" if soft >= STIFF_POISSON else "")))
    elif gap is not None:
        doc.diagnostics.append(Diagnostic(CODE, "mesh.element_size",
            f"the gap of {_length(gap)} between two curved surfaces is not resolved: the flat faces of the mesh lie "
            f"{100 * GAP_SHARE:.0f} % of it or more away from the curves, and the materials differ {GAP_CONTRAST:.0f} times or "
            f"more. The effective {what} can be off by 5 % to tens of per cent. Use a smaller element_size and compare two sizes"))
    elif most > PART:
        doc.diagnostics.append(Diagnostic(CODE, "mesh.element_size",
            f"the elements are large for this cell: by estimate two errors of the {most_of}, of about {100 * most:.2g} % each, nearly cancel. "
            f"Linear elements make it too {'high' if alone[most_of] > 0 else 'low'}, and flat faces that stand for the curved surfaces too "
            f"{'low' if alone[most_of] > 0 else 'high'}. The estimates are not exact enough to rely on that. Try an element_size of about "
            f"{_length(element_size * (AIM / most) ** (1 / ORDER))}, and run again"))
