# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-MODE-WINDOW`` and ``W-WAVELENGTH-MESH`` of ``em.modes2d``: a box whose walls press on a guided mode, a mesh too coarse for it,
and modes that the walls may have pushed below the cladding index.

Lengths are in one unit throughout, k in its inverse. Errors are those of b = (n_eff^2 - n_ref^2) / (n_max^2 - n_ref^2), n_ref the largest
index below n_eff. Judged on random fibres and slabs in docs/packages/simcase/waveguide_tutorial.md."""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import eigh_tridiagonal

#: the estimated error of b above which a mode is reported
LIMIT = 0.04
#: c of the mesh part, c int h^2 |k^2 eps - beta^2|^2 |E|^2 / int |E|^2 / k^2, per formulation: chosen on 1,219 modes
MESH = {"scalar": 0.08, "vector": 0.05}
#: the part of the sum of the wall effects, which push both ways in a vector mode, that is added to their difference
BOTH_WAYS = 0.2
#: the shift of a mode that lies below the film between two walls, over its distance from the film's own mode
PRESSED = 2.0
#: the far side of the strip in which the tail of the components held at zero is taken, over 1/kappa
STRIP = 0.75
#: a mode whose strength at a wall, in the layers that go through it, is above this part of its mean over the box has no tail there
SPREAD = 0.9
#: a mode is said to be possibly guided when it lies less than this part of the empty box's lowest deficit below the cladding
PUSHED = 0.5
WALLS = {"left": (0, min), "right": (0, max), "bottom": (1, min), "top": (1, max)}


def _beside(corner, axis, side) -> tuple:
    """The position of one wall, the triangles with an edge on it, and the corners that lie on it."""
    at = side(corner[:, :, axis].ravel())
    on = np.abs(corner[:, :, axis] - at) < 1e-9 * float(np.ptp(corner.reshape(-1, 2), axis=0).max())
    return at, np.flatnonzero(on.sum(axis=1) == 2), on


def _film_beta2(corner, eps, k, axis, on, beside, ends, along_layers) -> float:
    """The largest beta^2 of the layers along a wall, as if they went on beyond it: of -(w u')' - k^2 w eps u = -beta^2 w u over the
    wall's edges, w = 1 for a field along the layers and 1/eps (u is then the magnetic field) for one across them. ``ends``: whether u
    is zero at the lower and the upper end."""
    other = 1 - axis
    spans = np.sort(np.array([corner[t][on[t]][:, other] for t in beside]), axis=1)
    order = np.argsort(spans[:, 0])
    parts = 8                                                # of each edge: the error of the index is then far below that of the mesh
    steps = np.repeat((spans[order, 1] - spans[order, 0]) / parts, parts)
    layer = np.repeat(eps[beside][order], parts)
    weight = np.ones(len(layer)) if along_layers else 1.0 / layer
    stiff, mass, load = weight / steps, weight * steps / 2.0, k * k * weight * layer * steps / 2.0
    diagonal = np.append(load - stiff, 0.0) + np.append(0.0, load - stiff)
    lumped = np.append(mass, 0.0) + np.append(0.0, mass)
    kept = slice(1 if ends[0] else 0, -1 if ends[1] else None)
    scale = 1.0 / np.sqrt(lumped)
    main, side = (diagonal * scale ** 2)[kept], (stiff * scale[:-1] * scale[1:])
    side = side[kept.start:len(side) - (1 if ends[1] else 0)]
    return float(eigh_tridiagonal(main, side, select="i", select_range=(len(main) - 1, len(main) - 1), eigvals_only=True)[0])


def deficit(nodes, triangles, permittivity, k, cladding, index, boundary, formulation) -> float | None:
    """How far a mode of effective ``index`` lies below the ``cladding`` index, over what the walls alone take from the lowest mode of the
    box without a guide: (pi / w)^2 for each pair of walls that a scalar mode meets as zeros, a quarter of it for one such wall, and for
    each pair in a vector mode. Below 1 the guide holds the mode up, and in a larger box it may be guided. A pair of which one touches a
    material above the cladding index cuts the guide, as a plane of symmetry does, and does not count for a vector mode; a scalar mode is
    zero at an electric wall whatever it touches. None when no pair counts."""
    corner, eps = np.asarray(nodes, dtype=float)[np.asarray(triangles)], np.asarray(permittivity).real
    lowest = 0.0
    for pair in (("left", "right"), ("bottom", "top")):
        touched = np.concatenate([_beside(corner, *WALLS[name])[1] for name in pair])
        if formulation == "vector" and np.any(eps[touched] > cladding ** 2 * (1.0 + 1e-9)):
            continue
        zeros = 2 if formulation == "vector" else sum(boundary[name] == "pec" for name in pair)
        lowest += (zeros * math.pi / (2.0 * np.ptp(corner[:, :, WALLS[pair[0]][0]]))) ** 2
    return float((cladding ** 2 - index ** 2) * k * k / lowest) if lowest > 0 else None


def errors(nodes, triangles, regions, permittivity, k, index, field, boundary, formulation) -> dict | None:
    """The estimated errors of b of one mode, or None for one that is not guided.

    ``field`` is (T, 3) at the centroids, or (T, 1) for a scalar mode; ``permittivity`` (T,). At a wall that touches a material of an
    index above the mode's, a film that goes on beyond it, the mode decays as the film's own mode allows, kappa^2 = beta^2 - beta_film^2.
    When that is no decay, or less than one of e across twice the box (it may be half of one), the wall is a plane of symmetry and has no part. At any other wall the
    mode decays as exp(-kappa x): between the free tail, of
    amplitude A at the wall, and its image the field is 2 A sinh(kappa d) where the wall holds it at zero and 2 A cosh(kappa d) where it
    holds its slope, and the wall moves beta^2 by -/+ 2 kappa int A^2 dl / int |E|^2 dA."""
    corner = np.asarray(nodes, dtype=float)[np.asarray(triangles)]
    eps, n2 = np.asarray(permittivity).real, float(np.real(index)) ** 2
    below = eps[eps < n2]
    if not len(below) or not eps.max() > n2:
        return None
    contrast = eps.max() - below.max()
    one, two = corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]
    area = np.abs(one[:, 0] * two[:, 1] - one[:, 1] * two[:, 0]) / 2.0
    square = np.mean(np.sum((corner - np.roll(corner, 1, axis=1)) ** 2, axis=2), axis=1)
    centre, intensity = corner.mean(axis=1), np.sum(np.abs(field) ** 2, axis=1)
    total, kappa2 = float(intensity @ area) * k * k * contrast, k * k * (n2 - eps)
    walls, down, up, films = {}, 0.0, 0.0, {}
    for name, (axis, side) in WALLS.items():
        at, beside, on = _beside(corner, axis, side)
        length = np.array([np.ptp(corner[t][on[t]][:, 1 - axis]) for t in beside])
        if np.any(kappa2[beside] <= 0):
            across = [w for w, (other, _side) in WALLS.items() if other != axis]            # lower end first
            strength = np.sum(np.abs(field[beside]) ** 2 * length[:, None], axis=0)
            along_layers = formulation == "scalar" or strength[axis] + strength[2] >= strength[1 - axis]
            ends = [(boundary[w] == "pec") == along_layers for w in across]
            film = k * k * n2 - _film_beta2(corner, eps, k, axis, on, beside, ends, along_layers)
            width = float(np.ptp(corner[:, :, axis]))
            held = boundary[name] == "pec" and (formulation == "scalar" or not along_layers)
            films.setdefault(axis, []).append((name, -film, 2.0 / width, held))
            if film <= 0.25 / width ** 2 or strength.sum() * width > SPREAD * float(intensity @ area):
                continue
            kappa = np.full(len(beside), math.sqrt(film))
        else:
            kappa = np.sqrt(kappa2[beside])
        depth = kappa * np.abs(centre[beside, axis] - at)
        zero, slope = 4.0 * np.sinh(depth) ** 2, 4.0 * np.cosh(depth) ** 2
        part = np.abs(field[beside]) ** 2
        electric = boundary[name] == "pec"
        if formulation == "scalar":
            held, free = (part[:, 0], 0.0) if electric else (0.0, part[:, 0])
        elif electric:
            # an edge element holds half the slope of the component along the wall, a nodal one all of it
            held, free = 4.0 * part[:, 1 - axis] + part[:, 2], part[:, axis]
        else:
            held, free = part[:, axis] / 2.25, part[:, 1 - axis] + part[:, 2]
        weight = 2.0 * kappa * length / total
        low, high = float(np.sum(weight * held / zero)), float(np.sum(weight * free / slope))
        if formulation == "vector":
            # what the wall holds at zero is small beside it, and dividing the mesh's noise there by a small sinh^2 makes a tail of it: take
            # the tail from a strip a little further in, where there are triangles in it
            mean = float(kappa @ length / length.sum())
            deep = min(STRIP / mean, float(np.ptp(corner[:, :, axis])) / 4.0)
            away = np.abs(centre[:, axis] - at)
            through = np.any(kappa2[beside] <= 0)
            strip = np.flatnonzero((away > deep / 3.0) & (away <= deep) & (through | (kappa2 > 0)))
            if area[strip].sum() > 0.5 * length.sum() * deep * 2.0 / 3.0:
                rate = np.full(len(strip), mean) if through else np.sqrt(kappa2[strip])
                inner = np.abs(field[strip]) ** 2
                inner = inner[:, 1 - axis] + inner[:, 2] if electric else inner[:, axis]
                part_in = 2.0 * rate * inner / (4.0 * np.sinh(rate * away[strip]) ** 2)
                low = float(part_in @ area[strip]) / (deep * 2.0 / 3.0) / total
        down, up = down + low, up + high
        walls[name] = (low + high, float(kappa @ length / length.sum()))
    for pair in films.values():
        # films go through both walls and the mode lies below both of their own: it is no tail in either. Where the wall of the thinner
        # one holds the field at zero, that wall presses the mode there: a mode of the guide lies above the film's and one of the film on
        # it, so the distance is at least the missing part. A wall with more film is a plane that cuts the guide
        least = min(gap for _name, gap, _kappa, _held in pair)
        pressing = [(name, kappa) for name, gap, kappa, held in pair if held and gap < 1.1 * least]
        if len(pair) == 2 and least > 0 and pressing:
            missing = PRESSED * least / (k * k * contrast)
            down += missing
            walls.update({name: (missing, kappa) for name, kappa in pressing})
    mesh = MESH[formulation] * square * kappa2 ** 2 * intensity * area / total
    worst = int(np.argmax(np.bincount(regions, mesh)))
    mine = regions == worst
    return {"box": abs(up - down) + BOTH_WAYS * (up + down), "walls": walls, "mesh": float(mesh.sum()), "region": worst,
            "length": math.sqrt(float(np.average(square[mine], weights=mesh[mine]))) if mesh[mine].sum() > 0 else 0.0}


def study_point(where, tri, permittivity, wavelength, boundary, result, cladding) -> tuple:
    """``(where, worst errors, its mode, modes found, deficit of the next)`` of one closed solve ``result`` of ``physics_em_modes2d.solve``.
    ``cladding`` is None for a scalar solve, which returns its modes below the cladding with the others: the cladding is then the largest
    index at the walls that the material of the guide does not reach, such as the substrate below a rib whose slab goes through the side
    walls."""
    k, eps = 2.0 * np.pi / wavelength, np.asarray(permittivity).real
    vector = "vector_field" in result
    neff, below = np.real(np.asarray(result["neff"])), result.get("below")
    if vector:
        field = result["vector_field"].electric
    else:
        field = np.asarray(result["fields"])[np.asarray(tri.triangles)].mean(axis=1)[:, :, None]
        corner = np.asarray(tri.nodes, dtype=float)[np.asarray(tri.triangles)]
        at_walls = [eps[_beside(corner, *wall)[1]].max() for wall in WALLS.values()]
        regions = np.asarray(tri.regions)
        spread = max(float(np.ptp(eps[regions == r])) for r in np.unique(regions))        # of one material, as a temperature makes it
        outside = [e for e in at_walls if 0 < e < eps.max() * (1.0 - 1e-9) - spread]
        if outside:
            cladding = math.sqrt(max(outside))
            low = neff[neff <= cladding]
            below = float(low.max()) if len(low) and low.max() > 0 else None
        else:
            cladding = 0.0
    kept = np.flatnonzero(neff > cladding)
    found = [(errors(tri.nodes, tri.triangles, np.asarray(tri.regions), eps, k, neff[j], field[:, j], boundary,
                     "vector" if vector else "scalar"), int(j)) for j in kept]
    found = [(e, j) for e, j in found if e is not None]
    worst, mode = max(found, key=lambda e: e[0]["box"] + e[0]["mesh"]) if found else (None, 0)
    return where, worst, mode, len(kept), None if below is None else deficit(
        tri.nodes, tri.triangles, eps, k, cladding, below, boundary, "vector" if vector else "scalar")


def _metres(value) -> str:
    return f"{value * 1e-6:.2g} m"


def findings(doc, points, names, requested) -> list:
    """The warnings of a study from ``(where, worst errors, its mode, found, deficit or None)`` of each point; lengths in micrometres."""
    from physmat.units import Diagnostic
    out, path = [], f"physics.{next(iter(doc.si['physics']))}"
    judged = [p for p in points if p[1] is not None and p[1]["box"] + p[1]["mesh"] > LIMIT]
    boxes, meshes = ([p for p in judged if p[1][key] > LIMIT / 2] for key in ("box", "mesh"))
    if boxes:
        where, e, mode, _found, _low = max(boxes, key=lambda p: p[1]["box"])
        most = max(value for value, _ in e["walls"].values())
        near = [f"{name} by {_metres(math.log(max(e['box'] / (0.3 * LIMIT), 1.5)) / (2.0 * kappa))}"
                for name, (value, kappa) in e["walls"].items() if value > 0.1 * most]
        out.append(Diagnostic("W-MODE-WINDOW", "geometry", (
            f"the box is small for mode {mode + 1} ({where}): its field reaches the walls, which shift the normalized index b by about "
            f"{min(e['box'], 1.0):.2g}. Move the walls out, {', '.join(near)} or more, and compare")))
    if meshes:
        where, e, mode, _found, _low = max(meshes, key=lambda p: p[1]["mesh"])
        size = e["length"] * max(math.sqrt(0.5 * LIMIT / e["mesh"]), 0.25)
        out.append(Diagnostic("W-WAVELENGTH-MESH", "mesh.element_size", (
            f"the mesh is coarse for mode {mode + 1} ({where}): its normalized index b may be off by about {min(e['mesh'], 1.0):.2g}. The "
            f"largest part comes from region {names[e['region']]!r}, whose elements are {_metres(e['length'])} long; try "
            f"{_metres(size)} or less there, and compare")))
    none = next((p for p in points if p[3] == 0 and not (p[4] is not None and p[4] < PUSHED)), None)
    if none is not None:
        out.append(Diagnostic("W-MODE-WINDOW", f"{path}.mode_count", (
            f"no mode is guided ({none[0]}): the first lies below the largest index at the walls beside the guide, so it is a mode of the box "
            "and moves with the walls. If the guide should hold one, make the box larger and compare")))
    pushed = [p for p in points if p[4] is not None and p[3] < requested and p[4] < PUSHED]
    if pushed:
        where, _e, _mode, found, low = min(pushed, key=lambda p: p[4])
        out.append(Diagnostic("W-MODE-WINDOW", f"{path}.mode_count", (
            f"{found} of {requested} modes are guided ({where}), and there may be more: the next lies below the cladding index by "
            f"{low:.2g} of what the walls alone would take from it, so in a larger box it may be guided. Make the box twice as large and "
            "compare")))
    return out
