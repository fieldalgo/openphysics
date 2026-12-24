# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How well the mesh and the time steps of a moisture run resolve the uptake after a sudden exposure (internal).

An exposed node takes its humidity at once, so the elements at the surface hold moisture that a real body has not
taken up yet. Until the moisture has gone deeper than about an element the uptake, and the swelling with it, comes out
too high. Three numbers per stored time, from the solution alone:

- ``space``: sum over the tetrahedra of (storage rate) x l^2 / D over the moisture taken up, l the tetrahedron's extent
  along the humidity gradient. The excess of a linear element's uptake is about 0.2 of it while it is small;
- ``exposure``: what the mesh held at once over 2 sqrt(D t / pi) C_sat |dw| A, summed over the exposed faces: all that a
  flat, thick body takes up by then;
- ``step``: the share of the uptake that the solver's last time step brought.

The limits were chosen on 320 runs and judged on others (docs/packages/simcase/moisture3d.md).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

SPACE_LIMIT = 0.2
EXPOSURE_LIMIT = 0.6
STEP_LIMIT = 0.15
#: the excess per unit of ``space``
EXCESS_PER_SPACE = 0.2
#: the advised element size over sqrt(D t)
ADVISED = 0.6
MESH_CODE = "W-EXPOSURE-MESH"
STEP_CODE = "W-STEP-UNBOUNDED"


@dataclass(frozen=True)
class Resolution:
    """The three numbers at one stored ``time`` (s from the exposure), the estimated relative ``excess`` of the uptake
    and the element size (m) that would resolve ``region``, the one of those that matter that needs the smallest. A time that is well resolved has upper bounds of the three
    numbers instead, no excess and no element size."""
    time: float
    space: float
    exposure: float
    step: float
    excess: float
    region: str
    element_size: float

    @property
    def coarse_mesh(self) -> bool:
        return self.space >= SPACE_LIMIT or self.exposure >= EXPOSURE_LIMIT

    @property
    def long_step(self) -> bool:
        return self.step >= STEP_LIMIT


def _within(space, exposure, step) -> bool:
    return space < SPACE_LIMIT and exposure < EXPOSURE_LIMIT and step < STEP_LIMIT


def _face_owners(tets, faces):
    """The tetrahedron (index into ``tets``) behind each boundary face."""
    corners = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    size = int(tets.max()) + 1
    key = (corners[:, 0] * size + corners[:, 1]) * size + corners[:, 2]
    wanted = np.sort(np.asarray(faces, dtype=np.int64), axis=1)
    order = np.argsort(key, kind="stable")
    place = np.searchsorted(key[order], (wanted[:, 0] * size + wanted[:, 1]) * size + wanted[:, 2])
    return order[place] // 4


def _meeting(covered) -> float:
    """What faces of several directions take up together over the sum of what each would alone. ``covered``: the (3, 3)
    sum of area x normal x normal, times the depth reached, over the volume; its eigenvalues are the shares of a block that
    its three pairs of faces wet, and where they meet the same part is wetted twice."""
    shares = np.clip(np.linalg.eigvalsh(covered), 0.0, 1.0)
    return float((1 - np.prod(1 - shares)) / shares.sum()) if shares.sum() > 0 else 1.0


def resolutions(mesh, history, stored, faces, inputs) -> list:
    """A ``Resolution`` per stored time after the first. ``history``: galerkin's moisture history with every solver
    time, ``stored`` the indices of the stored ones; ``faces``: the exposed permeable boundary triangles, each once;
    ``inputs``: the keywords of the diffusion solve. Empty when nothing is exposed to another humidity."""
    names = list(mesh.region_names)
    sealed = set(inputs["impermeable_regions"] or ())
    regions = np.asarray(mesh.regions)
    keep = ~np.isin(regions, [i for i, r in enumerate(names) if r in sealed])
    tets, regions = np.asarray(mesh.tets, dtype=np.int64)[keep], regions[keep]
    nodes = np.asarray(mesh.nodes, dtype=float)

    def per_region(key):
        return np.array([inputs[key].get(r, math.nan) for r in names])
    saturated = per_region("saturated_moisture_concentration")
    # a region's coefficient is a number, or a (3, 3) tensor: then the least of its directions, and ``along`` the one that counts
    given = [np.asarray(inputs["diffusion_coefficient"].get(r, math.nan), dtype=float) for r in names]
    diffusion = np.array([float(np.linalg.eigvalsh(d)[0]) if d.ndim else float(d) for d in given])

    def along(directions, of):
        """The coefficient of the regions ``of`` along unit vectors, one each; the least where a vector is 0."""
        out = diffusion[of]
        for k, d in enumerate(given):
            if d.ndim:
                mine = of == k
                value = np.einsum("fi,ij,fj->f", directions[mine], d, directions[mine])
                out[mine] = np.where(value > 0, value, out[mine])
        return out

    start = float(inputs["initial_relative_humidity"])
    jump = np.zeros(len(nodes))
    held = inputs["prescribed_relative_humidity"]
    jump[list(held)] = np.array(list(held.values())) - start
    if not np.any(jump):
        return []
    corners = nodes[tets]
    edges = corners[:, 1:] - corners[:, :1]
    capacity = np.abs(np.linalg.det(edges)) / 6 * saturated[regions]
    inverse = np.linalg.inv(edges)
    at_once = float(capacity @ np.abs(jump[tets].mean(axis=1)))
    faces = np.asarray(faces)
    behind = regions[_face_owners(tets, faces)]
    normal = np.cross(nodes[faces[:, 1]] - nodes[faces[:, 0]], nodes[faces[:, 2]] - nodes[faces[:, 0]]) / 2
    area = np.linalg.norm(normal, axis=1)
    volume = np.bincount(regions, np.abs(np.linalg.det(edges)) / 6, len(names))
    exposed = np.unique(behind)
    inward = along(normal / area[:, None], behind)
    deeper = np.sqrt(inward / diffusion[behind])                    # the depth reached over that of the least coefficient
    facing = {r: np.einsum("fi,fj->ij", normal[behind == r] / area[behind == r, None] * deeper[behind == r, None],
                           normal[behind == r]) / volume[r] for r in exposed}
    intake = area * np.abs(jump[faces]).mean(axis=1) * saturated[behind] * np.sqrt(inward)
    slowest = diffusion.copy()                                      # what a region's element size is advised for
    for r in exposed:
        wetted = (behind == r) & (intake > 0)
        if wetted.any():
            slowest[r] = inward[wetted].min()
    intake = np.bincount(behind, intake, len(names)) * 2 / math.sqrt(math.pi)
    time, humidity = np.asarray(history.time), history.relative_humidity
    # what the nodes alone bound: with every tetrahedron's longest edge for its extent, ``space`` and ``step`` can only be
    # larger, and a stored time whose bounds are below the limits needs no work per tetrahedron
    longest = np.max([((corners[:, a] - corners[:, b]) ** 2).sum(axis=1) for a in range(4) for b in range(a)], axis=0)
    held_by = np.bincount(tets.ravel(), np.repeat(capacity / 4, 4), len(nodes))
    spread = np.bincount(tets.ravel(), np.repeat(capacity / 4 * longest / diffusion[regions], 4), len(nodes))
    out = []
    for i in stored[1:]:
        now, before = np.asarray(humidity[i]), np.asarray(humidity[i - 1])
        t = float(time[i] - time[0])
        least = abs(float(held_by @ (now - start)))
        if least > 0:
            moved = np.abs(now - before)
            bounds = (float(spread @ moved) / float(time[i] - time[i - 1]) / least,
                      at_once / (float(intake.sum()) * math.sqrt(t)), float(held_by @ moved) / least)
            if _within(*bounds):
                out.append(Resolution(t, *bounds, 0.0, names[int(np.argmax(intake))], math.inf))
                continue
        change = now[tets].mean(axis=1) - start
        taken = float(capacity @ np.abs(change))
        if not taken > 0:
            continue
        gained = capacity * (now - before)[tets].mean(axis=1) * np.sign(change)
        slope = np.einsum("eij,ej->ei", inverse, now[tets[:, 1:]] - now[tets[:, :1]])
        size = np.linalg.norm(slope, axis=1)
        slope /= np.where(size > 0, size, 1.0)[:, None]
        extent = np.ptp(np.einsum("eij,ej->ei", corners, slope), axis=1)
        rate = gained / float(time[i] - time[i - 1])
        shares = np.bincount(regions, rate * extent ** 2 / along(slope, regions), len(names)) / taken
        space = float(shares.sum())
        planar = float(intake.sum()) * math.sqrt(t)
        exposure = at_once / planar
        if exposure >= EXPOSURE_LIMIT:
            depth = 2 * np.sqrt(diffusion * t / math.pi)
            together = sum(intake[r] * _meeting(facing[r] * depth[r]) for r in exposed) * math.sqrt(t)
            excess = max(taken / together - 1, 0.0)
        else:
            part = EXCESS_PER_SPACE * max(space, 0.0)
            excess = part / (1 + part)
        # the regions that need small elements: exposed, or holding a share of their own; the least diffusive decides
        need = (intake > 0) | (shares >= SPACE_LIMIT / 4)
        worst = int(np.argmin(np.where(need, slowest, np.inf)))
        out.append(Resolution(t, space, exposure, float(gained.sum()) / taken, excess, names[worst],
                              ADVISED * math.sqrt(float(slowest[worst]) * t)))
    return out


def _times(found, count) -> str:
    if len(found) == 1:
        return f"at t = {found[0].time:.4g} s"
    return f"at {len(found)} of the {count} study times after the first, t = {found[0].time:.4g} to {found[-1].time:.4g} s,"


def _length(value) -> str:
    unit, scale = next(((u, s) for u, s in (("m", 1.0), ("mm", 1e-3), ("um", 1e-6)) if value >= s), ("nm", 1e-9))
    return f"{value / scale:.2g} {unit}"


def warn(doc, found, *, maximum_step, stress, linear=False) -> None:
    """Append ``W-EXPOSURE-MESH`` and, for a given ``maximum_step`` that is too long, ``W-STEP-UNBOUNDED``. Times are
    counted from the first study time. ``linear``: the stress is on four-node tetrahedra."""
    from physmat.units import Diagnostic
    coarse = [r for r in found if r.coarse_mesh]
    if coarse:
        first, worst = coarse[0], max(coarse, key=lambda r: r.excess)
        much = (f"{1 + worst.excess:.2g} times the true amount" if worst.excess >= 1 else
                f"{max(100 * worst.excess, 1):.2g} % too high")
        doc.diagnostics.append(Diagnostic(
            MESH_CODE, "mesh.element_size",
            f"the moisture taken up {_times(coarse, len(found))} is too high{', and so is its swelling, while the largest stress at the surface can be too low' if stress else ''}"
            f": by estimate up to about {much}, at t = {worst.time:.4g} s. The elements at the surface fill at once, and "
            f"the moisture has not yet gone deeper than they are. For t = {first.time:.4g} s region {first.region} needs an "
            f"element_size of about {_length(first.element_size)}, 0.6 sqrt(D t); or do not use these times"
            + (". A part that bends is also too stiff on linear tetrahedra, and its bending can come out too small instead: use "
               "element_order 2" if stress and linear else "")))
    long = [r for r in found if r.long_step] if maximum_step is not None else []
    if long:
        worst = max(long, key=lambda r: r.step)
        first = min(long, key=lambda r: r.time)
        doc.diagnostics.append(Diagnostic(
            STEP_CODE, "study.time.maximum_step",
            f"maximum_step {maximum_step:.4g} s is long for this exposure: the last time step alone brings "
            f"{100 * min(worst.step, 1.0):.2g} % of the moisture taken up by t = {worst.time:.4g} s, and the uptake comes "
            f"out too low, by estimate about {min(40 * worst.step, 20):.2g} %. Give a maximum_step of {first.time / 20:.2g} s "
            "or less, 1/20 of the earliest such study time"))
