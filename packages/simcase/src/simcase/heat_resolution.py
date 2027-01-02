# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-HEAT-RESOLUTION``: a 2D steady heat solve that a finer mesh moves.

After a linear ``thermal.steady2d`` solve (a region document, a rectangle document or the heat entry of a 2D chain),
each triangle of the solve's mesh is cut in four at the middles of its edges, once, or twice where sixteen times the
triangles are at most ``TWICE``, and the same problem is solved again on it with the same arguments. The highest and
the lowest temperature of the two solves, extrapolated as for linear elements (the error falls with the square of the
size), give the error of the run at either end:

    e = (T_end - T_end,fine) / span / (1 - 4**-L),   span = max(T_max,fine - T_low, T_high - T_min,fine)

with ``T_low`` and ``T_high`` the lowest and highest temperature the document gives (held temperatures and ambients), or
the solve's own: the rise of a heated body or the drop of a cooled one. The end that moves more is judged; beyond
``LIMIT`` the document warns, with the place the finer solve moves most and an element size for it. Where the side of a
heat flux meets a thin layer that conducts badly, the heat leaves across the layer's thickness: one linear element
across it cannot bend, and the peak there was 5 to 34 % low with no warning before.

The check reads the solve and writes no number of it. Where ``W-SOURCE-RESOLUTION`` or ``W-CONVECTION-CORNER`` has
already warned for the document it says nothing more (one finding, one warning). It is not made, and ``SKIPPED`` says
why, for a solve that is not linear in the temperature (a conductivity model or table, radiation, natural convection,
radiation exchange), with motion, with quadratic elements or curved sides, and on a mesh of more than ``ONCE / 4``
triangles."""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .diagnostics import guarded_check

CODE = "W-HEAT-RESOLUTION"
SKIPPED = "I-HEAT-RESOLUTION-SKIPPED"
LIMIT = 0.025          # of the peak rise: beyond it the run's peak is said to move
AIM = 0.0025           # the error the advised element size is for, with the square law
TWICE = 20_000         # at most this many triangles after two cuts: cut twice
ONCE = 200_000         # at most this many after one cut: cut once; beyond it the check is not made
NOT_LINEAR = ("radiation", "natural_convection", "enclosure_radiation")
ANSWERED = ("W-SOURCE-RESOLUTION", "W-CONVECTION-CORNER")


def halved(mesh):
    """``mesh`` with each triangle cut in four, and ``parent`` (4T,), the triangle each new one lies in. The nodes of
    ``mesh`` keep their numbers; a node at the middle of each edge follows them. Regions, side names and selections go
    with the triangles and edges they were on."""
    from galerkin.mesh import Mesh
    nodes, cells = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int)
    count = len(nodes)
    sides = np.sort(np.concatenate([cells[:, [0, 1]], cells[:, [1, 2]], cells[:, [2, 0]]]), axis=1)
    found, place = np.unique(sides[:, 0] * count + sides[:, 1], return_inverse=True)
    ends = np.column_stack([found // count, found % count])
    middle = count + place.reshape(3, len(cells))
    a, b, c = cells.T
    ab, bc, ca = middle
    triangles = np.vstack([np.column_stack([a, ab, ca]), np.column_stack([ab, b, bc]),
                           np.column_stack([ca, bc, c]), np.column_stack([ab, bc, ca])])

    def cut(edges):
        edges = np.asarray(edges, dtype=int).reshape(-1, 2)
        key = np.sort(edges, axis=1)
        mid = count + np.searchsorted(found, key[:, 0] * count + key[:, 1])
        return np.vstack([np.column_stack([edges[:, 0], mid]), np.column_stack([mid, edges[:, 1]])])

    boundary_edges = {tag: cut(edges) for tag, edges in mesh.boundary_edges.items()}
    selection = getattr(mesh, "selection_edges", None)
    regions = getattr(mesh, "regions", None)
    fine = Mesh(np.vstack([nodes, nodes[ends].mean(axis=1)]), triangles,
                {tag: np.unique(edges) for tag, edges in boundary_edges.items()}, boundary_edges=boundary_edges,
                regions=None if regions is None else np.tile(np.asarray(regions), 4),
                region_names=None if regions is None else list(mesh.region_names),
                selection_edges=None if not selection else {tag: cut(edges) for tag, edges in selection.items()})
    return fine, np.tile(np.arange(len(cells)), 4), ends


def _held(prescribed, mesh, ends):
    """The held temperatures of ``mesh`` on its halved mesh: a node held by number gives its number again, and the node
    at the middle of a side edge whose two ends are held is held at their mean. A side held by name stays by name."""
    if not isinstance(prescribed, Mapping) or not prescribed:
        return prescribed
    numbered = {int(k): v for k, v in prescribed.items() if not isinstance(k, str)}
    out = dict(prescribed)
    if numbered:
        count = len(mesh.nodes)
        edges = np.unique(np.sort(np.concatenate([np.asarray(e, dtype=int).reshape(-1, 2)
                                                  for e in mesh.boundary_edges.values()]), axis=1), axis=0)
        key = ends[:, 0] * count + ends[:, 1]
        for i, j in edges:
            if i in numbered and j in numbered:
                out[count + int(np.searchsorted(key, i * count + j))] = 0.5 * (numbered[i] + numbered[j])
    return out


def _skipped(arguments) -> str | None:
    """Why the check is not made for these arguments, or None."""
    conductivity = arguments.get("thermal_conductivity")
    values = conductivity.values() if isinstance(conductivity, Mapping) else [conductivity]
    if any(hasattr(k, "evaluate") for k in values):
        return "its conductivity depends on the temperature"
    if any(np.ndim(k) for k in values):
        return "its conductivity depends on the direction"
    for key in NOT_LINEAR:
        if arguments.get(key):
            return f"it has {key.replace('_', ' ')}"
    if arguments.get("motion") is not None:
        return "it has motion"
    if int(arguments.get("element_order", 1)) != 1 or arguments.get("curved_edges"):
        return "it has quadratic elements or curved sides"
    return None


def _source(value, fine, parent):
    """The heat source on the halved mesh: a source per element is each new triangle's parent's."""
    from galerkin.heat_source import ElementHeatSource
    if isinstance(value, ElementHeatSource):
        return ElementHeatSource(fine, np.asarray(value.values, dtype=float)[parent])
    return value


def _given(arguments, temperature) -> tuple[float, float]:
    """The lowest and the highest temperature the document gives (held temperatures and ambients), or the solve's own."""
    given = [float(v) for v in (arguments.get("prescribed_temperature") or {}).values() if np.ndim(v) == 0]
    given += [float(ambient) for _, ambient in (arguments.get("convection") or {}).values()]
    return (min(given), max(given)) if given else (float(np.min(temperature)), float(np.max(temperature)))


def _region_at(mesh, point):
    """The name of the region whose triangle holds ``point`` (the one it lies deepest in), or None without regions."""
    names, regions = getattr(mesh, "region_names", None), getattr(mesh, "regions", None)
    if not names or regions is None:
        return None
    nodes, cells = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int)
    a, b, c = nodes[cells[:, 0]], nodes[cells[:, 1]], nodes[cells[:, 2]]
    cross = lambda u, v: u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
    area = cross(b - a, c - a)
    weights = np.stack([cross(b - point, c - point), cross(c - point, a - point), cross(a - point, b - point)], axis=1) / area[:, None]
    return str(names[int(np.asarray(regions)[int(np.argmax(weights.min(axis=1)))])])


@guarded_check("The element size")
def flag(doc, mesh, arguments, temperature, solve) -> None:
    """Add ``W-HEAT-RESOLUTION`` (or ``I-HEAT-RESOLUTION-SKIPPED``) to ``doc``, a document of one physics entry:
    ``mesh`` and the galerkin ``arguments`` of its linear steady heat solve, its nodal ``temperature`` and ``solve``,
    ``galerkin.thermal.solve_steady_heat``."""
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    from .heat_contact import CODE as CONTACT
    if any(d.code in (*ANSWERED, CONTACT) for d in doc.diagnostics):   # smaller elements do not mend a contact without an area
        return                                                          # one finding, one warning
    name = next(iter(doc.si["physics"]))
    triangles = len(mesh.triangles)
    why = _skipped(arguments)
    if why is None and 4 * triangles > ONCE:
        why = f"its mesh has {triangles} triangles, more than the {ONCE // 4} this check solves again"
    if why is not None:
        report_late(doc, Diagnostic(SKIPPED, f"physics.{name}", (
            f"the mesh was not checked against a finer one: {why}. Compare a run on a mesh with half the element "
            "size")))
        return
    levels = 2 if 16 * triangles <= TWICE else 1
    temperature = np.asarray(temperature, dtype=float)
    fine, held, source = mesh, arguments.get("prescribed_temperature"), arguments.get("heat_source_density")
    spread = temperature                               # the run's field, linear in each triangle, on the finer nodes
    for _ in range(levels):
        finer, parent, ends = halved(fine)
        held, source, fine = _held(held, fine, ends), _source(source, finer, parent), finer
        spread = np.concatenate([spread, spread[ends].mean(axis=1)])
    finer_temperature = np.asarray(solve(fine, **{**arguments, "prescribed_temperature": held,
                                                  "heat_source_density": source}).temperature, dtype=float)
    low, high = _given(arguments, temperature)
    top, bottom = float(np.max(finer_temperature)), float(np.min(finer_temperature))
    span = max(top - low, high - bottom)                # the rise above the lowest given, or the drop below the highest
    if not np.isfinite(span) or not span > 1e-9 * max(1.0, abs(high)):
        return                                                          # one temperature all through
    ends_moved = ((float(np.max(temperature)) - top) / span, (float(np.min(temperature)) - bottom) / span)
    which = int(abs(ends_moved[1]) > abs(ends_moved[0]))
    error = ends_moved[which] / (1.0 - 4.0 ** -levels)
    if not abs(error) > LIMIT:
        return
    moved = np.abs(finer_temperature - spread)
    point = np.asarray(fine.nodes, dtype=float)[int(np.argmax(moved))]
    nodes, cells = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int)
    node = int(np.argmin(np.sum((nodes - point) ** 2, axis=1)))                 # the run's node nearest that place
    around = cells[np.any(cells == node, axis=1)]
    longest = max(float(np.linalg.norm(nodes[i] - nodes[j])) for cell in around for i in cell for j in cell)
    size = longest * (AIM / abs(error)) ** 0.5
    where = ", ".join(f"{x:.4g}" for x in point)
    region = _region_at(mesh, point)
    give = (f": give region {region!r} that element_size" if region else "") + ", then run again"
    report_late(doc, Diagnostic(CODE, f"physics.{name}", (
        f"a mesh with each triangle cut in {4 ** levels} moves the temperature by {100 * float(moved.max()) / span:.3g} % "
        f"of the span at ({where}) m, and the {('highest', 'lowest')[which]} temperature is {100 * abs(error):.3g} % of "
        f"the span too {'high' if error > 0 else 'low'} on this mesh: the elements there are too large for the heat "
        f"that passes. Use elements of about {size:.2g} m there{give} and see whether this check still warns")))
