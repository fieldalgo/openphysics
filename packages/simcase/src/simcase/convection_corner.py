# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONVECTION-CORNER``: the heat one coarse element lets out where a fixed temperature meets convection.

Where a boundary held at T0 meets one with convection (h_c, T_amb), the flux beside the corner is k (T0 - T_amb) over
the angle and the distance, until h_c (T0 - T_amb) limits it at a distance k/h_c. A linear element of length e at the
corner carries T0 along the convective side instead, and lets out too much when Bi = h_c e/k is not small. The excess,
over k (T0 - T_amb), depends on Bi alone (2D, per metre; in 3D per length of the common edge). ``excess`` is a fit to
it, measured on a right-angled plate with linear triangles, within 25 % for Bi from 0.2 to 40, and another for quadratic
elements, whose excess is smaller, within 40 %.

The result converges as the mesh is refined, so it is only reported: nothing is refused or changed."""
import math
from collections.abc import Mapping

import numpy as np

#: the estimated excess, as a share of the convective heat rate, above which it is reported
EXCESS_LIMIT = 0.05


def excess(biot, order=1):
    """The excess heat rate over ``k |T0 - T_amb|`` (per metre) of an element of ``biot`` = h_c e/k at the corner, with
    a temperature of polynomial ``order`` 1 or 2."""
    if order == 2:
        return 0.02 * biot / (biot ** -0.87 + 0.189) if biot > 0 else 0.0
    return 0.16 * biot / (biot ** -0.66 + 0.56) if biot > 0 else 0.0         # 0.16 b^1.66/(1 + 0.56 b^0.66), any b


def _cell_conductivity(mesh, cells, conductivity, temperature):
    """``f(cell)``: the conductivity of a cell in W/(m K), a k(T) model at the cell's mean temperature."""
    regions, names = getattr(mesh, "regions", None), getattr(mesh, "region_names", None)

    def value(cell):
        k = conductivity[names[int(regions[cell])]] if isinstance(conductivity, Mapping) else conductivity
        if hasattr(k, "evaluate"):
            return float(np.asarray(k.evaluate(np.array([temperature[cells[cell]].mean()]))).ravel()[0])
        k = np.asarray(k, dtype=float)
        return float(k) if k.ndim == 0 else float(k[cell])
    return value


def corners(mesh, conductivity, fixed, convection, temperature, axisymmetric=False, midpoint=None):
    """``(found, rates)`` of the last temperatures (K) of a linear solve on a triangle or tetrahedron mesh.

    ``fixed`` holds the nodes at a prescribed temperature, ``convection`` ``{name: (h_c, T_amb)}`` on ``mesh.boundary_edges`` or
    ``mesh.tagged_faces``. ``found`` has, for every convective edge with one fixed end (every face with one fixed
    edge), ``(name, position, e, biot, scale)``: its excess heat rate is ``excess(biot) * scale`` in W/m (W in 3D, W
    over the revolution when ``axisymmetric``). For quadratic elements ``midpoint(a, b)`` gives the temperatures halfway
    between the nodes ``a`` and ``b`` (arrays). ``rates`` is ``{name: outward convective heat rate}``."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    solid = nodes.shape[1] == 3
    cells = np.asarray(mesh.tets if solid else mesh.triangles)
    sides = mesh.tagged_faces if solid else mesh.boundary_edges
    held = np.zeros(len(nodes), dtype=bool)
    ids = np.fromiter(fixed, dtype=np.int64, count=len(fixed))
    held[ids[ids < len(nodes)]] = True                                       # a quadratic mesh also fixes midpoints
    conductivity_of = _cell_conductivity(mesh, cells, conductivity, temperature)
    found, rates, wanted = [], {}, []
    for name, (h_c, ambient) in convection.items():
        facets = np.asarray(sides[name], dtype=np.int64).reshape(-1, 3 if solid else 2)
        p = nodes[facets]
        if solid:
            size = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        else:
            size = np.linalg.norm(p[:, 1] - p[:, 0], axis=1)
            if axisymmetric:
                size = size * 2.0 * math.pi * p[:, :, 0].mean(axis=1)
        mean = temperature[facets].mean(axis=1)
        if midpoint is not None:                    # exact for a quadratic: Simpson on an edge, the midpoints on a face
            halves = [midpoint(facets[:, i], facets[:, j]) for i, j in (((0, 1), (1, 2), (2, 0)) if solid else ((0, 1),))]
            mean = sum(halves) / 3.0 if solid else (mean + 2.0 * halves[0]) / 3.0
        rates[name] = float(np.sum(h_c * size * (mean - ambient)))
        if h_c > 0:
            on = held[facets]
            wanted += [(name, h_c, ambient, facets[i], on[i]) for i in np.flatnonzero(on.sum(axis=1) == (2 if solid else 1))]
    if not wanted:
        return found, rates
    # the cell behind each of these facets: the one that holds all its nodes
    marked = np.zeros(len(nodes), dtype=bool)
    marked[np.concatenate([facet for *_rest, facet, _on in wanted])] = True
    near = np.flatnonzero(marked[cells].sum(axis=1) >= (3 if solid else 2))
    behind = {}
    for cell in near.tolist():
        corner = cells[cell].tolist()
        for i in range(len(corner)):
            behind[tuple(sorted(corner[:i] + corner[i + 1:]))] = cell
    for name, h_c, ambient, facet, on in wanted:
        k = conductivity_of(behind[tuple(sorted(facet.tolist()))])
        at, free = nodes[facet[on]], nodes[facet[~on]][0]
        jump = abs(float(np.mean(temperature[facet[on]])) - ambient)
        if solid:
            along = float(np.linalg.norm(at[1] - at[0]))
            e = float(np.linalg.norm(np.cross(at[1] - at[0], free - at[0]))) / along
        else:
            along = 2.0 * math.pi * float(at[0][0]) if axisymmetric else 1.0
            e = float(np.linalg.norm(free - at[0]))
        found.append((name, at.mean(axis=0), e, h_c * e / k, k * jump * along))
    return found, rates


def midpoints(edges, nodes, temperature):
    """``f(a, b)`` of a quadratic temperature: its values halfway between the nodes ``a`` and ``b`` (arrays), stored
    after the ``nodes`` vertex values in the order of ``edges`` (E, 2)."""
    edges = np.sort(np.asarray(edges, dtype=np.int64), axis=1)
    keys = edges[:, 0] * nodes + edges[:, 1]
    order = np.argsort(keys)

    def values(a, b):
        wanted = np.minimum(a, b) * nodes + np.maximum(a, b)
        return temperature[nodes + order[np.searchsorted(keys, wanted, sorter=order)]]
    return values


def finer(found, rate, order=1):
    """The factor on every element length at the corners that brings the excess to ``EXCESS_LIMIT`` of the convective
    heat rate, ``rate`` (W/m or W) being the one with the present excess in it."""
    def total(factor):
        return sum(excess(factor * biot, order) * scale for *_place, biot, scale in found)
    rest = max(rate - total(1.0), 0.0)
    low, high = 0.0, 1.0
    for _ in range(60):
        middle = 0.5 * (low + high)
        if total(middle) > EXCESS_LIMIT * (rest + total(middle)):
            high = middle
        else:
            low = middle
    return low


@np.errstate(all="ignore")
def flag(doc, mesh, arguments, temperature, axisymmetric=False, midpoint=None):
    """Add ``W-CONVECTION-CORNER`` to ``doc`` for a solve's galerkin ``arguments`` (``thermal_conductivity``,
    ``prescribed_temperature`` by node or boundary, ``convection``) and its nodal ``temperature``, (N,) or (times, N): of
    a transient the last time is read. ``midpoint`` as ``corners`` takes it, for quadratic elements only."""
    convection, fixed = arguments.get("convection"), arguments.get("prescribed_temperature")
    if not convection or not fixed:
        return
    temperature = np.asarray(temperature, dtype=float)
    temperature = temperature[-1] if temperature.ndim == 2 else temperature
    if any(isinstance(key, str) for key in fixed):
        sides = getattr(mesh, "tagged_faces", None) or mesh.boundary_edges
        fixed = np.unique(np.concatenate([np.asarray(sides[tag], dtype=np.int64).ravel() for tag in fixed])).tolist()
    order = 1 if midpoint is None else 2
    found, rates = corners(mesh, arguments["thermal_conductivity"], fixed, convection, temperature, axisymmetric, midpoint)
    rate = sum(abs(v) for v in rates.values())
    if not math.isfinite(rate):                  # inputs at the ends of a double: the solver's own checks speak
        return
    parts = [excess(biot, order) * scale for *_place, biot, scale in found]
    if not found or not math.isfinite(math.fsum(parts)) or not math.fsum(parts) > EXCESS_LIMIT * rate:
        return
    from physmat.units import Diagnostic
    share = math.fsum(parts) / rate
    name, place, e, biot, _scale = found[int(np.argmax(parts))]
    name = name.removeprefix("selection:")                  # the mesh tag of a 3D selection
    unit = "W" if len(place) == 3 or axisymmetric else "W/m"
    factor = finer(found, rate, order)
    diagnostic = Diagnostic(
        "W-CONVECTION-CORNER", f"physics.{next(iter(doc.si['physics']))}.convection.{name}",
        f"where {name!r} meets a fixed temperature, at ({', '.join(f'{c:.4g}' for c in place)}) m, the elements are too "
        f"coarse for its heat_transfer_coefficient (h e/k = {biot:.3g} for the element length e = {e:.3g} m): they let out "
        f"about {math.fsum(parts):.3g} {unit} too much heat, {100 * share:.2g} % of the convective heat rate "
        f"{rate:.3g} {unit}. Elements of about {factor * e:.2g} m there ({factor:.2g} of the present size) bring it "
        f"below {100 * EXCESS_LIMIT:g} %")
    if diagnostic not in list(doc.diagnostics):
        doc.diagnostics.append(diagnostic)
