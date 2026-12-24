# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONVECTION-CORNER``: the heat coarse elements let through where a fixed temperature meets convection.

Beside a corner where a boundary held at T0 meets one with convection (h_c, T_amb), the temperature leaves T0 as the
distance to the power ``power``: 1 at a right angle, 1/2 on a flat boundary, 1/3 at an inward corner of 270 degrees, and what
the conductivities and angles around the corner make it where materials meet there. Elements that are coarse for it, or for
the distance k/h_c over which the convection sets in, let too much heat through. The excess is the energy of the error over
T0 - T_amb, so it is estimated from the solved temperatures: ``CONDUCTION`` times the energy k |grad T|^2 in the
elements around the corner plus ``CONVECTION`` times h_c e (T0 - T)^2, T being that at the far end of the first convective
edge, of length e. Both factors were fitted, for linear and for quadratic elements, to wedges of one material from 45 to
270 degrees without a source.

The result converges as the mesh is refined, so it is only reported: nothing is refused or changed."""
import math
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

#: the estimated excess, as a share of the convective heat rate, above which it is reported
EXCESS_LIMIT = 0.05
#: the smallest share of the present element length that is recommended
FINEST = 1e-3
#: 1/power of the fitted wedges: their angles, 45, 60, 90, 135, 180 and 270 degrees, over 90
SPREAD = (0.5, 2 / 3, 1.0, 1.5, 2.0, 3.0)
#: {order of the elements: the factor at each SPREAD}
CONDUCTION = {1: (0.074, 0.065, 0.216, 0.401, 0.544, 0.843), 2: (0.0, 0.0, 0.0, 0.024, 0.116, 0.246)}
CONVECTION = {1: (0.132, 0.146, 0.164, 0.182, 0.190, 0.196), 2: (0.045, 0.050, 0.069, 0.099, 0.113, 0.132)}


@dataclass(frozen=True)
class Corner:
    """One corner of a mesh: ``name`` of its convection, ``place`` (m), ``length`` (m) of the first convective edge,
    ``biot`` = h_c length/k, ``power`` of the distance, ``drop`` = (T0 - T)/(T0 - T_amb) along that edge, and the two
    parts of the excess heat rate (W/m; W in 3D, or over the revolution)."""
    name: str
    place: np.ndarray
    length: float
    biot: float
    power: float
    drop: float
    conduction: float
    convection: float

    def excess(self, factor=1.0):
        """The excess heat rate with elements of ``factor`` times the present length: the drop follows
        x/(1.25 - x) ~ length^power (at most 0.8), the power beside the corner and the limit of a coarse element."""
        if factor == 1.0:
            return self.conduction + self.convection
        x = min(self.drop, 1.2)
        rise = x / (1.25 - x) * factor ** min(self.power, 0.8)
        smaller = (1.25 * rise / (1.0 + rise) / x) ** 2 if x > 0 else 0.0
        return smaller * (self.conduction + factor * self.convection)


def _factor(fitted, p):
    """The fitted factor at the power ``p``, between the wedges; beyond 270 degrees on the line of the last two,
    as far as the power 0.1."""
    spread = min(1.0 / p, 10.0)
    if spread > SPREAD[-1]:
        return fitted[-1] + (fitted[-1] - fitted[-2]) / (SPREAD[-1] - SPREAD[-2]) * (spread - SPREAD[-1])
    return float(np.interp(spread, SPREAD, fitted))


def power(sectors):
    """The power of the distance beside a corner of ``sectors`` ((angle, conductivity), ...), from the fixed temperature
    round to the convective side: the smallest p for which sin and cos of p times the angle join between them."""
    def past(p):
        phase, before = 0.0, None
        for angle, k in sectors:
            if before is not None:
                phase = math.atan(math.tan(phase) * k / before)
            phase, before = phase + p * angle, k
            if phase >= math.pi / 2:
                return True
        return False
    low, high = 0.0, math.pi / (2.0 * max(angle for angle, _k in sectors))
    for _ in range(50):
        middle = 0.5 * (low + high)
        low, high = (low, middle) if past(middle) else (middle, high)
    return high


def _cell_conductivity(mesh, cells, conductivity, temperature):
    """``f(cell)``: the conductivity of a cell in W/(m K), a k(T) model at the cell's mean temperature: a number, or the
    matrix of a direction-dependent one, given as that matrix or as its values along the axes, for the whole mesh, per
    region or per cell."""
    dimension = np.shape(mesh.nodes)[1]
    regions, names = getattr(mesh, "regions", None), getattr(mesh, "region_names", None)

    def value(cell):
        k = conductivity[names[int(regions[cell])]] if isinstance(conductivity, Mapping) else conductivity
        if hasattr(k, "evaluate"):
            return float(np.asarray(k.evaluate(np.array([temperature[cells[cell]].mean()]))).ravel()[0])
        k = np.asarray(k, dtype=float)
        if k.ndim == 3 or (k.ndim == 1 and not isinstance(conductivity, Mapping) and len(k) == len(cells)):
            k = k[cell]
        if k.ndim == 0:
            return float(k)
        return (np.diag(k) if k.ndim == 1 else k)[:dimension, :dimension]
    return value


def corners(mesh, conductivity, fixed, convection, temperature, axisymmetric=False, midpoint=None):
    """``(found, rates)`` of the last temperatures (K) of a linear solve on a triangle or tetrahedron mesh.

    ``fixed`` holds the nodes at a prescribed temperature, ``convection`` ``{name: (h_c, T_amb)}`` on ``mesh.boundary_edges`` or
    ``mesh.tagged_faces``. ``found`` has a ``Corner`` for every convective edge with one fixed end (every face with one
    fixed edge), in W/m (W in 3D, W over the revolution when ``axisymmetric``). For quadratic elements ``midpoint(a, b)`` gives the temperatures halfway
    between the nodes ``a`` and ``b`` (arrays). ``rates`` is ``{name: outward convective heat rate}``."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    solid = nodes.shape[1] == 3
    cells = np.asarray(mesh.tets if solid else mesh.triangles)
    sides = mesh.tagged_faces if solid else mesh.boundary_edges
    held = np.zeros(len(nodes), dtype=bool)
    ids = np.fromiter(fixed, dtype=np.int64, count=len(fixed))
    held[ids[ids < len(nodes)]] = True                                       # a quadratic mesh also fixes midpoints
    conductivity_of = _cell_conductivity(mesh, cells, conductivity, temperature)
    order = 1 if midpoint is None else 2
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
    # the cells around each corner: a node in 2D, an edge in 3D
    around = {}
    corner_nodes = np.zeros(len(nodes), dtype=bool)
    corner_nodes[np.concatenate([facet[on] for *_rest, facet, on in wanted])] = True
    keys = {tuple(sorted(facet[on].tolist())) for *_rest, facet, on in wanted}
    for cell in np.flatnonzero(corner_nodes[cells].sum(axis=1) >= (2 if solid else 1)).tolist():
        inside = [n for n in cells[cell].tolist() if corner_nodes[n]]
        for key in ([tuple(sorted((a, b))) for i, a in enumerate(inside) for b in inside[i + 1:]] if solid else [(n,) for n in inside]):
            if key in keys:
                around.setdefault(key, []).append(cell)
    for name, h_c, ambient, facet, on in wanted:
        key = tuple(sorted(facet[on].tolist()))
        at, far = nodes[list(key)], int(facet[~on][0])
        sectors, energy = _around(nodes, cells, around[key], key, far, held, conductivity_of, temperature)
        if sectors is None:                                                  # no fixed side: one held point
            continue
        start = float(np.mean(temperature[list(key)]))
        jump = abs(start - ambient)
        if solid:
            along = float(np.linalg.norm(at[1] - at[0]))
            e = float(np.linalg.norm(np.cross(at[1] - at[0], nodes[far] - at[0]))) / along
            energy *= 3.0                                    # the cells around an edge fill a third of its length
        else:
            along = 2.0 * math.pi * float(at[0][0]) if axisymmetric else 1.0
            e = float(np.linalg.norm(nodes[far] - at[0]))
            energy *= along
        p, drop = power(sectors), abs(start - float(temperature[far]))
        if not jump > 0:
            continue
        found.append(Corner(name, at.mean(axis=0), e, h_c * e / sectors[-1][1], p, drop / jump,
                            _factor(CONDUCTION[order], p) * energy / jump,
                            _factor(CONVECTION[order], p) * h_c * e * along * drop * drop / jump))
    return found, rates


def _around(nodes, cells, near, key, far, held, conductivity_of, temperature):
    """``(((angle, conductivity), ...), energy)``: the cells ``near`` a corner ``key`` (a node, or the two of an edge in
    3D) from its fixed side round to the convective one, whose other node is ``far``, and the sum of k |grad T|^2 over
    their areas (volumes). ``(None, 0)`` when that round meets no fixed side. Where the conductivity depends on the
    direction, the angles and conductivities are those of the equal problem in which it does not."""
    others = {cell: [n for n in cells[cell].tolist() if n not in key] for cell in near}
    origin = nodes[key[0]]
    axis = None if len(key) == 1 else (nodes[key[1]] - origin) / np.linalg.norm(nodes[key[1]] - origin)

    def direction(n):
        v = nodes[n] - origin
        v = v if axis is None else v - axis * float(v @ axis)
        return v / np.linalg.norm(v)
    sectors, energy = [], 0.0
    while True:
        cell = next((c for c, pair in others.items() if far in pair), None)
        if cell is None:
            return None, 0.0
        a, b = others.pop(cell)
        following = b if a == far else a
        k = conductivity_of(cell)
        first, second = direction(far), direction(following)
        matrix = None if isinstance(k, float) else k
        if matrix is None:
            cosine = float(first @ second)
        else:
            # across the corner: a matrix K is a number, sqrt(det K), in the coordinates K^(-1/2) x
            across = second - first * float(first @ second)
            plane = np.stack([first, across / np.linalg.norm(across)])
            flat = plane @ matrix @ plane.T
            a, b = plane @ first, plane @ second
            inverse = np.linalg.inv(flat)
            cosine = float(a @ inverse @ b) / math.sqrt(float(a @ inverse @ a) * float(b @ inverse @ b))
            k = math.sqrt(float(np.linalg.det(flat)))
        sectors.append((math.acos(min(max(cosine, -1.0), 1.0)), k))
        corner = cells[cell]
        sides = nodes[corner[1:]] - nodes[corner[0]]
        gradient = np.linalg.solve(sides, temperature[corner[1:]] - temperature[corner[0]])
        along = float(gradient @ gradient) * k if matrix is None else float(gradient @ matrix @ gradient)
        energy += along * abs(float(np.linalg.det(sides))) / math.factorial(len(sides))
        if held[following]:
            return tuple(reversed(sectors)), energy
        far = following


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


def finer(found, rate):
    """The factor on every element length at the corners that brings the excess to four fifths of ``EXCESS_LIMIT`` of the
    convective heat rate, ``rate`` (W/m or W) being the one with the present excess in it."""
    def total(factor):
        return math.fsum(corner.excess(factor) for corner in found)
    rest = max(rate - total(1.0), 0.0)
    low, high = 0.0, 1.0
    for _ in range(60):
        middle = 0.5 * (low + high)
        if total(middle) > 0.8 * EXCESS_LIMIT * (rest + total(middle)):
            high = middle
        else:
            low = middle
    return low


def _rounded_down(value):
    """``value`` with two significant digits, never more than it is: a length to refine to."""
    if not value > 0 or not math.isfinite(value):
        return "0"
    digit = 10.0 ** (math.floor(math.log10(value)) - 1)
    return f"{math.floor(value / digit * (1 + 1e-12)) * digit:.2g}"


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
    found, rates = corners(mesh, arguments["thermal_conductivity"], fixed, convection, temperature, axisymmetric, midpoint)
    rate = sum(abs(v) for v in rates.values())
    if not math.isfinite(rate):                  # inputs at the ends of a double: the solver's own checks speak
        return
    parts = [corner.excess() for corner in found]
    if not found or not math.isfinite(math.fsum(parts)) or not math.fsum(parts) > EXCESS_LIMIT * rate:
        return
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    share = math.fsum(parts) / rate
    worst = found[int(np.argmax(parts))]
    name = worst.name.removeprefix("selection:")                  # the mesh tag of a 3D selection
    unit = "W" if len(worst.place) == 3 or axisymmetric else "W/m"
    factor = finer(found, rate)
    ambient = convection[worst.name][1]
    way = "out" if float(temperature[np.argmin(np.linalg.norm(np.asarray(mesh.nodes) - worst.place, axis=1))]) > ambient else "in"
    entry = next(iter(doc.si["physics"]))
    diagnostic = Diagnostic(
        "W-CONVECTION-CORNER", f"physics.{entry}.convection.{name}.heat_transfer_coefficient",
        f"where {name!r} meets a fixed temperature, at ({', '.join(f'{c:.4g}' for c in worst.place)}) m, the elements are too "
        f"coarse for its heat_transfer_coefficient (h e/k = {worst.biot:.3g} for the element length e = {worst.length:.3g} m): they let "
        f"{way} about {math.fsum(parts):.3g} {unit} too much heat, {100 * share:.2g} % of the convective heat rate "
        f"{rate:.3g} {unit}. " + (
            f"Elements of {_rounded_down(factor * worst.length)} m there ({_rounded_down(factor)} of the present size) "
            f"bring it below {100 * EXCESS_LIMIT:g} %" if factor >= FINEST else
            "Finer elements bring it down too slowly to help: the flux at this corner is nearly singular. End the fixed "
            "temperature away from the convection, or replace it by convection to that temperature"))
    given = ((doc.data["physics"][entry].get("convection") or {}).get(name) or {}).get("heat_transfer_coefficient")
    reason = (given.get("accept") or {}).get(diagnostic.code) if isinstance(given, dict) else None
    if reason is not None:
        diagnostic = acknowledge(diagnostic, reason)
    if diagnostic not in list(doc.diagnostics):
        doc.diagnostics.append(diagnostic)
