# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONVECTION-CORNER``: the heat rate that coarse elements get wrong where a fixed temperature meets convection.

Beside a corner where a boundary held at T0 meets one with convection (h_c, T_amb), the temperature leaves T0 as the
distance to the power ``power``: 1 at a right angle, 1/2 on a flat boundary, 1/3 at an inward corner of 270 degrees, and what
the conductivities and angles around the corner make it where materials meet there. Elements that are coarse for it, or for
the distance k/h_c over which the convection sets in, change the heat rate.

The change is the energy that the error of the temperature shares with the error of w, the share of T0 - T_amb that reaches
each point when nothing else heats the body. Without a source or a flux the two are one, up to T0 - T_amb, and the change is
read from the solved temperatures: ``CONDUCTION`` times the energy k |grad T|^2 in the elements around the corner plus
``CONVECTION`` times h_c e (T0 - T)^2, T being that at the far end of the first convective edge, of length e. A source makes
that larger than w can be: most of it is then a smooth temperature, which the elements hold exactly. ``LARGEST`` is what w
gives in a body much larger than k/h_c, and in a smaller body it is less by the size to the power 2 - 2 ``power``. Where the corner is singular (``power`` below 1) the change is the geometric mean of
the two, and elsewhere the smaller. All were fitted, for linear and for quadratic elements, to wedges of one material
without a source.

The result converges as the mesh is refined, so it is only reported: nothing is refused or changed."""
import math
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

from .diagnostics import guarded_check

#: the estimated excess, as a share of the convective heat rate, above which it is reported
EXCESS_LIMIT = 0.05
#: the smallest share of the present element length that is recommended
FINEST = 1e-3
#: 1/power of the fitted wedges: their angles, 45, 60, 90, 135, 180 and 270 degrees, over 90
SPREAD = (0.5, 2 / 3, 1.0, 1.5, 2.0, 3.0)
#: {order of the elements: the factor at each SPREAD}
CONDUCTION = {1: (0.074, 0.065, 0.216, 0.401, 0.544, 0.843), 2: (0.0, 0.0, 0.0, 0.024, 0.116, 0.246)}
CONVECTION = {1: (0.132, 0.146, 0.164, 0.182, 0.190, 0.196), 2: (0.045, 0.050, 0.069, 0.099, 0.113, 0.132)}


#: 1/power (the angle over 90 degrees) and h_c e/k of ``LARGEST``
WEDGES = (2 / 9, 0.5, 2 / 3, 1.0, 1.5, 2.0, 3.0)
BIOTS = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0)
#: {order: the excess heat rate over k (T0 - T_amb), per metre, in a wedge much larger than k/h_c}
LARGEST = {
    1: ((4.8e-06, 3.16e-05, 0.00025, 0.00165, 0.013, 0.0858, 0.738, 4.21, 25.6),
        (7.93e-05, 0.000347, 0.00175, 0.00766, 0.0386, 0.229, 1.49, 6.23, 29.8),
        (0.00019, 0.000704, 0.00296, 0.011, 0.0584, 0.323, 1.74, 6.68, 29.3),
        (0.000473, 0.00158, 0.00589, 0.0196, 0.0997, 0.455, 2.06, 7.31, 31.1),
        (0.00212, 0.00555, 0.0159, 0.0513, 0.201, 0.682, 2.47, 7.97, 31.0),
        (0.00506, 0.0114, 0.0289, 0.079, 0.286, 0.849, 2.71, 8.29, 30.9),
        (0.0163, 0.0367, 0.0855, 0.18, 0.438, 1.07, 3.04, 8.81, 32.5)),
    2: ((5.8e-09, 7.83e-08, 1.36e-06, 1.83e-05, 0.000318, 0.0043, 0.0745, 0.839, 8.65),
        (1.71e-07, 1.67e-06, 2.02e-05, 0.000197, 0.00239, 0.0233, 0.283, 1.75, 10.9),
        (4.43e-07, 4.1e-06, 4.7e-05, 0.000436, 0.005, 0.0463, 0.417, 2.08, 10.9),
        (6.21e-06, 4.05e-05, 0.000317, 0.00207, 0.0162, 0.104, 0.626, 2.54, 12.0),
        (0.000152, 0.000616, 0.00286, 0.0116, 0.0554, 0.22, 0.873, 2.99, 12.2),
        (0.00138, 0.00333, 0.00874, 0.0254, 0.101, 0.321, 1.06, 3.32, 12.4),
        (0.00653, 0.0159, 0.0386, 0.0818, 0.198, 0.478, 1.31, 3.67, 13.2))}
#: h_c L/k of a body, L the size of its convective boundary, below which w falls short of ``LARGEST``
SMALL = 0.5
#: the scatter of the wedges about ``LARGEST`` that is allowed before it limits an estimate
SCATTER = 1.25


@dataclass(frozen=True)
class Corner:
    """One corner of a mesh: ``name`` of its convection, ``place`` (m), ``length`` (m) of the first convective edge,
    ``biot`` = h_c length/k, ``power`` of the distance, ``order`` of the elements, and ``change`` of the outward heat rate
    (W/m; W in 3D, or over the revolution)."""
    name: str
    place: np.ndarray
    length: float
    biot: float
    power: float
    order: int
    change: float

    def excess(self, factor=1.0):
        """The change of the outward heat rate with elements of ``factor`` times the present length."""
        if factor == 1.0 or self.change == 0.0:
            return self.change
        return self.change * largest(factor * self.biot, self.power, self.order) / largest(self.biot, self.power, self.order)


def largest(biot, p, order):
    """``LARGEST`` at ``biot`` and the power ``p``, on straight lines between the logarithms and beyond them. For ``p``
    below 1/3 it is that of 270 degrees with the slope 2 ``p`` that an element much shorter than k/h_c has."""
    if not biot > 0 or not math.isfinite(biot):
        return biot if biot > 0 else 0.0
    x, knots = math.log(biot), np.log(BIOTS)
    i = int(np.clip(np.searchsorted(knots, x) - 1, 0, len(knots) - 2))
    t = (x - knots[i]) / (knots[i + 1] - knots[i])
    rows = np.log(np.array(LARGEST[order])[:, i:i + 2])
    value = math.exp(min(700.0, float(np.interp(1.0 / p, WEDGES, rows[:, 0] + t * (rows[:, 1] - rows[:, 0])))))
    return value * biot ** (2.0 * p - 2.0 / 3.0) if p < 1 / 3 and biot < 1.0 else value


def _change(energy, limit, jump, p):
    """The size of the change of the heat rate, for the ``energy`` of the solved temperature's error (W K), that
    of w's, ``limit`` (W/K), and ``jump`` = |T0 - T_amb|."""
    if not math.isfinite(energy) or not math.isfinite(limit):
        return math.nan                                      # inputs at the ends of a double: nothing is reported
    if energy <= limit * jump * jump:
        return energy / jump if jump > 0 else 0.0
    if not limit > 0:
        return 0.0
    singular = min(max(3.0 - 3.0 * p, 0.0), 1.0)                      # 0 from the power 1, 1 up to 2/3
    if not jump > 0:
        return math.sqrt(limit * energy) if singular == 1.0 else 0.0
    return limit * jump * (energy / limit / jump / jump) ** (0.5 * singular)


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
    found, rates, wanted, areas, extent = [], {}, [], {}, {}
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
        areas[name] = float(size.sum())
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
    for name in {name for name, *_rest in wanted}:
        across = [nodes[facet[on]] for other, *_rest, facet, on in wanted if other == name]
        shared = sum(float(np.linalg.norm(p[1] - p[0])) if solid else 2.0 * math.pi * p[0][0] if axisymmetric else 1.0 for p in across)
        extent[name] = areas[name] / shared if shared > 0 else 0.0           # the length of the boundary from the corner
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
        p, k = power(sectors), sectors[-1][1]
        drop, biot = start - float(temperature[far]), h_c * e / k
        change = _change(_factor(CONDUCTION[order], p) * energy + _factor(CONVECTION[order], p) * h_c * e * along * drop * drop,
                         SCATTER * largest(biot, p, order) * k * along
                         * min(1.0, h_c * extent[name] / k / SMALL) ** (2.0 - 2.0 * min(p, 1.0)), jump, p)
        # a singular corner lets through too much in the direction of its own drop, which a source can turn round
        change = math.copysign(change, drop if p < 5 / 6 else start - ambient)
        found.append(Corner(name, at.mean(axis=0), e, biot, p, order, change))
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


def _by_boundary(found, factor=1.0):
    """``{name: the change of its outward heat rate}`` with elements of ``factor`` times the present length."""
    out = {}
    for corner in found:
        out[corner.name] = out.get(corner.name, 0.0) + corner.excess(factor)
    return out


def finer(found, rates):
    """The factor on every element length at the corners that brings the changes to four fifths of ``EXCESS_LIMIT`` of
    the convective heat rate, ``rates`` ({name: outward W/m or W}) having the present changes in it."""
    now = _by_boundary(found)
    rest = {name: rate - now.get(name, 0.0) for name, rate in rates.items()}

    def over(factor):
        then = _by_boundary(found, factor)
        rate = sum(abs(value + then.get(name, 0.0)) for name, value in rest.items())
        return sum(abs(value) for value in then.values()) > 0.8 * EXCESS_LIMIT * rate
    low, high = 0.0, 1.0
    for _ in range(60):
        middle = 0.5 * (low + high)
        low, high = (low, middle) if over(middle) else (middle, high)
    return low


def _rounded_down(value):
    """``value`` with two significant digits, never more than it is: a length to refine to."""
    if not value > 0 or not math.isfinite(value):
        return "0"
    digit = 10.0 ** (math.floor(math.log10(value)) - 1)
    return f"{math.floor(value / digit * (1 + 1e-12)) * digit:.2g}"


@np.errstate(all="ignore")
@guarded_check("The convection at the corners")
def flag(doc, mesh, arguments, temperature, axisymmetric=False, midpoint=None, lower_bound=""):
    """Add ``W-CONVECTION-CORNER`` to ``doc`` for a solve's galerkin ``arguments`` (``thermal_conductivity``,
    ``prescribed_temperature`` by node or boundary, ``convection``) and its nodal ``temperature``, (N,) or (times, N): of
    a transient the last time is read. ``midpoint`` as ``corners`` takes it, for quadratic elements only.
    ``lower_bound``, when given, is a sentence added to the message: a kind whose measured excess was larger than
    this estimate says so there (thermal.buoyant3d)."""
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
    changes = _by_boundary(found)
    change = sum(abs(value) for value in changes.values())
    if not found or not math.isfinite(change) or not change > EXCESS_LIMIT * rate:
        return
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    boundary = max(changes, key=lambda n: abs(changes[n]))
    worst = max((corner for corner in found if corner.name == boundary), key=lambda corner: abs(corner.change))
    name = worst.name.removeprefix("selection:")                  # the mesh tag of a 3D selection
    unit = "W" if len(worst.place) == 3 or axisymmetric else "W/m"
    factor = finer(found, rates)
    way = "out" if rates[boundary] >= 0 else "in"
    amount = "much" if changes[boundary] * rates[boundary] >= 0 else "little"
    entry = next(iter(doc.si["physics"]))
    diagnostic = Diagnostic(
        "W-CONVECTION-CORNER", f"physics.{entry}.convection.{name}.heat_transfer_coefficient",
        f"where {name!r} meets a fixed temperature, at ({', '.join(f'{c:.4g}' for c in worst.place)}) m, the elements are too "
        f"coarse for its heat_transfer_coefficient (h e/k = {worst.biot:.3g} for the element length e = {worst.length:.3g} m): they let "
        f"{way} about {change:.3g} {unit} too {amount} heat, {100 * change / rate:.2g} % of the convective heat rate "
        f"{rate:.3g} {unit}. " + (
            f"Elements of {_rounded_down(factor * worst.length)} m there ({_rounded_down(factor)} of the present size) "
            f"bring it below {100 * EXCESS_LIMIT:g} %" if factor >= FINEST else
            "Finer elements bring it down too slowly to help: the flux at this corner is nearly singular. End the fixed "
            "temperature away from the convection, or replace it by convection to that temperature") + lower_bound)
    given = ((doc.data["physics"][entry].get("convection") or {}).get(name) or {}).get("heat_transfer_coefficient")
    reason = (given.get("accept") or {}).get(diagnostic.code) if isinstance(given, dict) else None
    if reason is not None:
        diagnostic = acknowledge(diagnostic, reason)
    if diagnostic not in list(doc.diagnostics):
        doc.diagnostics.append(diagnostic)
