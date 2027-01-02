# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CREEPING-INERTIA``: a creeping flow whose left-out inertia would change its pressure drop, or its flow rate.

``flow.stokes2d`` and ``flow.stokes3d`` leave out inertia. In a step, a contraction or an orifice that is 6 to 10 % of the pressure drop at a
Reynolds number of 10; in a long straight duct it is nothing at any Reynolds number, so the Reynolds number cannot tell. ``judge`` reads it
from the solved creeping field and the density, without another solve, as the larger of

- *first order*: the kinetic energy that the flow gains between the two openings, over the viscous dissipation D. By the reciprocal theorem that is the
  relative error of the pressure drop, as long as it is small. It is taken as the integral of psi rho u.(u.grad)u. Where the fluid enters through an
  opening with a given stress, it also has to be brought up from a uniform profile, and the larger of the two sums counts;
- *second order*: the square of the integral of psi rho |(u.grad)u| |u| over D, all that is left where the flow reversed looks the same (a bend, a
  post between equal ends).

psi is 0 near a stress-free opening where the fluid leaves and 1 beyond 1.5 times 2 area / perimeter from it, if the duct is straight there. A creeping
flow changes its profile at such an end, the real one does not. The limit was fixed on 17 shapes and held on 12 others (183 flows compared with
Navier-Stokes on the same mesh): none that was more than 5 % off was silent, none that was less than 1 % off was warned about.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: the number above which ``W-CREEPING-INERTIA`` speaks
LIMIT = 0.0447
#: an opening through which more than this share of its flow runs the other way is judged without psi
RETURNING = 0.01
#: lengths and directions that count as equal: a share of the opening's size, and 1 - |cos|
FLAT, PARALLEL = 1e-4, 1e-6
_X, _W = np.polynomial.legendre.leggauss(4)
_X, _W = (_X + 1) / 2, _W / 2


class NotJudged(Exception):
    """Why ``judge`` gives no number."""


@dataclass
class _Opening:
    faces: np.ndarray           # (F, 2) or (F, 3) vertices
    normal: np.ndarray          # unit, outward
    origin: np.ndarray
    length: float               # 2 area / perimeter: the gap of a channel, the radius of a pipe
    given: bool                 # a velocity is prescribed on it
    rate: float                 # m^3/s (or m^2/s) out
    entering: float             # the part of it that runs in
    energy: float               # the integral of |u|^2 u.n / 2
    area: float


def outer_faces(cells):
    """``(faces, opposite)``: the exterior edges (F, 2) of triangles or faces (F, 3) of tetrahedra, and the vertex across from each."""
    cells = np.asarray(cells, dtype=np.int64)
    k = cells.shape[1]
    local = [[j for j in range(k) if j != i] for i in range(k)]
    faces = np.concatenate([cells[:, f] for f in local])
    opposite = np.concatenate([cells[:, i] for i in range(k)])
    _u, back, count = np.unique(np.sort(faces, axis=1), axis=0, return_inverse=True, return_counts=True)
    once = count[back.ravel()] == 1
    return faces[once], opposite[once]


def _rule(d, points):
    """``(shape values (Q, 3) or (Q, 6), weights (Q,), vertex values)`` on an edge or a face, exact for a cubic in a P2 velocity."""
    if d == 2:
        return np.column_stack([(1 - _X) * (1 - 2 * _X), _X * (2 * _X - 1), 4 * _X * (1 - _X)]), _W, np.column_stack([1 - _X, _X])
    a, b = (v.ravel() for v in np.meshgrid(_X, _X, indexing="ij"))
    weight = np.outer(_W, _W).ravel() * (1 - a) * 2                                         # the weights sum to 1
    lam = np.column_stack([1 - a - b * (1 - a), a, b * (1 - a)])
    return np.column_stack([lam * (2 * lam - 1), 4 * lam * lam[:, [1, 2, 0]]]), weight, lam


def _groups(faces):
    """A label per face: faces that share a vertex are one piece."""
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components
    nodes, back = np.unique(faces, return_inverse=True)
    back = back.reshape(faces.shape)
    rows = np.repeat(np.arange(len(faces)), faces.shape[1])
    touch = sp.csr_matrix((np.ones(len(rows)), (rows, back.ravel())), shape=(len(faces), len(nodes)))
    return connected_components(touch @ touch.T, directed=False)[1]


def _opening(nodes, faces, opposite, given, edges, velocity, axisymmetric):
    d, count = nodes.shape[1], len(nodes)
    corner = nodes[faces]
    if d == 2:
        along = corner[:, 1] - corner[:, 0]
        vector = np.column_stack([along[:, 1], -along[:, 0]])
        pairs = faces[:, None, :]
    else:
        vector = 0.5 * np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
        pairs = faces[:, [[0, 1], [1, 2], [2, 0]]]
    vector[np.einsum("fc,fc->f", vector, nodes[opposite] - corner[:, 0]) > 0] *= -1.0
    size = np.linalg.norm(vector, axis=1)
    normal = vector[0] / size[0]
    origin = corner.reshape(-1, d).mean(axis=0)
    width = float(np.max(np.ptp(corner.reshape(-1, d), axis=0)))
    if np.any(vector @ normal < (1 - PARALLEL) * size) or np.ptp(corner.reshape(-1, d) @ normal) > FLAT * width:
        raise NotJudged("an opening is not one flat face")
    if given.any() and not given.all():
        raise NotJudged("a velocity is prescribed on a part of an opening only")
    if d == 2:
        length = float(size.sum())
    else:
        rim, n = np.unique(np.sort(pairs.reshape(-1, 2), axis=1), axis=0, return_counts=True)
        rim = rim[n == 1]
        length = 2 * float(size.sum()) / float(np.linalg.norm(nodes[rim[:, 0]] - nodes[rim[:, 1]], axis=1).sum())
    keys = np.sort(np.asarray(edges, dtype=np.int64), axis=1) @ [count, 1]
    order = np.argsort(keys)
    middle = count + order[np.searchsorted(keys[order], np.sort(pairs, axis=2) @ [count, 1])]
    shape, weight, lam = _rule(d, None)
    u = np.einsum("qa,fac->fqc", shape, velocity[np.concatenate([faces, middle], axis=1)])
    out = np.einsum("fqc,fc->fq", u, vector) * weight
    measure = size[:, None] * weight
    if axisymmetric:
        around = 2 * np.pi * np.einsum("qa,fa->fq", lam, corner[:, :, 0])
        out, measure = out * around, measure * around
    return _Opening(faces, normal, origin, length, bool(given.all()), float(out.sum()), float(np.maximum(-out, 0).sum()),
                    float((out * (u ** 2).sum(axis=2)).sum()) / 2, float(measure.sum()))


def _near_end(nodes, cells, walls, opening):
    """psi before the opening where the fluid leaves, as ``flow_inertia`` takes its weight, or None for 1 (the duct is not straight there)."""
    from .straight_duct3d import _round
    reach = 1.5 * opening.length
    ahead = (opening.origin - nodes) @ opening.normal                                       # the distance from the opening, into the fluid
    near = np.flatnonzero((ahead[cells] < reach * (1 - 1e-9)).any(axis=1))
    label = _groups(np.concatenate([cells[near], np.pad(opening.faces, ((0, 0), (0, cells.shape[1] - opening.faces.shape[1])), mode="edge")]))
    mine = near[label[:len(near)] == label[-1]]
    held = np.zeros(len(nodes), dtype=bool)
    held[cells[mine]] = True
    beside = walls[held[walls].all(axis=1) & (ahead[walls].min(axis=1) < reach * (1 - 1e-9))]
    corner = nodes[beside]
    if nodes.shape[1] == 2:
        along = corner[:, 1] - corner[:, 0]
        vector = np.column_stack([along[:, 1], -along[:, 0]])
    else:
        vector = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
    if np.any(np.abs(vector @ opening.normal) > PARALLEL * np.linalg.norm(vector, axis=1)):
        # the flat faces of a round wall lean a little; its points are on one circle
        if nodes.shape[1] == 2 or _round(nodes[np.unique(beside)], np.linalg.svd(opening.normal[None])[2][1:]) is None:
            return None
    member = np.zeros(len(cells), dtype=bool)
    member[mine] = True

    def psi(index, points):
        out = np.ones(points.shape[:2])
        here = member[index]
        out[here] = np.clip(((opening.origin - points[here]) @ opening.normal / opening.length - 1) / 0.5, 0, 1)
        return out
    return psi


def judge(nodes, cells, edges, velocity, faces, opposite, still, given, density, dissipation, on=None, axisymmetric=False) -> dict:
    """``{"first_order", "second_order", "number", "limit", "exceeded", "quantity"}`` of a finished creeping flow, or ``NotJudged``.

    ``velocity`` (N + E, d) at the vertices and the midpoints of ``edges``; ``faces`` and ``opposite`` from ``outer_faces``; ``still`` and
    ``given`` (F,): a wall at rest, and a prescribed velocity; ``dissipation`` the viscous dissipation; ``on`` the mesh galerkin integrates on."""
    from galerkin.kernels import flow_inertia
    nodes, cells = np.asarray(nodes, dtype=float), np.asarray(cells, dtype=np.int64)
    open_ = ~still
    if axisymmetric:                                                                        # the axis is no boundary of the fluid
        open_ &= ~np.all(np.abs(nodes[faces][:, :, 0]) <= 1e-12 * np.abs(nodes[:, 0]).max(), axis=1)
    index = np.flatnonzero(open_)
    if not len(index):
        raise NotJudged("the flow has no opening")
    label = _groups(faces[index])
    if label.max() != 1:
        raise NotJudged(f"the flow has {int(label.max()) + 1} opening(s), moving walls counted; two are judged, an entrance and an outlet")
    ends = [_opening(nodes, faces[index[label == k]], opposite[index[label == k]], given[index[label == k]], edges, velocity, axisymmetric) for k in (0, 1)]
    enter, leave = sorted(ends, key=lambda o: o.rate)
    if not (enter.rate < 0 < leave.rate) or abs(enter.rate + leave.rate) > 0.05 * leave.rate:
        raise NotJudged("the flow does not enter through one opening and leave through the other")
    psi = None
    if not leave.given and leave.entering <= RETURNING * (leave.rate + leave.entering):
        psi = _near_end(nodes, cells, faces[still], leave)
    power, size = flow_inertia(on, velocity, psi, axisymmetric, edges=edges if np.asarray(velocity).shape[1] == 2 else None)
    first = abs(power)
    if not enter.given:
        first = max(first, abs(power - enter.energy - abs(enter.rate) ** 3 / enter.area ** 2 / 2))
    first, second = density * first / dissipation, (density * size / dissipation) ** 2
    number = max(first, second)
    return {"first_order": first, "second_order": second, "number": number, "limit": LIMIT, "exceeded": bool(number > LIMIT),
            "quantity": "pressure drop" if enter.given or leave.given else "flow rate"}


def summary_entry(found) -> dict:
    """The summary's ``inertia_check``."""
    return {"judged": False, "reason": found["reason"]} if "reason" in found else {"judged": True, **found}


def line(found) -> str:
    """The log's line."""
    if "reason" in found:
        return f"inertia, which creeping flow leaves out: not judged ({found['reason']})"
    return (f"inertia, which creeping flow leaves out: {found['number']:.3g}, {'above' if found['exceeded'] else 'not above'} the limit {LIMIT:g} for the "
            f"{found['quantity']}")


def kept(compute):
    """``compute(result)``, the check of a finished run: why it gives no number, or what went wrong in it, becomes its reason and never costs the
    result."""
    import functools

    @functools.wraps(compute)
    def found(self):
        try:
            return compute(self)
        except NotJudged as why:
            return {"reason": str(why)}
        except Exception as exc:                     # noqa: BLE001 - the solve is done; only this check is lost, and it says so
            return {"reason": f"the check failed, {type(exc).__name__}: {exc}", "failed": f"{type(exc).__name__}"
                    f"{': ' if str(exc).strip() else ''}{' '.join(str(exc).split())}"}
    return found


def conditions(entry, used, materials):
    """The density of a document's one fluid, or ``NotJudged``: ``entry`` is its physics, ``used`` the names of its materials."""
    records = [materials.get(m) or {} for m in sorted(used)]
    if any(r.get("mass_density") is None for r in records):
        raise NotJudged("the material gives no mass_density")
    if len({(float(r["mass_density"]), float(r["dynamic_viscosity"])) for r in records}) != 1:
        raise NotJudged("there is more than one fluid")
    if any(float(c) != 0.0 for c in entry.get("body_force_density") or ()):
        raise NotJudged("a body force acts on the fluid")
    return float(records[0]["mass_density"])


def flag(doc, found, kind, path=None, note="") -> None:
    """``W-CREEPING-INERTIA`` at ``path`` (the physics entry by default), once; nothing is refused. ``kind`` is what to take
    instead, in the document's own keys; ``note`` ends the words (what the number does not judge in that kind)."""
    from physmat.units import Diagnostic
    path = path or f"physics.{next(iter(doc.si['physics']))}"
    if found.get("failed"):                          # a lost check says so, once; "not judged" (NotJudged) stays quiet
        from .diagnostics import report_late
        report_late(doc, Diagnostic("W-CHECK-FAILED", path, (
            f"The inertia that creeping flow leaves out was not checked: the check failed ({found['failed']}). The "
            f"result stands, but whether it matters is not known; compare a run with {kind}")))
        return
    if not found.get("exceeded") or any(d.code == "W-CREEPING-INERTIA" and d.path == path for d in doc.diagnostics):
        return
    doc.diagnostics.append(Diagnostic("W-CREEPING-INERTIA", path, (
        f"creeping flow leaves out inertia, and here it matters: the {found['quantity']} is likely to be off by more than about 1 %, and by more as the "
        f"speed grows (inertia against friction {found['number']:.3g}, limit {LIMIT:g}). Take {kind}, with the mass_density that the material already "
        "gives; at a high Reynolds number its steady laminar flow may not converge, or may not be the real one. Peak speeds are not judged" + note)))
