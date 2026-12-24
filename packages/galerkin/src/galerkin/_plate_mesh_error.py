# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An estimate of the mesh's error in a finished plate or shell solve, without another solve (package-private).

The elements of ``galerkin.mindlin_plate``, ``laminated_plate`` and ``shell`` take the transverse shear strain from
grad w - Pi beta, with Pi the projection onto the lowest-order edge space, and the deflection w linear on a triangle.
Testing the exact equations with the discrete fields and the discrete ones with the exact fields gives the error of
the load's work C = f(u):

    C_h - C = -int Q . (beta_h - Pi beta_h) - f(w - I w) + higher order,

Q the shear force and w - I w what a linear deflection leaves out. For an eigenvalue the same two terms with the
inertia or the prestress in the place of f, with the other sign. ``mesh_error`` evaluates both from the solution: Q as
the divergence of moments averaged at the vertices (the element's own shear force oscillates on thin plates), and
w - I w from the slopes at the ends of each edge. Both parts are of the order of the squared cell size. A fourth part is the layer along
free edges of a thick plate that the mesh does not resolve (``_edge_layer``). The estimate is of
the work and stands for the deflection as a whole, not for a corner's stress."""
from __future__ import annotations

import numpy as np

from ._plate_common import SEVEN_RULE, PlateGeometry, bending_operator, shear_operator
from .laminated_plate import laminate_section
from .shell import ShellGeometry

_EDGES = ((1, 2), (2, 0), (0, 1))
#: what a point force loses beside it, as a part of P A/D
POINT = 0.04
_TEMPERATURES = "temperature_change", "temperature_gradient"


def _section(inputs):
    """The bending (3, 3), shear (2, 2) and coupling (3, 3) stiffness of one uniform section, the coupling None when it
    vanishes, and the moments (3,) that its temperatures would need to keep it flat."""
    k = float(inputs.get("shear_correction_factor", 5.0 / 6.0))
    if "layers" in inputs:
        a, b, d, s, h, (_, m0, _, mg) = laminate_section(inputs["layers"], k)
        thermal = float(inputs.get("temperature_change") or 0.0) * m0 + float(inputs.get("temperature_gradient") or 0.0) * mg
        return d, s, (b if np.max(np.abs(b)) > 1e-14 * np.max(np.abs(a)) * h else None), thermal
    e, nu, t = (float(inputs[name]) for name in ("youngs_modulus", "poisson_ratio", "thickness"))
    d = e * t ** 3 / (12.0 * (1.0 - nu * nu))
    return d * np.array([[1.0, nu, 0.0], [nu, 1.0, 0.0], [0.0, 0.0, (1.0 - nu) / 2.0]]), \
        k * e / (2.0 * (1.0 + nu)) * t * np.eye(2), None, np.zeros(3)


def _local(geo, displacement, rotation):
    """Deflection (T, 3) at the vertices and beta (T, 6, 2) at the six points of each triangle, in its frame."""
    if not isinstance(geo, ShellGeometry):
        return displacement[geo.tri], rotation[geo.p2]
    w = np.einsum("tvc,tc->tv", displacement[geo.tri], geo.frame[:, 2])
    r = np.einsum("tvc,tac->tva", rotation[geo.p2], geo.frame[:, :2])
    return w, np.stack([-r[..., 1], r[..., 0]], axis=-1)


def _averaged(geo, values):
    """Vertex values (T, 3, ...) of each triangle, averaged by area over the triangles that meet at the vertex."""
    total, weight = np.zeros((len(geo.nodes), *values.shape[2:])), np.zeros(len(geo.nodes))
    for corner in range(3):
        np.add.at(total, geo.tri[:, corner], (values[:, corner].T * geo.area).T)
        np.add.at(weight, geo.tri[:, corner], geo.area)
    return (total.T / np.maximum(weight, np.finfo(float).tiny)).T[geo.tri]


def _moments(geo, beta, inplane, section):
    """(T, 3, 3) D k - B e and the thermal moments at the vertices of each triangle, [xx, yy, xy]; ``inplane`` (N + E, 2)
    or None."""
    d, _, b, thermal = section
    operator = bending_operator(geo.p2_gradients(np.eye(3)))
    out = np.einsum("tqai,ti,ab->tqb", operator, np.concatenate([beta[..., 0], beta[..., 1]], axis=1), d, optimize=True)
    if b is not None and inplane is not None:
        u = np.asarray(inplane)[geo.p2]
        out -= np.einsum("tqai,ti,ab->tqb", operator, np.concatenate([u[..., 0], u[..., 1]], axis=1), b, optimize=True)
    return out + thermal


def _edge_layer(geo, mesh, supports, moments, d, s):
    """Work that a layer along the free and softly supported edges would take up, twice its energy.

    There the twisting moment is zero, and it reaches its value inside over a length l = sqrt(D_nt/S_t), about a third
    of the thickness. A mesh that does not resolve the layer keeps the moment at the edge, and is too stiff by
    int M_nt^2 l / D_nt along the edge; on a mesh that does, the moment there and with it this term vanish."""
    mean, total = _averaged(geo, moments), 0.0
    keys = geo.edges[:, 0] * len(geo.nodes) + geo.edges[:, 1]                  # ascending: numpy.unique made them
    triangle, place = np.zeros(len(keys), dtype=int), np.zeros(len(keys), dtype=int)
    for k in range(3):
        triangle[geo.tri_edges[:, k]], place[geo.tri_edges[:, k]] = np.arange(len(geo.tri)), k
    for tag, edges in mesh.boundary_edges.items():
        if supports.get(tag) in ("clamped", "simply_supported") or not len(edges):
            continue
        ends = np.sort(np.asarray(edges), axis=1)
        at = np.searchsorted(keys, ends[:, 0] * len(geo.nodes) + ends[:, 1])
        t, k = triangle[at], place[at]
        along = geo.d[t, k]
        length = np.linalg.norm(along, axis=1)
        x, y = (along / length[:, None]).T
        twist = np.stack([-x * y, x * y, x * x - y * y], axis=1)               # of [M_xx, M_yy, M_xy], and for D
        stiffness = np.einsum("ea,ab,eb->e", twist, d, twist)
        shear = np.einsum("ae,ab,be->e", np.stack([x, y]), s, np.stack([x, y]))
        first, second = np.array(_EDGES)[k].T
        one, two = (np.einsum("ea,ea->e", twist, mean[t, corner]) for corner in (first, second))
        total += float(((one * one + one * two + two * two) / 3.0 * length / np.sqrt(stiffness * shear)).sum())
    return total


def _shear_force(geo, moments):
    """(T, 3, 2) the shear force at the vertices of each triangle: the divergence of the averaged moments, which is
    constant on a triangle, averaged once more."""
    m = moments
    frame = getattr(geo, "frame", None)
    tensor = np.stack([m[..., 0], m[..., 2], m[..., 2], m[..., 1]], axis=-1).reshape(*m.shape[:2], 2, 2)
    if frame is not None:                                       # one basis for the triangles that meet at a vertex
        tensor = np.einsum("tac,tqab,tbd->tqcd", frame[:, :2], tensor, frame[:, :2], optimize=True)
    mean = _averaged(geo, tensor)
    if frame is not None:
        mean = np.einsum("tac,tqcd,tbd->tqab", frame[:, :2], mean, frame[:, :2], optimize=True)
    force = -np.einsum("tqab,tqb->ta", mean, geo.grad)
    spread = np.repeat((force if frame is None else np.einsum("tac,ta->tc", frame[:, :2], force))[:, None], 3, axis=1)
    spread = _averaged(geo, spread)
    if frame is not None:
        spread = np.einsum("tac,tqc->tqa", frame[:, :2], spread)
    return spread


def _parts(geo, beta, moments):
    """int Q . (beta - Pi beta) with the mean shear force of each triangle and with the rest of it, and (T, 3) what w
    leaves out at the middle of each edge."""
    lam, weight = SEVEN_RULE
    shape = np.concatenate([lam * (2.0 * lam - 1.0), np.stack([4.0 * lam[:, a] * lam[:, b] for a, b in _EDGES], 1)], 1)
    edge = np.einsum("tai,ti->ta", shear_operator(geo)[:, :, 3:], np.concatenate([beta[..., 0], beta[..., 1]], 1))
    rest = np.einsum("qi,tic->tqc", shape, beta) - np.einsum("ta,tqac->tqc", edge, geo.whitney(lam))
    force = _shear_force(geo, moments)
    middle = force.mean(1)
    level = np.einsum("q,tc,tqc->t", weight, middle, rest, optimize=True) * geo.area
    change = np.einsum("q,qv,tvc,tqc->t", weight, lam, force - middle[:, None], rest, optimize=True) * geo.area
    left_out = np.stack([-np.einsum("tc,tc->t", beta[:, b] - beta[:, a], geo.d[:, k]) / 8.0
                         for k, (a, b) in enumerate(_EDGES)], axis=1)
    return level.sum(), change.sum(), left_out


def _bending_work(geo, w, beta, load, inputs, section, deflection):
    """The work of the bending equation of a plate with temperatures: of the loads on the deflection and of the thermal
    moments on the curvature. The strain energy holds the in-plane strains of the temperature too, which may be thousands
    of times as large and say nothing of the bending. Without a temperature the two are the same."""
    operator = bending_operator(geo.p2_gradients(np.eye(3)))
    curvature = np.einsum("tqai,ti->tqa", operator, np.concatenate([beta[..., 0], beta[..., 1]], axis=1)).mean(1)
    done = float((load * w.mean(1) * geo.area).sum())
    for vertex, force in dict(inputs.get("force") or {}).items():
        done += float(force) * float(deflection[vertex])
    done -= float((curvature @ section[3]) @ geo.area)
    bending = float((np.einsum("ta,ab,tb->t", curvature, section[0], curvature) * geo.area).sum())
    unloaded = float(section[3] @ np.linalg.solve(section[0], section[3])) * float(geo.area.sum())
    if bending <= 1e-14 * unloaded:              # held flat: what is left is round-off
        return 0.0
    return done if done > 0.1 * bending else bending


def mesh_error(mesh, result, inputs):
    """(values, 4): the parts of the relative error of a static solve's load work (one row) or of each squared
    frequency or load factor, positive when the value is too high. ``result`` and ``inputs`` are those of a plate or
    shell solver of galerkin with one uniform section; their sum estimates the error."""
    shell = hasattr(result, "displacement") and np.asarray(result.rotation).shape[-1] == 3 \
        or np.shape(getattr(result, "mode_rotation", getattr(result, "buckling_rotation", None)))[-1:] == (3,)
    geo = ShellGeometry(mesh) if shell else PlateGeometry(mesh)
    section = _section(inputs)
    d, s = section[:2]

    def layer(moments):
        return 0.0 if shell else _edge_layer(geo, mesh, inputs.get("supports") or {}, moments, d, s)

    if hasattr(result, "strain_energy"):
        displacement = result.displacement if shell else result.deflection
        w, beta = _local(geo, np.asarray(displacement), np.asarray(result.rotation))
        moments = _moments(geo, beta, None if shell else getattr(result, "displacement", None), section)
        level, change, left_out = _parts(geo, beta, moments)
        load = -float(inputs.get("gauge_pressure", 0.0)) + (
            geo.frame[:, 2] @ np.asarray(inputs["traction"], dtype=float) if "traction" in inputs else 0.0)
        work = 2.0 * float(result.strain_energy) if not any(inputs.get(k) for k in _TEMPERATURES) else \
            _bending_work(geo, w, beta, load, inputs, section, np.asarray(displacement))
        if not work > 0.0:
            return np.zeros((1, 4))
        return np.array([[-level / work, -change / work, -float((load * left_out.sum(1) * geo.area).sum()) / 3.0 / work,
                          -layer(moments) / work]])
    modes = hasattr(result, "frequency")
    if modes:
        values = (2.0 * np.pi * np.asarray(result.frequency)) ** 2
        shapes, turns = result.mode_displacement, result.mode_rotation
        layers, rho = inputs.get("layers"), np.atleast_1d(np.asarray(inputs["mass_density"], dtype=float))
        inertia = float(np.sum(rho * ([p.thickness for p in layers] if layers else inputs["thickness"])))
    else:
        values, shapes, turns = np.asarray(result.load_factor), result.buckling_displacement, result.buckling_rotation
        force = np.asarray(result.membrane_force_per_width)
        force = np.stack([force[:, 0], force[:, 2], force[:, 2], force[:, 1]], 1).reshape(-1, 2, 2)
    out = []
    for i, (value, u, r) in enumerate(zip(values, shapes, turns)):
        w, beta = _local(geo, u if shell else u[:, 2], r)
        moments = _moments(geo, beta, None if shell else u[:, :2], section)
        level, change, left_out = _parts(geo, beta, moments)
        if modes:                # int w (w - I w): a vertex function times an edge bubble is A/15, or 2A/15 if it ends there
            inner = 2.0 * (w.sum(1)[:, None] - w) + w
            second = value * inertia * float((inner * left_out * geo.area[:, None]).sum()) / 15.0
            work = value * float(result.modal_mass[i])
        else:
            slope = np.einsum("tic,ti->tc", geo.grad, w)
            bubble = -4.0 / 3.0 * np.einsum("tkc,tk->tc", geo.grad, left_out)
            second = -value * float((np.einsum("tc,tcd,td->t", slope, force, bubble) * geo.area).sum())
            work = -value * float((np.einsum("tc,tcd,td->t", slope, force, slope) * geo.area).sum())
        out.append((level / work, change / work, second / work, layer(moments) / work) if work > 0.0 else (0.0,) * 4)
    return np.array(out)


def point_force_error(mesh, result, inputs):
    """[(vertex, short, growth)] of a static plate result, one for each point force: lengths, with the sign of the force.

    ``short``: what the mesh adds to the deflection there beyond ``mesh_error``. Beside the force the curvature is
    logarithmic, no recovered field holds it, and what is lost is a constant of the element times P A/D, with A the area of a
    cell and D = sqrt(D_xx D_yy). The constant, ``POINT``, was measured on clamped, supported and laminated plates; it grows with the
    ratio of the cell's sides, each measured by the fourth root of its stiffness. On an edge the recovered part is enough. It is
    an upper bound rather than an estimate: beside a clamped edge and on a thick plate less is lost, down to nothing.

    ``growth``: what each halving of the cells adds without end once they are as small as the thickness, because the
    transverse shear strain of a point force has no finite deflection: P ln 2/(angle S), the angle that of the plate around the vertex."""
    geo, out = PlateGeometry(mesh), []
    d, s = _section(inputs)[:2]
    bending, shear = np.sqrt(d[0, 0] * d[1, 1]), np.sqrt(np.linalg.det(s))
    sides = np.unique(np.concatenate([np.asarray(e).reshape(-1) for e in mesh.boundary_edges.values()]))
    for vertex, force in dict(inputs.get("force") or {}).items():
        around, corner = np.nonzero(geo.tri == vertex)
        points = geo.nodes[geo.tri[around]]
        one, two = (points[np.arange(len(around)), (corner + k) % 3] - geo.nodes[vertex] for k in (1, 2))
        cross = np.abs(one[:, 0] * two[:, 1] - one[:, 1] * two[:, 0])
        angle = float(np.arctan2(cross, (one * two).sum(1)).sum())
        extent = np.ptp(points.reshape(-1, 2), axis=0) * np.array([d[1, 1], d[0, 0]]) ** 0.25
        ratio = float(extent[0] / extent[1])
        cell = float(geo.area[around].sum()) / 3.0                 # six triangles, three cells
        short = 0.0 if vertex in sides else \
            POINT * max(1.0, 0.375 * (ratio + 1.0 / ratio)) * float(force) * cell / bending
        out.append((int(vertex), short, float(force) * np.log(2.0) / (angle * shear)))
    return out


def output_error(mesh, result, inputs):
    """``(peak, moments)`` of a static plate result: what its values at the vertices and centroids lose, as fractions.

    ``peak``: by how much the largest deflection lies above the largest one at a vertex, from the slopes and the
    curvature there (along the side, on a side). ``moments``: the error, zero or negative, of the root of the plate's
    integral of the squared moments when it is taken from the values at the centroids."""
    geo = PlateGeometry(mesh)
    rotation = np.asarray(result.rotation)
    values = _moments(geo, rotation[geo.p2], getattr(result, "displacement", None), _section(inputs))
    weight = np.array([1.0, 1.0, 2.0])
    middle = (values.mean(1) ** 2) @ weight
    whole = (((values ** 2) @ weight).sum(1) + 9.0 * middle) / 12.0
    total = float(whole @ geo.area)
    moments = float(np.sqrt((middle @ geo.area) / total)) - 1.0 if total > 0.0 else 0.0
    w = np.asarray(result.deflection)
    top = int(np.argmax(np.abs(w)))
    if w[top] == 0.0:
        return 0.0, moments
    beta = rotation[geo.p2]
    curvature = _averaged(geo, np.einsum("tqai,ti->tqa", bending_operator(geo.p2_gradients(np.eye(3))),
                                         np.concatenate([beta[..., 0], beta[..., 1]], axis=1)))
    t, corner = np.argwhere(geo.tri == top)[0]
    xx, yy, xy = curvature[t, corner]
    sign = np.sign(w[top])
    slope, bend = sign * rotation[top], -sign * np.array([[xx, xy / 2.0], [xy / 2.0, yy]])
    sides = [np.asarray(edges) for edges in mesh.boundary_edges.values() if np.any(np.asarray(edges) == top)]
    if len(sides) > 1:                                          # a corner is a vertex
        return 0.0, moments
    if sides:
        ends = sides[0][np.any(sides[0] == top, axis=1)][0]
        along = geo.nodes[ends[1]] - geo.nodes[ends[0]]
        along = along / np.linalg.norm(along)
        slope, bend = np.array([slope @ along]), np.array([[along @ bend @ along]])
    if np.linalg.eigvalsh(bend)[0] <= 0.0:                      # no peak of the fitted quadratic
        return 0.0, moments
    return float(slope @ np.linalg.solve(bend, slope)) / 2.0 / abs(float(w[top])), moments
