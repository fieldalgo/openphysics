# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the shear correction factor of a finished laminate solve does to its answer, without another solve
(package-private).

The factor k gives a laminate the shear stiffness k S, S the sum of G t over the plies. The equilibrium of the plies gives
another one, H^-1 (``galerkin._laminate_common.shear_flexibility``): stiff skins on a soft core carry nearly all of S and
nearly none of the shear. With the shear force Q of the solution the flexibility of the plate, which is the work of its
loads or the reciprocal of a squared frequency or of a load factor, changes by int Q.(H - (k S)^-1) Q in twice the strain
energy. The shear force is held, as if the supports were statically determinate: with clamped sides the change is smaller.
Along free edges a layer about as thick as the plate carries much shear, and a mesh that does not resolve it leaves that out:
the change is then too small. It tells whether a second solve with the other stiffness is worth its time.

First-order theory has a limit of its own. The shear strain of the plies moves them in their plane, and only the part of that
which is linear over the thickness is in the theory. The rest strains them where the shear force varies: stiff skins on a very
soft core bend each on its own, and take a part of the force from the core. With the length l over which the shear force
varies, l^2 = int |M|^2 / int |Q|^2, that energy is x.K x / l^2 (``layer_shear``), and its part of twice the strain energy
is about the part by which the theory is too flexible."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import _laminate_common
from ._plate_common import PlateGeometry, bending_operator
from ._plate_mesh_error import TEMPERATURES, bending_work, local_fields, shear_force
from .shell import ShellGeometry, facet_section


@dataclass(frozen=True)
class LayerShear:
    """Of a static solve, or of the mode of a frequency or a load factor. ``change``: the part by which the flexibility
    grows when the factor gives way to the plies' equilibrium. ``factor``: the shear_correction_factor with the same shear
    energy as the equilibrium. ``beyond``: the part by which first-order theory with that factor is too flexible because
    of what the plies do beyond it. ``over_limit``: a load factor
    over the one at which the in-plane force reaches the shear stiffness, on nine tenths of the area. First-order theory gives a
    wave no more than that however short it is, so near one the load is too low and many modes crowd. ``layers_over_limit``: the
    same, estimated, once the factor gives way to the plies' equilibrium. Both None but for buckling."""
    change: float
    factor: float
    beyond: float
    over_limit: float | None = None
    layers_over_limit: float | None = None


def _over_limit(geo, force, stiffness):
    """The largest -n.N n / n.S n over the directions n, that nine tenths of the area do not exceed; N (T, 3), S (T, 2, 2)."""
    tensor = -np.stack([force[:, 0], force[:, 2], force[:, 2], force[:, 1]], 1).reshape(-1, 2, 2)
    largest = np.linalg.eigvals(np.linalg.solve(stiffness, tensor)).real.max(axis=1)
    order = np.argsort(largest)
    return float(largest[order][np.searchsorted(np.cumsum(geo.area[order]), 0.9 * geo.area.sum())])


def _facets(geo, inputs, shell):
    """The factor, A, B, D and the sums of G t (T, ...) in each triangle's frame, H and K of ``layer_shear`` in the plies' axes and
    the turn (T, 2, 2) from the one to the other."""
    layers, k = inputs["layers"], inputs.get("shear_correction_factor", 5.0 / 6.0)
    a, b, d, s, h, thermal = _laminate_common.section(layers, 1.0)
    flexibility, rest = _laminate_common.layer_shear(layers)
    if _laminate_common.uniform(layers):
        flexibility = np.linalg.inv(5.0 / 6.0 * s)
    if shell:
        cosine, sine = _laminate_common.material_rotation(geo.frame, inputs["material_axis"])
    else:
        cosine, sine = np.ones(len(geo.tri)), np.zeros(len(geo.tri))
    turn = np.stack([np.stack([cosine, sine], 1), np.stack([-sine, cosine], 1)], 1)       # facet to ply axes
    return k, *facet_section(cosine, sine, (a, b, d, s, h, thermal))[:4], flexibility, rest, turn


def _strain_energy(geo, beta, inplane, a, b, d):
    """Twice the energy of stretching and bending."""
    lam, weight = np.array([[0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]]), geo.area / 3.0
    operator = bending_operator(geo.p2_gradients(lam))

    def strain(v):
        return np.einsum("tqai,ti->tqa", operator, np.concatenate([v[..., 0], v[..., 1]], axis=1))

    k = strain(beta)
    out = np.einsum("tqa,tab,tqb,t->", k, d, k, weight, optimize=True)
    if inplane is not None:
        e = strain(inplane)
        out += np.einsum("tqa,tab,tqb,t->", e, a, e, weight, optimize=True)
        out -= 2.0 * np.einsum("tqa,tab,tqb,t->", e, b, k, weight, optimize=True)
    return float(out)


def layer_shear_effect(mesh, result, inputs) -> tuple:
    """A ``LayerShear`` for a static laminate solve, or one for each mode; ``result`` and ``inputs`` are those of a laminated
    plate or shell solver of galerkin. A solution without bending gives none."""
    turns = next(np.asarray(getattr(result, name)) for name in ("rotation", "mode_rotation", "buckling_rotation")
                 if hasattr(result, name))
    static = hasattr(result, "strain_energy")
    shell = turns.shape[-1] == 3
    geo = ShellGeometry(mesh) if shell else PlateGeometry(mesh)
    k, a, b, d, s, flexibility, rest, turn = _facets(geo, inputs, shell)
    thermal = np.zeros(3)
    if static and not shell:
        _, _, _, _, _, (_, m0, _, mg) = _laminate_common.section(inputs["layers"], 1.0)
        thermal = float(inputs.get("temperature_change") or 0.0) * m0 + float(inputs.get("temperature_gradient") or 0.0) * mg
    if static:
        shapes, turns = [result.displacement], turns[None]
    else:
        shapes = result.mode_displacement if hasattr(result, "mode_displacement") else result.buckling_displacement
    out = []
    for i, (u, r) in enumerate(zip(shapes, turns)):
        u = np.asarray(u)
        if shell:
            inplane = np.einsum("tvc,tac->tva", u[geo.p2], geo.frame[:, :2])
            _, beta = local_fields(geo, u, r)
        else:
            inplane, beta = u[geo.p2][..., :2], r[geo.p2]
        operator = bending_operator(geo.p2_gradients(np.eye(3)))
        moments = np.einsum("tqai,ti,tab->tqb", operator, np.concatenate([beta[..., 0], beta[..., 1]], 1), d, optimize=True)
        moments -= np.einsum("tqai,ti,tab->tqb", operator, np.concatenate([inplane[..., 0], inplane[..., 1]], 1), b, optimize=True)
        moments += thermal
        force = shear_force(geo, moments)
        lam = np.array([[0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]])
        q, m = (np.einsum("qv,tvc->tqc", lam, x) for x in (force, moments))
        weight = geo.area / 3.0
        inside = np.einsum("tab,tqb->tqa", turn, q)
        true = float(np.einsum("tqa,ab,tqb,t->", inside, flexibility, inside, weight, optimize=True))
        plain = float(np.einsum("tqa,tab,tqb,t->", q, np.linalg.inv(s), q, weight, optimize=True))
        used = true if k is None else plain / float(k)
        squares = float(np.einsum("tqa,a,t->", m ** 2, np.array([1.0, 1.0, 2.0]), weight)), float(np.einsum("tqa,t->", q ** 2, weight))
        if static and not shell and any(inputs.get(name) for name in TEMPERATURES):
            w = np.asarray(result.deflection)[geo.tri]
            section = d[0], None, b[0], thermal
            load = -float(inputs.get("gauge_pressure") or 0.0)
            whole = bending_work(geo, w, beta, load, inputs, section, np.asarray(result.deflection))
        else:
            whole = _strain_energy(geo, beta, inplane, a, b, d) + used
        if not (whole > 0.0 and plain > 0.0 and min(squares) > 0.0):
            continue
        along = inside / np.maximum(np.linalg.norm(inside, axis=-1, keepdims=True), np.finfo(float).tiny)
        product = np.einsum("tqa,tqb->tqab", inside, along).reshape(*inside.shape[:2], 4)
        left = float(np.einsum("tqa,ab,tqb,t->", product, rest, product, weight, optimize=True)) * squares[1] / squares[0]
        change, limits = (true - used) / whole, ()
        if hasattr(result, "load_factor"):
            force, factor = np.asarray(result.membrane_force_per_width), float(result.load_factor[i])
            layers = np.einsum("tba,bc,tcd->tad", turn, np.linalg.inv(flexibility), turn)
            limits = factor * _over_limit(geo, force, layers if k is None else float(k) * s), \
                factor / (1.0 + change) * _over_limit(geo, force, layers)
        out.append(LayerShear(change, plain / true, left / (whole + true - used), *limits))
    return tuple(out)
