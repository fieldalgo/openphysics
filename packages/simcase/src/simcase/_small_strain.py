# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SMALL-STRAIN``: a small-strain solution whose own rotation or strain is too large for that theory."""
from __future__ import annotations

import numpy as np

CODE = "W-SMALL-STRAIN"
#: rad; a cantilever's deflection is then about 4 % off (0.42 times the square of its end rotation)
LARGEST_ROTATION = 0.3
#: lengths and areas are then 5 % off
LARGEST_STRAIN = 0.05
#: of a plate's thickness; linear theory is then about 10 % off when the edges cannot move in
LARGEST_DEFLECTION = 0.5
#: the part of the volume that must be above a bound, so that one cell at a singular corner is not enough
LEAST_PART = 0.01


def add(doc, code, where, said) -> None:
    """Append a warning at ``where``, acknowledged when the physics entry's ``accept`` gives a reason for ``code``."""
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(code)
    found = Diagnostic(code, where, said)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def _exceeded(value, size):
    """What ``LEAST_PART`` of the volume reaches or exceeds."""
    order = np.argsort(value)[::-1]
    part = np.cumsum(size[order])/size.sum()
    return float(value[order[np.searchsorted(part, LEAST_PART)]])


def _gradient(nodes, cells, displacement):
    """d u_j / d x_i of linear cells (T, d + 1), and their sizes to a common factor. The displacement may go on with the
    mid-edge nodes of second-order cells, which are left out."""
    x, cells = np.asarray(nodes, dtype=float), np.asarray(cells)
    d = cells.shape[1] - 1
    u = np.asarray(displacement, dtype=float)[:, :d]
    e = [x[cells[:, k], :d] - x[cells[:, 0], :d] for k in range(1, d + 1)]
    if d == 3:
        dual = [np.cross(e[1], e[2]), np.cross(e[2], e[0]), np.cross(e[0], e[1])]
    else:
        dual = [np.column_stack([e[1][:, 1], -e[1][:, 0]]), np.column_stack([-e[0][:, 1], e[0][:, 0]])]
    size = np.einsum("ti,ti->t", e[0], dual[0])
    first = u[cells[:, 0]]
    gradient = sum(dual[k][:, :, None]*(u[cells[:, k + 1]] - first)[:, None, :] for k in range(d))
    return gradient/size[:, None, None], np.abs(size)


def _measures(gradient, size):
    turn = (gradient - gradient.swapaxes(1, 2))/2
    strain = np.abs(np.linalg.eigvalsh((gradient + gradient.swapaxes(1, 2))/2)).max(axis=1)
    return _exceeded(np.sqrt(np.sum(turn**2, axis=(1, 2))/2), size), _exceeded(strain, size)


def deformation(nodes, cells, displacement):
    """``(rotation in rad, strain)`` that 1 % of the volume of the linear cells reaches or exceeds."""
    return _measures(*_gradient(nodes, cells, displacement))


def note_cells(doc, nodes, cells, displacement, **words) -> None:
    """``note`` of the deformation of linear cells."""
    gradient, size = _gradient(nodes, cells, displacement)
    if np.einsum("tij,tij->t", gradient, gradient).max() > min(LARGEST_ROTATION, LARGEST_STRAIN)**2:   # above both measures
        note(doc, *_measures(gradient, size), **words)


def note(doc, rotation, strain=0.0, instead="mechanics.hyperelasticity3d, which follows large deformation") -> None:
    """Append the diagnostic at the physics entry when ``rotation`` (rad) or ``strain`` is above its bound."""
    if not (rotation > LARGEST_ROTATION or strain > LARGEST_STRAIN):
        return
    what = " and ".join([f"turns by {rotation:.2g} rad"]*(rotation > LARGEST_ROTATION)
                        + [f"strains by {100*strain:.2g} %"]*(strain > LARGEST_STRAIN))
    add(doc, CODE, f"physics.{next(iter(doc.si['physics']))}",
        f"the body {what}, too much for the small-strain theory of this type: the deflection of a bent bar is about 4 % off at "
        f"0.3 rad and 10 % at 0.5, and a strain is off by about its own size. Check the loads and units, or use {instead}")


def note_plate(doc, deflection) -> None:
    """Append the diagnostic when a plate deflects by more than ``LARGEST_DEFLECTION`` of its thickness (``deflection``, in
    thicknesses) and has none yet."""
    if deflection > LARGEST_DEFLECTION and not any(d.code == CODE for d in doc.diagnostics):
        add(doc, CODE, f"physics.{next(iter(doc.si['physics']))}",
            f"the plate deflects by {deflection:.2g} times its thickness. Linear theory leaves out the stretching of its middle "
            "surface: where the edges cannot move in, the deflection is about 10 % too large at half the thickness and 30 to 45 % "
            "at one thickness. Check the loads and units, or use a 3D body of mechanics.hyperelasticity3d, which follows large "
            "deformation")
