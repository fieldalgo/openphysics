# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SMALL-STRAIN``: a small-strain solution whose own rotation or strain is too large for that theory. Frames have their own
test of it, ``simcase._frame_checks``."""
from __future__ import annotations

import time

import numpy as np

from .diagnostics import SOLVE_FAILED, not_checked

CODE = "W-SMALL-STRAIN"
FOLLOW = "use a 3D body of mechanics.hyperelasticity3d"

def shell_path(p, plate=False) -> str:
    """What to change in a plate or shell document to follow its large deflection (``p``: its physics entry)."""
    said = 'follow the large deflection with "type": "mechanics.shell_large_displacement3d"'
    if plate:
        return said + ', which takes the plate as "surface": {"type": "plane"} with held sides'
    more = ['with "pressure_load": "fixed_direction"'] if "gauge_pressure" in p else []
    if "failure" in p:
        more.append("without failure, its study and the strengths, because that type evaluates no ply failure")
    return said + (f" ({' and '.join(more)})" if more else "") + ", which reads the rest of this document as it is"


#: rad; a cantilever's deflection is then about 4 % off (0.42 times the square of its end rotation)
LARGEST_ROTATION = 0.3
#: lengths and areas are then 5 % off
LARGEST_STRAIN = 0.05
#: how far large-deformation theory may take the deflection from the linear one, either way
LARGEST_CHANGE = 0.1
#: of the thickness of a heated plate; linear theory is then about 10 % off when its edges are clamped and cannot move in
LARGEST_DEFLECTION = 0.5
#: the part of the volume that must be above a bound, so that one cell at a singular corner is not enough
LEAST_PART = 0.01
#: cells taken at once: the gradients of a big mesh would be larger than its stress
BLOCK = 65536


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


def _by_blocks(nodes, cells, displacement):
    """``_gradient`` of ``BLOCK`` cells after another."""
    return (_gradient(nodes, cells[start:start + BLOCK], displacement) for start in range(0, len(cells), BLOCK))


def _measures(gradient):
    turn = (gradient - gradient.swapaxes(1, 2))/2
    strain = np.abs(np.linalg.eigvalsh((gradient + gradient.swapaxes(1, 2))/2)).max(axis=1)
    return np.sqrt(np.sum(turn**2, axis=(1, 2))/2), strain


def deformation(nodes, cells, displacement):
    """``(rotation in rad, strain)`` that 1 % of the volume of the linear cells reaches or exceeds."""
    turn, strain, size = (np.concatenate(part) for part in zip(*(
        (*_measures(gradient), size) for gradient, size in _by_blocks(nodes, cells, displacement))))
    return _exceeded(turn, size), _exceeded(strain, size)


def large(nodes, cells, displacement):
    """``deformation`` of linear cells when it is above a bound, as ``note_cells`` reports it, else None."""
    with np.errstate(over="ignore"):
        largest = max(np.einsum("tij,tij->t", gradient, gradient).max() for gradient, _ in _by_blocks(nodes, cells, displacement))
    if not largest > min(LARGEST_ROTATION, LARGEST_STRAIN)**2:                                      # above both measures
        return None
    rotation, strain = deformation(nodes, cells, displacement)
    return (rotation, strain) if rotation > LARGEST_ROTATION or strain > LARGEST_STRAIN else None


def note_cells(doc, nodes, cells, displacement, **words) -> None:
    """``note`` of the deformation of linear cells."""
    found = large(nodes, cells, displacement)
    if found is not None:
        note(doc, *found, **words)


def note_hexahedra(doc, mesh, displacement) -> None:
    """``note`` of the deformation of hexahedra (galerkin's ``HexMesh3D`` or ``QuadraticHexMesh3D``), at their Gauss points."""
    from galerkin.hexahedra import displacement_gradients_hex_3d
    gradient, size = displacement_gradients_hex_3d(mesh, displacement=displacement)
    gradient, size = gradient.reshape(-1, 3, 3), size.ravel()
    if np.einsum("tij,tij->t", gradient, gradient).max() > min(LARGEST_ROTATION, LARGEST_STRAIN)**2:   # above both measures
        turn, strain = _measures(gradient)
        note(doc, _exceeded(turn, size), _exceeded(strain, size))


def note(doc, rotation, strain=0.0, instead="mechanics.hyperelasticity3d, which follows large deformation", follow=None) -> None:
    """Append the diagnostic at the physics entry when ``rotation`` (rad) or ``strain`` is above its bound."""
    if not (rotation > LARGEST_ROTATION or strain > LARGEST_STRAIN):
        return
    what = " and ".join([f"turns by {rotation:.2g} rad"]*(rotation > LARGEST_ROTATION)
                        + [f"strains by {100*strain:.2g} %"]*(strain > LARGEST_STRAIN))
    add(doc, CODE, f"physics.{next(iter(doc.si['physics']))}",
        f"the body {what}, too much for the small-strain theory of this type: the deflection of a bent bar is about 4 % off at "
        f"0.3 rad and 10 % at 0.5, and a strain is off by about its own size. Check the loads and units, or "
        f"{follow or 'use ' + instead}")


def _amount(ratio):
    if ratio < 1:
        return f"about {ratio:.2g} times this one: the body stiffens as it stretches"
    if ratio < 2:
        return f"about {ratio:.2g} times this one: the thrust of the load softens the body"
    return "larger than this one, but the estimate is not reliable here and gives no number: a thrust may soften the body a lot"


def note_ratio(doc, ratio, follow, assumed="") -> None:
    """Append the diagnostic when ``ratio``, large-deformation over linear deflection, is more than ``LARGEST_CHANGE`` from 1 and
    the document has none yet. ``assumed``: what the ratio takes for granted, as a sentence that starts with a space."""
    if abs(ratio - 1) > LARGEST_CHANGE and not any(d.code == CODE for d in doc.diagnostics):
        add(doc, CODE, f"physics.{next(iter(doc.si['physics']))}",
            "small-strain theory leaves out how the deflection changes the stretching of the body. The deflection of "
            f"large-deformation theory is {_amount(ratio)}.{assumed} Check the loads and units, or {follow}")


def note_heated_plate(doc, deflection) -> None:
    """Append the diagnostic when a heated plate, whose stretching is not estimated, deflects by more than
    ``LARGEST_DEFLECTION`` of its thickness (``deflection``, in thicknesses) and the document has none yet."""
    if deflection > LARGEST_DEFLECTION and not any(d.code == CODE for d in doc.diagnostics):
        add(doc, CODE, f"physics.{next(iter(doc.si['physics']))}",
            f"the plate deflects by {deflection:.2g} times its thickness. Linear theory leaves out the stretching of its middle "
            "surface: where the edges cannot move in, the deflection of a clamped plate is about 10 % too large at half the "
            f"thickness and 30 % at one thickness. Check the loads and units, or {shell_path({}, plate=True)}")


def note_plate(doc, mesh, solved, membrane_stiffness) -> None:
    """``note_ratio`` of a plate result, whose edges are taken to move in only as far as the document says so."""
    from galerkin.large_deflection import estimate_plate_large_deflection
    p = next(iter(doc.si["physics"].values()))
    given = p.get("membrane_supports")
    ends = {side: "fixed" for side in p.get("supports") or {}} if given is None else given
    held = set()
    for side, how in ends.items():
        across = 0 if side in ("left", "right") else 1
        for component in {"fixed": (0, 1), "normal": (across,), "tangential": (1 - across,)}[how]:
            held |= {(int(node), component) for node in np.unique(mesh.boundary_edges[side])}
    if held:
        try:
            found = estimate_plate_large_deflection(mesh, deflection=solved.deflection, extensional_stiffness=membrane_stiffness,
                                                    strain_energy=solved.strain_energy, held=held)
        except SOLVE_FAILED as exc:
            not_checked(doc, f"physics.{next(iter(doc.si['physics']))}", "whether the body moves too far for small-strain theory", exc)
            return
        note_ratio(doc, found.ratio, shell_path(p, plate=True), "" if given is not None else
                   " This takes the supported edges to be unable to move in, which a plate document cannot say: if the "
                   "supports let the edges move in, accept this warning.")


def judged(inputs) -> bool:
    """Whether ``note_stretching`` judges a solve with these ``inputs``: not with a support that moves nor an elasticity tensor (an
    orthotropic material)."""
    return "elasticity_tensor" not in inputs and not any(float(value) for value in inputs["prescribed_displacement"].values())


def note_stretching(doc, mesh, displacement, inputs, *, plane=None, found=None, direct_fallback=True) -> dict:
    """Append the diagnostic when ``galerkin.large_deflection`` takes the deflection more than ``LARGEST_CHANGE`` away from the
    linear one, or when that check needs a second solve too large to make; not when the document has the diagnostic already.
    ``mesh``: linear triangles or tetrahedra, or the hexahedra of the solve. ``inputs``: the solver's arguments (``judged``). ``found``: the solver's own estimate, made here when None. Returns the wall
    time of a second solve as ``{"large_deflection_check": s}``, empty without one."""
    from galerkin.hexahedra import estimate_large_deflection_hex_3d
    from galerkin.large_deflection import UNKNOWNS, estimate_large_deflection
    if any(d.code == CODE for d in doc.diagnostics) or not judged(inputs):
        return {}
    if found is None:
        start = time.perf_counter()
        given = {"displacement": displacement, "youngs_modulus": inputs["youngs_modulus"], "poisson_ratio": inputs["poisson_ratio"],
                 "prescribed_displacement": inputs["prescribed_displacement"], "direct_fallback": direct_fallback}
        try:
            found = (estimate_large_deflection_hex_3d(mesh, **given) if hasattr(mesh, "hexes") else
                     estimate_large_deflection(mesh, plane=plane, **given))
        except SOLVE_FAILED as exc:
            not_checked(doc, f"physics.{next(iter(doc.si['physics']))}", "whether the body moves too far for small-strain theory", exc)
            return {"large_deflection_check": time.perf_counter() - start}
        took = time.perf_counter() - start
    else:
        took = found.wall_time
    spent = {"large_deflection_check": took} if found.second_solve else {}
    ratio, where = found.ratio, f"physics.{next(iter(doc.si['physics']))}"
    follow = "use mechanics.hyperelasticity3d" if plane is None else FOLLOW
    if ratio is None:
        why = "did not converge" if found.second_solve else f"was skipped, with more than {UNKNOWNS:,} unknowns"
        add(doc, CODE, where, "the body deflects enough, for its thickness, that small-strain theory may be wrong, and it was not "
            f"checked: the second solve this takes {why}. Compare a coarser mesh, or {follow}")
        return spent
    note_ratio(doc, ratio, follow)
    return spent


def note_connected(doc, model, inputs, tightened, solid) -> dict:
    """``note_stretching`` of a body with links, springs or bolts (a ``mechanics_connections3d.Model``): of the bolts'
    tightening, where there is one, and of the loads on the tightened body. ``tightened``: the solution without the loads, which may be
    ``solid`` itself, or None when no bolt gives an axial force."""
    from galerkin.kernels import connected_large_deflection
    from galerkin.large_deflection import UNKNOWNS
    from galerkin.structural_connections3d import solve_connected_elasticity_3d
    if any(d.code == CODE for d in doc.diagnostics):
        return {}
    p, where = next(iter(doc.si["physics"].values())), f"physics.{next(iter(doc.si['physics']))}"
    common = {"youngs_modulus": inputs["youngs_modulus"], "poisson_ratio": inputs["poisson_ratio"],
              "prescribed_displacement": model.fixed, **model.kwargs}
    follow = "use mechanics.hyperelasticity3d, which takes no connections"
    start, second = time.perf_counter(), False
    loaded = np.any(np.asarray(solid.applied_force)) or any(
        np.any(point.applied_force) or np.any(point.applied_moment) for point in solid.points.values())
    parts = {"tightened": tightened if model.bolts else None}
    if tightened is None and model.bolts and loaded:             # adjustments from an earlier run
        second = True
        try:
            parts = {"loads": solve_connected_elasticity_3d(
                model.mesh, pretension_sections=model.sections(p, dict.fromkeys(model.bolts, 0.0)), traction=model.traction,
                body_force_density=inputs["body_force_density"], **model.loads, **common)}
        except SOLVE_FAILED:                                     # an answer that rounding would spoil
            add(doc, CODE, where, "whether the loads bend the tightened body too far for small-strain theory was not checked: a solve "
                f"with the bolts loose failed. Give the bolts an axial_force, or {follow}")
            return {"large_deflection_check": time.perf_counter() - start}
    judged = [(True, " This is the tightening of the bolts alone.")] if model.bolts else []
    if loaded or not model.bolts:
        judged.append((False, " This is the deflection that the loads add to the tightened body." if model.bolts else ""))
    for tightening, which in judged:
        try:
            found = connected_large_deflection(model.mesh, solid, tightening=tightening, bolt_faces=model.bolts, **parts, **common)
        except SOLVE_FAILED as exc:
            not_checked(doc, where, "whether the body moves too far for small-strain theory", exc)
            return {"large_deflection_check": time.perf_counter() - start}
        second |= found.second_solve
        if found.ratio is None:
            why = "did not settle" if found.second_solve else f"was skipped, with more than {UNKNOWNS:,} unknowns"
            add(doc, CODE, where,
                "the body deflects enough, for its thickness, that small-strain theory may be wrong, and it was not checked: the "
                f"second solve this takes {why}.{which} Compare a coarser mesh, or {follow}")
        else:
            note_ratio(doc, found.ratio, follow, which)
        if any(d.code == CODE for d in doc.diagnostics):
            break
    return {"large_deflection_check": time.perf_counter() - start} if second else {}


def note_time(spent) -> list:
    """The log line of a second solve, as a list."""
    return [f"a second linear solve checked for large deflection: {s:.3g} s" for s in spent.values()]
