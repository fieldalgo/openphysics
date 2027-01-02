# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-BUCKLING`` of a laminated plate or shell (``mechanics.plate2d``, ``mechanics.shell3d``) under a temperature (internal).

The static solve keeps the plate flat and the shell in its shape. Here its own membrane force is given to galerkin's linear
buckling of the same section on the same supports, with the other loads as they are and the temperature's part alone growing.
See docs/packages/simcase/mechanics_shell.md, A temperature that buckles."""
from __future__ import annotations

import numpy as np

from ._shell_mesh_check import _thickness
from ._small_strain import add
from .diagnostics import SOLVE_FAILED, not_checked, report_late

CODE = "W-THERMAL-BUCKLING"
TEMPERATURES = ("temperature_change", "temperature_gradient")
#: a factor between these is found again on a mesh of twice the cells each way: flat plates of 10 cells to a side come out some 6 %
#: too low, and coarse curved shells too high
SURE, NEAR = 0.8, 1.4
#: where a cell is longer than the shorter side over this, the factor of a flat plate can be half of what it is: one below NEAR is
#: always found again, on cells that are no longer than that
FEW = 8
#: cells of a curved shell up to this long, over sqrt(R h), give a factor at most 1.2 times too high; longer ones, r times that, were
#: found up to 0.7 r^2 times too high (r to 5.5), and the buckling is then found on cells that are short enough
LONG = 2.5
#: beyond this r the factor grows faster than r^2 (at r = 11 to 16, 1.4 times that, and 12 to 37 times with only the
#: curved sides held), and the given cells say nothing
TOO_LONG = 8.0
#: the factor of the temperature beside other loads is narrowed to this part of itself
WITHIN = 0.04


def _global(solved, plate):
    """The membrane force of ``solved``, N/m, as the buckling solvers take it: (T, 3) of a plate, (T, 3, 3) of a shell."""
    force = np.asarray(solved.membrane_force_per_width, dtype=float)
    if plate:
        return force
    e = np.asarray(solved.frame, dtype=float)[:, :2]
    own = np.stack((np.stack((force[:, 0], force[:, 2]), axis=1), np.stack((force[:, 2], force[:, 1]), axis=1)), axis=1)
    return np.einsum("tai,tab,tbj->tij", e, own, e)


def _inputs(kw, plate) -> dict:
    """The section and the supports of a static solve for the buckling of the same plate or shell, whose movement is zero there."""
    given = {key: kw[key] for key in ("layers", "shear_correction_factor", "material_axis", "supports", "membrane_supports") if key in kw}
    if not plate:
        given["held"] = {**kw.get("held", {}), **{side: tuple(values) for side, values in kw.get("prescribed", {}).items()}}
    return given


def _spread(force):
    """``force`` of the triangles as the buckling solvers take it: they ask at their points triangle after triangle."""
    return lambda points: np.repeat(force, len(points) // len(force), axis=0)


def _below(mesh, inputs, force, limit):
    from galerkin.kernels import buckles_below
    if not np.any(force):
        return False
    found = buckles_below(mesh, {**inputs, "membrane_force_per_width": _spread(force)}, limit)
    if found is None:
        raise ArithmeticError("rounding hides whether it buckles")
    return found


def _may_buckle(mesh, solved, kw, plate, limit):
    """Whether all its loads together buckle it below ``limit`` times what they are."""
    return _below(mesh, _inputs(kw, plate), _global(solved, plate), limit)


def factor(mesh, solved, kw, engine, plate):
    """``(factor, alone)``: that of the temperature at which the plate or shell buckles with the other loads as they are, infinite
    when it does not below ``NEAR`` times the temperature, and whether the other loads buckle it alone."""
    from galerkin.plate_shell_buckling import solve_laminated_plate_buckling, solve_laminated_shell_buckling
    whole, inputs = _global(solved, plate), _inputs(kw, plate)

    def below(force, limit):
        return _below(mesh, inputs, force, limit)
    loads = {key: value for key, value in kw.items() if key not in TEMPERATURES}
    if not any(key in kw and np.any(kw[key]) for key in ("gauge_pressure", "traction")) and not kw.get("force") and not kw.get("prescribed"):
        if not below(whole, NEAR):                                               # one factorization, and most often the answer
            return np.inf, False
        solve = solve_laminated_plate_buckling if plate else solve_laminated_shell_buckling
        return float(solve(mesh, **inputs, membrane_force_per_width=_spread(whole)).load_factor[0]), False
    other = _global(engine(mesh, **loads), plate)
    heat = whole - other

    def buckles(share):
        return below(other + share * heat, 1.0)
    # at the full temperature first: a cooling may hold what the other loads alone would buckle, or not enough of it
    if buckles(1.0):
        if buckles(0.0):
            return 0.0, True
        low, high = 0.0, 1.0
    elif buckles(NEAR):
        low, high = 1.0, NEAR
    else:
        return np.inf, False
    while high - low > WITHIN * high:
        middle = (low + high) / 2
        low, high = (low, middle) if buckles(middle) else (middle, high)
    return high, False


def _cells(doc, kw, plate):
    """For each side the length of a cell over the shorter side, and that of a curved shell over ``LONG`` times sqrt(R h)."""
    domain, counts = doc.si["geometry"]["domain"], [int(n) for n in doc.si["mesh"]["subdivision_count"]]
    sides = np.array([float(domain[f"{a}max"]) - float(domain[f"{a}min"]) for a in "xy"])
    surface = {} if plate else next(iter(doc.si["physics"].values()))["surface"]
    if surface.get("type", "plane") == "plane":
        return sides / counts / sides.min(), np.zeros(2)
    return sides / counts / sides.min(), sides / counts / (LONG * np.sqrt(float(surface["radius"]) * _thickness(kw)))


def note(doc, mesh, solved, kw, engine, plate, finer) -> None:
    """Append the warning when the plate or shell of a finished static solve buckles below its temperatures. ``engine``: the static
    solver; ``finer(times)``: ``(mesh, solved, kw)`` of the document on so many times the cells each way, None where those are too
    many."""
    if not any(kw.get(key) for key in TEMPERATURES):
        return
    path = f"physics.{next(iter(doc.si['physics']))}"
    try:
        part, long = _cells(doc, kw, plate)
        coarse = False
        if long.max() > 1:
            if long.max() <= TOO_LONG and not _may_buckle(mesh, solved, kw, plate, NEAR * long.max()**2):
                return
            again = finer(np.maximum(np.ceil(long).astype(int), 1))
            if again is None:
                _long(doc, path)
                return
            found, alone = factor(*again, engine, plate)
        else:
            found, alone = factor(mesh, solved, kw, engine, plate)
            few = FEW * part.max() > 1
            if (few or found > SURE) and found < NEAR:
                again = finer(np.maximum(np.ceil(FEW * part).astype(int), 2)) or finer((2, 2))
                coarse = again is None
                if not coarse:
                    found, alone = factor(*again, engine, plate)
    except SOLVE_FAILED as exc:
        not_checked(doc, path, "Whether the temperature buckles it", exc, "find its buckling with mechanics.shell_large_displacement3d")
        return
    if not found < 1:
        if coarse and found < NEAR:
            _coarse(doc, path, found)
        return
    change, gradient = (float(kw.get(key) or 0.0) for key in TEMPERATURES)
    given = " and ".join([f"{change:g} K"] * bool(change) + [f"{gradient:g} K/m"] * bool(gradient))
    body = "plate" if plate else "shell"
    what = (f"the other loads alone buckle this {body}, without any temperature" if alone else
            f"this {body} buckles before it reaches its temperature: at about {found:.3g} times {given}"
            + (f", a change of {found * change:.3g} K" if change and not gradient else "") + ", with the other loads as they are"
            + " (a mesh of twice the cells is too large to check it: a coarse one can be some per cent off)" * coarse)
    add(doc, CODE, path, f"{what}. The linear solve does not follow that: the real deflection is far larger than the one given, and the "
        "stresses differ. Let a side move in its plane, make the stack thicker or the span shorter, or keep the "
        + ("loads" if alone else "temperature change") + ' smaller; "type": "mechanics.shell_large_displacement3d" follows it beyond'
        + (", with the plate as a plane surface" if plate else ""))


def _long(doc, path) -> None:
    from physmat.units import Diagnostic
    report_late(doc, Diagnostic("W-CHECK-FAILED", path, (
        "Whether the temperature buckles it was not settled: the cells are too long for this curved shell, whose buckling load they make "
        "many times too high, and a mesh that is fine enough is too large to check it. Use more cells in mesh.subdivision_count, or leave room")))


def _coarse(doc, path, found) -> None:
    from physmat.units import Diagnostic
    report_late(doc, Diagnostic("W-CHECK-FAILED", path, (
        f"Whether the temperature buckles it was not settled: on this mesh it buckles at {found:.3g} times its temperature, a coarse one "
        "can be some per cent too high, and a mesh of twice the cells is too large to check it. Leave room")))
