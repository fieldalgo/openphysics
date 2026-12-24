# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-LAYER-SHEAR``: a plate or shell of layers whose answer rests on a transverse shear stiffness that its plies do not have
(package-private; ``mechanics_shell`` and ``mechanics_shell_modes`` call ``after_solve``).

The default ``shear_correction_factor`` 5/6 is that of one material through the thickness. Stiff skins on a soft core shear far
more. Where an estimate from the solution (``galerkin.kernels.layer_shear_effect``) says that this may matter, the document is
solved again with the shear stiffness from the equilibrium of its plies, and the two answers are compared. The reported answer
does not change. A factor given in the document is taken as meant; then only the limit of the theory itself is checked."""
from __future__ import annotations

import numpy as np
from physmat.units import Diagnostic

from .diagnostics import report_late

CODE = "W-LAYER-SHEAR"
KEY = "shear_correction_factor"
#: relative difference of the largest displacement, a frequency or a load factor that is reported, and part of the
#: flexibility that the theory leaves out
LIMIT = 0.05
#: a load factor over the one at which the in-plane force reaches the shear stiffness, from which first-order theory's load is
#: far too low; and the estimate of it from which that is taken for granted
AT_SHEAR, SURELY_AT_SHEAR = 0.95, 1.05
#: the type that solves a body for the same answer
BODY = {"largest deflection": "mechanics.elasticity3d", "frequency": "mechanics.modes3d", "load factor": "mechanics.buckling3d"}
#: estimated change of the flexibility from which the second solve is made; along free edges the estimate can be a sixth of it
SUSPECT = 0.005
#: a named factor whose own answer is further off than this is corrected once
CLOSE = 0.02


def _values(solved):
    """``(name, values)`` of what the document asks for."""
    if hasattr(solved, "frequency"):
        return "frequency", np.asarray(solved.frequency)
    if hasattr(solved, "load_factor"):
        return "load factor", np.asarray(solved.load_factor)
    field = solved.deflection if hasattr(solved, "deflection") else np.linalg.norm(np.asarray(solved.displacement), axis=-1)
    return "largest deflection", np.array([np.abs(field).max(initial=0.0)])


def _off(solved, right):
    """The relative difference of the value that differs most from the ``right`` one."""
    found, wanted = _values(solved)[1], _values(right)[1]
    n = min(len(found), len(wanted))
    if not n or not np.all(wanted[:n] > 0.0):
        return 0.0
    ratio = found[:n] / wanted[:n]
    return float(ratio[np.argmax(np.abs(np.log(np.maximum(ratio, np.finfo(float).tiny))))]) - 1.0


def _size(off):
    if off > 1.0:
        return f"{off + 1.0:.2g} times what it should be"
    if off < -0.5:
        return f"only {100.0 * (1.0 + off):.2g} % of what it should be"
    return f"{100.0 * abs(off):.2g} % too {'high' if off > 0.0 else 'low'}"


def _factor(solve, first, right):
    """``(factor, off)``: the factor to name and how far its answer is from the ``right`` one. ``first`` has the shear energy
    of the equilibrium."""
    off = _off(solve(first), right)
    if abs(off) <= CLOSE:
        return first, off
    second = first * (1.0 + off) if hasattr(right, "strain_energy") else first / (1.0 + off)
    again = _off(solve(second), right)
    return (second, again) if abs(again) < abs(off) else (first, off)


def after_solve(doc, solved, mesh, inputs, engine, path) -> None:
    """Add the warning to ``doc``. ``engine``: the solver of ``galerkin`` that gave ``solved`` from ``mesh`` and ``inputs``."""
    if "layers" not in inputs:
        return
    from galerkin.kernels import layer_shear_effect
    given = KEY in inputs
    found = layer_shear_effect(mesh, solved, inputs)
    said, what = [], _values(solved)[0]
    # hundreds of loads crowd at the shear stiffness then, and the second solve can take minutes to tell them apart
    crowded = not given and any((e.layers_over_limit or 0.0) > SURELY_AT_SHEAR for e in found)
    if crowded:
        said.append(f"the default {KEY} 5/6 is for one material through the thickness, and these layers shear far more: the {what} is "
                    "far too high")
    elif not given and any(abs(e.change) > SUSPECT for e in found):

        def solve(factor):
            return engine(mesh, **{**inputs, KEY: None if factor is None else float(f"{factor:.3g}")})

        right = solve(None)
        off, found = _off(solved, right), layer_shear_effect(mesh, right, {**inputs, KEY: None}) or found
        if abs(off) > LIMIT:
            said.append(f"the default {KEY} 5/6 is for one material through the thickness, and these layers shear "
                        f"{'more' if found[0].factor < 5.0 / 6.0 else 'less'}: the {what} is {_size(off)}")
    beyond = max((e.beyond for e in found), default=0.0)
    start = "whatever the factor" if given or not said else "even with the right factor"
    if crowded or any((e.over_limit or 0.0) > AT_SHEAR for e in found):
        said.append(f"{start}, plate theory gives too low a load, often by tens of percent: the layers are so soft in shear that "
                    f"its plate buckles in ever shorter waves. Solve it as a body, with {BODY[what]}")
    elif beyond > LIMIT:
        size = f"about {100 * beyond:.2g} %" if beyond < 0.3 else "tens of percent or more"
        said.append(f"{start}, plate theory is off by {size}, because a layer is so soft that the stiff ones bend on their own. "
                    f"Solve it as a body, with {BODY[what]}")
    elif said:
        factor, left = _factor(solve, found[0].factor, right)
        said.append(f"write {KEY}: {factor:.3g}, from the equilibrium of the layers under this load"
                    + (f" (still {_size(left)})" if abs(left) > CLOSE else ""))
    if said:
        report_late(doc, Diagnostic(CODE, f"{path}.{KEY}" if given else path, "; ".join(said)))
