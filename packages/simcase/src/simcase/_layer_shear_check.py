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

CODE, WRINKLING = "W-LAYER-SHEAR", "W-FACE-WRINKLING"
KEY = "shear_correction_factor"
#: relative difference of the largest displacement, a frequency or a load factor that is reported, and part of the
#: flexibility that the theory leaves out
LIMIT = 0.05
#: a load factor over the one at which the in-plane force reaches the shear stiffness, from which first-order theory's load is
#: far too low; and the estimate of it from which that is looked at before a second solve
AT_SHEAR, NEAR_SHEAR = 0.95, 0.7
#: the skins' own buckling load over plate theory's, below which it is told; and the part of it that a static load may
#: reach: 0.5 / 0.91, the design coefficient of the closed form over the theoretical one, for skins that are not quite flat
BELOW, ALLOWED = 0.95, 0.55
#: the same where plate theory's load is the shear stiffness: up to here it is not too low, as is told otherwise
ALIKE = 1.05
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
    said, what, right = [], _values(solved)[0], solved
    load, crowded = None if what != "load factor" else float(_values(solved)[1][0]), False
    if load is not None and found and not given and found[0].layers_over_limit > NEAR_SHEAR:
        # where the lowest load is at the shear stiffness hundreds crowd there, and a second solve can take minutes to tell them
        # apart. Whether one lies below takes one factorization
        from galerkin.kernels import buckles_below
        limit = load / (1.0 + found[0].change) / found[0].layers_over_limit
        crowded = buckles_below(mesh, {**inputs, KEY: None}, AT_SHEAR * limit) is False
    if crowded:
        off, load = load / limit - 1.0, limit
        if abs(off) > LIMIT:
            said.append(f"the default {KEY} 5/6 is for one material through the thickness, and these layers shear more: the {what} is "
                        f"{_size(off)} in plate theory")
    elif not given and any(abs(e.change) > SUSPECT for e in found):

        def solve(factor):
            return engine(mesh, **{**inputs, KEY: None if factor is None else float(f"{factor:.3g}")})

        right = solve(None)
        load = None if load is None else float(_values(right)[1][0])
        off, found = _off(solved, right), layer_shear_effect(mesh, right, {**inputs, KEY: None}) or found
        if abs(off) > LIMIT:
            said.append(f"the default {KEY} 5/6 is for one material through the thickness, and these layers shear "
                        f"{'more' if found[0].factor < 5.0 / 6.0 else 'less'}: the {what} is {_size(off)}")
    at_shear = crowded or any((e.over_limit or 0.0) > AT_SHEAR for e in found)
    wrinkled = what != "frequency" and _wrinkling(doc, mesh, right, inputs, load, path, ALIKE if at_shear else BELOW)
    beyond = max((e.beyond for e in found), default=0.0)
    start = "whatever the factor" if given or not said else "even with the right factor"
    if wrinkled and at_shear:
        pass                                     # the skins buckle no higher than that, and their warning says what to do
    elif at_shear:
        said.append(f"{start}, plate theory gives too low a load, by a little or by tens of percent: the layers are so soft in shear that "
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


def _wrinkling(doc, mesh, solved, inputs, load, path, below) -> bool:
    """Add ``W-FACE-WRINKLING``: the stiff layers buckle on their own, in waves that plate theory does not have, below ``below`` times its
    buckling load ``load`` or, with None, near the static load."""
    from galerkin.kernels import face_wrinkling
    found = face_wrinkling(mesh, solved, inputs, 1.0 if load is None else load)
    if found is None or not found.factor < (below if load is not None else 1.0 / ALLOWED):
        return False
    length = 1e3 * found.wave_length
    wave = f"in waves of about {length:{'.0f' if length > 10.0 else '.2g'}} mm, which plate theory does not have"
    if load is not None:
        words = (f"the stiff layers buckle on the soft one {wave}, at a load factor of about {load * found.factor:.3g}; plate theory "
                 f"gives {load:.3g}")
    elif found.factor < 1.0:
        words = f"the stiff layers buckle on the soft one {wave}, at about {found.factor:.2g} of this load"
    else:
        words = (f"this load is {100.0 / found.factor:.2g} % of the one at which the stiff layers buckle on the soft one {wave}; layers "
                 "that are not quite flat buckle at about half of that buckling load")
    if found.assumed is not None:
        words += (f". The document does not give the modulus across the layers; {found.assumed:.3g} Pa was taken for the softest, from its "
                  "smaller transverse shear modulus")
    report_late(doc, Diagnostic(WRINKLING, path, words + ". Solve it as a body, with mechanics.buckling3d; a piece a "
                                                    "few waves long is enough"))
    return True
