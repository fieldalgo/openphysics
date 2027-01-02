# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-RADIATION-ERROR`` of ``thermal.participating_radiation2d``: how far the net radiation into the walls is off.

After the solve the document is solved again and the walls are compared. The answer itself is not touched.

* The mesh: the own mesh and the same with every triangle split in four, both with few directions. The error falls with the
  square of the cells, so 4/3 of the change is the error of the own mesh; it hardly depends on the directions.
* The directions: the own mesh with at least ``AZIMUTHAL`` equal angles and twice the document's, whose whole change counts.
  A document that has ``AZIMUTHAL`` or more is compared with half of them first, and with twice only if that changed something.
* ``method`` "p1" instead of the directions: discrete ordinates against P1 on one mesh, coarser than a large own one.

The parts are added with their signs, wall by wall. docs/packages/simcase/participating_radiation2d.md has the numbers it was
judged on.
"""
import math
import warnings

import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA

from .diagnostics import Diagnostic, guarded_check, report_late

CODE = "W-RADIATION-ERROR"
#: the estimated error above which a wall is named, as a share of its scale
LIMIT = 0.03
#: a wall's scale is its own net radiation, but at least this share of the largest wall's
FLOOR = 0.1
#: below this share of what the hottest wall could emit everywhere the net radiation is rounding
ROUNDING = 1e-9
#: (polar, azimuthal) directions of the two solves that show the mesh's error, and of the one that shows P1's
MESH_DIRECTIONS, METHOD_DIRECTIONS = (2, 8), (2, 12)
#: equal angles whose error is small for a wall's total
AZIMUTHAL = 32
#: polar counts of the reference: more change a wall's total by less than 0.1 %
POLAR = (3, 4)
#: a change by half the angles that needs no solve with twice as many
SETTLED = 0.01
#: triangles of the mesh on which P1 is compared with discrete ordinates
METHOD_TRIANGLES = 2000


def _solve(mesh, kwargs, directions=None):
    """{wall: net radiation into it in W/m}, with other directions if given."""
    from galerkin import participating_radiation as engine
    if directions is not None:
        polar, azimuthal = directions
        kwargs = {**kwargs, "method": "discrete-ordinates",
                  "quadrature": engine.AngularQuadrature(polar=polar, azimuthal=azimuthal)}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        solved = engine.solve_conduction_radiation(mesh, **kwargs)
    return {tag: solved.wall_rate(tag) for tag in kwargs["wall_radiation"]}


def _less(a, b, factor=1.0):
    return {tag: factor*(a[tag]-b[tag]) for tag in a}


def _shares(own, change):
    """The change of each wall over the scale of the wall it leads to."""
    new = {tag: own[tag]+change[tag] for tag in own}
    largest = max(abs(v) for v in new.values())
    return {tag: change[tag]/max(abs(new[tag]), FLOOR*largest) for tag in new} if largest > 0 else dict.fromkeys(new, 0.0)


def _size(triangles, directions):
    return triangles*directions[0]*directions[1]


def _coarser(doc, mesh):
    """A mesh of about ``METHOD_TRIANGLES`` triangles of the same document, or its own if that has no more."""
    from . import em_axisymmetric as common
    for _ in range(3):
        share = math.sqrt(len(mesh.triangles)/METHOD_TRIANGLES)
        if share <= 1.1:
            break
        tree = doc.copy().data
        size = float(doc.si["mesh"]["element_size"])*share
        tree["mesh"]["element_size"] = f"{size!r} m"
        doc = type(doc).from_dict(tree)
        doc.validate()
        other = common.mesh(doc)[0]
        if len(other.triangles) >= len(mesh.triangles):
            break
        mesh = other
    return mesh


def directions_wanted(quadrature):
    """The directions that the document's are compared with."""
    return min(max(quadrature.polar, POLAR[0]), POLAR[1]), max(2*quadrature.azimuthal, AZIMUTHAL)


def _directions_part(mesh, kwargs, own, limit):
    q = kwargs["quadrature"]
    wanted = directions_wanted(q)
    if q.azimuthal >= AZIMUTHAL and q.polar >= POLAR[0]:
        half = _less(_solve(mesh, kwargs, (min(q.polar, POLAR[1]), q.azimuthal//2//4*4)), own)
        if max(map(abs, _shares(own, half).values())) <= SETTLED:
            return dict.fromkeys(own, 0.0), wanted
    _refuse_size(_size(len(mesh.triangles), wanted), limit)
    return _less(_solve(mesh, kwargs, wanted), own), wanted


class _TooLarge(Exception):
    pass


def _refuse_size(size, limit):
    if size > limit:
        raise _TooLarge(f"a comparison solve has {size:.3g} triangles times directions, above {limit:.3g}")


def parts(doc, mesh, kwargs, own, limit):
    """({"mesh": {wall: W/m}, "directions" or "method": {wall: W/m}}, the directions compared with): what each part adds to
    the document's walls ``own`` on the way to the right answer."""
    from .listed_points import region_complex
    from .mesh_split import document_circles, split_mesh
    _refuse_size(_size(4*len(mesh.triangles), MESH_DIRECTIONS), limit)
    fine = split_mesh(mesh, document_circles(region_complex(doc)))
    if kwargs["method"] == "p1":
        coarse = _coarser(doc, mesh)
        _refuse_size(_size(len(coarse.triangles), METHOD_DIRECTIONS), limit)
        p1 = own if coarse is mesh else _solve(coarse, kwargs)
        return {"mesh": _less(_solve(fine, kwargs), own, 4/3),
                "method": _less(_solve(coarse, kwargs, METHOD_DIRECTIONS), p1)}, None
    by_mesh = _less(_solve(fine, kwargs, MESH_DIRECTIONS), _solve(mesh, kwargs, MESH_DIRECTIONS), 4/3)
    by_directions, wanted = _directions_part(mesh, kwargs, own, limit)
    return {"mesh": by_mesh, "directions": by_directions}, wanted


def _percent(share):
    value = 100*abs(share)
    return f"{value:.0f} %" if value >= 9.5 else "under 0.1 %" if value < 0.1 else f"{value:.1f} %"


def _watts(value):
    """Three digits, without an exponent up to 1e6."""
    return f"{float(f'{value:.3g}'):g} W/m"


def _words(own, found, wanted, kwargs):
    """The message on the worst wall, or None where no wall is off."""
    change = {tag: sum(part[tag] for part in found.values()) for tag in own}
    shares = _shares(own, change)
    wall = max(shares, key=lambda tag: abs(shares[tag]))
    if not abs(shares[wall]) > LIMIT:
        return None
    scale = abs(change[wall]/shares[wall])
    off = [tag for tag in shares if abs(shares[tag]) > LIMIT]
    text = (f"the net radiation into {wall!r}, {own[wall]:.4g} W/m, is off: about {_watts(own[wall]+change[wall])} is nearer. "
            "Estimated from other solves, the error is ")
    each = {name: part[wall]/scale for name, part in found.items()}
    called = {"mesh": "of the mesh", "directions": "of the directions", "method": "of the P1 method"}
    text += " and ".join(f"{_percent(v)} {called[name]}" for name, v in sorted(each.items(), key=lambda i: -abs(i[1])))
    if scale > 1.001*abs(own[wall]+change[wall]):
        text += " (of a tenth of the largest wall's)"
    if len(off) > 1:
        text += f"; {len(off)} of {len(own)} walls are off by more than {100*LIMIT:.0f} %"
    advice, worst = [], {name: max(abs(v) for v in _shares(own, part).values()) for name, part in found.items()}
    if worst["mesh"] > LIMIT/2:
        advice.append("use a smaller mesh.element_size (half of it leaves about a quarter of this part)")
    if worst.get("directions", 0.0) > LIMIT/2:
        q = kwargs["quadrature"]
        advice.append(f"use more directions ({max(q.polar, wanted[0])} polar, {wanted[1]} azimuthal)")
    if worst.get("method", 0.0) > LIMIT/2:
        advice.append("use \"method\": \"discrete-ordinates\"; no mesh removes the error of P1")
    return f"{text}. To remove it, {', and '.join(advice)}"


@guarded_check("The error of the net radiation into the walls")
def after_solve(doc, mesh, kwargs, solved, path, limit):
    """Add the warning to ``doc``. ``limit``: the most triangles times directions of a comparison solve."""
    own = {tag: solved.wall_rate(tag) for tag in kwargs["wall_radiation"]}
    hottest = SIGMA*float(np.max(solved.temperature))**4
    if not own or max(map(abs, own.values())) <= ROUNDING*hottest*float(np.sum(solved.wall_edge_length)):
        return
    try:
        found, wanted = parts(doc, mesh, kwargs, own, limit)
    except _TooLarge as exc:
        report_late(doc, Diagnostic("W-CHECK-FAILED", path, (
            f"the error of the net radiation into the walls was not checked: {exc}. The result stands, but nothing is known of "
            "this error; compare a run on a coarser mesh or with other directions")))
        return
    words = _words(own, found, wanted, kwargs)
    if words is not None:
        report_late(doc, Diagnostic(CODE, path, words))
