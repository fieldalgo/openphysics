# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The temperature of a part that a fluid cools, back in the conductivity of the current that heats it.

In a multiphysics document ``electric.steady3d`` gives the heat of its current to ``thermal.conjugate3d``
(``conjugate_heat3d``), and here the temperature comes back to where its conductivity is evaluated (``joule3d``). The
two are solved in turn by an accepted loop (``multiphysics``); the flow does not depend on the temperature and is solved
once. This module holds what neither kind has alone: the temperature of the conductors out of that of all solids, which
fixed temperatures a conductor has, and how near the loop's answer is to the end of the steady states."""
from __future__ import annotations

import numpy as np

#: the share G' of a change of the temperature that one pass of the two solves gives back, from which an answer is told to
#: be close to the end of the steady states, where G' is 1. In the closed form of a bar between two fixed temperatures it is
#: reached 0.5 % below the last voltage, the distance from which ``joule_runaway`` tells it; on a mesh, later: about 0.2 % below its end
CLOSE = 0.9
#: changes below this many units in the last place of the temperature say nothing about how fast a loop goes on
ROUNDING = 1e4


def on_regions(result, field, regions):
    """``field``, the node temperature of the solids of the conjugate heat ``result``, on ``regions`` alone: the conductors,
    beside which there may be solids that carry no current. As it is where they are all the solids."""
    if tuple(field.signature.region_names) == tuple(regions):
        return field
    from galerkin.conjugate_heat3d import region_submesh_3d
    from galerkin.coupling import Field

    from .conjugate_heat3d import INTERFACE
    mesh = result.mesh
    chosen = np.isin(np.asarray(mesh.regions), [list(mesh.region_names).index(r) for r in regions])
    kept = np.unique(np.asarray(mesh.tets)[chosen])                     # the part keeps the nodes in this order
    return Field(region_submesh_3d(mesh, list(regions), INTERFACE), np.asarray(result.temperature, dtype=float)[kept],
                 location=field.location, unit=field.unit, name="temperature")


def fixed_on_conductors(view, plan, given) -> list:
    """The ``given`` [(path, K)] of a conjugate heat entry's ``prescribed_temperature`` that hold a face of a conductor. The
    others are temperatures of the fluid or of an insulator, which the conductivity never sees. Where only the mesh knows the
    faces none is returned: the solve then finds a temperature outside a model's range."""
    from .conjugate_heat3d import layer_sides
    from .geometry_document import clipped_layers
    from .mechanics3d import _solid_faces, left_out_materials
    left = left_out_materials(view)
    conductors = {region for region, material in plan.regions.items() if material not in left}
    if plan.route != "extrude" and plan.complex is None:
        return []
    named = [(path, value, path.split(".prescribed_temperature.", 1)[1]) for path, value in given]
    layers = {}                                  # the side of one layer is that layer's alone
    if layer_sides(view):
        layers = {layer["name"]: layer["material"] not in left for _z0, _z1, layer in clipped_layers(view.component)[0]}

    def conducts(path, name):
        if name in layer_sides(view):
            return layers[name.split(".")[1]]
        return _solid_faces(plan, view.component, name, path, conductors)[0]
    return [(path, value) for path, value, name in named if conducts(path, name)]


def given_back(history, relaxation, highest):
    """G' of a loop from its last two ``history`` changes that rounding does not reach (``joule3d._feedback``), or None."""
    from .joule3d import _feedback
    floor = ROUNDING * np.finfo(float).eps * highest
    seen = [change for change in history if change > floor]
    return _feedback(seen, relaxation) if len(seen) > 1 else None


def tell_the_end(result, heat, history, relaxation) -> None:
    """``W-THERMAL-RUNAWAY`` for an answer close to the end of the steady states (``CLOSE``). ``joule_runaway``, which looks for
    the end itself, knows no heat carried by a flow."""
    highest = float(np.max(heat.temperature))
    share = given_back(history, relaxation, highest)
    if share is None or share < CLOSE:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    from .joule_runaway import CODE
    (dc,) = result.doc.si["physics"]
    report_late(result.doc, Diagnostic(CODE, f"physics.{dc}.prescribed_electric_potential", (
        f"this voltage is close to the end of the steady states: one pass of the current and the heat gives back {share:.3g} of a "
        "change of the temperature, by the rate at which the changes of the loop fell, and 1 is the end. Beyond it the heat of the "
        "current outgrows the cooling and the temperature runs away. Small changes of the voltage, the flow, the materials or the "
        f"mesh change this answer much (the highest temperature is {highest:.5g} K). Lower the voltage or cool the body better, and "
        "compare smaller elements")))
