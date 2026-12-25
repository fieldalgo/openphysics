# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The perfectly matched layer of an ``em.driven3d`` document (internal): its place in the geometry, its elements and its strength.

``physics.<name>.pml.pml_thickness`` maps sides of the domain box to thicknesses. The layer lies inside the domain. The parser puts
the thicknesses on the component (``Component.matched_layer``); the 3D engine then makes each side its own region, ``pml:<side>``,
whatever meshed region the document has there, so that its inner face is a plane of the mesh. A perfect conductor in it stays one.
The layer takes the material it replaces, and ``check`` refuses any but vacuum.
"""
from __future__ import annotations

from .conductor_edges import entry_of

SIDES = ("x0", "x1", "y0", "y1", "z0", "z1")
PREFIX = "pml:"
#: elements through the layer per element order. Order 2 with 3, order 1 with 6: chosen with REFLECTION on an empty guide
#: (docs/packages/simcase/em_driven3d.md) before the registered cases were run, and not changed after
ELEMENTS = {1: 6, 2: 3}
#: what an ideal layer sends back of a wave along its normal. A wave with the share q of the wavenumber along the normal comes
#: back as REFLECTION ** q
REFLECTION = 1e-8
#: the strengths at which the run solves again to see how much came back. A decaying mode returns from the layer's end turned by an
#: angle that grows with the strength: twice alone misses the one it turns by a whole turn (alpha = 0.34 k0), 1.25 alone makes the
#: rest too small
PROBES = (1.25, 2.0)
#: how much came back from the layer (``em_driven3d._returned``) above which the run warns (W-LAYER-RETURN)
RETURN_LIMIT = 0.02


def path_of(data) -> str:
    name = next(iter(data["physics"]))
    return f"physics.{name}.pml.pml_thickness"


def written(data) -> dict | None:
    """``pml.pml_thickness`` as written in a driven guide document, or None."""
    p = entry_of(data)
    pml = p.get("pml") if p else None
    widths = pml.get("pml_thickness") if isinstance(pml, dict) else None
    return widths if isinstance(widths, dict) and widths else None


def order_of(data) -> int:
    order = (entry_of(data) or {}).get("element_order", 1)
    return order if order in (1, 2) else 1


def attach(reader, data, components: dict) -> None:
    """Put ``{side: thickness pm}`` on the document's one 3d component. A form the slots refuse is left to them."""
    from .geometry_document import GeometryError
    widths = written(data)
    solids = [c for c in components.values() if c.dimension == "3d"]
    if widths is None or len(solids) != 1 or set(widths) - set(SIDES):
        return
    comp, path, out = solids[0], path_of(data), {}
    for side in SIDES:
        if side not in widths:
            continue
        out[side] = reader.element_size(widths[side], f"{path}.{side}", "pml_thickness")
        if out[side] <= 0:
            raise GeometryError(f"{path}.{side}: must be positive", path=f"{path}.{side}", code="E-DOMAIN")
    for a in "xyz":
        width = comp.domain[f"{a}max"] - comp.domain[f"{a}min"]
        if out.get(f"{a}0", 0) + out.get(f"{a}1", 0) >= width:
            where = f"{path}.{a}{0 if f'{a}0' in out else 1}"
            raise GeometryError(f"{where}: the layer takes all of the domain, which is {comp.to_unit(width):.6g} "
                                f"{comp.length_unit} long in {a}; the domain includes the layer", path=where, code="E-CONTRACT")
    comp.matched_layer = out


def inner_box(comp) -> list:
    """``[(lower, upper)]`` pm per axis of what the layer encloses."""
    layer, dom = comp.matched_layer, comp.domain
    return [(dom[f"{a}min"] + layer.get(f"{a}0", 0), dom[f"{a}max"] - layer.get(f"{a}1", 0)) for a in "xyz"]


def boxes(comp) -> list:
    """``[(side, (x0, x1, y0, y1, z0, z1))]`` pm of the layer's sides, each over the whole width of the domain."""
    dom, inner, out = comp.domain, inner_box(comp), []
    for side in comp.matched_layer:
        axis, end = "xyz".index(side[0]), int(side[1])
        b = [dom[k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")]
        b[2 * axis + 1 - end] = inner[axis][end]
        out.append((side, tuple(b)))
    return out


def sizes(comp, order: int) -> dict:
    """``{region: the largest element size there, pm}``."""
    return {PREFIX + side: max(t // ELEMENTS[order], 1) for side, t in (comp.matched_layer or {}).items()}


def thin_words(comp, order: int, element_size: int | None) -> str:
    """What a matched layer adds to a refused element count, and what to change; "" where no layer makes the elements smaller
    than ``element_size`` (pm)."""
    from .conductor_edges import length
    found = sizes(comp, order)
    if not found or element_size is None or min(found.values()) >= element_size:
        return ""
    region = min(found, key=found.get)
    side = region[len(PREFIX):]
    return (f" The matched layer on {side} is {length(comp, comp.matched_layer[side])} thick and takes {ELEMENTS[order]} elements "
            f"through it, so they are {length(comp, found[region])} there: make the layer thicker")


def check(comp, cx, data, path: str, open_faces: dict, vacuum) -> None:
    """Refuse what the layer cannot take: a material but vacuum (``vacuum(name)``), a port or absorbing face in it
    (``open_faces``: {document path: (name, faces)}), and a conductor's face across its own direction."""
    from .geometry_document import GeometryError
    where, inner = path_of(data), inner_box(comp)
    for side, material, provenance in cx.layer_materials:
        if not vacuum(material):
            raise GeometryError(f"{where}.{side}: the layer must be vacuum, and {provenance!r} puts {material!r} there; end it "
                                "before the layer", path=f"{where}.{side}", code="E-CONTRACT")
    for at, (name, faces) in open_faces.items():
        for f in faces:
            points = [p for loop in f.loops for p in loop]
            for side in comp.matched_layer:
                a, end = "xyz".index(side[0]), int(side[1])
                if (max(p[a] for p in points) >= inner[a][1]) if end else (min(p[a] for p in points) <= inner[a][0]):
                    raise GeometryError(f"{at}: {name!r} reaches the layer on {side}; keep a port or an absorbing face away from it, "
                                        "with a wall between them",
                                        path=at, code="E-CONTRACT")
    for f in cx.faces:
        if f.axis not in (0, 1, 2) or not f.exterior:
            continue
        lo, hi = inner[f.axis]
        ends = comp.domain["xyz"[f.axis] + "min"], comp.domain["xyz"[f.axis] + "max"]
        if f.coord not in ends and not lo <= f.coord <= hi:
            side = "xyz"[f.axis] + ("0" if f.coord < lo else "1")
            name = next((n for n in sorted(f.provenance) if not n.startswith((PREFIX, "domain."))), "a body")
            raise GeometryError(f"{where}.{side}: the conductor face {name!r} lies inside the layer and across it; let the body "
                                "end before the layer, or go through it to the end", path=f"{where}.{side}", code="E-CONTRACT")


def solver_layer(comp, metres):
    """``galerkin.maxwell3d.PMLBox`` of the component (``metres``: pm to m)."""
    from galerkin.maxwell3d import PMLBox
    from numpy import log
    from scipy.constants import speed_of_light
    inner = inner_box(comp)
    thickness = {side: metres(inner["xyz".index(side[0])][0] - comp.domain[f"{side[0]}min"]) if side[1] == "0" else
                 metres(comp.domain[f"{side[0]}max"] - inner["xyz".index(side[0])][1]) for side in comp.matched_layer}
    return PMLBox(lower_corner_position=tuple(metres(lo) for lo, _ in inner),
                  upper_corner_position=tuple(metres(hi) for _, hi in inner), pml_thickness=thickness,
                  pml_absorption_rate={s: float(-1.5 * log(REFLECTION) * speed_of_light / d) for s, d in thickness.items()})


def stronger(pml, factor: float):
    """The same layer with ``factor`` times the absorption rate."""
    from dataclasses import replace
    return replace(pml, pml_thickness=dict(pml.pml_thickness),
                   pml_absorption_rate={s: factor * r for s, r in pml.pml_absorption_rate.items()})
