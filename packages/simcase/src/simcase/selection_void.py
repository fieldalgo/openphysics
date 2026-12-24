# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SELECTION-VOID``: a boundary selection of ``{"between": [A, "exterior"]}`` that leaves out A's faces on void.

``"exterior"`` is the outside of the domain. A void beside A (a background or a feature whose ``material`` is null) is not
meshed, so A's surface there is an outer face of the mesh too, but the selector does not take it. The selection is kept
as it is; the warning gives the share left out and a selector that takes it as well. A selection that names those faces in
another branch of an ``any`` has none left out."""
import json
import math

from .geometry_document import GeometryError


def _sided(cells) -> frozenset:
    """The cells on one side of a face (3D: a set) or of a curve (2D: an index, None outside the domain)."""
    if cells is None:
        return frozenset()
    return frozenset({cells}) if isinstance(cells, int) else cells


class _Part:
    """The complex of a component behind one face: its outer entities, their sizes (m or m^2) and its selectors."""

    def __init__(self, comp):
        if comp.dimension == "3d":
            from . import geometry_engine3d as engine
            self.cx = engine._evaluate(comp, through_meshloom=False)
            self.sides = {f.index: (_sided(f.minus), _sided(f.plus)) for f in self.cx.faces}
        else:
            from . import geometry_engine as engine
            self.cx = engine.evaluate_component(comp)
            self.sides = {k.index: (_sided(k.left), _sided(k.right)) for k in self.cx.curves}
        self.comp, self.engine = comp, engine

    def size(self, index) -> float:
        if self.comp.dimension == "3d":
            return float(self.cx.faces[index].area) * 1e-24
        k = self.cx.curves[index]
        if k.kind == "circle":
            return 2 * math.pi * math.sqrt(k.params["r2"]) * 1e-12
        p, q = ([float(v.approx()) for v in self.cx.vertices[i]] for i in (k.a, k.b))
        if k.kind == "line":
            return math.dist(p, q) * 1e-12
        cx, cy = (float(v) for v in k.params["center"])
        turn = (math.atan2(q[1] - cy, q[0] - cx) - math.atan2(p[1] - cy, p[0] - cx)) % (2 * math.pi)
        return turn * math.sqrt(k.params["r2"]) * 1e-12

    def region(self, expr) -> frozenset:
        return frozenset(self.engine._resolve_region(self.cx, self.comp, expr, "selection", ()))

    def boundary(self, expr) -> frozenset:
        return frozenset(self.engine._resolve_boundary(self.cx, self.comp, expr, "selection", ()))

    def left_out(self, expr) -> tuple:
        """``(outside, on_void)`` of the body of one ``between`` with the exterior: its faces on the outside of the domain
        and on void."""
        cells = self.region(expr)
        void = {c.index for c in self.cx.cells if c.void}
        outside, on_void = set(), set()
        for index, (a, b) in self.sides.items():
            for mine, other in ((a, b), (b, a)):
                if mine & cells and not mine <= void:
                    if not other:
                        outside.add(index)
                    elif other <= void:
                        on_void.add(index)
        return outside, on_void

    def wider(self, chosen, on_void, expr, bodies):
        """A selector of ``chosen`` and ``on_void`` together, or None: the shortest of a few that takes exactly those."""
        cells = {c for i in on_void for side in self.sides[i] for c in side if self.cx.cells[c].void}
        names = []
        for region, feature in sorted({(self.cx.cells[c].region, self.cx.cells[c].feature) for c in cells}):
            names.append(region if feature == "background" or region != feature else {"feature": feature})
        tries = [{"of": bodies[0]}] if len(bodies) == 1 else []
        tries.append({"any": [expr, *({"between": [body, name]} for body in bodies for name in names)]})
        for given in tries:
            try:
                if self.boundary(given) == chosen | on_void:
                    return given
            except GeometryError:
                continue
        return None


def _bodies(expr) -> list:
    """The other member of every ``between`` with ``"exterior"`` written in ``expr``."""
    if not isinstance(expr, dict) or len(expr) != 1:
        return []
    (key, value), = expr.items()
    if key == "any" and isinstance(value, (list, tuple)):
        return [body for member in value for body in _bodies(member)]
    if key == "between" and isinstance(value, (list, tuple)) and len(value) == 2 and "exterior" in value:
        body = value[1] if value[0] == "exterior" else value[0]
        return [] if body == "exterior" else [body]
    return []


def _has_void(comp) -> bool:
    if comp.background is None or comp.background.get("material", "") is None:
        return True
    return any(f.material is None or f.type == "layers" for f in comp.features)


def find(comp) -> list:
    """``[(path, text)]`` of the selections and boundary tags of a component that leave out faces on void."""
    written = [(f"selections.{name}", sel["boundary"]) for name, sel in comp.selections.items() if "boundary" in sel]
    written += [(f"boundary_tags[{n}].select", entry["select"].get("boundary")) for n, entry in enumerate(comp.boundary_tags)]
    written = [(path, expr, _bodies(expr)) for path, expr in written]
    written = [row for row in written if row[2]]
    if not written or not _has_void(comp):
        return []
    try:
        part = _Part(comp)
    except GeometryError:                         # refused by the document's kind, in its own words
        return []
    out = []
    for path, expr, bodies in written:
        try:
            chosen, outside, on_void = part.boundary(expr), set(), set()
            for body in bodies:
                found = part.left_out(body)
                outside |= found[0]
                on_void |= found[1]
        except GeometryError:
            continue
        on_void -= chosen
        if not on_void:
            continue
        missed, whole = (sum(part.size(i) for i in faces) for faces in (on_void, on_void | outside))
        wider = part.wider(chosen, on_void, expr, bodies)
        out.append((f"geometry.components.{comp.name}.{path}", missed / whole, wider,
                    _text(missed, whole, bodies, wider, comp.dimension == "3d")))
    return out


def _text(missed, whole, bodies, wider, solid) -> str:
    what, unit = ("faces", "m^2") if solid else ("edges", "m")
    body = " and ".join(json.dumps(b) for b in bodies)
    text = (f'"exterior" is the outside of the domain, so this selection leaves out the outer {what} of {body} that lie on '
            f"void: {100 * missed / whole:.2g} % of them ({missed:.3g} of {whole:.3g} {unit}). ")
    text += (f"To take those too, write {json.dumps(wider)}. " if wider is not None else
             f"To take those too, name the void beside {body} in another \"between\". ")
    return text + "If only the outside of the domain is meant, acknowledge this with accept on the component"


def check(result) -> list:
    """The ``W-SELECTION-VOID`` diagnostics of a resolution's version 1 geometry."""
    from physmat.units import Diagnostic
    model = result.geometry_model
    if model is None:
        return []
    return [Diagnostic("W-SELECTION-VOID", path, text)
            for comp in model.components.values() for path, _share, _wider, text in find(comp)]
