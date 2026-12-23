# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's form descriptions: ``GET /api/form/{type}`` and ``POST /api/form/convert``.

A page that edits a document of one physics type renders its fields from the type's slot table (``simcase.slots``)
instead of a second set of rules in JavaScript. ``GET /api/form/{type}`` answers the slots that apply to documents of
that type: the shared slots of the kind's geometry forms and the kind's own physics slots for that type, each with
its pattern, slot kind, value forms, enum values, requirement and default, and for a quantity its registry name, SI
unit, unit menu (``physmat.units.menu``) and description in English and Korean. The page checks only that a field is
filled and the structure it adds or removes; every other verdict is the reader's, through the page's check route.

``POST /api/form/convert`` rewrites quantity texts into another unit of their menu with ``physmat.units``: the SI
value is kept exactly (``format`` writes the shortest number that converts back to it), so a unit switch changes the
authored text and never the solved case. ``{"items": [{"text", "quantity", "unit"}, ...]}`` answers
``{"items": [{"text", "si"} | {"error", "code"?}, ...]}`` in order; at most ``MAX_ITEMS`` items per request.
"""
from __future__ import annotations

import json
import re
from collections.abc import Mapping

from fastapi import APIRouter, Request
from fastapi.responses import JSONResponse

from simcase import registry, slots

router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
FORMAT = "studio-form/1"
MAX_ITEMS = 100_000
MAX_BODY = 32_000_000
_TYPE_GUARD = re.compile(r"\{([^}]*)\}")
_FORM_GUARD = re.compile(r"<([a-z0-9]+)>")
#: the slot entry fields a form carries (the rest are the reader's own)
KEEP = ("pattern", "kind", "forms", "values", "required", "default", "default_if", "nullable", "quantity", "message",
        "code")


def _applies(pattern: str, physics_type: str, forms) -> bool:
    guard = _TYPE_GUARD.search(pattern)
    if guard and physics_type not in guard.group(1).split("|"):
        return False
    form = _FORM_GUARD.search(pattern)
    return not (form and form.group(1) not in forms)


def _clean(pattern: str) -> str:
    """The pattern as a document path pattern: guards removed (``physics.*{t}.held`` -> ``physics.*.held``)."""
    return _FORM_GUARD.sub("", _TYPE_GUARD.sub("", pattern))


def _plain(value):
    """JSON data of a registry value (mapping proxies and tuples as objects and lists)."""
    if isinstance(value, Mapping):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    return value


def _quantity(name: str) -> dict:
    from physmat import units
    q = units.quantity(name)
    return _plain({"name": q.name, "unit": q.unit, "menu": units.menu(name), "rank": q.rank, "sign": q.sign,
                   "domain": q.domain, "description": q.description})


def form(physics_type: str) -> dict | None:
    """The form description of one physics type, or None when no kind claims it."""
    kind = registry.kind_of_type(physics_type)
    if kind is None:
        return None
    forms = kind.forms_03 or frozenset()
    table = slots.table_for(kind)
    fields, quantities = [], {}
    for _compiled, e in table.entries:
        if not _applies(e["pattern"], physics_type, forms):
            continue
        field = {k: e[k] for k in KEEP if k in e}
        field["pattern"] = _clean(e["pattern"])
        if "quantity" in e and e["quantity"] not in quantities:
            quantities[e["quantity"]] = _quantity(e["quantity"])
        fields.append(field)
    fields.sort(key=lambda f: f["pattern"])
    from physmat import units
    return {"format": FORMAT, "type": physics_type, "kind": kind.name, "geometry_forms": sorted(forms),
            "fields": fields, "quantities": dict(sorted(quantities.items())),
            "length_units": list(units.LENGTH_UNITS)}


def convert_items(items) -> list[dict]:
    """Each ``{"text", "quantity", "unit"}`` rewritten into ``unit``: ``{"text", "si"}``, or ``{"error"}`` in
    physmat's words."""
    from physmat import units
    out = []
    for item in items:
        try:
            if not isinstance(item, dict) or set(item) != {"text", "quantity", "unit"}:
                raise ValueError("an item is {\"text\", \"quantity\", \"unit\"}")
            quantity, unit = item["quantity"], item["unit"]
            if unit not in units.menu(quantity):
                raise ValueError(f"{unit!r} is not on the menu of {quantity} ({', '.join(units.menu(quantity))})")
            c = units.convert(item["text"], quantity)
            if c.value is None:
                out.append({"error": "; ".join(d.message for d in c.diagnostics), "code": c.diagnostics[0].code})
                continue
            out.append({"text": units.format(c.value, quantity, unit), "si": c.value})
        except Exception as exc:              # noqa: BLE001 - every refusal is answered in its own words
            out.append({"error": str(exc)})
    return out


@router.get("/api/form/{physics_type}")
def form_route(physics_type: str):
    found = form(physics_type)
    if found is None:
        known = ", ".join(sorted(registry.physics_types()))
        return JSONResponse({"detail": f"no physics kind reads the type {physics_type!r} (known: {known})"},
                            status_code=404, headers=NO_STORE)
    return JSONResponse(found, headers=NO_STORE)


@router.post("/api/form/convert")
async def convert_route(request: Request):
    raw = await request.body()
    try:
        if len(raw) > MAX_BODY:
            raise ValueError(f"the request has {len(raw)} bytes; at most {MAX_BODY}")
        body = json.loads(raw)
        if not isinstance(body, dict) or set(body) != {"items"} or not isinstance(body["items"], list):
            raise ValueError("the request body is {\"items\": [...]}")
        if len(body["items"]) > MAX_ITEMS:
            raise ValueError(f"at most {MAX_ITEMS} items per request ({len(body['items'])} here)")
    except ValueError as exc:
        return JSONResponse({"detail": str(exc)}, status_code=400, headers=NO_STORE)
    except RecursionError:            # json.loads of a deeply nested body: unreadable, as the reader says it
        return JSONResponse({"detail": "the request is not readable JSON: the JSON nesting is too deep"},
                            status_code=400, headers=NO_STORE)
    return JSONResponse({"items": convert_items(body["items"])}, headers=NO_STORE)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
