# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far a result can be trusted, for the pages that show one: ``GET /api/evidence``.

``entry=<name>:<type>`` once for each physics entry, ``coupling=<name>:<name>`` (from, to) for each connection, ``shape=tetrahedra`` or
``hexahedra`` when the page is certain of it, and ``language=en`` or ``ko``. The answer is that of
``simcase.evidence_of_types``, which ``simcase evidence`` prints: nothing of the run is sent, solved or kept. The page side is
``static/workspace-evidence.mjs``."""
from __future__ import annotations

from fastapi import APIRouter, Query
from fastapi.responses import JSONResponse

from simcase import evidence_of_types

from .bodies import unexpected

router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
MAX_ENTRIES = 32
MAX_COUPLINGS = 128
LANGUAGES, SHAPES = ("en", "ko"), ("tetrahedra", "hexahedra")


def refusal(pairs, joined, shape, language) -> str | None:
    """What is wrong with a request, or None: every mistake of a request is found here, before anything is asked."""
    names = [name for name, _kind in pairs]
    if not 1 <= len(pairs) <= MAX_ENTRIES or not all(name and kind for name, kind in pairs):
        return f"give 1 to {MAX_ENTRIES} entries, each as entry=<name>:<type>"
    if len(set(names)) != len(names):
        return "two entries have one name; give each physics its own"
    if len(joined) > MAX_COUPLINGS:
        return f"at most {MAX_COUPLINGS} couplings"
    for pair in joined:
        if len(pair) != 2 or not all(name in names for name in pair):
            return f"a coupling is a pair of entries, from and to; {pair} is not"
    if language not in LANGUAGES:
        return f"language {language!r} is not one of {', '.join(LANGUAGES)}"
    if shape not in (None, *SHAPES):
        return f"shape {shape!r} is not {' or '.join(SHAPES)}"
    return None


@router.get("/api/evidence")
def evidence_route(entry: list[str] = Query(default=[]), coupling: list[str] = Query(default=[]), shape: str | None = None, language: str = "en"):
    pairs, joined = [one.rpartition(":")[::2] for one in entry], [one.split(":") for one in coupling]
    if (wrong := refusal(pairs, joined, shape, language)) is not None:
        return JSONResponse({"detail": wrong}, status_code=400, headers=NO_STORE)
    try:
        found = evidence_of_types(dict(pairs), couplings=joined, shape=shape, language=language)
    except Exception as exc:                 # noqa: BLE001 - the request is sound: a defect, or damaged installed data
        return JSONResponse({"detail": unexpected(exc, "the evidence of a result")}, status_code=500, headers=NO_STORE)
    return JSONResponse(found, headers=NO_STORE)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
