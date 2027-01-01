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

router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
MAX_ENTRIES = 32
MAX_COUPLINGS = 128


@router.get("/api/evidence")
def evidence_route(entry: list[str] = Query(default=[]), coupling: list[str] = Query(default=[]), shape: str | None = None, language: str = "en"):
    try:
        pairs = [one.rpartition(":")[::2] for one in entry]
        if not 1 <= len(pairs) <= MAX_ENTRIES or not all(name and kind for name, kind in pairs):
            raise ValueError(f"give 1 to {MAX_ENTRIES} entries, each as entry=<name>:<type>")
        if len(dict(pairs)) != len(pairs):
            raise ValueError("two entries have one name; give each physics its own")
        if len(coupling) > MAX_COUPLINGS:
            raise ValueError(f"at most {MAX_COUPLINGS} couplings")
        joined = [one.split(":") for one in coupling]
        found = evidence_of_types(dict(pairs), couplings=joined, shape=shape, language=language)
    except ValueError as exc:
        return JSONResponse({"detail": str(exc)}, status_code=400, headers=NO_STORE)
    return JSONResponse(found, headers=NO_STORE)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
