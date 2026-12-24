"""Studio's read-only uncertainty page (/uncertainty): it opens an ``uncertainty.json`` that
``simcase.uncertainty`` wrote (format v1 or v2) and shows its statistics, the delta method's estimates, the
ranking of the inputs and the sentences of the record, in English or Korean. It runs nothing and stores nothing
(the uncertainty-propagation study, P15)."""
from __future__ import annotations

from pathlib import Path

from fastapi import APIRouter, HTTPException
from fastapi.responses import FileResponse

STATIC = Path(__file__).parent / "static"
router = APIRouter()

# The page loads only its own files: no inline script or style, no other origin, and it reads the record the
# reader opens in the browser, so it connects to nothing.
PAGE_POLICY = ("default-src 'none'; script-src 'self'; style-src 'self'; img-src 'self'; "
               "connect-src 'none'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'")
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}


def install(app) -> None:
    """Add the page's routes to ``app`` as plain routes, as the geometry lab does."""
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods),
                          include_in_schema=route.include_in_schema)


@router.get("/uncertainty")
@router.get("/uncertainty/")
def uncertainty_index():
    return FileResponse(STATIC / "uncertainty.html", headers={**NO_STORE, "Content-Security-Policy": PAGE_POLICY})


@router.get("/uncertainty-assets/{filename}")
def uncertainty_asset(filename: str):
    assets = {path.name: path for path in STATIC.glob("uncertainty-*.mjs")}
    assets["uncertainty.css"] = STATIC / "uncertainty.css"
    path = assets.get(filename)
    if path is None:
        raise HTTPException(404, "Unknown uncertainty page asset")
    mime = "text/css" if path.suffix == ".css" else "text/javascript"
    return FileResponse(path, media_type=mime, headers=NO_STORE)
