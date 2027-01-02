# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""HTTP API around simcase: validate, preview mesh, run in the background, fetch results.

The browser page in ``static/`` is the only client for now; other front ends
can use the same endpoints. Everything is JSON; arrays are sent as
plain lists (fine for the mesh sizes a 2D study uses).

Imports from simcase are absolute and limited to ``simcase.__all__`` and the public modules
``simcase.reader``, ``simcase.quantities``, ``simcase.providers`` and ``simcase.multiphysics`` on
purpose: this file is written as an ordinary consumer of the engine, not as a part of it.

Every route that takes a document (``/api/validate``, ``/api/mesh``, ``/api/run`` and the thermal
routes) reads the request's raw bytes with ``simcase.reader``: numbers keep their written digits,
and a duplicate key, ``NaN``, ``Infinity``, malformed JSON, non-UTF-8 text or an escaped unpaired
surrogate is refused with its code (a leading UTF-8 byte order mark is accepted). A reply that
returns the document writes the authored tree with ``reader.dumps``, so an unchanged document comes
back byte for byte apart from whitespace and the spelling of string escapes.
"""

from __future__ import annotations

import json
from decimal import ROUND_HALF_UP, Decimal
import logging
import math
import sys
import threading
import traceback
import uuid
from pathlib import Path

import numpy as np
from fastapi import FastAPI, HTTPException, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from fastapi.encoders import jsonable_encoder
from starlette.routing import Match
from pydantic import BaseModel, ConfigDict, ValidationError

import physmat
from physmat.units import Diagnostic
from simcase import __version__, Document, DocumentError, SubspaceSweepResult, build_mesh, examples, run
from simcase import providers, quantities, reader
from .bodies import (RequestRefused, UNEXPECTED, USER_FACING, diagnostics as _diagnostics, exact_json,
                     read_envelope, reply_text, unexpected)
from . import thermal_api as thermal
from . import thermal_regions_api as regions
from . import joule_regions_api as joule
from . import transient_thermal_api as transient
from . import security
from .heat3d_runs import Refused as Heat3dRefused, bounded_number
from . import geometry_api
from . import model3d_api
from . import magnetics2d_runs
from . import shell_runs
from . import material_api
from . import physics2d_runs
from . import fit_runs, sweep_runs
from . import evidence_api
from . import form_api
from . import frame_runs
from . import tracing_runs
from . import multiphysics_api
from . import uncertainty_page

STATIC = Path(__file__).parent / "static"
# No OpenAPI schema and no interactive API pages: nothing reads the schema, and /docs and /redoc load
# Swagger UI from a CDN, which the policy forbids.
app = FastAPI(title="simcase studio", version=__version__, openapi_url=None, docs_url=None, redoc_url=None)

_workspace_instance = uuid.uuid4().hex
_jobs: dict[str, dict] = {}
_jobs_lock = threading.Lock()
_MAX_RUNNING_JOBS = 4    # optical solves at once; more get 429
_MAX_FINISHED_JOBS = 16  # newest finished optical jobs kept; older ones are freed
_log = logging.getLogger("simcase.studio")

# Hosts a browser may address besides loopback; ``main`` adds an explicit --host.
_extra_hosts: set[str] = set()
_csp = security.content_security_policy(security.inline_script_hashes(STATIC / "index.html"))
TRACEBACK_FRAMES = 20  # innermost frames logged for an exception no route handles


class _UnexpectedErrors:
    """Inside the guard: an exception no route handled answers Studio's JSON 500, not Starlette's text.

    The reply is ``{"detail": UNEXPECTED, "code": "unexpected"}`` with no-store, and the guard adds its
    headers. The log is one ERROR record: the method, the route's path pattern, the exception's type name
    (its message can carry a path or document text) and its innermost ``TRACEBACK_FRAMES`` frames. If the
    response has started, nothing can be sent, and the exception is raised on.
    """

    def __init__(self, app):
        self.app = app

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return
        started = False

        async def tracked(message):
            nonlocal started
            if message["type"] == "http.response.start":
                started = True
            await send(message)
        try:
            await self.app(scope, receive, tracked)
        except Exception as exc:
            if started:
                raise
            where = next((r.path for r in app.router.routes
                          if hasattr(r, "path") and r.matches(scope)[0] == Match.FULL), "(no route)")
            frames = traceback.extract_tb(exc.__traceback__)
            shown = "".join(traceback.format_list(frames[-TRACEBACK_FRAMES:]))
            _log.error("unexpected %s in %s %s (innermost %d of %d frames):\n%s", type(exc).__name__,
                       scope.get("method", "GET"), where, min(len(frames), TRACEBACK_FRAMES), len(frames), shown)
            await JSONResponse({"detail": UNEXPECTED, "code": "unexpected"}, status_code=500,
                               headers={"Cache-Control": "no-store"})(scope, receive, send)


app.add_middleware(_UnexpectedErrors)  # added first, so it runs inside the guard
app.add_middleware(security.StudioGuard, csp=_csp, extra_hosts=_extra_hosts)
_thermal_jobs = thermal.ThermalJobs()
_region_limits = regions.RegionLimits()
_multiphysics_jobs = multiphysics_api.Jobs()


class MaterialPreview(BaseModel):
    """A physmat refractive index over a vacuum wavelength interval in metres (SI). A wavelength written
    as a string ("inf", "NaN", "1e400") is refused as not finite, as its number token is."""
    model_config = ConfigDict(allow_inf_nan=False)
    name: str                                   # "physmat:<Name>"
    vacuum_wavelength_minimum: float = 4e-7
    vacuum_wavelength_maximum: float = 2e-6
    point_count: int = 100                      # 2 to PREVIEW_POINT_LIMIT (the route refuses others)


#: the most wavelengths a material preview samples: a curve, not a table (5,000,000 points were a
#: 226 MB reply, and -1 a server error)
PREVIEW_POINT_LIMIT = 10_000

#: the optical window of the workspace adapters, its element sizes and wavelength band: quantity
#: strings under registry names (format 0.3 values), as the workspace builder writes them
_DOMAIN_UM = {"xmin": "-1.5 um", "xmax": "1.5 um", "ymin": "-1.2 um", "ymax": "1.2 um"}
_DOMAIN_NM = {"xmin": "-1500 nm", "xmax": "1500 nm", "ymin": "-1200 nm", "ymax": "1200 nm"}
_SETTINGS = {"domain": _DOMAIN_UM, "boundary": "PEC", "mode_count": 2}
_WAVELENGTH_RANGE = ["1400 nm", "1700 nm"]
_CORE_ELEMENT_SIZE_RANGE = ["20 nm", "60 nm"]
_V4_MATERIALS = {"Silicon": "physmat:Si", "Silicon nitride": "physmat:Si3N4", "Silica": "physmat:SiO2",
                 "Air": "physmat:vacuum"}


# ---------------------------------------------------------------------------

@app.get("/")
def index():
    return FileResponse(STATIC / "index.html")


@app.get("/workspace")
@app.get("/workspace/")
def workspace_index():
    return FileResponse(STATIC / "workspace.html", headers={"Cache-Control": "no-store"})


@app.get("/workspace-assets/{filename}")
def workspace_asset(filename: str):
    assets = {path.name: path for path in STATIC.glob("workspace-*.mjs")}
    assets["workspace.css"] = STATIC / "workspace.css"
    path = assets.get(filename)
    if path is None:
        raise HTTPException(404, "Unknown workspace asset")
    mime = "text/css" if path.suffix == ".css" else "text/javascript"
    return FileResponse(path, media_type=mime,
                        headers={"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"})


# Third-party files sent to the browser, unmodified (docs/third-party.md, tools/third_party_licenses.json
# "browser_served"). Only these names are served; three.module.js imports ./three.core.js, so both sit
# under one path and need no import map. The page's script-src stays 'self'.
THREE = "three-0.186.1"
# The paths are fixed here; a request only selects one of them by name.
_VENDOR_THREE = {name: (STATIC / "vendor" / THREE / name, mime) for name, mime in (
    ("three.module.js", "text/javascript"), ("three.core.js", "text/javascript"),
    ("LICENSE", "text/plain; charset=utf-8"))}


@app.get(f"/vendor/{THREE}/{{filename}}")
def vendor_three(filename: str):
    entry = _VENDOR_THREE.get(filename)
    if entry is None:
        raise HTTPException(404, "Unknown vendored file")
    path, mime = entry
    return FileResponse(path, media_type=mime,
                        headers={"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"})


# The optical adapters write format 0.3 documents and read the section 5.3.4 result names, so each
# capability names its family's next adapter version (optical-fixed-v1 -> v2, optical-rectangle-v2
# and -v3 -> v4 and v5, optical-shapes-v4 and -v5 -> v6 and v7), and its values are quantity
# strings under registry names. The endpoint paths and schema versions stay.

@app.get("/api/workspace/capabilities")
def workspace_capabilities():
    return JSONResponse({
        "schema_version": 1, "adapter": "optical-fixed-v2", "simcase_version": __version__,
        "optical": True, "coupled": False,
        "settings": {"core_height": "220 nm", "vacuum_wavelength": "1550 nm", "core_element_size": "30 nm",
                     **_SETTINGS},
    }, headers={"Cache-Control": "no-store"})


@app.get("/api/workspace/capabilities/v2")
def workspace_capabilities_v2():
    return JSONResponse({
        "schema_version": 2, "adapter": "optical-rectangle-v4", "simcase_version": __version__,
        "server_instance": _workspace_instance,
        "optical": True, "coupled": False, "core_height_range": ["100 nm", "500 nm"],
        "settings": {"vacuum_wavelength": "1550 nm", "core_element_size": "30 nm", **_SETTINGS},
    }, headers={"Cache-Control": "no-store"})


@app.get("/api/workspace/capabilities/v3")
def workspace_capabilities_v3():
    return JSONResponse({
        "schema_version": 3, "adapter": "optical-rectangle-v5", "simcase_version": __version__,
        "server_instance": _workspace_instance,
        "optical": True, "coupled": False, "core_height_range": ["100 nm", "500 nm"],
        "vacuum_wavelength_range": _WAVELENGTH_RANGE, "core_element_size_range": _CORE_ELEMENT_SIZE_RANGE,
        "settings": dict(_SETTINGS),
    }, headers={"Cache-Control": "no-store"})


@app.get("/api/workspace/capabilities/v4")
def workspace_capabilities_v4():
    return JSONResponse({
        "schema_version": 4, "adapter": "optical-shapes-v6", "simcase_version": __version__,
        "server_instance": _workspace_instance,
        "optical": True, "coupled": False,
        "vacuum_wavelength_range": _WAVELENGTH_RANGE, "core_element_size_range": _CORE_ELEMENT_SIZE_RANGE,
        "domain": _DOMAIN_NM, "max_shapes": 8, "max_polygon_vertices": 12,
        "shape_types": ["rect", "circle", "polygon"],
        "materials": _V4_MATERIALS,
        "settings": dict(_SETTINGS),
    }, headers={"Cache-Control": "no-store"})


@app.get("/api/workspace/capabilities/v5")
def workspace_capabilities_v5():
    caps = json.loads(workspace_capabilities_v4().body)
    caps.update(schema_version=5, adapter="optical-shapes-v7", materials={
        **_V4_MATERIALS,
        "Sapphire (ordinary)": "physmat:Al2O3", "Lithium niobate (ordinary)": "physmat:LiNbO3",
        "Indium phosphide": "physmat:InP", "Gallium arsenide": "physmat:GaAs",
        "Calcium fluoride": "physmat:CaF2", "Magnesium fluoride (ordinary)": "physmat:MgF2"})
    return JSONResponse(caps, headers={"Cache-Control": "no-store"})


# Version 6 (units and naming batch): the contract of a workspace that saves project version 6 and
# session version 6 and reads diagnostics in place of notes. Its window, ranges and materials are
# those of version 5 (quantity strings under registry names); the document builder is unchanged,
# so the adapter stays optical-shapes-v7.
@app.get("/api/workspace/capabilities/v6")
def workspace_capabilities_v6():
    caps = json.loads(workspace_capabilities_v5().body)
    caps.update(schema_version=6)
    return JSONResponse(caps, headers={"Cache-Control": "no-store"})


#: what ``/api/providers`` lists of each provider: data only, never code or a file path
_PROVIDER_FIELDS = ("name", "version", "distribution", "protocol", "status", "error")


@app.get("/api/providers")
def list_providers():
    """The installed physics providers, built-in first (``simcase.providers.providers()``).

    Each entry has the provider's name, version, distribution, protocol, status
    (``available`` or ``unavailable``), its error (the text ``providers()`` reports, which is
    written for users) and the names of its kinds. No manifest content beyond the kind names,
    no entry-point target and no code is sent: the workspace shows this list as text."""
    try:
        listing = [{**{key: getattr(p, key) for key in _PROVIDER_FIELDS}, "kinds": list(p.kinds)}
                   for p in providers.providers()]
        # ASCII escapes: a lone surrogate in an error text (a path read with surrogateescape)
        # still makes valid JSON
        body = json.dumps({"providers": listing}, ensure_ascii=True, allow_nan=False)
    except Exception as exc:  # e.g. the built-in provider failed to load: the details stay in the log
        return JSONResponse({"detail": unexpected(exc, "provider listing")}, status_code=500,
                            headers={"Cache-Control": "no-store"})
    return Response(body, media_type="application/json", headers={"Cache-Control": "no-store"})


# Version 7: the contract of a workspace that saves project version 7 and session version 7 (the
# Joule heating application's inputs added; its runs use /api/joule/*). Its optical content is
# version 6's.
@app.get("/api/workspace/capabilities/v7")
def workspace_capabilities_v7():
    caps = json.loads(workspace_capabilities_v6().body)
    caps.update(schema_version=7)
    return JSONResponse(caps, headers={"Cache-Control": "no-store"})


# Version 8 (number of modes): the contract of a workspace whose runs find 1 to 8 modes. Its window,
# ranges and materials are those of version 7; the settings drop the fixed mode count, and the
# range and default stand beside them. The adapter is optical-shapes-v8: the document of
# optical-shapes-v7 with the mode count the page asks for. Versions 1 to 7 stay as they were.
_MODE_COUNT_RANGE = [1, 8]
_MODE_COUNT_DEFAULT = 2


@app.get("/api/workspace/capabilities/v8")
def workspace_capabilities_v8():
    caps = json.loads(workspace_capabilities_v7().body)
    settings = {key: value for key, value in caps["settings"].items() if key != "mode_count"}
    caps.update(schema_version=8, adapter="optical-shapes-v8", settings=settings,
                mode_count_range=list(_MODE_COUNT_RANGE), mode_count_default=_MODE_COUNT_DEFAULT)
    return JSONResponse(caps, headers={"Cache-Control": "no-store"})


# Version 9 (open boundary): the contract of a workspace whose optical document may open edges of
# the window. Everything of version 8 stands; the adapter is optical-shapes-v9, which writes the
# optical-shapes-v8 document while every edge is closed. An open edge gets a perfectly matched layer
# outside the 3 x 2.4 um window (the domain grows by its thickness, shapes along that edge continue
# through it, the outer wall is PEC) with the fixed settings below and a search target that the
# page sets (by default (n_max + n_SiO2) / 2 of the design at 1550 nm, to two decimals).
# Versions 1 to 8 stay as they were.
_PML_THICKNESS_RANGE = ["1 um", "1 um"]
_PML_THICKNESS_NM = (1000, 1000)
_WINDOW_NM = {"xmin": -1500, "xmax": 1500, "ymin": -1200, "ymax": 1200}
_PML_FIXED = {"pml_strength": 3, "pml_order": 2, "pml_minimum_physical_fraction": 0.5,
              "pml_search_mode_count": 32}
# The optional PML check of a Studio run (slice P2) solves the same document again with the PML
# twice as strong, once near each mode found (its target), with a search of 16: strength 6 with
# search 16 is the one other combination a workspace request may carry.
_PML_CHECK_STRENGTH = 6
_PML_CHECK_SEARCH = 16
# Slice T2: a run (strength 3) also searches 16 candidates near t_low = (t + n_SiO2) / 2 to two
# decimals (pml.pml_additional_searches, one entry), from a target t of 1.466: below it t_low would
# round to the 1.45 floor and the run searches near t only. The PML check searches once.
_ADDITIONAL_SEARCH_COUNT = 16
_LOWER_SEARCH_FROM = Decimal("1.466")
_SILICA_INDEX = Decimal("1.444")


def _lower_target(target) -> Decimal | None:
    """t_low of the page (workspace-open-boundary.mjs lowerTarget): (t + 1.444) / 2 to two decimals,
    halves rounded up, of t to 3 decimals; None below 1.466."""
    t = Decimal(str(target)).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
    if t < _LOWER_SEARCH_FROM:
        return None
    return ((t + _SILICA_INDEX) / 2).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)


@app.get("/api/workspace/capabilities/v9")
def workspace_capabilities_v9():
    caps = json.loads(workspace_capabilities_v8().body)
    caps.update(schema_version=9, adapter="optical-shapes-v9", open_boundary={
        "edges": ["left", "right", "bottom", "top"], "edge_states": ["closed", "open"], "edge_default": "closed",
        "pml_thickness_range": list(_PML_THICKNESS_RANGE), "pml_thickness_default": "1 um",
        **_PML_FIXED, "pml_check_strength": _PML_CHECK_STRENGTH, "pml_check_search_mode_count": _PML_CHECK_SEARCH,
        "additional_search_count": _ADDITIONAL_SEARCH_COUNT,
        "additional_search_target": "(target + n_SiO2) / 2, two decimals",
        "target_effective_index_default": "(n_max + n_SiO2) / 2 at 1550 nm, two decimals",
        "target_effective_index_bounds": "above 1.45 and below n_max"})
    return JSONResponse(caps, headers={"Cache-Control": "no-store"})


def workspace_open_boundary_refusal(tree) -> str | None:
    """The refusal of a workspace request whose em.modes2d physics has a pml other than the one
    optical-shapes-v9 writes, else None: thicknesses of 1000 to 2000 nm (one value on every open
    side), the fixed strength, order, physical fraction and search count of capabilities v9, a
    target above 1.45, and a domain in nm that is the window grown by that thickness on exactly
    the open sides (the layer lies outside the window). Slice T2: a run (strength 3) with a target
    of 1.466 or more has exactly one additional search, 16 candidates near t_low of its target
    (_lower_target, compared as exact decimals); below 1.466, and in a PML check (strength 6),
    it has none."""
    doc = tree.get("doc") if isinstance(tree, dict) else None
    physics = doc.get("physics") if isinstance(doc, dict) else None
    if not isinstance(physics, dict):
        return None
    lo, hi = _PML_THICKNESS_NM
    for entry in physics.values():
        if not isinstance(entry, dict) or entry.get("type") != "em.modes2d" or "pml" not in entry:
            continue
        pml = entry["pml"]
        text = ("The open boundary of a workspace run has a PML of 1 µm on each open edge with strength 3, "
                "order 2, physical fraction 0.5, a search of 32 candidates near the target and one of 16 "
                "near (target + 1.444) / 2 to two decimals; a PML check has strength 6 and one search of 16.")
        if not isinstance(pml, dict) or set(pml) - {"pml_additional_searches"} != {"pml_thickness", *_PML_FIXED}:
            return text
        # 3, 2 and 32 are JSON integers; 0.5 may arrive as an exact decimal
        allowed = {key: (value, _PML_CHECK_STRENGTH) if key == "pml_strength" else
                   (value, _PML_CHECK_SEARCH) if key == "pml_search_mode_count" else (value,)
                   for key, value in _PML_FIXED.items()}
        if any(isinstance(pml[key], bool) or not isinstance(pml[key], (int, float, Decimal)) or pml[key] not in values
               or (type(values[0]) is int and type(pml[key]) is not int) for key, values in allowed.items()):
            return text
        # the check's strength and search go together: 3 with 32, 6 with 16
        if (pml["pml_strength"] == _PML_CHECK_STRENGTH) != (pml["pml_search_mode_count"] == _PML_CHECK_SEARCH):
            return ("A PML check request (strength 6) searches 16 candidates, and a run (strength 3) "
                    "searches 32.")
        widths = pml["pml_thickness"]
        if not isinstance(widths, dict) or not widths or len(set(widths.values())) != 1:
            return text
        for width in widths.values():
            number = width[:-3] if isinstance(width, str) and width.endswith(" nm") else None
            if number is None or not number.isdigit() or not lo <= int(number) <= hi:
                return text
        target = entry.get("target_effective_index")
        # compared as exact decimals: the reader gives 1.45 as Decimal("1.45"), above the binary float 1.45
        if isinstance(target, bool) or not isinstance(target, (int, float, Decimal)) \
                or not Decimal(str(target)) > Decimal("1.45"):
            return text
        # the second search (slice T2): a run's, near t_low; none below 1.466 or in a PML check
        low = _lower_target(target) if pml["pml_strength"] != _PML_CHECK_STRENGTH else None
        searches = pml.get("pml_additional_searches")
        if low is None:
            if "pml_additional_searches" in pml:
                return text
        elif searches is None:
            # a single-search run of P2 with a target that now has a second search: a page whose
            # modules were loaded before Studio was updated
            return "This page was loaded before Studio was updated; reload the page to run again."
        elif not (isinstance(searches, list) and len(searches) == 1 and isinstance(searches[0], dict)
                  and set(searches[0]) == {"target_effective_index", "pml_search_mode_count"}
                  and type(searches[0]["pml_search_mode_count"]) is int
                  and searches[0]["pml_search_mode_count"] == _ADDITIONAL_SEARCH_COUNT
                  and not isinstance(searches[0]["target_effective_index"], bool)
                  and isinstance(searches[0]["target_effective_index"], (int, float, Decimal))
                  and Decimal(str(searches[0]["target_effective_index"])) == low):
            return text
        geometry = doc.get("geometry")
        t = int(next(iter(widths.values()))[:-3])
        grown = {side: edge + (t if side in widths else 0) * sign for side, edge, sign in (
            ("left", _WINDOW_NM["xmin"], -1), ("right", _WINDOW_NM["xmax"], 1),
            ("bottom", _WINDOW_NM["ymin"], -1), ("top", _WINDOW_NM["ymax"], 1))}
        domain = geometry.get("domain") if isinstance(geometry, dict) else None
        if (not isinstance(domain, dict) or geometry.get("length_unit") != "nm"
                or set(domain) != {"xmin", "xmax", "ymin", "ymax"}
                or any(isinstance(domain[key], bool) or domain[key] != grown[side]
                       for key, side in (("xmin", "left"), ("xmax", "right"), ("ymin", "bottom"), ("ymax", "top")))):
            return text
    return None


# Version 10 (Search near n_eff for closed-window runs, slice C1): everything of version 9 stands; the
# adapter is optical-shapes-v10, which writes the optical-shapes-v8 or -v9 document without a closed
# target. With one, a closed window's em.modes2d physics has target_effective_index: the engine then
# returns the mode_count eigenvalues nearest it, listed by descending Re n_eff. A workspace request
# with a closed target names capabilities v10 in its query (workspace_capabilities=10).
# Versions 1 to 9 stay as they were.
_CLOSED_TARGET_FLOOR = Decimal("1.45")
_CLOSED_TARGET_CAPABILITIES = "10"


@app.get("/api/workspace/capabilities/v10")
def workspace_capabilities_v10():
    caps = json.loads(workspace_capabilities_v9().body)
    caps.update(schema_version=10, adapter="optical-shapes-v10", closed_target={
        "default": "(n_max + n_SiO2) / 2 at 1550 nm, two decimals",
        "bounds": "above 1.45 and below n_max"})
    return JSONResponse(caps, headers={"Cache-Control": "no-store"})


def _largest_index(doc) -> Decimal:
    """n_max of a workspace document: the largest real index at 1550 nm, to 4 decimals (the page's
    INDEX_1550), of its background and its shapes' physmat materials."""
    geometry = doc.get("geometry") if isinstance(doc, dict) else None
    names = []
    if isinstance(geometry, dict):
        names.append((geometry.get("background") or {}).get("material") if isinstance(geometry.get("background"), dict) else None)
        names += [s.get("material") for s in geometry.get("shapes") or [] if isinstance(s, dict)]
    found = [Decimal("1.444")]
    for name in names:
        if isinstance(name, str) and name.startswith("physmat:"):
            try:
                n = complex(physmat.material(name.removeprefix("physmat:")).refractive_index(vacuum_wavelength=1.55e-6))
            except Exception:  # an unknown material is refused by the reader with its own reason
                continue
            found.append(Decimal(repr(round(n.real, 4))))
    return max(found)


def workspace_closed_target_refusal(tree, query) -> str | None:
    """The refusal of a workspace request whose closed-window em.modes2d physics (no pml thickness)
    has a target_effective_index that optical-shapes-v10 does not write, else None: a target that is
    not a number, one at or below 1.45 or at or above the design's n_max (exact decimals), one with
    pml_additional_searches (they belong to an open boundary), and one in a request that does not
    name capabilities v10 (workspace_capabilities=10). Documents without a closed target pass."""
    doc = tree.get("doc") if isinstance(tree, dict) else None
    physics = doc.get("physics") if isinstance(doc, dict) else None
    if not isinstance(physics, dict):
        return None
    for entry in physics.values():
        if not isinstance(entry, dict) or entry.get("type") != "em.modes2d" or "target_effective_index" not in entry:
            continue
        pml = entry.get("pml")
        if isinstance(pml, dict) and "pml_thickness" in pml:
            continue                      # an open boundary: workspace_open_boundary_refusal
        target = entry["target_effective_index"]
        if isinstance(target, bool) or not isinstance(target, (int, float, Decimal)):
            shown = json.dumps(target) if isinstance(target, (str, bool)) or target is None else type(target).__name__
            return f"Search near n_eff must be a number (got {shown})."
        nmax = _largest_index(doc)
        exact = Decimal(str(target))
        if not _CLOSED_TARGET_FLOOR < exact < nmax:
            return (f"Search near n_eff in a closed window must lie above 1.45 and below {nmax} "
                    f"(the design's largest index) (got {exact}).")
        if "pml_additional_searches" in entry or pml is not None:
            return "A closed-window search has one target; pml_additional_searches belongs to an open boundary."
        if query.get("workspace_capabilities") != _CLOSED_TARGET_CAPABILITIES:
            return "Search near n_eff in a closed window needs workspace capabilities v10; reload the page."
    return None


def workspace_mode_count_refusal(tree) -> str | None:
    """The refusal of a workspace request (one that names its workspace_instance) whose em.modes2d
    physics asks for a mode count outside 1 to 8 or not a whole number, else None. The JSON
    integer 2 is whole; 2.5, "2", true and 2.0 are not (a page writes the integer). Requests
    without a workspace instance (the single-page Studio) are not limited here."""
    physics = tree.get("doc", {}).get("physics") if isinstance(tree, dict) and isinstance(tree.get("doc"), dict) else None
    if not isinstance(physics, dict):
        return None
    lo, hi = _MODE_COUNT_RANGE
    for entry in physics.values():
        if not isinstance(entry, dict) or entry.get("type") != "em.modes2d" or "mode_count" not in entry:
            continue
        n = entry["mode_count"]
        if type(n) is not int or not lo <= n <= hi:
            # the value as the request wrote it (the reader keeps decimals exact)
            shown = (("true" if n else "false") if isinstance(n, bool) else json.dumps(n) if isinstance(n, (str, int)) or n is None
                     else f"{n}, written with a decimal point or an exponent" if isinstance(n, Decimal) and n == n.to_integral_value()
                     else str(n))
            return f"Modes to find must be a whole number from {lo} to {hi} (got {shown})."
    return None


@app.get("/api/examples")
def list_examples():
    return {"examples": sorted(name for name, data in examples.EXAMPLES.items()
                               if all(p.get("type") == "em.modes2d" for p in data["physics"].values()))}


@app.get("/api/examples/{name}")
def get_example(name: str):
    if name not in examples.EXAMPLES:
        raise HTTPException(404, f"no example {name}")
    doc = Document.from_dict(examples.EXAMPLES[name])
    _require_studio_physics(doc)
    return exact_json(doc.data)


def _bound(metres: float) -> float | None:
    """A validity bound of physmat in metres for JSON (None for an open bound)."""
    return None if metres == float("inf") else metres


@app.get("/api/materials")
def list_materials():
    """The library under the names a format 0.3 document writes ("physmat:Si"); no aliases."""
    out = []
    for n in physmat.names():
        m = physmat.material(n)
        lo, hi = m.valid_vacuum_wavelength
        out.append({"name": "physmat:" + n,
                    "valid": {"vacuum_wavelength": {"unit": "m", "values": [_bound(lo), _bound(hi)]}},
                    "source": m.source.split(";")[0], "properties": sorted(m.properties)})
    return {"materials": out}


#: The numbers of a material preview body, read bounded on their text (heat3d_runs.bounded_number).
_PREVIEW_NUMBERS = ("point_count", "vacuum_wavelength_minimum", "vacuum_wavelength_maximum")


def _preview_refusal(kind: str, loc, msg: str, given) -> JSONResponse:
    """A 422 in the shape of a validation error: {"detail": [{type, loc, msg, input}]}."""
    return JSONResponse({"detail": [{"type": kind, "loc": ["body", *loc], "msg": msg, "input": given}]}, status_code=422)


def preview_request(raw: bytes):
    """``(MaterialPreview, None)`` for a usable preview body, else ``(None, the 422 reply)``. The body is
    read with ``reader.parse`` (exact numbers: no float inf or nan is built; NaN, Infinity and malformed
    text are refused as not readable JSON), each of its numbers with ``heat3d_runs.bounded_number`` (the
    3D routes' bound and words), then by pydantic (a wavelength string that is not finite refused there; a
    body of null answered in pydantic's words, since null is readable JSON)."""
    tree, found = reader.parse(raw)
    if found:
        words = "; ".join(f"{d.path}: {d.message}" if d.path else d.message for d in found)
        return None, _preview_refusal("json_invalid", [0], "the request is not readable JSON: " + words, {})
    if isinstance(tree, dict):
        for key in _PREVIEW_NUMBERS:
            value = tree.get(key)
            if isinstance(value, (int, Decimal)) and not isinstance(value, bool):
                try:
                    bounded_number(str(value), key, f"{key}: expected a number")
                except Heat3dRefused as exc:
                    return None, _preview_refusal("value_error", [key], exc.message, str(value)[:80])
    try:
        return MaterialPreview.model_validate(tree), None
    except ValidationError as exc:
        return None, JSONResponse({"detail": jsonable_encoder([{**e, "loc": ["body", *e["loc"]], "input": _cut_input(e.get("input"))}
                                                               for e in exc.errors(include_url=False)])}, status_code=422)


def _cut_input(value):
    """A refused input as the 422 repeats it: as pydantic gives it when its text (a string, or the JSON of any
    other input) is 80 characters or fewer, else that text's first 80 characters and its length (the 3D routes
    repeat 80 characters of a number too)."""
    text = value if isinstance(value, str) else json.dumps(jsonable_encoder(value), ensure_ascii=False)
    return value if len(text) <= 80 else f"{text[:80]}… ({len(text):,} characters)"


def _cut_name(name: str) -> str:
    """A material name as the 404 repeats it: its repr, or past 80 characters the repr of its first 80 and the length."""
    return repr(name) if len(name) <= 80 else f"{name[:80] + '…'!r} ({len(name):,} characters)"


@app.post("/api/materials/preview")
async def material_preview(request: Request):
    """n and k (n + i k, k >= 0 for loss under exp(-i omega t)) over a vacuum wavelength interval in m.
    The body is read on the event loop; the rest, physmat's evaluation included, runs in the threadpool."""
    body, refusal = preview_request(await request.body())
    if refusal is not None:
        return refusal
    return await run_in_threadpool(_material_preview, body)


def _material_preview(body: MaterialPreview):
    if not 2 <= body.point_count <= PREVIEW_POINT_LIMIT:
        count = str(body.point_count)
        shown = count if len(count.lstrip("-")) <= 15 else f"a number of {len(count.lstrip('-'))} digits"
        raise HTTPException(422, f"point_count is the number of wavelengths to sample, from 2 to "
                                 f"{PREVIEW_POINT_LIMIT}; {shown} was asked")
    if not body.name.startswith("physmat:"):
        raise HTTPException(404, f'{_cut_name(body.name)}: a library material is written "physmat:<Name>"')
    try:
        m = physmat.material(body.name.removeprefix("physmat:"))
    except KeyError as exc:
        # physmat's words name the material in quotes; past 80 characters the route shows that name cut
        bare = body.name.removeprefix("physmat:")
        raise HTTPException(404, str(exc).replace(repr(bare), _cut_name(bare), 1))
    lo, hi = m.valid_vacuum_wavelength
    a, b = max(body.vacuum_wavelength_minimum, lo), min(body.vacuum_wavelength_maximum, hi)
    if not a < b:
        raise HTTPException(400, f"material {body.name} has no data in [{body.vacuum_wavelength_minimum}, "
                                 f"{body.vacuum_wavelength_maximum}] m")
    wl = np.linspace(a, b, body.point_count)
    idx = m.refractive_index(vacuum_wavelength=wl)
    return {"name": body.name, "vacuum_wavelength": {"unit": "m", "values": wl.tolist()},
            "refractive_index": {"n": idx.real.tolist(), "k": idx.imag.tolist()}, "source": m.source}


def _on_the_2d_page(entry) -> bool:
    """An entry the 2D physics page runs although its type is headless elsewhere: acoustics.thermoviscous2d with the
    boundary layers as a wall condition (the resolved model stays headless)."""
    return entry.get("type") == "acoustics.thermoviscous2d" and entry.get("wall_model") == "boundary_layer"


def _headless_thermal_type(doc):
    """The first headless physics type of a document or of its authored tree (None if none)."""
    physics = doc["physics"] if isinstance(doc, Document) else (doc.get("physics") if isinstance(doc, dict) else None)
    if not isinstance(physics, dict):
        return None
    return next((p.get("type") for p in physics.values()
                 if isinstance(p, dict) and not _on_the_2d_page(p) and p.get("type") in ("thermal.steady2d", "thermal.transient2d",
                                    "electric.steady2d", "joule.steady2d", "joule.temperature2d",
                                    "mechanics.elasticity2d", "mechanics.thermoelastic2d",
                                    "em.eddy_current_axisymmetric", "em.tm0_axisymmetric", "em.eddy_current2d",
                                    "em.induction_heating_axisymmetric",
                                    "mechanics.response_spectrum3d", "mechanics.random_vibration3d", "mechanics.vibroacoustic_exterior3d",
                                    "mechanics.cyclic_modes3d", "mechanics.cyclic_elasticity3d",
                                    "mechanics.prestressed_harmonic3d",
                                    "mechanics.cohesive2d", "mechanics.cohesive3d", "mechanics.crack3d",
                                    "thermal.phase_change2d", "thermal.phase_change3d",
                                    "species.transport2d",
                                    "mechanics.phase_field_fracture2d",
                                    "mechanics.laminate_damage2d",
                                    "flow.thin_film2d",
                                    "fsi.steady2d", "fsi.transient2d",
                                     "flow.mhd_duct2d", "flow.mhd2d", "flow.mhd3d", "thermal.mhd_duct2d",
                                     "mechanics.elastohydrodynamic_contact",
                                    "thermal.participating_radiation2d",
                                    "acoustics.thermoviscous2d", "flow.richards2d", "flow.compressible2d",
                                    "em.transient_electroquasistatic2d", "em.electroquasistatic2d",
                                    "em.transient_electroquasistatic3d", "em.electroquasistatic3d",
                                    "thermal.transient_conjugate2d")), None)


def _require_studio_physics(doc: Document):
    if physics_type := _headless_thermal_type(doc):
        raise HTTPException(400, f'{physics_type} is headless Python/CLI only; Studio does not support its input or results')
    if any(p.get("type") == "em.cavity3d" for p in doc["physics"].values()):
        raise HTTPException(400, "em.cavity3d is available through Python and the CLI; Studio supports 2D only")


# -- documents from raw request bytes ---------------------------------------------------------------

async def _document_body(request: Request, *, optional=()) -> tuple[dict, list]:
    return read_envelope(await request.body(), optional=optional)


def _readable(tree: dict, found: list) -> Document:
    """The document of an envelope, or a ``DocumentError`` with its diagnostics."""
    if found:
        raise DocumentError("the document is not readable JSON", diagnostics=found)
    return Document.from_dict(tree["doc"])


def validation_payload(doc_tree, found=()) -> dict:
    """The ``/api/validate`` reply for an authored document tree: every diagnostic (errors,
    warnings and notes, with code and path); when valid, also the document as sent (written back
    with ``reader.dumps`` by the route) and its summary, and when refused, the refusal text."""
    # Studio's capability boundary reads the authored types, whatever the schema accepts: a headless
    # format 0.3 document is not validated here, and its reply carries only the refusal; a document
    # of another format gets the reader's E-FORMAT refusal (units batch C11a)
    if doc_tree.get("openphysics") == "0.3" and (physics_type := _headless_thermal_type(doc_tree)):
        error = f"Studio unsupported: {physics_type} is headless Python/CLI only"
        # the refusal coded at the entry's type, as every other refused reply carries its diagnostics
        name = next(n for n, p in doc_tree["physics"].items() if isinstance(p, dict) and p.get("type") == physics_type)
        where = reader.display_path(["physics", name, "type"])
        return {"ok": False, "error": error, "diagnostics": _diagnostics([Diagnostic("E-CONTRACT", where, error)])}
    if found:
        doc, diagnostics = None, list(found)
    else:
        doc, diagnostics = reader.check(doc_tree)
    if doc is None:
        return {"ok": False, "error": str(DocumentError("the document is refused", diagnostics=diagnostics)),
                "diagnostics": _diagnostics(diagnostics)}
    return {"ok": True, "summary": doc.summary(), "doc": doc_tree, "diagnostics": _diagnostics(diagnostics)}


@app.post("/api/validate")
async def validate(request: Request):
    _check_workspace_instance(request)
    try:
        tree, found = await _document_body(request)
    except RequestRefused as exc:
        return exc.reply()
    if "workspace_instance" in request.query_params and (refusal := workspace_mode_count_refusal(tree)
                                                         or workspace_closed_target_refusal(tree, request.query_params)
                                                         or workspace_open_boundary_refusal(tree)):
        raise HTTPException(400, refusal)
    return exact_json(await run_in_threadpool(validation_payload, tree["doc"], found))


@app.get("/api/quantities")
def quantity_menus():
    """The registry quantities a document writes: canonical unit, the units of its menu, the values it can have
    (``domain``) and its usual ones (``band``), in the canonical unit, or null (from ``simcase.quantities``), so the page
    never carries a second copy of the table."""
    out = {}
    for name in sorted(quantities.names()):
        entry = quantities.quantity(name)
        out[name] = {"unit": entry.unit, "menu": list(quantities.menu(name)),
                     "domain": None if entry.domain is None else dict(entry.domain),
                     "band": None if entry.band is None else dict(entry.band)}
    return {"quantities": out, "length_units": list(quantities.LENGTH_UNITS)}


def _mesh_reply(tree: dict, found: list) -> dict:
    try:
        doc = _readable(tree, found)
        _require_studio_physics(doc)
        model = build_mesh(doc)
    except (DocumentError, ValueError, RuntimeError) as exc:
        raise HTTPException(400, reply_text(exc, "mesh preview"))
    tm, region_materials = model.tri, model.region_materials
    return {"node_coordinates": tm.nodes.tolist(), "field_units": {"node_coordinates": "m"},
            "display": _display(doc), "triangles": tm.triangles.tolist(), "regions": tm.regions.tolist(),
            "region_names": tm.region_names, "region_materials": region_materials,
            "stats": {"nodes": tm.num_nodes, "triangles": tm.num_triangles, "min_angle": round(tm.min_angle(), 2),
                      "quality_mean": round(float(tm.quality().mean()), 3)},
            "boundary_edges": {k: v.tolist() for k, v in tm.boundary_edges.items()},
            "diagnostics": _diagnostics(doc.diagnostics)}


@app.post("/api/mesh")
async def mesh_preview(request: Request):
    _check_workspace_instance(request)
    try:
        tree, found = await _document_body(request)
    except RequestRefused as exc:
        return exc.reply()
    return exact_json(await run_in_threadpool(_mesh_reply, tree, found))


def _display(doc: Document) -> dict:
    """The length unit of the document's shape numbers (the component's length_unit) and its size in
    metres, so a page draws SI coordinates over the document's own numbers (display only)."""
    from physmat import units as registry
    geometry = doc.si["geometry"]
    block = geometry if "version" not in geometry else next(iter(geometry["components"].values()))
    unit = block["length_unit"]
    return {"length_unit": unit, "metres_per_length_unit": float(registry.convert(f"1 {unit}", "length").exact)}


def _run_job(job_id: str, doc: Document):
    log: list[str] = []

    def record(msg):
        log.append(msg)
        with _jobs_lock:
            _jobs[job_id]["log"] = list(log)

    def step(event):
        # the latest progress event of run (search_started), which the status route returns
        with _jobs_lock:
            _jobs[job_id]["step"] = dict(event)

    try:
        res = run(doc, verbose=False, on_event=step)
        for line in res.log:
            record(line)
        if isinstance(res, SubspaceSweepResult):
            with _jobs_lock:
                _jobs[job_id].update(status="done", result=_subspace_payload(res, res.field_representation), step=None)
            return
        summary = res.summary()
        payload = {**_common_payload(res, summary),
                   # the section 5.3.4 series of summary.json: a tagged array, or {"re", "im"} when complex
                   "effective_index": summary["effective_index"], "group_index": summary.get("group_index"),
                   "propagation_loss": summary.get("propagation_loss"),
                   # scalar fields per point, modes first: real parts, and imaginary parts when complex
                   "unnormalized_mode_field": [{"real": f.T.real.tolist(),
                                                "imag": f.T.imag.tolist() if np.iscomplexobj(f) else None}
                                               for f in res.mode_fields]}
        if res.vector_fields is not None:
            payload["vector_fields"] = [f.to_dict() for f in res.vector_fields]
        with _jobs_lock:
            _jobs[job_id].update(status="done", result=payload, step=None)
    except Exception as exc:  # a refusal for users keeps its text; the traceback stays in the server log
        _log.warning("optical job %s failed", job_id, exc_info=True)
        with _jobs_lock:
            _jobs[job_id].update(status="error", step=None,
                                 error=f"{type(exc).__name__}: {exc}" if isinstance(exc, USER_FACING) else UNEXPECTED)
            diagnostic = getattr(exc, "diagnostics", getattr(exc.__cause__, "diagnostics", None))
            if diagnostic is not None:
                _jobs[job_id]["open_boundary"] = _finite_tree(diagnostic)


def _finite_tree(value):
    """A copy of a JSON-like tree with each non-finite number as null, as the runner writes them: a
    failed search's candidate record may hold a NaN residual or fraction (physics_pml_modes keeps
    it, and names the reason), which a JSON reply refuses, so every status poll of the job failed."""
    if isinstance(value, dict):
        return {key: _finite_tree(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_finite_tree(item) for item in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    return value


def _common_payload(res, summary: dict) -> dict:
    """The mesh (node coordinates in m), the study and the summary of an optical result."""
    return {"node_coordinates": res.node_coordinates.tolist(), "field_units": {"node_coordinates": "m"},
            "display": _display(res.doc), "triangles": res.triangles.tolist(), "regions": res.regions.tolist(),
            "region_names": res.region_names, "parameter": res.parameter,
            "vacuum_wavelength": summary["vacuum_wavelength"],
            "study_values": None if res.study_values is None else summary["study"]["values"],
            "timings": res.timings, "summary": summary}


def _subspace_payload(res, representation: str) -> dict:
    """Versioned cluster payload; per-mode keys stay empty so mode views cannot misread it."""
    summary = res.summary()
    return {
        **_common_payload(res, summary),
        "effective_index": None, "group_index": None, "unnormalized_mode_field": [],
        "subspace": {
            "field_representation": representation,
            "clusters": summary["clusters"],
            "effective_index": res.effective_index.tolist(),
            "mean_effective_index": res.mean_effective_index.tolist(),
            "mean_group_index": res.mean_group_index.tolist(),
            "density": [[res.subspace_density(i, cid).tolist() for cid in res.cluster_ids]
                        for i in range(len(res.vacuum_wavelength))],
            "density_label": "normalized subspace field density",
        },
    }


@app.post("/api/run")
async def start_run(request: Request):
    _check_workspace_instance(request)
    try:
        tree, found = await _document_body(request)
    except RequestRefused as exc:
        return exc.reply()
    if "workspace_instance" in request.query_params and (refusal := workspace_mode_count_refusal(tree)
                                                         or workspace_closed_target_refusal(tree, request.query_params)
                                                         or workspace_open_boundary_refusal(tree)):
        raise HTTPException(400, refusal)
    try:
        return await run_in_threadpool(_start_job, tree, found)
    except _RunRefused as exc:
        return JSONResponse(exc.body, status_code=400, headers={"Cache-Control": "no-store"})


class _RunRefused(Exception):
    """A document whose kind's run gives no result the optical run route shows: 400 ``{detail, code, path}``."""

    def __init__(self, detail: str, path: str):
        super().__init__(detail)
        self.body = {"detail": detail, "code": "E-CONTRACT", "path": path}


def _require_run_result(doc: Document):
    """Refuse, before a job exists, a document whose kind's run gives no result this route shows.

    The job reads the optical runner's ``RunResult`` (its mesh and modes); ``simcase.result_types`` says what
    a document's kind returns, so a kind added later is refused here without being named. A kind the Studio
    3D run takes (``run_kinds.RUN_KINDS``) is sent to the 3D model page, one of the 2D physics page
    (``physics2d_runs.ADAPTERS``) to that page; any other to Python and the CLI. The
    refusal is coded ``E-CONTRACT`` at the entry's ``physics.<name>.type``."""
    from simcase import RunResult, result_types
    from . import run_kinds
    if RunResult in result_types(doc):
        return
    name, entry = next(((n, p) for n, p in doc["physics"].items() if isinstance(p, dict)), (None, {}))
    kind = entry.get("type")
    path = reader.display_path(["physics", name, "type"]) if name is not None else "physics"
    if kind in run_kinds.RUN_KINDS:
        raise _RunRefused(f"{kind} runs as a 3D model in Studio (Model library, 3D models) or through Python and "
                          "the CLI; a run here shows Optical waveguide results only", path)
    if any(kind in physics2d_runs.adapter(a).TYPES for a in physics2d_runs.ADAPTERS):
        raise _RunRefused(f"{kind} runs on Studio's 2D physics page (Model library, 2D physics) or through Python and "
                          "the CLI; a run here shows Optical waveguide results only", path)
    raise _RunRefused(f"{kind} runs through Python and the CLI; Studio does not show its results", path)


def _start_job(tree: dict, found: list) -> dict:
    try:
        doc = _readable(tree, found)
    except DocumentError as exc:
        raise HTTPException(400, str(exc))
    _require_studio_physics(doc)
    _require_run_result(doc)
    job_id = uuid.uuid4().hex[:8]
    with _jobs_lock:
        if sum(job["status"] == "running" for job in _jobs.values()) >= _MAX_RUNNING_JOBS:
            raise HTTPException(429, f"Studio is already running {_MAX_RUNNING_JOBS} optical jobs; wait for one to finish.")
        finished = [key for key, job in _jobs.items() if job["status"] != "running"]
        for key in finished[:-_MAX_FINISHED_JOBS]:
            del _jobs[key]  # dicts keep insertion order: the oldest finished jobs go first
        _jobs[job_id] = {"status": "running", "log": [], "result": None, "error": None, "step": None}
    threading.Thread(target=_run_job, args=(job_id, doc), daemon=True).start()
    return {"job": job_id}



def _thermal_error(exc):
    return JSONResponse(exc.body(), status_code=exc.status, headers={"Cache-Control": "no-store"})


@app.get("/api/capabilities")
def studio_capabilities():
    caps = thermal.capabilities(_thermal_jobs.limits)
    caps[transient.KIND] = transient.capabilities(_thermal_jobs.limits)
    for kind in (thermal.KIND, transient.KIND):
        caps[kind]["regions"] = regions.capability(kind, _thermal_jobs.limits, _region_limits)
    for kind in joule.KINDS:     # region documents only
        caps[kind] = joule.capability(kind, _thermal_jobs.limits, _region_limits)
    return caps


@app.post("/api/thermal/validate")
async def validate_thermal(body: Request):
    spec = None
    permit = None
    jobs = _thermal_jobs
    try:
        permit = jobs.ingress.acquire()
        spec = await thermal.read_request(body, jobs.limits, for_run=False,
                                          region=regions.Route(thermal.KIND, jobs.limits, _region_limits))
        payload = thermal.validation_payload(spec, jobs.limits)
        return Response(payload, media_type="application/json", headers={"Cache-Control": "no-store"})
    except thermal.ThermalAPIError as exc:
        return _thermal_error(exc)
    except Exception as exc:
        return _thermal_error(thermal.ThermalAPIError(
            "invalid_document", reply_text(exc, "thermal validation"), 400, tags=spec.tags() if spec else None))
    finally:
        if permit is not None:
            permit.release()


def _start_thermal_thread(target, args):
    """Narrow thread-start binding; tests need not patch the global threading module."""
    threading.Thread(target=target, args=args, daemon=True).start()


def _run_thermal_job(jobs, lease, doc):
    stage = "solver_failed"
    try:
        result = run(doc, verbose=False)
        stage = "invalid_result"
        encoded = thermal.capture_result(result, jobs.identity(lease), jobs.limits)
        stage = "publication_failed"
        jobs.complete(lease, encoded, result.log)
    except Exception as exc:
        try:
            jobs.fail(lease, exc, stage)
        except Exception:
            pass  # release retains a bounded publication error, or removes only this own record
        finally:
            jobs.release(lease)
    else:
        jobs.release(lease)


@app.post("/api/thermal/run")
async def start_thermal_run(body: Request):
    jobs = _thermal_jobs  # one store/config lifetime for this request and its worker
    spec = None
    lease = None
    identity = {}
    permit = None
    try:
        permit = jobs.ingress.acquire()
        rlimits = _region_limits
        spec = await thermal.read_request(body, jobs.limits, for_run=True,
                                          region=regions.Route(thermal.KIND, jobs.limits, rlimits))
        if isinstance(spec, regions.RegionInput):
            lease = jobs.reserve()
            token = uuid.uuid4().hex
            identity = jobs.attach(lease, "thermal-"+token, "result-"+token, spec)
            _start_thermal_thread(_run_region_job, (jobs, lease, spec, rlimits))
            return JSONResponse(identity, headers={"Cache-Control": "no-store"})
        # copy() resets scale; validation restores it before the worker owns it.
        doc = spec.doc.copy()
        doc.validate()
        lease = jobs.reserve()
        token = uuid.uuid4().hex
        identity = jobs.attach(lease, "thermal-"+token, "result-"+token, spec)
        _start_thermal_thread(_run_thermal_job, (jobs, lease, doc))
        return JSONResponse(identity, headers={"Cache-Control": "no-store"})
    except Exception as exc:
        if not isinstance(exc, thermal.ThermalAPIError):   # one refusal for the job and the reply
            exc = thermal.ThermalAPIError("thread_start_failed" if lease is not None else "invalid_document",
                                          reply_text(exc, "thermal run request"), 500 if lease is not None else 400)
        if lease is not None:
            try:
                jobs.fail(lease, exc, "thread_start_failed")
            except Exception:
                pass  # final release is independent of error-publication success
            finally:
                jobs.release(lease)
        exc.tags = {**(spec.tags() if spec else exc.tags), **identity}
        return _thermal_error(exc)
    finally:
        if permit is not None:
            permit.release()


def _joule_error(exc):
    return _thermal_error(exc)


@app.post("/api/joule/validate")
async def validate_joule(body: Request):
    jobs, permit, spec = _thermal_jobs, None, None
    try:
        permit = jobs.ingress.acquire()
        spec = await thermal.read_request(body, jobs.limits, for_run=False, preflight=joule.rectangle_preflight,
                                          region=joule.Route(jobs.limits, _region_limits))
        payload = thermal.validation_payload(spec, jobs.limits)
        return Response(payload, media_type="application/json", headers={"Cache-Control": "no-store"})
    except thermal.ThermalAPIError as exc:
        return _joule_error(exc)
    except Exception as exc:
        return _joule_error(thermal.ThermalAPIError(
            "invalid_document", reply_text(exc, "Joule validation"), 400, tags=spec.tags() if spec else None))
    finally:
        if permit is not None:
            permit.release()


def _run_joule_job(jobs, lease, spec, rlimits):
    """A Joule region document, bounded by the job's node and triangle caps and the loop-vertex
    limit, so an over-fine mesh fails before the solve."""
    stage = "solver_failed"
    try:
        try:
            result = run(spec.run_doc, verbose=False, max_nodes=spec.plan.n_cap,
                         max_triangles=spec.plan.m_cap, max_input_vertices=rlimits.max_input_vertices)
        except Exception as exc:
            mapped = joule.job_error(exc, spec)
            if mapped is None:
                raise
            raise mapped from exc
        stage = "invalid_result"
        encoded = joule.capture(result, jobs.identity(lease), jobs.limits, rlimits, spec)
        stage = "publication_failed"
        jobs.complete(lease, encoded, [])     # an electric/Joule result has no public log
    except Exception as exc:
        try:
            jobs.fail(lease, exc, stage)
        except Exception:
            pass
    finally:
        jobs.release(lease)


@app.post("/api/joule/run")
async def start_joule_run(body: Request):
    jobs, permit, spec, lease = _thermal_jobs, None, None, None
    identity = {}
    try:
        permit = jobs.ingress.acquire()
        rlimits = _region_limits
        spec = await thermal.read_request(body, jobs.limits, for_run=True, preflight=joule.rectangle_preflight,
                                          region=joule.Route(jobs.limits, rlimits))
        lease = jobs.reserve()
        token = uuid.uuid4().hex
        identity = jobs.attach(lease, "thermal-joule-"+token, "result-"+token, spec)
        _start_thermal_thread(_run_joule_job, (jobs, lease, spec, rlimits))
        return JSONResponse(identity, headers={"Cache-Control": "no-store"})
    except Exception as exc:
        if not isinstance(exc, thermal.ThermalAPIError):   # one refusal for the job and the reply
            exc = thermal.ThermalAPIError("thread_start_failed" if lease is not None else "invalid_document",
                                          reply_text(exc, "Joule run request"), 500 if lease is not None else 400)
        if lease is not None:
            try:
                jobs.fail(lease, exc, "thread_start_failed")
            except Exception:
                pass
            finally:
                jobs.release(lease)
        exc.tags = {**(spec.tags() if spec else exc.tags), **identity}
        return _joule_error(exc)
    finally:
        if permit is not None:
            permit.release()


def _check_workspace_instance(request: Request):
    expected = request.query_params.get("workspace_instance")
    if expected is not None and expected != _workspace_instance:
        raise HTTPException(409, "The Studio server restarted or changed; reconnect before submitting new work. Previous jobs cannot be resumed on this server.")


_NO_STORE = {"Cache-Control": "no-store"}  # an optical job's status and result belong to one run, as the other job routes'


@app.get("/api/jobs/{job_id}")
async def job_status(job_id: str, request: Request, response: Response):
    if job_id.startswith("thermal-"):
        try:
            if request.query_params:
                raise thermal.ThermalAPIError("unsupported_query", "thermal status has no field/time selector")
            pin = _thermal_jobs.pin(job_id)
            return ThermalResponse(pin.payload, pin)
        except thermal.ThermalAPIError as exc:
            return _thermal_error(exc)
    _check_workspace_instance(request)
    with _jobs_lock:
        job = _jobs.get(job_id)
        if job is None:
            raise HTTPException(404, "no such job", headers=_NO_STORE)
        response.headers.update(_NO_STORE)
        return {k: v for k, v in job.items() if k != "result"} | {"has_result": job["result"] is not None}


@app.get("/api/jobs/{job_id}/result")
async def job_result(job_id: str, request: Request, response: Response):
    if job_id.startswith("thermal-"):
        try:
            if request.query_params:
                raise thermal.ThermalAPIError("unsupported_query", "steady thermal results have no field/time selector")
            pin = _thermal_jobs.pin(job_id, result=True)
            return ThermalResponse(pin.payload, pin)
        except thermal.ThermalAPIError as exc:
            return _thermal_error(exc)
    _check_workspace_instance(request)
    with _jobs_lock:
        job = _jobs.get(job_id)
    if job is None:
        raise HTTPException(404, "no such job", headers=_NO_STORE)
    if job["status"] != "done":
        raise HTTPException(409, f"job is {job['status']}", headers=_NO_STORE)
    response.headers.update(_NO_STORE)
    return job["result"]




# -- multiphysics models (contract D2): one document, several physics and their couplings -----------

def _multiphysics_refusal(exc: "multiphysics_api.Refused"):
    return JSONResponse({"detail": exc.message}, status_code=exc.status, headers={"Cache-Control": "no-store"})


@app.get("/api/multiphysics/capabilities")
def multiphysics_capabilities():
    """What Add physics lists: the installed kinds, their ports and whether Studio adds them."""
    try:
        body = json.dumps(multiphysics_api.capabilities(), ensure_ascii=True, allow_nan=False)
    except Exception as exc:
        return JSONResponse({"detail": unexpected(exc, "multiphysics capabilities")}, status_code=500,
                            headers={"Cache-Control": "no-store"})
    return Response(body, media_type="application/json", headers={"Cache-Control": "no-store"})


@app.get("/api/multiphysics/template")
def multiphysics_template(model: str | None = None):
    """The Heated silicon waveguide document of the start page; ``?model=chain3d`` gives the 3D chain's bar."""
    try:
        return Response(multiphysics_api.template(model), media_type="application/json",
                        headers={"Cache-Control": "no-store"})
    except multiphysics_api.Refused as exc:
        return _multiphysics_refusal(exc)


# A refusal written for users reaches these routes as RequestRefused or multiphysics_api.Refused;
# anything else is unexpected: the fixed message, with the traceback in the log.
@app.post("/api/multiphysics/validate")
async def validate_multiphysics(request: Request):
    _check_workspace_instance(request)
    try:
        tree, found = await _document_body(request)
        return exact_json(await run_in_threadpool(multiphysics_api.validation_payload, tree["doc"], found))
    except RequestRefused as exc:
        return exc.reply()
    except Exception as exc:
        return JSONResponse({"detail": unexpected(exc, "multiphysics validation")}, status_code=500,
                            headers={"Cache-Control": "no-store"})


@app.post("/api/multiphysics/run")
async def start_multiphysics_run(request: Request):
    _check_workspace_instance(request)
    try:
        tree, found = await _document_body(request)
        reply = await run_in_threadpool(_multiphysics_jobs.start, tree["doc"], found, _start_thermal_thread)
        return JSONResponse(reply, headers={"Cache-Control": "no-store"})
    except RequestRefused as exc:
        return exc.reply()
    except multiphysics_api.Refused as exc:
        return _multiphysics_refusal(exc)
    except Exception as exc:
        return JSONResponse({"detail": unexpected(exc, "multiphysics run request")}, status_code=500,
                            headers={"Cache-Control": "no-store"})


@app.get("/api/multiphysics/jobs/{job_id}")
def multiphysics_job(job_id: str, request: Request, after: int = 0):
    """The job's status and its progress events after the first ``after``."""
    _check_workspace_instance(request)
    try:
        return JSONResponse(_multiphysics_jobs.status(job_id, max(0, after)), headers={"Cache-Control": "no-store"})
    except multiphysics_api.Refused as exc:
        return _multiphysics_refusal(exc)


@app.post("/api/multiphysics/jobs/{job_id}/stop")
def stop_multiphysics_job(job_id: str, request: Request):
    """Stop a run at its next step: the physics being solved finishes. A 2D model then keeps nothing; a 3D chain
    keeps the physics solved by then, as a run that is not complete (the reply says ``keeps``)."""
    _check_workspace_instance(request)
    try:
        return JSONResponse(_multiphysics_jobs.stop(job_id), headers={"Cache-Control": "no-store"})
    except multiphysics_api.Refused as exc:
        return _multiphysics_refusal(exc)


@app.get("/api/multiphysics/jobs/{job_id}/result")
def multiphysics_result(job_id: str, request: Request):
    _check_workspace_instance(request)
    try:
        return JSONResponse(_multiphysics_jobs.result(job_id), headers={"Cache-Control": "no-store"})
    except multiphysics_api.Refused as exc:
        return _multiphysics_refusal(exc)



class ThermalResponse(Response):
    """Drop transport references before releasing their logical allocation pins."""

    def __init__(self, payload, *leases):
        self._leases = leases
        try:
            super().__init__(payload, media_type="application/json",
                             headers={"Cache-Control": "no-store"})
        except BaseException:
            self.body = b""
            self._leases = ()
            for lease in reversed(leases):
                lease.release()
            raise

    async def __call__(self, scope, receive, send):
        try:
            await super().__call__(scope, receive, send)
        finally:
            self.body = b""
            leases, self._leases = self._leases, ()
            for lease in reversed(leases):
                lease.release()


def _transient_error(exc):
    exc.tags = {"kind": transient.KIND, **exc.tags}
    return _thermal_error(exc)


@app.post("/api/thermal/transient/validate")
async def validate_transient(body: Request):
    jobs, permit, spec = _thermal_jobs, None, None
    try:
        permit = jobs.ingress.acquire()
        spec = await transient.read_request(body, jobs.limits, for_run=False,
                                            region=regions.Route(transient.KIND, jobs.limits, _region_limits))
        encoded = transient.validation_payload(spec, jobs.limits)
        return Response(encoded, media_type="application/json", headers={"Cache-Control": "no-store"})
    except thermal.ThermalAPIError as exc:
        return _transient_error(exc)
    except Exception as exc:
        return _transient_error(thermal.ThermalAPIError(
            "invalid_document", reply_text(exc, "transient validation"), 400, tags=spec.tags() if spec else None))
    finally:
        if permit is not None:
            permit.release()


def _run_transient_job(jobs, lease, doc):
    stage = "solver_failed"
    try:
        result = run(doc, verbose=False)
        stage = "invalid_result"
        manifest, arrays, scale = transient.capture_result(result, jobs.identity(lease), jobs.limits, doc)
        stage = "publication_failed"
        jobs.complete_transient(lease, manifest, arrays, result.log, scale)
    except Exception as exc:
        try:
            jobs.fail(lease, exc, stage)
        except Exception:
            pass
    finally:
        jobs.release(lease)


def _run_region_job(jobs, lease, spec, rlimits):
    """A steady or transient region document: the run is bounded by the job's node and
    triangle caps and the loop-vertex limit, so an over-fine mesh fails before the solve."""
    stage = "solver_failed"
    try:
        try:
            result = run(spec.run_doc, verbose=False, max_nodes=spec.plan.n_cap,
                         max_triangles=spec.plan.m_cap, max_input_vertices=rlimits.max_input_vertices)
        except Exception as exc:
            mapped = regions.job_error(exc, spec.plan)
            if mapped is None:
                raise
            raise mapped from exc
        stage = "invalid_result"
        if spec.kind == thermal.KIND:
            encoded = regions.capture_steady(result, jobs.identity(lease), jobs.limits, rlimits, spec)
            stage = "publication_failed"
            jobs.complete(lease, encoded, result.log)
        else:
            manifest, arrays, scale = regions.capture_transient(result, jobs.identity(lease), jobs.limits,
                                                                rlimits, spec)
            stage = "publication_failed"
            jobs.complete_transient(lease, manifest, arrays, result.log, scale, pair=regions.TRANSIENT_PAIR)
    except Exception as exc:
        try:
            jobs.fail(lease, exc, stage)
        except Exception:
            pass
    finally:
        jobs.release(lease)


@app.post("/api/thermal/transient/run")
async def start_transient(body: Request):
    jobs, permit, spec, lease = _thermal_jobs, None, None, None
    identity = {}
    try:
        permit = jobs.ingress.acquire()
        rlimits = _region_limits
        spec = await transient.read_request(body, jobs.limits, for_run=True,
                                            region=regions.Route(transient.KIND, jobs.limits, rlimits))
        if isinstance(spec, regions.RegionInput):
            lease = jobs.reserve(transient.reservation(jobs.limits))
            token = uuid.uuid4().hex
            identity = jobs.attach(lease, "thermal-transient-"+token, "result-"+token, spec)
            _start_thermal_thread(_run_region_job, (jobs, lease, spec, rlimits))
            return JSONResponse(identity, headers={"Cache-Control": "no-store"})
        doc = spec.doc.copy()
        doc.validate()
        lease = jobs.reserve(transient.reservation(jobs.limits))
        token = uuid.uuid4().hex
        identity = jobs.attach(lease, "thermal-transient-"+token, "result-"+token, spec)
        _start_thermal_thread(_run_transient_job, (jobs, lease, doc))
        return JSONResponse(identity, headers={"Cache-Control": "no-store"})
    except Exception as exc:
        if not isinstance(exc, thermal.ThermalAPIError):   # one refusal for the job and the reply
            exc = thermal.ThermalAPIError("thread_start_failed" if lease is not None else "invalid_document",
                                          reply_text(exc, "transient run request"), 500 if lease is not None else 400)
        if lease is not None:
            try:
                jobs.fail(lease, exc, "thread_start_failed")
            except Exception:
                pass
            finally:
                jobs.release(lease)
        exc.tags = {**(spec.tags() if spec else exc.tags), **identity}
        return _transient_error(exc)
    finally:
        if permit is not None:
            permit.release()


def _transient_view(job_id, request, *, history):
    jobs, permit, pin = _thermal_jobs, None, None
    query = None
    try:
        query = transient.parse_query(request.query_params, history=history)
        pin = jobs.pin(job_id, result=True, result_id=query["result_id"])
        permit = jobs.begin_read(transient.ENCODED_BYTES)
        encoded = transient.encode_view(pin.record, query, history=history)
        permit.publish(encoded)
        return ThermalResponse(encoded, permit, pin)
    except Exception as exc:
        identity = dict(pin.record["identity"]) if pin is not None and pin.record is not None else {}
        if pin is not None:
            pin.release()
        if permit is not None:
            permit.release()
        if not isinstance(exc, thermal.ThermalAPIError):
            exc = thermal.ThermalAPIError("view_failed", reply_text(exc, "transient view"), 500)
        exc.tags = {**identity, **exc.tags}
        if not identity:
            exc.tags.setdefault("requested_job", thermal.limited_text(job_id, 128))
        if query is not None:
            exc.tags.update({k: v for k, v in query.items() if k != "result_id"})
            exc.tags["requested_result_id"] = query["result_id"]
        return _transient_error(exc)


@app.get("/api/jobs/{job_id}/frame")
async def transient_frame(job_id: str, request: Request):
    return _transient_view(job_id, request, history=False)


@app.get("/api/jobs/{job_id}/history")
async def transient_history(job_id: str, request: Request):
    return _transient_view(job_id, request, history=True)


geometry_api.install(app)    # the experimental geometry lab, /geometry-lab
uncertainty_page.install(app)   # the read-only uncertainty page, /uncertainty
model3d_api.install(app)     # its experimental 3D view: /api/model3d/display and /section
magnetics2d_runs.install(app)  # 2D magnetics: /api/magnetics2d/run and /runs/...
shell_runs.install(app)  # plates and shells: /api/shell/check, /api/shell/run and /runs/...
material_api.install(app)    # a cell's result as a material: /api/model3d/material/...
physics2d_runs.install(app)  # 2D physics (adapters; flow first): /api/physics2d/...
fit_runs.install(app)  # parameter fitting (simcase.fit): /fit and /api/fit/...
sweep_runs.install(app)  # one value at several points (a multiphysics sweep): /sweep and /api/sweep/...
evidence_api.install(app)  # what a result's types were checked against: /api/evidence
form_api.install(app)  # form descriptions from the slot table: /api/form/{type} and /api/form/convert
frame_runs.install(app)  # 3D frames: /api/frame/check, /api/frame/run and /runs/...
tracing_runs.install(app)  # particles and rays: /api/tracing/...
app.mount("/static", StaticFiles(directory=STATIC), name="static")


def _arguments(argv, *, product):
    import argparse
    ap = argparse.ArgumentParser(prog="openphysics" if product else "simcase-studio",
                                 description="OpenPhysics Studio: the model workspace in your browser" if product
                                 else "browser UI for simcase models")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-browser", action="store_true")
    if product:
        ap.add_argument("--classic", action="store_true", help="open the classic optical and thermal editor")
    else:
        ap.add_argument("--workspace", action="store_true",
                        help="open the experimental model workspace instead of the classic editor")
    args = ap.parse_args(argv)
    args.path = ("/" if args.classic else "/workspace") if product else ("/workspace" if args.workspace else "/")
    return args


def product_main(argv=None):
    """The ``openphysics`` command: Studio opened on its model workspace."""
    main(argv, product=True)


def main(argv=None, *, product=False):
    import webbrowser

    import uvicorn

    args = _arguments(argv, product=product)
    host = args.host.strip("[]")
    if not security.is_loopback(host):
        print(f"warning: --host {args.host} makes Studio reachable from other machines. Studio has no "
              "accounts or encryption; use it only on a network you trust.", file=sys.stderr)
    if host not in ("0.0.0.0", "::"):
        _extra_hosts.add(host.lower())
    # A wildcard bind is opened through loopback of the same family (``::`` may be IPv6-only).
    url_host = {"0.0.0.0": "127.0.0.1", "::": "[::1]"}.get(host, f"[{host}]" if ":" in host else host)
    url = f"http://{url_host}:{args.port}{args.path}"
    if not args.no_browser:
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()
    print(f"OpenPhysics Studio at {url} (stop with Ctrl+C)" if product else f"simcase studio at {url}")
    uvicorn.run(app, host=args.host, port=args.port, log_level="warning")


if __name__ == "__main__":
    main()
