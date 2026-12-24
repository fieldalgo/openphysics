# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's parameter-fit page: ``GET /fit``, ``POST /api/fit/check``, ``POST /api/fit/run``, ``GET /api/fit/runs/{id}``,
``GET /api/fit/runs/{id}/record`` and ``POST /api/fit/runs/{id}/cancel``.

The page is a consumer of the public ``simcase.fit``: it adds no fitting arithmetic of its own except the band of the
model curve. It fits ``thermal.steady2d`` and ``mechanics.elasticity2d`` documents with one physics entry.

A request is ``{"doc": document, "spec": fit spec without model and rows, "csv": base64 of the CSV bytes}``, read with
``bodies.read_envelope`` (exact numbers, ``E-JSON``, ``E-KEY-DUPLICATE``). The CSV is ``fit``'s format; before ``fit``
reads it the page refuses, at ``data.csv``, more than ``MAX_CSV_BYTES`` bytes or ``MAX_CSV_ROWS`` rows (``E-DOMAIN``)
and bytes that are not UTF-8 (``E-CONTRACT``; a leading byte order mark is accepted). Then ``fit``'s own checks run,
before any run: a refusal keeps ``fit``'s path and words, and a row refusal adds its CSV line (the fit's
``FitError.line``, blank lines counted).
The page caps ``parameters`` at ``MAX_PARAMETERS``, ``max_evaluations`` at ``MAX_EVALUATIONS`` (when the spec gives
none, ``fit``'s default 100 (n + 1) is written into the spec, at most ``MAX_EVALUATIONS``), ``starts.count`` at
``MAX_STARTS`` and ``max_nodes`` at ``fit``'s 50,000; over a cap is ``E-DOMAIN`` at its spec path.

A run is one ``simcase.fit(spec, model=doc)`` in a **spawn child process**, serially (``workers=None``); Cancel
terminates the child and nothing is kept. The child then draws the curve:

- **Segment view.** For a ``thermal.steady2d`` fit whose rows are entries of one ``results.derived`` probe whose
  points lie on one segment, the x axis is the distance along it: the curve is one extra probe of ``CURVE_POINTS``
  points (followed by the rows' own points) on a copy of the document at the fitted values; the mesh does not change.
- **Rows view** otherwise: the rows by index, the model at the rows.
- **The band** (a linearized confidence band of the model, not a prediction band): with g the derivatives of the curve
  with respect to the free SI parameters, the half-width is q √(g C gᵀ) with ``fit``'s C, q and level. g is taken by
  ``fit``'s scheme and step: n + 1 runs (forward) or 2n + 1 (central) of the curve document, the first the curve
  itself; in the rows view from the runs ``fit`` made of its own Jacobian (no extra run). A parameter at a bound enters
  as fixed and the band is conditional on it (``fit``'s ``conditional_on``). No band is drawn for a fit that did not
  converge, or when a parameter is not determined or not determined within its bounds; ``band_reason`` says which.

Points the reader leaves out are the spec's ``left_out`` ({row, reason}); ``fit`` leaves them out, the CSV text is kept
as sent, and the record's ``fit`` (then ``simcase-fit-v2``) lists them; ``curve.left_out`` places each on the x axis.
A spec with ``curves`` is refused (``E-CONTRACT``): the page fits one document and one CSV.

The record is ``studio-fit-run-v1``: ``{result, run, kind, document, document_sha256, spec, csv_text, csv_sha256, fit,
report, fitted_document, curve, seconds}``. ``fit`` is ``FitResult.as_dict()`` unchanged, ``report`` the text of
``FitResult.report()``, ``fitted_document`` what ``FitResult.save`` writes as ``model.json``; ``spec`` is the spec ``fit`` was given, its ``data.csv`` written as
``"data.csv"``; ``csv_sha256`` is the SHA-256 of the CSV bytes as sent. At most ``RECORD_BYTES``; the last
``MAX_DONE`` finished and ``MAX_FAILED`` failed runs are kept.
"""
from __future__ import annotations

import atexit
import base64
import binascii
import copy
import csv
import hashlib
import io
import json
import math
import multiprocessing
import re
import shutil
import tempfile
import threading
import time
import uuid
from fractions import Fraction
from pathlib import Path

from fastapi import APIRouter, HTTPException, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import FileResponse, JSONResponse

from simcase import DocumentError

from .bodies import RequestRefused, exact_json, read_envelope

router = APIRouter()
STATIC = Path(__file__).parent / "static"
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
# The page loads only its own files: no inline script or style, no other origin.
PAGE_POLICY = ("default-src 'none'; script-src 'self'; style-src 'self'; img-src 'self'; "
               "connect-src 'self'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'")
RECORD = "studio-fit-run-v1"
KINDS = ("thermal.steady2d", "mechanics.elasticity2d")
MAX_PARAMETERS = 4
MAX_CSV_BYTES = 262_144
MAX_CSV_ROWS = 2_000
MAX_EVALUATIONS = 400
MAX_STARTS = 4
MAX_NODES = 50_000
CURVE_POINTS = 101
#: points within this fraction of the segment's length of it are on it
ON_SEGMENT = 1e-9
MAX_DONE, MAX_FAILED = 4, 4
RUN_PREFIX = "fit-"
RECORD_BYTES = 8_000_000
CURVE_PROBE = "fit_curve"
BUSY = "A fit is running; wait for it to finish or cancel it."
UNKNOWN = "No such run (finished runs are kept a short while; run again)."
CANCELLED = "The fit was cancelled; nothing was kept."
_ROW_PATH = re.compile(r"^data(?:\.csv)?\[(\d+)\]")
_DERIVED = re.compile(r"^derived\.([^.\[\]]+)\[(\d+)\]$")


class Refused(Exception):
    def __init__(self, status, message, code=None, path=None, line=None):
        super().__init__(message)
        self.status, self.message, self.code, self.path, self.line = status, message, code, path, line

    def body(self) -> dict:
        out = {"detail": self.message}
        for key in ("code", "path", "line"):
            if getattr(self, key) is not None:
                out[key] = getattr(self, key)
        return out


def plain(value):
    """Request data as ``json.loads`` gives it (a ``Decimal`` as its float)."""
    return json.loads(json.dumps(value, default=float))


def text_of(tree) -> str:
    """Canonical JSON of a document (numbers as the floats ``json.loads`` gives)."""
    return json.dumps(tree, sort_keys=True, separators=(",", ":"), default=float)


def kind_of(doc) -> str | None:
    physics = doc.get("physics") if isinstance(doc, dict) else None
    if not isinstance(physics, dict) or len(physics) != 1:
        return None
    entry = next(iter(physics.values()))
    return entry.get("type") if isinstance(entry, dict) else None


def check_kind(doc) -> str:
    kind = kind_of(doc)
    if kind not in KINDS:
        raise Refused(400, f"The parameter-fit page fits {' and '.join(KINDS)} documents with one physics entry; "
                           f"this document's type is {kind!r}.", code="E-CONTRACT", path="physics")
    return kind


def _fit_refusal(exc: DocumentError) -> Refused:
    path = getattr(exc, "spec_path", None) or getattr(exc, "path", None)
    line = getattr(exc, "line", None)                  # the row's real line, as the fit read the file
    found = _ROW_PATH.match(path or "")
    if line is None and found:
        line = int(found.group(1)) + 2
    return Refused(400, str(exc), code=getattr(exc, "code", None) or "E-CONTRACT", path=path, line=line)


# ----------------------------------------------------------------------------- the CSV and the spec

def read_csv(encoded) -> tuple[str, bytes]:
    """(text, bytes) of the request's CSV, or the page's refusal at ``data.csv``."""
    if not isinstance(encoded, str):
        raise Refused(400, "data.csv: the CSV is sent as base64 text", code="E-CONTRACT", path="data.csv")
    try:
        raw = base64.b64decode(encoded.encode("ascii"), validate=True)
    except (binascii.Error, UnicodeEncodeError, ValueError):
        raise Refused(400, "data.csv: the CSV is sent as base64 text", code="E-CONTRACT", path="data.csv") from None
    if len(raw) > MAX_CSV_BYTES:
        raise Refused(400, f"data.csv: the CSV has {len(raw)} bytes; the page reads at most {MAX_CSV_BYTES}",
                      code="E-DOMAIN", path="data.csv")
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise Refused(400, f"data.csv: 'data.csv' is not UTF-8 text (byte {exc.start}: "
                           f"{raw[exc.start:exc.start + 1]!r}); save the CSV file as UTF-8",
                      code="E-CONTRACT", path="data.csv") from None
    try:
        rows = sum(1 for _ in csv.DictReader(io.StringIO(text, newline="")))
    except csv.Error as exc:
        raise Refused(400, f"data.csv: the CSV cannot be read: {exc}", code="E-CONTRACT", path="data.csv") from None
    if rows > MAX_CSV_ROWS:
        raise Refused(400, f"data.csv: the CSV has {rows} data rows; the page reads at most {MAX_CSV_ROWS}",
                      code="E-DOMAIN", path="data.csv")
    return text, raw


def page_spec(spec) -> dict:
    """The spec ``fit`` is given (its ``data`` without the file), after the page's own caps."""
    if not isinstance(spec, dict):
        raise Refused(400, "spec: the fit spec is an object", code="E-CONTRACT", path="spec")
    spec = copy.deepcopy(spec)
    if "model" in spec:
        raise Refused(400, "model: the page's document is the model; the spec names none", code="E-CONTRACT",
                      path="model")
    if "workers" in spec:
        raise Refused(400, "workers: the page runs a fit serially, one fit at a time", code="E-CONTRACT",
                      path="workers")
    if "curves" in spec:
        raise Refused(400, "curves: the page fits one document and one CSV; fit several curves with simcase.fit",
                      code="E-CONTRACT", path="curves")
    data = spec.get("data", {})
    if not isinstance(data, dict) or set(data) - {"result"}:
        raise Refused(400, "data: the page reads the rows from the CSV; data holds at most \"result\" (a summary "
                           "list whose entries the rows are)", code="E-CONTRACT", path="data")
    parameters = spec.get("parameters")
    if isinstance(parameters, list) and len(parameters) > MAX_PARAMETERS:
        raise Refused(400, f"parameters: {len(parameters)} parameters; the page fits at most {MAX_PARAMETERS}",
                      code="E-DOMAIN", path="parameters")
    budget = spec.get("max_evaluations")
    if budget is None and isinstance(parameters, list):
        spec["max_evaluations"] = min(100 * (len(parameters) + 1), MAX_EVALUATIONS)
    elif isinstance(budget, int) and not isinstance(budget, bool) and budget > MAX_EVALUATIONS:
        raise Refused(400, f"max_evaluations: {budget} runs; the page allows at most {MAX_EVALUATIONS}",
                      code="E-DOMAIN", path="max_evaluations")
    starts = spec.get("starts")
    count = starts.get("count") if isinstance(starts, dict) else None
    if isinstance(count, int) and not isinstance(count, bool) and count > MAX_STARTS:
        raise Refused(400, f"starts.count: {count} starts; the page allows at most {MAX_STARTS}", code="E-DOMAIN",
                      path="starts.count")
    if "strict" in spec and not isinstance(spec["strict"], bool):
        raise Refused(400, "strict: true or false (finish the fit, then refuse a warning nobody acknowledged)",
                      code="E-CONTRACT", path="strict")
    if "max_nodes" in spec:
        nodes = spec["max_nodes"]
        if nodes is None or (isinstance(nodes, int) and not isinstance(nodes, bool) and nodes > MAX_NODES):
            raise Refused(400, f"max_nodes: the page meshes each run under at most {MAX_NODES} nodes",
                          code="E-DOMAIN", path="max_nodes")
    return spec


def page_strict(spec: dict) -> tuple[dict, bool]:
    """The spec ``fit`` is given, without the page's ``strict``, and that flag (``fit``'s ``strict`` argument)."""
    out = copy.deepcopy(spec)
    return out, out.pop("strict", False) is True


def with_file(spec: dict, path) -> dict:
    out = copy.deepcopy(spec)
    out["data"] = {"csv": str(path), **({"result": spec["data"]["result"]} if "result" in spec.get("data", {})
                                        else {})}
    return out


def pre_check(doc: dict, spec: dict, csv_text: str) -> dict:
    """``fit``'s own checks of the spec and the rows, without a run; ``{rows, parameters}`` or ``Refused``."""
    from simcase import fit_check
    folder = Path(tempfile.mkdtemp(prefix="studio-fit-check-"))
    try:
        (folder / "data.csv").write_text(csv_text, encoding="utf-8", newline="")
        full = with_file(page_strict(spec)[0], folder / "data.csv")
        try:
            checked = fit_check(full, doc)
        except DocumentError as exc:
            raise _fit_refusal(exc) from None
        return {"rows": checked["rows"], "parameters": [{"name": p.name, "unit": p.unit, "si_unit": si_unit(p.quantity)}
                                                        for p in checked["parameters"]]}
    finally:
        shutil.rmtree(folder, ignore_errors=True)


def si_unit(quantity) -> str:
    from physmat import units
    try:
        return units.quantity(quantity).unit
    except Exception:              # noqa: BLE001 - a quantity without a table entry has no SI unit to show
        return ""


# ----------------------------------------------------------------------------- the leaves the page lists

def _candidates(tree: dict) -> list[str]:
    out = []

    def walk(node, path, depth):
        if isinstance(node, bool):
            return
        if isinstance(node, (str, int, float)):
            out.append(path)
        elif isinstance(node, dict) and depth < 4:
            for key, value in node.items():
                if key in ("type", "name", "material", "length_unit", "plane", "version", "dimension"):
                    continue
                walk(value, f"{path}.{key}", depth + 1)
    for name, entry in (tree.get("physics") or {}).items():
        walk(entry, f"physics.{name}", 1)
    for name, entry in (tree.get("materials") or {}).items():
        walk(entry, f"materials.{name}", 1)
    geometry = tree.get("geometry")
    if isinstance(geometry, dict):
        walk(geometry, "geometry", 0)
    return out


def leaves(tree: dict) -> list[dict]:
    """Each listed leaf, with ``fit``'s verdict on it as a parameter path (its own check, no run)."""
    from simcase import FitError, fit_parameter
    out = []
    for path in _candidates(tree):
        verdict = fit_parameter(tree, path)
        if verdict is None:
            continue
        entry = {"path": path, "value": verdict["value"], "accepted": True, "refusal": None, "quantity": None,
                 "si_unit": None}
        exc = verdict["refusal"]
        if isinstance(exc, FitError):
            entry["accepted"] = False
            entry["refusal"] = {"code": exc.code, "path": exc.spec_path, "detail": str(exc)}
        elif exc is not None:
            entry["accepted"] = False
            entry["refusal"] = {"code": getattr(exc, "code", None), "path": "parameters[0].path", "detail": str(exc)}
        elif verdict["quantity"]:
            entry["quantity"], entry["si_unit"] = verdict["quantity"], si_unit(verdict["quantity"])
        out.append(entry)
    return out


# ----------------------------------------------------------------------------- the child

def _length_si(value, length_unit) -> float:
    from physmat import units
    text = value if isinstance(value, str) else f"{value!r} {length_unit or 'm'}"
    read = units.convert(text, "length")
    if not read.ok:
        raise ValueError(f"{text!r} is not a length")
    return float(read.value)


def segment_of(doc: dict, rows: list[dict]):
    """``{probe, field, a, direction, along, length_unit, scale, points}`` of a probe list on one segment, else None."""
    if kind_of(doc) != "thermal.steady2d" or not rows:
        return None
    found = [_DERIVED.match(r["result"]) for r in rows]
    if not all(found) or len({m.group(1) for m in found}) != 1:
        return None
    name = found[0].group(1)
    probes = [d for d in ((doc.get("results") or {}).get("derived") or [])
              if isinstance(d, dict) and d.get("name") == name and d.get("type") == "probe"]
    if len(probes) != 1 or not isinstance(probes[0].get("points"), list):
        return None
    probe = probes[0]
    geometry = doc.get("geometry") if isinstance(doc.get("geometry"), dict) else {}
    length_unit = geometry.get("length_unit") if isinstance(geometry.get("length_unit"), str) else "m"
    try:
        texts = [probe["points"][int(m.group(2))] for m in found]
        xy = [(_length_si(p[0], length_unit), _length_si(p[1], length_unit)) for p in texts]
        scale = _length_si(f"1 {length_unit}", length_unit)
    except (IndexError, TypeError, ValueError):
        return None
    best, pair = 0.0, None
    for i in range(len(xy)):
        for j in range(i + 1, len(xy)):
            d = math.hypot(xy[j][0] - xy[i][0], xy[j][1] - xy[i][1])
            if d > best:
                best, pair = d, (i, j)
    if pair is None or best == 0.0:
        return None
    a = xy[pair[0]]
    ux, uy = (xy[pair[1]][0] - a[0]) / best, (xy[pair[1]][1] - a[1]) / best
    for x, y in xy:
        if abs(-(x - a[0]) * uy + (y - a[1]) * ux) > ON_SEGMENT * best:
            return None
    along = [(x - a[0]) * ux + (y - a[1]) * uy for x, y in xy]
    return {"probe": name, "field": probe.get("field"), "a": a, "direction": (ux, uy), "along": along,
            "length_unit": length_unit, "scale": scale, "points": texts}


def _optimum(result, parameters):
    """The scaled point of the fit's values: the first run of the history that holds them exactly."""
    want = {p["name"]: p["value_si"] for p in result.parameters}
    for h in result.history:
        if h["values"] == want and h["status"] == "ok":
            return [float(u) for u in h["scaled"]]
    return [p.scaled(Fraction(want[p.name])) for p in parameters]


def _band_reason(result) -> str | None:
    if result.status != "converged":
        return "not_converged"
    names = [p["name"] for p in result.parameters
             if "not determined" in p["flags"] or "not determined within the bounds" in p["flags"]]
    if names or result.not_determined:
        return "not_determined"
    return None


def curve_of(doc, spec, result, recorded, run_point) -> dict | None:
    """The curve, the rows' x and the band of a fit with values (``None`` for a fit without)."""
    import numpy as np
    from simcase import fit_check, fit_difference_points, fit_read, sweep_point
    if result.status == "run_failed" or any(p["value_si"] is None for p in result.parameters):
        return None
    parameters = fit_check(spec, doc)["parameters"]
    names = [p.name for p in parameters]
    x0 = np.array(_optimum(result, parameters))
    rows = result.residuals
    segment = segment_of(doc, rows)
    entries = {p["name"]: p for p in result.parameters}
    free = [j for j, p in enumerate(parameters) if entries[p.name]["at_bound"] is None]
    reason = _band_reason(result)
    jac = result.jacobian

    def point(base, x):
        out = base
        for p, u in zip(parameters, x):
            out = sweep_point(out, p.path, p.text(p.si(float(u))), check=False)
        return out

    curve_runs = 0
    if segment is not None:
        base = copy.deepcopy(doc)
        derived = base.setdefault("results", {}).setdefault("derived", [])
        taken = {d.get("name") for d in derived if isinstance(d, dict)}
        name = CURVE_PROBE
        while name in taken:
            name += "_"
        lo, hi = min(segment["along"]), max(segment["along"])
        (ax, ay), (ux, uy) = segment["a"], segment["direction"]
        along = [lo + (hi - lo) * k / (CURVE_POINTS - 1) for k in range(CURVE_POINTS)]
        points = [[f"{ax + s * ux!r} m", f"{ay + s * uy!r} m"] for s in along]
        derived.append({"name": name, "type": "probe", "field": segment["field"] or "temperature",
                        "points": points + [list(p) for p in segment["points"]]})

        def values(x):
            nonlocal curve_runs
            curve_runs += 1
            summary = run_point(point(base, x))
            got = summary["derived"][name]
            return np.array(got["value"] if isinstance(got, dict) else got, dtype=float)
        f0 = values(x0)
        model, at_rows = f0[:CURVE_POINTS], f0[CURVE_POINTS:]
        x = {"label": "distance along the probe line", "unit": segment["length_unit"],
             "values": [s / segment["scale"] for s in along],
             "line": {"start_m": [ax, ay], "direction": [ux, uy]}}
        rows_x = [s / segment["scale"] for s in segment["along"]]
    else:
        def values(x):
            nonlocal curve_runs
            summary = recorded.get(text_of(point(doc, x)))
            if summary is None:
                curve_runs += 1
                summary = run_point(point(doc, x))
            return np.array([fit_read(summary, r["result"])[0] for r in rows])
        model = np.array([r["model"] for r in rows])
        at_rows = None
        f0 = model
        x = {"label": "row", "unit": None, "values": list(range(len(rows)))}
        rows_x = list(range(len(rows)))
    band = None
    if reason is None and free:
        pts, _combine, one_sided = fit_difference_points(x0, jac["step"], jac["scheme"])
        columns = []
        if jac["scheme"] == "forward":
            for j in free:
                columns.append((values(pts[j]) - f0) / (pts[j][j] - x0[j]))
        else:
            for j in free:
                lo_pt, hi_pt = pts[2 * j], pts[2 * j + 1]
                f1, f2 = values(lo_pt), values(hi_pt)
                if one_sided[j]:
                    columns.append((-3.0 * f0 + 4 * f1 - f2) / (hi_pt[j] - x0[j]))
                else:
                    columns.append((f2 - f1) / (hi_pt[j] - lo_pt[j]))
        ranges = np.array([parameters[j].range for j in free])
        g = np.column_stack(columns) / ranges                     # d curve / d theta (SI), free parameters
        cov = np.array([[result.covariance[a][b] for b in free] for a in free], dtype=float)
        var = np.einsum("ij,jk,ik->i", g, cov, g)
        half = result.quantile * np.sqrt(np.maximum(var, 0.0))
        band = {"half_width": [float(v) for v in half[:len(model)]],
                "level": result.level, "quantile": result.quantile, "conditional_on": list(result.conditional_on),
                "free": [names[j] for j in free], "scheme": jac["scheme"], "step": jac["step"]}
    elif reason is None and not free:
        reason = "no_free_parameter"
    unit = rows[0]["unit"] if rows else "1"
    left = getattr(result, "left_out", None) or []
    left_x = None
    if left:
        order = _csv_order(spec)
        if segment is not None:
            left_x = [_along(doc, segment, e) for e in left]
        else:
            if all(r["name"] in order for r in rows) and all(e["name"] in order for e in left):
                rows_x = [order[r["name"]] for r in rows]          # the CSV's own row numbers, gaps where left out
                left_x = [order[e["name"]] for e in left]
                x = dict(x, values=list(rows_x))
    out = {"view": "segment" if segment is not None else "rows", "x": x, "rows_x": rows_x,
            "model": {"unit": unit, "values": [float(v) for v in model]},
            "at_rows": None if at_rows is None else [float(v) for v in at_rows],
            "status": result.status, "band": band, "band_reason": reason,
            "band_withheld": [p["name"] for p in result.parameters
                              if "not determined" in p["flags"] or "not determined within the bounds" in p["flags"]],
            "si_units": {p.name: si_unit(p.quantity) for p in parameters}, "runs": curve_runs}
    if left_x is not None:
        out["left_out"] = [{"name": e["name"], "x": v} for e, v in zip(left, left_x)]
    return out


def _csv_order(spec) -> dict:
    """{row name: its index among the CSV's rows}, the rows left out included."""
    path = (spec.get("data") or {}).get("csv")
    try:
        with open(path, newline="", encoding="utf-8-sig") as f:
            return {row.get("name"): i for i, row in enumerate(csv.DictReader(f))}
    except (OSError, TypeError):
        return {}


def _along(doc, segment, entry):
    """A left-out row's distance along the segment (in the length unit), or None off the segment's probe."""
    m = _DERIVED.match(entry.get("result") or "")
    if m is None or m.group(1) != segment["probe"]:
        return None
    probes = [d for d in ((doc.get("results") or {}).get("derived") or [])
              if isinstance(d, dict) and d.get("name") == segment["probe"]]
    try:
        p = probes[0]["points"][int(m.group(2))]
        x, y = (_length_si(p[0], segment["length_unit"]), _length_si(p[1], segment["length_unit"]))
    except (IndexError, TypeError, ValueError):
        return None
    (ax, ay), (ux, uy) = segment["a"], segment["direction"]
    return ((x - ax) * ux + (y - ay) * uy) / segment["scale"]


def child(doc, spec, csv_text, conn, folder) -> None:
    """In a spawn child: the fit, the fitted document, the curve; ``progress`` messages, then one result. ``folder``
    is the parent's: it creates it before the child starts and deletes it when the child has ended, a Cancel
    included, so a terminated child leaves nothing behind."""
    folder = Path(folder)
    try:
        start = time.monotonic()
        from simcase import fit, run_points
        (folder / "data.csv").write_text(csv_text, encoding="utf-8", newline="")
        bare, strict = page_strict(spec)
        full = with_file(bare, folder / "data.csv")
        recorded, count = {}, [0]

        def ran(point, summary):
            if summary is not None:
                recorded[text_of(point)] = summary
            count[0] += 1
            conn.send(("progress", {"runs": count[0]}))

        def recording(point, nodes):
            entry = run_points([point], max_nodes=nodes)[0]
            ran(point, entry.get("summary"))
            if entry["status"] != "ok":
                raise RuntimeError(entry["error"])
            return entry["summary"]
        strict_refusal = None
        try:
            result = fit(full, model=doc, on_run=ran, strict=strict)
        except DocumentError as exc:
            # a strict fit finished and then refused: the result is kept and the refusal shown beside it
            if getattr(exc, "code", None) != "E-FIT-STRICT" or getattr(exc, "result", None) is None:
                raise
            result, strict_refusal = exc.result, _fit_refusal(exc).body()
        fitted = None
        if result.document is not None:
            result.save(folder / "out")
            fitted = json.loads((folder / "out" / "model.json").read_text(encoding="utf-8"))
        nodes = spec.get("max_nodes", MAX_NODES)
        curve = curve_of(doc, full, result, recorded, lambda p: recording(p, nodes))
        conn.send(("done", {"fit": result.as_dict(), "report": result.report(), "fitted_document": fitted, "curve": curve,
                            "seconds": time.monotonic() - start, "strict_refusal": strict_refusal}))
    except DocumentError as exc:
        conn.send(("refused", _fit_refusal(exc).body()))
    except Exception as exc:          # noqa: BLE001 - Studio's policy: a fixed message, the type kept
        conn.send(("failed", {"detail": "The fit failed unexpectedly; see the server log.", "type": type(exc).__name__,
                              "message": str(exc)[:500]}))
    finally:
        conn.close()


# ----------------------------------------------------------------------------- runs

class Run:
    def __init__(self, run_id, doc, spec, csv_text, csv_sha256):
        self.id, self.doc, self.spec, self.csv_text, self.csv_sha256 = run_id, doc, spec, csv_text, csv_sha256
        self.status, self.error, self.record, self.process = "running", None, None, None
        self.folder = None                    # the child's working folder, owned and deleted by the parent
        self.started, self.seconds, self.runs = time.monotonic(), None, 0


class FitRuns:
    """The fits of one server: at most one running (in a child process), a few finished."""

    def __init__(self):
        self.lock = threading.Lock()
        self.runs: dict[str, Run] = {}
        self.context = multiprocessing.get_context("spawn")

    def start(self, doc, spec, encoded) -> dict:
        doc, spec = plain(doc), plain(spec)
        check_kind(doc)
        spec = page_spec(spec)
        csv_text, raw = read_csv(encoded)
        pre_check(doc, spec, csv_text)
        run_id = RUN_PREFIX + uuid.uuid4().hex[:12]
        with self.lock:
            if any(r.status == "running" for r in self.runs.values()):
                raise Refused(429, BUSY)
            run = Run(run_id, doc, spec, csv_text, hashlib.sha256(raw).hexdigest())
            self._prune()
            self.runs[run_id] = run
            parent, child_end = self.context.Pipe(duplex=False)
            run.folder = tempfile.mkdtemp(prefix="studio-fit-")
            run.process = self.context.Process(target=child, args=(doc, spec, csv_text, child_end, run.folder),
                                               daemon=True)
            try:
                run.process.start()
            except BaseException:
                shutil.rmtree(run.folder, ignore_errors=True)
                raise
            child_end.close()
        threading.Thread(target=self._wait, args=(run, parent), daemon=True).start()
        return {"run": run_id, "status": "running"}

    def _prune(self) -> None:
        for wanted, limit in ((lambda r: r.status == "done", MAX_DONE),
                              (lambda r: r.status not in ("running", "done"), MAX_FAILED)):
            finished = [k for k, r in self.runs.items() if wanted(r)]
            for k in finished[:-limit] if len(finished) > limit else []:
                del self.runs[k]

    def _wait(self, run: Run, conn) -> None:
        try:
            while True:
                try:
                    kind, body = conn.recv()
                except (EOFError, OSError):
                    with self.lock:
                        if run.status == "running":
                            run.status, run.error = "failed", {"detail": "The fit's process ended without a result."}
                    return
                if kind == "progress":
                    with self.lock:
                        run.runs = body["runs"]
                    continue
                with self.lock:
                    if run.status != "running":          # cancelled meanwhile: nothing is kept
                        return
                    if kind == "done":
                        record = self._record(run, body)
                        if record is not None:
                            run.record, run.status, run.seconds = record, "done", body["seconds"]
                    else:
                        run.status, run.error = "failed", body
                return
        finally:
            conn.close()
            if run.process is not None:
                run.process.join(timeout=5)
                if run.process.is_alive():
                    run.process.kill()
                    run.process.join(timeout=5)
            if run.folder is not None:
                shutil.rmtree(run.folder, ignore_errors=True)

    def _record(self, run, body):
        spec = with_file(run.spec, "data.csv")
        out = {"result": RECORD, "run": run.id, "kind": kind_of(run.doc), "document": run.doc,
               "document_sha256": hashlib.sha256(text_of(run.doc).encode("utf-8")).hexdigest(), "spec": spec,
               "csv_text": run.csv_text, "csv_sha256": run.csv_sha256, "fit": body["fit"], "report": body["report"],
               "fitted_document": body["fitted_document"], "curve": body["curve"], "seconds": body["seconds"]}
        if body.get("strict_refusal") is not None:      # strict finished the fit, then refused (fit amendment 6)
            out["strict_refusal"] = body["strict_refusal"]
        size = len(text_of(out))
        if size > RECORD_BYTES:
            run.status, run.error = "failed", {"detail": f"the record has {size} bytes; Studio keeps at most "
                                                         f"{RECORD_BYTES}", "code": "E-DOMAIN", "path": "max_evaluations"}
            return None
        return out

    def cancel(self, run_id) -> dict:
        run = self.get(run_id)
        with self.lock:
            if run.status != "running":
                return {"run": run.id, "status": run.status}
            run.status, run.error = "cancelled", {"detail": CANCELLED}
            process = run.process
        if process is not None and process.is_alive():
            process.terminate()
            process.join(timeout=2)
            if process.is_alive():
                process.kill()
                process.join(timeout=2)
        return {"run": run.id, "status": "cancelled", "alive": bool(process is not None and process.is_alive())}

    def shutdown(self) -> None:
        """End every running fit and delete its folder (the server is exiting: the thread that would delete the
        folder after the child's answer may not run again)."""
        with self.lock:
            every = list(self.runs.values())
        for run in every:
            if run.status == "running":
                self.cancel(run.id)
            if run.folder is not None:                  # also one whose waiting thread had not finished
                shutil.rmtree(run.folder, ignore_errors=True)

    def running(self) -> dict:
        """The running fit, for a page that was reloaded during it: ``{run, status, runs, document, spec, csv_text}``,
        or ``{"run": None}``."""
        with self.lock:
            run = next((r for r in self.runs.values() if r.status == "running"), None)
            if run is None:
                return {"run": None}
            return {"run": run.id, "status": run.status, "runs": run.runs, "document": run.doc, "spec": run.spec,
                    "csv_text": run.csv_text}

    def get(self, run_id) -> Run:
        with self.lock:
            run = self.runs.get(run_id)
        if run is None:
            raise Refused(404, UNKNOWN)
        return run

    def status(self, run_id) -> dict:
        run = self.get(run_id)
        out = {"run": run.id, "status": run.status, "runs": run.runs}
        if run.error:
            out["error"] = run.error
        if run.status == "done":
            out["seconds"] = run.seconds
        return out

    def record(self, run_id) -> dict:
        run = self.get(run_id)
        if run.status != "done":
            raise Refused(409, f"run {run_id} is {run.status}; its record exists once it is done")
        return run.record


runs = FitRuns()
atexit.register(runs.shutdown)          # a server that exits mid-fit: end the child and delete its folder


def _refusal(exc: Refused):
    return JSONResponse(exc.body(), status_code=exc.status, headers=NO_STORE)


def _found(found):
    return "; ".join(f"{d.path or '<document>'}: {d.message} ({d.code})" for d in found)


def check(tree: dict) -> dict:
    doc = plain(tree["doc"])
    kind = check_kind(doc)
    out = {"ok": True, "kind": kind, "leaves": leaves(doc), "limits": {
        "parameters": MAX_PARAMETERS, "csv_bytes": MAX_CSV_BYTES, "csv_rows": MAX_CSV_ROWS,
        "max_evaluations": MAX_EVALUATIONS, "starts": MAX_STARTS, "max_nodes": MAX_NODES}}
    if "spec" in tree and "csv" in tree:
        spec = page_spec(plain(tree["spec"]))
        csv_text, _raw = read_csv(tree["csv"])
        out.update(pre_check(doc, spec, csv_text))
        out["spec"] = spec
    return out


@router.get("/fit")
@router.get("/fit/")
def fit_index():
    return FileResponse(STATIC / "fit.html", headers={**NO_STORE, "Content-Security-Policy": PAGE_POLICY})


@router.get("/fit-assets/{filename}")
def fit_asset(filename: str):
    assets = {path.name: path for path in STATIC.glob("fit-*.mjs")}
    assets["fit.css"] = STATIC / "fit.css"
    assets["fit-examples.json"] = STATIC / "fit-examples.json"
    path = assets.get(filename)
    if path is None:
        raise HTTPException(404, "Unknown fit page asset")
    mime = {".css": "text/css", ".json": "application/json"}.get(path.suffix, "text/javascript")
    return FileResponse(path, media_type=mime, headers=NO_STORE)


@router.post("/api/fit/check")
async def fit_check(request: Request):
    """The leaves of a document and, with a spec and a CSV, ``fit``'s checks without a run: ``{ok, ...}`` or the
    refusal ``{ok: false, detail, code, path, line}``."""
    try:
        tree, found = read_envelope(await request.body(), optional=("spec", "csv"))
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"ok": False, "detail": _found(found)}, headers=NO_STORE)
    try:
        return exact_json(await run_in_threadpool(check, tree))
    except Refused as exc:
        return JSONResponse({"ok": False, **exc.body()}, headers=NO_STORE)


@router.post("/api/fit/run")
async def fit_run(request: Request):
    try:
        tree, found = read_envelope(await request.body(), optional=("spec", "csv"))
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"detail": _found(found)}, status_code=400, headers=NO_STORE)
    try:
        return JSONResponse(await run_in_threadpool(runs.start, tree["doc"], tree.get("spec"), tree.get("csv")),
                            headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/fit/running")
def fit_running():
    return exact_json(runs.running())


@router.get("/api/fit/runs/{run_id}")
def fit_status(run_id: str):
    try:
        return JSONResponse(runs.status(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/fit/runs/{run_id}/record")
def fit_record(run_id: str):
    try:
        return exact_json(runs.record(run_id))
    except Refused as exc:
        return _refusal(exc)


@router.post("/api/fit/runs/{run_id}/cancel")
def fit_cancel(run_id: str):
    try:
        return JSONResponse(runs.cancel(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
