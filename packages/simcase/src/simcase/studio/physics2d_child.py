# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The child process of a 2D physics run (``physics2d_runs``), without the web stack: a spawned process imports this module
before anything else, once for every run."""
from __future__ import annotations

import base64
import copy
import importlib
import time
import traceback

import numpy as np

from meshine import MeshSizeLimitError
from simcase import DocumentError

from . import run_warnings

TRACEBACK_CHARS = 8000       # the end of a child's traceback the server logs
RECORD_BYTES = 8_000_000


def b64(array, dtype) -> str:
    return base64.b64encode(np.ascontiguousarray(np.asarray(array), dtype=np.dtype(dtype).newbyteorder("<"))
                            .tobytes()).decode("ascii")


#: the shortest time between two progress messages of a run
PROGRESS_SECONDS = 0.25


def progress_sender(conn, end_time, every=PROGRESS_SECONDS, clock=time.monotonic):
    """The ``progress(t, accepted, rejected)`` callback an adapter with ``PROGRESS`` passes to its solve: it sends
    ``("progress", {time, end_time, accepted_steps, rejected_steps})`` on ``conn``, at most once every ``every``
    seconds (the first at once), the same shape as the ``meshed`` message. It reads the numbers only."""
    last = [None]

    def send(t, accepted, rejected=0):
        now = clock()
        if last[0] is not None and now - last[0] < every:
            return
        last[0] = now
        conn.send(("progress", {"time": float(t), "end_time": None if end_time is None else float(end_time),
                                "accepted_steps": int(accepted), "rejected_steps": int(rejected)}))
    return send


def regions_of(result, mesh) -> dict:
    """``{"regions": each drawn triangle's region (uint32, base64), "region_names": [...]}`` when the result names
    them for exactly the triangles the record draws (``result.mesh.triangles`` equal to the record's, the kind's
    ``triangle_regions`` one per triangle); else nothing: the page then takes the mesh's connected parts."""
    try:
        arrays = result.arrays()
        names = list(result.mesh.region_names)
        drawn = np.frombuffer(base64.b64decode(mesh["triangles"]), dtype="<u4").reshape(-1, 3)
        own = np.asarray(result.mesh.triangles)
    except (AttributeError, KeyError, TypeError, ValueError):
        return {}
    regions = arrays.get("triangle_regions") if isinstance(arrays, dict) else None
    if regions is None or own.shape != drawn.shape or not np.array_equal(own, drawn) or len(regions) != len(drawn):
        return {}
    regions = np.asarray(regions, dtype=np.int64)
    if regions.size and (regions.min() < 0 or regions.max() >= len(names)):
        return {}
    return {"regions": base64.b64encode(regions.astype("<u4").tobytes()).decode("ascii"), "region_names": names}


def child(module, doc, conn) -> None:
    """In a spawn child: read, mesh, the bound, solve, the record; one message on ``conn``. ``module`` is the
    adapter's module path (the child imports it; an adapter added to ``ADAPTERS`` at run time is found too)."""
    try:
        start = time.monotonic()
        a = importlib.import_module(module)
        document = a.read(copy.deepcopy(doc))
        meshed = a.mesh(document)
        count = a.triangles(meshed)
        if count > a.MAX_TRIANGLES:
            conn.send(("refused", {"detail": f"the mesh has {count} triangles; Studio's 2D page solves at most "
                                             f"{a.MAX_TRIANGLES} (a larger mesh.element_size, or run the document with "
                                             "simcase)", "code": "E-MESH-COUNT", "path": "mesh.element_size"}))
            return
        if hasattr(a, "bound"):           # an adapter's own bound before the solve (a transient record's size)
            refusal = a.bound(document, meshed)
            if refusal:
                conn.send(("refused", refusal))
                return
        conn.send(("meshed", {"triangles": count}))
        if getattr(a, "PROGRESS", False):     # a run in time that reports its steps: the progress message
            result = a.solve(document, meshed, progress=progress_sender(conn, a.end_time(document)))
        else:
            result = a.solve(document, meshed)
        record = run_warnings.add(a.record(result), run_warnings.of(result, document))
        record["mesh"].update(regions_of(result, record["mesh"]))     # the cut line's sides (additive)
        if hasattr(a, "digests"):        # SHA-256 of the solve's full-precision arrays (the record stores float32)
            record["result_sha256"] = a.digests(result)
        conn.send(("done", {"record": record, "seconds": time.monotonic() - start}))
    except DocumentError as exc:
        body = {"detail": str(exc), "code": getattr(exc, "code", None), "path": getattr(exc, "path", None)}
        extra = getattr(exc, "studio", None)       # an adapter's own words on the refusal (a sweep that stopped)
        if isinstance(extra, dict):
            body.update({k: v for k, v in extra.items() if k not in body})
        conn.send(("refused", body))
    except MeshSizeLimitError as exc:  # the mesher's own cap on points, before the triangle bound is reached
        conn.send(("refused", {"detail": f"meshing stopped at the mesher's limit ({exc}); Studio's 2D page solves at "
                                         f"most {a.MAX_TRIANGLES} triangles: a larger mesh.element_size",
                               "code": "E-MESH-COUNT", "path": "mesh.element_size"}))
    except Exception as exc:          # noqa: BLE001 - Studio's policy: a fixed message, the type kept, the traceback logged
        conn.send(("failed", {"detail": "The run failed unexpectedly; see the server log.", "code": None,
                              "path": None, "type": type(exc).__name__, "message": str(exc)[:500],
                              "traceback": traceback.format_exc()[-TRACEBACK_CHARS:]}))
    finally:
        conn.close()
