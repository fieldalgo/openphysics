# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D moving-conductor run: what ``heat3d_runs`` adds for an ``em.moving_conductor3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). No temperature (``HEAT = False``), no menu. The page shows
the document as its file writes it and edits none of its keys.

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``).
- Bound and estimate (``solve_check``, on the kept mesh, before the solve child starts): Studio solves at most
  ``MAX_EDGES`` edges, the largest size measured within the server's memory (171,022 edges at 5.75 GiB, one thread,
  the direct solve); a larger mesh is refused (``E-MESH-COUNT`` at ``mesh.element_size``), and the words say that
  ``simcase.run`` and the command line have no such bound. Below it the run shows an estimate of its time and memory,
  fitted to five runs on one machine, and asks once when the slow end is above ``CONFIRM_SECONDS``.
- Solving: ``simcase.solve_moving_conductor3d`` in a spawn child that Cancel ends (``child``); the child writes every
  result array, the summary and the warnings, and ``held_from`` reads them back.
- Values, from the summary unchanged: per motion entry (``motions``) its region and kind, its velocity or axis and
  angular velocity, the Lorentz force and torque with their note and its loss; the engine's ``motion`` block; the
  conductor loss, the sources, the flux walls and the regions; the warnings, each with its code, path, the engine's
  text, physmat's English and Korean sentence and its acknowledgement (None, or the document's reason); the mesh.
- Fields per tetrahedron: ``magnetic_flux_density_magnitude`` (|B|, T, the default), ``current_density_magnitude``
  (|J|, A/m^2), ``joule_power_density`` (W/m^3), ``speed`` (|v|, m/s) and ``magnetic_peclet_number`` (1).
- The record (``em-moving-conductor3d-run-v1``) keeps every field per surface triangle, with its range.
"""

from __future__ import annotations

import copy
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from physmat.units import DIAGNOSTIC_CODES

import simcase
from simcase import Document, DocumentError

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "em.moving_conductor3d"
RECORD = "em-moving-conductor3d-run-v1"
HEAT = False
ERROR_PATH = True
#: Studio's bound: the largest mesh measured within the server's memory (171,022 edges, 5.75 GiB peak, 513 s)
MAX_EDGES = 170_000
#: seconds = a (E / 1e5) ** b and peak GiB = a (E / 1e5) ** b, fitted to five runs on one machine (one thread, the
#: direct solve: the sphere at 25,390, 65,599 and 171,022 edges, the plate at 49,421 and 157,717); measured / fit
#: ranged 0.78-1.19 (time) and 0.79-1.17 (memory), so the time is shown as x0.75 to x1.25 and the memory as x1.2
SECONDS_FIT = (126.0, 2.373)
MEMORY_FIT_GIB = (2.71, 1.523)
CONFIRM_SECONDS = 120.0
FIELDS = {"magnetic_flux_density_magnitude": ("tetrahedra", "T", "magnetic_flux_density_magnitude_T"),
          "current_density_magnitude": ("tetrahedra", "A/m^2", "current_density_magnitude_A_per_m2"),
          "joule_power_density": ("tetrahedra", "W/m^3", "joule_power_density_W_per_m3"),
          "speed": ("tetrahedra", "m/s", "speed_m_per_s"),
          "magnetic_peclet_number": ("tetrahedra", "1", "magnetic_peclet_number")}
DEFAULT_FIELD = "magnetic_flux_density_magnitude"
RECORD_FIELDS = tuple(FIELDS)
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: " + ", ".join(FIELDS)
NO_TEMPERATURE = "a moving-conductor run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"
#: the summary entries the values carry unchanged
SUMMARY_KEYS = ("motions", "motion", "conductor_loss", "sources", "flux_walls", "other_boundaries", "accept_peclet",
                "regions", "region_names")
TET_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))

read = w.read
studio_words = w.studio_words


# ----------------------------------------------------------------------------- the bound and the estimate

def edge_count(tets) -> int:
    """The number of distinct edges of a tetrahedral mesh (the unknowns of its lowest-order edge elements)."""
    t = np.asarray(tets, dtype=np.int64)
    if not len(t):
        return 0
    e = np.sort(t[:, np.array(TET_EDGES)].reshape(-1, 2), axis=1)
    n = np.int64(int(t.max()) + 1)
    return int(len(np.unique(e[:, 0] * n + e[:, 1])))


def estimate(edges: int) -> dict:
    """The run's estimate before the solve, from runs measured on one machine (labelled as such)."""
    k = edges / 1e5
    seconds = SECONDS_FIT[0] * k ** SECONDS_FIT[1]
    return {"edges": int(edges), "seconds_low": round(0.75 * seconds, 1), "seconds_high": round(1.25 * seconds, 1),
            "memory_gib": round(1.2 * MEMORY_FIT_GIB[0] * k ** MEMORY_FIT_GIB[1], 2),
            "confirm": 1.25 * seconds > CONFIRM_SECONDS, "note": "estimate from runs measured on one machine"}


def _tets_of(mesh):
    return np.asarray(getattr(getattr(mesh, "mesh", mesh), "tets"))


def solve_check(doc: dict, mesh) -> tuple[str | None, dict | None]:
    """``(refusal words or None, estimate or None)`` on the kept mesh, before the solve child starts."""
    edges = edge_count(_tets_of(mesh))
    if edges > MAX_EDGES:
        return (f"mesh.element_size: the mesh has {edges:,} edges; Studio solves em.moving_conductor3d on at most "
                f"{MAX_EDGES:,} (the largest mesh measured within the server's memory: 171,022 edges at 5.75 GiB). "
                "A larger mesh.element_size fits. The Python API (simcase.run, simcase.solve_moving_conductor3d) and "
                "the command line have no such bound: the document as it is runs there."), None
    return None, estimate(edges)


def check_on_mesh(doc: dict, mesh, refused) -> None:
    """Studio's bound on a kept mesh; nothing is solved."""
    words, _est = solve_check(doc, mesh)
    if words:
        raise refused(400, words, code="E-MESH-COUNT", path="mesh.element_size")


# ----------------------------------------------------------------------------- the child and the held result

def _warning(d) -> dict:
    code = DIAGNOSTIC_CODES.get(d.code, {})
    return {"code": d.code, "path": d.path, "message": d.message, "en": code.get("en"), "ko": code.get("ko"),
            "acknowledged": getattr(d, "acknowledged", None)}


def child(doc: dict, component: str, workdir: str, conn) -> None:
    """The solve child: read the kept mesh back, solve, write every result array, the summary and the warnings."""
    out = Path(workdir)
    try:
        with np.load(out / "mesh.npz", allow_pickle=False) as f:
            arrays = {k: f[k] for k in f.files}
        mesh = simcase.mesh3d_from_arrays(arrays, doc, component)
        conn.send(("step", "solving"))
        result = simcase.solve_with_warnings(simcase.solve_moving_conductor3d, Document.from_dict(copy.deepcopy(doc)), mesh,
                                       verbose=False)
        conn.send(("step", "writing"))
        np.savez(out / "result.npz", **result.arrays())
        (out / "summary.json").write_text(json.dumps(_held_data(result), allow_nan=False), encoding="utf-8")
        conn.send(("done", None))
    except DocumentError as exc:
        words, code, path = w.refusal(exc)
        conn.send(("error", {"message": words, "code": code, "path": path}))
    except ValueError as exc:
        conn.send(("error", {"message": str(exc), "code": None}))
    except Exception as exc:  # the parent logs it; the page gets the fixed message
        conn.send(("error", {"message": None, "detail": f"{type(exc).__name__}: {exc}"}))
    finally:
        conn.close()


@dataclass
class HeldMesh:
    nodes: np.ndarray
    tets: np.ndarray
    regions: np.ndarray
    region_names: list

    @property
    def num_tets(self) -> int:
        return int(len(self.tets))

    @property
    def num_nodes(self) -> int:
        return int(len(self.nodes))


@dataclass
class Held:
    """A finished moving-conductor run on the server: ``simcase.run``'s arrays, its summary and its warnings."""
    mesh: HeldMesh = field(repr=False)
    fields: dict = field(repr=False)
    summary: dict = field(repr=False)
    warnings: list = field(repr=False)

    def arrays(self) -> dict:
        return dict(self.fields)


def _held_data(result) -> dict:
    return {"summary": result.summary(), "warnings": [_warning(d) for d in result.warnings],
            "region_names": list(result.mesh.region_names)}


def held_of(result) -> Held:
    """The held form of a ``simcase.solve_moving_conductor3d`` result in this process (what ``held_from`` reads back
    from the child's files): its arrays, its summary and warnings after the JSON round trip."""
    data = json.loads(json.dumps(_held_data(result), allow_nan=False))
    arrays = result.arrays()
    mesh = HeldMesh(arrays["node_coordinates"], arrays["tetrahedra"], arrays["tetrahedron_regions"],
                    data["region_names"])
    return Held(mesh, arrays, data["summary"], data["warnings"])


def held_from(workdir: str, kept_arrays, doc, component) -> Held:
    out = Path(workdir)
    with np.load(out / "result.npz", allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files}
    data = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    mesh = HeldMesh(arrays["node_coordinates"], arrays["tetrahedra"], arrays["tetrahedron_regions"],
                    data["region_names"])
    return Held(mesh, arrays, data["summary"], data["warnings"])


# ----------------------------------------------------------------------------- the answers

def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.summary
    return {**base, **{k: copy.deepcopy(s[k]) for k in SUMMARY_KEYS},
            "warnings": copy.deepcopy(result.warnings),
            "mesh": {**mesh, "edges": int(s["mesh"]["edges"])}}


def node_values(result, field: str):            # every moving-conductor field lives on the tetrahedra
    raise KeyError(field)


def tet_values(result, field: str) -> np.ndarray:
    a = result.fields
    if field == "magnetic_flux_density_magnitude":
        return w.modulus(a["magnetic_flux_density"])
    if field == "current_density_magnitude":
        return w.modulus(a["current_density"])
    if field == "joule_power_density":
        return np.asarray(a["joule_power_density"], dtype=np.float64)
    if field == "speed":
        return np.linalg.norm(np.asarray(a["velocity"], dtype=np.float64), axis=1)
    if field == "magnetic_peclet_number":
        return np.asarray(a["magnetic_peclet_number"], dtype=np.float64)
    raise KeyError(field)


def probe_values(result, mesh, found) -> dict:
    """The five fields at the probe's tetrahedron, and the Lorentz force density J x B there (N/m^3, the force per
    volume on the conductor; the motion entries' totals are its integrals over each moving body)."""
    k = found.tetrahedron
    out = {name: w.quantity(tet_values(result, name)[k], FIELDS[name][1]) for name in FIELDS}
    a = result.fields
    f = np.cross(np.real(np.asarray(a["current_density"])[k]), np.real(np.asarray(a["magnetic_flux_density"])[k]))
    out["lorentz_force_density"] = {"value": [float(v) for v in f], "unit": "N/m^3"}
    out["lorentz_force_density_magnitude"] = w.quantity(float(np.linalg.norm(f)), "N/m^3")
    return out


def record_ranges(fields: dict) -> dict:
    out = {}
    for name, v in fields.items():
        out.update(w.ranges(name, v, FIELDS[name][1]))
    return out


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
