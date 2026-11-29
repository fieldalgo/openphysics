# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D steady Joule run (J1): what ``heat3d_runs`` adds for a ``joule.steady3d`` document.

- Reading (``read``): the engine's reader, in its own words (the one error diagnostic's message, so
  "Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes a small
  positive value)." reads as
  written), with the refusal's path for the page's tree mark.
- Solving: ``simcase.solve_joule3d`` on a server thread, as steady heat solves; Cancel discards the
  result. A mesh-time refusal names keys ("z0 and left share nodes; …"); Studio says it with the tree's
  labels (``studio_words``): a fixed potential of 0 V is "Ground n", any other "Fixed potential n",
  numbered in document order within each group.
- Values (``values``): the engine's balance keys unchanged (``summary()["balance"]``), then the steady
  heat keys the 3D heat run writes (F3), computed as it computes them.
- Fields: ``temperature`` and ``electric_potential`` per node (P1), ``current_density_magnitude`` and
  ``joule_power_density`` per tetrahedron (constant in each). A surface triangle takes the value of its
  tetrahedron on the side whose region colours it (``triangle_tetrahedra``). The record keeps the
  approved surface fields only: ``temperature``, ``electric_potential`` and ``current_density_magnitude``;
  the Joule heat density is answered by a run the server holds.
"""

from __future__ import annotations

import copy
import json
import re

import numpy as np

from simcase import Document, DocumentError, quantities, reader

PHYSICS = "joule.steady3d"
#: field -> (where it lives, unit, CSV column)
FIELDS = {"temperature": ("nodes", "K", "temperature_K"),
          "electric_potential": ("nodes", "V", "electric_potential_V"),
          "current_density_magnitude": ("triangles", "A/m^2", "current_density_magnitude_A_per_m2"),
          "joule_power_density": ("triangles", "W/m^3", "joule_power_density_W_per_m3")}
#: the surface fields a joule-steady3d-run-v1 record keeps beside the temperature (the approved format)
RECORD_FIELDS = ("electric_potential", "current_density_magnitude")
HEAT_ONLY = "field: a heat run has temperature only"
UNKNOWN_FIELD = "field: temperature, electric_potential, current_density_magnitude or joule_power_density"
_SHARED = re.compile(r"^(.+) and (.+) share nodes; choose faces that do not touch\.$")
#: the path the engine puts before a mesh-time refusal ("physics.joule.prescribed_electric_potential: ...")
_PATH = re.compile(r"^physics\.[^\s:]+: (.+)$", re.S)


def read(doc: dict, refused) -> None:
    """Read a ``joule.steady3d`` document as Run does: the engine's reader, its words and path."""
    try:
        Document.from_dict(copy.deepcopy(doc))
    except DocumentError as exc:
        errors = [d for d in getattr(exc, "diagnostics", None) or [] if getattr(d, "severity", None) == "error"]
        words = errors[0].message if len(errors) == 1 else str(exc)
        path = errors[0].path if len(errors) == 1 else getattr(exc, "path", None)
        raise refused(400, words, code=getattr(exc, "code", None), path=path) from exc


def terminal_labels(doc: dict) -> dict:
    """``{key: "Ground n" | "Fixed potential n"}`` of the document's fixed potentials, in document order."""
    (p,) = [p for p in doc["physics"].values() if isinstance(p, dict)]
    out, counts = {}, {"Ground": 0, "Fixed potential": 0}
    for key, value in (p.get("prescribed_electric_potential") or {}).items():
        try:
            group = "Ground" if quantities.q(value, "prescribed_electric_potential") == 0.0 else "Fixed potential"
        except Exception:
            group = "Fixed potential"
        counts[group] += 1
        out[key] = f"{group} {counts[group]}"
    return out


def studio_words(doc: dict, message: str) -> str:
    """The engine's mesh-time refusal with the tree's labels for its keys, without the document path the
    engine puts first (the tree marks where); words with no keys keep the engine's, from a capital."""
    at = _PATH.fullmatch(message)
    message = at.group(1) if at else message
    if _SHARED.fullmatch(message):
        labels = terminal_labels(doc)
        for a in labels:
            for b in labels:
                if a != b and message == f"{a} and {b} share nodes; choose faces that do not touch.":
                    return f"{labels[a]} and {labels[b]} share nodes; choose faces that do not touch."
    return message[:1].upper() + message[1:] if at else message


def balance_values(result) -> dict:
    """The engine's balance block (``summary()["balance"]``: value objects with units), as JSON values."""
    return json.loads(reader.dumps(result.summary()["balance"], ensure_ascii=True, allow_nan=False))


def node_values(result, field: str) -> np.ndarray:
    return np.asarray(result.temperature if field == "temperature" else result.electric_potential, dtype=np.float64)


def tet_values(result, field: str) -> np.ndarray:
    if field == "current_density_magnitude":
        return np.linalg.norm(np.asarray(result.current_density, dtype=np.float64), axis=1)
    return np.asarray(result.joule_power_density, dtype=np.float64)


def triangle_tetrahedra(mesh, kept) -> np.ndarray:
    """The tetrahedron of each kept surface triangle: the one holding the triangle as a face, and at an
    interface the one in the region that colours the triangle (the kept ``surface_regions``)."""
    tets = np.asarray(mesh.tets, dtype=np.int64)
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    tris = used[np.asarray(kept.surface["surface_triangles"], dtype=np.int64)]
    n = np.int64(int(np.asarray(mesh.nodes).shape[0]) + 1)

    def key(faces):
        f = np.sort(faces, axis=1)
        return (f[:, 0] * n + f[:, 1]) * n + f[:, 2]
    faces = tets[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3)
    face_keys, owner = key(faces), np.repeat(np.arange(len(tets)), 4)
    order = np.argsort(face_keys, kind="stable")
    face_keys, owner = face_keys[order], owner[order]
    want = key(tris)
    lo, hi = np.searchsorted(face_keys, want, "left"), np.searchsorted(face_keys, want, "right")
    names = list(kept.answer["region_names"])
    mesh_names = list(mesh.region_names)
    regions = np.asarray(mesh.regions, dtype=np.int64)
    colour = np.asarray(kept.surface["surface_regions"], dtype=np.int64)
    out = np.empty(len(tris), dtype=np.int64)
    for i in range(len(tris)):
        candidates = owner[lo[i]:hi[i]]
        if not len(candidates):
            raise ValueError(f"internal: surface triangle {i} lies on no tetrahedron face")
        out[i] = candidates[0]
        if len(candidates) > 1 and colour[i] >= 0:
            want_name = names[colour[i]]
            for t in candidates:
                if mesh_names[regions[t]] == want_name:
                    out[i] = t
                    break
    return out


def surface_fields(result, kept, tri_tets) -> dict:
    """The record's extra surface fields: V at the surface nodes and |J| per surface triangle (float32)."""
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    return {"electric_potential": node_values(result, "electric_potential")[used],
            "current_density_magnitude": tet_values(result, "current_density_magnitude")[tri_tets]}


def heat_of(result):
    """The heat solution (its ``generated_heat_rate`` is the run's heat source, F3's ``total_source``)."""
    return result.heat


def probe_values(result, mesh, found) -> dict:
    """The probe's values beside T: V (P1 in the tetrahedron), the current density of the tetrahedron, its
    magnitude and the Joule heat density."""
    t = found.tetrahedron
    corners = mesh.tets[t]
    J = np.asarray(result.current_density, dtype=np.float64)[t]
    return {"electric_potential": {"value": float(found.barycentric @ np.asarray(
                result.electric_potential, dtype=np.float64)[corners]), "unit": "V"},
            "current_density": {"value": J.tolist(), "unit": "A/m^2"},
            "current_density_magnitude": {"value": float(np.linalg.norm(J)), "unit": "A/m^2"},
            "joule_power_density": {"value": float(np.asarray(result.joule_power_density)[t]), "unit": "W/m^3"}}


def field_of(value) -> str:
    if value is None:
        return "temperature"
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
