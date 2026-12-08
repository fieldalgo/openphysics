# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady conduction on the actual named tetrahedra of a CAD extrusion."""
import base64
import json
import math
import os
import subprocess
import sys
import uuid
from decimal import Decimal

import numpy as np

from . import cad_mesh, cad_replay
from .heat3d_slice import probe


def _array(encoded, dtype):
    return np.frombuffer(base64.b64decode(encoded), dtype=dtype)


def _solve(volume_mesh, fixed, conductivity, heat_source_density):
    from simcase import mesh3d_from_mesher, solve_fixed_temperature_heat3d

    mesh = mesh3d_from_mesher(dict(nodes=_array(volume_mesh["nodes_m"], "<f8").reshape(-1, 3),
                                   tetrahedra=_array(volume_mesh["tetrahedra"], "<u4").reshape(-1, 4),
                                   regions=_array(volume_mesh["regions"], "<u4"), region_names=volume_mesh["region_names"],
                                   boundary_faces={name: _array(a, "<u4").reshape(-1, 3)
                                                   for name, a in volume_mesh["boundary_faces"].items()}))
    solution, by_name, solver_version = solve_fixed_temperature_heat3d(mesh, fixed, conductivity, heat_source_density)
    # Reactions are positive into the solid. The reported boundary rates are positive outward.
    generated = math.fsum(solution.generated_heat_rate)
    T = solution.temperature
    centre = (mesh.nodes.min(axis=0) + mesh.nodes.max(axis=0)) / 2
    hit = probe(mesh.nodes, mesh.tets, T, centre)
    surface_nodes = np.unique(np.concatenate(list(mesh.tagged_faces.values())))
    return dict(solver_version=solver_version, centre_mm=(centre * 1000).tolist(), centre_k=hit.value if hit else None,
                minimum_k=float(T.min()), maximum_k=float(T.max()), outward_w={name: -q for name, q in by_name.items()},
                generated_w=generated, balance_w=-math.fsum(by_name.values()) - generated, temperature_k=cad_replay._packed(T, "<f8"),
                surface_temperature=cad_replay._packed(T[surface_nodes], "<f4"))


def _conditions(doc):
    conditions = doc.get("conditions") if isinstance(doc, dict) else None
    return [c for c in conditions if isinstance(c, dict)] if isinstance(conditions, list) else []


def unresolved_refusal(doc):
    """The CAD_UNRESOLVED refusal for a version 4 or 5 document with an unresolved condition, else None.

    Meshing, solving and recomputing from the current model all refuse such a document
    (cad_document_v4.md section 6). The message names the first such condition and its face.
    The document need not be validated yet: this check only reads.
    """
    if not isinstance(doc, dict) or doc.get("version") not in (4, 5):
        return None
    for c in _conditions(doc):
        if isinstance(c.get("unresolved"), list) and c["unresolved"]:
            item = c["unresolved"][0]
            face = item.get("face") if isinstance(item, dict) else None
            return dict(ok=False, code="CAD_UNRESOLVED", condition=c.get("id"), face=face,
                        refused=f"Condition {c.get('id')} has an unresolved face {face}; "
                                "resolve or delete it before meshing or solving.")
    return None


def _precheck(doc):
    """Refusals that need no geometry: an unresolved condition, or no fixed temperature at all."""
    blocked = unresolved_refusal(doc)
    if blocked:
        return blocked
    if isinstance(doc, dict) and doc.get("version") in (4, 5):
        anchored = any(isinstance(c.get("faces"), list) and c["faces"] for c in _conditions(doc))
    else:
        if isinstance(doc, dict) and doc.get("pending_temperatures"):
            return dict(ok=False, code="CAD_BOUNDARY_RESELECT", refused="Reselect every unresolved temperature face before solving.")
        anchored = isinstance(doc, dict) and bool(doc.get("fixed_temperatures"))
    if not anchored:
        return dict(ok=False, code="CAD_HEAT_ANCHOR", refused="Assign a fixed face temperature before running.")
    return None


def fixed_temperatures(doc):
    """The named-boundary input {reference: kelvin} of a validated document, and a refusal or None.

    Every face of a version 4 or 5 condition gets its condition's temperature. A face in two
    conditions is refused with CAD_CONDITION_OVERLAP.
    """
    if doc.get("version") not in (4, 5):
        return {bc["face"]: float(bc["kelvin"]) for bc in doc["fixed_temperatures"]}, None
    fixed, owner = {}, {}
    for c in doc["conditions"]:
        for face in c["faces"]:
            if face in owner:
                return None, dict(ok=False, code="CAD_CONDITION_OVERLAP", face=face,
                                  refused=f"Face {face} is in conditions {owner[face]} and {c['id']}.")
            owner[face] = c["id"]
            fixed[face] = float(c["kelvin"])
    return fixed, None


def run(doc, h_mm=None, conductivity=None, heat_source_density=0, *, jobs):
    if (isinstance(conductivity, bool) or not isinstance(conductivity, (int, float, Decimal))
            or not math.isfinite(float(conductivity)) or conductivity <= 0):
        return dict(ok=False, code="CAD_HEAT_K", refused="Provide a positive finite conductivity in W/(m K).")
    if (isinstance(heat_source_density, bool) or not isinstance(heat_source_density, (int, float, Decimal))
            or not math.isfinite(float(heat_source_density)) or heat_source_density < 0):
        return dict(ok=False, code="CAD_HEAT_SOURCE", refused="Provide a nonnegative finite heat source in W/m³.")
    refusal = _precheck(doc)
    if refusal and refusal["code"] == "CAD_HEAT_ANCHOR":
        # cad_document_v5.md section 10: a model outside the meshing class is refused with
        # CAD_MESH_UNSUPPORTED before meshing, after an unresolved condition only; so it comes
        # before the missing fixed temperature. Any other replay outcome keeps CAD_HEAT_ANCHOR.
        scope = cad_replay.replay(doc, for_mesh=True)
        if scope.get("code") == "CAD_MESH_UNSUPPORTED":
            return scope
    if refusal:
        return refusal
    built = cad_mesh.generate(doc, h_mm, jobs=jobs)
    if not built["ok"]:
        return built
    # The geometry worker has now checked the assignments against this document's face history.
    fixed, refusal = fixed_temperatures(doc)
    if refusal:
        return refusal
    run_id = uuid.uuid4().hex
    if not jobs.claim_slot(run_id):
        return dict(ok=False, code="CAD_HEAT_BUSY", refused="A 3D computation is running. Try again when it finishes.")
    try:
        job = subprocess.run([sys.executable, "-m", __spec__.name], capture_output=True, check=True, timeout=180,
                             input=json.dumps([built["volume_mesh"], fixed, float(conductivity), float(heat_source_density)]).encode(),
                             env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
        values = json.loads(job.stdout)
        if "refused" in values:
            return values
        display = built["display"]
        surface = {k: display[k] for k in ("origin_m", "unit", "faces", "regions", "counts", "positions", "indices", "triangle_faces")}
        surface.update(temperature=values.pop("surface_temperature"), temperature_min=dict(value=values["minimum_k"], unit="K"),
                       temperature_max=dict(value=values["maximum_k"], unit="K"))
        # The saved field keeps the boundary triangles of faces with a reference only: a face without
        # one keeps its internal tag in the solve and is not written (cad_document_v5.md section 10).
        field = dict(**built["volume_mesh"], temperature_k=values.pop("temperature_k"))
        field["boundary_faces"] = {name: faces for name, faces in field["boundary_faces"].items()
                                   if cad_mesh._shown(name)}
        versions = dict(**built["versions"], galerkin=values.pop("solver_version"), heat_adapter=1)
        settings = dict(h_mm=float(h_mm), conductivity=float(conductivity))
        kind = "cad-steady-heat-v1"
        if heat_source_density:
            kind = "cad-steady-heat-v2"
            settings["heat_source_density"] = float(heat_source_density)
            versions["heat_adapter"] = 2
        else:
            values.pop("generated_w")
        record = dict(result=kind, run=run_id, document=doc, settings=settings,
                      mesh_key=built["key"], mesh=built["stats"], versions=versions, values=values,
                      maps="kept", field=field, surface=surface)
        return dict(ok=True, record=record)
    except subprocess.TimeoutExpired:
        return dict(ok=False, code="CAD_HEAT_TIMEOUT", refused="Steady heat exceeded its time limit.")
    except (OSError, ValueError, subprocess.CalledProcessError):
        return dict(ok=False, code="CAD_HEAT", refused="The steady heat worker did not finish.")
    finally:
        jobs.release_slot(run_id)


if __name__ == "__main__":
    try:
        result = _solve(*json.load(sys.stdin))
    except (ValueError, ArithmeticError, RuntimeError) as exc:
        result = dict(ok=False, code="CAD_HEAT", refused=str(exc))
    print(json.dumps(result, separators=(",", ":"), allow_nan=False))
