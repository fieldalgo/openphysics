# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``current_mesh``, answered beside a run's record and never stored in it (cad_document_v17.md section 15): a current that turns or
crowds faster than the elements can follow. The judgement is ``simcase.current_resolution``'s, which the documents tell as
``W-CURRENT-RESOLUTION``; it is worked out from the record's saved mesh, potential and current density, so that a run opened from a
file is judged as a new one is."""
import base64
import logging
from types import SimpleNamespace

import numpy as np

KEY = "current_mesh"
_EDGES = np.triu_indices(4, 1)
_log = logging.getLogger("simcase.studio")


def _array(packed, kind, columns=None):
    values = np.frombuffer(base64.b64decode(packed), dtype=kind)
    return values if columns is None else values.reshape(-1, columns)


def _conductivity(document, mesh, potential, current):
    """(cells,) S/m: the material's number, or, where it is a table of temperatures, what the saved current and potential make of it."""
    from . import cad_assembly
    given = {m["id"]: m.get("electrical_conductivity") for m in document["materials"]}
    bodies = cad_assembly.effective_bodies(document) if cad_assembly.is_assembly(document) else document["bodies"]
    given = {b["body"]: given.get(b.get("material")) for b in bodies}
    sigma = np.array([np.nan if isinstance(given[b], dict) else float(given[b]) for b in mesh.region_names])[mesh.regions]
    tables = np.isnan(sigma)
    if tables.any():
        cells = mesh.tets[tables]
        corners = mesh.nodes[cells]
        drop = (potential[cells[:, 1:]] - potential[cells[:, :1]])[..., None]
        field = np.linalg.norm(np.linalg.solve(corners[:, 1:] - corners[:, :1], drop)[..., 0], axis=1)
        size = np.linalg.norm(current[tables], axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            found = size / field
        # where next to nothing flows the quotient is one of roundings: it stays within the table
        names = [mesh.region_names[r] for r in mesh.regions[tables]]
        low, high = (np.array([float(pick(given[b]["values"])) for b in names]) for pick in (min, max))
        sigma[tables] = np.clip(np.where(np.isfinite(found), found, low), low, high)
    return sigma


def of_record(record):
    """``{"error", "body", "at_mm", "size_mm"}`` or None: the estimated relative error of the resistance, above 2.25 %, where most of it
    arises, and the element size there that would bring it below. None for a run whose saved fields hold no current, or that says
    already that conductors meet without an area, which spoils the same numbers."""
    from simcase import unresolved_current

    from . import cad_contact_area
    study = next((s for s in record["document"].get("studies", []) if s["id"] == record.get("study")), {})
    if study.get("kind") not in ("electric", "joule") or cad_contact_area.KEY in record:
        return None
    fields = [record.get("field"), *(m.get("field") for m in record.get("meshes") or [])]
    field = next((f for f in fields if isinstance(f, dict) and "current_density_a_m2" in f), None)
    if field is None:
        return None
    names, conducting = field["region_names"], field["conducting_regions"]
    regions = _array(field["regions"], "<u4").astype(np.int64)
    keep = np.isin(regions, [names.index(b) for b in conducting])
    place = np.full(len(names), -1)
    place[[names.index(b) for b in conducting]] = np.arange(len(conducting))
    nodes = _array(field["nodes_m"], "<f8", 3)
    mesh = SimpleNamespace(nodes=nodes, num_nodes=len(nodes), tets=_array(field["tetrahedra"], "<u4", 4).astype(np.int64)[keep],
                           regions=place[regions[keep]], region_names=conducting)
    potential = np.nan_to_num(_array(field["potential_v"], "<f8"))
    current = _array(field["current_density_a_m2"], "<f8", 3)[keep]
    solved = record["values"].get("electric", record["values"])["conditions"]
    faces = {f for c in record["document"]["conditions"] if c["id"] in solved for f in c["faces"]} & field["boundary_faces"].keys()
    held = np.unique(np.concatenate([_array(field["boundary_faces"][f], "<u4").astype(np.int64) for f in faces]))
    found = unresolved_current(mesh, _conductivity(record["document"], mesh, potential, current), current, potential, held)
    if found is None:
        return None
    error, cell, _longest, times = found
    corners = nodes[mesh.tets[cell]] * 1e3
    # the edges of a CAD mesh are as long as its size asks on average, and shorter in a thin body
    edge = np.linalg.norm(corners[_EDGES[0]] - corners[_EDGES[1]], axis=1).mean()
    settings = next((m["settings"] for m in record.get("meshes") or [] if m.get("field") is field), record["settings"])
    return dict(error=error, body=conducting[int(mesh.regions[cell])], at_mm=corners.mean(axis=0).tolist(),
                size_mm=min(float(edge), float(settings["h_mm"])) / times)


def beside(answer):
    """``answer`` ({ok, record, …}) with ``current_mesh`` last, when there is something to say. A defect here is logged and costs the note,
    not the run."""
    try:
        found = of_record(answer["record"])
    except Exception:                                       # noqa: BLE001
        _log.exception("the mesh of run %s could not be judged", answer["record"].get("run"))
        return answer
    return dict(answer, **{KEY: found}) if found else answer
