# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a run's conditions ask for and what its mesh gives them (cad_document_v16.md section 16).

A round face is meshed as flat triangles with their corners on it, so its meshed area is smaller than the exact one, and so
is a round body's volume. A condition given per area or per volume then gives less in total than the user asked: a heat flux
on a round end cut in 8 pieces enters 90 % of its heat. The solve and its record are not changed: the table is worked out from
the record (its document, its values' names, its saved mesh) and the exact areas and volumes of the document's replay, and
is answered beside the record. Second-order elements with curved edges follow the round faces: there the area is that of the
curved triangles, and little is lost.

Not in the table: a total ``force``, which is spread over the meshed area and keeps its sum; values held at points (a
temperature, a displacement, a potential); and a pressure on a curved face. What such a pressure pushes with is the area the
face projects on a plane, not its own area, and a polygon with its corners on a bore keeps the bore's projection between
opposite corners: exact over meshed area would name a loss that is not there.
"""
import base64
import logging
import math

import numpy as np

#: amounts further apart than this share of the asked one are marked (``differs``)
SHARE = 0.01
_log = logging.getLogger("simcase.studio")


def _entry(quantity, asked, applied, **more):
    differs = None if asked is None else abs(applied - asked) > SHARE * abs(asked)
    return dict(quantity=quantity, asked=asked, applied=applied, differs=differs, **more)


def _exact(solid):
    """``({reference: mm² or None}, {reference: every face of it is plane}, {body: mm³})`` of a replay reply: a reference's
    exact exposed area, None where a touching pair's contact is unknown (cad_document_v6.md section 5)."""
    unknown = {b for c in solid.get("contacts", []) if c.get("area_mm2") is None for b in c["bodies"]}
    areas, plane = {}, {}
    for body in solid["bodies"]:
        for f in body["face_table"]:
            ref = f.get("reference")
            if ref is None:
                continue
            area = None if body["id"] in unknown and "exposed_area_mm2" not in f else float(f.get("exposed_area_mm2", f["area_mm2"]))
            areas.setdefault(ref, []).append(area)
            plane[ref] = plane.get(ref, True) and f["surface"] == "plane"
    areas = {r: None if None in a else math.fsum(a) for r, a in areas.items()}
    return areas, plane, {b["id"]: float(b["measure"]["volume"]) for b in solid["bodies"]}


def _curved_areas(corners, middles):
    """(F,) areas of six-node triangles: ``corners`` (F, 3, 3), ``middles`` (F, 3, 3) the nodes of the edges 01, 12 and 20;
    a product of two four-point Gauss rules on the triangle."""
    g, w = np.polynomial.legendre.leggauss(4)
    g, w = (g + 1) / 2, w / 2
    a, b = (q.ravel() for q in np.meshgrid(g, g, indexing="ij"))
    s, t, weight = a, b * (1 - a), np.outer(w * (1 - g), w).ravel()
    lam = np.column_stack((1 - s - t, s, t))
    slope = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])
    at_corner = (4 * lam - 1)[:, :, None] * slope                                        # (Q, 3, 2)
    at_middle = np.stack([4 * (lam[:, i, None] * slope[j] + lam[:, j, None] * slope[i]) for i, j in ((0, 1), (1, 2), (2, 0))], axis=1)
    tangent = np.einsum("fni,qnk->fqik", corners, at_corner) + np.einsum("fni,qnk->fqik", middles, at_middle)
    return np.linalg.norm(np.cross(tangent[..., 0], tangent[..., 1]), axis=2) @ weight


def _meshed(field):
    """``{reference: mm²}`` of a record's saved mesh, over its curved faces where its edges are (version 16 section 17)."""
    arr = lambda e, d: np.frombuffer(base64.b64decode(e), dtype=d)
    x = arr(field["nodes_m"], "<f8").reshape(-1, 3) * 1e3
    out = {}
    if "edge_nodes_m" in field:
        middle = arr(field["edge_nodes_m"], "<f8").reshape(-1, 3) * 1e3
        edges = arr(field["quadratic_edges"], "<u4").reshape(-1, 2).astype(np.int64)
        code = edges[:, 0] * len(x) + edges[:, 1]
        for ref, packed in field["boundary_faces"].items():
            tri = arr(packed, "<u4").reshape(-1, 3).astype(np.int64)
            pairs = np.sort(tri[:, [[0, 1], [1, 2], [2, 0]]], axis=2)
            out[ref] = math.fsum(_curved_areas(x[tri], middle[np.searchsorted(code, pairs[..., 0] * len(x) + pairs[..., 1])]))
        return out
    for ref, packed in field["boundary_faces"].items():
        p = x[arr(packed, "<u4").reshape(-1, 3)]
        out[ref] = 0.5 * float(np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum())
    return out


def _fields(record):
    """``{"heat"|"structure": field}``: the saved mesh each part of the run was solved on (cad_document_v15.md section 10)."""
    parts = {p: m.get("field", record["field"]) for m in record.get("meshes", []) for p in m["parts"]}
    return {p: parts.get(p, record["field"]) for p in ("heat", "structure")}


def of_record(record, solid):
    """``{"conditions": {id: entry}, "bodies": {id: entry}}`` of a record with its saved mesh, without the empty ones; None when
    no condition of the run has an entry, or the record keeps no mesh (``maps`` not kept, a sweep).

    An entry is ``{"quantity", "asked", "applied", "differs"}``: ``heat_w`` (a flux, a body's source), ``area_mm2``
    (convection, whose heat depends on the result) or ``force_n`` (a pressure, the sum of p A over its plane faces, which
    ``faces`` lists when the condition has curved ones too). ``asked`` and ``differs`` are None, with ``reason``
    ``partly_covered``, where a touching body covers an unknown part of a face. ``solid``: the document's replay reply."""
    if not isinstance(record.get("field"), dict):
        return None
    doc, values = record["document"], record["values"]
    heat, structure = values.get("heat", values), values.get("structure", values)
    thermal, loads = heat.get("conditions_w", {}), structure.get("loads_n", {})
    if not thermal and not loads:
        return None
    exact, plane, volumes = _exact(solid)
    fields = _fields(record)
    meshed = {id(f): _meshed(f) for f in fields.values()}
    on = {part: meshed[id(f)] for part, f in fields.items()}

    def amount(refs, factor, quantity, area, **more):
        applied = factor * math.fsum(area[r] for r in refs)
        if any(exact[r] is None for r in refs):
            return _entry(quantity, None, applied, reason="partly_covered", **more)
        return _entry(quantity, factor * math.fsum(exact[r] for r in refs), applied, **more)

    conditions = {}
    for c in doc.get("conditions", []):
        area = on["structure" if c["id"] in loads else "heat"]
        refs = [r for r in dict.fromkeys(c.get("faces", [])) if r in area]
        if not refs:
            continue
        if c["id"] in thermal and c["kind"] == "heat_flux":
            conditions[c["id"]] = amount(refs, float(c["flux"]) * 1e-6, "heat_w", area)
        elif c["id"] in thermal and c["kind"] == "convection":
            conditions[c["id"]] = amount(refs, 1.0, "area_mm2", area)
        elif c["id"] in loads and c["kind"] == "pressure":
            flat = [r for r in refs if plane[r]]
            if flat:
                conditions[c["id"]] = amount(flat, float(c["pa"]) * 1e-6, "force_n", area,
                                             **({} if len(flat) == len(refs) else {"faces": flat}))
    given = {}
    solved = heat.get("bodies", {}) if thermal else {}
    for b in doc.get("bodies", []):
        q = float(b.get("heat_source_density", 0) or 0)
        if q and b["body"] in solved:
            given[b["body"]] = _entry("heat_w", q * volumes[b["body"]] * 1e-9, q * solved[b["body"]]["volume_mm3"] * 1e-9)
    return {k: v for k, v in (("conditions", conditions), ("bodies", given)) if v} or None


def beside(answer, solid):
    """A finished run's ``{ok, record}`` with ``amounts`` after the record, when it has some. A defect here is logged and
    costs the table, not the solved run."""
    try:
        found = of_record(answer["record"], solid)
    except Exception:                                       # noqa: BLE001
        _log.exception("the amounts of run %s could not be worked out", answer["record"].get("run"))
        return answer
    return dict(answer, amounts=found) if found else answer


def of_saved(record):
    """``POST /api/model3d/cad/amounts``: ``{ok, amounts}`` of a record opened from a file (``amounts`` None when it has none),
    from a replay of its document; the replay's refusal, or ``CAD_EXPORT`` as for an export of something else."""
    from . import cad_export, cad_replay
    refusal = cad_export._record_refusal(record, maps=False)
    if refusal:
        return refusal
    if not isinstance(record.get("field"), dict):
        return dict(ok=True, amounts=None)
    solid = cad_replay.replay(record["document"])
    if not solid.get("ok"):
        return solid
    return dict(ok=True, amounts=of_record(record, solid))
