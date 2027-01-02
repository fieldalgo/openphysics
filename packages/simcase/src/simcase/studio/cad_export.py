# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The server's exports of a Studio CAD run (cad_document_v12.md section 10): the mesh as Gmsh MSH 4.1,
results as VTU (a time series as one ZIP), the tables as CSV and the reproduction bundle.

Each function answers ``(file name, media type, bytes)`` or a refusal dict (``ok`` false). The file name is
``<model name>-<study ID or steady>.<extension>`` with every character other than a letter, a digit, ``-``,
``_`` and ``.`` replaced by ``_``. MSH and VTU need a record whose maps are kept (``CAD_EXPORT`` ``maps``),
VTU needs meshio (``CAD_EXPORT`` ``meshio``) and a face reference the MSH writer cannot keep is
``CAD_EXPORT`` ``name``.
"""
import hashlib
import json
import math
import re
import tempfile
from pathlib import Path

from . import cad_sweep

#: the record kinds a CAD run writes (cad_document_v13.md section 10), and the earlier names it reads
RECORDS = ("cad-steady-heat-v4", "cad-transient-heat-v2", "cad-electric-v2", "cad-joule-v2", "cad-structural-v2",
           "cad-joule-v3", "cad-structural-v3",
           "cad-steady-heat-v3", "cad-transient-heat-v1", "cad-electric-v1", "cad-joule-v1", "cad-structural-v1",
           "cad-modes-v1", "cad-buckling-v1")
SWEEPS = ("cad-sweep-v2", "cad-sweep-v1")
TABLES = ("summary", "sweep", "time_series")
#: the reproduction bundle's manifest (section 10)
BUNDLE_FORMAT, BUNDLE_VERSION = "openphysics-cad-run", 1


def _refused(code, message, path=None, **params):
    """A refusal as the CAD routes answer it: ``path`` at the top (``CAD_SCHEMA``), the other values in
    ``params``, which is left out when empty."""
    out = dict(ok=False, code=code, refused=message)
    if path is not None:
        out["path"] = path
    if params:
        out["params"] = params
    return out


def _from(exc):
    """The refusal of a ``simcase.export.Refused`` (a ``path`` in its params goes to the top)."""
    return _refused(exc.code, str(exc), **exc.params)


def file_name(doc, study, extension):
    """``<model name>-<study ID or steady>.<extension>``, characters outside ``[A-Za-z0-9._-]`` as ``_``."""
    name = doc.get("name", "") if isinstance(doc, dict) else ""
    stem = f"{name if isinstance(name, str) else ''}-{study if isinstance(study, str) else 'steady'}"
    return re.sub(r"[^A-Za-z0-9._-]", "_", stem) + "." + extension


# ---- JSON as JSON.stringify writes it --------------------------------------------------------------------

_SURROGATE = re.compile(r"[\ud800-\udfff]")


def _string(text):
    # JSON.stringify escapes a lone surrogate (well-formed JSON.stringify); a Python str from a JSON body
    # holds one only unpaired, since json.loads joins an escaped pair
    return _SURROGATE.sub(lambda m: f"\\u{ord(m.group()):04x}", json.dumps(text, ensure_ascii=False))


def js_json(value):
    """``value`` as ECMAScript's ``JSON.stringify(value)`` writes it after ``JSON.parse``: no spaces, keys in
    their order, numbers as ``Number::toString`` (a non-finite number as ``null``)."""
    out = []

    def write(x):
        if x is None:
            out.append("null")
        elif x is True:
            out.append("true")
        elif x is False:
            out.append("false")
        elif isinstance(x, (int, float)):
            out.append(cad_sweep.js_number(float(x)) if math.isfinite(float(x)) else "null")
        elif isinstance(x, str):
            out.append(_string(x))
        elif isinstance(x, (list, tuple)):
            out.append("[")
            for i, item in enumerate(x):
                if i:
                    out.append(",")
                write(item)
            out.append("]")
        elif isinstance(x, dict):
            out.append("{")
            for i, (k, item) in enumerate(x.items()):
                if i:
                    out.append(",")
                out.append(_string(str(k)) + ":")
                write(item)
            out.append("}")
        else:
            raise TypeError(f"not JSON: {type(x).__name__}")

    write(value)
    return "".join(out)


# ---- the record ------------------------------------------------------------------------------------------

def _record_refusal(record, maps=True):
    if not isinstance(record, dict) or record.get("result") not in RECORDS + SWEEPS \
            or not isinstance(record.get("document"), dict):
        return _refused("CAD_EXPORT", "This is not a CAD run record.", reason="kind")
    if maps and (record.get("result") in SWEEPS or record.get("maps") != "kept"
                 or not isinstance(record.get("field"), dict)):
        return _refused("CAD_EXPORT", "A run without saved fields has no mesh or field to export.", reason="maps")
    return None


def _name_of(record, extension):
    return file_name(record["document"], record.get("study"), extension)


def msh_of_record(record):
    """The record's split mesh as Gmsh MSH 4.1 ASCII (``simcase.export.write_cad_msh``)."""
    refusal = _record_refusal(record)
    if refusal:
        return refusal
    from simcase import export
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "mesh.msh"
        try:
            export.write_cad_msh(record, path)
        except ValueError as exc:
            name = _refused_name(record, exc)
            if name is None:
                raise
            return _refused("CAD_EXPORT", f"The mesh file cannot keep the name {name!r}.", reason="name", name=name)
        return _name_of(record, "msh"), "text/plain; charset=utf-8", path.read_bytes()


def _refused_name(record, exc):
    """The group name ``meshine.write_msh`` refused, or None for another error."""
    field = record["field"]
    for name in [*field.get("boundary_faces", {}), *field.get("region_names", [])]:
        if len(name.encode("utf-8")) > 128 or any(c in name for c in '"\0\n\r'):
            return name
    return None


def vtu(record, time_index=None):
    """``simcase.export.export_cad_record``'s bytes: one VTU, or for a record with saved times and no
    ``time_index`` one ZIP of ``fields_<k>.vtu`` and ``fields.pvd``; a ``time_index`` outside the record's
    range is ``CAD_SCHEMA`` at ``/time_index``."""
    refusal = _record_refusal(record)
    if refusal:
        return refusal
    try:
        import meshio  # noqa: F401
    except ImportError:
        return _refused("CAD_EXPORT", "Install simcase[export] (meshio) to export results as VTU.", reason="meshio")
    from simcase import export
    zipped = isinstance(record["field"].get("temperature_k"), list) and time_index is None
    extension = "zip" if zipped else "vtu"
    with tempfile.TemporaryDirectory() as tmp:
        try:
            path = export.export_cad_record(record, Path(tmp) / f"fields.{extension}", time_index=time_index)
        except export.Refused as exc:
            return _from(exc)
        media = "application/zip" if zipped else "application/octet-stream"
        return _name_of(record, extension), media, path.read_bytes()


def _zip(entries):
    """A ZIP of ``(name, bytes)`` in order with a fixed time, so that the same record gives the same bytes
    (as ``simcase.export`` writes the series)."""
    import io
    import zipfile
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in entries:
            info = zipfile.ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, data)
    return buffer.getvalue()


def csv(record, table):
    """A table of the record (``cad_sweep``): ``summary``, ``sweep`` or ``time_series``."""
    refusal = _record_refusal(record, maps=False)
    if refusal:
        return refusal
    if table not in TABLES:
        return _refused("CAD_SCHEMA", "table: summary, sweep or time_series.", path="/table")
    sweep = record["result"] in SWEEPS
    if (table == "sweep") != sweep:
        return _refused("CAD_EXPORT", "A sweep's table is its points; a run's are its summary and time series.",
                        reason="kind")
    try:
        text = {"summary": cad_sweep.summary_csv, "sweep": cad_sweep.sweep_csv,
                "time_series": cad_sweep.time_series_csv}[table](record)
    except cad_sweep.Refused as exc:
        return _from(exc)
    stem = _name_of(record, "csv")
    if table != "summary" and not sweep:
        stem = stem[:-4] + "-" + table + ".csv"
    return stem, "text/csv; charset=utf-8", text.encode("utf-8")


def bundle(record):
    """The reproduction bundle: ``manifest.json``, ``document.json`` and ``record.json`` in one ZIP; the
    document as ``JSON.stringify`` writes it and ``document_sha256`` the SHA-256 of exactly those bytes."""
    refusal = _record_refusal(record, maps=False)
    if refusal:
        return refusal
    document = js_json(record["document"]).encode("utf-8")
    manifest = {"format": BUNDLE_FORMAT, "version": BUNDLE_VERSION, "result": record["result"],
                "study": record.get("study"), "settings": record.get("settings"), "mesh_key": record.get("mesh_key"),
                "versions": record.get("versions"), "document_sha256": hashlib.sha256(document).hexdigest()}
    entries = [("manifest.json", js_json(manifest).encode("utf-8")), ("document.json", document),
               ("record.json", js_json(record).encode("utf-8"))]
    return _name_of(record, "zip"), "application/zip", _zip(entries)


def msh_of_document(doc, study=None, h_mm=None, curve_tolerance_mm=None, *, jobs):
    """``{doc, study, h_mm, curve_tolerance_mm}``: the run's checks and meshing (the memory check included),
    then the split mesh's tetrahedra and exposed faces as for a record."""
    from . import cad_heat, cad_limits, cad_mesh, cad_replay, cad_study
    if not isinstance(doc, dict):
        return cad_replay.replay(doc)
    if study is None:
        checked = cad_heat.check(doc, h_mm, curve_tolerance_mm=curve_tolerance_mm)
        profile = (cad_limits.solve_kinds(None), 0)
    else:
        checked = cad_study.check(doc, study, h_mm, curve_tolerance_mm)
        profile = (*cad_study.solve_profile(checked), cad_study.solves_once(checked)) if "refusal" not in checked else None
    if "refusal" in checked:
        return checked["refusal"]
    built = cad_mesh.mesh(dict(checked["prepared"], doc=checked["model"]), jobs=jobs, solve=profile)
    if not built["ok"]:
        return built
    split = cad_mesh.split_nodes(cad_mesh.unpack_mesh(built["volume_mesh"]), set(checked["bonded"]))
    pack = cad_replay._packed
    # the faces a record shows: references only (contact areas `~a|b` and internal `?b/n` tags are not)
    faces = {t: pack(tri, "<u4") for b in split["bodies"] for t, tri in split["sides"].get(b, {}).items()
             if cad_mesh._shown(t)}
    record = dict(result="cad-steady-heat-v4", document=doc, study=study, maps="kept",
                  field=dict(nodes_m=pack(split["nodes_m"], "<f8"), tetrahedra=pack(split["tetrahedra"], "<u4"),
                             regions=pack(split["regions"], "<u4"), region_names=split["bodies"], boundary_faces=faces))
    return msh_of_record(record)

