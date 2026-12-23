# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""What the state-space kinds ``thermal.state_space3d`` and ``mechanics.state_space3d`` share: the slots and checks of
named inputs and outputs, the faces they name, the refusals of the engine at the document's paths, and the result with
its model files. Nothing is registered here. See docs/packages/simcase/state_space3d.md.
"""

from __future__ import annotations

import re
import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np

from .diagnostics import DocumentError

MAXIMUM_INPUTS = 50
MAXIMUM_OUTPUTS = 200
#: the files ``results.model_files`` may ask; the npz archive is always written
MODEL_FILES = ("npz", "mat", "fmu")
#: characters of a model name in an FMU (galerkin.state_space_export.LONGEST_NAME)
LONGEST_NAME = 100


def refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def slot(prefix, key, quantity, forms=("QS", "AV"), **extra):
    return {"pattern": f"{prefix}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}


def member(prefix, key, **extra):
    return {"pattern": f"{prefix}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}


def refused(prefix, key, message, code="E-CONTRACT"):
    return {"pattern": f"{prefix}.{key}", "kind": "refused", "code": code, "message": message}


def results_slots(physics_type) -> list[dict]:
    """The ``results``, ``study`` and ``name`` slots of a state-space document."""
    reason = f"structural default of {physics_type} documents"
    return [{"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one reduction"},
            {"pattern": "results", "kind": "override",
             "default": {"save_fields": False, "plots": False, "model_files": ["npz"]}, "default_reason": reason},
            {"pattern": "results.save_fields", "kind": "override", "default": False,
             "default_reason": reason + " (a model, no field)"},
            {"pattern": "results.plots", "kind": "override", "default": False, "default_reason": reason + " (headless)"},
            {"pattern": "results.model_files", "kind": "structural", "forms": ["LIST"], "default": ["npz"],
             "default_reason": reason},
            {"pattern": "results.model_files[]", "kind": "enum", "values": list(MODEL_FILES)}]


def check_document(doc, physics_type) -> tuple:
    """``(name, SI entry, path)`` after the checks of the format, the mesh block, the study and the results."""
    if doc.si is None:
        refuse(f'{physics_type} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        refuse("physics: name must be an identifier", f"physics.{name}")
    if "element_size" not in (doc.si.get("mesh") or {}):
        refuse(f'required by {physics_type} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            refuse(f"{physics_type} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    if doc.si["study"] != {"type": "single"}:
        refuse(f'study: {physics_type} supports only {{"type": "single"}}; a history is run on the model afterwards',
               "study.type")
    results = doc.si["results"]
    if results.get("save_fields"):
        refuse(f"{physics_type} saves a model, not a field; set results.save_fields to false", "results.save_fields")
    if results.get("plots"):
        refuse(f"{physics_type} is headless; plots=true is not supported", "results.plots")
    files = results.get("model_files") or []
    if len(set(files)) != len(files):
        refuse("a file type is listed twice", "results.model_files")
    if "fmu" in files:
        title = doc.si["name"]
        if not title.strip() or not title.isprintable() or len(title) > LONGEST_NAME:
            refuse(f"the name goes into the FMU: give a printable name of 1 to {LONGEST_NAME} characters", "name")
    return name, p, f"physics.{name}"


def asked_files(doc) -> tuple:
    """The names of the model files a run saves; the npz archive always."""
    asked = doc.si["results"].get("model_files") or []
    return tuple(f"state_space.{kind}" for kind in MODEL_FILES if kind == "npz" or kind in asked)


def check_names(groups, path) -> None:
    """Names of inputs, outputs and interfaces (``{key: names}`` in document order): each once over all groups, printable,
    without a point, and not ``time``, which an FMU keeps for itself."""
    owner = {}
    for group, names in groups.items():
        for name in names:
            where = f"{path}.{group}.{name}"
            if not name.strip() or not name.isprintable() or "." in name:
                refuse(f"{name!r} is no name for this list: use printable text without a point", where)
            if name == "time":
                refuse("time is the clock of the exported model; choose another name", where)
            if name in owner:
                refuse(f"{name} is also in {owner[name]}; inputs, outputs and interfaces need different names", where)
            owner[name] = group


def check_counts(p, path) -> None:
    for key, bound in (("inputs", MAXIMUM_INPUTS), ("outputs", MAXIMUM_OUTPUTS)):
        if len(p.get(key) or {}) > bound:
            refuse(f"{len(p[key])} {key}; the limit is {bound}", f"{path}.{key}")


def check_keys(record, where, takes) -> None:
    """The keys of one input or output against ``takes`` {type: (required keys, optional keys, one of these keys)}."""
    required, optional, one_of = takes[record["type"]]
    allowed = {"type", *required, *optional, *one_of}
    for key in record:
        if key not in allowed:
            refuse(f"{record['type']} does not take {key}; it takes {', '.join(sorted(allowed - {'type'}))}",
                   f"{where}.{key}", "E-KEY-UNKNOWN")
    for key in required:
        if key not in record:
            refuse(f"required by {record['type']}", f"{where}.{key}", "E-KEY-MISSING")
    if one_of and sum(key in record for key in one_of) != 1:
        refuse(f"{record['type']} needs exactly one of {' and '.join(one_of)}", where, "E-KEY-MISSING")


def check_region(region, regions, where) -> None:
    if region not in regions:
        refuse(f"{region} is not a region of the mesh; there are {', '.join(sorted(regions))} (a feature or layer without a "
               "region name has that of its material)", where,
               "E-SELECTION-UNKNOWN")


def check_points(mesh, points) -> None:
    """Refuse a point of ``{path: position in m}`` outside the mesh."""
    from galerkin import Mesh3D
    from galerkin.coupling.transfer3d import SourceIndex
    if not points:
        return
    place = SourceIndex(Mesh3D(mesh.nodes, mesh.tets.copy())).locate(np.array(list(points.values()), dtype=float))
    for where, tet in zip(points, place.tet):
        if tet < 0:
            refuse("the point is outside the body", where, "E-SELECTION-UNKNOWN")


def tagged_mesh(doc, mesh, built, named, claims=None):
    """``mesh`` with every boundary name of ``named`` ``{path: name}`` as a face tag of exactly its faces. ``claims``
    holds names already checked ``{name: faces}``. Two different names that share a face are refused: a face of the
    engine's mesh has one tag."""
    from .thermal3d_natural import face_keys, selection_faces, tagged
    claims, owner = dict(claims or {}), {}
    for name, faces in claims.items():
        for face in face_keys(faces):
            owner[face] = name
    for where, name in named.items():
        if name in claims:
            continue
        faces = selection_faces(doc, mesh, built, name)
        if not len(faces):
            refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        keys = face_keys(faces)
        shared = next((owner[f] for f in sorted(keys) if f in owner), None)
        if shared is not None:
            refuse(f"{shared} and {name} share faces; use one name for a face in all inputs, outputs and conditions, "
                   "or names that do not overlap", where)
        owner.update(dict.fromkeys(keys, name))
        claims[name] = faces
    return tagged(mesh, claims)


#: the engine's words for one input or output: the group, the name, what is wrong
_NAMED = re.compile(r"(inputs|outputs|rigid_interfaces)\[(?:'(.*?)'|\"(.*?)\")\]:? (.*)", re.DOTALL)


def engine_refusal(exc, path) -> DocumentError | None:
    """A ``ValueError`` of the engine about one input or output at that entry's path; None for any other sentence."""
    found = _NAMED.fullmatch(str(exc))
    if found is None:
        return None
    group = "interfaces" if found[1] == "rigid_interfaces" else found[1]
    return DocumentError(found[4], path=f"{path}.{group}.{found[2] or found[3]}", code="E-CONTRACT")


def reasons_of(doc, name) -> dict:
    """``accept`` of the physics entry: {code: reason}."""
    return (doc.data.get("physics") or {}).get(name, {}).get("accept") or {}


def no_effect(caught, path) -> list:
    """W-NO-EFFECT at the entry of each input or output that the engine warned about."""
    from galerkin.state_space3d import NoEffectWarning
    from physmat.units import Diagnostic
    found = []
    for text in dict.fromkeys(str(w.message) for w in caught if issubclass(w.category, NoEffectWarning)):
        entry = engine_refusal(text, path)
        group, _, key = entry.path.removeprefix(f"{path}.").partition(".")
        found.append(Diagnostic("W-NO-EFFECT", entry.path, f"{group[:-1]} {key}: {entry}"))       # a note in a file has no path
    return found


def notes_of(diagnostics) -> tuple:
    """The warnings of a run as the notes of its model, each on one line, with the reason that acknowledges it."""
    out = []
    for d in diagnostics:
        if d.severity == "warning":
            text = f"{d.code}: {d.message}" + (f" (acknowledged: {d.acknowledged})" if d.acknowledged is not None else "")
            out.append("".join(c if c.isprintable() else " " for c in text))
    return tuple(out)


class StateSpaceRunResult:
    """The result of a state-space kind: the mesh, the model (with the run's warnings as its ``notes``) and the route."""

    result_format = None
    field_layout = None

    def __init__(self, doc, mesh, model, route, timings, start):
        self.doc = doc
        self.mesh = mesh
        self.model = replace(model, notes=notes_of(doc.diagnostics))
        self.route = route
        self.timings = timings
        #: input name -> the value an FMU starts with, in the unit of the input
        self.input_start = start
        self.log = []

    @property
    def model_files(self) -> tuple:
        """The names of the model files ``save`` writes; the npz archive always."""
        return asked_files(self.doc)

    @property
    def extra_files(self) -> tuple:
        return self.model_files

    def common_summary(self, physics_name, physics_type, table) -> dict:
        """The keys both kinds write. ``table`` is region -> material."""
        from . import results_common
        vo, ta, model = results_common.value_object, results_common.tagged_array, self.model
        volumes = self.mesh.volumes()
        regions = np.asarray(self.mesh.regions)
        errors = np.asarray(model.estimated_relative_error)
        return {"name": self.doc.si["name"], "physics_name": physics_name, "physics_type": physics_type,
                **results_common.envelope(self.doc, result_format=self.result_format, field_layout=self.field_layout,
                                          timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
                "mesh_route": self.route,
                "region_names": list(self.mesh.region_names),
                "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(regions == i)),
                                "volume": vo(float(volumes[regions == i].sum()), "volume")}
                            for i, r in enumerate(self.mesh.region_names)},
                "materials": results_common.material_summary(self.doc.si["materials"]),
                "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                         "boundary_tags": sorted(self.mesh.tagged_faces)},
                "study": {"type": "single"},
                "state_count": int(model.order),
                "inputs": [{"name": n, "unit": u, "start": float(self.input_start.get(n, 0.0)),
                            "estimated_relative_error": _numbers(errors[:, j])}
                           for j, (n, u) in enumerate(zip(model.input_names, model.input_units))],
                "outputs": [{"name": n, "unit": u} for n, u in zip(model.output_names, model.output_units)],
                "estimated_relative_error_layout": "inputs[j].estimated_relative_error[i] is for output i of outputs",
                "largest_estimated_relative_error": float(np.max(errors)),
                "checked_frequency": ta(np.asarray(model.checked_frequency).tolist(), "frequency"),
                "warnings": list(model.notes),
                "model_files": list(self.model_files)}

    def save(self, outdir):
        """``summary.json``, ``model.json``, ``log.txt`` and the model files, written as the 3D heat kinds write theirs."""
        from galerkin.state_space_export import export_fmu, save_state_space
        from . import results_common
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete state-space result\n"))
            encoded = results_common.dumps_summary(self.summary()).encode("utf-8")
            owned.write("model.json", lambda f: f.write(model_bytes_03(self.doc)))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            with tempfile.TemporaryDirectory() as folder:
                for name in self.model_files:
                    path = Path(folder) / name
                    if path.suffix == ".fmu":
                        export_fmu(self.model, path, model_name=self.doc.si["name"], input_start=self.input_start)
                    else:
                        save_state_space(self.model, path)
                    content = path.read_bytes()
                    owned.write(name, lambda f, content=content: f.write(content))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def _numbers(values) -> list:
    return [float(v) for v in values]


def write_model(results, model_format, *, name=None, output=None) -> Path:
    """Write the model of a saved result folder in another format, without reducing again; returns the file.

    ``model_format`` is one of ``MODEL_FILES``. An FMU gets the ``name`` (default: the document's) and starts its inputs
    at the document's values. ``output`` defaults to ``state_space.<format>`` in the folder. A file that exists is never
    replaced. ``ValueError`` when the folder holds no state-space model."""
    import json
    from galerkin.state_space_export import export_fmu, load_state_space, save_state_space
    folder = Path(results)
    if model_format not in MODEL_FILES:
        raise ValueError(f"the format {model_format!r} is unknown; use one of {', '.join(MODEL_FILES)}")
    if name is not None and model_format != "fmu":
        raise ValueError("a name is for an FMU only")
    try:
        summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
        model = load_state_space(folder / "state_space.npz")
    except FileNotFoundError as exc:
        raise ValueError(f"{folder} is not the result folder of a state-space document: it has no {Path(exc.filename).name}") from None
    rows = summary.get("inputs") if isinstance(summary, dict) else None
    if not isinstance(rows, list) or [r.get("name") if isinstance(r, dict) else None for r in rows] != list(model.input_names):
        raise ValueError(f"{folder}: summary.json and state_space.npz do not belong together")
    path = folder / f"state_space.{model_format}" if output is None else Path(output)
    if path.exists() or path.is_symlink():
        raise ValueError(f"{path} exists; choose another file")
    if model_format == "fmu":
        export_fmu(model, path, model_name=summary["name"] if name is None else name,
                   input_start={r["name"]: r["start"] for r in rows})
    else:
        if path.suffix.lower() != f".{model_format}":
            raise ValueError(f"{path} must end in .{model_format}")
        save_state_space(model, path)
    return path


def _kind_module(document, name):
    """The module of a document's state-space kind; a document of another type is refused by ``name``."""
    from . import mechanics_state_space3d, thermal_state_space3d
    from .schema import Document
    doc = document if isinstance(document, Document) else Document.from_dict(document)
    for module in (thermal_state_space3d, mechanics_state_space3d):
        if doc.sole_physics()[1].get("type") == module.PHYSICS:
            return module
    raise DocumentError(f"{name} takes a thermal.state_space3d or mechanics.state_space3d document", path="physics", code="E-CONTRACT")


def solve_state_space3d(document, mesh, verbose=True):
    """The model of a ``thermal.state_space3d`` or ``mechanics.state_space3d`` document on an existing mesh:
    ``build_thermal3d_mesh``'s result for the document, or that mesh read back by ``mesh3d_from_arrays``. The model is
    ``simcase.run``'s, bit for bit."""
    return _kind_module(document, "solve_state_space3d").solve_on(document, mesh, verbose)


def check_state_space3d(document, mesh) -> int:
    """Refuse a state-space document on a mesh as ``run`` does before it computes anything: the size, the names and the
    points on the mesh. Returns the size that is bounded: nodes for heat, displacement components for structures."""
    return _kind_module(document, "check_state_space3d").check_on(document, mesh)
