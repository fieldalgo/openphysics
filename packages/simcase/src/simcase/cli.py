# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Command line:  simcase run model.json [-o outdir]  |  simcase validate model.json  |  simcase example NAME
|  simcase derive <result dir> <requests.json>
|  simcase material <result dir> [--into model.json --name NAME -o new.json]
|  simcase optimize spec.json [-o outdir] [--workers N] [--json]
|  simcase uncertainty spec.json [-o outdir] [--plan] [--resume] [--workers N] [--json]

Format 0.3 documents (``"openphysics": "0.3"``) also get ``simcase explain`` (every input with
its authored text and SI value) and ``simcase fix`` (apply the value-preserving fixes);
``validate`` and ``run`` print each component's extent line and every diagnostic, ``--json``
gives the same as JSON and ``--strict`` refuses warnings. Exit codes: 0 valid (and run
succeeded), 1 run failure, 2 document errors, 3 refused only because of ``--strict``.
``material`` prints the result of a 3D homogenization document as a material of another document, or adds
it to a copy of one (``--into``): exit 2 when the cell gives no such material.
``optimize`` runs a design optimization spec (``simcase.optimize``): exit 0 when it converged,
1 when it did not (not converged, infeasible or a failed run), 2 when the spec is refused.
``uncertainty`` runs an uncertainty and sensitivity spec (``simcase.uncertainty``) after printing
its run budget (``--plan``: the budget only): exit 0 when every sample ran, 3 when some samples
failed (they are listed), 2 when the spec is refused.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from . import examples
from .runner import run
from .schema import Document, DocumentError, declares_v03


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="simcase", description="run a simulation model document")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run a document end to end")
    r.add_argument("model")
    r.add_argument("-o", "--out", default=None, help="output folder (default: <model>_results)")
    r.add_argument("-q", "--quiet", action="store_true")
    r.add_argument("--strict", action="store_true", help="refuse a format 0.3 document with unacknowledged warnings")
    v = sub.add_parser("validate", help="check a document and print its summary")
    v.add_argument("model")
    v.add_argument("--json", action="store_true", help="print the result as JSON")
    v.add_argument("--strict", action="store_true", help="exit 3 on unacknowledged warnings (format 0.3)")
    x = sub.add_parser("explain", help="list every input of a format 0.3 document with its SI value")
    x.add_argument("model")
    x.add_argument("--json", action="store_true", help="print the rows as JSON")
    f = sub.add_parser("fix", help="apply the value-preserving fixes of a format 0.3 document")
    f.add_argument("model")
    f.add_argument("--in-place", action="store_true", help="rewrite the file instead of printing the result")
    e = sub.add_parser("example", help="print an example document")
    e.add_argument("name", choices=sorted(examples.EXAMPLES))
    dv = sub.add_parser("derive", help="evaluate derived values (probes, integrals, fluxes, sections) on a saved result")
    dv.add_argument("result", help="a saved result directory (fields.npz and summary.json)")
    dv.add_argument("requests", help="a JSON file holding a list of requests, as in results.derived")
    dv.add_argument("--json", action="store_true", help="print the values as JSON")
    hm = sub.add_parser("material", help="print a library material, or the result of a 3D homogenization document, as a "
                                         "materials entry, or add it to a copy of a document")
    hm.add_argument("result", nargs="+", help="physmat:<name>, one or several (with --for), or a saved result directory (fields.npz and "
                                   "summary.json)")
    hm.add_argument("--for", dest="physics", default=None, metavar="TYPE",
                    help="the physics type whose properties to take from the library, such as mechanics.elasticity3d")
    hm.add_argument("--keys", default=None, metavar="A,B", help="only these of the properties the physics reads")
    hm.add_argument("--temperature", default=None, metavar="T", help="where to read a property that depends on "
                                                                     "temperature, such as \"350 K\"")
    hm.add_argument("--wavelength", default=None, metavar="W", help="the vacuum wavelength of a refractive index, such "
                                                                    "as \"1550 nm\"")
    hm.add_argument("--frequency", default=None, metavar="F", help="the frequency of a permittivity or loss tangent, such as "
                                                                   "\"1 GHz\"")
    hm.add_argument("--direction", default=None, metavar="D", help="take values that hold along one direction as isotropic: "
                    "the record's own word, such as in_plane, or several separated by commas")
    hm.add_argument("--into", default=None, metavar="MODEL", help="the document to copy with the material added")
    hm.add_argument("--name", default=None, help="the material's name in that document")
    hm.add_argument("-o", "--out", default=None, help="the new document file (with --into; never overwritten)")
    g = sub.add_parser("geometry", help="print the region complex of a version 1 geometry document (a diagnostic)")
    g.add_argument("model")
    g.add_argument("-c", "--component", default=None, help="component name (default: the only one)")
    o = sub.add_parser("optimize", help="run a design optimization spec (its model path is relative to the spec)")
    o.add_argument("spec")
    o.add_argument("-o", "--out", default=None, help="write optimization.json and the optimum's model.json here")
    o.add_argument("--json", action="store_true", help="print the result as JSON")
    o.add_argument("--workers", type=int, default=None, help="run SLSQP's gradient points, or each start of a "
                   "multi-start, in this many worker processes (the same result as a serial run at one BLAS "
                   "thread)")
    u = sub.add_parser("uncertainty", help="run an uncertainty and sensitivity spec (its model path is relative to "
                                           "the spec)")
    u.add_argument("spec")
    u.add_argument("-o", "--out", default=None, help="write samples.jsonl and uncertainty.json here")
    u.add_argument("--plan", action="store_true", help="print the run budget and stop")
    u.add_argument("--resume", action="store_true", help="continue the samples recorded in the out folder")
    u.add_argument("--workers", type=int, default=None, help="run a document's samples in this many worker "
                   "processes (the same report as a serial run at one BLAS thread)")
    u.add_argument("--json", action="store_true", help="print the report as JSON")
    args = ap.parse_args(argv)

    if args.cmd == "example":
        print(json.dumps(examples.EXAMPLES[args.name], indent=2))
        return 0
    if args.cmd == "geometry":
        return _geometry(args.model, args.component)
    if args.cmd == "derive":
        return _derive(args)
    if args.cmd == "material":
        return _material(args)
    if args.cmd == "optimize":
        return _optimize(args)
    if args.cmd == "uncertainty":
        return _uncertainty(args)
    try:
        raw = Path(args.model).read_bytes()
    except FileNotFoundError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if declares_v03(raw):
        return _format_03(args, raw)
    if args.cmd in ("explain", "fix"):
        print(f"error: simcase {args.cmd} reads format 0.3 documents; {args.model} is not one", file=sys.stderr)
        return 2
    try:
        doc = Document.load(args.model)
    except (DocumentError, json.JSONDecodeError, FileNotFoundError) as exc:
        if args.cmd == "validate" and args.json:
            print(json.dumps(_json_report(False, [], list(getattr(exc, "diagnostics", ())))))
        else:
            print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.cmd == "validate":
        if args.json:
            print(json.dumps(_json_report(True, [], [])))
        else:
            print(doc.summary())
        return 0
    return _run(args, doc)


def _derive(args) -> int:
    from .derived import DerivedError, evaluate, format_lines, load_result, resolve_requests, stopped_note
    try:
        raw = json.loads(Path(args.requests).read_text(encoding="utf-8"))
        result = load_result(Path(args.result))
        values = evaluate(result, resolve_requests(raw))
    except (OSError, json.JSONDecodeError, DerivedError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    note = stopped_note(result)
    if args.json:
        if note:
            print(note, file=sys.stderr)
        print(json.dumps(values, allow_nan=False))
    else:
        if note:
            print(note)
        for line in format_lines(values):
            print(line)
    return 0


def _library_entry(args) -> dict:
    """The entry of ``simcase material physmat:<name> --for <type>``; its conditions are texts with a unit."""
    from physmat.units import UnitError, q
    from .library_material import LibraryMaterialError, library_entry
    if args.physics is None:
        raise LibraryMaterialError(f"{' '.join(args.result)}: say for which physics with --for, such as --for "
                                   "mechanics.elasticity3d; each reads other properties")
    given = {}
    for option, text, quantity in (("temperature", args.temperature, "temperature"),
                                   ("wavelength", args.wavelength, "vacuum_wavelength"),
                                   ("frequency", args.frequency, "frequency")):
        if text is not None:
            try:
                given[option] = q(text, quantity)
            except (UnitError, TypeError, ValueError) as exc:
                raise LibraryMaterialError(f"--{option}: {exc}") from exc
    keys = None if args.keys is None else [k.strip() for k in args.keys.split(",") if k.strip()]
    return library_entry(args.result, args.physics, keys=keys, direction=args.direction, **given)


def _material(args) -> int:
    from .effective_material import (HomogenizedMaterialError, document_problems, homogenized_material,
                                     write_with_material)
    given = [args.into is not None, args.name is not None, args.out is not None]
    if any(given) and not all(given):
        print("error: --into, --name and --out go together", file=sys.stderr)
        return 2
    from .library_material import LibraryMaterialError
    try:
        material = _library_entry(args) if all(r.startswith("physmat:") for r in args.result) else None
        if material is None:
            only = [f"--{o}" for o, v in (("for", args.physics), ("keys", args.keys), ("temperature", args.temperature),
                                          ("wavelength", args.wavelength), ("frequency", args.frequency),
                                          ("direction", args.direction)) if v is not None]
            if len(args.result) > 1:
                raise LibraryMaterialError("several results: only library materials, each written physmat:<name>, can be "
                                           "given together")
            if only:
                raise LibraryMaterialError(f"{', '.join(only)}: for a library material, written physmat:<name>; "
                                           f"{args.result[0]} is read as a results folder")
            material = homogenized_material(Path(args.result[0])).material
        if args.into is not None:
            out = write_with_material(args.into, args.name, material, args.out)
    except (HomogenizedMaterialError, LibraryMaterialError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.into is None:
        print(json.dumps(material, indent=2, ensure_ascii=False))
    else:
        print(f"wrote {out} with materials.{args.name}: {material['source']}")
        for problem in document_problems(out):               # written all the same: the rest may be edited next
            print(f"note: {out} does not run as it stands: {problem}", file=sys.stderr)
    return 0


def _run(args, doc) -> int:
    out = Path(args.out) if args.out else Path(args.model).with_suffix("").with_name(Path(args.model).stem + "_results")
    from .registry import kind_of
    from .thermal import require_fresh_output
    data = doc.si if doc.si is not None else doc.data
    tracking = data["study"].get("tracking") if "study" in data else None
    subspace = (isinstance(tracking, dict) and tracking.get("method") == "electric-l2-subspace-v1"
                and data["study"].get("type") == "sweep")
    if subspace and os.path.lexists(out):
        print(f"error: subspace sweep output already exists: {out}; choose a fresh output directory", file=sys.stderr)
        return 1
    from .electric_joule import document_iteration_method, failure_evidence
    from galerkin.temperature_joule_heating import JouleConvergenceError
    if kind_of(doc.data).fresh_output:
        try:
            require_fresh_output(out)
        except OSError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1
    try:
        result = run(doc, verbose=not args.quiet)
    except DocumentError as exc:
        partial = getattr(exc, "partial", None)
        if partial is None:
            print(f"error: {exc}", file=sys.stderr)
            return 1
        # a load path that stopped early: the converged part is saved, and the run still fails
        try:
            partial.save(out)
        except (OSError, ValueError, RuntimeError) as save_exc:
            print(f"error: {exc}", file=sys.stderr)
            print(f"error: the converged part could not be saved: {save_exc}", file=sys.stderr)
            return 2
        summary = partial.summary()
        stopped = summary.get("stopped")
        print(f"error: {exc}", file=sys.stderr)
        if isinstance(stopped, dict) and ("at_load_factor" in stopped or "at_control_displacement" in stopped):
            at, unit = ("control_displacement", " m") if "at_control_displacement" in stopped else ("load_factor", "")
            print(f"error: stopped at {at.replace('_', ' ')} {stopped['at_' + at]['value']:.12g}{unit} (target "
                  f"{stopped['target']['value']:.12g}{unit}); the converged part is in {out}/", file=sys.stderr)
        else:                                    # a run in time: its summary says "complete": false
            print(f"error: the run is incomplete; the part computed before it stopped is in {out}/", file=sys.stderr)
        return 2
    except JouleConvergenceError as exc:
        print(json.dumps(failure_evidence(exc, method=document_iteration_method(doc)), allow_nan=False), file=sys.stderr)
        return 1
    except (ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    try:
        result.save(out)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    results = data.get("results", {})
    if doc.views is not None:                    # a multiphysics run: one folder per physics
        folders = ", ".join(f"{name}/" for name in doc.views)
        if results.get("plots"):
            folders += " (each with results.png where its kind plots)"
        print(f"results written to {out}/  (summary.json, log.txt, model.json, {folders})")
        return 0
    files = ["summary.json", "log.txt", "model.json"]
    if results.get("save_fields", True):
        files.append("fields.npz")
    if results.get("plots", True):
        files.append("results.png")
    files += [name for name in getattr(result, "extra_files", ()) if (out / name).exists()]
    print(f"results written to {out}/  ({', '.join(files)})")
    if getattr(result, "derived", None):
        from .derived import format_lines
        print("derived values:")
        for line in format_lines(result.derived):
            print(f"  {line}")
    late = [d for d in getattr(getattr(result, "doc", None), "diagnostics", ()) if d.severity == "warning"
            and d.acknowledged is None and d.code in LATE_WARNINGS]
    if getattr(args, "strict", False) and late:
        print(f"error: refused under --strict: the run raised {', '.join(sorted({d.code for d in late}))} "
              "(unacknowledged); the results are written; acknowledge it with accept, or run without --strict",
              file=sys.stderr)
        return 3
    return 0


#: warnings a kind raises after its solve (the document's own warnings are checked before it)
LATE_WARNINGS = frozenset({"W-P1-LOCKING", "W-MODES-INCOMPLETE", "W-FATIGUE-UNBOUNDED", "W-CONTACT-LARGE-SLIDING",
                           "W-CONTACT-NO-PAIRED", "W-CONTACT-CIRCLE-SIDES", "W-NEGATIVE-CONCENTRATION",
                           "W-RICHARDS-PONDING", "W-RICHARDS-HEAD-NOT-LEVEL", "W-RICHARDS-RESOLUTION",
                           "W-STEP-HALVES-DISAGREE", "W-EXTRAPOLATED-INFLOW", "W-INFLOW-CLIPPED",
                           "W-OUTFLOW-PRESSURE-IGNORED", "W-OUTFLOW-BACKFLOW", "W-INFLOW-SUBSONIC-EDGES", "W-LOW-MACH",
                           "W-OUTFLOW-SHOCK-HELD", "W-MOVING-PECLET", "W-MOVING-FLUX-WALL-EXIT", "W-MOVING-SKIN-CELLS",
                           "W-MOVING-LORENTZ-ONLY", "W-MOVING-WALL-IMAGE", "W-MOVING-ENGINE",
                           "W-MOVING-COINCIDENT-FACES", "W-COIL-RESOLUTION", "W-MOVING-BODIES", "W-MOVING-RESOLUTION",
                           "W-LAMINATE-ENGINE", "W-ULTIMATE-LOAD-MESH", "W-DEFLECTION-LARGE", "W-STRENGTH-LOW",
                           "W-LAMINATE-DAMAGE-EXPERIMENTAL", "W-ULTIMATE-NOT-REACHED", "W-CRACK-MESH-LINES",
                           "W-CRACKS-SIDE-BY-SIDE", "W-WINDOW-ENERGY", "W-STRENGTH-LOWERED", "W-TOOTH-COUNT", "W-PRESTRESS-UNSTABLE",
                           "W-LARGE-STATIC-DEFORMATION", "W-BENDING-BUCKLING", "W-LIBRARY-TEMPERATURE"})


# -- format 0.3 -----------------------------------------------------------------------------------

def _json_report(valid: bool, extent, diagnostics, defaults=(), inputs=None) -> dict:
    return {"valid": valid, "extent": list(extent), "diagnostics": [d.as_dict() for d in diagnostics],
            "defaults_applied": list(defaults), "resolved_inputs": inputs or {}}


def _format_03(args, raw: bytes) -> int:
    from .diagnostics import error_lines, exit_code, render_text
    from .reader import dumps
    from .resolve import resolve_text
    if args.cmd == "fix":
        return _fix(args, raw)
    result = resolve_text(raw)
    doc = result.document()
    found = list(result.diagnostics)
    if args.cmd == "validate" and doc is not None:
        from .geometry_engine3d import mesher_missing
        found += mesher_missing(doc)                    # run refuses it; here it is only a warning
        from .phase_change2d_regions import mesh_time_notes
        found += mesh_time_notes(doc)                   # refusals that need the mesh: noted, checked by run
    code = exit_code(found, getattr(args, "strict", False))
    if args.cmd == "validate":
        if args.json:
            print(dumps(_json_report(code == 0, result.extent, found, result.defaults_applied,
                                     doc.resolved_inputs() if doc is not None else result.inputs),
                        indent=2, ensure_ascii=False))
            return code
        for line in result.extent:
            print(line)
        if doc is not None:
            print(doc.summary())
        if found:
            print(render_text(found))
        return code
    if args.cmd == "explain":
        if doc is None:
            print(render_text(found), file=sys.stderr)
            return 2
        rows = explain_rows(result)
        if args.json:
            print(dumps(_jsonable(rows), indent=2, ensure_ascii=False))
        else:
            for row in rows:
                print(_explain_text(row))
        return 0
    if not args.quiet:
        for line in result.extent:
            print(line)
        if found:
            print(render_text(found))
    if code == 2:
        for line in error_lines(found):
            print(f"error: {line}", file=sys.stderr)
        return 2
    if code == 3:
        print("error: refused under --strict: the document has unacknowledged warnings (or an assumed library "
              "datum); acknowledge them with accept, or run without --strict", file=sys.stderr)
        return 3
    return _run(args, doc)


def explain_rows(result) -> list[dict]:
    """One row per input slot: every authored input, then every default the reader applied."""
    from .reader import display_path, split_path
    from .resolve import _MISSING, _lookup
    rows = [{"path": path, **entry, "default": False} for path, entry in result.inputs.items()]
    rows += _enum_rows(result, set(result.inputs))
    for d in result.defaults_applied:
        segments = split_path(d["path"])
        slot = result.table.match(segments, result.tree)
        quantity = slot[0].get("quantity") if slot else None
        value = _lookup(result.si, segments)
        row = {"path": display_path(segments), "authored": None, "value": None if value is _MISSING else value,
               "default": True, "reason": d["reason"], "default_value": d["value"]}
        if quantity is not None:
            from physmat.units import quantity as registry_quantity
            row["unit"] = registry_quantity(quantity).unit
        rows.append(row)
    return rows


def _enum_rows(result, listed) -> list[dict]:
    """One row per authored input whose slot is an enum (a physics type, a support, ``model.type``,
    ``element_order``, …), in document order: its value as written, ``kind`` "enum"."""
    from .reader import display_path
    rows = []

    def walk(node, segments):
        if isinstance(node, dict):
            for key, value in node.items():
                walk(value, segments + [key])
            return
        if isinstance(node, list) and any(isinstance(v, (dict, list)) for v in node):
            for i, value in enumerate(node):
                walk(value, segments + [i])
            return
        if not segments or isinstance(node, list):
            return
        path = display_path(segments)
        if path in listed or not any(s.get("kind") == "enum" for s in result.table.match(segments, result.tree)):
            return
        rows.append({"path": path, "authored": node, "value": node, "kind": "enum",
                     "default": False})

    if result.table is not None and isinstance(result.tree, dict):
        walk(result.tree, [])
    return rows


def _jsonable(value):
    """``value`` with every complex number written as ``{"re": .., "im": ..}`` (the document's form), for JSON."""
    if isinstance(value, complex):
        return {"re": value.real, "im": value.imag}
    if isinstance(value, dict):
        return {k: _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    return value


def _explain_text(row: dict) -> str:
    value = row.get("value")
    unit = row.get("unit")
    shown = f"{value!r}" + (f" {unit}" if unit and unit != "1" else "")
    if row["default"]:
        return f"{row['path']}: default {json.dumps(row['default_value'], default=str)} = {shown}  ({row['reason']})"
    authored = row["authored"]
    written = authored if isinstance(authored, str) else json.dumps(authored, default=str)
    if row.get("kind") == "enum":                   # a choice among names: its value as written, nothing to convert
        return f"{row['path']}: {written}"
    extra = f"  (length_unit {row['length_unit']})" if row.get("length_unit") else ""
    return f"{row['path']}: {written} = {shown}{extra}"


def _fix(args, raw: bytes) -> int:
    from .fix import apply_fixes
    report = apply_fixes(raw)
    if report.data is None:
        for problem in report.problems:
            print(f"error: {problem}", file=sys.stderr)
        return 2 if not report.readable else 1
    log = sys.stdout if args.in_place else sys.stderr
    for item in report.applied:
        print(f"fixed {item['path']}: {item['written']} -> {json.dumps(item['fix'], ensure_ascii=False)} "
              f"({item['code']})", file=log)
    for d in report.suggestions:
        shown = ", ".join(json.dumps(s.value, ensure_ascii=False) for s in d.suggestions)
        print(f"not applied: {d.path}: {d.code}, suggestion {shown} (changes the value; edit by hand)", file=log)
    if args.in_place:
        Path(args.model).write_bytes(report.data)
        print(f"{len(report.applied)} fix(es) written to {args.model}", file=log)
    else:
        sys.stdout.buffer.write(report.data) if hasattr(sys.stdout, "buffer") else \
            sys.stdout.write(report.data.decode("utf-8"))
        sys.stdout.flush()
    return 0


def _optimize(args) -> int:
    from .optimization import MAX_EVALUATIONS, optimize
    try:
        spec = json.loads(Path(args.spec).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        spec = None                                   # optimize refuses it in its own words
    if isinstance(spec, dict) and isinstance(spec.get("starts"), dict):
        count, budget = spec["starts"].get("count"), spec.get("max_evaluations", MAX_EVALUATIONS)
        if isinstance(count, int) and isinstance(budget, int):
            print(f"budget: {count} starts x {budget} = {count * budget} runs",
                  file=sys.stderr if args.json else sys.stdout)
    try:
        result = optimize(args.spec, workers=args.workers)
    except DocumentError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.out is not None:
        try:
            result.save(args.out)
        except (OSError, ValueError, DocumentError) as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1
    print(json.dumps(result.as_dict(), indent=2, allow_nan=False) if args.json else result.report())
    return 0 if result.converged else 1


def _uncertainty(args) -> int:
    from .uncertainty_analysis import uncertainty, uncertainty_plan
    try:
        plan = uncertainty_plan(args.spec)
    except DocumentError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    words = (f"plan: {plan['total']} runs ({plan['replicates']} replicates of {plan['per_replicate']}"
             + (f", and {plan['morris']} Morris runs" if plan["morris"] else "") + ")")
    if args.plan:
        print(json.dumps(plan) if args.json else words)
        return 0
    if args.resume and args.out is None:
        print("error: --resume needs -o, the folder of the samples to continue", file=sys.stderr)
        return 2
    print(words, file=sys.stderr if args.json else sys.stdout, flush=True)
    try:
        result = uncertainty(args.spec, out=args.out, resume=args.resume, workers=args.workers)
    except DocumentError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result.as_dict(), indent=1, allow_nan=False) if args.json else result.report())
    return 0 if not result.failures else 3


def _geometry(path: str, component: str | None) -> int:
    """The region complex of a version 1 geometry block, read from the file without the
    physics validation of ``Document.load`` so that every component the engine takes is shown."""
    from .geometry_document import GeometryError, parse
    from .geometry_engine import evaluate
    try:
        raw = Path(path).read_bytes()
        if declares_v03(raw):
            from .reader import loads
            data = loads(raw)
        else:
            data = json.loads(Path(path).read_text(encoding="utf-8"))
    except RecursionError:
        from .reader import too_deep
        print(f"error: {too_deep()}", file=sys.stderr)
        return 2
    except (OSError, json.JSONDecodeError, DocumentError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    from .multiphysics import ENVELOPE
    if isinstance(data, dict) and data.get("openphysics") not in ("0.3", ENVELOPE):
        from .resolve import format_refusal
        print(f"error: {format_refusal(data).message}", file=sys.stderr)       # refused by name (E-FORMAT)
        return 2
    geometry = data.get("geometry") if isinstance(data, dict) else None
    if not isinstance(geometry, dict) or "version" not in geometry:
        print("error: the document has a flat geometry block (no version); the region complex needs a version 1 "
              "block (see docs/packages/simcase/geometry_document.md)", file=sys.stderr)
        return 2
    try:
        model = parse(data)
        rc = evaluate(model, component)
    except GeometryError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(rc.summary(model))
    return 0


if __name__ == "__main__":
    sys.exit(main())
