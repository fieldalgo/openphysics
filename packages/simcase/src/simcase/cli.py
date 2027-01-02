# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Command line:  simcase run model.json [-o outdir] [--workers N] [--resume]  |  simcase validate model.json  |  simcase example NAME [-o model.json]
|  simcase derive <result dir> <requests.json>
|  simcase material <result dir> [--into model.json --name NAME -o new.json]
|  simcase evidence <result dir | model.json> [--checks] [--language en|ko] [--json]
|  simcase optimize spec.json [-o outdir] [--workers N] [--json] [--strict]
|  simcase uncertainty spec.json [-o outdir] [--plan] [--resume] [--workers N] [--json]
   [--strict]

Format 0.3 documents (``"openphysics": "0.3"``) also get ``simcase explain`` (every input with
its authored text and SI value) and ``simcase fix`` (apply the value-preserving fixes);
``validate`` and ``run`` print each component's extent line and every diagnostic, ``--json``
gives the same as JSON and ``--strict`` refuses warnings: before the solve nothing is run, and a
warning the run itself adds ends it with exit code 3 with the results written. Exit codes: 0 valid
(and run succeeded), 1 run failure, 2 document errors, 3 refused only because of ``--strict``.
``material`` prints the result of a 3D homogenization document as a material of another document, or adds
it to a copy of one (``--into``): exit 2 when the cell gives no such material.
``evidence`` shows what the document types of a result or a document were validated against, the criteria recorded as not
met, the run's warnings and its balances (``simcase.result_evidence``); it runs nothing: exit 0, or 2 when the input
cannot be read.
``optimize`` runs a design optimization spec (``simcase.optimize``): exit 0 when it converged,
1 when it did not (not converged, infeasible or a failed run), 2 when the spec is refused.
``uncertainty`` runs an uncertainty and sensitivity spec (``simcase.uncertainty``) after printing
its run budget (``--plan``: the budget only): exit 0 when every sample ran, 3 when some samples
failed (they are listed), 2 when the spec is refused. Both take ``--strict`` (exit 3).
"""

from __future__ import annotations

if __name__ == "__main__":                                     # python -m simcase.cli: as simcase.__main__, before NumPy
    from . import limit_blas_threads
    limit_blas_threads()

import argparse
import json
import os
import sys
from pathlib import Path

from . import examples
from .runner import run
from .schema import Document, DocumentError, declares_v03


def _example(args, parser) -> int:
    if args.list == (args.name is not None):
        parser.error("give one example's name, or --list")
    if args.list and args.out is not None:
        parser.error("-o writes one example; --list prints")
    if args.list:
        rows = examples.table()
        width, kinds = max(len(r[0]) for r in rows), max(len(r[1][0]) for r in rows)
        for name, types, description, needs in rows:
            more = f" (with {', '.join(types[1:])})" if types[1:] else ""
            print(f"{name:{width}}  {types[0]:{kinds}}  {description}{more}{f" [needs {' and '.join(needs)}]" if needs else ''}")
        return 0
    if args.name not in examples.names():
        import difflib
        near = difflib.get_close_matches(args.name, examples.names(), n=3)
        parser.error(f"no example {args.name!r}" + (f"; did you mean {' or '.join(near)}?" if near else "")
                     + " python -m simcase example --list shows them all")
    text = json.dumps(examples.document(args.name), indent=2)
    if args.out is None:
        print(text)
        return 0
    try:
        Path(args.out).write_text(text + "\n", encoding="utf-8", newline="\n")
    except OSError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(f"{args.name} written to {args.out}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="simcase", description="run a simulation model document")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run a document end to end")
    r.add_argument("model")
    r.add_argument("-o", "--out", default=None, help="output folder (default: <model>_results)")
    r.add_argument("-q", "--quiet", action="store_true")
    r.add_argument("--strict", action="store_true", help="refuse a format 0.3 document with unacknowledged warnings")
    r.add_argument("--resume", action="store_true",
                   help="go on with a multiphysics sweep that was ended: solve the points that its output folder does not have")
    r.add_argument("--workers", type=int, default=None, metavar="N",
                   help="solve the points of a multiphysics sweep in N processes (default: one after another)")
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
    e = sub.add_parser("example", help="print an example document, or list them all")
    e.add_argument("name", nargs="?", help="an example's name; --list shows them")
    e.add_argument("-o", "--out", default=None, help="write the document to this file, as UTF-8, instead of printing it")
    e.add_argument("--list", action="store_true", help="list every example: its name, physics types and description")
    dv = sub.add_parser("derive", help="evaluate derived values (probes, integrals, fluxes, sections) on a saved result")
    dv.add_argument("result", help="a saved result directory (fields.npz and summary.json)")
    dv.add_argument("requests", help="a JSON file holding a list of requests, as in results.derived")
    dv.add_argument("--json", action="store_true", help="print the values as JSON")
    hm = sub.add_parser("material", help="print the result of a 3D homogenization document as a materials entry, or "
                                         "add it to a copy of a document")
    hm.add_argument("result", help="a saved result directory (fields.npz and summary.json)")
    hm.add_argument("--into", default=None, metavar="MODEL", help="the document to copy with the material added")
    hm.add_argument("--name", default=None, help="the material's name in that document")
    hm.add_argument("-o", "--out", default=None, help="the new document file (with --into; never overwritten)")
    ev = sub.add_parser("evidence", help="show how far a result can be trusted: what its type was checked against, the "
                                         "criteria not met, the run's warnings and balances")
    ev.add_argument("source", help="a saved result directory, or a format 0.3 document (which is not run)")
    ev.add_argument("--checks", action="store_true", help="print every recorded check with its case, threshold and "
                    "measured value")
    ev.add_argument("--language", default="en", help="en (default) or ko")
    ev.add_argument("--json", action="store_true", help="print everything as JSON")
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
    for search in (o, u):
        search.add_argument("--strict", action="store_true", help="run nothing when the model has unacknowledged "
                            "warnings, and exit 3 when a run raised one")
    m = sub.add_parser("state-space", help="write the model of a saved state-space result in another format")
    m.add_argument("results", help="the result folder of a state-space document (state_space.npz and summary.json)")
    m.add_argument("--format", required=True, choices=["npz", "mat", "fmu"], help="NumPy, MATLAB or FMI Co-Simulation")
    m.add_argument("--fmi", default=None, choices=["3.0", "2.0"], help="the version of FMI of an FMU (default: 3.0)")
    m.add_argument("--name", default=None, help="the name of the model in an FMU (default: the document's name)")
    m.add_argument("-o", "--out", default=None, help="the file to write (default: state_space.<format> in the folder)")
    args = ap.parse_args(argv)

    if args.cmd == "example":
        return _example(args, e)
    if args.cmd == "geometry":
        return _geometry(args.model, args.component)
    if args.cmd == "derive":
        return _derive(args)
    if args.cmd == "evidence":
        return _evidence(args)
    if args.cmd == "state-space":
        return _state_space(args)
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


def _state_space(args) -> int:
    from .state_space_documents import write_model
    try:
        path = write_model(args.results, args.format, name=args.name, output=args.out, fmi_version=args.fmi)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(f"model written to {path}")
    return 0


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


def _evidence(args) -> int:
    from .result_evidence import EvidenceError, evidence, render_text
    try:
        found = evidence(args.source, language=args.language)
    except EvidenceError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if hasattr(sys.stdout, "reconfigure"):                       # a console whose code page lacks a character
        sys.stdout.reconfigure(errors="backslashreplace")
    print(json.dumps(found, indent=2, ensure_ascii=False) if args.json else render_text(found, checks=args.checks))
    return 0


def _material(args) -> int:
    from .effective_material import (HomogenizedMaterialError, document_problems, homogenized_material,
                                     write_with_material)
    given = [args.into is not None, args.name is not None, args.out is not None]
    if any(given) and not all(given):
        print("error: --into, --name and --out go together", file=sys.stderr)
        return 2
    try:
        found = homogenized_material(Path(args.result))
        written, omitted = found.material, found.omitted
        if args.into is not None:
            out, written, left_out = write_with_material(args.into, args.name, found.material, args.out)
            omitted = omitted or left_out
    except HomogenizedMaterialError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if omitted:
        print(f"note: {omitted}", file=sys.stderr)
    if args.into is None:
        print(json.dumps(found.material, indent=2, ensure_ascii=False))
    else:
        print(f"wrote {out} with materials.{args.name}: {written['source']}")
        for problem in document_problems(out):               # written all the same: the rest may be edited next
            print(f"note: {out} does not run as it stands: {problem}", file=sys.stderr)
    return 0


def _coded_heads(exc) -> list[str]:
    """``error <code> at <path>`` of each error diagnostic of a refusal, the head line ``render_text`` gives."""
    return [str(d).splitlines()[0] for d in getattr(exc, "diagnostics", ()) if d.severity == "error"]


def _run(args, doc) -> int:
    out = Path(args.out) if args.out else Path(args.model).with_suffix("").with_name(Path(args.model).stem + "_results")
    from .registry import kind_of
    from .thermal import require_fresh_output
    data = doc.si if doc.si is not None else doc.data
    sweep = doc.views is not None and data["study"].get("type") == "sweep"
    if args.resume and not sweep:
        print("error: --resume is for a multiphysics document with a sweep (study.type \"sweep\")", file=sys.stderr)
        return 2
    if args.workers is not None:
        from .points import check_workers
        try:
            check_workers(args.workers)
        except ValueError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        if not sweep:
            print("error: --workers is for a multiphysics document with a sweep (study.type \"sweep\")", file=sys.stderr)
            return 2
    tracking = data["study"].get("tracking") if "study" in data else None
    subspace = (isinstance(tracking, dict) and tracking.get("method") == "electric-l2-subspace-v1"
                and data["study"].get("type") == "sweep")
    if subspace and os.path.lexists(out):
        print(f"error: subspace sweep output already exists: {out}; choose a fresh output directory", file=sys.stderr)
        return 1
    from .electric_joule import document_iteration_method, failure_evidence
    from galerkin.temperature_joule_heating import JouleConvergenceError
    resuming = args.resume and os.path.lexists(out)
    if kind_of(doc.data).fresh_output and not resuming:
        try:
            require_fresh_output(out)
        except OSError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1
    checked = {(d.code, d.path, str(d.message)) for d in doc.diagnostics} if doc.si is not None else set()
    try:
        if doc.views is not None and data["study"].get("type") == "sweep":      # saved point by point as it runs
            result = _run_sweep(args, doc, out, resuming)
            if result is None:
                return _nothing_left(args, doc, out)
        else:
            result = run(doc, verbose=not args.quiet)
    except DocumentError as exc:
        partial = getattr(exc, "partial", None)
        if partial is None:
            # as the refusals found before the run: each error's code and path, then the message
            for line in _coded_heads(exc):
                print(line, file=sys.stderr)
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
    except OSError as exc:
        if data.get("study", {}).get("type") != "sweep":
            raise
        print(f"error: {exc}", file=sys.stderr)      # a sweep saves as it runs: a file that is open elsewhere, a full disk
        return 1
    from .engine_warnings import save
    try:
        save(result, doc, out)                       # a result can still compute what it writes
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    results = data.get("results", {})
    from .diagnostics import unacknowledged_warnings
    # the document passed the check before the solve, so under --strict every open warning is one the run added
    late = unacknowledged_warnings(doc.diagnostics if doc.si is not None else (),
                                   getattr(getattr(result, "doc", None), "diagnostics", ()))
    code = _late_exit(late, getattr(args, "strict", False))
    told = [d for one in (doc, getattr(result, "doc", None)) for d in getattr(one, "told", ())]      # printed by the run
    raised = [d for d in late if (d.code, d.path, str(d.message)) not in checked and d not in told]
    from .very_hot import CODE as VERY_HOT
    unheard = {(d.code, d.path): d for one in (doc, getattr(result, "doc", None)) if doc.si is not None and one is not None
               for d in one.diagnostics if d.code in ("I-ACCEPT-UNUSED", VERY_HOT) and (d.code, d.path, str(d.message)) not in checked}
    raised += unheard.values()
    if raised and not args.quiet:
        from .diagnostics import render_text
        print("warnings raised by the run:" if any(d.code != VERY_HOT for d in raised) else "notes on the run:")
        print(render_text(raised))
    if doc.views is not None and data["study"].get("type") == "sweep":
        for i in result.refused:
            point = result.points[i]
            print(f"error: point {i} ({point['authored']}) refused: {point['message']}", file=sys.stderr)
        done = sum(p["status"] == "done" for p in result.points)
        print(f"results written to {out}/  (summary.json, sweep.csv, log.txt, model.json, and a folder "
              f"point_<k>/ for each of the {done} solved points of {len(result.points)})")
        return 2 if result.refused else code
    if doc.views is not None:                    # a multiphysics run: one folder per physics
        folders = ", ".join(f"{name}/" for name in doc.views)
        if results.get("plots"):
            folders += " (each with results.png where its kind plots)"
        print(f"results written to {out}/  (summary.json, log.txt, model.json, {folders})")
        return code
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
    return code


def _run_sweep(args, doc, out, resuming):
    """The result of a multiphysics sweep saved point by point in ``out``, or None when that folder has no point left to
    solve. ``resuming``: the folder is there, and has to be this document's, solved by this version of simcase."""
    from . import __version__
    from ._sweep_folder import NAME, Claim
    from .multiphysics import run as run_coupled
    from .multiphysics_sweep import MEMORY, left_in
    claim, left = Claim(), True
    try:
        if resuming:
            version = claim.take(out)
            points, summary = left_in(doc, out)
            count = len(summary["study"]["points"])
            if not points:
                left = False
                return None
            if version is None:
                raise ValueError(f"{out} does not say by which version of simcase its points were solved (it has no whole {NAME}), and those "
                                 "of another version could differ; solve all points in another folder")
            if version != __version__:
                raise ValueError(f"{out} was solved by simcase {version}, and this is {__version__}: its points could differ from those "
                                 "solved now; solve all points in another folder, or go on with that version")
            if not args.quiet:
                print(f"{out} has {count - len(points)} of {count} points; solving the other {len(points)}")
        result = run_coupled(doc, verbose=not args.quiet, outdir=out, workers=args.workers, resume=resuming, _begun=claim.begin)
        left = any(MEMORY in p.get("message", "") for p in result.points)
        return result
    finally:
        claim.end(left)


def _nothing_left(args, doc, out) -> int:
    """Say so, with the exit code of the run that solved the folder."""
    from .multiphysics_sweep import left_in
    summary = left_in(doc, out)[1]
    entries = summary["study"]["points"]
    refused = [i for i, entry in enumerate(entries) if entry["status"] == "refused"]
    for i in refused:
        print(f"error: point {i} ({entries[i]['authored']}) refused: {entries[i]['message']}", file=sys.stderr)
    print(f"{out} has every point of this sweep: nothing is left to solve, and nothing was changed")
    warned = any(d["severity"] == "warning" and d.get("acknowledged") is None for d in summary["diagnostics"])
    return 2 if refused else 3 if warned and args.strict else 0


def _open_strictly(found) -> list[str]:
    """``<code> at <path>`` of each diagnostic that ``--strict`` refuses a document for, each once."""
    from .diagnostics import STRICT_INFOS
    return list(dict.fromkeys(f"{d.code} at {d.path or 'the document'}" for d in found
                              if d.severity == "warning" and d.acknowledged is None or d.code in STRICT_INFOS))


def _late_exit(late, strict: bool) -> int:
    """3 under ``--strict`` when the run itself added a warning nobody acknowledged, else 0."""
    if not strict or not late:
        return 0
    print(f"error: refused under --strict: the run raised {', '.join(sorted({d.code for d in late}))} "
          "(unacknowledged); the results are written; acknowledge it with accept in the physics entry, or run "
          "without --strict", file=sys.stderr)
    return 3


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
    result = resolve_text(raw, base_directory=Path(args.model).resolve().parent)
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
              f"datum): {'; '.join(_open_strictly(found))}; acknowledge them with accept, or run without --strict",
              file=sys.stderr)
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
        if args.strict and _strict_model(args.spec):
            return 3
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
    if not result.converged:
        return 1
    return _strict_runs(result.warnings) if args.strict else 0


def _strict_model(spec) -> bool:
    """Whether ``--strict`` refuses the model document of an optimize or uncertainty spec, with its words
    printed; a spec or a model that cannot be read is left for the command to refuse."""
    from .diagnostics import exit_code, render_text
    from .optimization import model_of
    try:
        doc = Document.from_dict(model_of(spec))
    except DocumentError:
        return False
    if exit_code(doc.diagnostics, True) != 3:
        return False
    print(render_text(doc.diagnostics), file=sys.stderr)
    print("error: refused under --strict: the model has unacknowledged warnings (or an assumed library datum); "
          "nothing was run", file=sys.stderr)
    return True


def _strict_runs(warnings: dict) -> int:
    """3 when runs of an optimize or uncertainty command raised warnings nobody acknowledged, else 0."""
    if not warnings:
        return 0
    print(f"error: refused under --strict: runs raised {', '.join(warnings)} (unacknowledged); the result is "
          "complete; acknowledge it with accept in the model's physics entry, or run without --strict", file=sys.stderr)
    return 3


def _uncertainty(args) -> int:
    from .uncertainty_analysis import uncertainty, uncertainty_plan
    try:
        plan = uncertainty_plan(args.spec)
    except DocumentError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    words = (f"plan: {plan['total']} runs ({plan['replicates']} replicates of {plan['per_replicate']}"
             + (f", and {plan['morris']} Morris runs" if plan["morris"] else "")
             + (f", and at most {plan['surrogate']} runs of the delta method" if plan.get("surrogate") else "") + ")")
    if args.plan:
        print(json.dumps(plan) if args.json else words)
        return 0
    if args.resume and args.out is None:
        print("error: --resume needs -o, the folder of the samples to continue", file=sys.stderr)
        return 2
    if args.strict and _strict_model(args.spec):
        return 3
    print(words, file=sys.stderr if args.json else sys.stdout, flush=True)
    try:
        result = uncertainty(args.spec, out=args.out, resume=args.resume, workers=args.workers)
    except DocumentError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result.as_dict(), indent=1, allow_nan=False) if args.json else result.report())
    if result.failures:
        return 3
    if args.strict and SURROGATE_FLAG in result.warnings:
        print(f"note: {SURROGATE_FLAG} is the delta method's own flag; it cannot be acknowledged: sample the inputs, "
              "or run without --strict", file=sys.stderr)
    return _strict_runs(result.warnings) if args.strict else 0


#: the delta method's flag (simcase.uncertainty_analysis.SURROGATE_CODE)
SURROGATE_FLAG = "W-UNCERTAINTY-SURROGATE"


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
