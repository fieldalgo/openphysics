# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Re-pin a stored reference record to its edited generator, only when the generator still gives its values.

A record of ``openphysics.reference-values/1`` pins its generator by ``generator.sha256``
(docs/stored-reference-values.md), so any edit of the generator, even one that cannot change a
number, fails the audit ``tools/tests/test_reference_values.py`` until the record is re-pinned.
This tool does that re-pin without trusting the editor:

1. It checks the record as ``studies/reference_restamp.py`` does: its stored hashes follow from its
   inputs and values, and its regeneration chain joins its content hash.
2. It runs the recorded ``generator.command`` with this interpreter for ``python`` and a temporary
   directory for the output placeholder (``OUTPUT_DIR``: the regenerated record is read from
   ``OUTPUT_DIR/<record file name>``; ``OUTPUT.json``: from that file). The command runs from the
   repository root when it names the generator by its repository path, else from the generator's
   folder when it names it by its file name. Any other command is refused.
3. It compares the regenerated record with the stored one: the same arrays with the same dtype,
   shape and bits, the same inputs, and the same reference tools and versions. The record format
   defines no tolerance (``gate`` and ``tolerance`` keys are forbidden), so equality is exact. On any
   difference it prints each one and refuses; the stored record is not touched.
4. Only then it sets ``generator.sha256`` to the generator's LF-normalized hash, ``product_commit`` to
   ``git rev-parse HEAD`` and ``clean`` to whether the tracked tree, apart from the records being
   re-pinned, equals HEAD, and appends one ``restamp`` regeneration entry (reason, review and approval
   from the caller) whose content hashes are the record's unchanged one.

A tree with tracked changes other than those records is refused before anything runs, unless
``--allow-dirty`` is given; then ``clean`` is written as false and the changed paths are printed and named
in the regeneration entry's reason. Each commit must pass the audit, so the usual re-pin leaves only the
generator edit uncommitted and commits it with the re-pinned records.

Usage, from the repository root::

    python tools/repin_reference.py RECORD.json [RECORD.json ...] --reason TEXT --review TEXT --approval TEXT
    python tools/repin_reference.py --generator studies/x.py --reason TEXT --review TEXT --approval TEXT
    python tools/repin_reference.py RECORD.json --dry-run      # run and compare only; write nothing

Standard library and NumPy only; it imports neither the product nor a reference tool.
"""
import argparse
import datetime
import hashlib
import importlib.util
import json
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PLACEHOLDERS = ("OUTPUT_DIR", "OUTPUT.json")
PRIVATE = "private research repository"
PROCEDURE = "docs/stored-reference-values.md#re-pinning-an-edited-generator"


def _restamp_module(root):
    spec = importlib.util.spec_from_file_location("reference_restamp", Path(root) / "studies" / "reference_restamp.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def text_digest(path):
    """The LF-normalized SHA-256 the audit compares with ``generator.sha256``."""
    data = Path(path).read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(data).hexdigest()


def _git(root, *args):
    return subprocess.run(["git", *args], cwd=root, capture_output=True, text=True, check=True).stdout


def tree_state(root, records):
    """(HEAD, tracked paths that differ from HEAD other than ``records``; a rename or copy as ``old -> new``)."""
    head = _git(root, "rev-parse", "HEAD").strip()
    keep = {Path(r).resolve() for r in records}
    changed = []
    entries = iter(_git(root, "status", "--porcelain=v1", "-z", "--untracked-files=no").split("\0"))
    for line in entries:
        if not line:
            continue
        paths = [line[3:]]
        if "R" in line[:2] or "C" in line[:2]:
            # a rename or copy is one entry "XY new\0old\0": its source path follows as the next field
            paths.insert(0, next(entries))
        if any((Path(root) / name).resolve() not in keep for name in paths):
            changed.append(" -> ".join(paths))
    return head, sorted(changed)


def _arrays(values):
    out = {}
    for v in values:
        if "data" in v:
            out[v["name"]] = np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"])
        else:
            out[v["name"]] = (np.asarray(v["real"], dtype=float) + 1j * np.asarray(v["imag"], dtype=float)
                              ).astype(v["dtype"]).reshape(v["shape"])
    return out


def differences(stored, fresh):
    """Every difference between a stored and a regenerated record that a re-pin may not carry; [] if none."""
    found = []
    if "payload" in stored or "payload" in fresh:
        return ["a payload record: this tool compares inline values only"]
    old, new = _arrays(stored["values"]), _arrays(fresh["values"])
    for name in sorted(set(old) | set(new)):
        if name not in new or name not in old:
            found.append(f"{name}: only in the {'stored' if name in old else 'regenerated'} record")
            continue
        a, b = old[name], new[name]
        if (a.dtype.str, a.shape) != (b.dtype.str, b.shape):
            found.append(f"{name}: dtype/shape {b.dtype.str} {b.shape} against stored {a.dtype.str} {a.shape}")
        elif a.tobytes() != b.tobytes():
            diff = np.abs(b.astype(complex) - a.astype(complex))
            scale = np.maximum(np.abs(a.astype(complex)), np.finfo(float).tiny)
            found.append(f"{name}: {int(np.count_nonzero(a != b))} of {a.size} entries differ; max |diff| "
                         f"{diff.max():.3e}, max relative {np.max(diff / scale):.3e}")
    if fresh.get("inputs") != stored["inputs"]:
        keys = sorted(k for k in set(stored["inputs"]) | set(fresh.get("inputs", {}))
                      if stored["inputs"].get(k) != fresh.get("inputs", {}).get(k))
        found.append(f"inputs differ at the keys {keys}")
    versions = lambda r: [(t.get("tool"), t.get("version")) for t in r.get("references", [])]
    if versions(fresh) != versions(stored):
        found.append(f"reference tools {versions(fresh)} against stored {versions(stored)}")
    return found


def regenerate(record, record_path, root, workdir, timeout=None):
    """Run the record's generator command into ``workdir``; return (fresh record, seconds, argv, cwd)."""
    generator = record["generator"]
    if generator["path"] == PRIVATE or generator["sha256"] is None:
        raise SystemExit(f"{record_path.name}: its generator is not in this repository; nothing to re-run")
    argv = shlex.split(generator["command"])
    holders = [t for t in argv if t in PLACEHOLDERS]
    if len(holders) != 1 or ";" in generator["command"] or len(argv) < 2 or argv[0] != "python":
        raise SystemExit(f"{record_path.name}: the recorded command {generator['command']!r} is not "
                         f"'python <generator> ...' with one output placeholder ({' or '.join(PLACEHOLDERS)}); "
                         "nothing run")
    if argv[1] == generator["path"]:
        cwd = Path(root)
    elif argv[1] == Path(generator["path"]).name:
        cwd = Path(root) / Path(generator["path"]).parent
    else:
        raise SystemExit(f"{record_path.name}: the recorded command runs {argv[1]!r}, not the generator "
                         f"{generator['path']!r}; nothing run")
    if holders[0] == "OUTPUT_DIR":
        target, output = Path(workdir), Path(workdir) / record_path.name
    else:
        target = output = Path(workdir) / record_path.name
    run = [sys.executable] + [str(target) if t == holders[0] else t for t in argv[1:]]
    print(f"{record_path.name}: running {shlex.join(run)} (in {cwd})", flush=True)
    start = time.perf_counter()
    proc = subprocess.run(run, cwd=cwd, timeout=timeout)
    seconds = time.perf_counter() - start
    if proc.returncode != 0:
        raise SystemExit(f"{record_path.name}: the generator exited with status {proc.returncode}; nothing re-pinned")
    if not output.is_file():
        raise SystemExit(f"{record_path.name}: the generator wrote no {output.name}; nothing re-pinned")
    return json.loads(output.read_text(encoding="utf-8")), seconds, run, cwd


def repin(record_path, *, reason, review, approval, root=ROOT, allow_dirty=False, dry_run=False, also=(),
          date=None, timeout=None):
    """Re-pin one record; returns "re-pinned", "nothing to re-pin" or "matches" (dry run)."""
    root = Path(root)
    record_path = Path(record_path).resolve()
    restamp = _restamp_module(root)
    if not dry_run:
        for name, text in (("reason", reason), ("review", review), ("approval", approval)):
            if not isinstance(text, str) or not text.strip():
                raise SystemExit(f"{record_path.name}: a re-pin needs a non-empty {name}; nothing run")
    record = json.loads(record_path.read_text(encoding="utf-8"))
    if "values" not in record:
        raise SystemExit(f"{record_path.name}: a payload record; this tool re-pins records with inline values only")
    values_sha256 = restamp._values_sha256(record["values"])
    content_sha256 = hashlib.sha256(restamp._canonical({"inputs": record["inputs"],
                                                        "values_sha256": values_sha256})).hexdigest()
    if (values_sha256, content_sha256) != (record.get("values_sha256"), record["content_sha256"]):
        raise SystemExit(f"{record_path.name}: the stored hashes do not follow from its inputs and values; nothing run")
    restamp._check_chain(record_path.name, record["regeneration"], content_sha256)
    head, dirty = tree_state(root, [record_path, *also])
    if dirty and not allow_dirty:
        raise SystemExit(f"{record_path.name}: tracked changes besides the records being re-pinned: {dirty}; commit "
                         "them first (product_commit names HEAD), or pass --allow-dirty to record clean: false; "
                         "nothing run")
    generator_sha256 = text_digest(root / record["generator"]["path"])
    with tempfile.TemporaryDirectory(prefix="repin_") as workdir:
        fresh, seconds, run, cwd = regenerate(record, record_path, root, workdir, timeout)
    found = differences(record, fresh)
    if found:
        print(f"{record_path.name}: the regenerated record DIFFERS from the stored one:", file=sys.stderr)
        for line in found:
            print(f"  {line}", file=sys.stderr)
        raise SystemExit(f"{record_path.name}: not re-pinned; review the differences above (a value change needs a "
                         f"reviewed rebaseline, never a re-pin: {PROCEDURE}); the stored record is unchanged")
    after = tree_state(root, [record_path, *also])
    if after != (head, dirty) or text_digest(root / record["generator"]["path"]) != generator_sha256:
        raise SystemExit(f"{record_path.name}: HEAD, the tracked tree or the generator changed during the run; "
                         "nothing re-pinned")
    print(f"{record_path.name}: regenerated in {seconds:.1f} s; every array, the inputs and the reference "
          f"versions equal the stored ones (values_sha256 {values_sha256})", flush=True)
    if dirty:
        print(f"{record_path.name}: tracked changes at HEAD {head}: {dirty}; clean is recorded as false")
    if dry_run:
        return "matches"
    tool_version = ", ".join(f"{t['tool']} {t['version']}" for t in record["references"])
    status = restamp.restamp_record(
        record_path, generator_sha256=generator_sha256, failed_or_discarded=record["failed_or_discarded"],
        reason=f"re-pin after a generator edit; the recorded command regenerated identical values in {seconds:.0f} s"
               + (f"; uncommitted tracked changes at product_commit: {', '.join(dirty)}" if dirty else "")
               + f" ({reason.strip()})",
        review=review, approval=approval, tool_version=tool_version,
        date=date or datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d"),
        generator_fields={"product_commit": head, "clean": not dirty})
    return "re-pinned" if status == "restamped" else "nothing to re-pin"


def records_of(generator, root=ROOT):
    """The tracked records whose generator.path is ``generator``."""
    tracked = _git(root, "ls-files", "-z", "tests/*/reference_values/*/*.json").split("\0")
    found = []
    for name in filter(None, tracked):
        data = json.loads((Path(root) / name).read_text(encoding="utf-8"))
        if isinstance(data, dict) and "schema" in data and data["generator"]["path"] == generator:
            found.append(Path(root) / name)
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("records", nargs="*", type=Path, help="record files to re-pin")
    parser.add_argument("--generator", default=None, help="re-pin every tracked record of this generator path")
    parser.add_argument("--reason", default=None, help="why the generator was edited")
    parser.add_argument("--review", default=None, help="the review of the edit")
    parser.add_argument("--approval", default=None, help="who approved it and when")
    parser.add_argument("--allow-dirty", action="store_true", help="run with other tracked changes; records clean: false")
    parser.add_argument("--dry-run", action="store_true", help="run and compare only; write nothing")
    args = parser.parse_args(argv)
    records = list(args.records) + (records_of(args.generator) if args.generator else [])
    if not records:
        raise SystemExit("no record given (pass record files or --generator PATH)")
    records = [Path(r).resolve() for r in records]
    for record in records:
        status = repin(record, reason=args.reason, review=args.review, approval=args.approval,
                       allow_dirty=args.allow_dirty, dry_run=args.dry_run, also=records)
        print(f"{record.name}: {status}")


if __name__ == "__main__":
    main()
