# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CT10 of the CAD contact corpus: documents without a contact entry give every record bit for bit as before contract
version 17 section 11.

Runs the wired cases of the structural, physics, assembly, coupling and modes corpora in two checkouts (the main commit
the contact solve starts from, and the contact build), each with its own CAD worker, and compares every Studio run's
record (values, field and surface; the embedded document, the run's identity and its measured block left out) by a key
of the run's inputs.

    python studies/cad_contact_records_unchanged.py BEFORE_TREE BEFORE_WORKER AFTER_TREE AFTER_WORKER [--out DIR]

Each tree needs its compiled mesher; the two runs go one after the other. The table printed at the end counts the runs,
the keys found in both, those equal and those that differ (with the test and the parts that differ), and lists the keys
found in one tree only with whether a record of the same hashes exists in the other (a run whose inputs carry a value
that changes from run to run, such as a sweep's job document). This file is also the pytest plugin that records the
runs (``-p cad_contact_records_unchanged`` with ``CT10_OUT`` set)."""
import argparse
import collections
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

RUNNERS = ["tests/simcase/test_cad_structure_runner.py", "tests/simcase/test_cad_physics_runner.py",
           "tests/simcase/test_cad_assembly_runner.py", "tests/simcase/test_cad_coupling_runner.py",
           "tests/simcase/test_cad_modes_runner.py"]
PARTS = ("values", "field", "surface")


def _digest(x):
    return hashlib.sha256(json.dumps(x, sort_keys=True, default=str).encode()).hexdigest()


# ---- the plugin --------------------------------------------------------------------------------

def _wrap(module, name, out):
    original = getattr(module, name)

    def run(*args, **kwargs):
        reply = original(*args, **kwargs)
        inputs = [module.__name__, name, args, {k: v for k, v in kwargs.items() if k != "jobs"}]
        row = {"key": _digest(inputs), "test": os.environ.get("PYTEST_CURRENT_TEST", "").split(" ")[0],
               "ok": bool(isinstance(reply, dict) and reply.get("ok"))}
        record = reply.get("record") if isinstance(reply, dict) else None
        if record:
            row.update({p: _digest(record.get(p)) for p in PARTS})
        elif isinstance(reply, dict):
            row["refusal"] = _digest({k: reply.get(k) for k in ("code", "path", "params")})
        with open(out, "a", encoding="utf-8") as f:
            f.write(json.dumps(row) + "\n")
        return reply
    setattr(module, name, run)


def pytest_configure(config):
    out = os.environ.get("CT10_OUT")
    if out:
        from simcase.studio import cad_heat, cad_study
        _wrap(cad_study, "run", out)
        _wrap(cad_heat, "run", out)


# ---- the comparison ----------------------------------------------------------------------------

def record(tree, worker, out, runners=RUNNERS):
    out.unlink(missing_ok=True)
    env = dict(os.environ, CT10_OUT=str(out), OPENPHYSICS_CAD_WORKER=str(worker),
               OPENPHYSICS_CAD_CACHE=str(out.with_suffix(".cache")),
               PYTHONPATH=os.pathsep.join([str(Path(__file__).resolve().parent), os.environ.get("PYTHONPATH", "")]))
    done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-p",
                           "cad_contact_records_unchanged", *runners], cwd=tree, env=env, check=False)
    print(f"{tree}: pytest exit {done.returncode}", flush=True)
    return [json.loads(line) for line in out.read_text(encoding="utf-8").splitlines()]


def compare(before, after):
    by = [collections.defaultdict(list), collections.defaultdict(list)]
    for side, rows in zip(by, (before, after)):
        for r in rows:
            side[r["key"]].append(r)
    common = set(by[0]) & set(by[1])
    differ = []
    for k in sorted(common):
        a, b = by[0][k][0], by[1][k][0]
        parts = [p for p in ("ok", *PARTS, "refusal") if a.get(p) != b.get(p)]
        if parts:
            differ.append((a["test"], parts))
    print(f"runs {len(before)} / {len(after)}; keys {len(by[0])} / {len(by[1])}; in both {len(common)}; equal "
          f"{len(common) - len(differ)}; differ {len(differ)}")
    for test, parts in differ:
        print(f"  differs: {test}: {', '.join(parts)}")
    for name, mine, other in (("before", by[0], by[1]), ("after", by[1], by[0])):
        hashes = {tuple(r.get(p) for p in PARTS) for rows in other.values() for r in rows}
        for k in sorted(set(mine) - set(other)):
            r = mine[k][0]
            same = tuple(r.get(p) for p in PARTS) in hashes
            print(f"  only {name}: {r['test']} (a record of the same hashes in the other tree: {same})")
    return not differ


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("before_tree", type=Path)
    ap.add_argument("before_worker", type=Path)
    ap.add_argument("after_tree", type=Path)
    ap.add_argument("after_worker", type=Path)
    ap.add_argument("--out", type=Path, default=Path.cwd(), help="where the two runs' rows are written")
    ap.add_argument("--runner", action="append", help="a runner file to run instead of the five (repeatable)")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    runners = args.runner or RUNNERS
    before = record(args.before_tree.resolve(), args.before_worker.resolve(), args.out.resolve() / "ct10-before.jsonl",
                    runners)
    after = record(args.after_tree.resolve(), args.after_worker.resolve(), args.out.resolve() / "ct10-after.jsonl",
                   runners)
    sys.exit(0 if compare(before, after) else 1)


if __name__ == "__main__":
    main()
