# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored meshio readings of the VTU fixtures VTK wrote (tests/simcase/data/vtu).

meshio 5.3.5's reader (meshio.read) on each of the seven fixtures, held here as plain numbers: this script
imports only meshio and NumPy (no openphysics package), so the reference stays independent. It records, per
file, what meshio returns and in the order it returns it:

- the points, in meshio's dtype;
- each cell block's node lists, in meshio's node order (its wedges are VTK nodes 0, 2, 1, 3, 5, 4);
- each point array;
- each cell array per cell block;

each with the dtype meshio gives, so a big-endian file keeps its big-endian arrays.

Why stored: meshio 5.3.5 decodes a file's whole appended base64 section with one non-strict
base64.b64decode call. Up to CPython 3.13.12 and 3.14.3 that call stopped at the first padded quad. From
3.13.13 and 3.14.4 (gh-145264) it no longer does, and meshio's appended-base64 reading raises
binascii.Error. So the readings are made once on a Python where meshio reads the files. Install the pinned
environment beside this file into its own virtual environment on CPython 3.12, then run from the repository
root:

    python -m pip install --require-hashes --only-binary :all: -r tests/simcase/reference_values/meshio/requirements.txt
    python tests/simcase/reference_values/meshio/generate_vtu_readings.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record. Nothing is written into the repository unless
OUTPUT.json is the record's path there.
"""
import argparse
import datetime
import hashlib
import json
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np

import meshio

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/simcase/test_reference_exodus_vtu.py"
GENERATOR = "tests/simcase/reference_values/meshio/generate_vtu_readings.py"
FIXTURES = Path("tests/simcase/data/vtu")


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False,
                      ensure_ascii=False).encode("utf-8")


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        array = np.asarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode("utf-8") + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def text_digest(path):
    data = Path(path).read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(data).hexdigest()


def spec(name, array):
    array = np.ascontiguousarray(array)
    return {"name": name, "unit": "1", "dtype": array.dtype.str, "shape": list(array.shape),
            "data": array.ravel().tolist()}


def readings(path):
    """``{array name: array}`` of what meshio reads from one file, the order kept in the names."""
    mesh = meshio.read(path)
    stem = f"meshio__{path.stem}__"
    out = {stem + "points": mesh.points}
    for k, block in enumerate(mesh.cells):
        out[stem + f"cells__{k}__{block.type}"] = block.data
    for i, (name, value) in enumerate(mesh.point_data.items()):
        out[stem + f"point__{i}__{name}"] = value
    for i, (name, blocks) in enumerate(mesh.cell_data.items()):
        for k, value in enumerate(blocks):
            out[stem + f"cell__{i}__{name}__{k}"] = value
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", type=Path, help="the record to write (JSON)")
    parser.add_argument("--product-commit", default=None, help="the repository commit the fixtures were read from")
    args = parser.parse_args(argv)

    files = sorted(FIXTURES.glob("*.vtu"))
    wall = time.perf_counter()
    arrays = {}
    for path in files:
        arrays.update(readings(path))
    again = {}
    for path in files:
        again.update(readings(path))
    wall = time.perf_counter() - wall
    same = values_digest(arrays) == values_digest(again)

    values = [spec(name, arrays[name]) for name in sorted(arrays)]
    stored = {v["name"]: np.asarray(v["data"], dtype=np.dtype(v["dtype"])).reshape(v["shape"]) for v in values}
    if values_digest(stored) != values_digest(arrays):
        raise SystemExit("the inline lists do not give back meshio's arrays bit for bit")
    inputs = {
        "fixture_directory": FIXTURES.as_posix(),
        "fixtures_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        "names": "meshio__<file stem>__points; __cells__<k>__<meshio cell type> (block k, meshio's node order); "
                 "__point__<i>__<name> (point array i); __cell__<i>__<name>__<k> (cell array i, block k)",
    }
    values_sha256 = values_digest(stored)
    content_sha256 = hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": values_sha256})).hexdigest()
    record = {
        "schema": SCHEMA,
        "case": "vtu_read_by_meshio",
        "physics": "result I/O: VTU files written by VTK in seven encodings",
        "comparison": "structure-oracle",
        "role": "meshio's readings of the VTU fixtures in tests/simcase/data/vtu (meshio.read), each array in "
                "the type and byte order meshio returns",
        "references": [{
            "tool": "meshio",
            "version": meshio.__version__,
            "build": "PyPI wheel meshio-5.3.5-py3-none-any.whl (pure Python)",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "MIT",
            "source": "https://github.com/nschloe/meshio",
            "install": {"kind": "pip", "command": "python -m pip install --require-hashes --only-binary :all: -r "
                        "tests/simcase/reference_values/meshio/requirements.txt",
                        "lock": "tests/simcase/reference_values/meshio/requirements.txt (hash-pinned)"},
            "settings": {"function": "meshio.read(path), file format chosen by meshio from the .vtu suffix",
                         "python": "CPython " + platform.python_version() + ", whose non-strict base64 decoder "
                                   "stops at the first padded quad (before gh-145264)"},
            "discretization": {"kind": "none: file reading"},
            "arrays": ["meshio__*"],
            "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False},
        }],
        "generator": {"path": GENERATOR, "sha256": text_digest(__file__),
                      "command": "python tests/simcase/reference_values/meshio/generate_vtu_readings.py OUTPUT.json",
                      "product_commit": args.product_commit, "clean": True},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.processor() or platform.machine(),
                        "dtype": "as meshio returns them: float32, float64, int32, int64, uint8; big-endian "
                                 "for the big-endian file",
                        "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": round(wall, 2), "wall_time_s": round(wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["per-file times"]},
        "inputs": inputs,
        "matched": ["points, cell types and node lists, point and cell arrays with their types and byte order"],
        "not_matched": [],
        "reference_self_check": [
            "every file read twice in the same process: "
            + ("identical arrays (values digest equal)" if same else "the two readings differ"),
            "the inline lists give back meshio's arrays bit for bit (values digest of the stored lists equals "
            "that of meshio's arrays)"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "CPython 3.13.13 or later and 3.14.4 or later, where meshio 5.3.5 cannot "
                    "read the appended base64 files (gh-145264)"],
        "values": values,
        "values_sha256": values_sha256,
        "content_sha256": content_sha256,
        "consumers": [CONSUMER],
        "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.threads": "single-threaded reading, not logged; source: generator"},
        "regeneration": [],
    }
    if not same:
        raise SystemExit("meshio read the files differently twice; no record written")
    if args.product_commit is None:
        record["not_recorded"]["generator.product_commit"] = "not given with --product-commit; source: generator"
    # one line per array: the repository's stored values share a 10 MiB budget (docs/stored-reference-values.md)
    record["values"] = ["@@VALUES@@"]
    lines = ",\n  ".join(json.dumps(v, ensure_ascii=False, separators=(", ", ": ")) for v in values)
    text = json.dumps(record, indent=1, ensure_ascii=False).replace('"@@VALUES@@"', lines) + "\n"
    record["values"] = values
    if json.loads(text) != json.loads(json.dumps(record, ensure_ascii=False)):
        raise SystemExit("the written record does not read back as the record")
    args.output.write_text(text, encoding="utf-8")
    print(f"wrote {args.output.name}: {len(values)} arrays from {len(files)} files, {wall:.2f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
