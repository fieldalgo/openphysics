# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored reference of the CAD stage 5 external STEP cases: three NIST test parts.

The cases X1-X3 of tests/simcase/cad_part_cases.json read STEP files written by other CAD systems
(the NIST MBE PMI test models, tests/simcase/data/cad_step/nist/) and compare each solid's volume,
area, bounding box, face count and solid count with values from tools independent of the product:

- OCCT 8.0.1 through cadquery-ocp 8.0.1.1.0, installed into its own virtual environment and run as a
  separate process (``--ocp-python``): STEPControl_Reader in millimetres, BRepGProp volume and surface
  properties, BRepBndLib.AddOptimal on the exact geometry (no triangulation, no tolerance
  enlargement), BRepCheck_Analyzer. OCCT is LGPL-2.1 with its exception; it is not a dependency of
  this repository, not installed by its CI, and its source is not read. Only numbers are stored.
- this file's own reading of the Part 21 text (stored in ``inputs``, not as reference values): the
  number of faces of each solid's shell and, where a
  file carries them, its CAx-IF geometric validation properties (volume, area, centroid), converted to
  millimetres by their own units.

The OCCT values are the reference; the validation properties are a second, independent check on them
(reference_self_check). Thresholds, by the rule registered in the corpus: volume and area relative
1e-5 (on CTC-05 OCCT and the originating system's own validation property differ by 5.6e-7 in volume
and 3.4e-8 in area), bounding box absolute 1e-3 mm, face and solid counts exact.

- Compare (the default): regenerate into a temporary directory and print the per-array difference
  against the stored record; exit nonzero on any difference. It writes nothing.
- ``--write DIR`` writes the record into DIR; it refuses to overwrite the stored record in tests/.

    python studies/cad_part_reference_values.py --ocp-python PATH [--write DIR] [--product-commit SHA]
"""
import argparse
import datetime
import hashlib
import json
import platform
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

SCHEMA = "openphysics.reference-values/1"
GENERATOR = "studies/cad_part_reference_values.py"
CONSUMER = "tests/simcase/test_reference_cad_part.py"
RECORD_DIR = "tests/simcase/reference_values/occt"
RECORD_FILE = "cad_part_nist_step.json"
CASE = "cad_part_x_nist_step"
DATA = "tests/simcase/data/cad_step/nist"
FILES = {"X1": "nist_ftc_11_asme1_rb.stp", "X2": "nist_ctc_01_asme1_rd.stp", "X3": "nist_ctc_05_asme1_rd.stp"}
TAU = {"volume_rel": 1e-5, "area_rel": 1e-5, "bbox_abs_mm": 1e-3}
OCP_VERSION = "8.0.1.1.0"

# The measuring program run by the separate OCCT environment: it reads files named on its command
# line and writes JSON to the first argument.
OCCT_PROGRAM = r'''
import json, sys
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.TopAbs import TopAbs_SOLID, TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
import OCP
def measure(path):
    Interface_Static.SetCVal_s("xstep.cascade.unit", "MM")
    reader = STEPControl_Reader()
    if reader.ReadFile(path) != IFSelect_RetDone:
        return {"read": False, "solids": []}
    reader.TransferRoots()
    shape = reader.OneShape()
    out = []
    ex = TopExp_Explorer(shape, TopAbs_SOLID)
    while ex.More():
        s = ex.Current()
        v = GProp_GProps(); BRepGProp.VolumeProperties_s(s, v)
        a = GProp_GProps(); BRepGProp.SurfaceProperties_s(s, a)
        c = v.CentreOfMass()
        b = Bnd_Box(); BRepBndLib.AddOptimal_s(s, b, False, False)
        lo, hi = b.CornerMin(), b.CornerMax()
        faces = 0
        fx = TopExp_Explorer(s, TopAbs_FACE)
        while fx.More():
            faces += 1; fx.Next()
        out.append({"volume": v.Mass(), "area": a.Mass(), "centroid": [c.X(), c.Y(), c.Z()],
                    "bbox": [lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()], "faces": faces,
                    "valid": bool(BRepCheck_Analyzer(s).IsValid())})
        ex.Next()
    return {"read": True, "solids": out}
result = {"ocp": getattr(OCP, "__version__", None), "files": {p: measure(p) for p in sys.argv[2:]}}
open(sys.argv[1], "w").write(json.dumps(result))
'''


# ---- this file's own Part 21 reading ---------------------------------------------------------

def entities(text):
    """{number: (TYPE or the complex type list, argument text)} of a Part 21 DATA section."""
    body = text.split("DATA;", 1)[1].rsplit("ENDSEC;", 1)[0]
    body = re.sub(r"/\*.*?\*/", "", body, flags=re.S)
    out = {}
    for stmt in body.split(";"):
        stmt = stmt.strip()
        m = re.match(r"#(\d+)\s*=\s*(.*)$", stmt, re.S)
        if not m:
            continue
        rhs = " ".join(m.group(2).split())
        t = re.match(r"([A-Z0-9_]+)\s*\((.*)\)$", rhs)
        out[int(m.group(1))] = (t.group(1), t.group(2)) if t else ("COMPLEX", rhs)
    return out


def refs(args):
    return [int(r) for r in re.findall(r"#(\d+)", args)]


def solid_faces(ents):
    """Faces of each MANIFOLD_SOLID_BREP's outer shell, by solid number."""
    out = {}
    for n, (kind, args) in ents.items():
        if kind == "MANIFOLD_SOLID_BREP":
            shell = refs(args)[0]
            out[n] = len([f for f in refs(ents[shell][1]) if ents[f][0] in ("ADVANCED_FACE", "FACE_SURFACE")])
    return out


def unit_scale(ents, unit, power):
    """Millimetres per unit of a length unit entity, raised to ``power`` (1, 2 or 3)."""
    kind, args = ents[unit]
    if kind in ("AREA_UNIT", "VOLUME_UNIT", "DERIVED_UNIT"):
        element = refs(args)[0]
        base, exponent = refs(ents[element][1])[0], float(ents[element][1].split(",")[-1])
        return unit_scale(ents, base, 1) ** exponent
    text = args if kind != "COMPLEX" else args
    if "CONVERSION_BASED_UNIT" in text:
        measure = int(re.search(r"CONVERSION_BASED_UNIT\s*\(\s*'[^']*'\s*,\s*#(\d+)", text).group(1))
        factor = float(re.search(r"LENGTH_MEASURE\(\s*([-0-9.E+]+)\s*\)", ents[measure][1]).group(1))
        return (factor * unit_scale(ents, refs(ents[measure][1])[-1], 1)) ** power
    prefix = re.search(r"SI_UNIT\s*\(\s*([.A-Z$]+)\s*,\s*\.METRE\.", text)
    scale = {".MILLI.": 1.0, "$": 1000.0, ".CENTI.": 10.0, ".MICRO.": 1e-3}[prefix.group(1)]
    return scale ** power


def validation_properties(ents):
    """The CAx-IF geometric validation properties of the file: [(what, value in mm units)]."""
    out = []
    for n, (kind, args) in ents.items():
        if kind != "PROPERTY_DEFINITION_REPRESENTATION":
            continue
        definition, representation = refs(args)[:2]
        if "geometric validation property" not in ents[definition][1]:
            continue
        rep_kind, rep_args = ents[representation]
        name = re.match(r"\s*'([^']*)'", rep_args).group(1)
        target = refs(ents[definition][1])[-1]
        for item in refs(rep_args.split("),")[0]):
            ikind, iargs = ents[item]
            if ikind == "MEASURE_REPRESENTATION_ITEM":
                value = float(re.search(r"MEASURE\(\s*([-0-9.E+]+)\s*\)", iargs).group(1))
                unit = refs(iargs)[-1]
                power = 3 if "VOLUME" in iargs else 2
                out.append((name, target, value * unit_scale(ents, unit, power)))
            elif ikind == "CARTESIAN_POINT":
                coords = [float(c) for c in re.search(r"\(([^()]*)\)\s*$", iargs).group(1).split(",")]
                out.append((name, target, coords))
    return out


# ---- record ----------------------------------------------------------------------------------

def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode("utf-8")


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


def spec(name, unit, array, dtype="<f8"):
    array = np.ascontiguousarray(array, dtype=dtype)
    return {"name": name, "unit": unit, "dtype": dtype, "shape": list(array.shape), "data": array.ravel().tolist()}


def _plain(value):
    if isinstance(value, str):
        return value.replace(" / ", "/").replace(" /", "/")
    if isinstance(value, dict):
        return {k: _plain(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_plain(v) for v in value]
    return value


NULL_REASONS = {
    "compile_s": "no compile step; source: generator",
    "threads": "OCCT's own threading left at its default and not logged; source: generator",
    "lock": "no hash-pinned lock: one exact pinned version installed by uv into a fresh environment; source: generator",
    "product_commit": "not given with --product-commit; source: generator",
    "peak_rss_mb": "the measuring process is separate and its memory was not logged; source: generator",
}


def _null_paths(value, path=""):
    if value is None:
        yield path
    elif isinstance(value, dict):
        for key, child in value.items():
            yield from _null_paths(child, f"{path}.{key}" if path else key)
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from _null_paths(child, f"{path}[{index}]")


def run(args, root):
    wall = time.perf_counter()
    paths = {cid: root / DATA / name for cid, name in FILES.items()}
    with tempfile.TemporaryDirectory() as tmp:
        program, result = Path(tmp) / "measure.py", Path(tmp) / "out.json"
        program.write_text(OCCT_PROGRAM, encoding="utf-8")
        started = time.perf_counter()
        job = subprocess.run([str(args.ocp_python), "-I", str(program), str(result), *map(str, paths.values())],
                             capture_output=True, text=True)
        occt_s = time.perf_counter() - started
        if job.returncode:
            raise SystemExit(f"the OCCT process failed:\n{job.stderr[-2000:]}")
        measured = json.loads(result.read_text(encoding="utf-8"))
    version = subprocess.run([str(args.ocp_python), "-I", "-c",
                              "import importlib.metadata as m; print(m.version('cadquery-ocp'))"],
                             capture_output=True, text=True, check=True).stdout.strip()
    if version != OCP_VERSION:
        raise SystemExit(f"cadquery-ocp {version} found, {OCP_VERSION} expected")
    values, self_check, inputs = [], [], {"files": {}, "tau": TAU,
                                          "tau_rule": "volume and area relative 1e-5, bounding box absolute 1e-3 mm, "
                                                      "face and solid counts exact (corpus tolerances.external)"}
    for cid, path in paths.items():
        text = path.read_bytes().decode("utf-8")
        ents = entities(text)
        own_faces = solid_faces(ents)
        occt = measured["files"][str(path)]
        solids = occt["solids"]
        if not occt["read"] or len(solids) != len(own_faces):
            raise SystemExit(f"{cid}: OCCT found {len(solids)} solids, the file has {len(own_faces)}")
        file_sha = hashlib.sha256(path.read_bytes()).hexdigest()
        inputs["files"][cid] = {"path": f"{DATA}/{path.name}", "sha256": file_sha, "bytes": path.stat().st_size,
                                "solid_items": sorted(own_faces),
                                "shell_faces": [own_faces[n] for n in sorted(own_faces)], "schema": re.search(r"FILE_SCHEMA\s*\(\(\s*'([^']*)'", text).group(1)}
        values += [spec(f"{cid}_solids", "1", np.array([len(solids)]), dtype="<i8"),
                   spec(f"{cid}_volume", "mm^3", np.array([s["volume"] for s in solids])),
                   spec(f"{cid}_area", "mm^2", np.array([s["area"] for s in solids])),
                   spec(f"{cid}_bbox", "mm", np.array([s["bbox"] for s in solids])),
                   spec(f"{cid}_centroid", "mm", np.array([s["centroid"] for s in solids])),
                   spec(f"{cid}_faces_occt", "1", np.array([s["faces"] for s in solids]), dtype="<i8")]
        self_check.append(f"{cid} {path.name}: OCCT valid {[s['valid'] for s in solids]}, faces OCCT "
                          f"{[s['faces'] for s in solids]} and in the file's shell {[own_faces[n] for n in sorted(own_faces)]}")
        props = validation_properties(ents)
        for name, target, value in props:
            if name == "volume":
                err = abs(value - solids[0]["volume"]) / solids[0]["volume"]
                self_check.append(f"{cid} validation property volume {value!r} mm^3 (target #{target}): OCCT relative "
                                  f"difference {err:.2e}")
            elif name == "surface area":
                err = abs(value - solids[0]["area"]) / solids[0]["area"]
                self_check.append(f"{cid} validation property surface area {value!r} mm^2 (target #{target}): OCCT "
                                  f"relative difference {err:.2e}")
            elif name == "centroid":
                self_check.append(f"{cid} validation property centroid {value} (file unit, target #{target}); OCCT "
                                  f"{[round(c, 9) for c in solids[0]['centroid']]} mm")
        if not props:
            self_check.append(f"{cid}: the file carries no geometric validation property")
    for line in self_check:
        print(line, flush=True)
    stored = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in values}
    values_sha256 = values_digest(stored)
    inputs = _plain(inputs)
    content_sha256 = hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": values_sha256})).hexdigest()
    out = _plain({
        "schema": SCHEMA, "case": CASE,
        "physics": "solid geometry of STEP files: volume, area, bounding box, face and solid counts",
        "comparison": "different-discretization",
        "role": "values of an independent STEP reader and geometry kernel on the same files, checked against the "
                "files' own validation properties where present",
        "references": [{
            "tool": "cadquery-ocp", "version": f"{version} (OCCT 8.0.1)",
            "build": f"PyPI wheel cadquery_ocp-{OCP_VERSION}-cp312-cp312-manylinux_2_28_x86_64 with its bundled OCCT "
                     "8.0.1 libraries; dependencies cadquery-ocp-proxy and vtk 9.6.2",
            "modified": {"value": False, "description": "unmodified PyPI wheels"},
            "license": "Apache-2.0 AND LGPL-2.1-only WITH OCCT-exception-1.0",
            "source": "https://github.com/cadquery/ocp-build-system",
            "install": {"kind": "uv", "command": f"uv venv ocp && uv pip install --python ocp/bin/python "
                                                 f"cadquery-ocp=={OCP_VERSION}", "lock": None},
            "settings": {"reader": "STEPControl_Reader, xstep.cascade.unit MM, TransferRoots, OneShape",
                         "measures": "BRepGProp.VolumeProperties and SurfaceProperties (default precision); "
                                     "BRepBndLib.AddOptimal(useTriangulation=False, useShapeTolerance=False); "
                                     "BRepCheck_Analyzer"},
            "discretization": {"kind": "none: exact B-rep integrals and boxes"},
            "arrays": ["X*_volume", "X*_area", "X*_bbox", "X*_centroid", "X*_faces_occt", "X*_solids"],
            "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "the files come from NIST; the product's reader and kernel are not run"}}],
        "generator": {"path": GENERATOR, "sha256": text_digest(__file__),
                      "command": f"python {GENERATOR} --ocp-python PATH --write OUTPUT_DIR",
                      "product_commit": args.product_commit, "clean": True},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.processor() or platform.machine(), "dtype": "float64",
                        "backend/device": "cpu, OCCT in a separate Python 3.12 process"},
        "cost": {"compile_s": None, "compute_s": round(occt_s, 2), "wall_time_s": round(time.perf_counter() - wall, 2),
                 "peak_rss_mb": None, "threads": None, "not_measured": ["memory of the OCCT process", "threads"]},
        "matched": ["the same STEP bytes (SHA-256 in inputs)", "millimetres", "the quantities' definitions"],
        "not_matched": ["reader: OCCT's against the product's SolidCore reader",
                        "face count: OCCT's after its own healing; the file's shell count is stored beside it"],
        "reference_self_check": self_check, "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "a repeated run for determinism"],
        "consumers": [CONSUMER], "provenance_status": "complete", "regeneration": [],
    })
    out.update(inputs=inputs, values=values, values_sha256=values_sha256, content_sha256=content_sha256)
    nulls = sorted(set(_null_paths(out)))
    unexplained = [n for n in nulls if n.rsplit(".", 1)[-1].split("[")[0] not in NULL_REASONS]
    if unexplained:
        raise SystemExit(f"null fields without a reason: {unexplained}; nothing written")
    out["not_recorded"] = {n: NULL_REASONS[n.rsplit(".", 1)[-1].split("[")[0]] for n in nulls}
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ocp-python", type=Path, required=True,
                        help=f"the Python of a separate environment with cadquery-ocp=={OCP_VERSION}")
    parser.add_argument("--write", type=Path, default=None, metavar="DIR", help="write the record into DIR")
    parser.add_argument("--product-commit", default=None, help="the repository commit this generator was read from")
    args = parser.parse_args(argv)
    root = Path(__file__).resolve().parents[1]
    stored_path = root / RECORD_DIR / RECORD_FILE
    fresh = run(args, root)
    if args.write:
        target = args.write / RECORD_FILE
        if target.resolve() == stored_path.resolve():
            raise SystemExit("refusing to overwrite the stored record in tests/; write elsewhere and review the change")
        args.write.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(fresh, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote {target}")
        return
    stored = json.loads(stored_path.read_text(encoding="utf-8"))
    new = {v["name"]: v["data"] for v in fresh["values"]}
    old = {v["name"]: v["data"] for v in stored["values"]}
    for name in sorted(set(new) | set(old)):
        print(f"{name}: {'identical' if new.get(name) == old.get(name) else 'DIFFERS'}")
    sys.exit(0 if new == old else 1)


if __name__ == "__main__":
    main()
