# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored 3D reference of the CAD natural frequency cases MO2 and MO5: a cantilever in scikit-fem.

Contract version 17 section 8 compares MO2's slender cantilever with Timoshenko's beam within 1 %. The beam
leaves out what a three-dimensional clamp does to the section, so this file measures that difference
independently of the product's path (the CAD worker, meshloom, galerkin and simcase are not imported):
scikit-fem 12.0.2 straight ten-node tetrahedra (tests/simcase/cad_modes_reference.py) on its own structured
box meshes (``MeshTet.init_tensor``), shift-invert eigenpairs from SciPy's ARPACK.

- The part: 200 x 10 x 5 mm (x along it, 10 mm in y, 5 mm in z), steel E 200 GPa, nu 0.3, rho 7850 kg/m^3, the
  face x = 0 held in every component. Six lowest modes at three nested levels, 40 x 2 x 1, 80 x 4 x 2 and
  160 x 8 x 4 cells (h 5, 2.5 and 1.25 mm), extrapolated with the order the three levels show, and one level
  near MO5's size, 100 x 5 x 3 cells (h 2 mm along x and y).
- Each mode's axis is the axis of its largest effective mass (contract section 4's measure).
- Timoshenko's beam (cad_modes_oracle.py) beside it: the stored gap is extrapolated 3D over the beam, minus 1.

    python studies/cad_modes_reference_values.py                      # compare with the stored record
    python studies/cad_modes_reference_values.py --write OUTPUT_DIR   # write a new record there
"""
import argparse
import datetime
import hashlib
import json
import platform
import resource
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import scipy
import skfem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests" / "simcase"))
import cad_modes_oracle as O
import cad_modes_reference as R

SCHEMA = "openphysics.reference-values/1"
GENERATOR = "studies/cad_modes_reference_values.py"
RECORD_DIR = "tests/simcase/reference_values/skfem"
RECORD = "cad_modes_cantilever3d.json"
CONSUMERS = ["tests/simcase/test_crosscheck_skfem_cad_modes.py"]
L, B, T = 0.2, 0.01, 0.005
E, NU, RHO = 200e9, 0.3, 7850.0
LEVELS = [(40, 2, 1), (80, 4, 2), (160, 8, 4)]
NEAR_MO5 = (100, 5, 3)
COUNT = 6
AXES = "xyz"


def solve(divisions):
    nodes, tets = R.box_mesh((L, B, T), divisions)
    held = [(R.boundary_triangles_on(nodes, tets, 0, 0.0), (0, 1, 2))]
    modes, mass = R.same_mesh_modes(nodes, tets, E, NU, RHO, held, COUNT)
    digest = hashlib.sha256(np.ascontiguousarray(nodes, "<f8").tobytes() + np.ascontiguousarray(tets, "<i8").tobytes())
    return {"frequency": [m["frequency_hz"] for m in modes],
            "axis": [int(np.argmax(m["effective_mass_kg"])) for m in modes],
            "mass": mass, "nodes": len(nodes), "tets": len(tets), "mesh_sha256": digest.hexdigest()}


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


NULL_REASONS = {
    "compile_s": "no compile step; source: generator",
    "threads": "BLAS threads left at the default and not logged; source: generator",
    "lock": "no hash-pinned lock beside the generator; the versions are the repository's pinned environment "
            "(tools/requirements-py312-linux.txt); source: generator",
    "product_commit": "not given with --product-commit; source: generator",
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


def compute():
    levels = [solve(n) for n in LEVELS]
    near = solve(NEAR_MO5)
    f = np.array([lv["frequency"] for lv in levels])
    axes = [lv["axis"] for lv in levels + [near]]
    if any(a != axes[0] for a in axes):
        raise SystemExit(f"the modes change order between levels: {axes}; nothing written")
    order = np.log2((f[0] - f[1]) / (f[1] - f[2]))
    extrapolated = f[2] - (f[1] - f[2]) / (2.0 ** order - 1)
    a, i_z, i_y = O.rectangle(B, T)
    tz = O.timoshenko_cantilever_hz(L, E, NU, RHO, a, i_z, 2)
    ty = O.timoshenko_cantilever_hz(L, E, NU, RHO, a, i_y, 2)
    beam = np.array([tz[0], ty[0], tz[1], ty[1]])
    bending = [j for j, ax in enumerate(axes[0]) if ax in (1, 2)][:4]
    if [axes[0][j] for j in bending] != [2, 1, 2, 1]:
        raise SystemExit(f"the four lowest bending modes are not z, y, z, y: {axes[0]}; nothing written")
    gap = extrapolated[bending] / beam - 1
    z_modes = [j for j, ax in enumerate(axes[0]) if ax == 2][:3]
    near_error = np.array(near["frequency"])[z_modes] / extrapolated[z_modes] - 1
    return levels, near, f, axes[0], order, extrapolated, beam, bending, gap, z_modes, near_error


def run(args):
    wall = time.perf_counter()
    result = compute()
    seconds = time.perf_counter() - wall
    again = compute()
    deterministic = (np.array_equal(result[2], again[2])
                     and np.array_equal(result[1]["frequency"], again[1]["frequency"]))
    if not deterministic:
        raise SystemExit("two runs differ; nothing written")
    levels, near, _, axes, order, extrapolated, beam, bending, gap, z_modes, near_error = result
    self_check = [
        "two runs in one process: bit for bit identical",
        f"mass of every mesh: {[lv['mass'] for lv in levels + [near]]!r} kg (rho L B T = {RHO * L * B * T!r})",
        f"observed order of each mode between the three nested levels: {np.round(order, 3).tolist()}",
        f"axes of the six lowest modes (0 x, 1 y, 2 z): {axes}",
        f"extrapolated 3D over Timoshenko - 1 for the bending modes z, y, z, y: {np.round(gap, 5).tolist()}",
        (f"level {NEAR_MO5} over the extrapolated frequency - 1 for the three z bending modes: "
         f"{np.format_float_scientific(float(np.max(np.abs(near_error))), 3)} at most"),
    ]
    for line in self_check:
        print(line, flush=True)
    values = [
        spec("divisions", "1", np.array(LEVELS + [NEAR_MO5]), dtype="<i8"),
        spec("frequency_hz", "Hz", np.array([lv["frequency"] for lv in levels + [near]])),
        spec("axis", "1", np.array(axes), dtype="<i8"),
        spec("order", "1", order),
        spec("frequency_hz_extrapolated", "Hz", extrapolated),
        spec("bending_modes", "1", np.array(bending), dtype="<i8"),
        spec("timoshenko_hz", "Hz", beam),
        spec("gap_to_timoshenko", "1", gap),
        spec("z_bending_modes", "1", np.array(z_modes), dtype="<i8"),
        spec("near_mo5_error_rel", "1", near_error),
    ]
    stored = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in values}
    values_sha256 = values_digest(stored)
    inputs = {
        "case": "MO2 and MO5 of tests/simcase/cad_modes_cases.json (the 200 x 10 x 5 mm cantilever)",
        "geometry_m": {"box": [L, B, T], "held": "the face x = 0, every component"},
        "elastic": {"E": E, "nu": NU, "rho": RHO},
        "count": COUNT,
        "levels": [list(n) for n in LEVELS], "near_mo5": list(NEAR_MO5),
        "meshes": [{"divisions": list(n), "nodes": lv["nodes"], "tetrahedra": lv["tets"], "sha256": lv["mesh_sha256"]}
                   for n, lv in zip(LEVELS + [NEAR_MO5], levels + [near])],
        "contract": "claude/cad17-base 51534d69b8 sections 3, 4 and 8",
    }
    content_sha256 = hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": values_sha256})).hexdigest()
    out = {
        "schema": SCHEMA, "case": inputs["case"],
        "physics": "free vibration of a held linear elastic body, contract version 17 section 3",
        "comparison": "different-discretization",
        "role": "independent 3D solve of MO2's cantilever, to measure how far a three-dimensional clamp moves the "
                "frequencies from Timoshenko's beam, and the discretization error near MO5's size",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": "PyPI wheel scikit-fem-12.0.2",
            "modified": {"value": False, "description": "unmodified PyPI wheel"}, "license": "BSD-3-Clause",
            "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": "python -m pip install scikit-fem==12.0.2", "lock": None},
            "settings": {
                "mesh": "MeshTet.init_tensor on the box, scikit-fem's own structured tetrahedra",
                "forms": "2 mu eps(u) : eps(v) + lambda div u div v (order 2 rule); rho u . v (order 4 rule)",
                "eigensolver": "scipy.sparse.linalg.eigsh, shift-invert at 0, the six lowest pairs",
                "effective mass": "(phi^T M e)^2 over phi^T M phi, e moving every degree of freedom by 1"},
            "discretization": {"kind": "straight quadratic Lagrange tetrahedra (ElementTetP2), vector form",
                               "levels": [list(n) for n in LEVELS + [NEAR_MO5]]},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "the case's inputs are written here from the corpus text; no product module is "
                                     "imported"}}],
        "generator": {"path": GENERATOR, "sha256": text_digest(__file__),
                      "command": f"python {GENERATOR} --write OUTPUT_DIR",
                      "product_commit": args.product_commit, "clean": True},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.processor() or platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__}"},
        "cost": {"compile_s": None, "compute_s": round(seconds, 2), "wall_time_s": round(time.perf_counter() - wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1), "threads": None,
                 "not_measured": ["BLAS thread count"]},
        "matched": ["the part's measures, E, nu and rho", "the held face, every component",
                    "straight ten-node elements and the consistent mass (contract section 3)",
                    "the effective mass of contract section 4"],
        "not_matched": ["mesh: scikit-fem's structured tetrahedra against the CAD worker's and meshloom's",
                        "assembly and eigensolver (ARPACK shift-invert here)"],
        "reference_self_check": self_check, "failed_or_discarded": [], "not_run": ["macOS and Windows"],
        "consumers": CONSUMERS, "provenance_status": "complete", "regeneration": [],
        "inputs": inputs, "values": values, "values_sha256": values_sha256, "content_sha256": content_sha256,
    }
    nulls = sorted(set(_null_paths(out)))
    unexplained = [n for n in nulls if n.rsplit(".", 1)[-1].split("[")[0] not in NULL_REASONS]
    if unexplained:
        raise SystemExit(f"null fields without a reason: {unexplained}; nothing written")
    out["not_recorded"] = {n: NULL_REASONS[n.rsplit(".", 1)[-1].split("[")[0]] for n in nulls}
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", type=Path, default=None, metavar="DIR", help="write the record into DIR")
    parser.add_argument("--product-commit", default=None, help="the repository commit this generator was read from")
    args = parser.parse_args(argv)
    if args.write:
        target = args.write / RECORD
        if target.resolve() == (ROOT / RECORD_DIR / RECORD).resolve():
            raise SystemExit("refusing to overwrite the stored record in tests/; write elsewhere and review the change")
        args.write.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(run(args), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote {target}")
        return
    stored = json.loads((ROOT / RECORD_DIR / RECORD).read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory():
        fresh = run(args)
    same = fresh["values_sha256"] == stored["values_sha256"]
    print("same values as the stored record" if same else "values DIFFER from the stored record")
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
