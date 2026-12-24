# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored CalculiX reference of the CAD path's self-weight (cad_document_v16.md section 19.7, SW7).

CalculiX CrunchiX (GPL) runs as a separate program on input decks written here; nothing of it is imported and its
source is not read. This script uses NumPy and the standard library and no openphysics package. A steel bar
10 x 10 x 100 mm, z up, Poisson's ratio 0.3, hangs under gravity [0, 0, -9.80665] m/s2 (*DLOAD GRAV) from its top face
z = L, clamped (all three components): a case without a closed answer. It is meshed here (Kuhn's six tetrahedra per cell, midside nodes added: C3D10) at
three levels, and CalculiX runs with one thread (OMP_NUM_THREADS=1, CCX_NPROC_EQUATION_SOLVER=1: with more its
results can differ silently). From this directory, with ccx on PATH (Ubuntu 24.04: apt-get install calculix-ccx):

    python generate_hanging_bar.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record.
"""
import argparse
import datetime
import hashlib
import itertools
import json
import os
import platform
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

SCHEMA = "openphysics.reference-values/1"
CONSUMER = "tests/simcase/test_crosscheck_calculix_hanging_bar.py"
HERE = "tests/simcase/reference_values/calculix"
E, NU, RHO, G = 2e11, 0.3, 7800.0, 9.80665
L, W = 0.1, 0.01
LEVELS = (2, 4, 8)                       # cells across the side; ten times as many along the length
#: the free end's two opposite corners (m); the third value is the free end's mean u_z
POINTS = ((0.0, 0.0, 0.0), (W, W, 0.0))
#: C3D10: corners 1-4, then the midsides of 12, 23, 31, 14, 24, 34
EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
THREADS = {"OMP_NUM_THREADS": "1", "CCX_NPROC_EQUATION_SOLVER": "1"}


def mesh(n):
    """(nodes with midsides, ten-node tetrahedra) of n x n x 10n cells."""
    nx, ny, nz = n, n, 10 * n
    index = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)
    nodes = [[W * i / nx, W * j / ny, L * k / nz] for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
    corners = []
    for k, j, i in itertools.product(range(nz), range(ny), range(nx)):
        for path in itertools.permutations(range(3)):
            at = [i, j, k]
            tet = [index(*at)]
            for axis in path:
                at[axis] += 1
                tet.append(index(*at))
            a, b, c, d = (np.array(nodes[m]) for m in tet)
            if np.linalg.det([b - a, c - a, d - a]) < 0:
                tet[2], tet[3] = tet[3], tet[2]
            corners.append(tet)
    midside, tets = {}, []
    for tet in corners:
        full = list(tet)
        for a, b in EDGES:
            key = tuple(sorted((tet[a], tet[b])))
            if key not in midside:
                midside[key] = len(nodes)
                nodes.append([(p + q) / 2 for p, q in zip(nodes[key[0]], nodes[key[1]])])
            full.append(midside[key])
        tets.append(full)
    return np.array(nodes), np.array(tets)


def deck(nodes, tets):
    held = {"ZL": nodes[:, 2] == L}
    # ccx reads at most 20 characters per field
    text = ("*NODE,NSET=NALL\n" + "".join(f"{i + 1},{x:.12g},{y:.12g},{z:.12g}\n" for i, (x, y, z) in enumerate(nodes))
            + "*ELEMENT,TYPE=C3D10,ELSET=EALL\n"
            + "".join(f"{i + 1}," + ",".join(str(m + 1) for m in tet) + "\n" for i, tet in enumerate(tets)))
    for name, mask in held.items():
        text += f"*NSET,NSET={name}\n" + "".join(f"{i + 1},\n" for i in np.flatnonzero(mask))
    return text + (f"*MATERIAL,NAME=STEEL\n*ELASTIC\n{E:.12g},{NU:.12g}\n*DENSITY\n{RHO:.12g}\n"
                   "*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL\n*BOUNDARY\nZL,1,3\n"
                   f"*STEP\n*STATIC\n*DLOAD\nEALL,GRAV,{G:.12g},0.,0.,-1.\n*NODE PRINT,NSET=NALL\nU\n*END STEP\n")


def displacements(text):
    """Node number (from 0) to its displacement, from the .dat file's displacement table."""
    out = {}
    for line in text.split("displacements", 1)[1].splitlines():
        fields = line.split()
        if len(fields) == 4 and fields[0].isdigit():
            out[int(fields[0]) - 1] = [float(v) for v in fields[1:]]
    return out


def run(n):
    nodes, tets = mesh(n)
    text = deck(nodes, tets)
    with tempfile.TemporaryDirectory() as folder:
        Path(folder, "bar.inp").write_text(text, encoding="ascii")
        subprocess.run(["ccx", "-i", "bar"], cwd=folder, check=True, capture_output=True, timeout=1200,
                       env=dict(os.environ, **THREADS))
        u = displacements(Path(folder, "bar.dat").read_text())
    at = [int(np.flatnonzero(np.linalg.norm(nodes - p, axis=1) < 1e-15)[0]) for p in POINTS]
    return [u[i][2] for i in at] + [end_mean(nodes, tets, np.array([u[i][2] for i in range(len(nodes))]))], text


def end_mean(nodes, tets, uz):
    """The mean of u_z over the free end z = 0: on each six-node triangle of that face the vertex shape functions
    integrate to 0 and the edge ones to a third of the area each (straight triangles)."""
    total = area = 0.0
    for tet in tets:
        for face in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            corners = [tet[k] for k in face]
            if any(nodes[c, 2] != 0.0 for c in corners):
                continue
            a = np.linalg.norm(np.cross(nodes[corners[1]] - nodes[corners[0]], nodes[corners[2]] - nodes[corners[0]])) / 2
            edge = {frozenset(e): k for k, e in enumerate(EDGES)}
            mids = [tet[4 + edge[frozenset(pair)]] for pair in ((face[0], face[1]), (face[1], face[2]), (face[0], face[2]))]
            total += a / 3 * sum(uz[m] for m in mids)
            area += a
    assert abs(area - W * W) <= 1e-12 * W * W
    return total / area


def digest(arrays):
    h = hashlib.sha256()
    for name, a in sorted(arrays.items()):
        for part in (name, a.dtype.str, repr(a.shape)):
            h.update(part.encode() + b"\0")
        h.update(a.tobytes(order="C"))
    return h.hexdigest()


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def generator_clean(path):
    git = lambda *a: subprocess.run(["git", *a, path.name], cwd=path.parent, capture_output=True, text=True)
    return git("ls-files", "--error-unmatch").returncode == 0 and not git("status", "--porcelain", "--").stdout.strip()


def build(product_commit):
    version = subprocess.run(["ccx", "-v"], capture_output=True, text=True).stdout.split("Version")[1].strip()
    package = subprocess.run(["dpkg-query", "-W", "-f=${Version}", "calculix-ccx"], capture_output=True, text=True).stdout
    start = time.time()
    rows, decks = [], {}
    for n in LEVELS:
        row, text = run(n)
        rows.append(row)
        decks[str(n)] = text
    wall = time.time() - start
    arrays = {"u_z_at_points": np.ascontiguousarray(rows, "<f8")}
    inputs = {
        "size_m": [W, W, L], "levels_cells_across": LEVELS, "youngs_modulus_Pa": E, "poisson_ratio": NU,
        "density_kg_m3": RHO, "gravity_m_s2": [0.0, 0.0, -G], "points_m": POINTS,
        "columns": "u_z at the two points, then the mean u_z over the free end z = 0; one row per level",
        "supports": "all three components held on z = L", "threads": THREADS,
        "deck_sha256": {key: hashlib.sha256(text.encode()).hexdigest() for key, text in decks.items()}}
    inputs = json.loads(json.dumps(inputs))
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    return {
        "schema": SCHEMA, "case": "calculix_hanging_bar",
        "physics": "static linear elasticity under self-weight: a bar hanging from a clamped top, Poisson's ratio 0.3",
        "comparison": "different-discretization",
        "role": "independent finite element reference for the CAD path's self-weight (cad_document_v16.md SW7)",
        "references": [{
            "tool": "calculix-ccx", "version": version, "build": f"Ubuntu package calculix-ccx {package}",
            "modified": {"value": False, "description": "distribution binary, not changed by us"},
            "license": "GPL-2.0-or-later", "source": "http://www.calculix.de",
            "install": {"kind": "system-package", "command": "apt-get install calculix-ccx",
                        "lock": "none: a system package; its version is in build"},
            "settings": {"steps": "*STATIC with *DLOAD GRAV", "threads": "one (OMP_NUM_THREADS=1, CCX_NPROC_EQUATION_SOLVER=1)"},
            "discretization": {"kind": f"C3D10, Kuhn tetrahedra on n x n x 10n cells, n in {list(LEVELS)}"},
            "arrays": ["*"], "execution": "separate-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "no openphysics code imported; mesh, supports and loads written here"}}],
        "generator": {"path": f"{HERE}/{gen.name}",
                      "sha256": hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {gen.name} OUTPUT.json --product-commit SHA",
                      "product_commit": product_commit, "clean": generator_clean(gen)},
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64", "backend/device": "cpu"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2), "peak_rss_mb": None,
                 "threads": 1, "not_measured": ["compile time", "compute time apart from wall time", "peak memory"]},
        "inputs": inputs,
        "matched": ["geometry, material, supports, gravity and quadratic tetrahedra; the mesh is not the CAD path's"],
        "not_matched": ["the CAD path meshes the bar with its own mesher, so the comparison is against CalculiX's "
                        "converged values, not on the same mesh",
                        "CalculiX's reaction totals leave out the loads applied at the held nodes, so the reaction is "
                        "not compared"],
        "reference_self_check": ["the .dat file prints seven significant digits; the levels converge slowly towards "
                                 "the finest (the clamp's edges are singular), so the finest's own error is read from "
                                 "the last two levels' difference"],
        "failed_or_discarded": [],
        "not_run": ["macOS and Windows", "more than one thread"],
        "values": [{"name": name, "unit": "m", "dtype": "<f8", "shape": list(a.shape), "data": a.ravel().tolist()}
                   for name, a in arrays.items()],
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER], "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "distribution binary; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.peak_rss_mb": "not measured; source: generator"},
        "regeneration": [],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    parser.add_argument("--product-commit", default=None)
    args = parser.parse_args()
    record = build(args.product_commit)
    Path(args.output).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    for value in record["values"]:
        print(value["name"], value["shape"], value["data"])


if __name__ == "__main__":
    main()
