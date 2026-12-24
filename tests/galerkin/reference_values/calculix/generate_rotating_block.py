# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored CalculiX references of galerkin.rotating_modes3d: a spinning cantilever block.

CalculiX CrunchiX (GPL) runs as a separate program on input decks written here; nothing of it is imported and its
source is not read. This script uses NumPy and the standard library and no openphysics package. The block, 120 x 18 x
12 mm of steel clamped at x = 0, is meshed here (Kuhn's six tetrahedra per cell, midside nodes added). At each speed a
deck has a *STATIC step with the centrifugal load, a *FREQUENCY perturbation step and a *COMPLEX FREQUENCY, CORIOLIS
step, which works on the modes of the step before it. From this directory, with ccx on PATH (Ubuntu 24.04:
apt-get install calculix-ccx):

    python generate_rotating_block.py OUTPUT.json [--product-commit SHA]

The output is a complete openphysics.reference-values/1 record. CalculiX runs on one thread: 2.21 on several does not
repeat itself on these decks, and some of its frequencies are then wrong by up to several kHz without a message.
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
ONE_THREAD = {"OMP_NUM_THREADS": "1", "CCX_NPROC_EQUATION_SOLVER": "1", "CCX_NPROC_STIFFNESS": "1"}
CONSUMER = "tests/galerkin/test_crosscheck_calculix_rotating_modes3d.py"
HERE = "tests/galerkin/reference_values/calculix"
SIZE, CELLS = (0.12, 0.018, 0.012), (16, 3, 2)
E, NU, RHO = 2e11, 0.3, 7850.0
SPEEDS = (1000.0, 2000.0)
KEPT, MODES = 6, 60
#: name: (axis direction, axis point in m); "oblique" is the registered case, the others were added after its result
AXES = {"oblique": ((1.0, 2.0, 2.0), (-0.02, 0.03, 0.01)), "across": ((0.0, 1.0, 0.0), (0.0, 0.009, 0.006)),
        "across_offset": ((0.0, 1.0, 0.0), (-0.05, 0.0, 0.006))}
#: C3D10: corners 1-4, then the midsides of 12, 23, 31, 14, 24, 34
EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def mesh():
    """(corner count, nodes with midsides, ten-node tetrahedra)."""
    nx, ny, nz = CELLS
    index = lambda i, j, k: i + (nx + 1) * (j + (ny + 1) * k)
    nodes = [[SIZE[0] * i / nx, SIZE[1] * j / ny, SIZE[2] * k / nz]
             for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)]
    corners = []
    for k, j, i in itertools.product(range(nz), range(ny), range(nx)):
        for path in itertools.permutations(range(3)):
            at = [i, j, k]
            tet = [index(*at)]
            for axis in path:
                at[axis] += 1
                tet.append(index(*at))
            a, b, c, d = (np.array(nodes[n]) for n in tet)
            if np.linalg.det([b - a, c - a, d - a]) < 0:
                tet[2], tet[3] = tet[3], tet[2]
            corners.append(tet)
    count, midside, tets = len(nodes), {}, []
    for tet in corners:
        full = list(tet)
        for a, b in EDGES:
            key = tuple(sorted((tet[a], tet[b])))
            if key not in midside:
                midside[key] = len(nodes)
                nodes.append([(p + q) / 2 for p, q in zip(nodes[key[0]], nodes[key[1]])])
            full.append(midside[key])
        tets.append(full)
    return count, np.array(nodes), np.array(tets)


def model(nodes, tets):
    held = np.flatnonzero(nodes[:, 0] == 0)
    # ccx reads at most 20 characters per field
    return ("*NODE,NSET=NALL\n" + "".join(f"{i + 1},{x:.12g},{y:.12g},{z:.12g}\n" for i, (x, y, z) in enumerate(nodes))
            + "*ELEMENT,TYPE=C3D10,ELSET=EALL\n"
            + "".join(f"{i + 1}," + ",".join(str(n + 1) for n in tet) + "\n" for i, tet in enumerate(tets))
            + "*NSET,NSET=HELD\n" + "".join(f"{i + 1},\n" for i in held))


def steps(speed, axis, point):
    """The deck after the node and element lists."""
    text = (f"*MATERIAL,NAME=STEEL\n*ELASTIC\n{E:.12g},{NU:.12g}\n*DENSITY\n{RHO:.12g}\n"
            "*SOLID SECTION,ELSET=EALL,MATERIAL=STEEL\n*BOUNDARY\nHELD,1,3\n")
    if speed == 0:
        return text + f"*STEP\n*FREQUENCY\n{MODES}\n*END STEP\n"
    direction = np.array(axis) / np.linalg.norm(axis)
    load = "*DLOAD\nEALL,CENTRIF," + ",".join(f"{v:.12g}" for v in (speed ** 2, *point, *direction)) + "\n"
    return (text + "*STEP\n*STATIC\n" + load + "*END STEP\n"
            + f"*STEP,PERTURBATION\n*FREQUENCY,STORAGE=YES\n{MODES}\n" + load + "*END STEP\n"
            + f"*STEP,PERTURBATION\n*COMPLEX FREQUENCY,CORIOLIS\n{KEPT + 2}\n" + load + "*END STEP\n")


def tables(text):
    """The rows of each eigenvalue table of a .dat file, without the mode number."""
    out, current = [], None
    for line in text.splitlines():
        if "E I G E N V A L U E   O U T P U T" in line:
            current = []
            out.append(current)
        elif "P A R T I C I P" in line:
            current = None
        fields = line.split()
        if current is not None and len(fields) in (4, 5) and fields[0].isdigit():
            current.append([float(v) for v in fields[1:]])
    return out


def run(deck):
    with tempfile.TemporaryDirectory() as folder:
        Path(folder, "block.inp").write_text(deck, encoding="ascii")
        subprocess.run(["ccx", "-i", "block"], cwd=folder, check=True, capture_output=True, timeout=300,
                       env={**os.environ, **ONE_THREAD})
        return tables(Path(folder, "block.dat").read_text())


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
    corners, nodes, tets = mesh()
    head = model(nodes, tets)
    decks = {"rest": head + steps(0.0, None, None)}
    rest = np.array(run(decks["rest"])[0])[:KEPT, 2]
    spinning = np.empty((len(AXES), len(SPEEDS), KEPT))
    for a, (name, (axis, point)) in enumerate(AXES.items()):
        for s, speed in enumerate(SPEEDS):
            key = f"{name}_{speed:g}"
            decks[key] = head + steps(speed, axis, point)
            spinning[a, s] = np.array(run(decks[key])[1])[:KEPT, 1]
    wall = time.time() - start
    arrays = {"frequency_at_rest": np.ascontiguousarray(rest, "<f8"),
              "frequency_spinning": np.ascontiguousarray(spinning, "<f8")}
    inputs = {
        "size_m": SIZE, "cells": CELLS, "youngs_modulus_Pa": E, "poisson_ratio": NU, "density_kg_m3": RHO,
        "supports": "all components of the nodes at x = 0", "speeds_rad_s": SPEEDS,
        "axes": {name: {"direction": a, "point_m": p} for name, (a, p) in AXES.items()},
        "corner_nodes_m": nodes[:corners].tolist(), "corner_tetrahedra": tets[:, :4].tolist(),
        "deck_after_mesh": {key: deck[len(head):] for key, deck in decks.items()},
        "deck_sha256": {key: hashlib.sha256(deck.encode()).hexdigest() for key, deck in decks.items()}}
    inputs = json.loads(json.dumps(inputs))
    vsha = digest(arrays)
    gen = Path(__file__).resolve()
    return {
        "schema": SCHEMA, "case": "calculix_rotating_block",
        "physics": "natural frequencies in the rotating frame of a spinning elastic block: centrifugal stress, spin "
                   "softening and Coriolis force",
        "comparison": "same-discretization",
        "role": "independent finite element reference for galerkin.rotating_modes3d on the same ten-node mesh",
        "references": [{
            "tool": "calculix-ccx", "version": version, "build": f"Ubuntu package calculix-ccx {package}",
            "modified": {"value": False, "description": "distribution binary, not changed by us"},
            "license": "GPL-2.0-or-later", "source": "http://www.calculix.de",
            "install": {"kind": "system-package", "command": "apt-get install calculix-ccx",
                        "lock": "none: a system package; its version is in build"},
            "settings": {"steps": "*STATIC; *FREQUENCY (perturbation); *COMPLEX FREQUENCY, CORIOLIS (perturbation)",
                         "modes in the basis": MODES},
            "discretization": {"kind": f"C3D10, Kuhn tetrahedra on {CELLS[0]} x {CELLS[1]} x {CELLS[2]} cells"},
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
        "matched": ["mesh, material, supports, axis, speed, consistent mass and quadratic tetrahedra"],
        "not_matched": ["CalculiX's perturbation steps vibrate about the deformed block; galerkin about the undeformed "
                        "one. The two differ by the static bending, large for the oblique axis",
                        "CalculiX projects the Coriolis step on 60 modes"],
        "reference_self_check": ["the .dat file prints seven significant digits"],
        "failed_or_discarded": ["a basis of 150 modes returned wrong frequencies in the Coriolis step and is not used"],
        "not_run": ["macOS and Windows"],
        "values": [{"name": name, "unit": "Hz", "dtype": "<f8", "shape": list(a.shape), "data": a.ravel().tolist()}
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
