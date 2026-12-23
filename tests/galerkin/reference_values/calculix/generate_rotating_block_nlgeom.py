# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the stored CalculiX references of static_deformation="large" in galerkin.rotating_modes3d.

The block, axes, speeds and decks of generate_rotating_block.py beside this file, with one change: the static step
runs with NLGEOM, so CalculiX finds the static shape at large displacements before its two perturbation steps. From
this directory, with ccx on PATH:

    python generate_rotating_block_nlgeom.py OUTPUT.json [--product-commit SHA]

CalculiX runs on one thread, because its Coriolis step gives other digits on several. It projects on 40 modes: with 60,
the number of the other record, it crashes for the axis across the block at 1000 rad/s. Every case is stored for 20, 30,
40 and 50 modes as well, which shows how far CalculiX's own values move.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np

import generate_rotating_block as base

CONSUMER = "tests/galerkin/test_crosscheck_calculix_rotating_modes3d_large.py"
BASES = (20, 30, 40, 50)
linear_steps = base.steps


def steps(speed, axis, point):
    return linear_steps(speed, axis, point).replace("*STEP\n*STATIC\n", "*STEP,NLGEOM\n*STATIC\n")


def by_basis():
    """Frequencies (axis, speed, number of modes, KEPT)."""
    _, nodes, tets = base.mesh()
    head, out, usual = base.model(nodes, tets), [], base.MODES
    for axis, point in base.AXES.values():
        for speed in base.SPEEDS:
            for base.MODES in BASES:
                out.append(np.array(base.run(head + steps(speed, axis, point))[1])[:base.KEPT, 1])
    base.MODES = usual
    return np.array(out).reshape(len(base.AXES), len(base.SPEEDS), len(BASES), base.KEPT)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    parser.add_argument("--product-commit", default=None)
    args = parser.parse_args()
    os.environ["OMP_NUM_THREADS"] = "1"
    base.steps, base.MODES = steps, 40
    record = base.build(args.product_commit)
    extra = np.ascontiguousarray(by_basis(), "<f8")
    record["values"].append({"name": "frequency_by_basis", "unit": "Hz", "dtype": "<f8", "shape": list(extra.shape),
                             "data": extra.ravel().tolist()})
    record["inputs"]["frequency_by_basis"] = {"modes": list(BASES)}
    arrays = {v["name"]: np.array(v["data"], "<f8").reshape(v["shape"]) for v in record["values"]}
    record["values_sha256"] = base.digest(arrays)
    record["content_sha256"] = hashlib.sha256(base.canonical(
        {"inputs": record["inputs"], "values_sha256": record["values_sha256"]})).hexdigest()
    gen = Path(__file__).resolve()
    record.update(case="calculix_rotating_block_nlgeom", consumers=[CONSUMER])
    record["role"] = ('independent finite element reference for static_deformation="large" of galerkin.rotating_modes3d on '
                      "the same ten-node mesh")
    record["references"][0]["settings"]["steps"] = (
        "*STATIC with NLGEOM; *FREQUENCY (perturbation); *COMPLEX FREQUENCY, CORIOLIS (perturbation)")
    record["generator"] = {"path": f"{base.HERE}/{gen.name}",
                           "sha256": hashlib.sha256(gen.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                           "command": f"python {gen.name} OUTPUT.json --product-commit SHA",
                           "product_commit": args.product_commit, "clean": base.generator_clean(gen)}
    record["not_matched"] = ["CalculiX projects the Coriolis step on 40 modes; its values move with that number "
                             "(frequency_by_basis)"]
    record["failed_or_discarded"] = [
        "60 modes in the basis: crash (segmentation fault) for the axis across the block at 1000 rad/s",
        "80 and 100 modes in the basis: spurious frequencies in some cases"]
    record["cost"]["threads"] = 1
    record["cost"]["not_measured"].remove("threads")
    del record["not_recorded"]["cost.threads"]
    Path(args.output).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    for value in record["values"]:
        print(value["name"], value["shape"], value["data"])


if __name__ == "__main__":
    main()
