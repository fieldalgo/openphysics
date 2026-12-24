# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stored check of the flow.richards2d atmospheric example (examples/simcase/richards_dam_rain.json): its writer
and its rules (the type's registration, section 12.2, applied by the engine's atmospheric registration, AK7).
test_richards2d_atmospheric.py's AK7 compares a fresh run with the stored file.

    python tests/simcase/richards2d_dam_rain_values.py            # run the example, print every difference; writes nothing
    OPENBLAS_NUM_THREADS=1 python tests/simcase/richards2d_dam_rain_values.py --write   # write the file once

The file is written once, under one thread, and reviewed; it is never regenerated silently. Rules: the example's
SHA-256 (LF bytes) equals the stored one (an edited example needs a reviewed --write); times, step and substep counts,
seepage active-node counts and the ponded and limited node counts are exact; each solve-derived series is within 1e-9 of its largest magnitude; the
largest |fluid_balance_residual| is stored and compared as the bound M1 <= 1e-9, not as a value. Iteration counts
are not stored. Run it from the repository root.
"""
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXAMPLE = ROOT / "examples" / "simcase" / "richards_dam_rain.json"
FIXTURE = HERE / "richards2d_dam_rain_values.json"
FORMAT = "openphysics.simcase-richards2d-dam-rain-values/1"
SERIES_TOLERANCE = 1e-9
M1_BOUND = 1e-9
#: solve-derived series compared within SERIES_TOLERANCE of their largest magnitude
NAMES = ("crest", "slope", "left", "right")
SERIES = ("fluid_volume_per_depth", *(f"outward_volumetric_flow_rate_per_depth.{n}" for n in NAMES),
          *(f"cumulative_inflow_per_depth.{n}" for n in NAMES),
          *(f"runoff_volumetric_flow_rate_per_depth.{n}" for n in ("crest", "slope")),
          *(f"runoff_fluid_volume_per_depth.{n}" for n in ("crest", "slope")),
          "seepage_volumetric_flow_rate_per_depth.right", "pressure_head_minimum", "pressure_head_maximum")
#: values compared exactly
EXACT = ("example_sha256", "time", "steps", "substep_count", "seepage_active_nodes.right", "held_nodes.right",
         "ponded_nodes.crest", "ponded_nodes.slope", "limited_nodes.crest", "limited_nodes.slope")


def example_sha256() -> str:
    return hashlib.sha256(EXAMPLE.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def measure(result) -> dict:
    """The stored values of a run of the example (``simcase.run``'s result)."""
    import numpy as np
    s = result.summary()
    head = np.asarray(result.solved.pressure_head)
    rates, inflow = s["outward_volumetric_flow_rate_per_depth"], s["cumulative_inflow_per_depth"]
    atm, level = s["atmospheric"], s["water_level"]
    out = {"example_sha256": example_sha256(), "time": s["time"]["values"], "steps": s["steps"],
           "substep_count": s["substep_count"],
           "fluid_volume_per_depth": s["fluid_volume_per_depth"]["values"],
           "pressure_head_minimum": [float(v) for v in head.min(axis=1)],
           "pressure_head_maximum": [float(v) for v in head.max(axis=1)],
           "seepage_active_nodes.right": level["right"]["active_nodes"],
           "held_nodes.right": level["right"]["held_nodes"],
           "seepage_volumetric_flow_rate_per_depth.right":
               level["right"]["seepage_volumetric_flow_rate_per_depth"]["values"],
           "largest_abs_fluid_balance_residual": float(np.max(np.abs(s["fluid_balance_residual"]["values"])))}
    for n in NAMES:
        out[f"outward_volumetric_flow_rate_per_depth.{n}"] = rates[n]["values"]
        out[f"cumulative_inflow_per_depth.{n}"] = inflow[n]["values"]
    for n in ("crest", "slope"):
        out[f"runoff_volumetric_flow_rate_per_depth.{n}"] = atm[n]["runoff_volumetric_flow_rate_per_depth"]["values"]
        out[f"runoff_fluid_volume_per_depth.{n}"] = atm[n]["runoff_fluid_volume_per_depth"]["values"]
        out[f"ponded_nodes.{n}"] = atm[n]["ponded_nodes"]
        out[f"limited_nodes.{n}"] = atm[n]["limited_nodes"]
    return out


def differences(stored: dict, fresh: dict) -> list:
    """Every way ``fresh`` breaks the registered rules against ``stored`` (empty when it holds)."""
    out = []
    if stored.get("format") != FORMAT:
        out.append(f"the stored file's format is {stored.get('format')!r}, not {FORMAT!r}")
    values = stored.get("values", {})
    for key in EXACT:
        if values.get(key) != fresh[key]:
            hint = " (the example changed: review it and run --write)" if key == "example_sha256" else ""
            out.append(f"{key}: stored {values.get(key)!r} and fresh {fresh[key]!r} differ{hint}")
    for key in SERIES:
        a, b = values.get(key), fresh[key]
        if a is None or len(a) != len(b):
            out.append(f"{key}: stored length {None if a is None else len(a)}, fresh {len(b)}")
            continue
        scale = max(max(abs(x) for x in a), 1e-300)
        gap = max(abs(x - y) for x, y in zip(a, b))
        if gap > SERIES_TOLERANCE * scale:
            out.append(f"{key}: largest gap {gap:.3g}, above {SERIES_TOLERANCE:g} of its largest magnitude {scale:.6g}")
    if not fresh["largest_abs_fluid_balance_residual"] <= M1_BOUND:
        out.append(f"largest |fluid_balance_residual| {fresh['largest_abs_fluid_balance_residual']:.3g} is above the bound "
                   f"{M1_BOUND:g}")
    return out


def provenance() -> dict:
    import numpy
    import scipy

    def git(*args):
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    return {"commit": git("rev-parse", "HEAD"), "clean_tree": git("status", "--porcelain") == "",
            "python": platform.python_version(), "numpy": numpy.__version__, "scipy": scipy.__version__,
            "platform": f"{platform.system()} {platform.machine()}",
            "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS")}


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="write the stored file (once, under one thread)")
    args = ap.parse_args(argv)
    if args.write and os.environ.get("OPENBLAS_NUM_THREADS") != "1":
        print("--write runs under one thread: set OPENBLAS_NUM_THREADS=1", file=sys.stderr)
        return 2
    from simcase import Document, run
    result = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False)
    fresh = measure(result)
    if args.write:
        record = {"format": FORMAT, "example": "examples/simcase/richards_dam_rain.json",
                  "rules": "times, counts, active-node, held-node, ponded and limited counts exact; each "
                           "solve-derived series within 1e-9 of its largest magnitude; the largest "
                           "|fluid_balance_residual| compared as the bound 1e-9",
                  "provenance": provenance(), "values": fresh}
        FIXTURE.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
        print(f"wrote {FIXTURE.relative_to(ROOT)}")
        return 0
    if not FIXTURE.is_file():
        print(f"{FIXTURE.relative_to(ROOT)} does not exist; nothing compared (write it once with --write)")
        return 1
    found = differences(json.loads(FIXTURE.read_text(encoding="utf-8")), fresh)
    for line in found:
        print(line)
    print("no difference" if not found else f"{len(found)} difference(s)")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
