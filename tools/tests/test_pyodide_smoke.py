# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests of the browser-runtime smoke check (tools/pyodide_smoke) that need no Pyodide.

The check itself runs in the validate.yml job pyodide-smoke: Node starts Pyodide (wasm32, where
numpy's intp is 32-bit), runs smoke_case.py there and natively, and compares. Here the source
suite keeps the parts a native run can keep:

(a) the case runs natively, still refines (splits segments), and its two routes to the strip's
    charge agree, so a change that breaks the case shows here and not only in the Pyodide job;
(b) the Pyodide version is pinned exactly and the lock file carries its integrity hash;
(c) the array-api-compat wheel the runtime gets is the version the validation environment pins;
(d) the job exists, skips draft-payload runs like every other job, and runs the driver.
"""

import importlib.util
import json
import re
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
SMOKE = ROOT / "tools" / "pyodide_smoke"
EPS0 = 8.8541878128e-12          # F/m, CODATA 2018; only its first digits matter at the 1e-9 below


def load_case():
    spec = importlib.util.spec_from_file_location("pyodide_smoke_case", SMOKE / "smoke_case.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_case_runs_natively_and_still_refines():
    out = load_case().run()
    exact, close = out["exact"], out["close"]
    assert exact["split_rounds"] >= 1 and exact["segments_split"] >= 1
    assert exact["components"] == 1
    assert exact["nodes"] > exact["strip_nodes"] + exact["ground_nodes"] > 0
    assert exact["tet_nodes"] == 4 * exact["nodes"]          # two layers, 1 + 2 sub-layers: 4 levels
    assert exact["tetrahedra"] == 9 * exact["triangles"]     # 3 sub-layers, 3 tetrahedra per prism
    # the box is 8 mm x 4 mm less the 1 mm x 0.1 mm strip; the extrusion is 3 mm tall
    assert close["area_m2"] == pytest.approx(31.9e-6, rel=1e-12)
    assert close["tet_volume_m3"] == pytest.approx(31.9e-6 * 3e-3, rel=1e-12, abs=0)
    # capacitance_matrix, the energy of the 1 V solve and the hand-built spsolve are three routes
    # to one number; they share the stiffness, so they agree far below the discretisation error
    assert close["energy_J_per_m"] == pytest.approx(close["capacitance_F_per_m"] / 2, rel=1e-9, abs=0)
    assert close["strip_charge_over_eps0"] * EPS0 == pytest.approx(close["capacitance_F_per_m"], rel=1e-9, abs=0)
    # the edge table's probe: node numbers near 50,000, where a 32-bit key wraps
    assert exact["edge_table_edges"] == [[0, 1], [0, 2], [1, 2], [49996, 49998], [49996, 49999], [49997, 49998],
                                         [49997, 49999], [49998, 49999]]
    assert exact["edge_table_counts"] == [1, 1, 1, 1, 1, 1, 1, 2]
    json.dumps(out)                                          # the driver reads it as JSON


def test_pyodide_is_pinned_exactly_with_its_integrity_hash():
    package = json.loads((SMOKE / "package.json").read_text(encoding="utf-8"))
    lock = json.loads((SMOKE / "package-lock.json").read_text(encoding="utf-8"))
    version = package["dependencies"]["pyodide"]
    assert re.fullmatch(r"\d+\.\d+\.\d+", version), version
    assert package["private"] is True
    locked = lock["packages"]["node_modules/pyodide"]
    assert locked["version"] == version
    assert locked["integrity"].startswith("sha512-")
    assert locked["resolved"] == f"https://registry.npmjs.org/pyodide/-/pyodide-{version}.tgz"


def test_array_api_compat_matches_the_validation_environment():
    pin = json.loads((SMOKE / "pins.json").read_text(encoding="utf-8"))["array-api-compat"]
    requirements = (ROOT / "tools" / "requirements-py312-linux.txt").read_text(encoding="utf-8")
    assert f"array-api-compat=={pin['version']}\n" in requirements
    assert pin["url"].startswith("https://files.pythonhosted.org/packages/")
    assert pin["url"].endswith(f"/array_api_compat-{pin['version']}-py3-none-any.whl")
    assert re.fullmatch(r"[0-9a-f]{64}", pin["sha256"])


def test_the_job_runs_the_driver_and_skips_drafts():
    workflow = yaml.safe_load((ROOT / ".github" / "workflows" / "validate.yml").read_text(encoding="utf-8"))
    job = workflow["jobs"]["pyodide-smoke"]
    assert job["if"] == "${{ github.event_name != 'pull_request' || !github.event.pull_request.draft }}"
    runs = [(step.get("working-directory"), step["run"].strip()) for step in job["steps"] if "run" in step]
    assert ("tools/pyodide_smoke", "npm ci") in runs
    assert ("tools/pyodide_smoke", "node run.mjs") in runs
    cache = [step for step in job["steps"] if step.get("uses", "").startswith("actions/cache@")]
    assert len(cache) == 1 and cache[0]["with"]["path"] == "tools/pyodide_smoke/.cache"
    assert "package-lock.json" in cache[0]["with"]["key"] and "pins.json" in cache[0]["with"]["key"]
    for step in job["steps"]:                                # every action pinned by commit
        if "uses" in step:
            assert re.fullmatch(r"[\w./-]+@[0-9a-f]{40}", step["uses"]), step["uses"]
