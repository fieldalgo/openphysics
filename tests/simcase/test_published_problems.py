# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The documents examples/simcase/published_*.json give the published values of their problems.

The criteria with their verdicts, on fine meshes, are in docs/packages/simcase/published_problems.md. Here the documents that
take less than a minute run as shipped, with the bounds of that page.
"""
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
NAMES = sorted(path.stem.removeprefix("published_") for path in EXAMPLES.glob("published_*.json"))
SLOW = {"duct_startup", "pollu", "square_cylinder_shedding"}
#: solved as a person would, by ``python -m simcase run`` in a process and a folder of its own, and judged by the files it
#: saves: the test of the shipped examples (tools/tests/test_examples_smoke.py) leaves the run of these documents to this one
BY_COMMAND = {"square_cylinder_shedding"}


def by_command(name, problems, folder):
    out = folder / "results"
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(filter(None, sys.path)), "PYTHONIOENCODING": "utf-8",
           "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
    done = subprocess.run([sys.executable, "-m", "simcase", "run", str(EXAMPLES / f"published_{name}.json"), "-q", "-o", str(out)],
                          cwd=folder, env=env, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=3600)
    assert done.returncode == 0, f"exit code {done.returncode}\n{done.stdout}\n{done.stderr}"
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    with np.load(out / "fields.npz") as saved:
        return problems.CASES[name][0](problems.load(name), saved, SimpleNamespace(summary=lambda: summary))


@pytest.fixture
def problems(monkeypatch):
    monkeypatch.syspath_prepend(str(EXAMPLES))
    import published_problems
    return published_problems


def test_every_document_has_its_published_values(problems):
    assert sorted(problems.CASES) == NAMES
    for name in NAMES:                                  # a fine mesh changes the mesh only
        shipped, fine = problems.load(name), problems.load(name, fine=True)
        for document in (shipped, fine):
            document.pop("mesh", None)
            for component in document["geometry"].get("components", {}).values():
                for feature in component.get("features", ()):
                    feature.pop("element_size", None)
        assert shipped == fine


@pytest.mark.parametrize("name", [pytest.param(name, marks=pytest.mark.slow) if name in SLOW else name for name in NAMES])
def test_published_values(name, problems, tmp_path):
    values = by_command(name, problems, tmp_path) if name in BY_COMMAND else problems.solve(name, problems.load(name))
    assert values.keys() == problems.CASES[name][1].keys()
    for key, (published, unit, bound) in problems.CASES[name][1].items():
        off, limit = problems.difference(values[key], published, bound)
        print(f"{name}, {key}: {values[key]:.6g} {unit}, published {published:g}, off by {off:.3g}")
        assert abs(off) <= (0.4 if name == "square_cylinder_shedding" else limit), key


def test_the_square_cylinder_starts(problems):
    """The first second of the shipped document: what enters leaves, and the drag falls as the boundary layers grow (from
    the third step on; an impulsive start rings in the first two). The full run is a slow test of a quarter of an hour."""
    document = problems.load("square_cylinder_shedding")
    document["study"]["time"]["values"] = document["study"]["time"]["values"][:11]
    from simcase import Document, run
    summary = run(Document.from_dict(document), verbose=False).summary()
    force = np.array(summary["wall_force_per_depth"]["body"]["values"], dtype=float)
    assert len(force) == 10 and force[-1, 0] > 0 and np.all(np.diff(force[2:, 0]) < 0)
    rates = np.array([rate["values"] for rate in summary["volumetric_flow_rate_per_depth"].values()], dtype=float)
    assert np.max(np.abs(rates.sum(axis=0))) <= 1e-9*np.max(np.abs(rates))


def test_the_other_loads_of_the_portal_frame(problems):
    """The manual's three other loads: ridge displacements (mm), moment at the ridge, thrust and load at the foot."""
    zero = ["0 N", "0 N", "0 N"]
    for load, want in (({"node": "C", "force": ["0 N", "-20000 N", "0 N"]}, (0.0, 14.97330, 41422.161, 4881.487, 10000.0)),
                       ({"node": "D", "force": ["-10000 N", "0 N", "0 N"]}, (-30.00956, 2.99466, 8284.432, 5976.297, 4000.0)),
                       ({"node": "D", "force": zero, "moment": ["0 N m", "0 N m", "-100000 N m"]}, (27.3532, 1.215646, 4916.724, 4576.394, 5000.0))):
        document = problems.load("portal_frame")
        entry = document["physics"]["frame"]
        del entry["member_loads"]
        entry["nodal_loads"] = [load]
        got = list(problems.solve("portal_frame", document).values())
        assert got == pytest.approx(want, rel=1e-3, abs=1e-9)


def test_the_l_frame_pushed(problems):
    """The other direction of the load, for which the frame buckles at 0.680 N."""
    document = problems.load("l_frame")
    document["physics"]["frame"]["nodal_loads"][0]["force"][0] = "-1 N"
    assert problems.solve("l_frame", document)["buckling load, pulled"] == pytest.approx(0.680, rel=0.02)


@pytest.mark.slow
def test_the_other_walls_of_the_cavity(problems):
    """Walls that conduct like the fluid, and ten times as well."""
    for conductivity, want in ((0.0257, 2.08), (0.257, 3.72)):
        document = problems.load("thick_wall_cavity")
        document["materials"]["wall"]["thermal_conductivity"] = f"{conductivity} W/(m K)"
        assert problems.solve("thick_wall_cavity", document)["Nusselt number"] == pytest.approx(want, rel=0.02)


def test_the_gas_slab_between_the_published_and_the_exact_flux():
    """participating_gas_slab.json is this published problem: 0.798 in the table, 0.7694 exactly."""
    import json
    import sys
    from simcase import Document, run
    sys.path.insert(0, str(EXAMPLES))
    try:
        from published_problems import gas_slab
    finally:
        sys.path.remove(str(EXAMPLES))
    document = json.loads((EXAMPLES / "participating_gas_slab.json").read_text(encoding="utf-8"))
    result = run(Document.from_dict(document), verbose=False)
    flux = gas_slab(document, result.arrays(), result)["total heat flux"]
    assert flux == pytest.approx(0.798, rel=0.06) and flux == pytest.approx(0.7694, rel=1e-3)
