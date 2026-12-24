# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The record's optional ``stiff_cells`` (cad_document_v16.md section 20): a first-order structure whose own stress says
that its tetrahedra are too stiff. The runs need the CAD worker and the compiled mesher; without them they are skipped."""
import copy
import json
import subprocess
from pathlib import Path

import cad_worker
import pytest

from simcase import _stiff_cells
from simcase.studio import cad_runs, cad_study
from test_studio_cad_structure import AXIAL, LEFT, RIGHT, document, heated, material, native, run  # noqa: F401

STATIC = Path(cad_study.__file__).parent / "static"
FIXED = dict(id="bc81", kind="fixed", faces=[LEFT])
PUSH = dict(id="bc84", kind="force", fx=0, fy=0, fz=100.0, faces=[RIGHT])
BENT = [FIXED, PUSH]


def structural(conditions, study=None, version=16, **more):
    return dict(document(conditions, dict(kind="structural", **(study or {})), **more), version=version)


def record_of(doc, h=2.0):
    reply = run(doc, h)
    assert reply["ok"], reply
    return reply["record"]


@pytest.fixture(scope="module")
def bent():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    return record_of(structural(BENT))


def test_a_bent_plate_says_how_stiff_it_is(bent):
    said = bent["stiff_cells"]
    assert list(said) == ["bodies", "ratio", "of", "poisson_ratio"]
    assert said["bodies"] == list(bent["values"]["bodies"]) and said["of"] == "deflection"
    assert list(bent)[list(bent).index("stiff_cells") - 1] == "versions"
    second = record_of(structural(BENT, dict(element_order=2)))
    assert "stiff_cells" not in second
    true = bent["values"]["load_work_j"] / second["values"]["load_work_j"]
    assert true < 0.85 and said["ratio"] == pytest.approx(true, abs=0.2)


def test_the_same_from_its_weight_alone(native):  # noqa: F811
    record = record_of(structural([FIXED], dict(acceleration_m_s2=[0, 0, -9.80665])))
    second = record_of(structural([FIXED], dict(element_order=2, acceleration_m_s2=[0, 0, -9.80665])))
    true = record["values"]["load_work_j"] / second["values"]["load_work_j"]
    assert record["stiff_cells"]["of"] == "deflection" and record["stiff_cells"]["ratio"] == pytest.approx(true, abs=0.2)


def test_a_bar_in_tension_and_a_free_expansion_say_nothing(native):  # noqa: F811
    pull = dict(id="bc84", kind="force", fx=1000.0, fy=0, fz=0, faces=[RIGHT])
    assert "stiff_cells" not in record_of(structural(AXIAL + [pull]))
    assert "stiff_cells" not in record_of(heated(dict(kind="thermo_structural", reference_kelvin=300), AXIAL))


def test_a_heated_or_moved_structure_speaks_of_its_energy(native):  # noqa: F811
    warm = record_of(heated(dict(kind="thermo_structural", reference_kelvin=300), [FIXED, dict(PUSH, fz=1000.0)]))
    assert warm["stiff_cells"]["of"] == "energy"
    moved = record_of(structural([FIXED, dict(id="bc84", kind="displacement", dz=0.01, faces=[RIGHT])]))
    assert moved["stiff_cells"]["of"] == "energy"


def test_a_table_of_the_modulus_is_not_estimated(native):  # noqa: F811
    table = dict(kelvin=[250.0, 450.0], values=[70e9, 60e9])
    doc = heated(dict(kind="thermo_structural", reference_kelvin=300), [FIXED, dict(PUSH, fz=1000.0)])
    record = record_of(dict(doc, version=16, materials=[material(young_modulus=table)]))
    assert record["result"] == "cad-structural-v3" and "stiff_cells" not in record


def read(records):
    script = f"""import {{isCadStructuralRecord as reads}} from {json.dumps((STATIC / 'workspace-cad-heat-record.mjs').as_uri())};
      import fs from 'node:fs'; console.log(JSON.stringify(JSON.parse(fs.readFileSync(0,'utf8')).map(r=>!!reads(r))));"""
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script], input=json.dumps(records), capture_output=True,
                              text=True, timeout=120)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_studio_reads_it_in_its_place_and_refuses_another(bent):
    pairs = [dict(contact="~a|b", status="ambiguous", state="bonded")]
    noted = cad_runs.noted(dict(ok=True, record=bent), pairs)["record"]
    assert list(noted)[list(noted).index("versions"):][:3] == ["versions", "unconfirmed_contacts", "stiff_cells"]
    without = {k: v for k, v in bent.items() if k != "stiff_cells"}
    assert read([bent, noted, without]) == [True, True, True]
    said, bad = bent["stiff_cells"], []
    for change in (dict(ratio=0.9), dict(ratio=-0.1), dict(ratio=None), dict(of="stress"), dict(bodies=[]), dict(bodies=["body99"]),
                   dict(bodies=said["bodies"] * 2), dict(poisson_ratio=0.5), dict(more=1)):
        bad.append(dict(bent, stiff_cells=dict(said, **change)))
    bad.append(dict(without, stiff_cells=said))             # in another place: last
    bad.append(dict(bent, stiff_cells=None))
    order2 = copy.deepcopy(bent)
    order2["document"]["studies"][-1]["element_order"] = 2
    bad.append(order2)
    assert read(bad) == [False] * len(bad)


def test_the_limits_are_simcases():
    assert (_stiff_cells.LEAST_RATIO, _stiff_cells.NEARLY_INCOMPRESSIBLE, _stiff_cells.LEAST_RATIO_THERE) == (0.9, 0.45, 0.95)
