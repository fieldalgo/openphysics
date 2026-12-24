# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A second-order record whose second solve was not made says so (cad_document_v16.md section 15.5,
``solver.refinement`` "skipped"), and Studio's reader takes it and says it in words.

A quarter tube heated through its wall and free to grow: at h 1 mm its elastic system is iterated and the imbalance
that solve leaves is about 2e-14 of the load, five times under the bound. Straight and curved elements and a study that
lists its bodies write the same place; a factored system and a first-order record have no such key (a coupled run is
first order only). The tests need the CAD worker, the compiled mesher and Node.js.
"""
import copy
import json
import subprocess
from pathlib import Path

import pytest

from simcase.studio import cad_study
from test_studio_cad_curved import A, B, L, faces, native, quarter, run, study, symmetry  # noqa: F401

READS = """
import {readFileSync} from 'node:fs';
const S = %s, R = await import(S + 'workspace-cad-heat-record.mjs'), W = await import(S + 'workspace-cad-element-order.mjs');
const all = JSON.parse(readFileSync(%s, 'utf8'));
console.log(JSON.stringify(all.map(r => ({read: R.isCadStructuralRecord(r), text: W.recordSolverText(r)}))));
"""


def studio(records, tmp_path):
    source = tmp_path / "records.json"
    source.write_text(json.dumps(records))
    static = (Path(cad_study.__file__).parent / "static").as_uri() + "/"
    done = subprocess.run(["node", "--input-type=module", "-e", READS % (json.dumps(static), json.dumps(str(source)))],
                          capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def heated(shape="curved", left_out=False):
    """With ``left_out``, a rod fills the bore and conducts, and the study lists the tube alone for its structure."""
    doc = quarter(left_out)
    find = faces(doc)
    conditions = symmetry(find) + [
        dict(kind="fixed_temperature", kelvin=400.0,
             faces=find("body8", "plane", 2, L) if left_out else find("body3", "cylinder", radius=A)),
        dict(kind="fixed_temperature", kelvin=300.0, faces=find("body3", "cylinder", radius=B))]
    out = study(doc, conditions, "thermo_structural", shape, bodies=("body3", "body8") if left_out else ("body3",))
    if left_out:
        out["studies"][0]["bodies"] = ["body3"]
    return out


@pytest.mark.parametrize("shape, left_out", [("curved", False), (None, False), (None, True)])
def test_a_skipped_second_solve_is_in_the_record_and_studio_says_it(shape, left_out, tmp_path):
    record = run(heated(shape, left_out), 1.0)
    solver = record["solver"]
    assert list(solver) == ["preconditioner", "iterations", "factorized", "refinement"]
    assert solver["refinement"] == "skipped" and solver["factorized"] is False and solver["iterations"] > 0
    broken = []
    for change in ({"refinement": "solved"}, {"refinement": None}, {"factorized": True}, {"iterations": 0}):
        broken.append(copy.deepcopy(record))
        broken[-1]["solver"].update(change)
    said = studio([record, *broken], tmp_path)
    assert [s["read"] for s in said] == [True, False, False, False, False]
    assert said[0]["text"]["en"].endswith(
        " iterations. The second solve, which corrects and checks the first, was not run: the imbalance the first left "
        "was at most 1e-13 of the load. The result has one check fewer.")
    assert said[0]["text"]["ko"].endswith("회. 첫 풀이를 바로잡고 확인하는 둘째 풀이는 하지 않았습니다. 첫 풀이가 남긴 불균형이 하중의 1e-13 이하였습니다. 결과에는 확인이 하나 적습니다.")


def test_a_factored_and_a_first_order_record_have_no_such_key(tmp_path):
    factored = run(heated(), 2.0)
    assert factored["solver"] == {"preconditioner": None, "iterations": 0, "factorized": True}
    first = heated(shape=None)
    first["studies"][0].pop("element_order")
    linear = run(first, 1.0)
    assert "solver" not in linear
    said = studio([factored, linear], tmp_path)
    assert [s["read"] for s in said] == [True, True]
    assert said[0]["text"]["en"] == "Solved by factorization." and said[1]["text"] is None
