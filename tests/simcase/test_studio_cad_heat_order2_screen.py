# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's reader of a steady heat run at second order (cad_document_v16.md section 28.4, case HO6): a real order 2
record is read; its vertex temperatures are the first N values, as at order 1; a record missing or misplacing one of section 28.4's keys is refused, and an order 1 record with one of them
is too. The run's current state follows the order chosen in the panel."""
import base64
import copy
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest

import cad_worker
from simcase.studio import cad_heat, cad_study

STATIC = Path(cad_study.__file__).parent / "static"
HERE = Path(__file__).parent


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    pytest.importorskip("galerkin")


def heated_bar():
    """The hanging bar (10 x 10 x 100 mm, steel 45 W/(m K)) held at 400 K at its end and cooled by convection on two
    sides to 300 K at 50 W/(m² K)."""
    doc = json.loads((HERE / "cad10_hanging_bar.json").read_text())
    faces = [c["faces"][0] for c in doc["conditions"]]
    doc["conditions"] = [dict(id="bc70", kind="fixed_temperature", kelvin=400.0, faces=[faces[0]], unresolved=[]),
                         dict(id="bc71", kind="convection", coefficient=50.0, ambient_kelvin=300.0, faces=faces[1:], unresolved=[])]
    doc["studies"] = []
    doc["version"] = 17  # Studio upgrades a document as it opens it, so the runs it keeps carry the current version
    return doc


def unpack(text, dtype):
    return np.frombuffer(base64.b64decode(text), dtype=dtype)


def node(script):
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script], capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        pytest.skip("Node.js required for Studio's reader")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def test_an_order_2_record_is_read_and_saved_and_a_broken_one_is_refused(native, tmp_path):
    doc = heated_bar()
    one = cad_heat.run(doc, h_mm=4.0, jobs=Jobs())
    two = cad_heat.run(doc, h_mm=4.0, jobs=Jobs(), element_order=2)
    assert one.get("ok") and two.get("ok"), (one, two)
    one, two = one["record"], two["record"]
    assert two["mesh"]["element_order"] == 2 and two["mesh"]["quadratic_nodes"] > 0
    vertices = len(unpack(two["field"]["nodes_m"], "<f8")) // 3
    broken = {}
    b = copy.deepcopy(two); del b["field"]["quadratic_edges"]; broken["no quadratic_edges"] = b
    b = copy.deepcopy(two); b["field"]["temperature_k"] = one["field"]["temperature_k"]; broken["vertex temperatures only"] = b
    b = copy.deepcopy(two); del b["mesh"]["quadratic_nodes"]; broken["no quadratic_nodes"] = b
    b = copy.deepcopy(two); b["mesh"]["element_order"] = 3; broken["order 3"] = b
    b = copy.deepcopy(two); b["mesh"]["quadratic_nodes"] += 1; broken["one edge node too many"] = b
    b = copy.deepcopy(one); b["mesh"]["quadratic_nodes"] = 0; broken["order 1 with quadratic_nodes"] = b
    b = copy.deepcopy(one); b["field"]["quadratic_edges"] = two["field"]["quadratic_edges"]; broken["order 1 with quadratic_edges"] = b
    edges = unpack(two["field"]["quadratic_edges"], "<u4").copy()
    edges[0] = vertices
    b = copy.deepcopy(two); b["field"]["quadratic_edges"] = base64.b64encode(edges.astype("<u4").tobytes()).decode()
    broken["an edge to a node that is not a vertex"] = b
    assert list(two)[list(two).index("mesh") + 1] == "solver" and "solver" not in one
    b = copy.deepcopy(two); b["solver"] = {"preconditioner": "diagonal", "iterations": 3}; broken["a solver without factorized"] = b
    b = copy.deepcopy(two); del b["solver"]; broken["order 2 without solver"] = b
    keys = list(one)
    b = dict([*[(k, one[k]) for k in keys[:keys.index("mesh") + 1]], ("solver", two["solver"]),
              *[(k, one[k]) for k in keys[keys.index("mesh") + 1:]]]); broken["order 1 with solver"] = b
    source = tmp_path / "records.json"
    source.write_text(json.dumps({"one": one, "two": two, "broken": broken}))
    got = node(f"""import * as R from {json.dumps((STATIC / 'workspace-cad-heat-record.mjs').as_uri())};
      import * as S from {json.dumps((STATIC / 'workspace-model3d-session.mjs').as_uri())};
      import * as M from {json.dumps((STATIC / 'workspace-cad-materials.mjs').as_uri())};
      import {{readFileSync}} from 'node:fs';
      const x = JSON.parse(readFileSync({json.dumps(str(source))}, 'utf8'));
      const text = S.writeModel3dSession(x.two.document, null, [x.one, x.two]);
      const back = S.readModel3dSession(JSON.parse(text));
      const again = S.writeModel3dSession(back.document, null, back.runs);
      const at = s => M.runStatus(x.two, x.two.document, s);
      console.log(JSON.stringify({{one: R.isCadHeatRecord(x.one), two: R.isCadHeatRecord(x.two),
        broken: Object.fromEntries(Object.entries(x.broken).map(([k, r]) => [k, R.isCadHeatRecord(r)])),
        same: JSON.stringify(back.runs[1]) === JSON.stringify(x.two), again: again === text,
        at2: at({{...x.two.settings, element_order: 2}}), at1: at(x.two.settings),
        oneAt1: M.runStatus(x.one, x.one.document, x.one.settings).current,
        oneAt2: M.runStatus(x.one, x.one.document, {{...x.one.settings, element_order: 2}}).current}}));""")
    assert got["one"] is True and got["two"] is True
    assert got["broken"] == {k: False for k in broken}
    assert got["same"] and got["again"]
    assert got["at2"] == {"current": True, "differs": []} and got["at1"] == {"current": False, "differs": ["mesh"]}
    assert got["oneAt1"] is True and got["oneAt2"] is False
    # the first N values are the vertex field: the held end at 400 K, the rest between the ambient and it
    t2 = unpack(two["field"]["temperature_k"], "<f8")
    assert len(t2) == vertices + two["mesh"]["quadratic_nodes"]
    assert abs(t2[:vertices].max() - 400.0) < 1e-9 and t2[:vertices].min() > 300.0
