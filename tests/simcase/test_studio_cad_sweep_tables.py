# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The server's sweep points, record summaries and CSV tables (cad_document_v12.md sections 5 and 10).

Studio's functions are the reference; the registered fixtures that both pass come with the acceptance
corpus. These tests hold the server's side to the contract's rules on the small records of
data/cad_records_small.json: the order and units of the summary names, the closed forms the records
carry (the plate's resistance L / (sigma A)), ``magnitude`` as sqrt(x*x + y*y + z*z), the CSV quoting, and
numbers written as ECMAScript writes them, checked against Node on random doubles when Node is present.
"""
import json
import math
import random
import shutil
import subprocess
from pathlib import Path

import pytest

from simcase.studio import cad_sweep

RECORDS = json.loads((Path(__file__).parent / "data" / "cad_records_small.json").read_text())


def test_numbers_are_written_as_ecmascript_writes_them():
    cases = {100.0: "100", 0.1: "0.1", 1e-7: "1e-7", 1.5e21: "1.5e+21", 1e21: "1e+21", 1e20: "100000000000000000000",
             1e-6: "0.000001", 2e-5: "0.00002", -2.5: "-2.5", 3.0: "3", -0.0: "0", 5e-324: "5e-324",
             1.7976931348623157e308: "1.7976931348623157e+308", 123456789012345680000.0: "123456789012345680000"}
    for value, text in cases.items():
        assert cad_sweep.js_number(value) == text, value


def test_numbers_match_node_on_random_doubles():
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node is needed to compare with ECMAScript's Number::toString")
    rng = random.Random(20261214)
    values = [rng.uniform(-1, 1) * 10.0 ** rng.randint(-30, 30) for _ in range(4000)]
    values += [float(rng.randint(-10 ** 6, 10 ** 6)) for _ in range(500)]
    values += [rng.randint(1, 9) * 10.0 ** e for e in range(-25, 26) for _ in range(10)]
    script = "const v=JSON.parse(require('fs').readFileSync(0,'utf8'));process.stdout.write(JSON.stringify(v.map(String)))"
    out = subprocess.run([node, "-e", script], input=json.dumps(values), capture_output=True, text=True, check=True)
    assert [cad_sweep.js_number(v) for v in values] == json.loads(out.stdout)


def names(record):
    return [n for n, _ in cad_sweep.record_summary(record)]


def test_the_summary_names_and_their_order():
    assert names(RECORDS["transient_heat"]) == ["maximum_k", "minimum_k", "conditions_w/bc95", "bodies/body3/minimum_k",
                                                "bodies/body3/maximum_k", "balance_w"]
    assert names(RECORDS["electric"]) == ["resistance_ohm", "power_w", "conditions_a/bc91", "conditions_a/bc92",
                                          "bodies/body3/minimum_v", "bodies/body3/maximum_v"]
    joule = names(RECORDS["joule_insulating_bonded"])
    assert joule.index("power_w") < joule.index("maximum_k")                   # electric part first
    assert "bodies/body7/minimum_v" not in joule and "bodies/body7/minimum_k" in joule   # an insulator: heat only
    thermo = names(RECORDS["thermo_separated_overlap"])
    assert thermo.index("balance_w") < thermo.index("max_displacement_mm") and "load_time_s" not in thermo
    assert "overlaps_mm/" + next(iter(RECORDS["thermo_separated_overlap"]["values"]["structure"]["overlaps"])) in thermo


def test_summary_values_follow_the_records():
    electric = dict(cad_sweep.record_summary(RECORDS["electric"]))
    assert electric["resistance_ohm"] == pytest.approx(0.02 / (1e5 * 5e-5), rel=1e-12)       # L / (sigma A)
    assert electric["resistance_ohm"] == (0.1 - 0.0) / RECORDS["electric"]["values"]["conditions"]["bc91"]["a"]
    transient = RECORDS["transient_heat"]["values"]
    summary = dict(cad_sweep.record_summary(RECORDS["transient_heat"]))
    assert summary["conditions_w/bc95"] == transient["conditions_w"]["bc95"][-1]
    assert summary["maximum_k"] == transient["bodies"]["body3"]["maximum_k"][-1]
    structure = RECORDS["structural_tension"]["values"]
    s = dict(cad_sweep.record_summary(RECORDS["structural_tension"]))
    for support, (x, y, z) in structure["reactions_n"].items():
        assert s[f"reactions_n/{support}/magnitude"] == math.sqrt(x * x + y * y + z * z)
    assert s["max_von_mises_pa"] == max(b["max_von_mises_pa"] for b in structure["bodies"].values())
    for record in RECORDS.values():
        for _, value in cad_sweep.record_summary(record):
            assert math.isfinite(value)
            assert not (value == 0 and math.copysign(1.0, value) < 0)            # never -0


def test_minus_zero_is_written_zero():
    record = json.loads(json.dumps(RECORDS["electric"]))
    record["values"]["bodies"]["body3"]["minimum_v"] = -0.0
    assert math.copysign(1.0, dict(cad_sweep.record_summary(record))["bodies/body3/minimum_v"]) == 1.0
    assert ",0\n" in cad_sweep.summary_csv(record)


def test_summary_and_time_series_csv():
    text = cad_sweep.summary_csv(RECORDS["electric"])
    lines = text.split("\n")
    assert lines[0] == "name,value" and text.endswith("\n") and not text.startswith("﻿")
    assert len(lines) == len(cad_sweep.record_summary(RECORDS["electric"])) + 2
    series = cad_sweep.time_series_csv(RECORDS["transient_heat"]).split("\n")
    assert series[0] == "time_s,conditions_w/bc95,bodies/body3/minimum_k,bodies/body3/maximum_k,bodies/body3/stored_j"
    assert series[1].split(",")[1] == ""                                      # no interval ends at t = 0
    assert len(series) == len(RECORDS["transient_heat"]["values"]["times_s"]) + 2
    for kind in ("electric", "joule_insulating_bonded", "structural_tension", "thermo_separated_overlap"):
        with pytest.raises(cad_sweep.Refused) as refused:
            cad_sweep.time_series_csv(RECORDS[kind])
        assert (refused.value.code, refused.value.params, str(refused.value)) == \
            ("CAD_EXPORT", {"reason": "maps"}, "This run has no time series.")


def test_sweep_csv_quotes_and_leaves_missing_cells_empty():
    record = {"values": {"points": [
        {"value": 0.01, "status": "done", "summary": [["power_w", 2.5], ["conditions_a/bc,1", 1e-7]]},
        {"value": 0.02, "status": "refused", "code": "CAD_MESH_LIMIT", "path": None, "params": None},
        {"value": 0.03, "status": "done", "summary": [["power_w", 1.25], ["resistance_ohm", 0.008]]}]}}
    assert cad_sweep.sweep_csv(record) == (
        'value,status,code,power_w,"conditions_a/bc,1",resistance_ohm\n'
        "0.01,done,,2.5,1e-7,\n"
        "0.02,refused,CAD_MESH_LIMIT,,,\n"
        "0.03,done,,1.25,,0.008\n")


def base_document():
    return json.loads(json.dumps(RECORDS["electric"]["document"]))


@pytest.mark.parametrize("parameter,where", [
    ({"kind": "dimension", "sketch": "sketch1", "constraint": "width"},
     lambda d: next(c for c in d["commands"][0]["constraints"] if c["id"] == "width")["value"]),
    ({"kind": "feature", "feature": "extrude2", "key": "depth"}, lambda d: d["commands"][1]["depth"]),
    ({"kind": "material", "material": "mat90", "key": "electrical_conductivity"},
     lambda d: d["materials"][0]["electrical_conductivity"]),
    ({"kind": "condition", "condition": "bc91", "key": "volts"}, lambda d: d["conditions"][0]["volts"]),
])
def test_a_point_writes_its_value_and_nothing_else(parameter, where):
    doc = base_document()
    sweep = {"id": "study98", "name": "S", "kind": "sweep", "study": "study99", "parameter": parameter,
             "values": [1.5, 2.5, 7.0]}
    point = cad_sweep.sweep_point(doc, sweep, 2)
    assert where(point) == 7.0
    assert where(doc) != 7.0                                                   # the input is not changed
    point_again = json.loads(json.dumps(point))
    assert cad_sweep.sweep_point(doc, sweep, 2) == point_again


def test_a_value_where_the_field_was_absent_takes_its_place_in_the_writers_order():
    doc = base_document()
    doc["materials"][0] = {k: v for k, v in doc["materials"][0].items() if k != "density"}
    sweep = {"parameter": {"kind": "material", "material": "mat90", "key": "density"}, "values": [1000.0, 2000.0]}
    material = cad_sweep.sweep_point(doc, sweep, 0)["materials"][0]
    assert list(material)[:4] == ["id", "name", "thermal_conductivity", "density"]
    body = {"parameter": {"kind": "body", "body": "body3", "key": "heat_source_density"}, "values": [0.0, 5.0]}
    assert list(cad_sweep.sweep_point(doc, body, 1)["bodies"][0]) == ["body", "material", "heat_source_density"]


def test_a_count_is_written_as_a_whole_number():
    doc = base_document()
    doc["commands"].append({"op": "pattern", "id": "pattern9", "count": 2})
    sweep = {"parameter": {"kind": "feature", "feature": "pattern9", "key": "count"}, "values": [2, 3, 4]}
    value = cad_sweep.sweep_point(doc, sweep, 1)["commands"][-1]["count"]
    assert value == 3 and isinstance(value, int)


def test_a_summary_names_unit_is_that_of_its_quantity_part():
    assert cad_sweep.summary_unit("conditions_w/bc1_k") == "W"           # the condition ID does not decide
    assert cad_sweep.summary_unit("bodies/body3_n/maximum_k") == "K"
    assert cad_sweep.summary_unit("reactions_n/bc81/magnitude") == "N"
    assert cad_sweep.summary_unit("resistance_ohm") == "\u03a9" and cad_sweep.summary_unit("load_work_j") == "J"
    assert cad_sweep.summary_unit("overlaps_mm/~body3|body7") == "mm"
    for record in RECORDS.values():
        assert all(cad_sweep.summary_unit(n) for n, _ in cad_sweep.record_summary(record))


def test_numbers_kept_with_their_written_digits_are_written_as_studio_writes_them():
    """A sweep record read with the request reader's numbers (Decimal, the digits as written: 0.100, 1e-07,
    1.5e+21), as a run's points carry the document's sweep values, gives the table Studio gives for the same text."""
    from decimal import Decimal
    twins = json.loads((Path(__file__).parent / "cad_sweep_twins.json").read_text(encoding="utf-8"))
    twin = twins["sweep_csv"][0]
    text = json.dumps(twin["record"]).replace('"value": 0.1,', '"value": 0.100,')
    assert '"value": 0.100,' in text and '"value": 1e-07,' in text
    kept = json.loads(text, parse_float=Decimal)
    assert cad_sweep.sweep_csv(kept) == twin["expect"]
    assert cad_sweep._cell(Decimal("2.50")) == "2.5" and cad_sweep._cell(Decimal("-0.0")) == "0"
    assert cad_sweep._cell(Decimal("1E+3")) == "1000" and cad_sweep._cell(Decimal("300.0")) == "300"
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node is needed to compare with Studio's cadSweepCsv")
    static = Path(cad_sweep.__file__).parent / "static" / "workspace-cad-summary.mjs"
    script = (f"import('{static.as_uri()}').then(async M=>{{const fs=await import('node:fs');"
              "process.stdout.write(M.cadSweepCsv(JSON.parse(fs.readFileSync(0,'utf8'))));})")
    done = subprocess.run([node, "-e", script], input=text, capture_output=True, text=True, timeout=120)
    assert done.returncode == 0, done.stderr
    assert done.stdout == cad_sweep.sweep_csv(kept)
