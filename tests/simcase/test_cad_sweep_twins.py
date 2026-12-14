# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The twin fixtures of the stage 6c corpus (cad_sweep_twins.json) follow from the contract's text: the
independent reading (cad_sweep_reference.py) reproduces them, and its rules are checked here against the
records' own values and the contract's order, independently of the fixture."""
import json
import math
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_sweep_reference as T  # noqa: E402
from cad_export_readers import js_json, read_csv  # noqa: E402

TWINS = json.loads((HERE / "cad_sweep_twins.json").read_text(encoding="utf-8"))


def record(entry):
    if "record" in entry:
        return entry["record"]
    return json.loads((HERE / entry["file"]).read_text(encoding="utf-8"))["records"][entry["key"]]


def by_name(name):
    (e,) = [e for e in TWINS["summaries"] if e["name"] == name]
    return e, record(e)


@pytest.mark.parametrize("name", [e["name"] for e in TWINS["summaries"]])
def test_the_reference_reproduces_each_summary_and_table(name):
    e, rec = by_name(name)
    assert T.record_summary(rec) == e["summary"]
    assert e["units"] == [[n, T.summary_unit(n)] for n, _ in e["summary"]]
    assert T.summary_csv(rec) == e["summary_csv"]
    if "time_series_csv" in e:
        assert T.time_series_csv(rec) == e["time_series_csv"]


def test_the_reference_reproduces_points_and_the_sweep_table():
    doc = TWINS["points"]["document"]
    for c in TWINS["points"]["cases"]:
        assert js_json(T.sweep_point(doc, c["sweep"], c["k"])) == c["expect_json"]
    for c in TWINS["sweep_csv"]:
        assert T.sweep_csv(c["record"]) == c["expect"]


def test_every_record_kind_and_part_order_is_covered():
    kinds = {record(e)["result"] for e in TWINS["summaries"]}
    assert kinds == {"cad-steady-heat-v3", "cad-transient-heat-v1", "cad-electric-v1", "cad-joule-v1",
                     "cad-structural-v1"}
    _, joule = by_name("joule")
    names = [n for n, _ in T.record_summary(joule)]
    assert names.index("power_w") < names.index("maximum_k")  # the electric part, then the heat part
    _, thermo = by_name("thermo_joule_steady")
    names = [n for n, _ in T.record_summary(thermo)]
    assert names.index("power_w") < names.index("maximum_k") < names.index("max_displacement_mm")
    assert "load_time_s" not in names


def test_summary_values_are_the_records_own():
    _, elec = by_name("electric")
    s = dict(T.record_summary(elec))
    first, second = [c for c in elec["document"]["conditions"] if c["kind"] == "potential"]
    a1 = elec["values"]["conditions"][first["id"]]["a"]
    assert s["resistance_ohm"] == (first["volts"] - second["volts"]) / a1 > 0
    _, tension = by_name("structural_tension")
    s = dict(T.record_summary(tension))
    for sid, (x, y, z) in tension["values"]["reactions_n"].items():
        assert s[f"reactions_n/{sid}/magnitude"] == math.sqrt(x * x + y * y + z * z)
    bodies = tension["values"]["bodies"]
    assert s["max_displacement_mm"] == max(b["max_displacement_mm"] for b in bodies.values())
    _, steady = by_name("steady_two_bodies")
    pairs = T.record_summary(steady)
    assert [n for n, _ in pairs][:2] == ["maximum_k", "minimum_k"]
    assert dict(pairs)["minimum_k"] == min(b["minimum_k"] for b in steady["values"]["bodies"].values())
    conds = [n for n, _ in pairs if n.startswith("conditions_w/")]
    assert conds == [f"conditions_w/{c['id']}" for c in steady["document"]["conditions"]]
    _, transient = by_name("transient_heat")
    s = dict(T.record_summary(transient))
    (cid,) = transient["values"]["conditions_w"]
    assert s[f"conditions_w/{cid}"] == transient["values"]["conditions_w"][cid][-1]


def test_insulating_bodies_have_no_potential_entries():
    _, rec = by_name("joule_insulating_bonded")
    names = [n for n, _ in T.record_summary(rec)]
    mats = {m["id"]: m for m in rec["document"]["materials"]}
    insulating = [b["body"] for b in rec["document"]["bodies"] if "electrical_conductivity" not in mats[b["material"]]]
    assert insulating, "the fixture has an insulating body"
    assert not any(n.startswith(f"bodies/{b}/minimum_v") for b in insulating for n in names)


def test_tables_parse_as_rfc_4180():
    for e in TWINS["summaries"]:
        header, rows = read_csv(e["summary_csv"].encode())
        assert header == ["name", "value"] and [r[0] for r in rows] == [n for n, _ in e["summary"]]
        assert [float(r[1]) for r in rows] == [v for _, v in e["summary"]]
    (c,) = TWINS["sweep_csv"]
    header, rows = read_csv(c["expect"].encode())
    assert header[:3] == ["value", "status", "code"] and header[-1] == "resistance_ohm"  # first-seen order
    assert [r[1] for r in rows] == ["done", "refused", "done", "cancelled"]


def test_point_documents_change_one_field_and_place_new_keys_in_order():
    doc = TWINS["points"]["document"]
    point = json.loads(TWINS["points"]["cases"][-1]["expect_json"])  # body heat_source_density, k = 1
    assert list(point["bodies"][0]) == ["body", "material", "heat_source_density"]
    mat = [c for c in TWINS["points"]["cases"] if c["sweep"] == "study94"][0]
    keys = list(json.loads(mat["expect_json"])["materials"][0])
    assert keys.index("electrical_conductivity") == keys.index("specific_heat") + 1
    for c in TWINS["points"]["cases"]:
        got = json.loads(c["expect_json"])
        changed = [k for k in doc if got[k] != doc[k]]
        assert len(changed) <= 1, (c, changed)


@pytest.mark.parametrize("name,unit", [
    ("conditions_w/bc5", "W"), ("reactions_n/bc81/x", "N"), ("reactions_n/bc81/magnitude", "N"),
    ("overlaps_mm/~body3|body7", "mm"), ("bodies/body3/minimum_v", "V"), ("bodies/body3/max_von_mises_pa", "Pa"),
    ("interfaces_a/~body3|body7", "A"), ("resistance_ohm", "Ω"), ("load_work_j", "J"), ("maximum_k", "K")])
def test_units_come_from_the_quantity_part(name, unit):
    assert T.summary_unit(name) == unit
