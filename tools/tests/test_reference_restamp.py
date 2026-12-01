# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The provenance-only restamp of a stored reference record (studies/reference_restamp.py).

A restamp may change provenance only. It must refuse a record whose stored hashes do not follow from
its inputs and values, or whose content hash does not join its last regeneration entry. It takes the
review and approval texts from its caller, and it adds no entry when nothing changes.
"""

import hashlib
import importlib.util
import json
from pathlib import Path
import shutil

import pytest

ROOT = Path(__file__).resolve().parents[2]
RECORDS = ROOT / "tests" / "simcase" / "reference_values" / "skfem"
SPEC = importlib.util.spec_from_file_location("reference_restamp", ROOT / "studies" / "reference_restamp.py")
restamp = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(restamp)

ARGS = {"reason": "a provenance-only test", "review": "a test review", "approval": "a test approval",
        "tool_version": "test tools", "date": "2026-12-01"}


@pytest.fixture
def record(tmp_path):
    path = tmp_path / "heat_spreader_box_via.json"
    shutil.copy(RECORDS / path.name, path)
    return path


def stored(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rehash(data):
    """Recompute both hashes the way docs/stored-reference-values.md defines them."""
    data["values_sha256"] = restamp._values_sha256(data["values"])
    data["content_sha256"] = hashlib.sha256(restamp._canonical(
        {"inputs": data["inputs"], "values_sha256": data["values_sha256"]})).hexdigest()


def scale_finest_q(data):
    spec = next(v for v in data["values"] if v["name"] == "Q")
    spec["data"][-1] *= 1.05


def test_restamp_refuses_a_value_change_with_the_hashes_rehashed(record):
    data = stored(record)
    scale_finest_q(data)
    rehash(data)
    record.write_text(json.dumps(data), encoding="utf-8")
    before = record.read_bytes()
    with pytest.raises(SystemExit, match="does not join the last regeneration entry"):
        restamp.restamp_record(record, generator_sha256="0" * 64, failed_or_discarded=data["failed_or_discarded"],
                               **ARGS)
    assert record.read_bytes() == before


def test_restamp_refuses_a_value_change_with_the_hashes_left(record):
    data = stored(record)
    scale_finest_q(data)
    record.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(SystemExit, match="do not follow from its inputs and values"):
        restamp.restamp_record(record, generator_sha256="0" * 64, failed_or_discarded=data["failed_or_discarded"],
                               **ARGS)


@pytest.mark.parametrize("missing", ["reason", "review", "approval", "tool_version", "date"])
def test_restamp_needs_reason_review_and_approval(record, missing):
    data = stored(record)
    with pytest.raises(SystemExit, match=missing):
        restamp.restamp_record(record, generator_sha256="0" * 64, failed_or_discarded=data["failed_or_discarded"],
                               **{**ARGS, missing: "  "})


def test_restamp_with_nothing_changed_adds_no_entry(record):
    data = stored(record)
    before = record.read_bytes()
    status = restamp.restamp_record(record, generator_sha256=data["generator"]["sha256"],
                                    failed_or_discarded=data["failed_or_discarded"], **ARGS)
    assert status == "nothing to restamp"
    assert record.read_bytes() == before


def test_restamp_appends_one_entry_that_joins_and_keeps_both_hashes(record):
    data = stored(record)
    entries = len(data["regeneration"])
    status = restamp.restamp_record(record, generator_sha256="1" * 64, failed_or_discarded=data["failed_or_discarded"],
                                    **ARGS)
    after = stored(record)
    assert status == "restamped"
    assert (after["values_sha256"], after["content_sha256"]) == (data["values_sha256"], data["content_sha256"])
    assert len(after["regeneration"]) == entries + 1
    entry = after["regeneration"][-1]
    assert entry["previous_content_sha256"] == entry["content_sha256"] == data["content_sha256"]
    assert (entry["review"], entry["approval"], entry["date"]) == ("a test review", "a test approval", "2026-12-01")
    assert after["generator"]["sha256"] == "1" * 64
    assert after["values"] == data["values"] and after["inputs"] == data["inputs"]
    rehashed = json.loads(json.dumps(after))
    rehash(rehashed)
    assert (rehashed["values_sha256"], rehashed["content_sha256"]) == (data["values_sha256"], data["content_sha256"])


@pytest.mark.parametrize("nothing_to_change", [False, True])
def test_restamp_refuses_a_broken_regeneration_chain(record, nothing_to_change):
    data = stored(record)
    data["regeneration"][0]["previous_content_sha256"] = "0" * 64
    record.write_text(json.dumps(data), encoding="utf-8")
    before = record.read_bytes()
    generator = data["generator"]["sha256"] if nothing_to_change else "1" * 64
    with pytest.raises(SystemExit, match=r"regeneration\[0\]"):
        restamp.restamp_record(record, generator_sha256=generator, failed_or_discarded=data["failed_or_discarded"],
                               **ARGS)
    assert record.read_bytes() == before


def test_restamp_refuses_an_entry_that_does_not_join_the_one_before(record):
    data = stored(record)
    entry = data["regeneration"][1]
    entry["mode"] = "rebaseline"
    entry["previous_content_sha256"] = "0" * 64
    record.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(SystemExit, match=r"regeneration\[1\] does not join regeneration\[0\]"):
        restamp.restamp_record(record, generator_sha256="1" * 64, failed_or_discarded=data["failed_or_discarded"],
                               **ARGS)


@pytest.mark.parametrize("field, value, message", [("mode", "foo", "mode"), ("review", "", "review")])
def test_restamp_refuses_an_entry_the_loader_refuses(record, field, value, message):
    data = stored(record)
    data["regeneration"][1][field] = value
    record.write_text(json.dumps(data), encoding="utf-8")
    before = record.read_bytes()
    with pytest.raises(SystemExit, match=rf"regeneration\[1\].*{message}"):
        restamp.restamp_record(record, generator_sha256="1" * 64, failed_or_discarded=data["failed_or_discarded"],
                               **ARGS)
    assert record.read_bytes() == before
