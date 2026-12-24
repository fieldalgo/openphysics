# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""No JSON file of the repository writes a key twice in one object.

A JSON reader keeps the last of the two and says nothing, so what the first one held is lost without a word. It happens
when two branches add the same entry to a registry and both lines are kept."""
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]


def repeated_keys(text):
    """The keys that an object of the JSON ``text`` has more than once, in the order found."""
    found = []

    def pairs(items):
        keys = [key for key, _value in items]
        found.extend(dict.fromkeys(key for key in keys if keys.count(key) > 1) if len(set(keys)) < len(keys) else ())
        return dict(items)
    json.loads(text, object_pairs_hook=pairs)
    return found


def test_a_repeated_key_is_found_at_any_depth():
    assert repeated_keys('{"a": 1, "b": {"a": 2}, "c": [{"a": 3}]}') == []
    assert repeated_keys('{"a": 1, "b": [{"c": 1, "d": 2, "c": 1}], "a": 2}') == ["c", "a"]


def test_no_json_file_repeats_a_key():
    listed = subprocess.run(["git", "ls-files", "-z", "*.json"], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                            check=True)
    names = [name for name in listed.stdout.split("\0") if name]
    assert "packages/physmat/src/physmat/quantities.json" in names
    repeated = {name: keys for name in names if (ROOT / name).is_file()
                and (keys := repeated_keys((ROOT / name).read_text(encoding="utf-8")))}
    assert not repeated, f"keys written twice in one object (the first value is lost): {repeated}"
