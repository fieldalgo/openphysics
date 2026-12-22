# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Broken STEP and IGES files end in the recorded import or in a refusal with a name, the same on every system.

Each case damages one of four small files by a seeded rule (cad_broken_files.py): cut, missing, doubled, reordered
and rewired entities and cards, wrong types, numbers, flags, units, line ends and characters. The answers in
cad_broken_files.json were recorded on Linux; ``python tests/simcase/test_studio_cad_broken_files.py`` writes them
again, for a change that is meant to change them.
"""
import hashlib
import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_broken_files as broken
import cad_iges_cards

RECORD = HERE / "cad_broken_files.json"
SEEDS = (0, 1)


def bases():
    def step(name):
        return "step", (HERE / "data" / "cad_step" / name).read_text(encoding="utf-8")
    return {"box_inch.step": step("box_inch.step"), "assembly_pair.step": step("assembly_pair.step"),
            "box.igs": ("iges", cad_iges_cards.box(units="in")[0]), "assembly.igs": ("iges", cad_iges_cards.assembly()[0])}


def cases(name):
    """(kind, seed, text) of every case of one file, the file itself first"""
    fmt, text = bases()[name]
    yield "as written", 0, text
    for kind in broken.KINDS[fmt]:
        for seed in SEEDS:
            yield kind, seed, broken.mutate(text, fmt, kind, seed)


def run(name):
    return {f"{kind} {seed}": dict(sha256=hashlib.sha256(text.encode()).hexdigest()[:16], **broken.answers(text))
            for kind, seed, text in cases(name)}


def close(a, b):
    if isinstance(a, float) and isinstance(b, float):
        return a == pytest.approx(b, rel=1e-9)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k]) for k in a)
    return a == b


@pytest.mark.parametrize("name", ["box_inch.step", "assembly_pair.step", "box.igs", "assembly.igs"])
def test_every_broken_file_imports_as_recorded_or_is_refused_by_name(name, monkeypatch):
    pytest.importorskip("fastapi")
    import cad_worker
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    got = json.loads(json.dumps(run(name)))
    for case, answer in got.items():
        for refusal in (answer["listed"], answer.get("imported")):
            if isinstance(refusal, list) and refusal and isinstance(refusal[0], str):
                assert refusal[0] == "CAD_IMPORT" and refusal[1], (name, case, refusal)
    want = json.loads(RECORD.read_text(encoding="utf-8"))[name]
    assert got.keys() == want.keys()
    assert {k: (got[k], want[k]) for k in want if not close(got[k], want[k])} == {}


if __name__ == "__main__":
    import os
    os.environ["OPENPHYSICS_CAD_CACHE"] = ""
    record = {name: run(name) for name in bases()}
    body = ",\n".join(json.dumps(name) + ": {\n" + ",\n".join(f" {json.dumps(k)}: {json.dumps(v)}" for k, v in rows.items())
                      + "\n}" for name, rows in record.items())
    RECORD.write_text("{\n" + body + "\n}\n", encoding="utf-8", newline="\n")
