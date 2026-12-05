# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A provenance-only restamp of an ``openphysics.reference-values/1`` record (docs/stored-reference-values.md).

``restamp_record`` changes only the generator's hash, the record's failed_or_discarded texts and, when
``generator_fields`` gives them, other generator provenance (``product_commit``, ``clean``; the re-pin of
tools/repin_reference.py). It refuses, writing nothing, when:
- the stored values_sha256 or content_sha256 does not follow from the record's own inputs and values;
- a regeneration entry breaks the loader's field rules (mode restamp or rebaseline with a reason; hex
  hashes of 64 digits; non-empty date, tool_version, review and approval);
- the regeneration chain is broken by the loader's rules (a restamp entry whose hashes differ, an entry
  that does not join the one before it, or a last entry that does not end at the current content hash,
  as after a value change with the hashes rehashed);
- the reason, review, approval, tool_version or date text is empty.
When nothing changes it writes nothing and adds no entry. Otherwise it appends one restamp entry whose
previous and resulting content hashes are both the record's current, unchanged content hash.

Standard library and NumPy only: no reference tool is imported here.
"""
import hashlib
import json
import re
from pathlib import Path

import numpy as np


def _canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False,
                      ensure_ascii=False).encode("utf-8")


def _values_sha256(values):
    digest = hashlib.sha256()
    arrays = {v["name"]: (np.asarray(v["data"], dtype=v["dtype"]) if "data" in v else
                          (np.asarray(v["real"], dtype=float) + 1j * np.asarray(v["imag"], dtype=float))
                          .astype(v["dtype"])).reshape(v["shape"]) for v in values}
    for name, array in sorted(arrays.items()):
        array = np.asarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode("utf-8") + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def _check_entry(name, index, entry):
    """The loader's field rules for one regeneration entry."""
    where = f"{name}: regeneration[{index}]"
    if entry.get("mode") not in {"restamp", "rebaseline"} or not str(entry.get("reason", "")).strip():
        raise SystemExit(f"{where} needs a mode (restamp or rebaseline) and a reason; nothing restamped")
    for key in ("previous_content_sha256", "content_sha256"):
        if not isinstance(entry.get(key), str) or not re.fullmatch(r"[0-9a-f]{64}", entry[key]):
            raise SystemExit(f"{where}: {key} is not a 64-digit hex hash; nothing restamped")
    for key in ("date", "tool_version", "review", "approval"):
        if not isinstance(entry.get(key), str) or not entry[key].strip():
            raise SystemExit(f"{where}: an empty {key}; nothing restamped")


def _check_chain(name, entries, content_sha256):
    """The loader's chain rules: a restamp keeps its hash, entries join, and the last ends at the content."""
    previous = None
    for index, entry in enumerate(entries):
        _check_entry(name, index, entry)
        if entry["mode"] == "restamp" and entry["previous_content_sha256"] != entry["content_sha256"]:
            raise SystemExit(f"{name}: regeneration[{index}] is a restamp whose previous_content_sha256 differs from "
                             "its content_sha256; the chain is broken; nothing restamped")
        if previous is not None and entry["previous_content_sha256"] != previous:
            raise SystemExit(f"{name}: regeneration[{index}] does not join regeneration[{index - 1}]; the chain is "
                             "broken; nothing restamped")
        previous = entry["content_sha256"]
    if previous is not None and previous != content_sha256:
        raise SystemExit(f"{name}: content_sha256 {content_sha256} does not join the last regeneration entry "
                         f"({previous}); a restamp may not follow a value change; nothing restamped")


GENERATOR_FIELDS = {"product_commit", "clean"}


def restamp_record(path, *, generator_sha256, failed_or_discarded, reason, review, approval, tool_version, date,
                   generator_fields=None):
    """Restamp the record at ``path``; returns "restamped" or "nothing to restamp"."""
    path = Path(path)
    generator_fields = dict(generator_fields or {})
    if not set(generator_fields) <= GENERATOR_FIELDS:
        raise SystemExit(f"{path.name}: a restamp may change only the generator fields {sorted(GENERATOR_FIELDS)} "
                         f"besides its hash, not {sorted(set(generator_fields) - GENERATOR_FIELDS)}; nothing restamped")
    for name, text in (("reason", reason), ("review", review), ("approval", approval),
                       ("tool_version", tool_version), ("date", date)):
        if not isinstance(text, str) or not text.strip():
            raise SystemExit(f"{path.name}: a restamp needs a non-empty {name}; nothing restamped")
    record = json.loads(path.read_text(encoding="utf-8"))
    values_sha256 = _values_sha256(record["values"])
    content_sha256 = hashlib.sha256(_canonical({"inputs": record["inputs"],
                                                "values_sha256": values_sha256})).hexdigest()
    if (values_sha256, content_sha256) != (record["values_sha256"], record["content_sha256"]):
        raise SystemExit(f"{path.name}: the stored hashes do not follow from its inputs and values; "
                         "nothing restamped")
    _check_chain(path.name, record["regeneration"], content_sha256)
    if (record["generator"]["sha256"] == generator_sha256
            and record["failed_or_discarded"] == list(failed_or_discarded)
            and all(record["generator"][k] == v for k, v in generator_fields.items())):
        print(f"{path.name}: nothing to restamp (generator hash and texts already current); no entry added")
        return "nothing to restamp"
    changes = [f"generator sha256 {record['generator']['sha256']} -> {generator_sha256}"]
    changes += [f"generator {k} {json.dumps(record['generator'][k])} -> {json.dumps(v)}"
                for k, v in sorted(generator_fields.items()) if record["generator"][k] != v]
    record["generator"]["sha256"] = generator_sha256
    record["generator"].update(generator_fields)
    record["failed_or_discarded"] = list(failed_or_discarded)
    record["regeneration"].append({
        "date": date, "mode": "restamp", "reason": f"{reason} ({'; '.join(changes)})",
        "previous_content_sha256": content_sha256, "content_sha256": content_sha256,
        "tool_version": tool_version, "review": review, "approval": approval})
    path.write_text(json.dumps(record, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"restamped {path.name}: values_sha256 {values_sha256} and content_sha256 {content_sha256}, each "
          "recomputed from the stored inputs and values, equal to the stored ones and joining the last "
          "regeneration entry")
    return "restamped"
