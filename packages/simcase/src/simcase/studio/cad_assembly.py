# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Assembly documents on the server (cad_document_v13.md sections 1, 7, 9 and 10).

An assembly (``"kind": "assembly"``) places instances of embedded part definitions. The server counts its
limits from the document before any replay, gives every instance body its effective body entry (a part
definition's default, ``<part definition>:<body>``, overridden field by field by the instance's own,
``<instance>:<body>``), and writes ``instances`` into its records. Every body and face of an assembly is
named with its instance, ``<instance>:<body>`` and ``<instance>:<face reference>``.
"""
#: section 9: instances, part definitions and bodies over all instances
INSTANCE_LIMIT, PART_LIMIT, BODY_LIMIT = 64, 32, 256
#: version 6 section 4 (and 10, 11): a body entry's fields in the writers' order after ``body``
BODY_FIELDS = ("material", "heat_source_density", "mesh_size")
SEPARATOR = ":"


def is_assembly(doc):
    return isinstance(doc, dict) and doc.get("kind") == "assembly"


def _refused(code, message, path=None, **params):
    return dict(ok=False, code=code, refused=message, **({"path": path} if path else {}), params=params)


def part_bodies(part):
    """The number of bodies a part definition makes (section 9): its ``new`` features, imports, enclosures and
    cavities (cad_document_v16.md section 6), less the bodies its booleans consume."""
    made = consumed = 0
    for c in part.get("commands", []):
        if not isinstance(c, dict):
            continue
        if c.get("op") in ("import", "enclosure", "cavity") or c.get("operation") == "new":
            made += 1
        elif c.get("op") == "boolean":
            consumed += len(c.get("tools", []))
    return made - consumed


def limit_refusal(doc):
    """``CAD_ASSEMBLY_LIMIT`` (section 9), counted from the document in the order instances, part definitions,
    bodies, or None. The bodies are those of every instance's part definition. Not called on the run or
    estimate paths: there the readers decide, right after the grammar (section 11's order), and the server
    passes their refusal on; this is the same rule for comparison in tests."""
    if not is_assembly(doc):
        return None
    instances, parts = doc.get("instances", []), doc.get("parts", [])
    if not 1 <= len(instances) <= INSTANCE_LIMIT:
        return _refused("CAD_ASSEMBLY_LIMIT", f"An assembly has 1 to {INSTANCE_LIMIT} instances.", "/instances",
                        reason="instances", count=len(instances), limit=INSTANCE_LIMIT)
    if len(parts) > PART_LIMIT:
        return _refused("CAD_ASSEMBLY_LIMIT", f"An assembly has at most {PART_LIMIT} part definitions.", "/parts",
                        reason="parts", count=len(parts), limit=PART_LIMIT)
    per_part = {p.get("id"): part_bodies(p) for p in parts}
    bodies = sum(per_part.get(i.get("part"), 0) for i in instances)
    if bodies > BODY_LIMIT:
        return _refused("CAD_ASSEMBLY_LIMIT", f"An assembly has at most {BODY_LIMIT} bodies over all instances.",
                        "/instances", reason="bodies", count=bodies, limit=BODY_LIMIT)
    return None


def qualify(instance, name):
    """``<instance>:<name>``: a body ID or face reference of an instance (section 2)."""
    return f"{instance}{SEPARATOR}{name}"


def split(name):
    """``(prefix, name)`` of a qualified ID or reference, split at its first ``:``; ``(None, name)`` unqualified."""
    if not isinstance(name, str) or SEPARATOR not in name:
        return None, name
    prefix, rest = name.split(SEPARATOR, 1)
    return prefix, rest


def effective_bodies(doc):
    """The body entries of an assembly as each instance body has them (section 7): for every instance body
    named by a part-level entry ``<part definition>:<body>`` or an instance entry ``<instance>:<body>``, one
    entry ``{"body": "<instance>:<body>", ...}`` whose fields start from the part's entry and take the
    instance's field by field; in instance order, then in the order the entries are written. A part
    document's body entries are returned as they are."""
    entries = doc.get("bodies", []) if isinstance(doc, dict) else []
    if not is_assembly(doc):
        return entries
    instances = {i["id"]: i for i in doc.get("instances", [])}
    defaults, overrides = {}, {}
    for entry in entries:
        prefix, body = split(entry.get("body"))
        target = overrides if prefix in instances else defaults
        target[(prefix, body)] = {k: entry[k] for k in BODY_FIELDS if k in entry}
    out = []
    for inst in doc.get("instances", []):
        bodies = [b for (p, b) in defaults if p == inst["part"]]
        bodies += [b for (p, b) in overrides if p == inst["id"] and b not in bodies]
        for body in bodies:
            fields = dict(defaults.get((inst["part"], body), {}))
            fields.update(overrides.get((inst["id"], body), {}))
            out.append(dict(body=qualify(inst["id"], body), **{k: fields[k] for k in BODY_FIELDS if k in fields}))
    return out


def record_instances(doc):
    """``instances`` of a record (section 10): per instance in order ``{"instance", "part", "placement"?}``,
    the placement exactly as stored and absent for the identity; None for a part document, whose records
    have no ``instances``."""
    if not is_assembly(doc):
        return None
    out = []
    for inst in doc.get("instances", []):
        entry = {"instance": inst["id"], "part": inst["part"]}
        if "placement" in inst:
            entry["placement"] = inst["placement"]
        out.append(entry)
    return out


def accepted_bodies(solid):
    """The record's ``accepted_bodies`` from a replay's reply (cad_document_v16.md section 4.9): ``{"body", "tests"}``
    for each body the replay accepted (its ``accepted``), named as the reply names it (the qualified
    ``<instance>:<body>`` in an assembly, one per instance), in the reply's order; empty when none was."""
    bodies = (solid or {}).get("bodies") or []
    return [{"body": b["id"], "tests": b["accepted"]} for b in bodies if b.get("accepted")]


def with_accepted(record, accepted):
    """``record`` with ``accepted_bodies`` as its last key when ``accepted`` lists a body (section 4.9: every
    record of a run in which a body was accepted says so), else unchanged."""
    if not accepted:
        return record
    out = {k: v for k, v in record.items() if k != "accepted_bodies"}
    out["accepted_bodies"] = accepted
    return out


def with_instances(record):
    """``record`` with ``instances`` right after ``document`` when its document is an assembly (section 10;
    the same for every record kind, the sweep's included), else unchanged."""
    instances = record_instances(record.get("document"))
    if instances is None:
        return record
    out = {}
    for key, value in record.items():
        out[key] = value
        if key == "document":
            out["instances"] = instances
    return out
