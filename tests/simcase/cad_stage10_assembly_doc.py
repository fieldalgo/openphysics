# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A test helper: the assembly document cad_document_v16.md section 4.2.2 builds from a STEP listing's `tree`.

Studio builds this document in its own code. This helper writes the same document so that the worker's half of the
stage 10 cases can run without Studio: each product becomes a part definition whose imports read the product's
items at its first occurrence, unplaced; each occurrence that is not a root becomes an instance with its `source`,
the listing's placement (its translation in the document unit) and one `fixed` constraint. The cases it serves have
no root product's own solids and no solids outside every product, so it does not write the file-named part
definition of section 4.2.2. It is not a reference for Studio's builder: names are not cut to 80 characters and no
refusal before the build is given.
"""
import hashlib
import math


def rotation_matrix(placement):
    """The rotation of a version 13 placement `{"translation", "rotation": {"axis", "angle"}}` as a 3 x 3 matrix."""
    turn = (placement or {}).get("rotation")
    if not turn:
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    length = math.sqrt(sum(a * a for a in turn["axis"]))
    x, y, z = (a / length for a in turn["axis"])
    t = math.radians(turn["angle"])
    c, s = math.cos(t), math.sin(t)
    k = 1 - c
    return [[c + x * x * k, x * y * k - z * s, x * z * k + y * s],
            [y * x * k + z * s, c + y * y * k, y * z * k - x * s],
            [z * x * k - y * s, z * y * k + x * s, c + z * z * k]]


def build(name, text, listed, mm_per_unit=1.0):
    """The version 16 assembly document of the STEP file `name` (its `text`) from its listing `listed`."""
    tree = listed["tree"]
    units = {s.get("unit") for s in listed["solids"]}
    unit = units.pop() if len(units) == 1 and None not in units else "mm"
    data = text.encode()
    files = [{"id": "file1", "name": name, "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data), "text": text}]
    first = {}
    for o in tree["occurrences"]:
        first.setdefault(o["product"], o["occurrence"])
    parts, instances, constraints, n = [], [], [], 10
    for k, product in enumerate(tree["products"]):
        if k not in first:
            continue
        commands = []
        for item in product["items"]:
            commands.append({"op": "import", "id": f"import{n}", "file": "file1", "body": f"body{n + 1}", "item": item,
                             "occurrence": first[k], "unplaced": True})
            n += 2
        parts.append({"id": f"partdef{k + 1}", "name": product["name"] or f"Part {k + 1}", "next_id": n + 1, "files": [],
                      "workplanes": [], "commands": commands})
    for o in tree["occurrences"]:
        if o["root"]:
            continue
        instance = {"id": f"inst{n}", "name": o["name"], "part": f"partdef{o['product'] + 1}",
                    "source": {"file": "file1", "occurrence": o["occurrence"]}}
        if o["placement"]:
            placement = dict(o["placement"])
            if "translation" in placement:
                placement["translation"] = [x / mm_per_unit for x in placement["translation"]]
            instance["placement"] = placement
        instances.append(instance)
        constraints.append({"id": f"ac{n + 1}", "kind": "fixed", "instance": instance["id"]})
        n += 2
    return {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": name, "unit": unit, "next_id": n + 10,
            "files": files, "parts": parts, "instances": instances, "constraints": constraints, "materials": [],
            "bodies": [], "interfaces": [], "conditions": [], "studies": []}
