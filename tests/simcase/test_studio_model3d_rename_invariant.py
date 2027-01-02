# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A feature renamed in the 3D builder (``editField`` on ``features[i].name``, workspace-model3d.mjs) keeps what
every name of the document means: each key or string of a physics entry that names faces or cells of the evaluated
geometry names the same ones after the rename (read with its new name), every other key or string (a setting, the
name of a physics item, a material) stays as written, and a document Run took before it still takes. Renaming A to v
and then to a new name gives the document that renaming A to the new name gives.

The five shipped examples are layer stacks whose layer materials are region names (``silicon``, ``steel``,
``copper``, ``air``, ``foam``): renaming the stack to one of them and on again moved a heat source onto the whole
stack, or left a region key that no longer reads, before renames kept a plain name that is also a region. The page
runs in node; the names are read with the engine's own readers on ``simcase.display_complex3d``: a region string as
the contract orders it (a named selection, a region name, a feature id) and a boundary string by
``geometry_engine3d._resolve_boundary``.
"""
import copy
import json
import shutil
import subprocess
from pathlib import Path

import pytest

import simcase
from simcase.geometry_document import GeometryError
from simcase.geometry_engine3d import _feature_by_id, _named, _regions, _resolve_boundary, _resolve_region

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from simcase.studio import heat3d_runs  # noqa: E402
from simcase.studio.model3d_api import complex_of  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
STATIC = Path(simcase.__file__).parent / "studio" / "static"
EXAMPLES = ["thermal_chip_stack3d", "explicit_bar_impact", "thermoelectric_contact_cooling", "perforated_tube_3d",
            "porous_impedance_tube"]
NEW = "renamed_x"
WORDS = ["gap", "ground", "current", "mass", "force", "gas"]     # names that are also keywords of some physics
RUNNER = """
const M=await import(process.argv[1]);let text='';for await(const c of process.stdin)text+=c;
const out=JSON.parse(text).map(([doc,i,to])=>{const r=M.editField(doc,{key:`features[${i}].name`,kind:'name'},to);return r.doc??null;});
process.stdout.write(JSON.stringify(out));
"""


def rename_all(requests):
    node = shutil.which("node")
    assert node, "node is required: the page's module renames the feature"
    done = subprocess.run([node, "--input-type=module", "-e", RUNNER, (STATIC / "workspace-model3d.mjs").as_uri()],
                          input=json.dumps(requests), capture_output=True, text=True, encoding="utf-8", timeout=120)
    assert done.returncode == 0, done.stdout + done.stderr
    return json.loads(done.stdout)


def component_name(doc):
    return next(n for n, c in doc["geometry"]["components"].items() if c.get("dimension") == "3d")


class Reading:
    """What a string names on a document's geometry: (cells as a region, faces as a boundary), None for nothing."""

    def __init__(self, doc):
        _model, self.comp, self.cx = complex_of(copy.deepcopy(doc), component_name(doc))

    def cells(self, ids):
        return frozenset((self.cx.cells[i].fine, self.cx.cells[i].slab) for i in ids) or None

    def region(self, name):
        cx, comp = self.cx, self.comp
        try:
            inner = _named(comp, name, "region", "test", ())
            if inner is not None:
                return self.cells(_resolve_region(cx, comp, inner, "test", (name,)))
            if name in _regions(cx, comp):
                return self.cells(c.index for c in cx.cells if c.region == name)
            i, feature = _feature_by_id(comp, name)
            return None if feature is None else self.cells(c.index for c in cx.cells if c.feature_index == i)
        except GeometryError:
            return None

    def boundary(self, name):
        try:
            faces = _resolve_boundary(self.cx, self.comp, name, "test", ())
        except GeometryError:
            return None
        return frozenset((f.axis, f.coord, frozenset(p for loop in f.loops for p in loop))
                         for f in (self.cx.faces[i] for i in faces)) or None

    def __call__(self, name):
        return self.region(name), self.boundary(name)


def strings(x, at=()):
    """(position, string) of every key and string value under x; a key's position is its index in its map."""
    if isinstance(x, dict):
        for i, (k, v) in enumerate(x.items()):
            yield at + (("key", i),), k
            yield from strings(v, at + (("in", i),))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from strings(v, at + (("item", i),))
    elif isinstance(x, str):
        yield at, x


def accepted(doc):
    try:
        heat3d_runs.read_document(copy.deepcopy(doc))
        return True
    except heat3d_runs.Refused:
        return False


def broken(before, after, read_before, read_after):
    """The positions of after's physics that do not mean what they meant in before."""
    was, now = dict(strings(before["physics"])), dict(strings(after["physics"]))
    if was.keys() != now.keys():
        return ["the physics entries changed shape"]
    out = []
    for at, name in was.items():
        meant = read_before(name)
        if meant == (None, None):
            if now[at] != name:
                out.append(f"{name!r} (not a name of the geometry) became {now[at]!r}")
            continue
        reads = read_after(now[at])
        if any(m is not None and r != m for m, r in zip(meant, reads)):
            out.append(f"{name!r} became {now[at]!r}, which names other faces or cells")
    return out


@pytest.mark.parametrize("example", EXAMPLES)
def test_a_renamed_stack_keeps_what_each_name_means(example):
    doc = json.loads((ROOT / "examples" / "simcase" / f"{example}.json").read_text(encoding="utf-8"))
    features = doc["geometry"]["components"][component_name(doc)]["features"]
    read = Reading(doc)
    takes = [n for n in dict.fromkeys([*read.cx.region_names(), *doc["materials"], *WORDS]) if n != "background"]
    firsts = [[doc, i, to] for i in range(len(features)) for to in [NEW, *takes] if to != features[i]["name"]]
    once = rename_all(firsts)
    seconds = [[d, i, NEW] for (_doc, i, to), d in zip(firsts, once) if d is not None and to != NEW]
    twice = rename_all(seconds)
    direct = {i: d for (_doc, i, to), d in zip(firsts, once) if to == NEW}
    runs = accepted(doc)
    name = lambda d, i: d["geometry"]["components"][component_name(d)]["features"][i]["name"]  # noqa: E731
    cases = [(f"{features[i]['name']} -> {to}", d) for (_doc, i, to), d in zip(firsts, once)]
    cases += [(f"{features[i]['name']} -> {name(mid, i)} -> {NEW}", d) for (mid, i, _to), d in zip(seconds, twice)]
    problems = []
    for label, d in cases:
        if d is None:
            continue
        problems += [f"{label}: {p}" for p in broken(doc, d, read, Reading(d))]
        if runs and not accepted(d):
            problems.append(f"{label}: Run refuses the renamed document")
    for (mid, i, _to), d in zip(seconds, twice):
        if d is not None and d != direct[i]:
            problems.append(f"{features[i]['name']} -> {name(mid, i)} -> {NEW} is another document than "
                            f"{features[i]['name']} -> {NEW}")
    assert not problems, "\n".join(problems)
