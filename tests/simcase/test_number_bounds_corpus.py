# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""No document of the repository is at one of the reader's number bounds.

The reader refuses numbers it cannot hold, each by name and E-DOMAIN: a literal far outside a double or
the pm grid (physmat.units.exact_number, a power of ten beyond +-1000), a number text longer than the
JSON reader takes, a literal of more than 4,300 digits on a side of its point, a value or range end
beyond the largest double (a Python int or Fraction included), and expressions whose exact arithmetic
passes MAX_EXACT_BITS or MAX_EXACT_WORK. Each bound was added on the claim that it refuses nothing a
document reads today. This reads every JSON document of the checkout that has a geometry block, and
the installed package's Studio documents, and checks that none is refused, or noted, in a bound's words:
a later bound, or a document added near one, fails here at pull request time.
"""
import json
from fractions import Fraction
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, parse_geometry
from simcase.geometry_document import GeometryError

ROOT = Path(__file__).resolve().parents[2]
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"
SKIP = {".git", "node_modules", "target", "build", "dist"}

#: the words of the number bounds (physmat.units, simcase.reader, resolve, geometry_document)
BOUND_WORDS = ("far outside the pm grid", "far outside the range of a double", "beyond the largest double",
               "characters is longer than the", "are read on each side", "bits in its numerator or denominator",
               "more exact arithmetic than this reader")


def documents() -> list[Path]:
    paths = [p for p in ROOT.rglob("*.json") if not SKIP & set(p.relative_to(ROOT).parts)]
    paths += sorted(STATIC.rglob("*.json"))
    out = []
    for path in sorted(set(paths)):
        try:
            tree = json.loads(path.read_text(encoding="utf-8-sig"))
        except (ValueError, UnicodeDecodeError):
            continue
        if isinstance(tree, dict) and "geometry" in tree:
            out.append(path)
    return out


def words_of(tree) -> list[str]:
    """Every refusal and note the two readers give the document."""
    found = []
    try:
        found += [d.message for d in Document.from_dict(tree).diagnostics]
    except DocumentError as exc:
        found += [d.message for d in exc.diagnostics] + [str(exc)]
    try:
        model = parse_geometry(tree)
        found += [d.message for d in model.diagnostics]
    except GeometryError as exc:
        found.append(str(exc))
    return found


def test_the_corpus_is_the_repository_s_documents():
    paths = documents()
    names = {p.name for p in paths}
    # examples, Studio's own documents and the units-batch fixtures are all read
    assert {"thermal_slab.json", "model3d-layer-stack-3d.json"} <= names
    assert any("fixtures" in p.parts for p in paths)
    assert len(paths) >= 150


@pytest.mark.parametrize("path", documents(), ids=lambda p: str(p.relative_to(ROOT) if ROOT in p.parents else p.name))
def test_no_document_of_the_repository_is_at_a_number_bound(path):
    tree = json.loads(path.read_text(encoding="utf-8-sig"))
    hits = [m for m in words_of(tree) if any(w in m for w in BOUND_WORDS)]
    assert hits == [], hits


def test_the_bound_words_are_the_ones_the_reader_gives():
    """Each phrase above is what one bound says, so the corpus check cannot pass by a change of words."""
    card = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    domain = card["geometry"]["components"]["stack3d"]["domain"]

    def said(edit) -> str:
        tree = json.loads(json.dumps(card))
        edit(tree, tree["geometry"]["components"]["stack3d"]["domain"])
        return " ".join(words_of(tree))

    assert domain["xmax"] == 200
    cases = {
        "far outside the pm grid": lambda t, d: d.__setitem__("xmax", "1e999999999"),
        "far outside the range of a double": lambda t, d: t["geometry"]["parameters"].__setitem__(
            "r", {"kind": "ratio", "value": "1e999999999"}),
        "beyond the largest double": lambda t, d: t["geometry"]["parameters"].__setitem__(
            "r", {"kind": "ratio", "value": Fraction(10 ** 400)}),
        "are read on each side": lambda t, d: d.__setitem__("xmax", "0." + "1" * 4301),
        "bits in its numerator or denominator": lambda t, d: d.__setitem__("xmax", " * ".join(["1e1000"] * 10)),
        "more exact arithmetic than this reader": lambda t, d: t["geometry"]["parameters"].__setitem__(
            "r", {"kind": "ratio", "value": " * ".join(["1.0000001"] * 20000)}),
    }
    for words, edit in cases.items():
        assert words in said(edit), words
    # the JSON reader's text bound is met in a request's text, not in a Python tree
    from simcase import reader
    _, found = reader.parse('{"a": ' + "1" * 1001 + "}")
    assert any("characters is longer than the" in d.message for d in found)


def test_a_python_fraction_beyond_a_double_in_a_component_field_is_refused_at_its_path():
    card = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    card["geometry"]["components"]["stack3d"]["domain"]["xmax"] = Fraction(10 ** 400)
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(card)
    found = [(d.code, d.path) for d in caught.value.diagnostics if d.severity == "error"]
    assert found == [("E-DOMAIN", "geometry.components.stack3d.domain.xmax")]
    assert "beyond the largest double" in str(caught.value)
