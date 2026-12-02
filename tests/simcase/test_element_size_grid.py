# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An element size beyond the picometre grid is a coded refusal at its own path.

``physmat.units.convert`` takes any finite positive length, ``physmat.units.length_to_pm`` gives
no picometre count beyond the signed 64 bit grid (about 9.2e6 m). The geometry reader's
``element_size`` asked the first and used the second unchecked, so ``"1e300 um"`` on
``mesh.element_size``, a mesh control, a feature or the background raised a bare ``TypeError``,
and Studio's 3D routes answered 500. It is ``E-DOMAIN`` here, in physmat's words with a long
input cut to its first 40 characters.

Two groups pass before the change by design and are kept as pins of what did not move: the edge
largest count on the grid (the first half of ``test_the_edge_of_the_grid``) and the refusals these
positions already gave (``test_the_refusals_these_positions_already_gave``), and that the document reader still reads a
3D document whose mesh size is beyond the grid (``test_the_document_reader_still_reads_...``):
the mesh readers refuse it, which is a choice this file makes visible.
"""
import json
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, geometry_document
from simcase.geometry_document import GeometryError
from physmat import units

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
COMPONENT = "geometry.components.stack3d"
BEYOND = ["1e300 um", "9.3e6 m", "9223372036854775808 pm", "1e19 pm"]


def card() -> dict:
    return json.loads(CARD.read_text(encoding="utf-8"))


def _mesh(doc, value):
    doc["mesh"]["element_size"] = value


def _control(doc, value):
    doc["mesh"]["controls"] = [{"select": "via", "element_size": value}]


def _feature(doc, value):
    doc["geometry"]["components"]["stack3d"]["features"][1]["element_size"] = value


def _background(doc, value):
    doc["geometry"]["components"]["stack3d"]["background"]["element_size"] = value


POSITIONS = {"mesh.element_size": _mesh, "mesh.controls[0].element_size": _control,
             f"{COMPONENT}.features[1].element_size": _feature, f"{COMPONENT}.background.element_size": _background}
#: the positions the document reader itself reads; the two under ``mesh`` are read by the mesh readers
IN_GEOMETRY = [path for path in POSITIONS if path.startswith("geometry.")]


def edited(path, value) -> dict:
    doc = card()
    POSITIONS[path](doc, value)
    return doc


def words(value: str) -> str:
    """physmat's own words about a length beyond the grid, the input as this reader shows it."""
    said = units.length_to_pm(value).error.message
    assert said.startswith(f'"{value}" is outside the int64 picometre grid')
    if len(value) <= 40:
        return said
    return f'"{value[:40]}"… ({len(value)} characters)' + said[len(value) + 2:]


def test_the_words_come_from_physmat():
    assert words("1e300 um") == '"1e300 um" is outside the int64 picometre grid (about +-9.2e6 m).'


@pytest.mark.parametrize("value", BEYOND)
@pytest.mark.parametrize("path", POSITIONS)
def test_an_element_size_beyond_the_grid_is_refused_at_its_path(path, value):
    with pytest.raises(GeometryError) as caught:
        simcase.estimate_mesh3d(edited(path, value))
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", path)
    assert str(caught.value) == f"{path}: {words(value)}"


@pytest.mark.parametrize("value", BEYOND)
@pytest.mark.parametrize("path", IN_GEOMETRY)
def test_the_document_reader_refuses_it_on_a_feature_and_on_the_background(path, value):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(edited(path, value))
    first = [d for d in caught.value.diagnostics if d.severity == "error"][0]
    assert (first.code, first.path) == ("E-DOMAIN", path)
    assert words(value) in first.message


def test_a_long_input_is_not_echoed():
    value = "1." + "0" * 4000 + "e300 um"
    assert len(value) == 4009 and units.convert(value, "element_size").error is None
    for path in POSITIONS:
        with pytest.raises(GeometryError) as caught:
            simcase.estimate_mesh3d(edited(path, value))
        said = str(caught.value)
        assert caught.value.code == "E-DOMAIN" and caught.value.path == path
        assert said == f'{path}: "{value[:40]}"… (4009 characters) is outside the int64 picometre grid (about +-9.2e6 m).'
        assert len(said) < 200 and "\\" not in said and "'" not in said


OVER_THE_DIGIT_BOUND = ["1." + "0" * 5000 + "e300 um", "1." + "0" * 5000 + "e-170 m"]


@pytest.mark.parametrize("value", OVER_THE_DIGIT_BOUND, ids=["beyond the grid", "below the grid"])
def test_a_size_with_more_digits_than_a_number_text_takes_is_refused_for_its_digits(value):
    """A text of more than 4,300 digits on one side of its point is not converted: the refusal is
    the digit bound's, whatever the value would have been."""
    assert units.convert(value, "element_size").error.code == "E-DOMAIN"
    for path in POSITIONS:
        with pytest.raises(GeometryError) as caught:
            simcase.estimate_mesh3d(edited(path, value))
        assert (caught.value.code, caught.value.path) == ("E-DOMAIN", path)
        assert str(caught.value) == (f"{path}: a number with 5,000 digits after its point; at most 4,300 are read on "
                                     "each side")


def sized_text(length: int) -> str:
    """A size beyond the grid whose text has exactly ``length`` characters."""
    text = "1." + "0" * (length - len("1.e300 um")) + "e300 um"
    assert len(text) == length
    return text


def test_an_input_of_forty_characters_is_shown_whole_and_one_of_forty_one_is_cut():
    whole, cut = sized_text(40), sized_text(41)
    with pytest.raises(GeometryError) as caught:
        simcase.estimate_mesh3d(edited("mesh.element_size", whole))
    assert str(caught.value) == f'mesh.element_size: "{whole}" is outside the int64 picometre grid (about +-9.2e6 m).'
    with pytest.raises(GeometryError) as caught:
        simcase.estimate_mesh3d(edited("mesh.element_size", cut))
    assert str(caught.value) == (f'mesh.element_size: "{cut[:40]}"… (41 characters) is outside the int64 picometre grid '
                                 "(about +-9.2e6 m).")


def test_the_edge_of_the_grid():
    """The largest count on the grid is an element size, as it was; the next one, which raised,
    is refused."""
    reader = geometry_document._Reader(card())
    assert reader.element_size("9223372036854775807 pm", "mesh.element_size") == 2 ** 63 - 1
    with pytest.raises(GeometryError) as caught:
        reader.element_size("9223372036854775808 pm", "mesh.element_size")
    assert caught.value.code == "E-DOMAIN"


ALREADY = [("1e999999999 um", "E-DOMAIN", '"1e999999999 um" is far outside the range of a double; no value can be stored.'),
           ("1e-300 um", "E-DOMAIN",
            '"1e-300 um" is below 1e-300 in magnitude after conversion, where a double is subnormal or 0.'),
           ("-0 um", "E-DOMAIN", '"-0 um" is 0 m; element_size must be > 0 m.'),
           (1e300, "E-UNIT-MISSING", "1e+300 has no unit. element_size takes pm nm Angstrom um mm cm m km in mil "
                                     "(canonical m). Write the unit with the number, as on a datasheet.")]


@pytest.mark.parametrize("value, code, said", ALREADY, ids=[str(row[0]) for row in ALREADY])
@pytest.mark.parametrize("path", POSITIONS)
def test_the_refusals_these_positions_already_gave(path, value, code, said):
    """Unchanged: code, path and words of what was refused before."""
    with pytest.raises(GeometryError) as caught:
        simcase.estimate_mesh3d(edited(path, value))
    assert (caught.value.code, caught.value.path, str(caught.value)) == (code, path, f"{path}: {said}")


@pytest.mark.parametrize("path", ["mesh.element_size", "mesh.controls[0].element_size"])
def test_the_document_reader_still_reads_a_3d_document_whose_mesh_size_is_beyond_the_grid(path):
    """Unchanged, and a choice: ``Document.from_dict`` does not put a 3D mesh size on the grid;
    the mesh readers do, and they refuse it (the tests above)."""
    assert Document.from_dict(edited(path, "1e300 um")).canonical_json()


# ---------------------------------------------------------------------------- Studio's 3D routes

ROUTES = {"check": {}, "display": {}, "section": {"axis": "z", "at": 550}, "mesh/estimate": {}, "mesh": {}, "run": {}}
#: the routes that answered 500: all six for a size in the geometry block, the four that read the
#: mesh block for a size under ``mesh``
ANSWERED_500 = [(path, route) for path in POSITIONS for route in ROUTES
                if path in IN_GEOMETRY or route not in ("display", "section")]
#: a refusal each position already gave; the new one is answered in the same form
NEIGHBOUR = "1e999999999 um"


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    yield TestClient(app, raise_server_exceptions=False)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()


def _swap(node, old, new):
    if isinstance(node, str):
        return node.replace(old, new)
    if isinstance(node, dict):
        return {key: _swap(value, old, new) for key, value in node.items()}
    if isinstance(node, list):
        return [_swap(value, old, new) for value in node]
    return node


@pytest.mark.parametrize("path, route", ANSWERED_500, ids=[f"{r} {p.rpartition('.')[0][-14:]}" for p, r in ANSWERED_500])
def test_a_route_that_answered_500_answers_the_refusal(client, path, route):
    """Status and body are those of the refusal the position already gave for another value,
    with this value's words: the code and the path wherever that answer carries them."""
    def post(value):
        return client.post(f"/api/model3d/{route}", json={"doc": edited(path, value), **ROUTES[route]})
    known = post(NEIGHBOUR)
    assert known.status_code == (400 if route in ("mesh", "run") else 200)
    assert words_of_neighbour() in json.dumps(known.json(), ensure_ascii=False).replace('\\"', '"')
    for value in BEYOND:
        reply = post(value)
        assert reply.status_code == known.status_code, reply.text
        said, same = f"{path}: {words(value)}", _swap(known.json(), words_of_neighbour(), words(value))
        if path in IN_GEOMETRY and route == "run":
            # the document reader refuses first; its diagnostic of a geometry refusal opens with the path
            assert reply.json()["code"] == "E-DOMAIN" and reply.json()["detail"].endswith(f"{said} (E-DOMAIN)")
        elif path in IN_GEOMETRY:
            assert reply.json() == same
        elif route == "run":                    # read by the document reader, refused by the mesh reader
            assert reply.json() == {"detail": said, "code": "E-DOMAIN"}
        elif route == "check":
            assert reply.json() == {**same, "run": {"ok": True}} and reply.json()["mesh"]["path"] == path
        else:
            assert reply.json() == same
        assert said in json.dumps(reply.json(), ensure_ascii=False).replace('\\"', '"')


def words_of_neighbour() -> str:
    return f'"{NEIGHBOUR}" is far outside the range of a double; no value can be stored.'


def test_the_neighbour_refusal_is_what_the_routes_are_compared_with(client):
    reply = client.post("/api/model3d/mesh/estimate", json={"doc": edited("mesh.element_size", NEIGHBOUR)})
    assert reply.json() == {"ok": False, "refused": f"mesh.element_size: {words_of_neighbour()}", "code": "E-DOMAIN"}


# ---------------------------------------------------------------------------- a control size below the grid

BELOW = ["0.4 pm", "0.5 pm", "1e-13 m", "1e-7 nm", "1e-290 m", "1." + "0" * 4000 + "e-170 m"]


@pytest.mark.parametrize("value", BELOW, ids=[value[:12] for value in BELOW])
def test_a_control_size_that_rounds_to_no_picometre_is_refused_as_the_other_sizes_are(value):
    """A size of at most half a picometre has the count 0 (0.5 pm rounds to the even count).
    ``mesh.element_size``, a feature's size and the background's were refused for it; a control's
    divided by it."""
    said = {}
    for path in POSITIONS:
        with pytest.raises(GeometryError) as caught:
            simcase.estimate_mesh3d(edited(path, value))
        assert (caught.value.code, caught.value.path) == ("E-DOMAIN", path)
        said[path] = str(caught.value)
    assert said == {path: f"{path}: must be positive" for path in POSITIONS}


def test_the_smallest_control_size_on_the_grid_is_still_taken():
    """Unchanged: one picometre is a size; what the estimate then says of it is the estimate's."""
    with pytest.raises(GeometryError) as caught:
        simcase.estimate_mesh3d(edited("mesh.controls[0].element_size", "1 pm"))
    assert caught.value.code == "E-MESH-ESTIMATE"


@pytest.mark.parametrize("route", ["check", "mesh/estimate", "mesh", "run"])
def test_a_route_answers_the_refusal_of_a_control_size_below_the_grid(client, route):
    path = "mesh.controls[0].element_size"
    def post(value):
        return client.post(f"/api/model3d/{route}", json={"doc": edited(path, value)})
    beyond = post("1e300 um")                                  # the same position, refused since the first commit
    for value in BELOW[:3]:
        reply = post(value)
        assert reply.status_code == beyond.status_code == (400 if route in ("mesh", "run") else 200)
        assert reply.json() == _swap(beyond.json(), words("1e300 um"), "must be positive")
