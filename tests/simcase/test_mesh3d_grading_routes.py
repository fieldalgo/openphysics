# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A ``mesh.controls`` distance grading is honoured or refused by name on every route, at four entry points.

A ``3d`` component is meshed by one of four routes: ``meshine.extrude`` (a lone ``layers`` feature),
meshloom (boxes, slab layers and extrudes), meshloom's builder shapes (a cylinder or sphere a
builder takes) and the general curved route. Only the meshloom route takes a distance grading.

The entry points run here are the library's: ``estimate_mesh3d``, ``build_mesh3d``,
``build_thermal3d_mesh`` and ``simcase.run``. Studio's routes (its estimate, its mesh check and its
mesh job) are not run here; ``tests/simcase/test_studio_model3d_grading.py`` runs a graded document
through them.

Pre-registered (decided 2026-11-29; the extrude route ignored a grading, which had been refused
before the grading was implemented):

- R1: for each route and each of these entry points (``estimate_mesh3d``, ``build_mesh3d``,
  ``build_thermal3d_mesh``, ``simcase.run``) a grading is either honoured (the mesh, or the
  estimate, differs from the ungraded document's) or refused with the route's exact words, code and
  path; it is never ignored. The extrude route's words: "mesh.controls[i]: a distance grading
  (near, far, refinement_distance) is not taken for a 3d component that holds only a layers
  feature; set mesh.element_size or the layers feature's element_size, or add a feature"
  (``E-CONTRACT``). (First accepted as "...holds one layers feature (the extrude route); add a
  feature, or use element_size": the hint named a control the route ignores and the words named
  the route's internal name; both were changed by decisions of 2026-11-29.)
- A grading on a name that does not exist is refused on every route: in the selector's sentence on
  the meshloom route, under the control's own index ("mesh.controls[i]: select ..."), and by the
  route's own refusal where the route takes no grading at all.

- W0 (decided 2026-11-29; the route read no ``mesh.controls`` entry at all): a 3d component that
  holds only a layers feature refuses EVERY
  ``mesh.controls`` entry on its three entry points, an ``element_size`` control, a control on a name
  that does not exist and an entry with unknown keys alike: "mesh.controls[i]: a 3d component that
  holds only a layers feature takes no mesh.controls entry; set mesh.element_size or the layers
  feature's element_size, or add a feature" (``E-CONTRACT`` at ``mesh.controls[i]``). Before, each was
  ignored without a word (6,528 tetrahedra with and without it). An empty list is no entry.
  ``simcase.run`` reads the document first, so an entry that is not a control at all (unknown keys,
  not an object) is refused there in the document reader's words (``E-KEY-UNKNOWN``,
  ``E-VALUE-FORM``) before the route is reached.

``build_mesh3d`` refuses the extrude route itself, with or without a control, as before.
"""
import copy
import functools
import json
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, build_mesh3d, estimate_mesh3d, run  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.thermal3d import build_thermal3d_mesh  # noqa: E402
from shared_meshes import shared_meshes  # noqa: E402,F401  (the entries differ, the meshes do not)

STATIC = Path(simcase.__file__).parent / "studio" / "static"
EXTRUDE_WORDS = ("mesh.controls[0]: a distance grading (near, far, refinement_distance) is not taken for a 3d "
                 "component that holds only a layers feature; set mesh.element_size or the layers feature's "
                 "element_size, or add a feature")
NO_ENTRY_WORDS = ("mesh.controls[{i}]: a 3d component that holds only a layers feature takes no mesh.controls entry; "
                  "set mesh.element_size or the layers feature's element_size, or add a feature")
SAMPLED_WORDS = ("mesh.controls[0]: a distance grading (near, far, refinement_distance) is not taken yet for a 3d "
                 "component with a sampled surface")


def card1():
    doc = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    doc["mesh"].pop("controls", None)  # card 1 without its via mesh control: its geometry at this file's sizes
    doc["physics"]["heat"]["check_resolution"] = False                 # the routes are checked here, not the mesh
    return doc


def layers_only():
    doc = card1()
    component = doc["geometry"]["components"]["stack3d"]
    component["features"] = component["features"][:1]
    return doc


def card2(via_top=None):
    doc = json.loads((STATIC / "model3d-via-slab-3d.json").read_text(encoding="utf-8"))
    doc["physics"]["heat"]["check_resolution"] = False
    if via_top is not None:                      # a via that stops inside the slab: the general curved route
        via = next(f for f in doc["geometry"]["components"]["c"]["features"] if f["type"] == "cylinder")
        via["zmax"] = via_top
        doc["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K"}
    return doc


def graded(doc, select, near, far, distance, unit):
    doc = copy.deepcopy(doc)
    doc["mesh"]["controls"] = [{"select": select, "near": f"{near} {unit}", "far": f"{far} {unit}",
                                "refinement_distance": f"{distance} {unit}"}]
    return doc


def tetrahedra(result):
    mesh = getattr(result, "mesh", result)
    return len(getattr(mesh, "mesh", mesh).tets)


ENTRIES = {
    "estimate_mesh3d": lambda doc: estimate_mesh3d(doc).tetrahedra,
    "build_mesh3d": lambda doc: tetrahedra(build_mesh3d(doc)),
    "build_thermal3d_mesh": lambda doc: tetrahedra(build_thermal3d_mesh(doc)),
    "simcase.run": lambda doc: tetrahedra(run(Document.from_dict(doc), verbose=False)),
}


@functools.lru_cache(maxsize=None)
def card2_count(entry, via_top):
    """The tetrahedra an entry point gives the ungraded card 2, which both names of a grading compare with 0."""
    return ENTRIES[entry](card2(via_top))


def refusal(call, doc):
    """(words, code, path) of the refusal. ``simcase.run`` raises a DocumentError whose text is
    "<path>: <the engine's words> (<code>)", so the engine's words are looked for inside it."""
    with pytest.raises(Exception) as err:            # GeometryError, or the run's DocumentError carrying it
        call(doc)
    assert getattr(err.value, "code", None) is not None, repr(err.value)
    return str(err.value), err.value.code, getattr(err.value, "path", None)


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_thermal3d_mesh", "simcase.run"])
@pytest.mark.parametrize("select", ["SiO2", "nowhere"])
def test_r1_the_extrude_route_refuses_a_grading_by_name(entry, select):
    doc = graded(layers_only(), select, 2, 40, 100, "um")
    assert ENTRIES[entry](layers_only()) > 0                         # the ungraded document is taken
    words, code, path = refusal(ENTRIES[entry], doc)
    assert EXTRUDE_WORDS in words and (code, path) == ("E-CONTRACT", "mesh.controls[0]"), (words, code, path)


CONTROLS = {"a size on a region": [{"select": "SiO2", "element_size": "5 um"}],
            "a size on no name": [{"select": "nowhere", "element_size": "5 um"}],
            "unknown keys": [{"select": "SiO2", "sizes": "5 um"}],
            "not an object": ["SiO2"]}


READER_FIRST = {("simcase.run", "unknown keys"): "E-KEY-UNKNOWN", ("simcase.run", "not an object"): "E-VALUE-FORM"}


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_thermal3d_mesh", "simcase.run"])
@pytest.mark.parametrize("case", list(CONTROLS))
def test_w0_a_lone_layers_component_takes_no_mesh_controls_entry(entry, case):
    doc = layers_only()
    plain = ENTRIES[entry](doc)
    doc["mesh"]["controls"] = []
    assert ENTRIES[entry](doc) == plain                              # an empty list is no entry
    doc["mesh"]["controls"] = copy.deepcopy(CONTROLS[case])
    words, code, path = refusal(ENTRIES[entry], doc)
    if (entry, case) in READER_FIRST:                                # not a control at all: the reader's refusal
        assert code == READER_FIRST[entry, case] and "mesh.controls[0]" in words, (words, code)
        return
    assert NO_ENTRY_WORDS.format(i=0) in words and (code, path) == ("E-CONTRACT", "mesh.controls[0]"), (words, code)


def test_w0_the_refusal_names_the_first_entry_and_a_grading_keeps_its_own_words():
    doc = layers_only()
    doc["mesh"]["controls"] = [{"select": "SiO2", "near": "2 um", "far": "40 um", "refinement_distance": "100 um"},
                               {"select": "SiO2", "element_size": "5 um"}]
    words, code, path = refusal(ENTRIES["estimate_mesh3d"], doc)
    assert EXTRUDE_WORDS in words and path == "mesh.controls[0]"
    doc["mesh"]["controls"].reverse()
    words, code, path = refusal(ENTRIES["estimate_mesh3d"], doc)
    assert NO_ENTRY_WORDS.format(i=0) in words and path == "mesh.controls[0]"


def test_r1_build_mesh3d_refuses_the_extrude_route_itself():
    for doc in (layers_only(), graded(layers_only(), "SiO2", 2, 40, 100, "um")):
        with pytest.raises(GeometryError, match="takes the meshine.extrude route"):
            build_mesh3d(doc)


@pytest.mark.parametrize("entry", list(ENTRIES))
def test_r1_the_meshloom_route_honours_a_grading(entry):
    plain = ENTRIES[entry](card1())
    fine = ENTRIES[entry](graded(card1(), {"feature": "via"}, 4, 40, 200, "um"))
    assert fine > 1.5 * plain, (plain, fine)


@pytest.mark.parametrize("entry", list(ENTRIES))
def test_r1_the_meshloom_route_refuses_an_unknown_name_in_the_selectors_words(entry):
    words, code, _path = refusal(ENTRIES[entry], graded(card1(), "nowhere", 4, 40, 200, "um"))
    with pytest.raises(GeometryError) as size_control:               # the selector's words, as for a size control
        doc = card1()
        doc["mesh"]["controls"] = [{"select": "nowhere", "element_size": "4 um"}]
        build_mesh3d(doc)
    # the same sentence of the selector; the grading's refusal names its control by index
    prefix = "mesh.controls: select 'nowhere': "
    sentence = str(size_control.value)
    assert sentence.startswith(prefix)
    assert 'mesh.controls[0]: select "nowhere": ' + sentence[len(prefix):] in words, (words, sentence)
    assert code == size_control.value.code


@pytest.mark.parametrize("entry", list(ENTRIES))
@pytest.mark.parametrize("via_top", [None, 0.5], ids=["builder", "general curved"])
@pytest.mark.parametrize("select", ["via", "nowhere"])
def test_r1_the_curved_routes_refuse_a_grading_by_name(entry, via_top, select):
    doc = card2(via_top)
    assert card2_count(entry, via_top) > 0
    words, code, path = refusal(ENTRIES[entry], graded(doc, select, 0.02, 0.1, 0.3, "m"))
    assert SAMPLED_WORDS in words and (code, path) == ("E-3D-COMBINATION", "mesh.controls[0]"), (words, code)


# ----------------------------------------------------------------------------- the select of a control


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_mesh3d", "build_thermal3d_mesh", "simcase.run"])
@pytest.mark.parametrize("select", [None, 3, ["via"], {}, {"feature": "via", "material": "Cu"}, {"any": [3]}],
                         ids=["null", "a number", "a list", "an empty object", "two keys", "a number in any"])
@pytest.mark.parametrize("control", ["grading", "size"])
def test_f1_a_select_that_is_no_selection_is_refused_at_its_path(entry, select, control):
    """A ``select`` that is not a selection at all (not a name, not an object with one selector key)
    is refused with a code at ``mesh.controls[i].select`` for a grading and for an ``element_size``
    control alike, never with a bare exception. ``simcase.run`` may refuse it earlier, in the
    document reader's words; then too it is a coded refusal that names the control."""
    doc = card1()
    keys = ({"near": "2 um", "far": "40 um", "refinement_distance": "100 um"} if control == "grading"
            else {"element_size": "5 um"})
    doc["mesh"]["controls"] = [{"select": "SiO2", "element_size": "20 um"}, {"select": select, **keys}]
    words, code, path = refusal(ENTRIES[entry], doc)
    assert "mesh.controls[1]" in words, words
    if entry != "simcase.run":
        assert (code, path) == ("E-VALUE-FORM", "mesh.controls[1].select"), (words, code, path)
        assert words.startswith("mesh.controls[1].select: expected a region selection"), words
        # the value is shown as the document writes it (JSON), not as Python prints it
        assert words.endswith(", got " + json.dumps(select)), words


def _one_box(name, select):
    """A 10 mm cube at 2 mm with one 2 mm box of the given name, and an element_size control on ``select``."""
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    comp = {"dimension": "3d", "length_unit": "mm", "domain": dict(zip(keys, (0, 10, 0, 10, 0, 10))),
            "background": {"material": "air"},
            "features": [{"name": name, "type": "box", **dict(zip(keys, (4, 6, 4, 6, 4, 6))), "material": "Cu"}]}
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": comp}},
            "mesh": {"element_size": "2 mm", "controls": [{"select": select, "element_size": "0.5 mm"}]}}


NO_SELECTION = ('mesh.controls[0].select: expected a region selection, a name or an object with one selector key '
                'such as {"feature": id}, got ')


def test_f1_a_tuple_under_any_is_read_as_a_list():
    """A tuple is how Python writes a list: its members are walked as a list's are. It selects the
    box named "s" here, as ``{"feature": "s"}`` does."""
    want = _one_box("s", {"feature": "s"})
    make = lambda: {"any": ({"feature": "s"},)}                                     # noqa: E731
    assert estimate_mesh3d(_one_box("s", make())).tetrahedra == estimate_mesh3d(want).tetrahedra
    got = _one_box("s", make())
    assert tetrahedra(build_mesh3d(got)) == tetrahedra(build_mesh3d(want))


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_mesh3d"])
@pytest.mark.parametrize("make", [lambda: {"any": "s"}, lambda: {"any": {"s": 1}}, lambda: {"any": {"s"}},
                                  lambda: {"any": (name for name in ["s"])}, lambda: {"any": ""},
                                  lambda: {"any": {}}],
                         ids=["a one-character string under any", "an object under any", "a set under any",
                              "a one-pass iterable under any", "an empty string under any",
                              "an empty object under any"])
def test_f1_what_is_no_list_under_any_is_refused_at_its_path(entry, make):
    """``any`` takes a list of selections. A string was walked character by character, an object by
    its keys, a set by its members and a one-pass iterable once, so ``{"any": "s"}`` selected the
    box named "s" by accident and an empty string selected nothing; each is refused with a code at
    the control's ``select``."""
    words, code, path = refusal(ENTRIES[entry], _one_box("s", make()))
    assert (code, path) == ("E-VALUE-FORM", "mesh.controls[0].select"), (words, code, path)
    assert words.startswith(NO_SELECTION), words


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_mesh3d"])
def test_f1_a_longer_string_under_any_is_refused_at_its_path(entry):
    """``{"any": "core"}`` was walked character by character and the selector refused the first
    character; the value under ``any`` is refused as a whole."""
    words, code, path = refusal(ENTRIES[entry], _one_box("core", {"any": "core"}))
    assert (code, path) == ("E-VALUE-FORM", "mesh.controls[0].select")
    assert words == NO_SELECTION + '{"any": "core"}', words


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_mesh3d"])
def test_f1_an_object_under_any_is_refused_at_its_path(entry):
    """``{"any": {"feature": "s"}}`` was walked by its keys and the selector refused the key; the
    value under ``any`` is refused as a whole."""
    words, code, path = refusal(ENTRIES[entry], _one_box("s", {"any": {"feature": "s"}}))
    assert (code, path) == ("E-VALUE-FORM", "mesh.controls[0].select")
    assert words == NO_SELECTION + '{"any": {"feature": "s"}}', words


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_mesh3d"])
def test_f1_a_member_of_a_list_under_any_keeps_the_selectors_sentence(entry):
    words, code, _path = refusal(ENTRIES[entry], _one_box("core", {"any": ["c"]}))
    assert code == "E-CONTRACT" and "'c' is not a selection, a region or a feature id" in words, words


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_mesh3d"])
@pytest.mark.parametrize("under", [3, None, True], ids=["a number", "null", "true"])
def test_f1_what_cannot_be_walked_under_any_is_refused_at_its_path(entry, under):
    """A value under ``any`` that no loop walks was a bare ``TypeError`` before the form check; it is
    refused with a code at the control's ``select``."""
    words, code, path = refusal(ENTRIES[entry], _one_box("s", {"any": under}))
    assert (code, path) == ("E-VALUE-FORM", "mesh.controls[0].select"), (words, code, path)
    assert words.startswith("mesh.controls[0].select: expected a region selection"), words


def _circular():
    loop = []
    loop.append(loop)
    return loop


class _NoRepr:
    def __repr__(self):
        raise RuntimeError("no repr")


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_mesh3d"])
@pytest.mark.parametrize("make", [lambda: {(1, 2): "x"}, _circular, _NoRepr],
                         ids=["a tuple key", "a circular list", "a value whose repr raises"])
def test_f1_a_select_with_no_json_text_is_still_refused_by_name(entry, make):
    """A ``select`` only the Python API can hold, one that has no JSON text, is refused like any other
    that is no selection: with its code at its path, not with a bare ``TypeError`` or ``ValueError``
    from writing the value out. What follows "got " is not pinned for these."""
    doc = card1()
    doc["mesh"]["controls"] = [{"select": "SiO2", "element_size": "20 um"},
                               {"select": make(), "near": "2 um", "far": "40 um", "refinement_distance": "100 um"}]
    with pytest.raises(GeometryError) as err:
        ENTRIES[entry](doc)
    assert (err.value.code, err.value.path) == ("E-VALUE-FORM", "mesh.controls[1].select"), str(err.value)
    assert str(err.value).startswith("mesh.controls[1].select: expected a region selection"), str(err.value)


@pytest.mark.parametrize("entry", ["estimate_mesh3d", "build_mesh3d"])
def test_f2_a_gradings_selection_refusal_names_its_control(entry):
    """What the selector refuses on a grading carries the control's index in its words and its path;
    the ``{"region": ...}`` wrapper of the component's ``selections`` block is named as such."""
    def refused(select):
        doc = card1()
        doc["mesh"]["controls"] = [{"select": "SiO2", "element_size": "20 um"},
                                   {"select": select, "near": "2 um", "far": "40 um", "refinement_distance": "100 um"}]
        return refusal(ENTRIES[entry], doc)
    words, _code, path = refused("nope")
    assert path == "mesh.controls[1]" and words.startswith('mesh.controls[1]: select "nope": '), (words, path)
    words, _code, path = refused({"feature": "nope"})
    assert path == "mesh.controls[1]" and words.startswith('mesh.controls[1]: select {"feature": "nope"}: '), words
    words, code, path = refused({"region": "SiO2"})
    assert (code, path) == ("E-CONTRACT", "mesh.controls[1]") and words == (
        "mesh.controls[1]: select {\"region\": \"SiO2\"}: the {\"region\": ...} wrapper belongs to the component's "
        "selections block; here write the region's name (\"SiO2\"), or {\"feature\": id}, {\"material\": m} or "
        "{\"any\": [...]}"), words
