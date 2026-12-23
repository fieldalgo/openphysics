# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""simcase.thermal3d_natural: one implementation of the natural boundary names of the 3D heat kinds.

- ``tagged`` returns the mesh itself when every claimed name is already a tag of exactly its faces, and
  otherwise a copy in which the claimed faces carry the name and every other face keeps its tag.
- ``natural`` refuses, in this order, a name that selects no mesh face, a name on faces a fixed
  temperature holds, and two names sharing a face; the kind's refusals are the module's.
- thermal.transient3d takes its natural conditions from the module (no copy of the walk is left in it).
"""

from pathlib import Path

import numpy as np
import pytest

import simcase
import simcase.thermal3d_natural as nat
import simcase.thermal_transient3d as tt
from simcase import Document, DocumentError, build_thermal3d_mesh

import test_thermal_transient3d as kt
from shared_meshes import shared_meshes  # noqa: F401  (the tests read names and refusals, not meshes)


def test_tagged_keeps_a_mesh_whose_names_are_already_its_tags():
    mesh = build_thermal3d_mesh(kt.e1())
    claims = {"z1": np.asarray(mesh.tagged_faces["z1"])}
    assert nat.tagged(mesh, claims) is mesh


def test_tagged_moves_claimed_faces_to_the_name_and_keeps_every_other_face():
    mesh = build_thermal3d_mesh(kt.e1())
    z1 = np.asarray(mesh.tagged_faces["z1"])
    out = nat.tagged(mesh, {"lid": z1})
    assert out is not mesh
    assert nat.face_keys(out.tagged_faces["lid"]) == nat.face_keys(z1)
    assert len(out.tagged_faces["z1"]) == 0
    for tag in mesh.tagged_faces:
        if tag != "z1":
            assert nat.face_keys(out.tagged_faces[tag]) == nat.face_keys(mesh.tagged_faces[tag])
    assert np.array_equal(out.nodes, mesh.nodes) and np.array_equal(out.tets, mesh.tets)


def test_the_transient_kind_has_no_copy_of_the_walk():
    source = Path(tt.__file__).read_text(encoding="utf-8")
    assert "def _selection_faces" not in source and "def _natural" not in source
    assert "from .joule3d import" not in source
    assert tt.NATURAL is nat.NATURAL


def test_the_transient_kind_s_overlap_refusal_is_the_module_s(monkeypatch):
    calls = []
    original = nat.natural

    def spy(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)
    monkeypatch.setattr(nat, "natural", spy)
    data = kt.card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                            "prescribed_temperature": {"z1": "300 K"}, "inward_heat_flux": {"domain.z1": "1e6 W/m^2"}})
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(data), verbose=False)
    assert calls == [1]
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.heat.inward_heat_flux.domain.z1")


# ----------------------------------------------------------------------------- the Joule caller

import copy                                                     # noqa: E402

import test_joule_steady3d as kj                                # noqa: E402

FLUX = "1e6 W/m^2"
CONVECTION = {"heat_transfer_coefficient": "1e4 W/(m^2 K)", "ambient_temperature": "400 K"}
JOULE = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"}}


def _joule(physics):
    return kj.card2(physics={**JOULE, **physics})


@pytest.mark.parametrize("physics, path, held, key, label", [
    ({"prescribed_temperature": {"z0": "300 K", "z1": "300 K"}, "inward_heat_flux": {"domain.z1": "1e3 W/m^2"}},
     "physics.joule.inward_heat_flux.domain.z1", "z1", "domain.z1", "heat flux"),
    ({"prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
      "convection": {"domain.z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}},
     "physics.joule.convection.domain.z1", "z1", "domain.z1", "convection"),
    ({"prescribed_temperature": {"z0": "300 K", "domain.z1": "300 K"}, "inward_heat_flux": {"z1": "1e3 W/m^2"}},
     "physics.joule.inward_heat_flux.z1", "domain.z1", "z1", "heat flux"),
    ({"prescribed_temperature": {"z0": "300 K", "z1": "300 K"}, "inward_heat_flux": {"z1": "1e3 W/m^2"}},
     "physics.joule.inward_heat_flux.z1", "z1", "z1", "heat flux"),
])
def test_a_joule_natural_key_on_a_fixed_face_is_refused_with_a_code(physics, path, held, key, label):
    """Was galerkin's codeless ValueError ("... overlaps a fully prescribed temperature face")."""
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(_joule(physics)), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", path)
    assert str(err.value) == (f"{path}: {key} names faces that {held} holds at a fixed temperature; a {label} cannot act "
                              "on a fully prescribed-temperature face")


OVERLAP = [
    ({"prescribed_temperature": {"z1": "300 K"}, "inward_heat_flux": {"domain.z1": FLUX}}, None,
     "inward_heat_flux.domain.z1", "{path}: domain.z1 names faces that z1 holds at a fixed temperature; a heat flux "
                                   "cannot act on a fully prescribed-temperature face"),
    ({"prescribed_temperature": {"domain.z1": "300 K"}, "convection": {"z1": CONVECTION}}, None,
     "convection.z1", "{path}: z1 names faces that domain.z1 holds at a fixed temperature; a convection cannot act on "
                      "a fully prescribed-temperature face"),
    ({"prescribed_temperature": {"z0": "300 K"}, "inward_heat_flux": {"domain.z1": FLUX}, "convection": {"z1": CONVECTION}},
     None, "convection.z1", "domain.z1 and z1 share faces; give each outer face one heat flux or convection key."),
    ({"prescribed_temperature": {"z0": "300 K"}, "inward_heat_flux": {"z1": FLUX, "hot": FLUX}},
     {"hot": {"boundary": "domain.z1"}}, "inward_heat_flux.hot",
     "z1 and hot share faces; give each outer face one heat flux or convection key."),
]


@pytest.mark.parametrize("kind", ["thermal.transient3d", "joule.steady3d"])
@pytest.mark.parametrize("physics, selections, tail, words", OVERLAP)
def test_the_four_overlap_cases_read_the_same_in_both_kinds(kind, physics, selections, tail, words):
    if kind == "thermal.transient3d":
        name, data = "heat", kt.card(physics={"type": kind, "initial_temperature": "300 K", **copy.deepcopy(physics)})
    elif selections:                       # card 2 is a builder (cylinder) model, which takes no selections
        name, data = "joule", kj.layered(via=True, physics={**JOULE, **copy.deepcopy(physics)})
    else:
        name, data = "joule", _joule(copy.deepcopy(physics))
    if selections:
        (comp,) = data["geometry"]["components"].values()
        comp["selections"] = selections
    path = f"physics.{name}.{tail}"
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", path)
    assert str(err.value) == words.format(path=path)


def test_one_definition_each_of_the_walk_the_retag_and_the_overlap_check():
    """A grep gate over packages/simcase/src (subpackages included): one definition of each piece, by
    name and by the share refusal's words. A copy under another name, with other words, passes it."""
    import re
    src = Path(simcase.__file__).parent
    text = {p.name: p.read_text(encoding="utf-8") for p in src.glob("*.py")}
    found = {pattern: sorted(n for n, t in text.items() for _ in re.finditer(pattern, t))
             for pattern in (r"def _?selection_faces\b", r"def _?tagged\b", r"def (_keys\(faces|face_keys\b)",
                             r"share faces; give each outer face")}
    assert found == {p: ["thermal3d_natural.py"] for p in found}, found


def _walks(source):
    """The functions of ``source`` that read ``provenance_faces`` and ``face_of_facet`` and call
    ``_resolve_boundary``. An attribute counts when it is written ``x.name`` or ``getattr(x, "name")``
    with a constant name; the call counts by its name, or by the alias an ``import ... as`` gives it
    anywhere in the module."""
    import ast
    tree = ast.parse(source)
    alias = {a.asname: a.name for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)
             for a in n.names if a.asname}
    found = []
    for fn in ast.walk(tree):
        if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            attrs = {n.attr for n in ast.walk(fn) if isinstance(n, ast.Attribute)}
            attrs |= {n.args[1].value for n in ast.walk(fn)
                      if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "getattr" and len(n.args) > 1
                      and isinstance(n.args[1], ast.Constant) and isinstance(n.args[1].value, str)}
            calls = {getattr(n.func, "id", getattr(n.func, "attr", None))
                     for n in ast.walk(fn) if isinstance(n, ast.Call)}
            calls |= {alias[c] for c in calls if c in alias}
            if {"provenance_faces", "face_of_facet"} <= attrs and "_resolve_boundary" in calls:
                found.append(fn.name)
    return found


#: main's mechanics3d._faces before this change, as written there: a copy of the face walk
COPIED_WALK = '''
def _faces(doc, mesh, built, key):
    if built is None:
        return np.asarray(mesh.tagged_faces.get(key, np.zeros((0, 3), dtype=int))).reshape(-1, 3)
    if built.complex is None:                  # builder route: tags and part names (validated)
        if key in mesh.tagged_faces:
            return np.asarray(mesh.tagged_faces[key]).reshape(-1, 3)
        if key in built.provenance_faces:
            return np.asarray(built.provenance_faces[key]).reshape(-1, 3)
        faces = [v for q, v in built.provenance_faces.items() if q.split(".", 1)[0] == key]
        return np.concatenate(faces).reshape(-1, 3) if faces else np.zeros((0, 3), dtype=int)
    from .geometry_engine3d import _resolve_boundary
    chosen = _resolve_boundary(built.complex, doc.component, key, key, ())
    faces = [built.facet_faces[fi] for fi, fidx in enumerate(built.face_of_facet) if fidx in chosen]
    return np.concatenate(faces).reshape(-1, 3) if faces else np.zeros((0, 3), dtype=int)
'''


@pytest.mark.parametrize("variant, seen", [
    ("as written", True),
    ("an imported alias", True),
    ("getattr with a constant name", True),
    ("split into two helpers", False),
])
def test_the_walk_guard_sees_a_copied_walk_and_states_what_it_does_not_see(variant, seen):
    """What ``_walks`` sees, on main's copy of the walk: as written, with the resolver imported under
    another name, and with an attribute read by getattr; and one change it does not see (the builder
    branch and the meshloom branch put in two functions)."""
    source = {
        "as written": COPIED_WALK,
        "an imported alias": COPIED_WALK.replace("import _resolve_boundary", "import _resolve_boundary as resolve")
                                         .replace("chosen = _resolve_boundary(", "chosen = resolve("),
        "getattr with a constant name": COPIED_WALK.replace("built.provenance_faces", "getattr(built, 'provenance_faces')"),
        "split into two helpers": COPIED_WALK.replace(
            "    from .geometry_engine3d import _resolve_boundary\n",
            "    return _meshloom(doc, built, key)\n\n\ndef _meshloom(doc, built, key):\n"
            "    from .geometry_engine3d import _resolve_boundary\n"),
    }[variant]
    assert source != COPIED_WALK or variant == "as written"
    assert _walks(source) == (["_faces"] if seen else []), variant


def test_one_walk_of_a_selection_by_what_it_does():
    """A guard against a copied walk of a selection, not a finder of every second walk. A function
    anywhere in packages/simcase/src that reads a mesh's ``provenance_faces`` and ``face_of_facet`` and
    calls ``_resolve_boundary`` (see ``_walks``) is a walk, whatever its name. The one walk is
    thermal3d_natural.selection_faces; thermal3d._selection_nodes, the nodes of the fixed temperatures,
    calls it.

    It does not see: a walk split over two or more functions; an attribute read through getattr with a
    name that is not a constant, or through a variable holding the mesh's dictionaries; the resolver
    reached through a name bound by assignment rather than by ``import ... as``; a walk that does the same
    work without these three names."""
    src = Path(simcase.__file__).parent
    found = [f"{path.relative_to(src).as_posix()}:{name}"
             for path in sorted(src.rglob("*.py")) for name in _walks(path.read_text(encoding="utf-8"))]
    assert found == ["thermal3d_natural.py:selection_faces"], found


# ----------------------------------------------------------------------------- a name that selects no face

import test_mechanics_thermoelastic3d as km                     # noqa: E402

NO_FACE_KINDS = ("thermal.transient3d", "joule.steady3d", "mechanics.thermoelastic3d")


def _no_face(kind):
    """A void bottom layer on the extrude route: z0 holds no face, and a convection on z0 passes the reader."""
    data = km._heat_case("a name with no face")
    if kind == "mechanics.thermoelastic3d":
        return data
    for m in data["materials"].values():
        m.setdefault("electrical_conductivity", "1e6 S/m")
        m.setdefault("volumetric_heat_capacity", "3.5e6 J/(m^3 K)")
    p = {"type": kind, "prescribed_temperature": {"top": "350 K"},
         "convection": {"z0": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}}
    if kind == "thermal.transient3d":
        p["initial_temperature"] = "350 K"
        data["study"] = kt._times((0, 1e-3, 2e-3))
    if kind == "joule.steady3d":
        p["prescribed_electric_potential"] = {"left": "1 V", "right": "0 V"}
    data["physics"] = {"s": p}
    return data


@pytest.mark.parametrize("kind", NO_FACE_KINDS)
def test_a_name_that_selects_no_face_is_refused_with_its_path_once_in_each_kind(kind):
    from simcase.diagnostics import error_lines
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(_no_face(kind)), verbose=False)
    path = "physics.s.convection.z0"
    assert (err.value.code, err.value.path, str(err.value)) == ("E-SELECTION-UNKNOWN", path, "selects no mesh face")
    assert error_lines(err.value.diagnostics) == [f"{path}: selects no mesh face (E-SELECTION-UNKNOWN)"]


# ----------------------------------------------------------------------------- a fixed name that resolves to nothing

@pytest.mark.parametrize("kind", ["thermal.transient3d", "joule.steady3d", "mechanics.thermoelastic3d"])
def test_a_fixed_name_that_resolves_to_nothing_is_labelled_prescribed_temperature(kind):
    """On the meshloom route the fixed names are walked by the module before prescribed_nodes in the Joule
    kind; the walk labels a name that resolves to nothing as prescribed_nodes does (``prescribed_temperature.<key>``),
    not by the bare key. Reached through solver_inputs, past the reader, which refuses an unknown name first."""
    import simcase.joule3d as j3
    import simcase.mechanics3d as m3
    from simcase import GeometryError
    from simcase.thermal3d import build
    if kind == "thermal.transient3d":
        data, inputs = kt.e1(physics=None), tt.solver_inputs
        data["geometry"]["components"]["pkg"]["features"].append(dict(kj.VIA, material="core"))
    elif kind == "joule.steady3d":
        data, inputs = kj.layered(via=True), j3.solver_inputs
    else:
        data, inputs = km._one_material("meshloom"), m3.heat_inputs
    doc = Document.from_dict(data)
    mesh, route, built = build(doc)
    assert route == "meshloom"
    (physics,) = doc.si["physics"].values()
    physics["prescribed_temperature"]["nosuch"] = 300.0
    with pytest.raises(GeometryError) as err:
        inputs(doc, mesh, built)
    assert str(err.value).startswith("prescribed_temperature.nosuch: "), str(err.value)


# ----------------------------------------------------------------------------- behaviour no other test pins

@pytest.mark.parametrize("order", [["z1", "domain.z1"], ["domain.z1", "z1"]])
def test_the_held_refusal_names_the_first_fixed_name_in_document_order(order):
    data = kt.card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                            "prescribed_temperature": {k: "300 K" for k in order},
                            "inward_heat_flux": {"hot": FLUX}})
    (comp,) = data["geometry"]["components"].values()
    comp["selections"] = {"hot": {"boundary": "domain.z1"}}
    path = "physics.heat.inward_heat_flux.hot"
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(data), verbose=False)
    assert str(err.value) == (f"{path}: hot names faces that {order[0]} holds at a fixed temperature; a heat flux "
                              "cannot act on a fully prescribed-temperature face")


def test_the_faces_returned_are_the_solver_mesh_s(monkeypatch):
    """The module returns each name's faces as the solver mesh tags them, not as the walk found them: a
    solver mesh whose rows are in another order is what comes back."""
    from simcase.thermal3d import build
    data = kt.card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                            "prescribed_temperature": {"z0": "300 K"}, "inward_heat_flux": {"hot": FLUX}})
    (comp,) = data["geometry"]["components"].values()
    comp["selections"] = {"hot": {"boundary": "domain.z1"}}
    doc = Document.from_dict(data)
    mesh, _route, built = build(doc)
    original = nat.tagged

    def reordered(mesh, claims):
        out = original(mesh, claims)
        out.tagged_faces["hot"] = np.asarray(out.tagged_faces["hot"])[::-1, ::-1].copy()
        return out
    monkeypatch.setattr(nat, "tagged", reordered)
    solver_mesh, faces = nat.natural(doc, mesh, built)
    walked = nat.selection_faces(doc, mesh, built, "hot")
    got = faces[("inward_heat_flux", "hot")]
    assert np.array_equal(got, solver_mesh.tagged_faces["hot"]) and not np.array_equal(got, walked)
    assert nat.face_keys(got) == nat.face_keys(walked)


def test_a_terminal_that_is_not_a_tag_is_retagged_for_the_electric_solve():
    """A fixed potential on a selection (not a mesh tag) gives the same currents as the tag it selects."""
    cu = {"cu": {"electrical_conductivity": "1 S/m", "thermal_conductivity": "400 W/(m K)"}}
    currents = []
    for terminal in ("z1", "hot"):
        data = kj.layered(via=True, materials=cu, physics={
            "type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", terminal: "0 V"},
            "prescribed_temperature": {"z0": "300 K"}})
        (comp,) = data["geometry"]["components"].values()
        comp["selections"] = {"hot": {"boundary": "domain.z1"}}
        result = simcase.run(Document.from_dict(data), verbose=False)
        assert result.route == "meshloom" and "hot" not in result.mesh.tagged_faces
        currents.append(list(result.balance()["inward_current"].values()))
    assert currents[0] == currents[1] and currents[0][0] > 0


def test_a_feature_id_on_the_builder_route_selects_the_faces_of_its_parts():
    """selection_faces' builder branch for a name that is neither a tag nor a part: a feature id, whose
    faces are those of the parts named <id>.<part>."""
    from simcase.thermal3d import build
    doc = Document.from_dict(kj.card2())
    mesh, route, built = build(doc)
    assert route == "builder" and "via" not in mesh.tagged_faces and "via" not in built.provenance_faces
    parts = [p for p in built.provenance_faces if p.startswith("via.")]
    assert parts
    expected = set().union(*(nat.face_keys(np.asarray(built.provenance_faces[p]).reshape(-1, 3)) for p in parts))
    assert nat.face_keys(nat.selection_faces(doc, mesh, built, "via")) == expected


# ----------------------------------------------------------------------------- the path, printed once

def test_the_held_and_the_no_face_refusals_print_their_path_once():
    """error_lines renders an E-CONTRACT message as written and any other code as "<path>: <message> (<code>)":
    the held refusal (E-CONTRACT) names its own path, "selects no mesh face" (E-SELECTION-UNKNOWN) does not,
    and each prints its path exactly once. The share refusal does not name its path (it prints the two names
    and the advice), and is left as it is."""
    from simcase.diagnostics import error_lines
    from simcase.thermal3d import build
    data = kt.card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                            "prescribed_temperature": {"z1": "300 K"}, "inward_heat_flux": {"domain.z1": FLUX}})
    with pytest.raises(DocumentError) as held:
        simcase.run(Document.from_dict(data), verbose=False)
    path = "physics.heat.inward_heat_flux.domain.z1"
    (line,) = error_lines(held.value.diagnostics)
    assert held.value.code == "E-CONTRACT" and line.count(path) == 1 and str(held.value).count(path) == 1

    doc = Document.from_dict(kt.e1(0.8))                              # extrude route: an unknown name has no tag
    mesh, _route, built = build(doc)
    doc.si["physics"]["heat"]["inward_heat_flux"] = {"nosuch": 1e3}
    with pytest.raises(DocumentError) as none:
        nat.natural(doc, mesh, built)
    path = "physics.heat.inward_heat_flux.nosuch"
    (line,) = error_lines(none.value.diagnostics)
    assert none.value.code == "E-SELECTION-UNKNOWN" and line == f"{path}: selects no mesh face (E-SELECTION-UNKNOWN)"


# ----------------------------------------------------------------------------- held is checked before share

HELD_AND_SHARED = {
    "R1": ({"prescribed_temperature": {"z0": "300 K", "z1": "300 K"}, "inward_heat_flux": {"domain.z1": "1e3 W/m^2"},
            "convection": {"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}},
           "inward_heat_flux.domain.z1", "domain.z1 names faces that z1 holds", "heat flux"),
    "R1b": ({"prescribed_temperature": {"z0": "300 K", "domain.z1": "300 K"}, "inward_heat_flux": {"z1": "1e3 W/m^2"},
             "convection": {"domain.z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}},
            "inward_heat_flux.z1", "z1 names faces that domain.z1 holds", "heat flux"),
    "R1c": ({"prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
             "inward_heat_flux": {"via.top": "1e3 W/m^2", "domain.z1": "1e3 W/m^2"}},
            "inward_heat_flux.via.top", "via.top names faces that z1 holds", "heat flux"),
}


@pytest.mark.parametrize("case", list(HELD_AND_SHARED))
def test_a_name_both_held_and_shared_gets_the_held_refusal(case):
    """Card 2: a name on faces a fixed temperature holds that also shares faces with another heat flux or
    convection name is refused as held, at its own path, as thermal.transient3d refuses it. Before the
    Joule kind took the module, the shared-faces refusal came first, at the second name's path."""
    physics, tail, held, label = HELD_AND_SHARED[case]
    path = f"physics.joule.{tail}"
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(_joule(copy.deepcopy(physics))), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", path)
    assert str(err.value) == (f"{path}: {held} at a fixed temperature; a {label} cannot act on a fully "
                              "prescribed-temperature face")


def _thermoelastic(data, physics):
    """The same document as a mechanics.thermoelastic3d one: elastic values on every material, z0 held fixed,
    and ``physics`` for its heat conditions."""
    data = copy.deepcopy(data)
    for m in data["materials"].values():
        m.setdefault("youngs_modulus", "100 GPa")
        m.setdefault("poisson_ratio", 0.3)
        m.setdefault("linear_expansion_coefficient", "10 ppm/K")
    data["physics"] = {"stress": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                                  "supports": {"z0": "fixed"}, **physics}}
    data.pop("study", None)
    return data


@pytest.mark.parametrize("kind", ["thermal.transient3d", "joule.steady3d", "mechanics.thermoelastic3d"])
@pytest.mark.parametrize("order", [["via.top", "z1"], ["z1", "via.top"]])
def test_holders_of_different_faces_the_refusal_names_the_first_in_document_order(kind, order):
    """Card 2 in each kind (builder route): z1 and its subset via.top both fixed, so via.top's faces are held by
    whichever comes first and z1's other faces by z1. The convection is on domain.z1, the same faces."""
    fixed = {k: "300 K" for k in order}
    if kind == "thermal.transient3d":
        data, _capacity, _length = kt._card2({"type": kind, "initial_temperature": "300 K",
                                              "prescribed_temperature": fixed, "convection": {"domain.z1": CONVECTION}}, 1)
        name = "heat"
    elif kind == "joule.steady3d":
        data, name = _joule({"prescribed_temperature": fixed, "convection": {"domain.z1": CONVECTION}}), "joule"
    else:
        data = _thermoelastic(kj.card2(), {"prescribed_temperature": fixed, "convection": {"domain.z1": CONVECTION}})
        name = "stress"
    path = f"physics.{name}.convection.domain.z1"
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(data), verbose=False)
    assert str(err.value) == (f"{path}: domain.z1 names faces that {order[0]} holds at a fixed temperature; a convection "
                              "cannot act on a fully prescribed-temperature face")


# ----------------------------------------------------------------------------- the share refusal's first name

CU2 = {"cu": {"electrical_conductivity": "2 S/m", "thermal_conductivity": "400 W/(m K)"}}


def _via(physics):
    """The three-layer document with the via (meshloom route), Cu at 2 S/m so the electric solve balances."""
    return kj.layered(0.8, via=True, materials=CU2, physics={**JOULE, **physics})


SHARE = {
    "thermal.transient3d": (lambda flux: kt.card(physics={
        "type": "thermal.transient3d", "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
        "inward_heat_flux": flux, "convection": {"domain.x0": CONVECTION}}),
        "heat", ["stack.sub.domain.x0", "stack.oxide.domain.x0"]),
    "joule.steady3d": (lambda flux: _via({"prescribed_temperature": {"z0": "300 K"}, "inward_heat_flux": flux,
                                          "convection": {"domain.x0": CONVECTION}}),
                       "joule", ["stack.upper.domain.x0", "stack.lower.domain.x0"]),
    "mechanics.thermoelastic3d": (lambda flux: _thermoelastic(kj.layered(0.8, via=True, materials=CU2), {
        "prescribed_temperature": {"z0": "300 K"}, "inward_heat_flux": flux, "convection": {"domain.x0": CONVECTION}}),
        "stress", ["stack.upper.domain.x0", "stack.lower.domain.x0"]),
}


@pytest.mark.parametrize("kind", list(SHARE))
@pytest.mark.parametrize("reverse", [False, True])
def test_the_share_refusal_names_the_first_earlier_name(kind, reverse):
    """Two flux names on disjoint parts of x0, then a convection on all of x0: the convection shares faces with
    both, and the refusal names the first of them in the order the names are read (heat-flux names in document
    order, then convection names)."""
    make, name, parts = SHARE[kind]
    parts = parts[::-1] if reverse else parts
    path = f"physics.{name}.convection.domain.x0"
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(make({p: FLUX for p in parts})), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", path)
    assert str(err.value) == (f"{parts[0]} and domain.x0 share faces; give each outer face one heat flux or "
                              "convection key.")


# ----------------------------------------------------------------------------- held before share; some faces held

HELD_FIRST = {
    "thermal.transient3d": (lambda: kt.card(physics={
        "type": "thermal.transient3d", "initial_temperature": "300 K",
        "prescribed_temperature": {"z0": "300 K", "stack.top.domain.x0": "300 K"},
        "inward_heat_flux": {"stack.sub.domain.x0": FLUX}, "convection": {"domain.x0": CONVECTION}}),
        "heat", "stack.top.domain.x0"),
    "joule.steady3d": (lambda: _via({"prescribed_temperature": {"z0": "300 K", "stack.upper.domain.x0": "300 K"},
                                     "inward_heat_flux": {"stack.lower.domain.x0": FLUX},
                                     "convection": {"domain.x0": CONVECTION}}),
                       "joule", "stack.upper.domain.x0"),
    "mechanics.thermoelastic3d": (lambda: _thermoelastic(kj.layered(0.8, via=True, materials=CU2), {
        "prescribed_temperature": {"z0": "300 K", "stack.upper.domain.x0": "300 K"},
        "inward_heat_flux": {"stack.lower.domain.x0": FLUX}, "convection": {"domain.x0": CONVECTION}}),
        "stress", "stack.upper.domain.x0"),
}


@pytest.mark.parametrize("kind", list(HELD_FIRST))
def test_a_name_both_held_and_sharing_with_an_earlier_name_is_refused_as_held(kind):
    """A fixed part of x0, a flux on another part, a convection on all of x0: the convection both shares faces
    with the flux and lies partly on held faces. The held check comes first, so it is refused as held."""
    make, name, held = HELD_FIRST[kind]
    path = f"physics.{name}.convection.domain.x0"
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(make()), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", path)
    assert str(err.value) == (f"{path}: domain.x0 names faces that {held} holds at a fixed temperature; a convection "
                              "cannot act on a fully prescribed-temperature face")


def test_a_name_on_faces_some_of_which_are_held_is_refused_as_held():
    """The via document with the upper layer's part of x0 fixed and a flux on all of x0: some of its faces are
    held, and that is enough."""
    path = "physics.joule.inward_heat_flux.domain.x0"
    data = _via({"prescribed_temperature": {"z0": "300 K", "stack.upper.domain.x0": "300 K"},
                 "inward_heat_flux": {"domain.x0": FLUX}})
    with pytest.raises(DocumentError) as err:
        simcase.run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", path)
    assert str(err.value) == (f"{path}: domain.x0 names faces that stack.upper.domain.x0 holds at a fixed temperature; "
                              "a heat flux cannot act on a fully prescribed-temperature face")


# ----------------------------------------------------------------------------- the node walk is the face walk

def _node_walk_before(doc, built, key):
    """thermal3d._selection_nodes as it was before it called selection_faces, kept here as the reference."""
    from simcase.geometry_engine3d import _resolve_boundary
    if built.complex is None:
        mesh = built.mesh
        if key in mesh.tagged_faces:
            return np.asarray(mesh.tagged_faces[key]).ravel()
        if key in built.provenance_faces:
            return np.asarray(built.provenance_faces[key]).ravel()
        faces = [v for p, v in built.provenance_faces.items() if p.split(".", 1)[0] == key]
        return np.concatenate(faces).ravel() if faces else np.zeros(0, dtype=int)
    chosen = _resolve_boundary(built.complex, doc.component, key, f"prescribed_temperature.{key}", ())
    faces = [built.facet_faces[fi] for fi, fidx in enumerate(built.face_of_facet) if fidx in chosen]
    return np.concatenate(faces).ravel() if faces else np.zeros(0, dtype=int)


NODE_WALK_DOCUMENTS = {
    "card 1 (transient)": lambda: kt.card(),
    "card 2 (builder)": lambda: kj.card2(),
    "three layers with the via (meshloom)": lambda: kj.layered(via=True),
    "the via document at 0.8": lambda: kj.layered(0.8, via=True, materials=CU2),
    "card 1 (thermoelastic)": lambda: km.card1(),
}


@pytest.mark.parametrize("name", list(NODE_WALK_DOCUMENTS))
def test_the_node_walk_of_a_fixed_temperature_is_the_face_walk_in_sequence(name):
    """thermal3d._selection_nodes gives the nodes of selection_faces' faces, in the same sequence and
    dtype as the node walk it replaced, for every boundary name of the documents the natural tests use:
    the mesh's tags, ``domain.<tag>``, the component's selections and the builder's part names."""
    import simcase.thermal3d as t3
    data = NODE_WALK_DOCUMENTS[name]()
    doc = Document.from_dict(copy.deepcopy(data))
    built = build_thermal3d_mesh(copy.deepcopy(data))
    names = set(built.mesh.tagged_faces) | {f"domain.{t}" for t in built.mesh.tagged_faces}
    (comp,) = data["geometry"]["components"].values()
    names |= set(comp.get("selections") or {})
    if built.complex is None:
        names |= set(built.provenance_faces) | {p.split(".", 1)[0] for p in built.provenance_faces}
    compared = 0
    for key in sorted(names):
        try:
            before = _node_walk_before(doc, built, key)
        except (DocumentError, ValueError, KeyError):
            continue
        now = t3._selection_nodes(doc, built, key)
        assert now.tolist() == before.tolist() and now.dtype == before.dtype, key
        compared += 1
    assert compared >= 4, (name, compared)
