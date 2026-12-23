# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The words of the 3D heat kinds' refusals and summary lines (thermal.steady3d, thermal.transient3d and
the shared helpers in simcase.thermal3d).

- A refusal whose code is not E-CONTRACT is rendered as ``<path>: <message> (<code>)``, so its message
  does not name its path again: each rendered line holds the path once.
- A missing material property reads "<Property> is missing for <material>; <kind> needs it.", with the
  region after the material when its name differs.
- Two fixed temperatures on faces that share nodes are named by their keys and their values as written.
- An inner face ends its sentence with a full stop, for every label.
- The size refusal writes the limit out and says what to change; exactly the limit is accepted.
- The mesh-route refusal names the builder the calling kind exports.
- Summary and run lines print names separated by commas and values to 6 significant digits.
"""

import copy
import io
import contextlib
from types import SimpleNamespace

import pytest

import simcase
import simcase.thermal3d as t3
import simcase.thermal_transient3d as tt
from simcase import Document, DocumentError, build_thermal3d_mesh, run, solve_thermal3d, solve_transient_thermal3d
from simcase.diagnostics import error_lines

import test_thermal_steady3d as ks
import test_thermal_transient3d as kt


def _line(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    (line,) = error_lines(err.value.diagnostics)
    return err.value, line


def _steady(physics):
    return ks.e1(via=True, physics={"type": "thermal.steady3d", **physics})


def _transient(**over):
    data = kt.card()
    data["physics"]["heat"].update(over)
    return data


PATH_ONCE = {
    "steady extrude tag": (lambda: ks.e1(physics={"type": "thermal.steady3d", "prescribed_temperature": {"lid": "300 K"}}),
                           "physics.heat.prescribed_temperature.lid", "E-SELECTION-UNKNOWN",
                           "no tag of that name on the extrude route; expected one of left, right, bottom, top, z0, z1"),
    "steady selector": (lambda: _steady({"prescribed_temperature": {"nowhere": "300 K"}}),
                        "physics.heat.prescribed_temperature.nowhere", "E-SELECTION-UNKNOWN",
                        "nowhere is not a selection, a tag, a provenance name or a feature id; expected one of x0, x1, y0, "
                        "y1, z0, z1, stack.a.bottom, stack.c.top"),
    "steady source region": (lambda: _steady({"prescribed_temperature": {"z0": "300 K"},
                                              "heat_source_density": {"nope": "1 W/m^3"}}),
                             "physics.heat.heat_source_density.nope", "E-SELECTION-UNKNOWN",
                             "no meshed region of that name; expected one of core, lower, upper, via"),
    "steady no fixed temperature": (lambda: _steady({"prescribed_temperature": {}}),
                                    "physics.heat.prescribed_temperature", "E-KEY-MISSING",
                                    "a steady heat document needs a prescribed temperature on at least one outer "
                                    "face or a convection with a positive heat_transfer_coefficient; pure Neumann "
                                    "is unsupported"),
    "steady no element size": (lambda: {**ks.e1(), "mesh": {}}, "mesh.element_size", "E-KEY-MISSING",
                               'required by thermal.steady3d (for example "0.5 mm")'),
    "transient no element size": (lambda: {**kt.card(), "mesh": {}}, "mesh.element_size", "E-KEY-MISSING",
                                  'required by thermal.transient3d (for example "0.5 mm")'),
    "transient extrude tag": (lambda: {**kt.e1(), "physics": {"heat": {**kt.e1()["physics"]["heat"],
                                                                       "prescribed_temperature": {"lid": "300 K"}}}},
                              "physics.heat.prescribed_temperature.lid", "E-SELECTION-UNKNOWN",
                              "no tag of that name on the extrude route; expected one of left, right, bottom, top, "
                              "z0, z1"),
    "transient source region": (lambda: _transient(heat_source_density={"stack.top": "1 W/m^3"}),
                                "physics.heat.heat_source_density.stack.top", "E-SELECTION-UNKNOWN",
                                "no meshed region of that name; expected one of Si, Si (top), SiO2, via"),
    "transient window form": (lambda: _transient(heat_source_window=[None, "1 ms"]),
                              "physics.heat.heat_source_window[0]", "E-VALUE-FORM",
                              'a source window is [t_on, t_off], both times, for example ["1 s", "3 s"]'),
    "transient face": (lambda: _transient(inward_heat_flux={"via.side": "1 W/m^2"}),
                       "physics.heat.inward_heat_flux.via.side", "E-SELECTION-UNKNOWN", "via.side selects no face"),
}


@pytest.mark.parametrize("case", list(PATH_ONCE))
def test_a_coded_refusal_names_its_path_once(case):
    build, path, code, message = PATH_ONCE[case]
    err, line = _line(build())
    assert (err.code, err.path) == (code, path)
    assert line == f"{path}: {message} ({code})"


@pytest.mark.parametrize("kind, data, key, words, region", [
    ("thermal.transient3d", lambda: kt.card(), "volumetric_heat_capacity", "Volumetric heat capacity", " (region via)"),
    ("thermal.steady3d", lambda: ks.e1(via=True), "thermal_conductivity", "Thermal conductivity", " (region via)"),
])
def test_a_missing_property_has_one_form(kind, data, key, words, region):
    doc = data()
    material = "Cu" if kind == "thermal.transient3d" else "cu"
    doc["materials"][material].pop(key)
    err, line = _line(doc)
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", f"materials.{material}.{key}")
    assert err.diagnostics[0].message == f"{words} is missing for {material}{region}; {kind} needs it."


def test_a_missing_property_names_no_region_when_it_is_the_material_s_name():
    data = kt.e1()
    data["materials"]["core"].pop("volumetric_heat_capacity")
    err, _ = _line(data)
    assert err.diagnostics[0].message == "Volumetric heat capacity is missing for core; thermal.transient3d needs it."


def test_fixed_temperatures_that_share_nodes_are_named_by_key_and_value():
    data = _steady({"prescribed_temperature": {"z0": "300 K", "domain.x0": "310 K"}})
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.heat.prescribed_temperature.domain.x0")
    assert str(err.value) == ("physics.heat.prescribed_temperature.domain.x0: z0 and domain.x0 share nodes and fix "
                              "them at 300 K and 310 K; choose faces that do not touch, or give both the same "
                              "temperature.")
    (line,) = error_lines(err.value.diagnostics)
    assert line.count("physics.heat.prescribed_temperature.domain.x0") == 1


@pytest.mark.parametrize("label", ["Fixed temperature", "Heat flux", "Convection"])
def test_an_inner_face_ends_its_sentence(label):
    key = {"Fixed temperature": "prescribed_temperature", "Heat flux": "inward_heat_flux",
           "Convection": "convection"}[label]
    value = {"Fixed temperature": "300 K", "Heat flux": "1 W/m^2",
             "Convection": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}[label]
    physics = {"prescribed_temperature": {"z0": "300 K"}}
    physics.setdefault(key, {})["via.z0"] = value
    data = kt.card()
    data["physics"]["heat"].update(physics)
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    assert str(err.value) == f"{label} needs an outer face; via.z0 is inside."


@pytest.mark.parametrize("nodes, refused", [(100_000, False), (100_001, True)])
def test_the_size_limit_is_exact(nodes, refused):
    """B3, a regression guard: 200 times x 100,000 nodes is exactly the limit and is accepted;
    100,001 nodes give 20,000,200 values and are refused."""
    doc = SimpleNamespace(si={"study": {"time": [0.0] * 200}})
    mesh = SimpleNamespace(num_nodes=nodes)
    if not refused:
        tt.check_size(doc, mesh)
        return
    with pytest.raises(DocumentError) as err:
        tt.check_size(doc, mesh)
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "study.time")
    assert str(err.value) == ("200 times × 100,001 nodes = 20,000,200 temperature values; the limit is 20,000,000. "
                              "Use fewer study times or a larger mesh.element_size.")


def _joule_docs():
    import test_joule_steady3d as kj
    return kj.layered(), kj.layered(via=True)


@pytest.mark.parametrize("solve, builder, docs", [
    ("solve_thermal3d", "build_thermal3d_mesh", lambda: (ks.e1(0.8), ks.e1(0.8, via=True))),
    ("solve_transient_thermal3d", "build_thermal3d_mesh", lambda: (kt.e1(), kt.card())),
    ("solve_joule3d", "build_joule3d_mesh", _joule_docs),
])
def test_a_mesh_of_the_other_route_names_the_builder_of_the_kind(solve, builder, docs):
    """S4: each kind names its own exported mesh builder, for both directions of the route mismatch."""
    slab, via = docs()
    for doc, mesh in ((slab, via), (via, slab)):
        with pytest.raises(DocumentError) as err:
            getattr(simcase, solve)(Document.from_dict(copy.deepcopy(doc)),
                                    getattr(simcase, builder)(copy.deepcopy(mesh)), verbose=False)
        name = str(err.value).split("(", 1)[1].split(")", 1)[0]
        assert name == builder and name in simcase.__all__, name


def test_accept_takes_the_builder_name_from_its_caller():
    with pytest.raises(DocumentError) as err:
        t3._accept(Document.from_dict(ks.e1(0.8)), build_thermal3d_mesh(ks.e1(0.8, via=True)), builder="build_x")
    assert "(build_x)" in str(err.value)


def test_summary_lines_print_plain_names_and_values():
    data = _steady({"prescribed_temperature": {"z0": "300 K", "domain.x1": "301 K"}})
    lines = Document.from_dict(data).summary().splitlines()
    assert "  prescribed_temperature z0 300 K, domain.x1 301 K; other exterior faces insulated" in lines
    data = kt.card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                            "prescribed_temperature": {"z0": "300 K"},
                            "convection": {"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                  "ambient_temperature": "300 K"}},
                            "heat_source_density": {"Si (top)": "1e12 W/m^3"},
                            "heat_source_window": ["0.0001 s", "0.0005 s"]})
    lines = Document.from_dict(data).summary().splitlines()
    assert "  prescribed_temperature z0 300 K; inward_heat_flux or convection on z1; other exterior faces insulated" \
        in lines
    assert "  heat_source_density given, on from 0.0001 s to 0.0005 s" in lines
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        run(Document.from_dict(data), verbose=True)
    (line,) = [x for x in buf.getvalue().splitlines() if x.startswith("transient heat:")]
    assert line == ("transient heat: 5 times, 1551 nodes; temperature 300 K to 476.519 K; stored heat 0.012164 J to "
                    "0.0135949 J")


@pytest.mark.parametrize("kind", ["thermal.steady3d", "thermal.transient3d", "joule.steady3d"])
def test_an_element_size_too_small_for_the_footprint_mesh_is_refused_at_its_path(kind):
    """The shared extrude helper meshes the footprint first; at 1e-12 m the mesher passes its point limit (a size
    under about 0.5 pm is refused before that, as not positive, by the size check every mesh route shares).
    That was a bare MeshSizeLimitError with no code or path."""
    import test_joule_steady3d as kj
    data = {"thermal.steady3d": ks.e1, "thermal.transient3d": kt.e1, "joule.steady3d": kj.layered}[kind]()
    data["mesh"]["element_size"] = "1e-12 m"
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "mesh.element_size")
    assert str(err.value) == ("mesh.element_size: at this element size the footprint mesh of component pkg needs more "
                              "than 300,000 points, the mesher's limit; use a larger mesh.element_size.")


def test_the_extrude_count_refusal_names_its_path_once_with_separated_numbers():
    """S1: the extrude route's count refusal (exact count after the footprint mesh, and the lower bound
    before it) is rendered with its path once, without a repr and with the numbers separated."""
    from simcase import GeometryError, estimate_mesh3d
    data = ks.e1(0.14)
    data["mesh"]["element_count_limit"] = 700000
    with pytest.raises(GeometryError) as err:
        build_thermal3d_mesh(copy.deepcopy(data))
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "mesh.element_count_limit")
    (line,) = error_lines(err.value.diagnostics)
    assert line == ("mesh.element_count_limit: component pkg: 983,040 tetrahedra on the extrude route (3 x footprint "
                    "triangles x sub-layers); the limit is 700,000. Use a larger mesh.element_size or raise "
                    "mesh.element_count_limit. (E-MESH-ESTIMATE)")
    with pytest.raises(GeometryError) as err:
        estimate_mesh3d(ks.e1(0.01))
    assert str(err.value).startswith("component pkg: at least ")
    assert str(err.value).endswith(" tetrahedra on the extrude route (3 x footprint triangles x sub-layers); the limit "
                                   "is 600,000. Use a larger mesh.element_size or raise mesh.element_count_limit.")


@pytest.mark.parametrize("data, path", [
    (lambda: ks.e1(), "physics.heat.prescribed_temperature.top"),
    (lambda: kt.e1(), "physics.heat.prescribed_temperature.top"),
])
def test_an_insulated_boundary_is_named_without_quotes(data, path):
    """S2(b): I-DEFAULT-BOUNDARY names the tag plainly in both heat kinds."""
    doc = Document.from_dict(data())
    doc.validate()
    (d,) = [x for x in doc.diagnostics if x.code == "I-DEFAULT-BOUNDARY" and x.path == path]
    assert d.message == "boundary top has no condition: it is insulated"


def test_a_mesh_of_another_component_is_named_without_quotes():
    """S2(c): the mesh-of-another-component refusal names the component plainly (E-CONTRACT, its path first)."""
    a = ks.e1(0.8, via=True)
    b = copy.deepcopy(a)
    b["geometry"]["components"] = {"other": b["geometry"]["components"]["pkg"]}
    with pytest.raises(DocumentError) as err:
        solve_thermal3d(Document.from_dict(a), build_thermal3d_mesh(b), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "geometry.components.pkg")
    assert str(err.value) == "geometry.components.pkg: the mesh is of component other"


@pytest.mark.parametrize("raised, code, path, words", [
    ("MeshingError('refinement did not converge in 80 rounds')", "E-CONTRACT", "mesh.element_size",
     "mesh.element_size: the footprint mesh of component pkg could not be built at this element size "
     "(refinement did not converge in 80 rounds); try another mesh.element_size."),
    ("MeshInputError('a region is not closed')", "E-CONTRACT", "geometry.components.pkg",
     "geometry.components.pkg: the footprint of component pkg is not a valid mesh input (a region is not "
     "closed)."),
])
def test_the_footprint_mesher_s_other_errors_are_refused_with_a_code(monkeypatch, raised, code, path, words):
    """S8: meshine's own errors inside the footprint mesh (injected; no document is known to reach them)."""
    import meshine

    def fail(*args, **kwargs):
        raise eval(raised, vars(meshine))
    monkeypatch.setattr(meshine, "generate", fail)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(ks.e1()), verbose=False)
    assert (err.value.code, err.value.path) == (code, path)
    assert str(err.value) == words


def test_a_memory_error_in_the_footprint_mesh_is_not_caught(monkeypatch):
    import meshine

    def fail(*args, **kwargs):
        raise MemoryError()
    monkeypatch.setattr(meshine, "generate", fail)
    with pytest.raises(MemoryError):
        run(Document.from_dict(ks.e1()), verbose=False)


# ----------------------------------------------------------------------------- joule.steady3d follows the same words

def _jl(**over):
    import test_joule_steady3d as kj
    d = kj.layered(via=over.pop("via", False))
    d["physics"]["joule"].update(over)
    return d


def _jl_without(material, key, via=False):
    import test_joule_steady3d as kj
    d = kj.layered(via=via)
    d["materials"][material].pop(key)
    return d


JOULE_LINES = {
    "1 thermal conductivity": (lambda: _jl_without("lower", "thermal_conductivity"),
                               "materials.lower.thermal_conductivity: Thermal conductivity is missing for lower; "
                               "joule.steady3d needs it. (E-PROPERTY-MISSING)"),
    "1 region differs": (lambda: _jl_without("cu", "thermal_conductivity", via=True),
                         "materials.cu.thermal_conductivity: Thermal conductivity is missing for cu (region via); "
                         "joule.steady3d needs it. (E-PROPERTY-MISSING)"),
    "2 electrical conductivity": (lambda: _jl_without("lower", "electrical_conductivity"),
                                  "materials.lower.electrical_conductivity: Electrical conductivity is missing for "
                                  "lower; joule.steady3d needs it (an insulator takes a small positive value). "
                                  "(E-PROPERTY-MISSING)"),
    "4 extrude tag": (lambda: _jl(prescribed_electric_potential={"lid": "1 V", "z1": "0 V"}),
                      "physics.joule.prescribed_electric_potential.lid: no tag of that name on the extrude route; "
                      "expected one of left, right, bottom, top, z0, z1 (E-SELECTION-UNKNOWN)"),
    "5 element size": (lambda: {**_jl(), "mesh": {}},
                       'mesh.element_size: required by joule.steady3d (for example "0.5 mm") (E-KEY-MISSING)'),
    "A3 no heat condition": (lambda: _jl(prescribed_temperature={}),
                             "physics.joule.prescribed_temperature: a steady Joule document needs a prescribed "
                             "temperature or a positive convection coefficient on an outer face; a fully insulated "
                             "body has no steady state (E-KEY-MISSING)"),
}


@pytest.mark.parametrize("case", list(JOULE_LINES))
def test_joule_refusals_follow_the_same_words(case):
    build, line = JOULE_LINES[case]
    _, got = _line(build())
    assert got == line


def test_joule_insulated_boundaries_and_summary_are_plain():
    doc = Document.from_dict(_jl())
    doc.validate()
    messages = {d.path: d.message for d in doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY"}
    assert messages["physics.joule.prescribed_electric_potential.bottom"] == \
        "boundary bottom has no fixed potential: it is electrically insulating"
    assert messages["physics.joule.prescribed_temperature.bottom"] == \
        "boundary bottom has no heat condition: it is thermally insulated"
    lines = doc.summary().splitlines()
    assert "  prescribed_electric_potential z0 1 V, z1 0 V" in lines
    assert "  prescribed_temperature z0 300 K" in lines
    conv = Document.from_dict(_jl(convection={"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                     "ambient_temperature": "300 K"}}))
    conv.validate()
    assert "  convection on z1" in conv.summary().splitlines()


def test_joule_run_lines_have_six_significant_digits():
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        run(Document.from_dict(_jl()), verbose=True)
    lines = buf.getvalue().splitlines()
    assert "temperature: 300 K to 300.024 K" in lines
    assert "inward_current z0 0.00188679 A, z1 -0.00188679 A" in lines
    assert "joule_power 0.00188679 W; inward_electric_power 0.00188679 W" in lines


def test_joule_terminals_sharing_nodes_name_their_path():
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(_jl(prescribed_electric_potential={"z0": "1 V", "left": "0 V"})), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.joule.prescribed_electric_potential.left")
    assert str(err.value) == ("physics.joule.prescribed_electric_potential.left: z0 and left share nodes; choose faces "
                              "that do not touch.")
