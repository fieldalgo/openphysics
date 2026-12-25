# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A 3d component meshed through meshloom, when meshloom is not installed (it is no simcase dependency).

``build_mesh3d``, ``estimate_mesh3d`` and the 3D run kinds raised a bare ``ModuleNotFoundError`` on all three
meshloom routes (a builder shape, general cylinders and spheres, boxes); only the display refused by name.
They now refuse by name, as the display does: ``E-CONTRACT`` at the component.

Gates (registered 2026-12-07, before the fix), meshloom made unimportable in the process:
- G1: for a builder via (C4), a general void sphere and a box, ``build_mesh3d`` and ``run`` refuse with
  ``E-CONTRACT`` at ``geometry.components.c`` in the words below; ``estimate_mesh3d`` too on the builder and
  general routes (they sample with meshloom); on the box route it still counts (it samples nothing);
  Studio's check and view answer 200, never 500, and the check's mesh part carries the same refusal;
  a plain box's refusal also gives the ``layers`` feature that runs without meshloom, and ``simcase validate``
  warns (``W-MESHER-MISSING``) with exit 0;
- G2: with meshloom installed nothing changes (the existing builder, general and box tests).
"""

import copy
import importlib.machinery
import json
import sys
import types
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, registry, run
from simcase.cli import main
from simcase.geometry_document import GeometryError
from simcase.geometry_engine3d import BACKGROUND_TYPES, build_mesh3d, layers_hint, mesher_missing

WORDS = ("component 'c': meshing it needs meshloom, which is not installed "
         "(build it from source: packages/meshloom of github.com/fieldalgo/openphysics)")
# a body of boxes has a grid instead, and mechanics.thermoelastic3d solves the temperatures on it
WAY_OUT = {"box": (". The temperatures of a body of boxes need no meshloom as mechanics.thermoelastic3d on a grid of hexahedra: "
                   '"mesh": {"element_type": "hexahedron", ...} and "element_order": 2 in the physics entry; '
                   "python -m simcase example circuit_board_cooling is one")}
VIA = {"name": "f0", "type": "cylinder", "cx": 3, "cy": 3, "r": 0.5, "zmin": 0, "zmax": 5, "material": "cu"}
SPHERE = {"name": "f0", "type": "sphere", "cx": 3, "cy": 3, "cz": 2, "r": 0.5, "material": None}
BOX = {"name": "b", "type": "box", "xmin": 1, "xmax": 3, "ymin": 1, "ymax": 3, "zmin": 1, "zmax": 3, "material": "cu"}


def doc(feature):
    return {"openphysics": "0.3",
            "materials": {"air": {"thermal_conductivity": "0.03 W/(m K)"},
                          "cu": {"thermal_conductivity": "400 W/(m K)"}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 5},
                "background": {"material": "air"}, "features": [copy.deepcopy(feature)]}}},
            "physics": {"heat": {"type": "thermal.steady3d",
                                 "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}},
            "mesh": {"element_size": "0.8 mm"}}


DOCS = {"builder via": (VIA, "builder", True), "general void sphere": (SPHERE, "meshloom", True),
        "box": (BOX, "meshloom", False)}


@pytest.fixture
def no_meshloom(monkeypatch):
    monkeypatch.setitem(sys.modules, "meshloom", None)          # import meshloom -> ModuleNotFoundError


def _named(err, name):
    assert (err.code, err.path, str(err).split(" (E-")[0]) == ("E-CONTRACT", "geometry.components.c", WORDS + WAY_OUT.get(name, ""))


@pytest.mark.parametrize("name", list(DOCS))
def test_build_and_run_refuse_by_name(no_meshloom, name):
    feature, route, _ = DOCS[name]
    assert simcase.mesh3d_route(doc(feature)) == route
    with pytest.raises(GeometryError) as err:
        build_mesh3d(doc(feature))
    _named(err.value, name)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc(feature)), verbose=False)
    _named(err.value, name)


@pytest.mark.parametrize("name", list(DOCS))
def test_the_estimate_refuses_by_name_where_it_samples(no_meshloom, name):
    feature, _, samples = DOCS[name]
    if not samples:
        assert simcase.estimate_mesh3d(doc(feature)).tetrahedra > 0
        return
    with pytest.raises(GeometryError) as err:
        simcase.estimate_mesh3d(doc(feature))
    _named(err.value, name)


@pytest.mark.parametrize("name", list(DOCS))
def test_studio_s_check_and_view_answer(no_meshloom, name):
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    feature, _, _ = DOCS[name]
    model3d_api.clear_display_cache()
    with TestClient(app, raise_server_exceptions=False) as client:
        check = client.post("/api/model3d/check", json={"doc": doc(feature), "component": "c"})
        view = client.post("/api/model3d/display", json={"doc": doc(feature), "component": "c"})
    assert check.status_code == view.status_code == 200, (check.text, view.text)
    body = check.json()
    if not body["ok"]:                          # the display's own refusal (general shapes draw through meshloom)
        assert body["code"] == "E-CONTRACT" and "needs meshloom, which is not installed" in body["refused"]
        assert view.json()["ok"] is False
        return
    mesh = body["mesh"]
    # every route here meshes through meshloom, so the check refuses the mesh in the run's words before Run, the box
    # too, whose estimate alone counts without meshloom (test_the_estimate_refuses_by_name_where_it_samples)
    assert (mesh["ok"], mesh["code"], mesh["path"], mesh["refused"]) == (
        False, "E-CONTRACT", "geometry.components.c", WORDS + WAY_OUT.get(name, ""))


# ---- validate's warning and the way out for a plain box ------------------------------------------------------------

def plain_box(**component):
    d = doc(BOX)
    d["geometry"]["components"]["c"].update({"features": [], **component})
    d["physics"]["heat"] = {"type": "thermal.steady3d", "prescribed_temperature": {"x0": "300 K", "x1": "301 K"}}
    return d


def _validate(tmp_path, capsys, document, *flags):
    path = tmp_path / "model.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    code = main(["validate", str(path), *flags])
    return code, capsys.readouterr().out


def test_the_refusal_of_a_plain_box_gives_layers_that_run(no_meshloom):
    """The hint's own JSON and side names, put into the document, run without meshloom and give the 1D answer."""
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(plain_box()), verbose=False)
    text = str(err.value)
    assert WORDS in text and "left, right, bottom and top instead of x0, x1, y0 and y1" in text
    written = json.loads("{" + text[text.index('"background"'):text.index(". Its sides")] + "}")
    d = plain_box(**written)
    d["physics"]["heat"]["prescribed_temperature"] = {"left": "300 K", "right": "301 K"}
    result = run(Document.from_dict(d), verbose=False)
    x, t = result.arrays()["node_coordinates"][:, 0], result.arrays()["temperature"]
    assert abs(t - (300 + x / 0.01)).max() < 1e-9
    assert result.summary()["region_names"] == ["air"]


@pytest.mark.parametrize("change", ["feature", "void background", "boundary tag"])
def test_no_layers_hint_where_layers_would_not_do(no_meshloom, change):
    d = {"feature": doc(BOX), "void background": plain_box(background={"material": None}),
         "boundary tag": plain_box(boundary_tags=[{"name": "hot", "of": ["x0"]}])}[change]
    comp = types.SimpleNamespace(**{"background": {}, "features": [], "selections": {}, "boundary_tags": [],
                                    **d["geometry"]["components"]["c"]})
    assert layers_hint(comp) == ""


@pytest.mark.parametrize("name", ["box", "plain box"])
def test_validate_warns_and_still_exits_0(no_meshloom, tmp_path, capsys, name):
    d = doc(BOX) if name == "box" else plain_box()
    code, out = _validate(tmp_path, capsys, d)
    assert code == 0 and "warning W-MESHER-MISSING at geometry.components.c" in out
    assert ("one layers feature" in out) is (name == "plain box")
    code, out = _validate(tmp_path, capsys, d, "--json")
    report = json.loads(out)
    assert code == 0 and report["valid"] is True
    assert [x["path"] for x in report["diagnostics"] if x["code"] == "W-MESHER-MISSING"] == ["geometry.components.c"]


def test_validate_does_not_warn_without_need(no_meshloom, monkeypatch, tmp_path, capsys):
    layers = plain_box(background={"material": None}, features=[
        {"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "body", "thickness": 5, "material": "cu"}]}])
    layers["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "z1": "301 K"}
    assert "W-MESHER-MISSING" not in _validate(tmp_path, capsys, layers)[1]
    monkeypatch.setitem(sys.modules, "meshloom", types.ModuleType("meshloom"))
    sys.modules["meshloom"].__spec__ = importlib.machinery.ModuleSpec("meshloom", None)
    assert "W-MESHER-MISSING" not in _validate(tmp_path, capsys, plain_box())[1]


# ---- the hint, for every type that gives it ------------------------------------------------------------------------

SIDES = {"x0": "left", "x1": "right", "y0": "bottom", "y1": "top"}
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
MATTER = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3",
          "thermal_conductivity": "45 W/(m K)", "volumetric_heat_capacity": "3.6e6 J/(m^3 K)",
          "linear_expansion_coefficient": "12 ppm/K", "electrical_conductivity": "1e6 S/m",
          "relative_permittivity": 4, "relative_permeability": 1}
MOISTURE = {"diffusion_coefficient": "1e-12 m^2/s", "saturated_moisture_concentration": "4 kg/m^3",
            "hygroscopic_expansion_coefficient": "2e-4 m^3/kg"}
HELD = {"prescribed_temperature": {"x0": "300 K"}}
RAYS = {"releases": {"beam": {"ray_direction": [0, 0, 1], "grid": {
    "origin": ["1 mm", "1 mm", "0.5 mm"], "first_edge": ["1 mm", "0 mm", "0 mm"], "second_edge": ["0 mm", "1 mm", "0 mm"],
    "counts": [2, 2]}}}}
COIL = {"coils": {"solenoid": {"type": "solenoid", "center": ["5 mm", "5 mm"], "inner_radius": "2 mm",
                               "outer_radius": "3 mm", "zmin": "1 mm", "zmax": "4 mm", "turns": 10, "current": "1 A"}}}
WET = {"initial_relative_humidity": 0, "prescribed_relative_humidity": {"x0": "85 %"}}
TIMES = {"study": {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2]}}}
#: a plain box of one material for each type without a shipped one-layer document: (its entry, more of the document)
ENTRIES = {
    "thermal.steady3d": (HELD, {}),
    "thermal.transient3d": ({**HELD, "initial_temperature": "300 K"}, TIMES),
    "thermal.state_space3d": ({"initial_temperature": "300 K",
                               "inputs": {"heat": {"type": "heat_rate", "region": "background"},
                                          "coolant": {"type": "ambient_temperature", "boundary": "x0", "start": "300 K",
                                                      "heat_transfer_coefficient": "500 W/(m^2 K)"}},
                               "outputs": {"mean": {"type": "mean_temperature", "region": "background"}},
                               "time_range": ["0.1 s", "1000 s"]}, {}),
    "joule.steady3d": ({**HELD, "prescribed_electric_potential": {"x0": "0 V", "x1": "1 V"}}, {}),
    "joule.transient3d": ({**HELD, "initial_temperature": "300 K",
                           "prescribed_electric_potential": {"x0": "0 V", "x1": "1 V"},
                           "iteration": {"temperature_tolerance": "1e-8 K"}}, TIMES),
    "mechanics.elasticity3d": ({"supports": {"x0": "fixed"}, "gauge_pressure": {"x1": "1 MPa"}}, {}),
    "mechanics.modes3d": ({"supports": {"x0": "fixed"}, "mode_count": 1}, {}),
    "mechanics.thermoelastic3d": ({**HELD, "supports": {"x0": "fixed"}, "stress_free_temperature": "300 K"}, {}),
    "mechanics.transient_thermoelastic3d": ({**HELD, "supports": {"x0": "fixed"}, "stress_free_temperature": "300 K",
                                             "initial_temperature": "300 K"}, TIMES),
    "moisture.transient3d": (WET, TIMES),
    "mechanics.hygrothermal3d": ({**WET, "supports": {"x0": "fixed"}}, TIMES),
    "em.magnetostatics3d": (COIL, {}),
    "em.eddy_current3d": ({**COIL, "frequency": "50 Hz"}, {}),
    "em.induction_heating3d": ({**COIL, **HELD, "frequency": "50 Hz"}, {}),
    "em.transient_eddy3d": (COIL, TIMES),
    "em.moving_conductor3d": ({"motion": {"slab": {"region": "background",
                                                   "translation": {"velocity": ["1 m/s", "0 m/s", "0 m/s"]}}},
                               "applied_flux_density": ["0 T", "0 T", "1 mT"], "flux_walls": ["z0", "z1"]}, {}),
    "em.electrostatics3d": ({"prescribed_electric_potential": {"x0": "0 V", "x1": "1 V"}}, {}),
    "em.transient_electroquasistatic3d": ({"prescribed_electric_potential": {"x0": "0 V", "x1": "1 V"}}, TIMES),
    "em.electroquasistatic3d": ({"prescribed_electric_potential": {"x0": "0 V", "x1": "1 V"}, "frequency": "50 Hz"}, {}),
    "em.rays3d": (RAYS, {}),
    "thermal.phase_change3d": ({"initial_temperature": "300 K",
                                "prescribed_temperature": {"x0": {"unit": "K", "values": [300, 330, 330]}}}, TIMES),
}
#: no plain box of one material: two materials (a unit cell with an inclusion) or two bodies needed, no 3d component, or a
#: sector of a wheel, extruded from a footprint; or a type that needs no meshloom, as it lays its own grid on the box (flow.mhd3d)
NOT_A_PLAIN_BOX = {"mechanics.vibroacoustic3d", "piezoelectric.static3d", "mechanics.shell3d", "mechanics.frame3d",
                   "mechanics.frame_modes3d", "mechanics.frame_buckling3d", "mechanics.frame_large_displacement3d",
                   "mechanics.shell_large_displacement3d", "mechanics.cohesive3d",
                   "mechanics.homogenization3d", "thermal.homogenization3d",
                   "thermal.conjugate3d", "flow.mhd3d", "mechanics.cyclic_modes3d",
                   "mechanics.cyclic_elasticity3d", "mechanics.shell_modes3d", "mechanics.shell_buckling3d"}
#: a plain box that the run meshes itself: no mesher is missing
OWN_MESH = {"mechanics.crack3d"}


def _renamed(value, names):
    if isinstance(value, dict):
        return {names.get(k, k): _renamed(v, names) for k, v in value.items()}
    if isinstance(value, str):   # a side named as a value, such as a contact's boundary
        return names.get(value, value)
    return [_renamed(v, names) for v in value] if isinstance(value, list) else value


def _plain_boxes():
    """{type: a document whose 3d component is one material filling its domain}, without ``NOT_A_PLAIN_BOX``."""
    found = {}
    for type_, (entry, more) in ENTRIES.items():
        d = plain_box(background={"material": "steel"})
        matter = {**MATTER, **MOISTURE} if "initial_relative_humidity" in entry else dict(MATTER)
        if type_ == "em.rays3d":
            matter = {"refractive_index": 1.5, "source": "document value"}
        if type_ == "thermal.phase_change3d":
            phase = {"thermal_conductivity": "0.2 W/(m K)", "volumetric_heat_capacity": "2e6 J/(m^3 K)"}
            matter = {"source": "document values", "phase_change": {
                "solid": phase, "liquid": phase, "volumetric_latent_heat": "1.5e8 J/m^3", "melting_temperature": "310 K"}}
        found[type_] = {**d, "materials": {"steel": matter}, "physics": {"p": {"type": type_, **entry}}, **more}
    for path in sorted(EXAMPLES.glob("*.json")):
        d = json.loads(path.read_text(encoding="utf-8"))
        comps = [c for c in (d["geometry"].get("components") or {}).values() if c.get("dimension") == "3d"]
        if len(comps) != 1 or comps[0].get("selections"):
            continue
        if not comps[0].get("features") and comps[0].get("background", {}).get("material"):  # already a plain box
            comps[0]["features"] = []
            d["physics"] = _renamed(d["physics"], {v: k for k, v in SIDES.items()})
            found.setdefault(next(iter(d["physics"].values()))["type"], d)
            continue
        if [f["type"] for f in comps[0].get("features", [])] != ["layers"]:
            continue
        layers = comps[0]["features"][0]["layers"]
        if len(layers) == 1 and "material" in layers[0] and layers[0]["thickness"] == comps[0]["domain"]["zmax"] - comps[0]["domain"]["zmin"]:
            comps[0].update(background={"material": layers[0]["material"]}, features=[])
            # the one region is then the background: a condition keyed by the layer's region follows it
            names = {v: k for k, v in SIDES.items()} | {layers[0].get("name", layers[0]["material"]): "background"}
            d["physics"] = _renamed(d["physics"], names)
            found.setdefault(next(iter(d["physics"].values()))["type"], d)
    return {type_: d for type_, d in found.items() if type_ not in NOT_A_PLAIN_BOX}


BOXES = _plain_boxes()


def test_the_boxes_cover_the_3d_types():
    types_3d = {t for kind in registry.kinds() for t in kind.types if t.endswith("3d")}
    assert set(BOXES) | NOT_A_PLAIN_BOX | BACKGROUND_TYPES == types_3d
    assert OWN_MESH <= set(BOXES)


@pytest.mark.parametrize("type_", sorted(OWN_MESH))
def test_a_type_that_meshes_itself_misses_no_mesher(no_meshloom, type_):
    assert mesher_missing(Document.from_dict(copy.deepcopy(BOXES[type_]))) == []


@pytest.mark.parametrize("type_", sorted(set(BOXES) - OWN_MESH))
def test_a_document_changed_as_the_hint_says_is_accepted(no_meshloom, type_):
    d = copy.deepcopy(BOXES[type_])
    (warning,) = mesher_missing(Document.from_dict(d))
    text = warning.message
    written = json.loads("{" + text[text.index('"background"'):text.index(". Its sides")] + "}")
    next(iter(d["geometry"]["components"].values())).update(written)
    layer = written["features"][0]["layers"][0]   # the box's region is then named by the layer's material
    d["physics"] = _renamed(d["physics"], SIDES | {"background": layer["material"]})
    assert mesher_missing(Document.from_dict(d)) == []


def test_a_type_with_its_own_grid_runs_without_meshloom(no_meshloom, tmp_path, capsys):
    """flow.mhd3d lays its own grid: validate does not say that run will refuse it, and run does not."""
    d = json.loads((EXAMPLES / "mhd_magnet_exit3d.json").read_text(encoding="utf-8"))
    code, out = _validate(tmp_path, capsys, d)
    assert code == 0 and "W-MESHER-MISSING" not in out
    assert run(Document.from_dict(d), verbose=False) is not None


def test_the_types_that_need_a_background_get_no_hint(no_meshloom, tmp_path, capsys):
    guide = json.loads((EXAMPLES / "em_driven3d_dielectric_slab.json").read_text(encoding="utf-8"))
    comp = next(iter(guide["geometry"]["components"].values()))
    comp["features"] = []
    comp.pop("selections")
    guide["physics"]["guide"]["ports"] = ["z0", "z1"]
    code, out = _validate(tmp_path, capsys, guide)
    assert code == 0 and "W-MESHER-MISSING" in out and "layers feature" not in out
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(guide), verbose=False)
    assert "needs meshloom" in str(err.value) and "layers feature" not in str(err.value)
    comp["background"] = {"material": None}                       # what the hint would have asked for
    with pytest.raises(DocumentError):
        Document.from_dict(guide)
