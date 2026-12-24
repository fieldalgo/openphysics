# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``radiation`` and ``natural_convection`` on the steady heat kinds (thermal.steady2d, thermal.steady3d).

Registered on 2026-12-07 before the results:

- B1: on every route (rectangle, planar regions, axisymmetric regions, steady3d) a document with radiation
  only, natural convection only, and both with convection runs to the same temperature, heat rates and Newton
  record (``np.array_equal``) as galerkin called directly on the same mesh with the converted inputs
  (h0 = h_ref / dT_ref**n).
- B2: a document with the new keys reads, writes (model.json, canonical JSON) and reads again to the same
  canonical JSON and SI values.
- B4: the unit spellings, with the diagnostic codes physmat gives (checked on the base before the code).
- B5: the refusals, by code, path and words.

B3 (every repository document reads as on the base, and results without the new keys keep their bytes) is
checked by comparing the two checkouts; the slot table rows of the other kinds are checked here.
"""

import copy
import json
import pathlib
from importlib import resources

import numpy as np
import pytest

from simcase import Document, DocumentError, run

ROOT = pathlib.Path(__file__).resolve().parents[2]
RADIATION = {"emissivity": 0.8, "ambient_temperature": "300 K"}
NATURAL = {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "300 K"}
CONVECTION = {"heat_transfer_coefficient": "4 W/(m^2 K)", "ambient_temperature": "290 K"}
VARIANTS = {"radiation": {"radiation": RADIATION},
            "natural": {"natural_convection": NATURAL},
            "both+convection": {"radiation": RADIATION, "natural_convection": NATURAL, "convection": CONVECTION}}


def rectangle(tag_keys):
    data = json.loads((ROOT / "examples/simcase/thermal_boundary.json").read_text(encoding="utf-8"))
    p = data["physics"]["heat1"]
    p.pop("convection"), p.pop("inward_heat_flux")
    for key, value in tag_keys.items():
        p[key] = {"right": copy.deepcopy(value)}
    return data


def regions(tag_keys):
    data = json.loads((ROOT / "examples/simcase/thermal_regions.json").read_text(encoding="utf-8"))
    p = data["physics"]["heat1"]
    tag = next(iter(p["convection"]))
    p.pop("convection")
    for key, value in tag_keys.items():
        p[key] = {tag: copy.deepcopy(value)}
    return data


def axisymmetric(tag_keys):
    from test_thermal_axisymmetric_regions import cylinder
    return cylinder(radius_mm=3.0, length_mm=1.0, size_mm=0.2, dirichlet={"bottom": 300.0},
                    **{key: {"right": copy.deepcopy(value)} for key, value in tag_keys.items()})


def plate3d(tag_keys):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 1},
            "background": {"material": None},
            "features": [{"name": "stack", "type": "layers", "z0": 0,
                          "layers": [{"name": "p", "thickness": 1, "material": "p"}]}]}
    return {"openphysics": "0.3", "name": "plate", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"p": {"thermal_conductivity": "2 W/(m K)"}},
            "physics": {"h": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "350 K"},
                              **{key: {"z1": copy.deepcopy(value)} for key, value in tag_keys.items()}}},
            "mesh": {"element_size": "1 mm"}}


ROUTES = {"rectangle": rectangle, "regions": regions, "axisymmetric": axisymmetric, "steady3d": plate3d}


def _galerkin_inputs(tag_keys, tag):
    out = {}
    if "radiation" in tag_keys:
        out["radiation"] = {tag: (0.8, 300.0)}
    if "natural_convection" in tag_keys:
        out["natural_convection"] = {tag: (5.0 / 1.0 ** 0.25, 300.0, 0.25)}
    if "convection" in tag_keys:
        out["convection"] = {tag: (4.0, 290.0)}
    return out


def _direct(route, result, tag_keys):
    """galerkin on the run's own mesh with the converted inputs, written out here."""
    if route == "steady3d":
        from galerkin.thermal3d import solve_steady_heat_3d
        mesh = result.mesh
        fixed = {int(i): 350.0 for i in np.unique(mesh.tagged_faces["z0"])}
        return solve_steady_heat_3d(mesh, thermal_conductivity={"p": 2.0}, prescribed_temperature=fixed,
                                    heat_source_density=None, **_galerkin_inputs(tag_keys, "z1"))
    from galerkin.thermal import solve_steady_heat
    mesh = result.mesh
    fixed = dict(zip((int(i) for i in result.prescribed_node_ids), (float(t) for t in result.prescribed_temperature)))
    p = next(iter(result.doc.si["physics"].values()))
    tag = next(iter(p.get("radiation") or p.get("natural_convection")))
    if route == "rectangle":
        k, source = float(p["thermal_conductivity"]), float(p.get("heat_source_density") or 0.0)
    else:
        materials = result.doc.si["materials"]
        k = {r: float(materials[m]["thermal_conductivity"]) for r, m in result.region_materials.items()}
        q = p.get("heat_source_density")
        source = 0.0 if q is None else ({r: float(q.get(r, 0.0)) for r in mesh.region_names}
                                        if isinstance(q, dict) else float(q))
    return solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature=fixed, heat_source_density=source,
                             inward_heat_flux={}, coordinate_system="axisymmetric" if route == "axisymmetric" else
                             "cartesian", **_galerkin_inputs(tag_keys, tag))


def _fields(solution, planar):
    suffix = "_per_depth" if planar else ""
    names = ["generated_heat_rate", "reaction_heat_rate", "outward_radiative_heat_rate",
             "outward_natural_convective_heat_rate"]
    out = {"temperature": solution.temperature}
    for name in names:
        value = getattr(solution, name + suffix, None)
        if value is not None:
            out[name] = np.asarray(value)
    return out


@pytest.mark.parametrize("variant", list(VARIANTS))
@pytest.mark.parametrize("route", list(ROUTES))
def test_b1_the_kind_equals_galerkin_called_directly_bit_for_bit(route, variant):
    tag_keys = VARIANTS[variant]
    result = run(Document.from_dict(ROUTES[route](tag_keys)), verbose=False)
    direct = _direct(route, result, tag_keys)
    planar = route in ("rectangle", "regions")
    ours, theirs = _fields(result.solution, planar), _fields(direct, planar)
    assert set(ours) == set(theirs)
    for name in ours:
        assert np.array_equal(ours[name], theirs[name]), (route, variant, name)
    assert tuple(result.solution.newton_residuals) == tuple(direct.newton_residuals)


@pytest.mark.parametrize("route", list(ROUTES))
def test_b2_read_write_read_keeps_the_document(route):
    from simcase.thermal import model_bytes_03
    doc = Document.from_dict(ROUTES[route](VARIANTS["both+convection"]))
    doc.validate()
    again = Document.from_dict(json.loads(model_bytes_03(doc)))
    again.validate()
    assert again.canonical_json() == doc.canonical_json()
    assert again.si["physics"] == doc.si["physics"]


def test_b3_the_slot_table_gives_the_keys_only_to_their_kinds():
    # natural_convection: the two steady kinds; radiation: those, thermal.transient3d (constant values,
    # docs/packages/simcase/thermal_transient3d.md), thermal.phase_change3d
    # (docs/packages/simcase/thermal_phase_change3d.md) and mechanics.transient_thermoelastic3d, whose heat
    # step is that transient solve (docs/packages/simcase/mechanics_transient_thermoelastic3d.md)
    # A row that refuses the key by name (the homogenization kinds) gives it to nobody.
    table = json.loads(resources.files("simcase").joinpath("slot_table.json").read_text(encoding="utf-8"))
    slots = table["slots"] if isinstance(table, dict) and "slots" in table else table
    # a refusal row gives the key to no kind (thermal.buoyant2d refuses both by name); it must be a refusal
    refusals = [json.dumps(r) for r in slots if r.get("kind") == "refused"]
    for row in refusals:
        if ".natural_convection" in row or ".radiation" in row:
            assert '"code": "E-CONTRACT"' in row, row
    rows = [json.dumps(r) for r in slots if r.get("kind") != "refused"]
    assert rows
    for row in rows:
        if json.loads(row)["kind"] == "refused":
            continue
        if ".natural_convection" in row:
            assert "{thermal.steady2d}" in row or "{thermal.steady3d}" in row, row
        elif ".radiation" in row:
            assert any(f"{{{kind}}}" in row for kind in ("thermal.steady2d", "thermal.steady3d",
                                                          "thermal.transient3d", "thermal.phase_change3d",
                                                          "mechanics.transient_thermoelastic3d")), row


def _refused(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    e = err.value
    diagnostics = [(d.code, d.path) for d in (getattr(e, "diagnostics", None) or [])]
    return e.code, e.path, str(e), diagnostics


@pytest.mark.parametrize("value, code", [("50 %", "E-UNIT-NOT-ACCEPTED"), ("0.5", "E-UNIT-UNKNOWN")])
def test_b4_emissivity_spellings_are_refused_with_physmat_s_codes(value, code):
    data = regions({"radiation": {**RADIATION, "emissivity": value}})
    tag = next(iter(data["physics"]["heat1"]["radiation"]))
    _c, _p, _w, diagnostics = _refused(data)
    assert (code, f"physics.heat1.radiation.{tag}.emissivity") in diagnostics, diagnostics


def test_b4_unit_spellings_that_read():
    base = Document.from_dict(regions({"radiation": RADIATION, "natural_convection": NATURAL})).si["physics"]["heat1"]
    tag = next(iter(base["radiation"]))
    variants = {
        ("radiation", "emissivity"): (0.5, 0.5),
        ("radiation", "ambient_temperature"): ("25 degC", 298.15),
        ("natural_convection", "ambient_temperature"): ("25 °C", 298.15),
        ("natural_convection", "reference_temperature_difference"): ("1 K", 1.0),
        ("natural_convection", "heat_transfer_coefficient"): ("5 W/(m^2*K)", 5.0),
    }
    for (key, field), (text, si) in variants.items():
        entry = {"radiation": dict(RADIATION), "natural_convection": dict(NATURAL)}
        entry[key][field] = text
        p = Document.from_dict(regions(entry)).si["physics"]["heat1"]
        assert p[key][tag][field] == si, (key, field, text)
    assert base["natural_convection"][tag]["reference_temperature_difference"] == 1.0         # the default
    assert base["natural_convection"][tag]["exponent"] == 0.25                              # the default


def test_b4_a_celsius_temperature_difference_is_refused():
    _c, _p, _w, diagnostics = _refused(regions({"natural_convection": {**NATURAL,
                                                                       "reference_temperature_difference": "1 degC"}}))
    assert any(c == "E-DEGC-NOT-ABSOLUTE" and p.endswith("reference_temperature_difference") for c, p in diagnostics)


@pytest.mark.parametrize("route", list(ROUTES))
def test_b5_out_of_range_values_are_refused(route):
    cases = [
        ({"radiation": {**RADIATION, "emissivity": 1.5}}, ".radiation."),
        ({"natural_convection": {**NATURAL, "exponent": 1.5}}, ".natural_convection."),
        ({"natural_convection": {**NATURAL, "heat_transfer_coefficient": "-1 W/(m^2 K)"}}, ".natural_convection."),
        ({"natural_convection": {**NATURAL, "reference_temperature_difference": "0 K"}}, ".natural_convection."),
    ]
    for keys, where in cases:
        code, path, words, diagnostics = _refused(ROUTES[route](keys))
        print(f"B5 {route} {keys}: {code} {path} {diagnostics} {words}")
        assert code in ("E-DOMAIN",) or any(where in p for _c, p in diagnostics), (route, keys, code, path, diagnostics)


@pytest.mark.parametrize("route", ["rectangle", "regions", "steady3d"])
def test_b5_a_natural_key_on_a_fixed_name_is_refused(route):
    data = ROUTES[route]({"radiation": RADIATION})
    p = next(iter(data["physics"].values()))
    tag = next(iter(p["radiation"]))
    p["prescribed_temperature"] = {**p["prescribed_temperature"], tag: "310 K"}
    code, path, words, _d = _refused(data)
    print(f"B5 fixed {route}: {code} {path} {words}")
    assert code == "E-CONTRACT" and ("fully prescribed" in words or "fixed temperature" in words)


@pytest.mark.parametrize("key", ["radiation", "natural_convection"])
@pytest.mark.parametrize("route", list(ROUTES))
def test_b5_an_unknown_name_is_refused_as_convection_s_is(route, key):
    """The same code, path and words as an unknown convection name on the same route (registered)."""
    def refusal(group, value):
        data = ROUTES[route]({})
        next(iter(data["physics"].values()))[group] = {"nowhere": value}
        code, path, words, _d = _refused(data)
        return code, path.replace(group, "@"), words.replace(group, "@")
    ours = refusal(key, RADIATION if key == "radiation" else NATURAL)
    theirs = refusal("convection", CONVECTION)
    print(f"B5 unknown {route} {key}: {ours}")
    assert ours == theirs


def test_b5_radiation_with_a_prescribed_temperature_at_zero_kelvin_is_refused():
    data = regions({"radiation": RADIATION})
    p = data["physics"]["heat1"]
    side = next(iter(p["prescribed_temperature"]))
    p["prescribed_temperature"][side] = "0 K"
    code, path, words, _d = _refused(data)
    # the reader's own temperature range refuses it at the key, with or without radiation
    assert (code, path) == ("E-DOMAIN", f"physics.heat1.prescribed_temperature.{side}")


def test_b5_no_anchor_names_the_new_keys():
    data = regions({"radiation": {**RADIATION, "emissivity": 0.0}})
    data["physics"]["heat1"]["prescribed_temperature"] = {}
    code, path, words, _d = _refused(data)
    assert (code, path) == ("E-KEY-MISSING", "physics.heat1.prescribed_temperature")
    assert "positive radiation emissivity" in words


def test_b5_radiation_on_the_symmetry_axis_is_refused():
    data = axisymmetric({})
    data["physics"]["heat1"]["radiation"] = {"axis": RADIATION}
    code, path, words, _d = _refused(data)
    assert (code, path) == ("E-CONTRACT", "physics.heat1.radiation.axis") and "symmetry axis" in words


def test_b5_a_newton_failure_is_coded(monkeypatch):
    # the shared Newton loop given no iteration: it raises HeatNewtonError on the first residual
    import galerkin._heat_newton as hn
    import galerkin._natural_convection3d as nc3
    monkeypatch.setattr(nc3, "_newton", lambda *a, **k: hn.newton(*a, **{**k, "max_iterations": 0}))
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(regions({"natural_convection": NATURAL})), verbose=False)
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "physics.heat1")
    assert "does not converge" in str(err.value)


@pytest.mark.parametrize("kind, keys", [("thermal.transient2d", ("radiation", "natural_convection")),
                                       ("thermal.transient3d", ("natural_convection",))])
def test_b5_transient_kinds_still_refuse_the_keys(kind, keys):
    # thermal.transient3d takes radiation since docs/packages/simcase/thermal_transient3d.md#radiation
    table = json.loads(resources.files("simcase").joinpath("slot_table.json").read_text(encoding="utf-8"))
    rows = json.dumps(table)
    assert all(f"physics.*{{{kind}}}.{key}" not in rows for key in keys)


@pytest.mark.parametrize("route", list(ROUTES))
def test_results_name_the_new_rates_and_bump_the_format(route):
    result = run(Document.from_dict(ROUTES[route](VARIANTS["both+convection"])), verbose=False)
    s = result.summary()
    rate = "_per_depth" if route in ("rectangle", "regions") else ""
    assert f"outward_radiative_heat_rate{rate}" in s and f"outward_natural_convective_heat_rate{rate}" in s
    assert s["relative_conservation_residual"]["value"] <= 1e-10
    assert result.result_format.endswith(("-v3", "-v4", "-v5"))
    assert "radiation" in s and "natural_convection" in s


@pytest.mark.parametrize("key", ["radiation", "natural_convection"])
@pytest.mark.parametrize("route", list(ROUTES))
def test_an_empty_object_is_the_same_as_an_absent_key(route, key):
    """Added after the registration (found while writing the docs: an empty object stopped the 2D runs with
    an AttributeError). As ``convection: {}``, an empty object names no boundary: same format, summary keys
    and temperature as the document without it."""
    plain = run(Document.from_dict(ROUTES[route]({})), verbose=False)
    data = ROUTES[route]({})
    next(iter(data["physics"].values()))[key] = {}
    empty = run(Document.from_dict(data), verbose=False)
    assert empty.result_format == plain.result_format
    assert set(empty.summary()) == set(plain.summary())
    assert np.array_equal(np.asarray(empty.temperature), np.asarray(plain.temperature))


@pytest.mark.parametrize("key", ["radiation", "natural_convection"])
def test_b5_a_natural_key_on_faces_a_fixed_name_holds_is_refused_on_the_mesh(key):
    """B5 (registered): different names, the same faces. The box fills the domain, so b.x1 is x1."""
    from test_thermal3d_convection import box
    data = box({"prescribed_temperature": {"x0": "300 K", "x1": "310 K"},
                key: {"b.x1": RADIATION if key == "radiation" else NATURAL}})
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    print(f"B5 mesh overlap {key}: {err.value.code} {err.value.path} {err.value}")
    assert (err.value.code, err.value.path) == ("E-CONTRACT", f"physics.h.{key}.b.x1")
    assert "holds at a fixed temperature" in str(err.value)
