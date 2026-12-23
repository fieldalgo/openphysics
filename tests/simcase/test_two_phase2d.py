# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.two_phase2d``: the read-and-validate part of 2D two-phase flow documents (simcase.two_phase2d).

No test here solves: galerkin's ``solve_two_phase_flow`` is replaced by a stub that fails if called, except where
the engine is called on purpose up to its capillary check and stopped there (the bound's equality).

- K4: each refusal of the registration's sections 2 to 4 with its code and path, the engine not called;
  E-CAPILLARY-TIME-STEP at (1 + 1e-6) dt_max and none at (1 - 1e-6) dt_max, the kind's dt_max the engine's;
  W-CAPILLARY-TIME-STEP's mapping under "warn" and semi_implicit; W-INTERFACE-BAND at 3 eps = 1.2 r_min and on the
  0.5 x 0.02 m strip (injection j); W-INTERFACE-PIECES on a two-drop history (injection k); W-MASS-LOSS against the
  first area (injection e) and not checked with area_correction (injection l); I-DEFAULT-WALL.
- K5: phi of the circle bitwise hypot(x - cx, y - cy) - r at the engine's dofs; the rectangle's box distance to
  1e-15 m; regions zero on the polygon, negative inside, area the polygon's to 1e-12; swapped phases swap the pairs.
- K6 (without solving): the static drop in mm, mN/m, g/cm^3 and ms against SI; table values against physmat at
  reference_temperature to 1e-15.
- K7 (the engine's arguments): the engine receives exactly the named tags and the default walls; the kept instants
  of save_every and output_times.
- Defaults: the engine's own (amendment 1, Q9), echoed in defaults_applied and the options used.
"""

import copy
import warnings
from types import SimpleNamespace

import galerkin.level_set as engine
import numpy as np
import pytest
from simcase import Document, DocumentError
from simcase import two_phase2d as tp

MESH_SIZE = "0.05 m"
#: the engine itself, before the stub below replaces it in every test
REAL_SOLVE = engine.solve_two_phase_flow


def document(entry=None, *, features=(), materials=None, times=(0.0, 1e-3, 2e-3), element_size=MESH_SIZE,
             domain=(0, 1, 0, 1), background="gas"):
    e = {"type": "flow.two_phase2d", "phases": {"inside": "drop", "outside": "gas"},
         "initial_interface": {"circle": {"centre": ["0.5 m", "0.5 m"], "radius": "0.25 m"}},
         "surface_tension": "1 N/m", "gravitational_acceleration": ["0 m/s^2", "0 m/s^2"]}
    e.update(entry or {})
    e = {k: v for k, v in e.items() if v is not None}
    return {"openphysics": "0.3", "name": "drop",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)),
                "background": {"material": background}, "features": list(features)}}},
            "materials": materials or {"drop": {"mass_density": "2 kg/m^3", "dynamic_viscosity": "0.1 Pa s"},
                                       "gas": {"mass_density": "1 kg/m^3", "dynamic_viscosity": "0.05 Pa s"}},
            "physics": {"tp": e}, "mesh": {"element_size": element_size},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}},
            "results": {"save_fields": True, "plots": False}}


@pytest.fixture(autouse=True)
def no_engine(monkeypatch):
    calls = []

    def stub(mesh, **kwargs):
        calls.append((mesh, kwargs))
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine, "solve_two_phase_flow", stub)
    return calls


def refused(data, stage="run"):
    """``[(code, path)]`` of the refusal of ``data`` (reading, validating or preparing it)."""
    with pytest.raises(DocumentError) as error:
        doc = Document.from_dict(data)
        doc.validate()
        if stage == "run":
            tp.run(doc, verbose=False)
        else:
            tp.prepare(doc)
    found = [(d.code, d.path) for d in error.value.diagnostics]
    return found or [(error.value.code, error.value.path)]


def prepared(data):
    doc = Document.from_dict(data)
    doc.validate()
    return doc, tp.prepare(doc)


def codes(doc):
    return [(d.code, d.path) for d in doc.diagnostics]


# ----------------------------------------------------------------------------- K4: refusals before the solve

@pytest.mark.parametrize("key", ["phases", "initial_interface", "surface_tension", "gravitational_acceleration"])
def test_a_required_key_missing(key, no_engine):
    assert ("E-KEY-MISSING", f"physics.tp.{key}") in refused(document({key: None}))
    assert not no_engine


def test_the_phases(no_engine):
    assert refused(document({"phases": {"inside": "oil", "outside": "gas"}})) == [
        ("E-SELECTION-UNKNOWN", "physics.tp.phases.inside")]
    assert refused(document({"phases": {"inside": "gas", "outside": "gas"}})) == [("E-CONTRACT", "physics.tp.phases")]
    drop = {"name": "drop", "type": "circle", "cx": 0.5, "cy": 0.5, "r": 0.2, "material": "drop"}
    # a circle interface: every region carries the outside phase
    assert refused(document(features=[drop])) == [("E-CONTRACT", "materials")]
    # a regions interface: a region outside it carrying the inside phase
    other = {"name": "other", "type": "rect", "x": 0.05, "y": 0.05, "w": 0.1, "h": 0.1, "material": "drop"}
    assert refused(document({"initial_interface": {"regions": ["drop"]}}, features=[drop, other])) == [
        ("E-CONTRACT", "materials")]
    assert not no_engine


def test_the_interface_forms(no_engine):
    both = {"circle": {"centre": ["0.5 m", "0.5 m"], "radius": "0.2 m"},
            "rectangle": {"corners": [["0.4 m", "0.4 m"], ["0.6 m", "0.6 m"]]}}
    assert refused(document({"initial_interface": both})) == [("E-CONTRACT", "physics.tp.initial_interface")]
    assert refused(document({"initial_interface": {}})) == [("E-CONTRACT", "physics.tp.initial_interface")]
    hole = {"name": "hole", "type": "circle", "cx": 0.2, "cy": 0.2, "r": 0.05, "material": None}
    assert refused(document({"initial_interface": {"regions": ["nowhere"]}})) == [
        ("E-SELECTION-UNKNOWN", "physics.tp.initial_interface.regions[0]")]
    assert refused(document({"initial_interface": {"regions": ["hole"]}}, features=[hole])) == [
        ("E-SELECTION-UNKNOWN", "physics.tp.initial_interface.regions[0]")]
    assert not no_engine


def test_stage_a_interface_off_the_walls_and_both_signs(no_engine):
    at = [("E-CONTRACT", "physics.tp.initial_interface")]
    touching = {"circle": {"centre": ["0.2 m", "0.5 m"], "radius": "0.25 m"}}
    assert refused(document({"initial_interface": touching})) == at
    wall = {"name": "drop", "type": "rect", "x": 0.0, "y": 0.4, "w": 0.2, "h": 0.2, "material": "drop"}
    assert refused(document({"initial_interface": {"regions": ["drop"]}}, features=[wall])) == at
    hole = {"name": "hole", "type": "circle", "cx": 0.5, "cy": 0.5, "r": 0.1, "material": None}
    assert refused(document(features=[hole])) == at             # the drop around a void touches its border
    away = {"circle": {"centre": ["5 m", "5 m"], "radius": "0.1 m"}}
    assert refused(document({"initial_interface": away})) == at
    assert not no_engine


def test_the_boundary_names(no_engine):
    assert refused(document({"slip": ["left"], "traction_free": ["left"]})) == [
        ("E-CONTRACT", "physics.tp.traction_free[0]")]
    assert refused(document({"prescribed_velocity": {"top": ["0 m/s", "0 m/s"]}, "slip": ["top"]})) == [
        ("E-CONTRACT", "physics.tp.slip[0]")]
    assert refused(document({"slip": ["lid"]})) == [("E-SELECTION-UNKNOWN", "physics.tp.slip[0]")]
    hole = {"name": "hole", "type": "circle", "cx": 0.15, "cy": 0.15, "r": 0.05, "material": None}
    assert refused(document({"slip": ["outer"]}, features=[hole])) == [("E-CONTRACT", "physics.tp.slip[0]")]
    assert not no_engine


@pytest.mark.parametrize("key, value", [
    ("initial_velocity", ["0 m/s", "0 m/s"]), ("traction", {"top": ["0 Pa", "0 Pa"]}),
    ("body_force_density", ["0 N/m^3", "1 N/m^3"]), ("element_order", 2), ("model", "x"), ("turbulence", "x"),
    ("marangoni", True), ("wall_wetting", {}), ("contact_angle", "60 deg"), ("mass_density", "1 kg/m^3")])
def test_keys_refused_by_name(key, value, no_engine):
    assert refused(document({key: value})) == [("E-CONTRACT", f"physics.tp.{key}")]
    assert not no_engine


def test_a_time_table_and_a_material_surface_tension_are_refused(no_engine):
    table = {"x": {"waveform": "table", "time": {"unit": "s", "values": [0, 1]},
                   "values": {"unit": "m/s", "values": [0, 1]}}, "y": "0 m/s"}
    assert refused(document({"prescribed_velocity": {"top": table}})) == [
        ("E-CONTRACT", "physics.tp.prescribed_velocity.top")]
    data = document()
    data["materials"]["drop"]["surface_tension"] = "1 N/m"
    assert refused(data) == [("E-CONTRACT", "materials.drop.surface_tension")]
    assert not no_engine


def test_the_engines_time_and_thickness_rules_come_first(no_engine):
    assert refused(document(times=(0.0, 1e-3, 2.5e-3))) == [("E-DOMAIN", "study.time")]
    assert refused(document(element_size="0.1 m")) == [("E-DOMAIN", "mesh.element_size")]
    assert not no_engine


def test_field_output_keys(no_engine):
    times = [round(1e-4 * k, 10) for k in range(11)]
    assert refused(document({"save_every": 2, "output_times": {"unit": "s", "values": [5e-4]}}, times=times)) == [
        ("E-CONTRACT", "physics.tp.output_times")]
    assert refused(document({"output_times": {"unit": "s", "values": [5.5e-4]}}, times=times)) == [
        ("E-CONTRACT", "physics.tp.output_times")]
    _doc, prep = prepared(document({"save_every": 4}, times=times))
    assert prep.kept == [0, 4, 8, 10]
    _doc, prep = prepared(document({"output_times": {"unit": "s", "values": [3e-4, 7e-4 + 1e-14]}}, times=times))
    assert prep.kept == [0, 3, 7, 10]
    data = document()
    data["results"]["plots"] = True
    assert ("E-CONTRACT", "results.plots") in refused(data)
    assert not no_engine


def test_kept_fields_above_the_limit(monkeypatch, no_engine):
    _doc, prep = prepared(document())
    monkeypatch.setattr(tp, "MAXIMUM_FIELD_BYTES", prep.field_bytes - 1)
    assert refused(document()) == [("E-DOMAIN", "physics.tp")]
    n, e = len(prep.mesh.nodes), len(prep.dofs.edges)
    assert prep.field_bytes == 8 * 3 * (3 * (n + e) + n)
    assert not no_engine


def test_engine_failures_are_mapped(monkeypatch):
    def value_error(mesh, **kwargs):
        raise ValueError("something the engine refuses")

    def no_convergence(mesh, **kwargs):
        raise engine.TwoPhaseFlowConvergenceError("no convergence", 2, [1e-3, 1e-5])
    monkeypatch.setattr(engine, "solve_two_phase_flow", value_error)
    assert refused(document()) == [("E-CONTRACT", "physics.tp")]
    monkeypatch.setattr(engine, "solve_two_phase_flow", no_convergence)
    with pytest.raises(DocumentError) as error:
        tp.run(Document.from_dict(document()), verbose=False)
    assert (error.value.code, error.value.path) == ("E-DOMAIN", "physics.tp")
    assert "time index 2" in str(error.value) and "1.000e-05" in str(error.value)


# ----------------------------------------------------------------------------- K4: materials (section 3)

WATER = "physmat:liquid_water_vs_temperature"
AIR = "physmat:dry_air_vs_temperature"


def table_materials(**drop):
    return {"drop": {"mass_density": WATER, "dynamic_viscosity": WATER, **drop},
            "gas": {"mass_density": AIR, "dynamic_viscosity": "1.8e-5 Pa s"}}


def test_material_refusals(no_engine):
    assert refused(document(materials=table_materials())) == [("E-KEY-MISSING", "physics.tp.reference_temperature")]
    assert refused(document({"reference_temperature": "400 K"}, materials=table_materials())) == [
        ("E-OUTSIDE-VALID", "materials.drop.mass_density")]
    missing = {"drop": {"mass_density": "1 kg/m^3"}, "gas": {"mass_density": "1 kg/m^3", "dynamic_viscosity":
                                                             "1 Pa s"}}
    assert refused(document(materials=missing)) == [("E-PROPERTY-MISSING", "materials.drop.dynamic_viscosity")]
    assert not no_engine


def test_an_unused_property_is_noted():
    data = document()
    data["materials"]["drop"]["thermal_conductivity"] = "0.6 W/(m K)"
    doc = Document.from_dict(data)
    assert ("I-UNUSED-PROPERTY", "materials.drop.thermal_conductivity") in codes(doc)


def test_another_kind_still_refuses_a_density_table():
    from simcase import examples
    data = copy.deepcopy(next(v for k, v in examples.EXAMPLES.items()
                              if isinstance(v, dict) and any(p.get("type") == "flow.transient_navier_stokes2d"
                                                             for p in v.get("physics", {}).values())))
    material = next(iter(data["materials"]))
    data["materials"][material]["mass_density"] = WATER
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data)
    assert [(d.code, d.path) for d in error.value.diagnostics] == [("E-CONTRACT", f"materials.{material}.mass_density")]


def test_k6_tables_at_the_reference_temperature():
    import physmat
    _doc, prep = prepared(document({"reference_temperature": "293.15 K"}, materials=table_materials()))
    values = prep.material_values

    def physmat_at(record, prop, t):
        table = physmat.material(record).properties[prop].value
        return float(np.interp(t, table.temperature, table.values))
    for role, key, record, prop in (("inside", "mass_density", "liquid_water_vs_temperature", "density"),
                                    ("inside", "dynamic_viscosity", "liquid_water_vs_temperature",
                                     "dynamic_viscosity"),
                                    ("outside", "mass_density", "dry_air_vs_temperature", "density")):
        want = physmat_at(record, prop, 293.15)
        assert abs(values[role][key]["value"] - want) <= 1e-15 * want
        assert values[role][key]["temperature"] == 293.15
    assert values["outside"]["dynamic_viscosity"] == {"value": 1.8e-5, "temperature": None,
                                                     "source": "document value"}
    assert prep.kwargs["mass_density"] == (values["inside"]["mass_density"]["value"],
                                           values["outside"]["mass_density"]["value"])


def test_k6_units_against_si():
    mm = document(element_size="50 mm", times=(0.0, 1e-3, 2e-3))
    comp = mm["geometry"]["components"]["box"]
    comp["length_unit"] = "mm"
    comp["domain"] = {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 1000}
    e = mm["physics"]["tp"]
    e["initial_interface"] = {"circle": {"centre": ["500 mm", "500 mm"], "radius": "250 mm"}}
    e["surface_tension"] = "1000 mN/m"
    mm["materials"] = {"drop": {"mass_density": "0.002 g/cm^3", "dynamic_viscosity": "0.1 Pa s"},
                       "gas": {"mass_density": "0.001 g/cm^3", "dynamic_viscosity": "0.05 Pa s"}}
    mm["study"]["time"] = {"unit": "ms", "values": [0, 1, 2]}
    _d, a = prepared(mm)
    _d, b = prepared(document())
    assert a.kwargs["surface_tension"] == b.kwargs["surface_tension"] == 1.0
    assert a.kwargs["mass_density"] == b.kwargs["mass_density"]
    assert a.kwargs["dynamic_viscosity"] == b.kwargs["dynamic_viscosity"]
    assert np.array_equal(a.kwargs["time"], b.kwargs["time"])
    assert np.array_equal(a.mesh.nodes, b.mesh.nodes)
    assert np.array_equal(a.level_set, b.level_set)
    assert (a.h, a.bound) == (b.h, b.bound)


# ----------------------------------------------------------------------------- K4: the capillary bound

def _bound_case(factor, **entry):
    _d, prep = prepared(document(entry))
    dt = prep.bound * factor
    return document(entry, times=(0.0, dt, 2 * dt)), prep


def test_the_kinds_bound_is_the_engines(monkeypatch):
    """The engine stopped right after its capillary check (its first interface measure follows it): refused at
    (1 + 1e-6) dt_max, through at (1 - 1e-6) dt_max, on the kind's mesh and arguments; and the kind decides the
    same before calling it."""
    class Passed(Exception):
        pass

    def stop(self, phi, velocity=None):
        raise Passed
    monkeypatch.setattr(engine._Space, "measures", stop)
    above, prep = _bound_case(1 + 1e-6)
    assert prep.h == engine._Space(prep.mesh).h and tp.THICKNESS == engine._THICKNESS
    assert refused(above, "prepare") == [("E-CAPILLARY-TIME-STEP", "study.time")]
    _d, warned = prepared(_bound_case(1 + 1e-6, capillary_time_step="warn")[0])
    with pytest.raises(ValueError, match="exceeds the explicit capillary bound"):
        REAL_SOLVE(warned.mesh, **{**warned.kwargs, "capillary_time_step": "refuse"})
    below, _prep = _bound_case(1 - 1e-6)
    _d, ok = prepared(below)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(Passed):
            REAL_SOLVE(ok.mesh, **ok.kwargs)


def test_the_refusal_names_the_bound_and_the_override(no_engine):
    above, prep = _bound_case(1 + 1e-6)
    with pytest.raises(DocumentError) as error:
        tp.run(Document.from_dict(above), verbose=False)
    text = str(error.value)
    for word in ("dt = ", "dt_max", "rho_mean = 1.5", f"h = {prep.h:.6g}", "sigma = 1 N/m",
                 "sqrt(rho_mean h^3 / (2 pi sigma))", 'capillary_time_step "warn"'):
        assert word in text, word
    assert not no_engine


@pytest.mark.parametrize("entry", [{"capillary_time_step": "warn"}, {"surface_tension_scheme": "semi_implicit"}])
def test_the_override_reaches_the_engine(entry, no_engine):
    above, _prep = _bound_case(2.0, **entry)
    with pytest.raises(AssertionError, match="the engine was called"):
        tp.run(Document.from_dict(above), verbose=False)
    assert len(no_engine) == 1


def test_engine_warnings_map_to_one_code_each():
    text = engine.CAPILLARY_TIME_STEP_WARNING.format(dt=2e-3, bound=1e-3)
    assert tp.engine_warning_code(text) == "W-CAPILLARY-TIME-STEP"
    assert tp.engine_warning_code(text + engine.SEMI_IMPLICIT_NOTE) == "W-CAPILLARY-TIME-STEP"
    assert tp.engine_warning_code(engine.BAND_RADIUS_WARNING.format(band=0.3, radius=0.2)) == "W-INTERFACE-BAND"
    assert tp.engine_warning_code("something new") == "W-ENGINE-WARNING"


def _warned(texts, filename=engine.__file__):
    return [warnings.WarningMessage(t, RuntimeWarning, filename, 1) for t in texts]


def test_k8_an_uncoded_engine_warning_is_kept_verbatim():
    doc, prep = prepared(document())
    kept = np.asarray(prep.kept)
    t = np.asarray(prep.kwargs["time"], dtype=float)
    solved = SimpleNamespace(time=t, area=np.ones(len(t)),
                             level_set=np.repeat(np.asarray(prep.level_set)[None, :], len(t), axis=0))
    result = tp.TwoPhaseRunResult(doc, prep, solved, {}, [])
    new, other = "a new engine text, step 3", "another text"
    band = engine.BAND_RADIUS_WARNING.format(band=0.3, radius=0.2)
    result.add_warnings(_warned([new, other, new, band]))
    found = [(d.code, d.path, d.message) for d in result.warnings]
    assert found == [("W-INTERFACE-BAND", "mesh.element_size", band),
                     ("W-ENGINE-WARNING", "physics.tp", tp.engine_warning_message(new, 2)),
                     ("W-ENGINE-WARNING", "physics.tp", tp.engine_warning_message(other, 1))]
    assert tp.engine_warning_message(new, 2).endswith(": " + new)               # the text verbatim, at the end
    assert [d for d in doc.diagnostics if d.code == "W-ENGINE-WARNING"] == result.warnings[1:]
    assert len(kept) >= 2


def test_k8_other_modules_warnings_pass_through():
    doc, prep = prepared(document())
    t = np.asarray(prep.kwargs["time"], dtype=float)
    solved = SimpleNamespace(time=t, area=np.ones(len(t)),
                             level_set=np.repeat(np.asarray(prep.level_set)[None, :], len(t), axis=0))
    result = tp.TwoPhaseRunResult(doc, prep, solved, {}, [])
    with pytest.warns(RuntimeWarning, match="elsewhere"):
        result.add_warnings(_warned(["elsewhere"], filename="numpy_thing.py"))
    assert result.warnings == []


def test_no_surface_tension_has_no_bound():
    _d, prep = prepared(document({"surface_tension": "0 N/m"}, times=(0.0, 1.0, 2.0)))
    assert prep.bound is None


# ----------------------------------------------------------------------------- K4: band, pieces and mass

def test_the_band_at_1_2_and_0_8_of_the_inner_radius():
    _d, prep = prepared(document())
    for factor, warns in ((1.2, True), (0.8, False)):
        r = 3 * prep.eps / factor
        doc, p = prepared(document({"initial_interface": {"circle": {"centre": ["0.5 m", "0.5 m"],
                                                                     "radius": f"{r!r} m"}}}))
        assert p.h == prep.h
        assert (("W-INTERFACE-BAND", "mesh.element_size") in codes(doc)) is warns


def test_injection_j_the_strip_uses_its_thickness():
    """A 0.5 x 0.02 m strip: 2A/L = 0.0192 m, the inner radius 0.01 m; 3 eps between them warns."""
    strip = {"rectangle": {"corners": [["0.05 m", "0.04 m"], ["0.55 m", "0.06 m"]]}}
    doc, prep = prepared(document({"initial_interface": strip}, domain=(0, 0.6, 0, 0.1), element_size="2.5 mm",
                                 times=(0.0, 5e-5, 1e-4)))
    w, t = 0.5, 0.02
    assert 0.01 - 1e-3 * prep.h <= prep.initial_pieces.smallest_inner_radius <= 0.01   # the dofs nearest the midline
    assert 0.01 < 3 * prep.eps < 2 * w * t / (2 * (w + t))
    assert ("W-INTERFACE-BAND", "mesh.element_size") in codes(doc)


def test_injection_k_a_vanishing_drop_changes_the_piece_count():
    _d, prep = prepared(document())
    xy = prep.dofs.coords
    big = tp.circle_level_set(xy, (0.4, 0.5), 0.2)
    centre = xy[np.argmin(np.hypot(xy[:, 0] - 0.8, xy[:, 1] - 0.5))]       # a dof: the small drop holds one
    small = [tp.circle_level_set(xy, centre, r) for r in (0.015, 0.015, 0.0)]
    levels = [np.minimum(big, s) if k < 2 else big for k, s in enumerate(small)]
    history = tp.piece_history(prep.dofs, levels)
    counts = [pc.count for pc in history]
    assert counts == [2, 2, 1]
    assert tp.piece_changes(counts, [0.0, 0.1, 0.2]) == [(2, 0.2, 2, 1)]
    total = [sum(pc.areas) for pc in history]
    _e, warns, _note = tp.mass_check(total, False)
    assert not warns                                          # the total area alone does not see it
    assert history[0].smallest_area < history[2].smallest_area


def test_pieces_areas_and_radii():
    _d, prep = prepared(document())
    one = prep.initial_pieces
    assert one.count == 1 and abs(one.areas[0] - engine._Space(prep.mesh).measures(prep.level_set)[0]) <= 1e-14


def test_injection_e_mass_against_the_first_area_and_injection_l():
    area = [1.0, 1.006, 1.012, 1.018]
    e, warns, note = tp.mass_check(area, False)
    assert e == pytest.approx(0.018) and warns and "0.018" in note    # against the previous instant: 0.006
    e, warns, note = tp.mass_check([1.0, 1.002, 1.001], False)
    assert not warns and note is not None                    # above 1e-3: the number, no warning
    assert tp.mass_check([1.0, 1.0005], False)[2] is None
    assert tp.mass_check(area, True) == (None, False, "mass loss not checked (area_correction)")


def test_pressure_jump_counts_its_vertices():
    phi = np.concatenate([-np.ones(25), np.zeros(5), np.ones(19)])
    p = np.concatenate([4 * np.ones(25), np.zeros(5), np.zeros(19)])
    out = tp.pressure_jump(p, phi, 0.1)
    assert out["value"] is None and (out["inside_vertices"], out["outside_vertices"]) == (25, 19) and out["reason"]
    phi, p = np.append(phi, 1.0), np.append(p, 0.0)
    out = tp.pressure_jump(p, phi, 0.1)
    assert out == {"value": 4.0, "inside_vertices": 25, "outside_vertices": 20, "reason": None}


# ----------------------------------------------------------------------------- K5: phi and the phases

def test_k5_the_circle_bitwise():
    _d, prep = prepared(document())
    coords = engine._Space(prep.mesh).coords
    assert np.array_equal(prep.dofs.coords, coords)
    want = np.hypot(coords[:, 0] - 0.5, coords[:, 1] - 0.5) - 0.25
    assert prep.level_set.tobytes() == want.tobytes()
    assert prep.kwargs["initial_level_set"] is prep.level_set


def test_k5_the_rectangle():
    box = {"rectangle": {"corners": [["0.6 m", "0.65 m"], ["0.3 m", "0.4 m"]]}}
    _d, prep = prepared(document({"initial_interface": box}))
    x, y = prep.dofs.coords[:, 0], prep.dofs.coords[:, 1]
    inside = (x > 0.3) & (x < 0.6) & (y > 0.4) & (y < 0.65)
    to_sides = np.min([x - 0.3, 0.6 - x, y - 0.4, 0.65 - y], axis=0)
    nearest = np.stack([np.clip(x, 0.3, 0.6), np.clip(y, 0.4, 0.65)], axis=1)
    outside = np.linalg.norm(prep.dofs.coords - nearest, axis=1)
    want = np.where(inside, -to_sides, outside)
    assert np.max(np.abs(prep.level_set - want)) <= 1e-15
    assert prep.initial_area == pytest.approx(0.3 * 0.25, rel=1e-15)


def test_k5_regions():
    drop = {"name": "drop", "type": "rect", "x": 0.3, "y": 0.35, "w": 0.4, "h": 0.25, "material": "drop"}
    _d, prep = prepared(document({"initial_interface": {"regions": ["drop"]}}, features=[drop]))
    phi, mesh = prep.level_set, prep.mesh
    poly = tp.interface_edges(mesh, prep.inside_triangles)
    on = np.unique(poly)
    edge = {tuple(e): k for k, e in enumerate(prep.dofs.edges.tolist())}
    mids = [len(mesh.nodes) + edge[tuple(sorted(e))] for e in poly.tolist()]
    assert np.all(phi[on] == 0) and np.all(phi[mids] == 0)
    inside_dofs = np.unique(prep.dofs.cells[prep.inside_triangles])
    rest = np.setdiff1d(inside_dofs, np.concatenate([on, mids]))
    assert np.all(phi[rest] < 0)
    assert np.all(phi[np.setdiff1d(np.arange(len(phi)), inside_dofs)] > 0)
    assert abs(prep.initial_area - 0.4 * 0.25) <= 1e-12 * 0.1


def test_k5_swapped_phases_swap_both_pairs():
    _d, a = prepared(document())
    _d, b = prepared(document({"phases": {"inside": "gas", "outside": "drop"}}, background="drop"))
    assert b.kwargs["mass_density"] == a.kwargs["mass_density"][::-1]
    assert b.kwargs["dynamic_viscosity"] == a.kwargs["dynamic_viscosity"][::-1]


# ----------------------------------------------------------------------------- walls, defaults

def test_default_walls_and_the_tags_the_engine_receives():
    doc, prep = prepared(document({"prescribed_velocity": {"top": ["0.1 m/s", "0 m/s"]}, "slip": ["left"],
                                   "traction_free": ["right"]}))
    assert codes(doc) == [("I-DEFAULT-WALL", "physics.tp.prescribed_velocity.bottom")]
    assert list(prep.kwargs["prescribed_velocity"].items()) == [("top", (0.1, 0.0)), ("bottom", (0.0, 0.0))]
    assert prep.kwargs["slip_walls"] == ["left"]
    assert set(prep.mesh.boundary_edges) == {"top", "bottom", "left", "right"}
    for tag in ("top", "bottom", "left", "right"):
        assert np.array_equal(prep.mesh.boundary_edges[tag], prep.region_mesh.boundary_edges[tag])


def test_every_unnamed_side_is_a_default_wall():
    doc, prep = prepared(document())
    assert sorted(p for c, p in codes(doc) if c == "I-DEFAULT-WALL") == [
        f"physics.tp.prescribed_velocity.{s}" for s in ("bottom", "left", "right", "top")]
    assert set(prep.kwargs["prescribed_velocity"].values()) == {(0.0, 0.0)} and prep.kwargs["slip_walls"] is None


def test_the_engines_defaults_are_recorded():
    doc, prep = prepared(document())
    assert prep.options == tp.ENGINE_DEFAULTS
    applied = {d["path"]: d["value"] for d in doc.defaults_applied}
    for key, value in tp.ENGINE_DEFAULTS.items():
        assert applied[f"physics.tp.{key}"] == value
        assert prep.kwargs[key] == value
    import inspect
    signature = inspect.signature(REAL_SOLVE)
    for key, value in tp.ENGINE_DEFAULTS.items():
        assert signature.parameters[key].default == value, key
    doc, prep = prepared(document({"redistancing": "p2_closest", "newton_jacobian": "reused"}))
    assert prep.options == {**tp.ENGINE_DEFAULTS, "redistancing": "p2_closest", "newton_jacobian": "reused"}

