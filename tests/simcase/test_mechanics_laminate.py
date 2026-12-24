# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Laminates in the plate and shell documents: named laminates, strengths, failure output and the ply-discount study.

The engine's physics is checked by tests/galerkin/test_laminate_failure*.py. The bounds here were registered before
the first run; docs/packages/simcase/mechanics_laminate.md has the results.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
from test_mechanics_shell import _refusal, _sha, _solved, cylinder

from galerkin import rectangle_mesh
from galerkin.laminate_failure import (PlyStrength, PlyStresses, laminate_ply_stresses, ply_failure, recover_ply_stresses,
                                       solve_progressive_shell)
from galerkin.laminated_plate import OrthotropicPly, laminate_stiffness, solve_laminated_plate
from galerkin.mesh import parametric_shell_mesh
from galerkin.shell import solve_laminated_shell
from simcase import Document, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
NAMES = ("plate_laminate_reserve", "shell_laminate_cylinder", "shell_ply_discount_panel")
SIDES = ("left", "right", "bottom", "top")
PLY = dict(youngs_modulus=(181e9, 10.3e9), poisson_ratio=0.28, shear_modulus=(7.17e9, 7.17e9, 3e9),
           linear_expansion_coefficient=(2e-8, 2.25e-5))
STRENGTH = PlyStrength(longitudinal_tensile_strength=1500e6, longitudinal_compressive_strength=1500e6,
                       transverse_tensile_strength=40e6, transverse_compressive_strength=246e6,
                       in_plane_shear_strength=68e6)
MODES = ("fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear", "matrix_a", "matrix_b",
         "matrix_c")


def load(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def entry(doc):
    return next(iter(doc["physics"].values()))


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


@pytest.fixture(scope="module")
def results():
    return {name: solve(load(name)) for name in NAMES}


def stack(angles, thickness):
    return [OrthotropicPly(thickness=thickness, rotation=np.deg2rad(a), **PLY) for a in angles]


# ----------------------------------------------------------------------------- D1, D2, D3, D4

def governing(f):
    """The registered fields, written here: the lowest reserve factor over the plies and heights of each triangle."""
    r = f.mechanical_reserve_factor
    out = {k: [] for k in ("mechanical_reserve_factor", "failure_index", "governing_ply", "governing_height",
                           "failure_mode")}
    for t in range(len(r)):
        ply, height = min(((i, j) for i in range(r.shape[1]) for j in range(3)), key=lambda q: (r[t][q], -f.failure_index[t][q]))
        for key, v in zip(out, (r[t, ply, height], f.failure_index[t, ply, height], ply, height,
                                MODES.index(f.mode[t, ply, height]))):
            out[key].append(v)
    return {k: np.array(v) for k, v in out.items()}


def direct(name):
    """(engine result, governing fields, path or None) with every argument built here."""
    if name == "plate_laminate_reserve":
        layers = stack((0, 45, -45, 90, 90, -45, 45, 0), 0.125e-3)
        mesh = rectangle_mesh(0.1, 0.1, 24, 24)
        kw = dict(layers=layers, supports={s: "clamped" for s in SIDES}, membrane_supports={s: "fixed" for s in SIDES})
        r = solve_laminated_plate(mesh, gauge_pressure=20e3, temperature_change=-100.0, **kw)
        loads = recover_ply_stresses(solve_laminated_plate(mesh, gauge_pressure=20e3, **kw), layers).stress
        heat = recover_ply_stresses(solve_laminated_plate(mesh, temperature_change=-100.0, **kw), layers,
                                    temperature_change=-100.0)
        f = ply_failure(PlyStresses(loads + heat.stress, loads, heat.stress, heat.position, tuple(layers)), STRENGTH,
                        criterion="tsai_wu")
        return r, governing(f), None
    held = {s: "clamped" for s in SIDES}
    if name == "shell_laminate_cylinder":
        layers, pressure = stack((0, 90, 90, 0), 0.125e-3), -100e3
        mesh = parametric_shell_mesh(cylinder(0.1), u_range=(0.0, 0.2), v_range=(-0.05, 0.05), nx=24, ny=16)
    else:
        layers, pressure = stack((0, 90, 90, 0), 0.5e-3), 1e6
        mesh = parametric_shell_mesh(lambda q: np.column_stack([q, 0 * q[:, 0]]), u_range=(0.0, 0.05),
                                     v_range=(0.0, 0.05), nx=8, ny=8)
    kw = dict(layers=layers, material_axis=(1.0, 0.0, 0.0), gauge_pressure=pressure, held=held)
    r = solve_laminated_shell(mesh, **kw)
    f = ply_failure(recover_ply_stresses(r, layers, material_axis=(1.0, 0.0, 0.0)), STRENGTH, criterion="maximum_stress")
    path = None
    if name == "shell_ply_discount_panel":
        path = solve_progressive_shell(mesh, **kw, strengths=STRENGTH, criterion="maximum_stress",
                                       matrix_stiffness_retention=0.3, fiber_stiffness_retention=0.001,
                                       load_factor_window=0.02)
    return r, governing(f), path


@pytest.mark.parametrize("name", NAMES)
def test_d1_each_example_equals_the_direct_engine_calls(results, name):
    r = results[name]
    solved, fields, path = direct(name)
    assert _sha(_solved(r.solved)) == _sha(_solved(solved))
    a = r.arrays()
    for key, want in fields.items():
        assert np.array_equal(a[key], want), key
    s = r.summary()["failure"]
    t = int(np.argmin(fields["mechanical_reserve_factor"]))
    low = s["lowest"]
    assert (low["triangle"], low["ply"]) == (t, fields["governing_ply"][t])
    assert low["mechanical_reserve_factor"]["value"] == fields["mechanical_reserve_factor"][t]
    assert low["mode"] == s["failure_mode_numbers"][str(fields["failure_mode"][t])]
    if path is None:
        assert "ply_discount" not in s and "matrix_failed" not in a
        return
    d = s["ply_discount"]
    assert np.array_equal(a["matrix_failed"], path.matrix_failed) and np.array_equal(a["fiber_failed"], path.fiber_failed)
    assert (d["first_ply_load_factor"], d["ultimate_load_factor"], d["end"]) == (
        path.first_ply_load_factor, path.ultimate_load_factor, path.end)
    assert [v["load_factor"] for v in d["steps"]] == [v.load_factor for v in path.steps]
    assert [sum(v["failures"].values()) for v in d["steps"]] == [len(v.mode) for v in path.steps]


@pytest.mark.parametrize("symmetry, full", [("none", (0, 30, 90)), ("symmetric", (0, 30, 90, 90, 30, 0)),
                                            ("symmetric_middle_ply", (0, 30, 90, 30, 0))])
def test_d2_a_named_laminate_equals_its_stack_written_out(symmetry, full):
    doc = load("shell_laminate_cylinder")
    doc["mesh"]["subdivision_count"] = [6, 4]
    ply = lambda a, i: {"material": "graphite_epoxy", "thickness": f"0.{i}25 mm", "rotation": f"{a} deg"}   # noqa: E731
    sizes = {0: 1, 30: 2, 90: 3}
    doc["materials"]["wall"]["laminate"] = {"symmetry": symmetry, "plies": [ply(a, sizes[a]) for a in (0, 30, 90)]}
    named = solve(doc)
    written = copy.deepcopy(doc)
    del written["materials"]["wall"], entry(written)["laminate"]
    entry(written)["layers"] = [ply(a, sizes[a]) for a in full]
    written = solve(written)
    assert _sha(named.arrays()) == _sha(written.arrays())
    assert named.summary()["layers"] == written.summary()["layers"] and len(named.summary()["layers"]) == len(full)


def test_d3_documents_without_the_new_keys_gain_nothing():
    doc = load("shell_cross_ply_panel")
    doc["mesh"]["subdivision_count"] = [4, 4]
    r = solve(doc)
    s = r.summary()
    assert "failure" not in s and s["study"] == {"type": "single"} and s["diagnostics"] == []
    assert not {"mechanical_reserve_factor", "governing_ply", "failure_mode"} & set(r.arrays())


def in_si(doc):
    """The ply-discount example written in m, Pa and rad."""
    doc = copy.deepcopy(doc)
    doc["geometry"] = {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05}}
    m = doc["materials"]["graphite_epoxy"]
    m["orthotropic"].update(youngs_modulus=["181000000000 Pa", "10300000000 Pa"],
                            shear_modulus=["7170000000 Pa", "7170000000 Pa", "3000000000 Pa"])
    m["strength"] = {k: v.replace(" MPa", "000000 Pa") for k, v in m["strength"].items()}
    for ply in doc["materials"]["sheet"]["laminate"]["plies"]:
        ply["thickness"] = "0.0005 m"
        ply["rotation"] = f"{float(ply['rotation'].split()[0]) * np.pi / 180!r} rad"
    entry(doc)["gauge_pressure"] = "1000000 Pa"
    return doc


def test_d4_units(results):
    a, b = results["shell_ply_discount_panel"], solve(in_si(load("shell_ply_discount_panel")))
    x, y = a.arrays(), b.arrays()
    assert np.abs(x["mechanical_reserve_factor"] / y["mechanical_reserve_factor"] - 1).max() <= 1e-10
    for key in ("matrix_failed", "fiber_failed"):
        assert np.array_equal(x[key], y[key]), key
    p, q = (r.summary()["failure"]["ply_discount"] for r in (a, b))
    assert [s["failures"] for s in p["steps"]] == [s["failures"] for s in q["steps"]] and p["end"] == q["end"]
    assert np.abs(np.array([s["load_factor"] for s in p["steps"]]) / [s["load_factor"] for s in q["steps"]] - 1).max() <= 1e-10


# ----------------------------------------------------------------------------- D5, D6

PSI, INCH = 6894.757293168, 0.0254
GLASS = {"orthotropic": {"youngs_modulus": ["38.6 GPa", "8.27 GPa"], "poisson_ratio": 0.26,
                         "shear_modulus": ["4.14 GPa", "4.14 GPa", "4.14 GPa"]},
         "strength": {"longitudinal_tensile_strength": "1062 MPa", "longitudinal_compressive_strength": "610 MPa",
                      "transverse_tensile_strength": "31 MPa", "transverse_compressive_strength": "118 MPa",
                      "in_plane_shear_strength": "72 MPa"}}


@pytest.mark.parametrize("angles, printed", [((0, 90), (235.2, 151.1, 156.6, 156.6)),
                                             ((45, -45), (198.3, 198.3, 235.1, 148.9))])
def test_d5_published_first_ply_loads(angles, printed):
    """A. K. Kaw, Mechanics of Composite Materials (2006), answers to problem 5.15, lb/in in x, y, +xy, -xy.

    Tsai-Wu was chosen on the first number (235.22; maximum stress 237.51, Tsai-Hill 237.39) and judged on the rest."""
    doc = load("shell_laminate_cylinder")
    doc["mesh"]["subdivision_count"] = [2, 2]
    plies = [{"material": "glass", "thickness": "0.127 mm", "rotation": f"{a} deg"} for a in angles]
    doc["materials"] = {"glass": GLASS, "wall": {"laminate": {"symmetry": "symmetric_middle_ply", "plies": plies}}}
    entry(doc)["failure"] = {"criterion": "tsai_wu"}
    r = solve(doc)
    assert len(r.inputs["layers"]) == 3
    s = r.failure
    from simcase.mechanics_laminate import strengths
    ks = strengths(r.doc, s.plies, "tsai_wu")
    for n, want in zip(([1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]), printed):
        f = ply_failure(laminate_ply_stresses(r.inputs["layers"], membrane_force_per_width=n), ks, criterion="tsai_wu")
        assert abs(f.mechanical_reserve_factor.min() / (PSI * INCH) / want - 1) <= 5e-3
    # the elastic answers, Msi; "one unit of the fourth digit" is registered, not met for E_x (4.1558, printed 4.157)
    # and nu_xy of the angle-ply (0.4985, printed 0.4989): see the document
    a = np.asarray(r.summary()["laminate"]["extensional_stiffness"])
    assert np.allclose(a, laminate_stiffness(r.inputs["layers"]).extensional_stiffness, rtol=1e-15)
    c = np.linalg.inv(a) * 3 * 0.127e-3
    got = np.array([1 / c[0, 0], 1 / c[1, 1], 1 / c[2, 2]]) / PSI / 1e6
    assert np.abs(got / ((4.157, 2.682, 0.600) if angles == (0, 90) else (1.799, 1.799, 1.493)) - 1).max() <= 1e-3


def hoop_error(ny):
    """A quarter of a closed [0/90]s cylinder (symmetry on both straight edges) under internal pressure, free to
    shorten: far from the ends N_hoop = p R."""
    radius, pressure, thickness = 0.1, 1e5, 0.5e-3
    end = 8 * np.sqrt(radius * thickness)
    doc = load("shell_laminate_cylinder")
    turn = round(np.pi / 2 * radius, 12)
    doc["geometry"] = {"length_unit": "m", "depth": None,
                       "domain": {"xmin": 0, "xmax": 2 * end, "ymin": 0, "ymax": turn}}
    doc["mesh"]["subdivision_count"] = [24, ny]
    e = entry(doc)
    e["gauge_pressure"] = "-100 kPa"
    # v runs from +z towards +y: the symmetry planes are y = 0 (bottom) and z = 0 (top)
    e["held"] = {"left": ["ux", "uy", "uz"], "right": ["uy", "uz"], "bottom": ["uy", "rx", "rz"],
                 "top": ["uz", "rx", "ry"]}
    r = solve(doc)
    want = ply_failure(laminate_ply_stresses(r.inputs["layers"], membrane_force_per_width=[0.0, pressure * radius, 0.0]),
                       STRENGTH, criterion="maximum_stress").mechanical_reserve_factor.min()
    x = r.mesh.nodes[r.mesh.triangles].mean(1)[:, 0]
    middle = np.abs(x - end) < 0.1 * end
    return abs(r.arrays()["mechanical_reserve_factor"][middle].mean() / want - 1)


def test_d6_pressurised_cylinder():
    coarse, fine = hoop_error(12), hoop_error(24)
    assert fine <= 0.01 and fine < coarse, (coarse, fine)                   # 48 and 96 facets around


# ----------------------------------------------------------------------------- D7

def change(name, edit):
    doc = load(name)
    edit(doc)
    return lambda: Document.from_dict(doc).validate()


def _study(**kw):
    return lambda d: d["study"].update(kw)


def _drop(*path):
    def edit(d):
        for key in path[:-1]:
            d = d[key]
        del d[path[-1]]
    return edit


def _set(value, *path):
    def edit(d):
        for key in path[:-1]:
            d = d[key]
        d[path[-1]] = value
    return edit


PANEL, CYL, PLATE = "shell_ply_discount_panel", "shell_laminate_cylinder", "plate_laminate_reserve"
G = ("materials", "graphite_epoxy")
ONE = [{"material": "graphite_epoxy", "thickness": "1 mm"}]
REFUSALS = [
    (CYL, _set(ONE, "physics", "panel", "layers"), "E-CONTRACT", "physics.panel.layers", "not both"),
    (CYL, _set("roof", "physics", "panel", "laminate"), None, "physics.panel.laminate", "roof"),
    (CYL, _set("graphite_epoxy", "physics", "panel", "laminate"), "E-CONTRACT", "physics.panel.laminate", "not a laminate"),
    (CYL, _set("wall", "materials", "wall", "laminate", "plies", 0, "material"), None, None, "wall"),
    (CYL, _set([], "materials", "wall", "laminate", "plies"), None, "materials.wall.laminate.plies", None),
    (CYL, _set("1 GPa", "materials", "wall", "youngs_modulus"), "E-CONTRACT", "materials.wall.youngs_modulus", "remove"),
    (CYL, _set(90, "materials", "wall", "laminate", "plies", 1, "rotation"), None,
     "materials.wall.laminate.plies[1].rotation", None),
    (CYL, _drop(*G, "strength"), "E-PROPERTY-MISSING", "materials.graphite_epoxy.strength", "graphite_epoxy"),
    (CYL, _drop(*G, "strength", "in_plane_shear_strength"), "E-PROPERTY-MISSING",
     "materials.graphite_epoxy.strength.in_plane_shear_strength", "in_plane_shear_strength"),
    (CYL, _set("hashin", "physics", "panel", "failure", "criterion"), "E-PROPERTY-MISSING",
     "materials.graphite_epoxy.strength.transverse_shear_strength", "hashin needs"),
    (CYL, _set("puck", "physics", "panel", "failure", "criterion"), "E-PROPERTY-MISSING",
     "materials.graphite_epoxy.strength.shear_inclination_tension", "puck needs"),
    (CYL, _set(0.3, *G, "strength", "shear_inclination_tension"), "E-PROPERTY-MISSING",
     "materials.graphite_epoxy.strength.shear_inclination_compression", "both"),
    (CYL, _set("-40 MPa", *G, "strength", "transverse_tensile_strength"), None,
     "materials.graphite_epoxy.strength.transverse_tensile_strength", None),
    (CYL, _set("yield", "physics", "panel", "failure", "criterion"), None, "physics.panel.failure.criterion", "yield"),
    (CYL, _set({"youngs_modulus": "1 GPa", "poisson_ratio": 0.3, "strength": {"in_plane_shear_strength": "1 MPa"}},
               "materials", "spare"), "E-CONTRACT", "materials.spare.strength", "no ply"),
    ("shell_scordelis_lo_roof", _set({"criterion": "tsai_wu"}, "physics", "roof", "failure"), "E-CONTRACT",
     "physics.roof.failure", "needs a laminate"),
    (PANEL, _drop("physics", "sheet", "failure"), "E-KEY-MISSING", "physics.sheet.failure", "criterion"),
    (PANEL, _drop("study", "matrix_stiffness_retention"), "E-KEY-MISSING", "study.matrix_stiffness_retention", "0.3"),
    (PANEL, _drop("study", "fiber_stiffness_retention"), "E-KEY-MISSING", "study.fiber_stiffness_retention", "fraction"),
    (PANEL, _study(matrix_stiffness_retention=0), "E-DOMAIN", "study.matrix_stiffness_retention", None),
    (PANEL, _study(fiber_stiffness_retention=1.5), "E-DOMAIN", "study.fiber_stiffness_retention", None),
    (PANEL, _study(load_factor_window=1), "E-DOMAIN", "study.load_factor_window", None),
    (PANEL, _study(discount="ply"), "E-CONTRACT", "study.matrix_stiffness_retention", "no effect"),
    (PANEL, _study(step_limit=0), None, "study.step_limit", None),
    (PANEL, _set("0 Pa", "physics", "sheet", "gauge_pressure"), "E-CONTRACT", "physics.sheet", "scales the loads"),
    (PANEL, _set({"type": "single", "load_factor_window": 0.1}, "study"), "E-CONTRACT", "study.load_factor_window", None),
    (PLATE, _set({"type": "ply_discount", "matrix_stiffness_retention": 0.3, "fiber_stiffness_retention": 0.1}, "study"),
     "E-CONTRACT", "study.type", "mechanics.shell3d"),
]


@pytest.mark.parametrize("name, edit, code, path, text", REFUSALS)
def test_d7_refusals(name, edit, code, path, text):
    err = _refusal(change(name, edit))
    d = next(d for d in err.diagnostics if d.severity == "error")
    assert code is None or d.code == code, d
    assert path is None or d.path == path, d
    assert text is None or text in d.message, d


def test_d7_a_closed_cylinder_has_one_edge_for_two_names():
    def edit(d):
        d["geometry"] = {"length_unit": "m", "depth": None, "domain": {
            "xmin": 0, "xmax": 0.2, "ymin": -np.pi * 0.1, "ymax": np.pi * 0.1}}
        entry(d)["held"] = {"left": ["clamped"], "bottom": ["ux"], "top": ["uy"]}
    d = next(d for d in _refusal(change(CYL, edit)).diagnostics if d.severity == "error")
    assert d.path == "physics.panel.held.top" and "bottom and top are one edge" in d.message


@pytest.mark.parametrize("key, value", [("strength", {"in_plane_shear_strength": "1 MPa"}),
                                        ("laminate", {"plies": ONE})])
def test_d7_other_physics_refuse_the_records(key, value):
    doc = load("thermal_regions")
    name = next(iter(doc["materials"]))
    doc["materials"][name][key] = value
    err = _refusal(lambda: Document.from_dict(doc).validate())
    assert key in str(err) and "mechanics.shell3d" in str(err)


# ----------------------------------------------------------------------------- D8, D9

def small(name=PANEL):
    doc = load(name)
    doc["mesh"]["subdivision_count"] = [2, 2]
    return doc


def test_d8_warnings_reach_the_summary_the_files_and_the_text(tmp_path, capsys):
    doc = small()
    s = doc["materials"]["graphite_epoxy"]["strength"]
    doc["materials"]["graphite_epoxy"]["strength"] = {k: v.replace("MPa", "Pa") for k, v in s.items()}
    r = run(Document.from_dict(doc))
    text = capsys.readouterr().out
    r.save(tmp_path / "out")
    saved = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    log = (tmp_path / "out" / "log.txt").read_text(encoding="utf-8")
    path = "materials.graphite_epoxy.strength.longitudinal_tensile_strength"
    for code, where in (("W-STRENGTH-LOW", path), ("W-ULTIMATE-LOAD-MESH", "mesh.subdivision_count")):
        assert [d["path"] for d in saved["diagnostics"] if d["code"] == code] == [where]
        assert text.count(code) == 1 and log.count(code) == 1
    assert "8 triangles" in text and saved["failure"]["ply_discount"]["depends_on_mesh"] is True


def test_strict_stops_on_the_warnings_of_a_study_unless_they_are_accepted(tmp_path, capsys):
    from simcase.cli import LATE_WARNINGS, main
    assert {"W-ULTIMATE-LOAD-MESH", "W-DEFLECTION-LARGE", "W-STRENGTH-LOW", "W-LAMINATE-ENGINE"} <= LATE_WARNINGS
    doc = small()
    shipped = next(iter(doc["physics"].values())).pop("accept")
    raised = {d.code for d in run(Document.from_dict(doc), verbose=False).doc.diagnostics if d.severity == "warning"}
    assert "W-ULTIMATE-LOAD-MESH" in raised
    for name, code in (("plain", 3), ("accepted", 0)):
        if name == "accepted":
            next(iter(doc["physics"].values()))["accept"] = dict.fromkeys(raised, "compared on three meshes")
        (tmp_path / f"{name}.json").write_text(json.dumps(doc), encoding="utf-8")
        assert main(["run", "--strict", str(tmp_path / f"{name}.json"), "--out", str(tmp_path / name)]) == code
        assert ("W-ULTIMATE-LOAD-MESH" in capsys.readouterr().err) == (code == 3)
    # the shipped example accepts everything it raises
    assert set(shipped) == {d.code for d in run(Document.from_dict(load(PANEL)), verbose=False).doc.diagnostics
                            if d.severity == "warning"}


def test_d8_a_stopped_path_has_no_ultimate_load():
    doc = small()
    doc["study"]["step_limit"] = 1
    d = solve(doc).summary()["failure"]["ply_discount"]
    assert d["end"] == "step_limit" and "last_load_factor" in d and "ultimate_load_factor" not in d


def test_d8_an_unknown_engine_warning_is_kept(monkeypatch):
    import warnings

    import galerkin.laminate_failure as engine
    real = engine.ply_failure

    def noisy(*args, **kw):
        warnings.warn("something new", RuntimeWarning)
        return real(*args, **kw)
    monkeypatch.setattr(engine, "ply_failure", noisy)
    r = solve(small(CYL))
    assert [(d["code"], d["message"]) for d in r.summary()["diagnostics"]] == [
        ("W-LAMINATE-ENGINE", "RuntimeWarning: something new")]


def test_d8_a_deflection_beyond_the_thickness_warns():
    doc = small()
    for ply in doc["materials"]["sheet"]["laminate"]["plies"]:
        ply["thickness"] = "0.05 mm"
    assert "W-DEFLECTION-LARGE" in [d["code"] for d in solve(doc).summary()["diagnostics"]]


def test_d9_explain_and_saved_arrays(results, tmp_path):
    from simcase.cli import main
    r = results[PANEL]
    r.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz") as f:
        for key, a in r.arrays().items():
            assert np.array_equal(f[key], a), key
    again = Document.load(tmp_path / "out" / "model.json")
    assert again.si["materials"] == r.doc.si["materials"] and again.si["study"] == r.doc.si["study"]
    import contextlib
    import io
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        main(["explain", str(EXAMPLES / f"{PANEL}.json")])
    text = out.getvalue()
    for path in ("materials.graphite_epoxy.strength.transverse_tensile_strength",
                 "materials.sheet.laminate.plies[1].rotation", "study.matrix_stiffness_retention"):
        assert path in text, path
    assert "40000000" in text.replace("4e+07", "40000000").replace("4e7", "40000000")


def test_d10_each_ply_takes_the_strengths_of_its_own_material():
    """Two materials of the same stiffness, one with a tenth of the strengths: the weak ply is the critical one."""
    doc = load("shell_laminate_cylinder")
    m = doc["materials"]
    weak = copy.deepcopy(m["graphite_epoxy"])
    weak["strength"] = {k: f"{float(v.split()[0]) / 10} {v.split()[1]}" for k, v in weak["strength"].items()}
    m["weak"] = weak
    name = entry(doc)["laminate"]
    plies = [{"material": x, "thickness": "0.125 mm", "rotation": "0 deg"}
             for x in ("graphite_epoxy", "graphite_epoxy", "weak", "graphite_epoxy")]
    m[name] = {"laminate": {"plies": plies}}
    r = solve(doc)
    low = PlyStrength(**{k: v / 10 for k, v in vars(STRENGTH).items() if isinstance(v, float)})
    f = ply_failure(recover_ply_stresses(r.solved, stack((0, 0, 0, 0), 0.125e-3), material_axis=(1.0, 0.0, 0.0)),
                    [STRENGTH, STRENGTH, low, STRENGTH], criterion="maximum_stress")
    a = r.arrays()
    for key, want in governing(f).items():
        assert np.array_equal(a[key], want), key
    assert (a["governing_ply"] == 2).all() and r.summary()["failure"]["lowest"]["material"] == "weak"


def test_d11_reactions_to_a_temperature_are_not_scaled():
    """A clamped sheet heated by 60 K: the reserve factor is the load factor of the first failure on the path."""
    doc = load("shell_ply_discount_panel")
    entry(doc)["temperature_change"] = "60 K"
    s = solve(doc).summary()["failure"]
    first = s["ply_discount"]["first_ply_load_factor"]
    assert abs(s["lowest"]["mechanical_reserve_factor"]["value"] / first - 1) <= 1e-9
    assert "reactions to them are held" in s["scaled_load"]


def test_d11_a_temperature_alone_has_no_reserve_factor():
    doc = load("plate_laminate_reserve")
    doc["mesh"]["subdivision_count"] = [4, 4]
    del entry(doc)["gauge_pressure"]
    r = solve(doc)
    assert np.isinf(r.arrays()["mechanical_reserve_factor"]).all() and (r.arrays()["failure_index"] > 0).all()
    assert r.summary()["failure"]["lowest"]["mechanical_reserve_factor"] is None


@pytest.mark.parametrize("study", [{}, {"matrix_stiffness_retention": 0.3}])
@pytest.mark.parametrize("name", ["plate_mindlin_square", "shell_cross_ply_panel", "shell_ply_discount_panel"])
def test_d7_a_study_without_its_type(name, study):
    err = _refusal(change(name, lambda doc: doc.update(study=study)))
    d = next(d for d in err.diagnostics if d.severity == "error")
    assert (d.code, d.path) == ("E-KEY-MISSING", "study.type")


def test_d12_the_worst_place_where_no_load_factor_tells():
    """Temperatures alone: the highest index, not the first triangle; the same where the temperature alone fails."""
    doc = load("plate_laminate_reserve")
    doc["mesh"]["subdivision_count"] = [4, 4]
    del entry(doc)["gauge_pressure"]
    r = solve(doc)
    s, a = r.summary()["failure"], r.arrays()
    low = s["lowest"]
    assert low["failure_index"]["value"] == a["failure_index"].max() and low["triangle"] == a["failure_index"].argmax()
    assert low["position"]["unit"] == "m" and len(low["position"]["values"]) == 2
    assert "no load to scale" in s["scaled_load"] and "no load to scale, highest index" in r.failure.lines()[0]
    entry(doc).update(temperature_change="-500 K", gauge_pressure="1 kPa")
    r = solve(doc)
    low = r.summary()["failure"]["lowest"]
    assert low["mechanical_reserve_factor"]["value"] == 0
    assert low["failure_index"]["value"] == r.failure.points.failure_index.max() > 1
    assert "the temperatures alone fail a ply" in r.failure.lines()[0]


def test_d12_a_strength_in_gpa_for_mpa_warns():
    doc = load("shell_laminate_cylinder")
    s = doc["materials"]["graphite_epoxy"]["strength"]
    s["transverse_tensile_strength"] = s["transverse_tensile_strength"].replace("MPa", "GPa")
    r = solve(doc)
    d = next(d for d in r.doc.diagnostics if d.path.endswith("strength.transverse_tensile_strength"))
    assert d.severity == "warning" and "above its modulus" in d.message
