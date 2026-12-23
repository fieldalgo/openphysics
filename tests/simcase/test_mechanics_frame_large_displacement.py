# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.frame_large_displacement3d: the document, against the engine, in other units, and its refusals.

Gates registered before the implementation (with amendment 1), thresholds as registered:
- L1: each document against galerkin.frame3d.solve_frame_3d_nonlinear called directly with the same SI inputs,
  every array and every critical point bit-identical (the example and the 3D case with inputs built here);
- L2: Lee in cm, kN and GPa against m, N and Pa and against mm, N and MPa: identical arrays when the SI inputs are
  equal bit for bit, else the dimensionless path (λ, u/L) within 1e-10 relative;
- L3: Lee's two limit points listed as "limit" with the engine's load factors; the upper one within G12's
  convergence result (|λ − λ80| ≤ 1e-3 λ80, λ80 = 1.8546559);
- L6: refusals before any solve, each by code and path (at least 12);
- L7: the largest fibre stress against a numpy computation from the end forces and section points, 1e-12 relative;
  W-YIELD-EXCEEDED exactly when a yield_stress is given and exceeded;
- L10: the docs page says what the kind does and does not do, in English and Korean;
- L11: the engine gate's 3D force case (no moments) through the document, bit-identical;
- L12: the bridge to mechanics.frame3d: shear-flexible beams (Φ ≥ 0.1) and one truss bar at 1e-4 of the first
  critical load, displacement within 1e-3 relative (max norm over the nodes).
"""
import copy
import math

import numpy as np
import pytest

import frame_large_cases as cases
from galerkin.frame3d import Member, general_section, rectangle_section, solve_frame_3d_nonlinear
from simcase import Document, DocumentError, run
from simcase import mechanics_frame_large as fl

TYPE = cases.TYPE
#: G12's 80-element λ_max of Lee's frame (the engine's results) and its convergence bound
LEE_LAMBDA_80 = 1.8546559
#: a short Lee path (past the upper limit point) for the unit and stress gates
SHORT = {"control": "arc_length", "arc_length": {"initial": "7 cm", "maximum": "28 cm", "max_steps": 35}}


def _run(doc):
    return run(Document.from_dict(doc), verbose=False)


ENGINE_FIELDS = ("load_factor", "displacement", "rotation", "rotation_quaternion", "frame", "end_forces",
                 "normal_force", "reaction_force", "reaction_moment", "iteration_count", "negative_eigenvalue_count",
                 "determinant_sign", "tangent_asymmetry", "indicator_disagreement")
POINT_FIELDS = ("kind", "load_factor", "bracket_load_factor", "after_step", "displacement", "rotation",
                "null_vector", "left_null_vector", "smallest_eigenvalue", "load_projection", "bracket_width",
                "refined")


def _same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def assert_bit_identical(result, engine):
    """Every array of the document's result and of its record equals the engine's, bit for bit, and so does every
    critical point."""
    s = result.solved
    for key in ENGINE_FIELDS:
        assert _same(getattr(s, key), getattr(engine, key)), key
    assert len(s.critical_points) == len(engine.critical_points)
    for c, d in zip(s.critical_points, engine.critical_points):
        for key in POINT_FIELDS:
            assert _same(getattr(c, key), getattr(d, key)), key
    arrays = result.arrays()
    count, members = engine.end_forces.shape[:2]
    ends = engine.end_forces.reshape(count, members, 2, 2, 3)
    for key, want in (("load_factor", engine.load_factor), ("displacement", engine.displacement),
                      ("rotation", engine.rotation), ("reaction_force", engine.reaction_force),
                      ("reaction_moment", engine.reaction_moment), ("frame_transform", engine.frame),
                      ("end_force", np.ascontiguousarray(ends[:, :, :, 0])),
                      ("end_moment", np.ascontiguousarray(ends[:, :, :, 1]))):
        assert _same(arrays[key], want), key
    order = sorted(engine.critical_points, key=lambda c: c.after_step)
    assert _same(arrays["critical_point_load_factor"], np.array([c.load_factor for c in order]))
    assert list(arrays["critical_point_kind"]) == [c.kind for c in order]
    listed = result.summary()["critical_points"]
    assert [(p["kind"], p["load_factor"]["value"], p["after_step"]) for p in listed] == [
        (c.kind, c.load_factor, c.after_step) for c in order]


# ------------------------------------------------------------------------------------------- the example (L1, L3)

def lee_direct():
    """The example's engine call, every input built here in SI: 20 elements of 6 cm per member, A = 6 cm², I = 2 cm⁴,
    J = 4 cm⁴, κ = 1, E = 720 kN/cm², ν = 0.3, a 1 kN load 24 cm from the knee, out-of-plane motion held."""
    n = 20
    col = [[0.0, 6 * k / 100, 0.0] for k in range(n + 1)]
    beam = [[6 * k / 100, 1.2, 0.0] for k in range(1, n + 1)]
    nodes = np.array(col + beam)
    sec = general_section(cross_section_area=6e-4, second_moment_of_area=(2e-8, 2e-8), torsion_constant=4e-8,
                          shear_correction_factor=(1.0, 1.0), section_points=[(0.0, 0.01), (0.0, -0.01)])
    e = 7.2e9
    g = e / (2.0 * (1.0 + 0.3))
    chain = list(range(n + 1)) + list(range(n + 1, 2 * n + 1))
    members = [Member(chain[k], chain[k + 1], section=sec, youngs_modulus=e, shear_modulus=g,
                      orientation=(0.0, 0.0, 1.0)) for k in range(2 * n)]
    held = {k: ("uz", "rx", "ry") for k in range(2 * n + 1)}
    held[0] = held[2 * n] = ("ux", "uy", "uz", "rx", "ry")
    load = n + 4
    return solve_frame_3d_nonlinear(
        nodes, members, held=held, force={load: np.array([0.0, -1000.0, 0.0])}, control="arc_length",
        arc_length={"initial": 0.07, "maximum": 0.28, "max_steps": 400, "stop_displacement": (load, "uy", -0.9)},
        critical_points=True)


@pytest.fixture(scope="module")
def lee():
    return _run(cases.lee_example()), lee_direct()


def test_l1_the_example_is_the_engine_bit_for_bit(lee):
    result, engine = lee
    assert_bit_identical(result, engine)
    assert result.summary()["complete"] is True


def test_l3_lee_lists_both_limit_points_with_the_engine_s_load_factors(lee):
    result, engine = lee
    points = result.summary()["critical_points"]
    assert [p["kind"] for p in points] == ["limit", "limit"]
    assert [p["load_factor"]["value"] for p in points] == [c.load_factor for c in engine.critical_points]
    upper = points[0]["load_factor"]["value"]
    assert abs(upper - LEE_LAMBDA_80) <= 1e-3 * LEE_LAMBDA_80          # G12's bound
    assert points[1]["load_factor"]["value"] < 0
    s = result.summary()
    assert s["full_load_reached"] is True and "load_above_limit" not in s
    assert not [d for d in s["diagnostics"] if d["code"] == "W-LOAD-ABOVE-LIMIT"]


def test_the_example_summary_and_record(lee, tmp_path):
    result, _ = lee
    s = result.summary()
    assert s["result_format"] == fl.RESULT_FORMAT and s["field_layout"] == fl.FIELD_LAYOUT
    assert s["material_model"] == "linear elastic" and s["notes"][0]["topic"] == "elastic"
    assert s["state_count"] == len(result.solved.load_factor)
    assert s["maximum_displacement"]["state"] == s["state_count"] - 1
    assert s["field_units"]["end_force"] == "N" and s["field_units"]["end_moment"] == "N m"
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz") as saved:
        for key, value in result.arrays().items():
            assert _same(saved[key], value), key


# ------------------------------------------------------------------------------------------- L2

@pytest.fixture(scope="module")
def lee_units():
    return {u: _run(cases.lee(path=SHORT, units=u)) for u in ("cm", "m", "mm")}


def _member_values(member):
    s = member.section
    return (member.start, member.end, member.youngs_modulus, member.shear_modulus, member.kind, member.orientation,
            s.cross_section_area, tuple(s.second_moment_of_area), s.torsion_constant, tuple(s.shear_correction_factor),
            tuple(map(tuple, s.section_points)))


def _same_si_inputs(a, b):
    """Whether two runs got the same SI inputs, bit for bit (nodes, members, sections, loads, path)."""
    ka, kb = fl.solver_inputs(a.doc, a.model), fl.solver_inputs(b.doc, b.model)
    return (_same(a.model.nodes, b.model.nodes)
            and [_member_values(m) for m in a.model.members] == [_member_values(m) for m in b.model.members]
            and sorted(ka["force"]) == sorted(kb["force"])
            and all(_same(ka["force"][k], kb["force"][k]) for k in ka["force"])
            and ka["held"] == kb["held"] and ka["arc_length"] == kb["arc_length"])


@pytest.mark.parametrize("units", ["m", "mm"])
def test_l2_units(lee_units, units):
    a, b = lee_units["cm"], lee_units[units]
    same_inputs = _same_si_inputs(a, b)
    if same_inputs:
        for key, value in a.arrays().items():
            assert _same(value, b.arrays()[key]), key
    else:                                                     # the dimensionless path
        length = 1.2
        assert np.allclose(a.solved.load_factor, b.solved.load_factor, rtol=1e-10, atol=0)
        assert np.max(np.abs(a.solved.displacement - b.solved.displacement)) / length <= 1e-10
    assert len(a.solved.load_factor) == 36


# ------------------------------------------------------------------------------------------- L6

def _refused(doc, monkeypatch):
    monkeypatch.setattr(fl, "_engine", lambda: pytest.fail("a refusal reached the solve"))
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1, errors
    return errors[0].code, errors[0].path


def _short_lee():
    return cases.lee(path=SHORT)


def _edit(change):
    doc = _short_lee()
    change(doc, doc["physics"]["frame"], doc["geometry"]["frame"])
    return doc


REFUSALS = {
    "member_loads": (lambda d, e, f: e.update(member_loads=[{"member": "beam1", "line_force_density":
                                                              ["0 N/m", "-1 N/m", "0 N/m"]}]),
                     "E-KEY-UNKNOWN", "physics.frame.member_loads"),
    "springs": (lambda d, e, f: e.update(springs={"knee": {"ux": "1 kN/m"}}), "E-KEY-UNKNOWN", "physics.frame.springs"),
    "prescribed": (lambda d, e, f: e.update(prescribed={"knee": {"ux": "1 mm"}}), "E-KEY-UNKNOWN",
                   "physics.frame.prescribed"),
    "gravity": (lambda d, e, f: e.update(gravitational_acceleration=["0 m/s^2", "-9.81 m/s^2", "0 m/s^2"]),
                "E-KEY-UNKNOWN", "physics.frame.gravitational_acceleration"),
    "station_count": (lambda d, e, f: e.update(station_count=11), "E-KEY-UNKNOWN", "physics.frame.station_count"),
    "mode_count": (lambda d, e, f: e.update(mode_count=2), "E-KEY-UNKNOWN", "physics.frame.mode_count"),
    "release": (lambda d, e, f: f["members"]["beam2"].update(released={"start": ["rz"]}), "E-CONTRACT",
                "geometry.frame.members.beam2.released"),
    "one rotation held": (lambda d, e, f: e["held"].update(c5=["uz", "rx"]), "E-CONTRACT", "physics.frame.held.c5"),
    "3D moment": (lambda d, e, f: e["nodal_loads"][0].update(moment=["1 N m", "0 N m", "0 N m"]), "E-CONTRACT",
                  "physics.frame.nodal_loads[0].moment"),
    "factors not increasing": (lambda d, e, f: e.update(path={"control": "load",
                                                               "load_factors": {"values": [0.5, 1.0, 1.0]}}),
                               "E-DOMAIN", "physics.frame.path.load_factors[2]"),
    "unknown arc-length key": (lambda d, e, f: e["path"]["arc_length"].update(step="1 cm"), "E-KEY-UNKNOWN",
                               "physics.frame.path.arc_length.step"),
    "stop node unknown": (lambda d, e, f: e["path"]["arc_length"].update(
        stop_displacement={"node": "lod", "component": "uy", "value": "-10 mm"}), "E-SELECTION-UNKNOWN",
        "physics.frame.path.arc_length.stop_displacement.node"),
    "arc_length under load control": (lambda d, e, f: e["path"].update(control="load",
                                                                       load_factors={"values": [1.0]}),
                                      "E-CONTRACT", "physics.frame.path.arc_length"),
    "minimum above initial": (lambda d, e, f: e["path"]["arc_length"].update(minimum="10 cm"), "E-DOMAIN",
                              "physics.frame.path.arc_length.initial"),
    "no nodal loads": (lambda d, e, f: e.pop("nodal_loads"), "E-KEY-MISSING", "physics.frame.nodal_loads"),
    "zero load": (lambda d, e, f: e.update(nodal_loads=[{"node": "load", "force": ["0 N", "0 N", "0 N"]}]),
                  "E-DOMAIN", "physics.frame.nodal_loads"),
    "first factor not positive": (lambda d, e, f: e.update(path={"control": "load",
                                                                  "load_factors": {"values": [0.0, 1.0]}}),
                                  "E-DOMAIN", "physics.frame.path.load_factors[0]"),
    "no path": (lambda d, e, f: e.pop("path"), "E-KEY-MISSING", "physics.frame.path"),
}


@pytest.mark.parametrize("name", list(REFUSALS))
def test_l6_refusals_before_any_solve_by_code_and_path(name, monkeypatch):
    change, code, path = REFUSALS[name]
    assert _refused(_edit(change), monkeypatch) == (code, path)


def test_l6_count():
    assert len(REFUSALS) >= 12


def test_l6_the_refused_keys_speak_the_kind_s_words(monkeypatch):
    doc = _edit(lambda d, e, f: e.update(member_loads=[]))
    monkeypatch.setattr(fl, "_engine", lambda: pytest.fail("a refusal reached the solve"))
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    assert "takes nodal loads only" in str(err.value)
    doc = _edit(lambda d, e, f: e["nodal_loads"][0].update(moment=["1 N m", "0 N m", "0 N m"]))
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    assert "semi-tangential moments are not supported in this version" in str(err.value)


def test_a_planar_moment_is_taken():
    """A moment normal to the plane of a planar frame runs (the out-of-plane rotations are held)."""
    doc = _edit(lambda d, e, f: e["nodal_loads"][0].update(moment=["0 N m", "0 N m", "1 N m"]))
    doc["physics"]["frame"]["path"] = {"control": "load", "load_factors": {"values": [0.5, 1.0]}}
    result = _run(doc)
    assert result.summary()["complete"] is True


# ------------------------------------------------------------------------------------------- L7

def fibre_stress_numpy(result):
    """The largest |σ| = |N/A + My z/Iy − Mz y/Iz| per state over every member, both ends and the section points,
    from the engine's end forces (start: the nodes' forces on the member with the sign of the start face)."""
    ends = np.asarray(result.solved.end_forces)
    out = np.zeros(ends.shape[0])
    for i, member in enumerate(result.model.members):
        sec = member.section
        y, z = np.asarray(sec.section_points, float).T
        iy, iz = sec.second_moment_of_area
        for base in (0, 6):
            n, my, mz = ends[:, i, base], ends[:, i, base + 4], ends[:, i, base + 5]
            sigma = np.abs(n[:, None] / sec.cross_section_area + my[:, None] * z / iy - mz[:, None] * y / iz)
            out = np.maximum(out, sigma.max(axis=1))
    return out


def test_l7_the_largest_fibre_stress_against_numpy(lee_units):
    result = lee_units["cm"]
    want = fibre_stress_numpy(result)
    got = np.abs(result.arrays()["maximum_normal_stress"])
    assert np.max(np.abs(got - want)) <= 1e-12 * np.max(want)
    s = result.summary()["largest_fibre_stress"]
    k = int(np.argmax(want))
    assert s["state"] == k and abs(abs(s["value"]) - want[k]) <= 1e-12 * want[k]


@pytest.mark.parametrize("ratio,warned", [(0.5, True), (2.0, False)])
def test_l7_w_yield_exceeded_exactly_when_exceeded(lee_units, ratio, warned):
    peak = float(np.max(fibre_stress_numpy(lee_units["cm"])))
    doc = cases.lee(path=SHORT)
    doc["materials"]["lee"]["yield_stress"] = f"{ratio * peak:.17g} Pa"
    result = _run(doc)
    found = [d for d in result.doc.diagnostics if d.code == "W-YIELD-EXCEEDED"]
    assert bool(found) is warned
    if warned:
        first = int(np.argmax(fibre_stress_numpy(result) > ratio * peak))
        assert found[0].path == "materials.lee.yield_stress"
        assert f"first at state {first} " in found[0].message and "not physical" in found[0].message


def test_l7_a_section_without_points_is_not_available():
    doc = cases.lee(path={"control": "load", "load_factors": {"values": [0.5]}})
    del doc["geometry"]["frame"]["sections"]["lee"]["section_points"]
    s = _run(doc).summary()
    assert s["largest_fibre_stress"] == "not available"
    assert len(s["largest_fibre_stress_not_available"]) == 40


# ------------------------------------------------------------------------------------------- L11

SPACE_PATH = {"control": "arc_length", "arc_length": {"initial": "0.01 m", "maximum": "0.05 m", "max_steps": 30}}


def space_direct():
    """The 3D force case with every input built here (test_frame3d_nonlinear.space_frame, in SI)."""
    e, nu = 210e9, 0.3
    g = e / (2.0 * (1.0 + nu))
    nodes = np.array(cases.SPACE_NODES, float)
    secs = {"slender": rectangle_section(width=0.05, height=0.08, poisson_ratio=nu),
            "stocky": rectangle_section(width=0.5, height=0.7, poisson_ratio=nu)}
    bar = general_section(cross_section_area=2e-4, second_moment_of_area=(1e-9, 1e-9), torsion_constant=1e-9,
                          shear_correction_factor=(1, 1))
    members = [Member(i, j, section=secs[s], youngs_modulus=e, shear_modulus=g, orientation=o)
               for (i, j, s), o in zip(cases.SPACE_BEAMS, cases.space_orientations())]
    members += [Member(0, 4, section=bar, youngs_modulus=e, kind="truss"),
                Member(3, 4, section=bar, youngs_modulus=e, kind="truss")]
    return solve_frame_3d_nonlinear(nodes, members, held={0: "clamped", 3: "pinned"},
                                    force={4: (3e3, -2e3, -5e3), 2: (1e3, 1e3, 0.0)}, control="arc_length",
                                    arc_length={"initial": 0.01, "maximum": 0.05, "max_steps": 30})


def test_l11_the_3d_force_case_is_the_engine_bit_for_bit():
    result = _run(cases.space_frame(SPACE_PATH))
    engine = space_direct()
    assert_bit_identical(result, engine)
    assert len(engine.load_factor) == 31 and np.max(np.abs(engine.displacement[-1])) > 0.1


# ------------------------------------------------------------------------------------------- L12

def _bridge(physics_type, factor):
    beams = tuple((i, j, "stocky") for i, j, _ in cases.SPACE_BEAMS)
    doc = cases.space_frame({"control": "load", "load_factors": {"values": [1.0]}}, beams=beams, bars=((0, 4),),
                            force_scale=factor)
    frame = doc["geometry"]["frame"]
    frame["subdivision_count"] = 4
    frame["members"]["bar04"]["subdivision_count"] = 1
    entry = doc["physics"]["frame"]
    if physics_type != TYPE:
        del entry["path"]
        entry["type"] = physics_type
        if physics_type == "mechanics.frame_buckling3d":
            entry["mode_count"] = 1
    return doc


def test_l12_the_bridge_to_the_linear_kind():
    """Post hoc (recorded): the frame has no limit point on its path (an arc-length trial reached λ = 5e5 without
    one), so its first critical load is taken from mechanics.frame_buckling3d."""
    buckling = _run(_bridge("mechanics.frame_buckling3d", 1.0))
    critical = float(buckling.solved.load_factor[0])
    factor = 1e-4 * critical
    nonlinear = _run(_bridge(TYPE, factor))
    linear = _run(_bridge("mechanics.frame3d", factor))
    model = nonlinear.model
    for i, member in enumerate(model.members):            # the beams are shear-flexible
        if member.kind != "beam":
            continue
        length = float(np.linalg.norm(model.nodes[member.end] - model.nodes[member.start]))
        sec = member.section
        phi = [12 * member.youngs_modulus * inertia / (kappa * member.shear_modulus * sec.cross_section_area
                                                       * length ** 2)
               for inertia, kappa in zip(sec.second_moment_of_area, sec.shear_correction_factor[::-1])]
        assert min(phi) >= 0.1, (i, phi)
    assert sum(m.kind == "truss" for m in model.members) == 1
    u_nl = nonlinear.solved.displacement[-1]
    u_lin = linear.solved.displacement
    error = np.max(np.linalg.norm(u_nl - u_lin, axis=1)) / np.max(np.linalg.norm(u_lin, axis=1))
    assert error <= 1e-3, error


# ------------------------------------------------------------------------------------------- L10

DOC_PAGES = {"en": cases.ROOT / "docs/packages/simcase/frame_large_displacement3d.md",
             "ko": cases.ROOT / "docs/locales/ko/pages/packages/simcase/frame_large_displacement3d.md"}
#: what the page must say in each language (L10, and the sentences of L13)
DOC_PHRASES = {
    "en": ["no follower loads", "semi-tangential moments are not in this version", "stays linear elastic",
           "W-YIELD-EXCEEDED", "no end releases", "member loads", "springs", "gravity", "temperature",
           "chosen after a trial", "a perfect column stays straight on this path", "E-PATH-STOPPED",
           "small sideways load"],
    "ko": ["종동 하중은 없습니다", "반접선 모멘트는 이 판에 없습니다", "선형 탄성으로 남습니다", "W-YIELD-EXCEEDED",
           "끝 해제", "부재 하중", "스프링", "중력", "온도", "시험 계산 뒤에 고른", "완전 기둥은 이 경로에서 곧게 남습니다",
           "E-PATH-STOPPED", "작은 옆 하중"],
}


@pytest.mark.parametrize("language", ["en", "ko"])
def test_l10_the_page_says_what_the_kind_does_and_does_not_do(language):
    text = " ".join(DOC_PAGES[language].read_text(encoding="utf-8").split()).lower()    # lines joined
    missing = [p for p in DOC_PHRASES[language] if p.lower() not in text]
    assert not missing, missing
