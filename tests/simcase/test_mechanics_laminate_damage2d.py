# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.laminate_damage2d: the registered checks D1 and D3 to D10 through documents."""
import copy
import json
import os
import subprocess
import sys
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import simcase
from galerkin import laminate_crack_band as cb
from galerkin.laminate_failure import PlyStrength
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import ShellMesh, rectangle_mesh
from simcase import Document, examples
from simcase import mechanics_laminate_damage2d as ld
from simcase.diagnostics import DocumentError

ROOT = Path(__file__).resolve().parents[2]
STRIP, HOLE = (examples.EXAMPLES[n] for n in ("laminate_damage_strip", "laminate_damage_open_hole"))
PULL, COUPON, CARBON = "physics.pull.", "geometry.components.coupon.", "materials.carbon."
PLIES = "materials.laminate.laminate."
CODES = {"W-LAMINATE-DAMAGE-EXPERIMENTAL", "W-CRACK-MESH-LINES", "W-ULTIMATE-LOAD-MESH", "W-STRENGTH-LOWERED",
         "W-ULTIMATE-NOT-REACHED", "W-WINDOW-ENERGY", "W-LAMINATE-ENGINE", "W-CRACKS-SIDE-BY-SIDE",
         "W-TOOTH-COUNT", "W-EDGE-STRESS"}


def changed(tree, changes):
    """A copy of ``tree`` with each dotted path of ``changes`` set (None deletes the key)."""
    out = copy.deepcopy(tree)
    for path, value in changes.items():
        *parents, last = path.split(".")
        node = out
        for key in parents:
            node = node.setdefault(key, {})
        if value is None:
            del node[last]
        else:
            node[last] = value
    return out


def ply(angle, thickness="0.131 mm", material="carbon"):
    return {"material": material, "thickness": thickness, "rotation": f"{angle} deg"}


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


@pytest.fixture(scope="module")
def solved():
    return {"strip": run(STRIP), "hole": run(HOLE)}


# -- D1, D5: the engine called by hand ----------------------------------------------------------------------------

ELASTIC = dict(youngs_modulus=(171.42e9, 9.08e9), poisson_ratio=0.32, shear_modulus=(5.29e9, 5.29e9, 3e9),
               linear_expansion_coefficient=(-5.5e-6, 25.8e-6))
STRENGTH = PlyStrength(longitudinal_tensile_strength=2326.2e6, longitudinal_compressive_strength=1200.1e6,
                       transverse_tensile_strength=62.3e6, transverse_compressive_strength=199.8e6,
                       in_plane_shear_strength=92.3e6)
ENERGY = cb.PlyFractureEnergy(fiber_tension_fracture_energy=81.5e3, fiber_compression_fracture_energy=106.3e3,
                              matrix_tension_fracture_energy=277.4, matrix_compression_fracture_energy=1309.2,
                              shear_fracture_energy=787.9)


def by_hand(result, angles, thickness, **change):
    """solve_crack_band_shell on the document's mesh, plies and supports written out here."""
    m = result.mesh
    t = np.asarray(m.triangles)
    a = np.asarray(m.nodes)[t]
    assert np.all(np.cross(np.c_[a[:, 1]-a[:, 0], 0*a[:, 0, 0]], np.c_[a[:, 2]-a[:, 0], 0*a[:, 0, 0]])[:, 2] > 0)
    every = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    shell = ShellMesh(np.c_[m.nodes, np.zeros(len(m.nodes))], t, {**m.boundary_edges, "all": every})
    layers = [OrthotropicPly(thickness=h, rotation=np.deg2rad(q), **ELASTIC) for q, h in zip(angles, thickness)]
    kw = dict(layers=layers, strengths=STRENGTH, fracture_energies=ENERGY, tooth_count=10, criterion="hashin_rotem",
              material_axis=(0.0, 1.0, 0.0), prescribed={"top": (lambda p: np.tile([0.0, 1e-5, 0.0], (len(p), 1)),
                                                                 np.zeros_like)})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cb.solve_crack_band_shell(shell, **{**kw, **change})


def same(solved, engine):
    for name in cb.CrackBandFailure.__dataclass_fields__:
        assert np.array_equal(getattr(solved, name), getattr(engine, name)), name


HELD = {"all": ("uz", "rx", "ry"), "bottom": ("ux", "uy", "rz")}


def test_d1_the_examples_equal_engine_calls_written_out(solved):
    same(solved["strip"].solved, by_hand(solved["strip"], [90], [0.131e-3], held=HELD))
    hole = solved["hole"]
    engine = by_hand(hole, [0, 90], [0.262e-3, 0.262e-3], held={**HELD, "left": ("ux", "rz")},
                     temperature_change=-155.0, step_limit=60)
    same(hole.solved, engine)
    arrays = hole.arrays()
    assert np.array_equal(arrays["force"], engine.load_carried*engine.intact_load/1e-5)
    assert np.array_equal(arrays["displacement"], engine.load_factor*1e-5)
    assert np.array_equal(arrays["matrix_damage"], engine.matrix_damage)


def test_d5_summed_plies_equal_the_plies_on_their_own(solved):
    hole = solved["hole"]
    assert [p["solved_ply"] for p in hole.summary()["plies"]] == [0, 1, 1, 0]
    apart = by_hand(hole, [0, 90, 90, 0], [0.131e-3]*4, held={**HELD, "left": ("ux", "rz")},
                    temperature_change=-155.0, step_limit=60)
    assert np.abs(apart.load_factor/hole.solved.load_factor-1).max() <= 1e-9
    assert np.abs(apart.dissipated_energy/hole.solved.dissipated_energy-1).max() <= 1e-9
    for step in range(60):
        one, other = ({(int(f), int(p) if n else [0, 1, 1, 0][int(p)], str(m)) for f, p, m in zip(
            r.event_facet[r.event_step == step], r.event_ply[r.event_step == step], r.event_mode[r.event_step == step])}
            for n, r in ((1, hole.solved), (0, apart)))
        assert one == other


# -- D3, D4: force and units --------------------------------------------------------------------------------------

@pytest.mark.parametrize("angles, poisson, cooling", [((0,), 0.0, 0), ((0,), 0.0, -100), ((30, -30, -30, 30), 0.32, 0),
                                                      ((30, -30, -30, 30), 0.32, -100)])
def test_d3_the_force_of_a_uniformly_strained_sheet(angles, poisson, cooling):
    """Sides held across the pull, so the strain is uniform: N against sum t Q (strain - alpha dT) worked out here."""
    r = run(changed(STRIP, {PLIES+"plies": [ply(a) for a in angles], PULL+"step_limit": 1,
                            CARBON+"orthotropic.poisson_ratio": poisson, PULL+"temperature_change": f"{cooling} K",
                            PULL+"held": {"bottom": ["x", "y"], "left": ["x"], "right": ["x"]}}))
    e1, e2, g12, alpha = 171.42e9, 9.08e9, 5.29e9, np.diag([-5.5e-6, 25.8e-6])
    c = np.array([[e1, poisson*e2], [poisson*e2, e2]])/(1-poisson**2*e2/e1)

    def force(factor):
        total = 0.0
        for angle in np.pi/2+np.deg2rad(angles):                           # the fibre angle zero is along y
            turn = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
            strain = turn@np.diag([0.0, factor*1e-5/6e-3])@turn.T-cooling*alpha
            normal, shear = c@np.diag(strain), 2*g12*strain[0, 1]
            total += 0.131e-3*4e-3*(turn.T@np.array([[normal[0], shear], [shear, normal[1]]])@turn)[1, 1]
        return total

    assert abs(r.force[0]/force(r.solved.load_factor[0])-1) <= 1e-9
    assert abs(r.thermal_force-force(0.0)) <= 1e-9*abs(r.force[0])


def test_d4_units(solved):
    """The strip in m, Pa and J/m^2: the same mesh, forces and events."""
    si = changed(STRIP, {
        COUPON+"length_unit": "m", COUPON+"domain": {"xmin": 0, "xmax": 0.004, "ymin": 0, "ymax": 0.006},
        CARBON+"orthotropic": {"youngs_modulus": ["171.42e9 Pa", "9.08e9 Pa"], "poisson_ratio": 0.32,
                               "shear_modulus": ["5.29e9 Pa", "5.29e9 Pa", "3e9 Pa"]},
        CARBON+"strength": {k: f"{getattr(STRENGTH, k):.10g} Pa" for k in STRIP["materials"]["carbon"]["strength"]},
        CARBON+"fracture_energy": {k: f"{getattr(ENERGY, k):.10g} N/m" for k in ld.ENERGIES},
        PLIES+"plies": [{"material": "carbon", "thickness": "1.31e-4 m", "rotation": f"{np.pi/2!r} rad"}],
        PULL+"prescribed_displacement": {"top": ["0 m", "1e-5 m"]}, "mesh.element_size": "5e-4 m"})
    a, b = solved["strip"], run(si)
    assert np.abs(b.force/a.force-1).max() <= 1e-9 and np.abs(b.grip_displacement/a.grip_displacement-1).max() <= 1e-9
    assert np.array_equal(a.solved.event_facet, b.solved.event_facet)
    assert np.array_equal(a.solved.event_mode, b.solved.event_mode)


# -- D13 to D17: a moving side that may get narrower ----------------------------------------------------------------

FREE = {PULL+"prescribed_displacement": {"top": {"y": "0.01 mm"}}, PULL+"held": {"bottom": ["y"], "left": ["x"]}}


def test_d13_a_ply_pulled_across_its_fibres_breaks_at_its_strength(solved):
    """62.3 MPa on 4 mm x 0.131 mm. The clamped grip of the shipped strip starts 2 % lower, at its corner."""
    r = run(changed(STRIP, FREE))
    strength = 62.3e6*4e-3*0.131e-3
    assert r.force[0] == pytest.approx(strength, rel=1e-9) and r.force.max() == pytest.approx(strength, rel=1e-9)
    assert r.first_damage()["at_grip"] is None and r.summary()["moving_side_free"] == ["x"]
    assert "top moves by y 0.01 mm, x free at load factor 1" in r.doc.summary()
    assert solved["strip"].force.max() < 0.99*strength and solved["strip"].first_damage()["at_grip"]
    assert solved["strip"].summary()["moving_side_free"] == []


@pytest.mark.parametrize("angles", [(0, 90, 90, 0), (0, 45, -45, 90, 90, -45, 45, 0)])
@pytest.mark.parametrize("cooling", [0.0, -155.0])
def test_d14_first_damage_of_a_laminate_in_plain_tension(angles, cooling):
    """Against laminate theory written out here: no force across the pull, Hashin-Rotem in every ply."""
    r = run(changed(STRIP, {**FREE, PLIES+"plies": [ply(a) for a in angles], PULL+"step_limit": 1,
                            PULL+"temperature_change": f"{cooling} K"}))
    e1, e2, nu, g, t = 171.42e9, 9.08e9, 0.32, 5.29e9, 0.131e-3
    d = 1-nu**2*e2/e1
    q = np.array([[e1/d, nu*e2/d, 0], [nu*e2/d, e2/d, 0], [0, 0, g]])
    plies = []
    for a in np.deg2rad(angles):                          # strain (along the pull, across it, shear) to the ply's axes
        c, s = np.cos(a), np.sin(a)
        plies.append(np.array([[c*c, s*s, c*s], [s*s, c*c, -c*s], [-2*c*s, 2*c*s, c*c-s*s]]))
    free = cooling*np.array([-5.5e-6, 25.8e-6, 0])
    stiffness = sum(t*m.T@q@m for m in plies)
    heat = sum(t*m.T@q@free for m in plies)

    def strain(pull):
        across = np.linalg.solve(stiffness[1:, 1:], heat[1:]-stiffness[1:, 0]*pull)
        return np.array([pull, *across])
    fixed, whole = strain(0.0), strain(1.0)
    found = []
    for m in plies:
        s0, s1 = q@(m@fixed-free), q@(m@(whole-fixed))
        for sign, x in ((1, 2326.2e6), (-1, 1200.1e6)):
            found.append((sign*x-s0[0])/s1[0])
        for sign, y in ((1, 62.3e6), (-1, 199.8e6)):
            a, b, c = (sum(k) for k in zip(*((s1[i]**2/w**2, 2*s0[i]*s1[i]/w**2, s0[i]**2/w**2) for i, w in ((1, y), (2, 92.3e6)))))
            found += [z for z in np.roots([a, b, c-1]).real if sign*(s0[1]+z*s1[1]) > 0]
    pull = min(z for z in found if z > 0)
    force = 4e-3*(stiffness[0]@strain(pull)-heat[0])
    assert r.force[0] == pytest.approx(force, rel=1e-9)
    assert r.grip_displacement[0] == pytest.approx(pull*6e-3, rel=1e-9)


def test_d15_d16_the_object_is_the_engines_and_the_unit_does_not_matter():
    r = run(changed(STRIP, FREE))
    same(r.solved, by_hand(r, [90], [0.131e-3], held={"all": ("uz", "rx", "ry"), "bottom": ("uy",), "left": ("ux",)},
                           prescribed={"top": {"uy": 1e-5}}))
    metres = run(changed(STRIP, {**FREE, PULL+"prescribed_displacement": {"top": {"y": "1e-5 m"}}}))
    assert np.abs(metres.force/r.force-1).max() <= 1e-9


def test_d17_a_part_that_can_still_slide_is_refused_with_the_motion():
    with pytest.raises(DocumentError, match="it can move along x"):
        run(changed(STRIP, {**FREE, PULL+"held": {"bottom": ["y"]}}))


# -- D18, D19: a strip sheared between its short sides -------------------------------------------------------------

@pytest.mark.parametrize("size, poisson", [(0.5, 0.0), (0.5, 0.32), (0.25, 0.32)])
def test_d18_d19_sides_that_may_turn_shear_a_strip_to_its_strength(size, poisson):
    """Uniform shear: S/(G12 gamma) and S w t. Between clamped grips it starts early beside one, and that is said."""
    def sheared(top, bottom):
        r = run(changed(STRIP, {COUPON+"domain": dict(xmin=0, xmax=12, ymin=0, ymax=4.5), PULL+"step_limit": 2,
                                CARBON+"orthotropic.poisson_ratio": poisson, "mesh": {"element_size": f"{size} mm"},
                                PULL+"prescribed_displacement": {"top": top},
                                PULL+"held": {"bottom": bottom, "left": ["y"], "right": ["y"]}}))
        return r, r.solved.load_factor[0]*1e-5/4.5e-3*5.29e9/92.3e6, r.force[0]/(92.3e6*12e-3*0.131e-3)
    free, factor, force = sheared({"x": "0.01 mm", "y": "0 mm"}, {"x": "0 mm", "y": "0 mm"})
    assert factor == pytest.approx(1, abs=1e-9) and force == pytest.approx(1, abs=1e-9)
    assert "bottom x+y, free to turn" in free.doc.summary()
    clamped, factor, _ = sheared(["0.01 mm", "0 mm"], ["x", "y"])
    assert factor < 0.95 and clamped.first_damage()["at_grip"] in ("top", "bottom")


# -- D6: refusals -------------------------------------------------------------------------------------------------

HOLES = HOLE["geometry"]["components"]["coupon"]["features"]
REFUSED = [
    (STRIP, {CARBON+"fracture_energy": None}, "E-PROPERTY-MISSING", CARBON+"fracture_energy"),
    (STRIP, {CARBON+"fracture_energy.shear_fracture_energy": None}, "E-PROPERTY-MISSING",
     CARBON+"fracture_energy.shear_fracture_energy"),
    (STRIP, {CARBON+"strength.in_plane_shear_strength": None}, "E-PROPERTY-MISSING",
     CARBON+"strength.in_plane_shear_strength"),
    (STRIP, {PULL+"failure.criterion": "tsai_wu"}, "E-CONTRACT", PULL+"failure.criterion"),
    (STRIP, {PULL+"tooth_count": None}, "E-KEY-MISSING", PULL+"tooth_count"),
    (STRIP, {PULL+"tooth_count": 1}, "E-DOMAIN", PULL+"tooth_count"),
    (STRIP, {PULL+"tooth_count": 9}, "E-DOMAIN", PULL+"tooth_count"),
    (STRIP, {PULL+"load_factor_window": 1.0}, "E-DOMAIN", PULL+"load_factor_window"),
    (STRIP, {PULL+"end_load_ratio": -0.1}, "E-DOMAIN", PULL+"end_load_ratio"),
    (STRIP, {PULL+"step_limit": 0}, "E-DOMAIN", PULL+"step_limit"),
    (STRIP, {PLIES+"plies": [ply(0), ply(90)]}, "E-CONTRACT", PLIES+"plies"),
    (HOLE, {PLIES+"plies": [ply(0), ply(45)]}, "E-CONTRACT", PULL+"symmetry[0]"),
    (HOLE, {PULL+"symmetry": ["outer"]}, "E-CONTRACT", PULL+"symmetry[0]"),
    (STRIP, {PULL+"prescribed_displacement": {"top": ["0 mm", "0 mm"]}}, "E-DOMAIN",
     PULL+"prescribed_displacement.top"),
    (STRIP, {PULL+"prescribed_displacement": {"top": ["0 mm", "1 um"], "left": ["0 mm", "2 um"]}}, "E-CONTRACT",
     PULL+"prescribed_displacement.left"),
    (STRIP, {PULL+"prescribed_displacement": {"top": {}}}, "E-KEY-MISSING", PULL+"prescribed_displacement.top"),
    (STRIP, {PULL+"prescribed_displacement": {"top": {"z": "1 um"}}}, "E-KEY-UNKNOWN", PULL+"prescribed_displacement.top.z"),
    (STRIP, {PULL+"prescribed_displacement": {"top": {"y": "0 mm"}}}, "E-DOMAIN", PULL+"prescribed_displacement.top"),
    (STRIP, {PULL+"prescribed_displacement": {"top": ["1 um"]}}, "E-VALUE-FORM", PULL+"prescribed_displacement.top"),
    (STRIP, {PULL+"prescribed_displacement": {"top": {"y": "1 um"}}, PULL+"held": {"bottom": ["y"], "right": ["y"]}},
     "E-CONTRACT", PULL+"held.right"),
    (STRIP, {PULL+"held": {"bottom": {}}}, "E-KEY-MISSING", PULL+"held.bottom"),
    (STRIP, {PULL+"held": {"bottom": {"y": "0 mm", "rz": "0 rad"}}}, "E-KEY-UNKNOWN", PULL+"held.bottom.rz"),
    (STRIP, {PULL+"held": {"bottom": {"x": "0 mm", "y": "1 um"}}}, "E-DOMAIN", PULL+"held.bottom.y"),
    (STRIP, {PULL+"held": {"top": ["x"]}}, "E-CONTRACT", PULL+"held.top"),
    (STRIP, {PULL+"held": {"lid": ["x"]}}, "E-SELECTION-UNKNOWN", PULL+"held.lid"),
    (STRIP, {COUPON+"depth": "1 mm"}, "E-CONTRACT", COUPON+"depth"),
    (STRIP, {PULL+"traction": {"top": ["0 Pa", "1 Pa"]}}, "E-CONTRACT", PULL+"traction"),
    (STRIP, {PULL+"gauge_pressure": "1 Pa"}, "E-CONTRACT", PULL+"gauge_pressure"),
    (STRIP, {PULL+"point_forces": []}, "E-CONTRACT", PULL+"point_forces"),
    (STRIP, {PULL+"layers": []}, "E-CONTRACT", PULL+"layers"),
    (STRIP, {"study.type": "sweep"}, "E-CONTRACT", "study.type"),
    (STRIP, {"results.plots": True}, "E-CONTRACT", "results.plots"),
    (STRIP, {PULL+"held": None}, "E-KEY-MISSING", PULL+"held"),
    (STRIP, {PULL+"held": {"left": ["x"]}}, "E-KEY-MISSING", PULL+"held"),
    (STRIP, {PULL+"held": {"bottom": ["y"], "left": ["y"]}}, "E-CONTRACT", PULL+"held.left"),
    (HOLE, {PULL+"prescribed_displacement": {"top": ["0.01 mm", "0 mm"]}}, "E-CONTRACT", PULL+"symmetry[0]"),
    (STRIP, {COUPON+"background.material": "carbon"}, "E-CONTRACT", COUPON+"background.material"),
    (STRIP, {CARBON+"orthotropic.linear_expansion_coefficient": None, PULL+"temperature_change": "-155 K"},
     "E-PROPERTY-MISSING", CARBON+"orthotropic.linear_expansion_coefficient"),
    (HOLE, {CARBON+"orthotropic": None, CARBON+"youngs_modulus": "10 GPa", CARBON+"poisson_ratio": 0.3},
     "E-PROPERTY-MISSING", CARBON+"linear_expansion_coefficient"),
]


@pytest.mark.parametrize("tree, changes, code, path", REFUSED, ids=[f"{i}-{r[3]}" for i, r in enumerate(REFUSED)])
def test_d6_refusals_name_their_code_and_path(tree, changes, code, path):
    with pytest.raises(DocumentError) as error:
        ld.laminate_damage2d_mesh(changed(tree, changes))
    found = [(d.code, d.path) for d in error.value.diagnostics if d.severity == "error"]
    assert (code, path) in found, found


def test_the_refusal_of_too_few_teeth_gives_the_measured_error():
    with pytest.raises(DocumentError, match="at least 10, and 28 for a largest force: .* 42 % too low with 2 teeth, 15 % with 5"):
        ld.laminate_damage2d_mesh(changed(STRIP, {PULL+"tooth_count": 9}))
    for count, few in ((10, True), (27, True), (28, False)):
        r = run(changed(STRIP, {PULL+"tooth_count": count, PULL+"step_limit": 2}))
        assert ("W-TOOTH-COUNT" in {d.code for d in r.doc.diagnostics}) == few


def test_a_ply_without_an_expansion_coefficient_is_taken_when_no_temperature_acts():
    ld.laminate_damage2d_mesh(changed(STRIP, {CARBON+"orthotropic.linear_expansion_coefficient": None}))


def test_d6_a_second_laminate():
    other = changed(HOLE, {COUPON+"features": [*HOLES, {"name": "patch", "type": "rect", "x": 2, "y": 3, "w": 1, "h": 1,
                                                        "material": "carbon"}]})
    with pytest.raises(DocumentError) as error:
        ld.laminate_damage2d_mesh(other)
    assert error.value.path == COUPON+"features"


# -- D7: the size limit -------------------------------------------------------------------------------------------

@pytest.mark.parametrize("tree", [
    changed(STRIP, {"mesh.element_size": "1.5 mm"}),
    changed(HOLE, {"mesh.element_size": "1.2 mm"}),
    changed(HOLE, {"mesh.element_size": "1 mm", PULL+"symmetry": None, COUPON+"domain": {
        "xmin": -3, "xmax": 6, "ymin": -6, "ymax": 6}, COUPON+"features": [
            {"name": "slot", "type": "rect", "x": 0, "y": -1, "w": 2, "h": 2, "material": None}]})],
    ids=["strip", "half", "slot"])
def test_d7_the_size_a_refusal_names_is_accepted(tree):
    with pytest.raises(DocumentError) as error:
        ld.laminate_damage2d_mesh(tree)
    text = str(error.value)
    assert error.value.path == "mesh.element_size" and "too large for the fracture energies" in text
    assert "matrix_compression" in text and "Smallest limit of each ply material: carbon 0.596 mm" in text
    size = text.split("mesh.element_size ")[1].split(" fits everywhere")[0]
    ld.laminate_damage2d_mesh(changed(tree, {"mesh.element_size": size}))


def test_d7_the_documents_size_check_is_the_engines(solved):
    for r in solved.values():
        ratio, (_triangle, ply, mode), _extent, _allowed = ld._worst(r.doc, r.mesh, ld.engine_material(r.doc))
        engine = r.solved.size_ratio
        assert abs(ratio.max()/engine.max()-1) <= 1e-12
        assert abs(engine[ply, mode]/engine.max()-1) <= 1e-12


# -- D8: warnings -------------------------------------------------------------------------------------------------

class Unheard(UserWarning):
    pass


def test_d8_every_warning_is_in_the_summary_the_log_and_the_text(tmp_path, monkeypatch, capsys):
    real = ld.engine()

    def loud(*args, **kwargs):
        warnings.warn("a warning of a class the document does not know", Unheard)
        return real(*args, **kwargs)

    monkeypatch.setattr(ld, "engine", lambda: loud)
    tree = changed(HOLE, {"mesh.element_size": "1 mm", PULL+"oversized_facets": "lower_strength",
                          PULL+"load_factor_window": 0.02, PULL+"step_limit": 20})
    with warnings.catch_warnings():
        warnings.simplefilter("error")                                   # nothing may be left on stderr alone
        result = simcase.run(Document.from_dict(tree))
    printed = capsys.readouterr().out
    out = result.save(tmp_path/"out")
    summary, log = json.loads((out/"summary.json").read_text()), (out/"log.txt").read_text()
    assert {d["code"] for d in summary["diagnostics"] if d["severity"] == "warning"} == CODES
    for diagnostic in summary["diagnostics"]:
        if diagnostic["severity"] == "warning":
            assert diagnostic["message"] in log and diagnostic["message"] in printed
    for text in ("Unheard: a warning of a class the document does not know", "CrackBandExperimentalWarning",
                 "28 % above with a 10 mm hole", "step_limit = 20 was reached"):
        assert text in log
    assert "largest_force_so_far" in summary and "largest_force" not in summary
    assert "16 to 29 % above" in summary["largest_force_so_far"]["how_far_to_trust_it"]


@pytest.mark.parametrize("criterion", ["hashin_rotem", "maximum_stress"])
def test_the_lowered_strength_that_is_said_is_the_one_the_engine_used(criterion, monkeypatch):
    real, used = cb._sized, []

    def watched(strength, *args):
        out = real(strength, *args)
        used.append(float((out[0]/strength).min()))
        return out
    monkeypatch.setattr(cb, "_sized", watched)
    r = run(changed(HOLE, {"mesh.element_size": "1 mm", PULL+"oversized_facets": "lower_strength", PULL+"step_limit": 2,
                           PULL+"failure.criterion": criterion}))
    (said,) = [d.message for d in r.doc.diagnostics if d.code == "W-STRENGTH-LOWERED"]
    assert used[0] < 0.95 and f"at the least {100*used[0]:.3g} % of a strength of carbon" in said


def test_strict_stops_on_every_warning_of_a_run_and_accept_with_a_reason_lets_it_pass(tmp_path, capsys):
    from simcase.cli import main
    tree = changed(HOLE, {"mesh.element_size": "1 mm", PULL+"oversized_facets": "lower_strength",
                          PULL+"load_factor_window": 0.02, PULL+"step_limit": 20})
    del tree["physics"]["pull"]["accept"]
    raised = CODES - {"W-CRACKS-SIDE-BY-SIDE"} | {
        d.code for d in run(tree).doc.diagnostics if d.severity == "warning"}
    engine = dict.fromkeys(("CrackBandExperimentalWarning", "with fewer than 28 teeth", "are too large to soften"), "reason for W-LAMINATE-ENGINE")
    accepted = {code: engine if code == "W-LAMINATE-ENGINE" else f"reason for {code}" for code in raised}
    one_left = {code: reason for code, reason in accepted.items() if code != "W-ULTIMATE-NOT-REACHED"}
    for name, accept, code in (("plain", None, 3), ("accepted", accepted, 0), ("one", one_left, 3)):
        path = tmp_path/f"{name}.json"
        path.write_text(json.dumps(tree if accept is None else changed(tree, {PULL+"accept": accept})), encoding="utf-8")
        assert main(["run", "--strict", str(path), "--out", str(tmp_path/name)]) == code, name
        stderr = capsys.readouterr().err
        assert (tmp_path/name/"summary.json").exists()
        for found in raised:
            assert (f"{found}" in stderr.split("refused under --strict")[-1]) == (code == 3 and found not in (accept or {})), found
    saved = json.loads((tmp_path/"accepted"/"summary.json").read_text())["diagnostics"]
    assert all(d["acknowledged"] == f"reason for {d['code']}" for d in saved if d["severity"] == "warning")


def test_the_examples_accept_what_they_raise(solved):
    for name, r in solved.items():
        late = [d for d in r.doc.diagnostics if d.severity == "warning"]
        assert late and all(d.acknowledged for d in late), name
        assert set(r.doc.data["physics"]["pull"]["accept"]) == {d.code for d in late}, name


def test_the_strip_says_where_it_breaks_first(solved):
    summary = solved["strip"].summary()
    first = summary["first_damage"]
    assert first["mode"] == "matrix_tension" and first["at_grip"] == "bottom" and first["ply"] == 0
    assert abs(first["position"]["values"][1]) < 0.5e-3
    assert summary["largest_force"]["force"]["value"] == solved["strip"].force.max()
    assert solved["hole"].summary()["first_damage"]["at_grip"] is None


def test_first_damage_at_a_hole_is_said_with_the_edge_length_there(solved):
    hole = solved["hole"]
    found = [d for d in hole.summary()["diagnostics"] if d["code"] == "I-FIRST-DAMAGE-AT-HOLE"]
    assert len(found) == 1 and found[0]["path"] == COUPON+"features[0]"
    count = len(hole.mesh.boundary_edges["outer"])                       # equal edges on the half circle of radius 1 mm
    (record,) = hole.holes_at_first_damage()
    assert abs(record["ratio"]/(2*np.sin(np.pi/2/count))-1) <= 1e-2
    assert f"{record['ratio']:.2g} of its radius" in found[0]["message"] and found[0]["message"] in "\n".join(hole.log)
    assert not solved["strip"].holes_at_first_damage()


# -- W1 to W3: damage wider than one crack ------------------------------------------------------------------------

def counted(rows, teeth=10, turn=0.0, family=1, size=0.5e-3):
    """``side_by_side`` when the triangles of ``rows`` of a regular mesh lost all their ``teeth`` or some."""
    m = rectangle_mesh(6e-3, 5e-3, 12, 10)
    t, row = np.asarray(m.triangles), np.asarray(m.nodes)[np.asarray(m.triangles)][..., 1].mean(axis=1) // size
    hit = np.repeat(np.flatnonzero(np.isin(row, rows)), teeth)
    p = np.asarray(m.nodes)[t][:, :, None, :]
    c, s = np.cos(turn), np.sin(turn)
    along = np.stack([p[..., 0] * c + p[..., 1] * s, p[..., 1] * c - p[..., 0] * s], axis=-1)
    return ld.side_by_side(along, t, np.full(len(t), size ** 2), hit, np.zeros_like(hit), np.full_like(hit, family), 10, 1)


@pytest.mark.parametrize("turn, family", [(0.0, 1), (np.pi/2, 0)], ids=["matrix", "fibre"])
def test_w3_cracks_side_by_side_of_made_up_rows(turn, family):
    for rows, teeth, expected in (((4,), 10, 1.0), ((2, 6), 10, 1.0), ((4, 5), 10, 2.0), ((4,), 5, 0.5)):
        found = counted(rows, teeth, turn, family)[0]
        assert abs(found[family] - expected) <= 1e-12 and found[1 - family] == 0.0


def test_w1_w2_a_split_that_must_cross_the_mesh_lines_is_wider_than_one_crack(monkeypatch):
    """One ply sheared until a 2 % weaker row slips along the fibres, uy held: the count follows the dissipated energy
    and warns. Pulled across the fibres the same strip breaks in one row and does not warn."""
    real, engine = cb._sized, ld.engine()
    tree = changed(STRIP, {CARBON+"orthotropic.poisson_ratio": 0.0, COUPON+"domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2},
                           PULL+"end_load_ratio": 0.0, PULL+"step_limit": 100000})
    y = np.asarray((mesh := ld.laminate_damage2d_mesh(tree)).nodes)[np.asarray(mesh.triangles)][..., 1]
    row = (y.min(axis=1) < 1e-3) & (y.max(axis=1) > 1e-3)

    assert row.sum() >= 10

    def weaker(*args):
        strength, *rest = real(*args)
        strength[row] *= 0.98
        return strength, *rest

    monkeypatch.setattr(cb, "_sized", weaker)
    pulled = run(tree)
    monkeypatch.setattr(ld, "engine", lambda: lambda m, **kw: engine(
        m, **{**kw, "held": {**kw["held"], ld.EVERY: ("uy", "uz", "rx", "ry")}}))
    sheared = run(changed(tree, {PULL+"prescribed_displacement": {"top": ["0.01 mm", "0 mm"]}}))
    for result, energy, wide in ((pulled, 277.4, False), (sheared, 787.9, True)):
        cost = result.solved.dissipated_energy[-1]/(energy*4e-3*0.131e-3)
        count = result.summary()["parallel_cracks"][0]["matrix"]
        said = [d for d in result.summary()["diagnostics"] if d["code"] == "W-CRACKS-SIDE-BY-SIDE"]
        assert abs(count/cost-1) <= 0.2 and (cost > 3) == wide == bool(said)
        assert abs(result.dissipated_estimate().sum()/result.solved.dissipated_energy[-1]-1) <= 0.1
    assert f"{count:.2g} matrix cracks side by side in the ply of carbon at 90 deg (" in said[0]["message"]
    assert "% of the dissipated energy)" in said[0]["message"]


def test_lines_along_the_fibres_let_a_split_cost_one_crack(monkeypatch):
    """The same strip in shear with segments along the fibres, 0.8 element sizes apart: one straight row, D = G w t."""
    real, engine = cb._sized, ld.engine()
    lines = [{"name": f"fibre{i}", "type": "segment", "points": [[0, 0.4*i], [4, 0.4*i]]} for i in range(1, 5)]
    tree = changed(STRIP, {CARBON+"orthotropic.poisson_ratio": 0.0, COUPON+"domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2},
                           COUPON+"features": lines, PULL+"end_load_ratio": 0.0, PULL+"step_limit": 100000,
                           PULL+"prescribed_displacement": {"top": ["0.01 mm", "0 mm"]}})
    y = np.asarray((mesh := ld.laminate_damage2d_mesh(tree)).nodes)[np.asarray(mesh.triangles)][..., 1]
    row = (y.min(axis=1) < 1e-3) & (y.max(axis=1) > 1e-3)

    def weaker(*args):
        strength, *rest = real(*args)
        strength[row] *= 0.8
        return strength, *rest

    monkeypatch.setattr(cb, "_sized", weaker)
    monkeypatch.setattr(ld, "engine", lambda: lambda m, **kw: engine(
        m, **{**kw, "held": {**kw["held"], ld.EVERY: ("uy", "uz", "rx", "ry")}}))
    result = run(tree)
    assert set(result.solved.event_facet) == set(np.flatnonzero(row))
    assert abs(result.solved.dissipated_energy[-1]/(787.9*4e-3*0.131e-3)-1) <= 1e-3
    assert abs(result.parallel_cracks()[0, 1]-1) <= 1e-6
    assert "W-CRACKS-SIDE-BY-SIDE" not in {d.code for d in result.doc.diagnostics}


# -- D9, D10 ------------------------------------------------------------------------------------------------------

def test_d9_half_a_coupon_against_the_whole_one(solved):
    """What symmetry fixes: stiffness and thermal force. The registered 2 % on the first damage is not met: it depends on
    the triangle at the edge of the hole (docs/packages/simcase/mechanics_laminate_damage2d.md)."""
    whole = run(changed(HOLE, {PULL+"symmetry": None, PULL+"step_limit": 1,
                               COUPON+"domain": {"xmin": -6, "xmax": 6, "ymin": -6, "ymax": 6}}))
    half = solved["hole"]
    assert abs(whole.solved.intact_load/(2*half.solved.intact_load)-1) <= 1e-3
    assert abs(whole.thermal_force/(2*half.thermal_force)-1) <= 1e-3


def test_d10_save_repeat_and_explain(solved, tmp_path):
    first = solved["strip"]
    first.save(tmp_path/"a")
    with np.load(tmp_path/"a"/"fields.npz") as saved:
        for name, value in first.arrays().items():
            assert np.array_equal(saved[name], value), name
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    code = ("import sys,numpy as np,simcase; from simcase import Document,examples; r=simcase.run(Document.from_dict("
            "examples.EXAMPLES['laminate_damage_strip']),verbose=False); r.save(sys.argv[1])")
    subprocess.run([sys.executable, "-W", "ignore", "-c", code, str(tmp_path/"b")], env=env, check=True, timeout=120)
    summaries = []
    for name in "ab":
        summary = json.loads((tmp_path/name/"summary.json").read_text())
        summary.pop("timing", None)
        summaries.append(summary)
    with np.load(tmp_path/"a"/"fields.npz") as a, np.load(tmp_path/"b"/"fields.npz") as b:
        assert all(np.array_equal(a[k], b[k]) for k in first.arrays())
    assert summaries[0] == summaries[1]
    text = ld.summary_text(Document.from_dict(copy.deepcopy(HOLE)))
    assert "experimental" in text and "symmetry: left" in text and "temperature_change -155 K" in text


@pytest.mark.parametrize("name", ["laminate_damage_strip", "laminate_damage_open_hole"])
def test_the_shipped_files_are_the_listed_examples(name):
    assert json.loads((ROOT/"examples"/"simcase"/f"{name}.json").read_text()) == examples.EXAMPLES[name]


# -- the first damage beside an edge --------------------------------------------------------------------------------

def edge_words(result):
    return [d.message for d in result.doc.diagnostics if d.code == "W-EDGE-STRESS"]


def named_force(message):
    return float(re.search(r"at about (-?[\d.e+-]*\d) N", message)[1])


def test_the_first_damage_at_a_hole_is_told_to_come_earlier(solved):
    """The force named, from the coarse path's first step, is close to that of elements of a third of the size."""
    hole = solved["hole"]
    (said,) = edge_words(hole)
    fine = run(changed(HOLE, {"mesh.element_size": "0.17 mm", PULL+"step_limit": 2})).first_damage()["force"]["value"]
    read = hole.first_damage()["force"]["value"]
    assert fine < 0.87*read and named_force(said) == pytest.approx(fine, rel=0.12)
    assert "mesh.controls" in said and "corner" not in said


def test_an_even_stress_is_read_right_and_not_told(solved):
    assert edge_words(solved["strip"]) == []
    strip = solved["strip"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        (path, (factor, _vertex)), _kwargs, _texts = ld.solve(strip.doc, strip.mesh)
    assert factor == pytest.approx(path.load_factor[0], rel=0.06) and factor > path.load_factor[0]/1.06


def test_the_end_of_a_grip_is_told_as_a_corner():
    """A cross-ply pulled between two full grips breaks first at a corner of them, the earlier the smaller the elements."""
    tree = changed(STRIP, {"materials.laminate.laminate": {"symmetry": "symmetric", "plies": [ply(45), ply(-45)]},
                           COUPON+"domain": {"xmin": 0, "xmax": 5, "ymin": 0, "ymax": 8},
                           PULL+"held": {"bottom": ["x", "y"]}, PULL+"step_limit": 2, PULL+"oversized_facets": "lower_strength"})
    coarse, fine = (run(changed(tree, {"mesh.element_size": size})) for size in ("0.5 mm", "0.15 mm"))
    (said,) = edge_words(coarse)
    assert "this is a corner" in said and "or earlier still" in said and "Use the lower force" not in said
    assert fine.first_damage()["force"]["value"] < coarse.first_damage()["force"]["value"]/1.1

