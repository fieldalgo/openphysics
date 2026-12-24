# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Supports by component in ``mechanics.prestressed_modes3d`` and ``mechanics.rotating_modes3d``: ``prescribed_displacement``
holds the vibrating body, ``prestress_displacement`` the static solve.

Registered before implementation (2026-12-23). The bounds are those of the registration. P1, documents of the old grammar
before and after the change, was compared once outside this file.

- P2: "fixed" and three components, "roller" and the normal component, in both solves: equal bit for bit.
- P3: a document against galerkin called with nodes picked here by position: equal bit for bit.
- P4, P5: the first two symmetric critical speeds of a shaft on two pinned ends, against Timoshenko's beam: 1 %, 2 %.
- P6: what a tension adds to the square of its first frequency, against P k^2/(rho A): 2 %.
- P7: ``W-PRESTRESS-SUPPORT-RELEASED`` names the faces and components that only the static solve holds.
- P8, P13: supports that leave a motion free are refused before a solve; a shaft that slides is told of half a model and
  of the modes that model lacks.
- P9, P12: one code and one path for each refusal; a misspelt key is answered with the right one.
- P10: the reactions to the centrifugal force, and a shaft turned by 90 degrees about its axis: 1e-9.
"""
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

import galerkin
from galerkin import QuadraticMesh3D
from galerkin.mesh3d import Mesh3D
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.rotating_modes3d import campbell_diagram_3d
from simcase import Document, DocumentError, run
from simcase.mechanics_dynamics3d import solve_prestressed_modes3d, solve_rotating_modes3d
from test_mechanics_component_supports3d import TAGS, block, cells, held, pairs_on

PRESTRESSED, ROTATING = "mechanics.prestressed_modes3d", "mechanics.rotating_modes3d"
KINDS = (PRESTRESSED, ROTATING)
SOLVE = {PRESTRESSED: solve_prestressed_modes3d, ROTATING: solve_rotating_modes3d}
RELEASED = "W-PRESTRESS-SUPPORT-RELEASED"
STEEL, SMALL = (200e9, 0.3, 7850.0), (0.06, 0.01, 0.01)
SPIN = 2000.0                                                # rad/s


def entry(kind, order=1, **more):
    """An entry about the x axis through the middle of ``SMALL``, or with a pull along it."""
    own = ({"traction": {"right": ["20 MPa", "0 Pa", "0 Pa"]}} if kind == PRESTRESSED else
           {"rotation_axis": [1, 0, 0], "position": ["0 mm", "5 mm", "5 mm"], "angular_velocity": f"{SPIN} rad/s"})
    return {k: v for k, v in {"mode_count": 3, "element_order": order, **own, **more}.items() if v is not None}


def solved(kind, mesh=None, size=SMALL, material=STEEL, order=1, **more):
    doc = Document.from_dict(block(kind, size, material, entry(kind, order, **more)))
    return run(doc, verbose=False) if mesh is None else SOLVE[kind](doc, mesh, verbose=False)


def same(a, b):
    left, right = a.arrays(), b.arrays()
    assert left.keys() == right.keys()
    for name in left:
        assert left[name].dtype == right[name].dtype and np.array_equal(left[name], right[name]), name


# ----------------------------------------------------------------------------- P2, P3

@pytest.mark.parametrize("kind", KINDS)
def test_p2_fixed_and_roller_equal_their_components(kind):
    words = solved(kind, supports={"left": "fixed", "bottom": "roller"}, prestress_supports={"left": "roller", "bottom": "roller", "z0": "roller"})
    comps = solved(kind, prescribed_displacement=held(x0="xyz", y0="y"), prestress_displacement=held(x0="x", y0="y", z0="z"))
    mixed = solved(kind, supports={"left": "fixed"}, prescribed_displacement=held(y0="y"), prestress_supports={"left": "roller"},
                   prestress_displacement=held(y0="y", z0="z"))
    same(words, comps)
    same(words, mixed)
    summary = comps.summary()
    assert summary["supports"] == {} and set(summary["prescribed_displacement"]) == {"left", "bottom"}
    assert summary["prestress_supports"] == {} and set(summary["prestress_displacement"]) == {"left", "bottom", "z0"}
    assert summary["prestress_displacement"]["z0"]["z"] == {"value": 0.0, "unit": "m"}
    assert "prestress_displacement" not in words.summary() and "prescribed_displacement" not in words.summary()


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("kind", KINDS)
def test_p3_a_document_equals_the_engine_called_directly(kind, order):
    grid = cells(SMALL, (6, 1, 1))
    result = solved(kind, grid, order=order, prescribed_displacement=held(x0="yz", x1="xy", z0="z"), prestress_displacement=held(x0="xyz", y1="z"))
    mesh = grid if order == 1 else QuadraticMesh3D(grid)
    fixed = pairs_on(mesh, [(0, 0.0, (1, 2)), (0, 0.06, (0, 1)), (2, 0.0, (2,))])
    static = pairs_on(mesh, [(0, 0.0, (0, 1, 2)), (1, 0.01, (2,))])
    given = dict(youngs_modulus=STEEL[0], poisson_ratio=STEEL[1], mass_density=STEEL[2], mode_count=3,
                 prescribed_displacement=dict(sorted(fixed.items())), prestress_displacement=dict(sorted(static.items())))
    arrays = result.arrays()
    if kind == PRESTRESSED:
        direct = solve_prestressed_modes_3d(mesh, traction={"right": [20e6, 0.0, 0.0]}, **given)
        names = ("frequency", "mass_normalized_displacement")
    else:
        direct = campbell_diagram_3d(mesh, angular_velocity=[SPIN], rotation_axis=(1, 0, 0), position=(0.0, 0.005, 0.005), **given)
        names = ("frequency", "growth_rate", "whirl")
    for name in names:
        assert np.array_equal(arrays[name], getattr(direct, name)), name
    assert set(zip(arrays["prestress_prescribed_node_ids"].tolist(), arrays["prestress_prescribed_components"].tolist())) == set(static)


# ----------------------------------------------------------------------------- P4 to P6: a shaft on two pinned ends

B, HALF = 0.02, 0.2                                          # m: a square section, half of the length
SHAFT = (200e9, 0.0, 7850.0)
#: rpm: w = W sin(kx) of Timoshenko's beam (shear factor 5/6) at whirl as fast as the rotation, one and three half-waves
CRITICAL = (17141.32, 152471.85)
PINNED = held(x0="yz", x1="x")                               # the end across the axis, the middle along it


def test_p4_p5_the_critical_speeds_of_a_shaft_on_pinned_ends():
    found = {}
    for n in (1, 2):
        mesh = cells((HALF, B, B), (10 * n, n, n))
        # each critical speed of the square section comes twice, once for each plane of bending
        result = solved(ROTATING, mesh, (HALF, B, B), SHAFT, 2, prescribed_displacement=PINNED, critical_speed_count=4,
                        position=["0 mm", "10 mm", "10 mm"], angular_velocity="0 rad/s", mode_count=2)
        found[n] = np.asarray(result.arrays()["critical_angular_velocity"]) * 30 / math.pi
    print("P4, P5 critical speeds, rpm:", found)
    for k, (exact, bound) in enumerate(zip(CRITICAL, (0.01, 0.02))):
        coarse, fine = (np.abs(found[n][2 * k:2 * k + 2] / exact - 1).max() for n in (1, 2))
        assert fine <= bound and fine < coarse, (k, coarse, fine)


def test_p6_a_tension_raises_the_first_frequency():
    pull, k = 50e6, math.pi / (2 * HALF)
    squares = []
    for load in (pull, 1.0):
        # the end pulls the half shaft, whose middle is held along the axis
        result = solved(PRESTRESSED, cells((HALF, B, B), (20, 2, 2)), (HALF, B, B), SHAFT, 2, prescribed_displacement=PINNED,
                        traction={"left": [f"{-load!r} Pa", "0 Pa", "0 Pa"]}, mode_count=1)
        squares.append((2 * math.pi * float(result.frequency[0])) ** 2)
    added, exact = squares[0] - squares[1], pull * k**2 / SHAFT[2]
    print(f"P6 {added} against {exact}: {added / exact - 1:+.3%}")
    assert added == pytest.approx(exact, rel=0.02)


# ----------------------------------------------------------------------------- P7: the released components

NOTES = {
    "fixed, then two components": (dict(prestress_supports={"left": "fixed"}, prescribed_displacement=held(x0="yz", x1="x")), "left: x"),
    "two components, then a roller": (dict(prestress_displacement=held(x0="xy", x1="yz"), supports={"left": "roller"},
                                           prescribed_displacement=held(x1="yz")), "left: y"),
    "a roller, then the other two": (dict(prestress_supports={"left": "roller"}, prestress_displacement=held(x1="yz"),
                                          prescribed_displacement=held(x0="yz", x1="xyz")), "left: x"),
    "a part of what vibrates held": (dict(prestress_displacement=held(x0="yz", x1="x"), supports={"left": "fixed"},
                                          prescribed_displacement=held(x1="x")), None),
    "the same": (dict(prestress_displacement=held(x0="yz", x1="x"), prescribed_displacement=held(x0="zy", x1="x")), None),
    "a face of the static solve alone": (dict(prestress_displacement=held(x0="yz", x1="x", y1="xz"),
                                              prescribed_displacement=held(x0="yz", x1="x")), "top: x, z"),
    "two faces": (dict(prestress_displacement=held(x0="xyz", y0="y"), prescribed_displacement=held(x0="yz", x1="x")),
                  "left: x; bottom: y"),
    "no static supports": (dict(prescribed_displacement=held(x0="yz", x1="x")), None)}


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("case", list(NOTES))
def test_p7_the_components_let_go_are_named(case, kind):
    supports, words = NOTES[case]
    load = {"traction": None, "body_force_density": ["1e6 N/m^3", "0 N/m^3", "0 N/m^3"]}       # no support holds a loaded face
    result = solved(kind, **supports, **load)
    found = [d for d in result.doc.diagnostics if d.code == RELEASED]
    assert len(found) == (words is not None)
    if words is not None:
        static = [k for k in ("prestress_supports", "prestress_displacement") if k in supports]
        assert found[0].path == f"physics.s.{static[0]}"
        assert f" {words} and " in found[0].message and found[0].message.startswith(" and ".join(static) + " hold")


@pytest.mark.parametrize("kind", KINDS)
def test_p7_the_warning_comes_with_the_document_unless_a_roller_meets_components(kind):
    for case, before in (("fixed, then two components", 1), ("two components, then a roller", 0)):
        doc = Document.from_dict(block(kind, SMALL, STEEL, entry(kind, **NOTES[case][0])))
        doc.validate()
        assert sum(d.code == RELEASED for d in doc.diagnostics) == before, case


# ----------------------------------------------------------------------------- P8, P9, P12, P13: refusals, before any solve

@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    for module, names in ((galerkin.prestressed_modes3d, ("solve_prestressed_modes_3d",)),
                          (galerkin.rotating_modes3d, ("campbell_diagram_3d", "critical_speeds_3d", "solve_rotating_modes_3d"))):
        for name in names:
            monkeypatch.setattr(module, name, boom)


def refusal(kind, **more):
    with pytest.raises(DocumentError) as err:
        solved(kind, **more)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1 and (errors[0].code, errors[0].path) == (err.value.code, err.value.path)
    return err.value.code, err.value.path, str(err.value)


GOOD = held(x0="yz", x1="x")


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("given, key", [
    (dict(prescribed_displacement=held(x0="yz", x1="yz")), "prescribed_displacement"),
    (dict(prescribed_displacement=GOOD, prestress_displacement=held(x0="yz", x1="yz")), "prestress_displacement")])
def test_p8_p13_a_shaft_that_slides_is_told_of_half_a_model(kind, given, key, no_solve):
    code, path, said = refusal(kind, **given)
    assert (code, path) == ("E-CONTRACT", f"physics.s.{key}")
    assert "1 independent way (translation along x); hold that direction on one face. " in said
    sentence = said[said.index("A shaft on two pinned ends"):]
    assert "half of its length" in sentence and "leaves out every mode antisymmetric about the middle" in sentence
    assert "the second and the fourth bending frequency or critical speed are missing" in sentence and sentence.count(".") == 1


@pytest.mark.parametrize("kind", KINDS)
def test_p8_other_free_motions_are_named(kind, no_solve):
    code, path, said = refusal(kind, prescribed_displacement=held(x0="y"))
    assert (code, path) == ("E-CONTRACT", "physics.s.prescribed_displacement") and "half of its length" not in said
    assert "in 4 independent ways (translation along x and z; rotation about y and z)" in said


REFUSED = {
    "a displacement": (dict(prestress_displacement={"left": {"y": "1 um"}}), "E-DOMAIN", "prestress_displacement.left.y", "takes no moving support"),
    "no component": (dict(prestress_displacement={"left": {}}), "E-KEY-MISSING", "prestress_displacement.left", "give at least one of x, y and z"),
    "no static face": (dict(prestress_displacement={}), "E-KEY-MISSING", "prestress_displacement", "leave the key out"),
    "an unknown component": (dict(prestress_displacement={"left": {"uy": "0 mm"}}), "E-KEY-UNKNOWN", "prestress_displacement.left.uy", "x, y, z"),
    "a name in both static keys": (dict(prestress_supports={"left": "roller"}, prestress_displacement=held(x0="yz")), "E-CONTRACT",
                                   "prestress_displacement.left", "'left' also has a support"),
    "a name in both keys": (dict(supports={"left": "roller"}), "E-CONTRACT", "prescribed_displacement.left", "'left' also has a support"),
    "no such boundary": (dict(prestress_displacement={"lid": {"y": "0 mm"}}), "E-SELECTION-UNKNOWN", "prestress_displacement.lid", "no tag of that name"),
    "no support": (dict(prescribed_displacement={}), "E-KEY-MISSING", "supports", "hold single components with prescribed_displacement"),
    # P12
    **{f"the key {wrong}": ({wrong: held(x0="yz")}, "E-KEY-UNKNOWN", wrong, right) for wrong, right in (
        ("prestress_prescribed_displacement", "prestress_displacement"), ("prestress_displacements", "prestress_displacement"),
        ("prestress_support", "prestress_supports"), ("supports_displacement", "prescribed_displacement"))}}


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("case", list(REFUSED))
def test_p9_p12_refusals_have_one_code_and_one_path(case, kind, no_solve):
    given, code, path, words = REFUSED[case]
    found = refusal(kind, **{"prescribed_displacement": GOOD, **given})
    assert found[:2] == (code, f"physics.s.{path}")
    assert words in (found[2].partition("Did you mean")[2] if case.startswith("the key") else found[2])


@pytest.mark.parametrize("given, path", [
    (dict(prescribed_displacement=held(x0="xyz", x1="y")), "prescribed_displacement.right"),
    (dict(prescribed_displacement=held(x0="xyz", x1="xy")), "prescribed_displacement.right"),
    (dict(prescribed_displacement=GOOD, prestress_displacement=held(x0="xyz", x1="z")), "prestress_displacement.right"),
    (dict(prescribed_displacement=held(x0="yz", x1="x"), rotation_axis=[1, 0, 1e-3]), "prescribed_displacement.left")])
def test_p9_a_declared_axisymmetric_rotor_is_held_alike_across_its_axis(given, path, no_solve):
    code, where, said = refusal(ROTATING, axisymmetric_rotor=True, **given)
    assert (code, where) == ("E-CONTRACT", f"physics.s.{path}") and "it is not a stationary bearing" in said


def test_p9_a_support_in_one_direction_is_taken_without_the_declaration():
    assert solved(ROTATING, prescribed_displacement=held(x0="xyz", x1="y")).frequency.shape == (1, 3)
    solved(ROTATING, prescribed_displacement=GOOD, axisymmetric_rotor=True)


# ----------------------------------------------------------------------------- P10: components turn with the body

def test_p10_the_reactions_balance_the_centrifugal_force():
    """The static displacement, put into the elastic stiffness and the centrifugal load written here."""
    grid = cells(SMALL, (6, 2, 2))
    for offset in (0.0, 0.002):                              # the axis through the centre, and 2 mm beside it
        result = solved(ROTATING, grid, prescribed_displacement=held(x0="yz", x1="xyz"), mode_shape_speed=f"{SPIN} rad/s",
                        position=["0 mm", f"{5 - 1e3 * offset!r} mm", "5 mm"])
        u = np.asarray(result.arrays()["displacement"], dtype=float)
        x, tets = np.asarray(grid.nodes), np.asarray(grid.tets)
        jac = x[tets[:, 1:]] - x[tets[:, :1]]
        volume = np.abs(np.linalg.det(jac)) / 6
        grad = np.linalg.inv(jac).transpose(0, 2, 1)
        grad = np.concatenate([-grad.sum(axis=1, keepdims=True), grad], axis=1)
        strain = np.einsum("tni,tnj->tij", grad, u[tets])
        strain = (strain + strain.transpose(0, 2, 1)) / 2
        young, nu, rho = STEEL
        lam, mu = young * nu / ((1 + nu) * (1 - 2 * nu)), young / (2 * (1 + nu))
        stress = 2 * mu * strain + lam * np.trace(strain, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        inner = np.zeros_like(u)
        np.add.at(inner, tets, np.einsum("t,tij,tnj->tni", volume, stress, grad))
        arm = (x - [0.0, 0.005 - offset, 0.005]) * [0.0, 1.0, 1.0]
        outer = np.zeros_like(u)
        np.add.at(outer, tets, rho * SPIN**2 * (volume / 20)[:, None, None] * (arm[tets] + arm[tets].sum(axis=1, keepdims=True)))
        reaction = inner - outer
        mass, size = rho * np.prod(SMALL), np.abs(outer).sum()
        ends = {(n, c) for n, c in pairs_on(grid, [(0, 0.0, (1, 2)), (0, 0.06, (0, 1, 2))])}
        free = np.ones(u.shape, dtype=bool)
        free[tuple(np.array(sorted(ends)).T)] = False
        assert np.abs(reaction[free]).max() <= 1e-9 * size
        np.testing.assert_allclose(reaction.sum(axis=0), [0.0, -mass * SPIN**2 * offset, 0.0], atol=1e-9 * size)


def test_p10_a_shaft_turned_about_its_axis_has_the_same_frequencies():
    ly, lz = 0.010, 0.012
    grid = cells((0.06, ly, lz), (6, 2, 2))
    turned = np.column_stack([grid.nodes[:, 0], lz - grid.nodes[:, 2], grid.nodes[:, 1]])     # y to z, z to -y
    names = {"left": "left", "right": "right", "bottom": "z0", "top": "z1", "z0": "top", "z1": "bottom"}
    other = Mesh3D(turned, grid.tets, regions=grid.regions, region_names=["bar"],
                   tagged_faces={names[k]: v for k, v in grid.tagged_faces.items()})
    assert set(names) == set(TAGS.values())
    a = solved(ROTATING, grid, (0.06, ly, lz), prescribed_displacement=held(x0="xyz", x1="y"), prestress_displacement=held(x0="xyz", x1="yz", y0="y"),
               position=["0 mm", "5 mm", "6 mm"])
    b = solved(ROTATING, other, (0.06, lz, ly), prescribed_displacement=held(x0="xyz", x1="z"), prestress_displacement=held(x0="xyz", x1="yz", z0="z"),
               position=["0 mm", "6 mm", "5 mm"])
    np.testing.assert_allclose(a.frequency, b.frequency, rtol=1e-9)
    swapped = solved(ROTATING, other, (0.06, lz, ly), prescribed_displacement=held(x0="xyz", x1="y"), prestress_displacement=held(x0="xyz", x1="yz", z0="z"),
                     position=["0 mm", "6 mm", "5 mm"])
    assert abs(swapped.frequency[0, 0] / a.frequency[0, 0] - 1) > 0.01           # the component is what matters


def test_the_text_summary_names_both_sets():
    doc = Document.from_dict(block(ROTATING, SMALL, STEEL, entry(ROTATING, supports={"right": "roller"}, prescribed_displacement=held(x0="yz"),
                                                                 prestress_displacement=held(x0="xyz"))))
    text = doc.summary()
    assert "supports, turning with the body: {'right': 'roller'}, components held at zero {'left': 'yz'}" in text
    assert "the static solve is held by components held at zero {'left': 'xyz'}" in text


def test_strict_sees_a_support_that_only_the_static_solve_has(tmp_path, capsys):
    from simcase.cli import main
    path = tmp_path / "model.json"
    path.write_text(json.dumps(block(PRESTRESSED, SMALL, STEEL, entry(
        PRESTRESSED, supports={"left": "roller"}, prescribed_displacement=held(y0="yz"), prestress_displacement=held(x0="xyz")))), encoding="utf-8")
    assert main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / "strict")]) == 3
    assert RELEASED in capsys.readouterr().err and (tmp_path / "strict" / "summary.json").exists()
    assert main(["run", str(path), "-q", "-o", str(tmp_path / "plain")]) == 0


#: warnings of the document itself: --strict refuses them before the solve
BEFORE = {"W-CAVITY-SCALE", "W-CELSIUS-AS-KELVIN", "W-DEPTH-RATIO", "W-GEOMETRY-SCALE", "W-LOAD-ON-SUPPORT", "W-MAGNITUDE", "W-MESHER-MISSING",
          "W-PM-ROUNDING", "W-STEP-UNBOUNDED", "W-WAVEFORM-SAMPLING"}
#: warnings of a run that --strict does not see yet: the run ends with 0
UNSEEN = {"W-ACTUATION-ABOVE-LIMIT", "W-ACTUATION-CORNERS", "W-ACTUATION-EARLY-INSTABILITY", "W-ACTUATION-MESH-MODES", "W-ACTUATION-NEAR-LIMIT",
          "W-FILTER-RADIUS", "W-ITERATION-LIMIT", "W-LAMINAR-LIMIT", "W-MESH-ASPECT", "W-PIECE-DROPPED", "W-PRESCRIBED-FLOW",
          "W-SHAPE-DROPPED", "W-TRACE-LIMITED"}
#: warnings of other types, listed here before anyone read which of the two sets above is theirs. None is in ``LATE_WARNINGS``.
UNSORTED = {"W-BACKFLOW-TEMPERATURE", "W-BOUNDARY-LAYER-MESH", "W-BOUNDARY-LAYER-RANGE", "W-CELL-PECLET-P1-SUPG",
            "W-CELL-PECLET-UNSTABILIZED", "W-CIRCUIT-IMPULSE", "W-CONCENTRATION-JUMP", "W-CONCENTRATION-OVERSHOOT", "W-CONFIRM",
            "W-CONTACT-RESOLUTION", "W-CONTACT-SPHERE-SIZE", "W-CONTACT-STEP", "W-CURRENT-STEP", "W-DEBYE-MESH", "W-DEFLECTION-LARGE",
            "W-DEGENERATE", "W-DIODE-CHATTER", "W-ENERGY-BALANCE", "W-EXPLICIT-COST", "W-EXPLICIT-ENERGY-BALANCE", "W-FORCE-BALANCE",
            "W-FSI-INTERFACE-POWER", "W-INFLOW-NO-INLET", "W-LAMINATE-ENGINE", "W-MESH-INPUT-UNUSED", "W-NON-BOUSSINESQ", "W-PENETRATION",
            "W-PHASE-STEP", "W-POTENTIAL-JUMP", "W-PRESCRIBED-INFLOW", "W-RADIATION", "W-RADIATION-ENGINE", "W-RADIATION-LAYER",
            "W-RADIATION-NEGATIVE", "W-RADIATION-THIN", "W-RESOLUTION", "W-REST-ABOVE-ONSET", "W-ROUNDING-RESOLUTION", "W-STRENGTH-LOW",
            "W-TRANSMISSION-END", "W-TURBULENCE-LIKELY", "W-ULTIMATE-LOAD-MESH"}


def test_each_warning_is_counted_as_seen_or_not_seen_by_strict():
    """A new warning must be added to ``simcase.cli.LATE_WARNINGS`` or, knowingly, to one of the sets above."""
    import simcase
    from simcase.cli import LATE_WARNINGS
    codes = {code for path in Path(simcase.__file__).parent.rglob("*.py")
             for code in re.findall(r"""["'](W-[A-Z0-9-]+)["']""", path.read_text(encoding="utf-8"))}
    assert not LATE_WARNINGS & (BEFORE | UNSEEN | UNSORTED)
    assert codes == LATE_WARNINGS | BEFORE | UNSEEN | UNSORTED
