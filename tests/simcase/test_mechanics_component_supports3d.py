# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Supports by component, ``prescribed_displacement: {boundary: {"y": "0 mm", "z": "0 mm"}}``, in ``mechanics.modes3d``,
``harmonic3d``, ``random_vibration3d`` and ``response_spectrum3d``.

Registered before implementation (2026-12-23). The bounds are those of the registration.

- S2: a simply supported beam, and the reduced models of two published beams, as documents against galerkin called
  with nodes picked here by position: equal bit for bit, in the four kinds.
- S3: "fixed" and three zero components, "roller" and the zero normal component: the solutions equal bit for bit.
- S4: the first frequency of a simply supported beam (length / height 20) on 2, 4 and 8 cells over the height,
  extrapolated, against Timoshenko's beam: 1 %, and the changes fall.
- S5: the mid-span displacement of its first mode under a flat spectrum, extrapolated, against (4/pi) Sa / w^2: 2 %.
- S6: its RMS displacement under a flat density against Miles' formula, at the mesh's own frequency: 1 %.
- S7: its amplitude at the first resonance, extrapolated, against (4/pi) a / (alpha w): 3 %.
- S8: supports that leave a rigid motion are refused before the solve, and the motion is named.
- S9: a displacement other than 0, an empty entry, an unknown component, a name in both keys, a name that is no
  boundary, no support at all: one code, one path, the path written once, before the solve.
- S10: a component that two boundaries hold on their shared edge is held once, and the order of the keys does not matter.
- S11: the document in mm and in m: 1e-9.

The beam of S4 to S7 is half a beam: its end face is held along y and z (free to turn), the mid-span face along x (a plane
of symmetry). Holding x on an end face would also stop that face from turning.
"""
import copy
import math

import numpy as np
import pytest

import galerkin
import simcase
from galerkin.mesh3d import box_mesh
from galerkin.random_vibration3d import solve_random_vibration_3d
from galerkin.response_spectrum3d import DesignSpectrum, solve_response_spectrum_3d
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.structural_modes3d import solve_structural_modes_3d
from simcase import Document, DocumentError, build_thermal3d_mesh, run
from structural_dynamics_reference import consistent_mass

MODES, HARMONIC = "mechanics.modes3d", "mechanics.harmonic3d"
RANDOM, SPECTRUM = "mechanics.random_vibration3d", "mechanics.response_spectrum3d"
KINDS = (MODES, HARMONIC, RANDOM, SPECTRUM)
SOLVE = {MODES: simcase.solve_modes3d, HARMONIC: simcase.solve_harmonic3d,
         RANDOM: simcase.solve_random_vibration3d, SPECTRUM: simcase.solve_response_spectrum3d}
#: the solution arrays of each kind: the saved name and galerkin's
SOLUTION = {MODES: {"frequency": "frequency", "mass_normalized_displacement": "mass_normalized_displacement"},
            HARMONIC: {"displacement": "displacement", "stress": "stress", "reaction_force": "reaction_force"},
            RANDOM: {"modal_frequency": "natural_frequency", "rms_displacement": "rms_displacement",
                     "rms_stress": "rms_stress", "participation_factor": "participation_factor"},
            SPECTRUM: {"displacement": "displacement", "stress": "stress", "base_shear": "base_shear"}}
#: an extruded block's names of the faces of galerkin's box mesh
TAGS = {"x0": "left", "x1": "right", "y0": "bottom", "y1": "top", "z0": "z0", "z1": "z1"}
STEEL = (200e9, 0.3, 7850.0)
O = "0 mm"


def held(**faces):
    """``held(x0="yz")``: the document's entry, named by the extrude route's tags."""
    return {TAGS[face]: {c: O for c in comps} for face, comps in faces.items()}


def block(kind, size, material, entry, unit="mm"):
    """A block of ``size`` metres as one extruded layer, its physics entry of type ``kind``."""
    scale = {"mm": 1e3, "m": 1.0}[unit]
    lx, ly, lz = (float(v) * scale for v in size)
    young, poisson, density = material
    comp = {"dimension": "3d", "length_unit": unit,
            "domain": {"xmin": 0, "xmax": lx, "ymin": 0, "ymax": ly, "zmin": 0, "zmax": lz},
            "background": {"material": None},
            "features": [{"name": "bar", "type": "layers", "z0": 0,
                          "layers": [{"name": "bar", "thickness": lz, "material": "bar"}]}]}
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"bar": {"youngs_modulus": f"{young!r} Pa", "poisson_ratio": poisson,
                                  "mass_density": f"{density!r} kg/m^3"}},
            "physics": {"s": {"type": kind, **entry}}, "mesh": {"element_size": f"{min(lx, ly, lz)!r} {unit}"}}


def cells(size, counts):
    """galerkin's box mesh of the block, with the extrude route's names."""
    mesh = box_mesh(*size, *counts)
    mesh.region_names = ["bar"]
    mesh.tagged_faces = {TAGS[k]: v for k, v in mesh.tagged_faces.items()}
    mesh.boundary = {TAGS[k]: v for k, v in mesh.boundary.items()}
    return mesh


def pairs_on(mesh, planes):
    """{(node, component): 0.0} of the nodes on each plane (axis, coordinate, components), by position."""
    x = np.asarray(mesh.nodes)
    return {(int(n), c): 0.0 for axis, at, comps in planes
            for n in np.flatnonzero(np.abs(x[:, axis] - at) <= 1e-9 * np.ptp(x, axis=0).max()) for c in comps}


def node_at(mesh, *point):
    distance = np.linalg.norm(np.asarray(mesh.nodes) - np.array(point), axis=1)
    assert distance.min() < 1e-9
    return int(distance.argmin())


def excitation(kind, axis, frequency):
    """What each kind's entry holds beside its supports: every load along ``axis``."""
    e = [float(c == axis) for c in range(3)]
    return {MODES: {"mode_count": 3},
            HARMONIC: {"frequency": {"unit": "Hz", "values": [0.0, 0.7 * frequency]},
                       "body_force_density": [f"{1e4 * v!r} N/m^3" for v in e],
                       "mass_proportional_damping_coefficient": "5 1/s"},
            RANDOM: {"mode_count": 3, "excitation_direction": e, "modal_damping_ratio": 0.02,
                     "frequency": {"unit": "Hz", "values": [frequency / 100, 100 * frequency]},
                     "base_acceleration_spectral_density": {"unit": "m^2/s^3", "values": [2.0, 2.0]}},
            SPECTRUM: {"mode_count": 3, "excitation_direction": e, "combination": "srss",
                       "design_spectrum": {"modal_damping_ratio": 0.02,
                                           "frequency": {"unit": "Hz", "values": [frequency / 100, 1000 * frequency]},
                                           "spectral_acceleration": {"unit": "m/s^2", "values": [3.0, 3.0]}}}}[kind]


def engine(kind, mesh, fixed, material, axis, frequency):
    """galerkin called with SI inputs written here, the same problem as ``excitation``."""
    young, poisson, density = material
    e = [float(c == axis) for c in range(3)]
    common = dict(youngs_modulus=young, poisson_ratio=poisson, mass_density=density, prescribed_displacement=fixed)
    if kind == MODES:
        return solve_structural_modes_3d(mesh, mode_count=3, **common)
    if kind == HARMONIC:
        return solve_structural_harmonic_3d(mesh, frequency=[0.0, 0.7 * frequency],
                                            body_force_density=[1e4 * v for v in e],
                                            mass_proportional_damping_coefficient=5.0, **common)
    if kind == RANDOM:
        return solve_random_vibration_3d(mesh, frequency=[frequency / 100, 100 * frequency], mode_count=3,
                                         base_acceleration_spectral_density=[2.0, 2.0], excitation_direction=e,
                                         modal_damping_ratio=0.02, **common)
    spectrum = DesignSpectrum(modal_damping_ratio=0.02, frequency=[frequency / 100, 1000 * frequency],
                              spectral_acceleration=[3.0, 3.0])
    return solve_response_spectrum_3d(mesh, spectrum=spectrum, mode_count=3, combination="srss",
                                      excitation_direction=e, **common)


def solved(data, mesh=None):
    doc = Document.from_dict(copy.deepcopy(data))
    if mesh is None:
        return run(doc, verbose=False)
    return SOLVE[data["physics"]["s"]["type"]](doc, mesh, verbose=False)


def same_solution(a, b, kind):
    left, right = a.arrays(), b.arrays()
    for name in SOLUTION[kind]:
        assert left[name].dtype == right[name].dtype and np.array_equal(left[name], right[name]), name


# ----------------------------------------------------------------------------- S2: the document is the engine's problem

INCH, PSI = 0.0254, 6894.757
BIGGS = (120 * INCH, 7 * INCH, 1.4577244 / 2 * INCH)
#: size, cells, material, the document's supports, the same planes by position, the axis loaded, a frequency in Hz
MODELS = {
    "whole beam": ((0.2, 0.01, 0.01), (20, 2, 2), STEEL, held(x0="xyz", x1="yz"),
                   [(0, 0.0, (0, 1, 2)), (0, 0.2, (1, 2))], 2, 900.0),
    # an eighth of the 10 m beam of NAFEMS test 5: the end, mid-span, the neutral plane, mid-width
    "deep beam": ((5.0, 1.0, 1.0), (10, 2, 2), (200e9, 0.3, 8000.0), held(x0="yz", x1="x", y0="xz", z0="z"),
                  [(0, 0.0, (1, 2)), (0, 5.0, (0,)), (1, 0.0, (0, 2)), (2, 0.0, (2,))], 1, 42.65),
    # an eighth of Biggs' beam of 240 in
    "spectrum beam": (BIGGS, (34, 2, 1), (30e6 * PSI, 0.3, 0.0098 * PSI / INCH**2), held(x0="y", x1="x", y0="x", z0="z"),
                      [(0, 0.0, (1,)), (0, BIGGS[0], (0,)), (1, 0.0, (0,)), (2, 0.0, (2,))], 1, 6.1)}


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("model", list(MODELS))
def test_s2_a_document_equals_the_engine_called_directly(model, kind):
    size, counts, material, supports, planes, axis, frequency = MODELS[model]
    mesh = cells(size, counts)
    data = block(kind, size, material, {"prescribed_displacement": supports, **excitation(kind, axis, frequency)}, "m")
    # the document's own numbers must be the SI ones: a length and a modulus in SI are not converted
    result = solved(data, mesh)
    fixed = pairs_on(mesh, planes)
    direct = engine(kind, mesh, dict(sorted(fixed.items())), material, axis, frequency)
    arrays = result.arrays()
    for name, engine_name in SOLUTION[kind].items():
        expected = np.asarray(getattr(direct, engine_name))
        assert np.array_equal(arrays[name], expected.reshape(arrays[name].shape)), name
    held_pairs = list(zip(arrays["prescribed_node_ids"].tolist(), arrays["prescribed_components"].tolist()))
    assert held_pairs == sorted(fixed)
    summary = result.summary()
    assert summary["supports"] == {}
    assert summary["prescribed_displacement"] == {
        name: {c: {"value": 0.0, "unit": "m"} for c in comps} for name, comps in supports.items()}


# ----------------------------------------------------------------------------- S3, S10, S11

SMALL, SMALL_CELLS = (0.06, 0.02, 0.01), (6, 2, 1)


@pytest.mark.parametrize("kind", KINDS)
def test_s3_fixed_and_roller_equal_their_components(kind):
    mesh, more = cells(SMALL, SMALL_CELLS), excitation(kind, 2, 2000.0)
    words = block(kind, SMALL, STEEL, {"supports": {"left": "fixed", "bottom": "roller"}, **more})
    parts = block(kind, SMALL, STEEL, {"prescribed_displacement": held(x0="xyz", y0="y"), **more})
    mixed = block(kind, SMALL, STEEL, {"supports": {"left": "fixed"}, "prescribed_displacement": held(y0="y"), **more})
    a = solved(words, mesh)
    for other in (parts, mixed):
        same_solution(a, solved(other, mesh), kind)
    assert "prescribed_displacement" not in a.summary()


@pytest.mark.parametrize("kind", KINDS)
def test_s10_a_shared_edge_is_held_once_and_the_order_does_not_matter(kind):
    mesh, more = cells(SMALL, SMALL_CELLS), excitation(kind, 2, 2000.0)
    entry = held(x0="yz", x1="x", z0="yz")
    one = solved(block(kind, SMALL, STEEL, {"prescribed_displacement": entry, **more}), mesh)
    turned = {key: dict(reversed(comps.items())) for key, comps in reversed(entry.items())}
    two = solved(block(kind, SMALL, STEEL, {"prescribed_displacement": turned, **more}), mesh)
    same_solution(one, two, kind)
    for result in (one, two):
        pairs = [pair for group in result.supports.values() for pair in group]
        assert len(pairs) == len(set(pairs))
        assert set(pairs) == set(pairs_on(mesh, [(0, 0.0, (1, 2)), (0, SMALL[0], (0,)), (2, 0.0, (1, 2))]))


def test_s10_the_reactions_of_a_harmonic_run_are_counted_once():
    """At 0 Hz two supports that both hold z balance the whole load, 1e4 N/m^3 over the volume, once."""
    mesh, more = cells(SMALL, SMALL_CELLS), excitation(HARMONIC, 2, 2000.0)
    result = solved(block(HARMONIC, SMALL, STEEL, {"prescribed_displacement": held(x0="yz", x1="x", y0="yz"), **more}), mesh)
    by_support = result.reaction_force_by_support()
    assert list(by_support) == ["left", "right", "bottom"]               # left and bottom share an edge
    total = sum(force[0] for force in by_support.values())
    assert total == pytest.approx([0, 0, -1e4 * float(np.prod(SMALL))], rel=1e-9, abs=1e-9)


@pytest.mark.parametrize("kind", KINDS)
def test_s11_millimetres_and_metres_agree(kind):
    mesh, more = cells(SMALL, SMALL_CELLS), excitation(kind, 2, 2000.0)
    entry = held(x0="yz", x1="x", y0="y")
    metres = {k: {c: 0.0 for c in v} for k, v in entry.items()}
    a = solved(block(kind, SMALL, STEEL, {"prescribed_displacement": entry, **more}, "mm"), mesh)
    data = block(kind, SMALL, STEEL, {"prescribed_displacement": entry, **more}, "m")
    data["physics"]["s"]["prescribed_displacement"] = {k: dict.fromkeys(v, "0 m") for k, v in metres.items()}
    b = solved(data, mesh)
    for name in SOLUTION[kind]:
        left, right = np.asarray(a.arrays()[name]), np.asarray(b.arrays()[name])
        assert np.max(np.abs(left - right)) <= 1e-9 * np.max(np.abs(right)), name


# ----------------------------------------------------------------------------- S4 to S7: half a simply supported beam

LENGTH, HEIGHT = 0.2, 0.01
HALF = (LENGTH / 2, HEIGHT / 2, HEIGHT)                       # to mid-span, to mid-width, the height
SIMPLE = held(x0="yz", x1="x", y0="y")
LADDER = (2, 4, 8)                                            # cells over the height


def timoshenko(length, height, material):
    """First natural frequency (rad/s) of a simply supported Timoshenko beam of rectangular section: the lower root of
    rho^2 I/(k G) w^4 - (rho A + rho I p^2 (1 + E/(k G))) w^2 + E I p^4 = 0, p = pi / length, per unit width."""
    young, nu, rho = material
    k, shear = 10 * (1 + nu) / (12 + 11 * nu), young / (2 * (1 + nu))
    area, inertia, p = height, height**3 / 12, math.pi / length
    a, b, c = (rho**2 * inertia / (k * shear), rho * area + rho * inertia * p**2 * (1 + young / (k * shear)),
               young * inertia * p**4)
    return math.sqrt((b - math.sqrt(b * b - 4 * a * c)) / (2 * a))


OMEGA = timoshenko(LENGTH, HEIGHT, STEEL)


def half_beam(kind, n, **entry):
    counts = (n * round(LENGTH / 2 / HEIGHT), n // 2, n)
    data = block(kind, HALF, STEEL, {"prescribed_displacement": SIMPLE, **entry})
    return solved(data, cells(HALF, counts))


def middle(result):
    return node_at(result.mesh, HALF[0], 0.0, HEIGHT / 2)


def extrapolated(values):
    """The limit of an h^2 error from the two finest meshes, and that the changes fall."""
    assert abs(values[2] - values[1]) < abs(values[1] - values[0])
    return values[2] + (values[2] - values[1]) / 3


def test_s4_the_first_frequency_is_timoshenko_s():
    values = [float(half_beam(MODES, n, mode_count=1).frequency[0]) for n in LADDER]
    limit, exact = extrapolated(values), OMEGA / (2 * math.pi)
    print(f"S4 {values} -> {limit} Hz, Timoshenko {exact} Hz, {limit / exact - 1:+.3%}")
    assert limit == pytest.approx(exact, rel=0.01)


def test_s5_the_first_mode_under_a_flat_spectrum():
    spectrum = {"modal_damping_ratio": 0.02, "frequency": {"unit": "Hz", "values": [1.0, 1e6]},
                "spectral_acceleration": {"unit": "m/s^2", "values": [3.0, 3.0]}}
    values = []
    for n in LADDER:
        result = half_beam(SPECTRUM, n, mode_count=1, excitation_direction=[0, 0, 1], combination="srss",
                           design_spectrum=spectrum)
        values.append(float(result.displacement[middle(result), 2]))
    limit, exact = extrapolated(values), 4 / math.pi * 3.0 / OMEGA**2
    print(f"S5 {values} -> {limit} m, closed form {exact} m, {limit / exact - 1:+.3%}")
    assert limit == pytest.approx(exact, rel=0.02)


def test_s6_the_rms_of_one_mode_is_miles():
    n, density, ratio = 4, 2.0, 0.02
    modes = half_beam(MODES, n, mode_count=1)
    f, shape = float(modes.frequency[0]), modes.mass_normalized_displacement[0]
    result = half_beam(RANDOM, n, mode_count=1, excitation_direction=[0, 0, 1], modal_damping_ratio=ratio,
                       frequency={"unit": "Hz", "values": [f / 100, 100 * f]},
                       base_acceleration_spectral_density={"unit": "m^2/s^3", "values": [density, density]})
    gamma = float(shape[:, 2] @ consistent_mass(modes.mesh, STEEL[2]) @ np.ones(len(shape)))
    # Miles: the RMS absolute acceleration of one oscillator is sqrt(pi/2 f Q W); divided by w^2, its displacement
    rms = math.sqrt(math.pi / 2 * f * density / (2 * ratio)) / (2 * math.pi * f)**2
    at = middle(result)
    exact = abs(gamma * shape[at, 2]) * rms
    got = float(result.rms_displacement[at, 2])
    print(f"S6 {got} m, Miles {exact} m, {got / exact - 1:+.3%}; participation at mid-span {gamma * shape[at, 2]}")
    assert got == pytest.approx(exact, rel=0.01)


def test_s7_the_amplitude_at_the_first_resonance():
    alpha, load = 0.04 * OMEGA, 1e4                            # 2 % of critical at the first mode
    values = []
    for n in LADDER:
        f = float(half_beam(MODES, n, mode_count=1).frequency[0])
        result = half_beam(HARMONIC, n, frequency=f"{f!r} Hz", body_force_density=["0 N/m^3", "0 N/m^3", f"{load} N/m^3"],
                           mass_proportional_damping_coefficient=f"{alpha!r} 1/s")
        values.append(float(abs(result.displacement[0, middle(result), 2])))
    limit, exact = extrapolated(values), 4 / math.pi * load / STEEL[2] / (alpha * OMEGA)
    print(f"S7 {values} -> {limit} m, closed form {exact} m, {limit / exact - 1:+.3%}")
    assert limit == pytest.approx(exact, rel=0.03)


# ----------------------------------------------------------------------------- S8, S9: refusals, before any solve

@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    for module, name in ((galerkin.structural_modes3d, "solve_structural_modes_3d"),
                         (galerkin.structural_harmonic3d, "solve_structural_harmonic_3d"),
                         (galerkin.random_vibration3d, "solve_random_vibration_3d"),
                         (galerkin.response_spectrum3d, "solve_response_spectrum_3d")):
        monkeypatch.setattr(module, name, boom)


def refusal(kind, entry):
    """``(code, path, the whole message)`` of the one error of a run."""
    data = block(kind, SMALL, STEEL, {**entry, **excitation(kind, 2, 2000.0)})
    with pytest.raises(DocumentError) as err:
        solved(data)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1 and (errors[0].code, errors[0].path) == (err.value.code, err.value.path)
    return err.value.code, err.value.path, str(err.value)


ALL = "translation along x, y and z; rotation about x, y and z"
FREE = {"both ends, y and z": (held(x0="yz", x1="yz"), 1, "translation along x"),
        "one end, y and z": (held(x0="yz"), 3, "translation along x; rotation about y and z"),
        "one face, its normal": (held(x0="x"), 3, "translation along y and z; rotation about x"),
        "one face, one tangent": (held(x0="y"), 4, "translation along x and z; rotation about y and z"),
        "two normals": (held(x0="x", y0="y"), 1, "translation along z")}


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("case", list(FREE))
def test_s8_the_free_motions_are_named_before_any_solve(case, kind, no_solve):
    entry, count, names = FREE[case]
    code, path, said = refusal(kind, {"prescribed_displacement": entry})
    assert (code, path) == ("E-CONTRACT", "physics.s.prescribed_displacement")
    if "rotation" in names:
        assert said.endswith("normal to x, y and z; prescribed_displacement holds single components, and a face held along its "
                             "normal cannot turn.")
    else:                              # a simply supported beam slides along x: "fix one face" clamped it (950 Hz for 608)
        assert f"; hold one face along {names[-1]}. A face held along its normal cannot turn: " in said
        assert f"model one half and hold the plane of symmetry along {names[-1]} instead" in said and "fix one" not in said
    assert f"Supports leave c free to move or turn in {count} independent way{'s' * (count > 1)} ({names}); " in said


def test_s8_a_free_motion_is_refused_at_the_key_the_document_has(no_solve):
    more = "; prescribed_displacement holds single components, and a face held along its normal cannot turn."
    for entry, key, said_more in (({"supports": {"left": "roller"}}, "supports", False),
                                  ({"supports": {"left": "roller"}, "prescribed_displacement": held(z0="y")}, "supports", True),
                                  ({"prescribed_displacement": held(y0="y")}, "prescribed_displacement", True)):
        code, path, said = refusal(MODES, entry)
        assert (code, path, said.endswith(more)) == ("E-CONTRACT", f"physics.s.{key}", said_more)


def test_s8_the_check_helpers_refuse_as_run_does_and_name_what_is_held():
    entry, count, names = FREE["both ends, y and z"]
    for kind, check in ((MODES, simcase.check_modes3d), (HARMONIC, simcase.check_harmonic3d),
                        (RANDOM, simcase.check_random_vibration3d), (SPECTRUM, simcase.check_response_spectrum3d)):
        data = block(kind, SMALL, STEEL, {"prescribed_displacement": entry, **excitation(kind, 2, 2000.0)})
        mesh = build_thermal3d_mesh(copy.deepcopy(data))
        with pytest.raises(DocumentError, match="translation along x"):
            check(data, mesh)
        data["physics"]["s"]["prescribed_displacement"] = held(x0="zy", x1="x", y0="y")
        check(data, mesh)
        if kind in (MODES, HARMONIC):
            supports = simcase.modes3d_supports if kind == MODES else simcase.harmonic3d_supports
            assert supports(data, mesh) == {"left": ("y", "z"), "right": ("x",), "bottom": ("y",)}


@pytest.mark.parametrize("points, comps, names", [
    # one point held: it turns about any axis; two points: about the line through them, along (1, 1, 0) here
    ([(0, 0, 0)], (0, 1, 2), "rotation about x, y and z"),
    ([(0, 0, 0), (1, 1, 0)], (0, 1, 2), "rotation about (0.707, 0.707, 0)"),
    ([], (), ALL)])
def test_s8_the_names_of_motions_off_the_axes(points, comps, names):
    from simcase import mechanics3d as m3
    rows = [m3._modes(np.array([p], dtype=float) - 0.5, np.array([c])) for p in points for c in comps]
    rows = np.vstack(rows) if rows else np.zeros((0, 6))
    rank = int(np.linalg.matrix_rank(rows, tol=m3.RIGID_RANK_TOLERANCE)) if len(rows) else 0
    assert m3._free_motions(rows, rank) == names


REFUSED = {
    "a displacement": ({"prescribed_displacement": {"left": {"y": "1 um", "z": O}}}, "E-DOMAIN",
                       "prescribed_displacement.left.y", "takes no moving support"),
    "no component": ({"prescribed_displacement": {"left": {}}}, "E-KEY-MISSING", "prescribed_displacement.left",
                     "give at least one of x, y and z"),
    "an unknown component": ({"prescribed_displacement": {"left": {"uy": O}}}, "E-KEY-UNKNOWN",
                             "prescribed_displacement.left.uy", "x, y, z"),
    "a name in both keys": ({"supports": {"left": "roller"}, "prescribed_displacement": held(x0="yz")}, "E-CONTRACT",
                            "prescribed_displacement.left", "'left' also has a support; give that boundary one entry"),
    "no such boundary": ({"prescribed_displacement": {"lid": {"y": O}}}, "E-SELECTION-UNKNOWN",
                         "prescribed_displacement.lid", "no tag of that name"),
    "no support": ({}, "E-KEY-MISSING", "supports", "give at least one support"),
    "empty supports": ({"supports": {}, "prescribed_displacement": {}}, "E-KEY-MISSING", "supports",
                       "give at least one support")}


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("case", list(REFUSED))
def test_s9_refusals_have_one_code_and_one_path(case, kind, no_solve):
    entry, code, path, words = REFUSED[case]
    got = refusal(kind, entry)
    assert got[:2] == (code, f"physics.s.{path}")
    assert words in got[2] and got[2].count(f"physics.s.{path}") == 1
    if case == "a displacement":
        assert f"{kind} takes no moving support" in got[2]


@pytest.mark.parametrize("name", ["PRESTRESSED_MODES_TENSION_BAR", "ROTATING_OVERHUNG_ROTOR"])
def test_the_kinds_with_a_static_prestress_refuse_components_and_do_not_offer_them(name):
    """Not registered: added when the two kinds landed. They hold whole faces, so no component can be held in the static
    solve alone, and W-PRESTRESS-SUPPORT-RELEASED needs no word for one."""
    from simcase import mechanics_dynamics3d_examples as examples
    data = copy.deepcopy(getattr(examples, name))
    (entry_name, entry), = data["physics"].items()
    path = f"physics.{entry_name}"
    face = next(iter(entry["supports"]))

    def refused(**change):
        changed = copy.deepcopy(data)
        changed["physics"][entry_name].update(change)
        with pytest.raises(DocumentError) as caught:
            Document.from_dict(changed).validate()
        return caught.value.code, caught.value.path, str(caught.value)
    code, where, said = refused(prescribed_displacement={face: {"x": O}})
    assert (code, where) == ("E-CONTRACT", f"{path}.prescribed_displacement") and entry["type"] in said
    for key in ("supports", "prestress_supports"):
        assert refused(**{key: {face: {"x": O}}})[:2] == ("E-VALUE-FORM", f"{path}.{key}.{face}")
    code, where, said = refused(supports={})
    assert (code, where) == ("E-KEY-MISSING", f"{path}.supports") and "prescribed_displacement" not in said
