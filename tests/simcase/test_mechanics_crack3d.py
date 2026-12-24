# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.crack3d documents. The criteria C1 to C10 were registered before the results
(docs/packages/simcase/mechanics_crack3d.md, "Validation"); each test names its row and prints what it measured."""
import copy
import json

import numpy as np
import pytest

from crack_meshes import joined
from galerkin import QuadraticMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.fracture3d import crack_front_integrals
from simcase import Document, crack_mesh3d, mechanics_crack3d as c3, run
from simcase.diagnostics import DocumentError

K = tuple(f"{m}_stress_intensity_factor" for m in ("opening", "sliding", "tearing"))
CLOSED = 2 / np.sqrt(np.pi)                 # K_I / (sigma sqrt(a)) of a circular crack in an infinite body


def document(crack, box, h, supports=None, traction=None, *, unit=1.0, load=1e6, modulus=2e11, **physics):
    """A document in metres; ``unit`` scales every length, ``load`` the tractions given in units of it."""
    low, high = (tuple(float(v) for v in end) for end in box)
    size = lambda v: f"{float(v) * unit!r} m"
    entry = {key: [size(x) for x in v] if key.endswith("position") else {a: size(x) for a, x in v.items()}
             if key == "semi_axes" else size(v) if key == "length" else
             {"unit": "m", "values": [[x * unit for x in pair] for pair in v]} if key == "integration_annulus_radii"
             else v for key, v in crack.items()}
    domain = {a + end: v for a, pair in zip("xyz", zip(low, high)) for end, v in zip(("min", "max"), pair)}
    names = {1.0: "m", 1e-3: "mm", 1e-6: "um", 1e-9: "nm"}
    scale, length_unit = (1.0, names[unit]) if unit in names else (unit, "m")
    return Document.from_dict({
        "openphysics": "0.3", "name": "crack",
        "geometry": {"version": 1, "components": {"box": {
            "dimension": "3d", "length_unit": length_unit, "domain": {k: v * scale for k, v in domain.items()},
            "background": {"material": "steel"}}}},
        "materials": {"steel": {"youngs_modulus": f"{modulus!r} Pa", "poisson_ratio": 0.3}},
        "physics": {"crack": {"type": c3.TYPE, "crack": entry, "supports": supports or {},
                              "traction": {side: [f"{x * load!r} Pa" for x in t] for side, t in traction.items()},
                              **physics}},
        "mesh": {"element_size": size(h)}})


PULL = {"z0": (0, 0, -1.0), "z1": (0, 0, 1.0)}


def circle(h=0.2, half=5.0, quarter=True, **kwargs):
    """A circular crack of radius 1 in a box of half width ``half`` under tension, a quarter of it or the whole."""
    low = 0.0 if quarter else -half
    return document(dict(shape="elliptical", normal="z", position=(0, 0, 0), semi_axes={"x": 1.0, "y": 1.0}),
                    ((low, low, -half), (half,) * 3), h,
                    {"x0": "roller", "y0": "roller"} if quarter else {}, PULL, **kwargs)


def surface(a=1.0, c=1.5, t=2.5, b=4.0, height=None, h=0.15, half=True, **kwargs):
    height = b if height is None else height
    return document(dict(shape="elliptical", normal="z", position=(0, 0, 0), semi_axes={"x": c, "y": a}),
                    ((0.0 if half else -b, 0, -height), (b, t, height)), h, {"x0": "roller"} if half else {},
                    kwargs.pop("traction", PULL), **kwargs)


def through(h=0.025, a=0.5, width=0.2, height=2.0, traction=PULL, **kwargs):
    return document(dict(shape="through", normal="z", mouth_face="x0", mouth_position=(0, 0, 0), length=a),
                    ((0, 0, -height), (1, width, height)), h, {"y0": "roller", "y1": "roller"}, traction, **kwargs)


def k_of(result, row=0):
    return np.array([getattr(result.front, name)[row] for name in K])


@pytest.fixture(scope="module")
def plate():
    return run(surface(), verbose=False)


# ---- the mesh --------------------------------------------------------------------------------------------------------

BOXES = [crack_mesh3d.BoxCrack((-3, -3, -3), (3, 3, 3), 2, (0, 0, 0), ((0, 1.0), (1, 1.0))),
         crack_mesh3d.BoxCrack((-5, 0, -4), (6, 1.67, 5), 2, (0.5, 0, 0.1), ((0, 2.5), (1, 1.0))),
         crack_mesh3d.BoxCrack((0, 0, 0), (10, 3, 4), 0, (4, 1, 4), ((1, 0.5), (2, 0.8))),
         crack_mesh3d.BoxCrack((0, 0, -5), (5, 1.67, 5), 2, (0, 1.67, 0), ((0, 2.5), (1, 1.0))),
         crack_mesh3d.BoxCrack((0, 0, 0), (1, 10, 40), 2, (0.5, 4, 20), across=0, direction=-1)]


@pytest.mark.parametrize("crack", BOXES)
def test_the_mesh_fills_the_box_and_is_cut_along_the_crack(crack):
    h = 0.05 * min([v for _a, v in crack.semi_axes] or [4.0])
    mesh, front = crack_mesh3d.box_crack_mesh(crack, h)
    area = lambda tag: np.linalg.norm(np.cross(*(mesh.nodes[mesh.tagged_faces[tag]][:, k] - mesh.nodes[
        mesh.tagged_faces[tag]][:, 0] for k in (1, 2))), axis=1).sum() / 2
    assert np.abs(mesh.volumes()).sum() == pytest.approx(np.prod(np.subtract(crack.upper, crack.lower)), rel=1e-12)
    assert set(mesh.tagged_faces) == {*c3.SIDES, "crack_upper", "crack_lower"}
    upper, lower = area("crack_upper"), area("crack_lower")
    cut = sum(any(abs(crack.centre[a] - end[a]) < 1e-12 for end in (crack.lower, crack.upper))
              for a, _v in crack.semi_axes)
    exact = np.pi * np.prod([v for _a, v in crack.semi_axes]) / 2 ** cut if crack.semi_axes else 6.0 * 1.0
    assert upper == pytest.approx(lower, rel=1e-12) and upper == pytest.approx(exact, rel=0.01)
    # the first layer of elements has the same thickness all along the front, also where it bends most
    assert crack_mesh3d.first_layer(mesh, front) == pytest.approx(np.sqrt(2) * h, rel=0.03)
    shared = np.intersect1d(mesh.tagged_faces["crack_upper"], mesh.tagged_faces["crack_lower"])
    assert np.array_equal(shared, np.sort(front))
    assert (mesh.nodes[np.unique(mesh.tagged_faces["crack_upper"]), crack.axis] == crack.centre[crack.axis]).all()


@pytest.mark.parametrize("count", range(8, 21))
def test_every_element_size_keeps_the_edges_of_the_box(count):
    """With an odd count of elements in a quarter of the front the edges were cut off, and the run was refused after
    its solve."""
    for crack, share in ((crack_mesh3d.BoxCrack((-3, -3, -3), (3, 3, 3), 2, (0, 0, 0), ((0, 1.0), (1, 1.0))), 1),
                         (crack_mesh3d.BoxCrack((0, 0, -5), (12, 1.67, 5), 2, (0, 0, 0), ((0, 2.5), (1, 1.0))), 0.25)):
        mesh, front = crack_mesh3d.box_crack_mesh(crack, np.pi / 4 / (count - 0.01))
        box = np.prod(np.subtract(crack.upper, crack.lower))
        assert np.abs(mesh.volumes()).sum() == pytest.approx(box, rel=1e-12)
        assert len(front) == (4 * (count + count % 2) if share == 1 else count + count % 2 + 1)
        assert (mesh.nodes[np.unique(mesh.tagged_faces["crack_upper"]), 2] == 0).all()


# ---- C1: the document is the two engine calls ------------------------------------------------------------------------

def test_the_run_is_the_engine_on_the_same_mesh():
    doc = through(h=0.1)
    result = run(doc, verbose=False)
    doc.validate()
    mesh, _front = c3.build_mesh(doc)
    x = mesh.nodes
    held = {(int(n), 1): 0.0 for n in np.flatnonzero((x[:, 1] == 0) | (x[:, 1] == x[:, 1].max()))}
    corner = np.isin(x[:, 0], [0.0, 1.0]) & (np.abs(x[:, 2]) == 2.0)
    extra = [pair for pair in result.solver_arguments["prescribed_displacement"] if pair not in held]
    assert len(extra) == 3 and corner[[n for n, _ in extra]].all()        # the two slides and the turn left free
    held.update({pair: 0.0 for pair in extra})
    traction = {"z0": (0.0, 0.0, -1e6), "z1": (0.0, 0.0, 1e6)}
    material, r = dict(youngs_modulus=2e11, poisson_ratio=0.3), 0.6 * 0.5             # the page's rule for the tubes
    solid = solve_elasticity_3d(mesh, prescribed_displacement=held, traction=traction, **material)
    front = crack_front_integrals(solid, mesh, crack_faces=("crack_upper", "crack_lower"), **material,
                                  integration_annulus_radii=[(r / 2, r), (r / 2, 0.75 * r)], front_averaging_length=0.0,
                                  traction=traction, body_force_density=(0.0, 0.0, 0.0))
    assert max(abs(solid.reaction_force[pair]) for pair in extra) <= 1e-9 * 1e6 * 0.2      # they carry nothing
    assert np.array_equal(solid.displacement, result.solid.displacement)
    for name in (*K, "j_integral", "energy_release_rate", "position"):
        assert np.array_equal(getattr(front, name), getattr(result.front, name), equal_nan=True), name


# ---- C3 to C5: closed forms and symmetric parts ----------------------------------------------------------------------

@pytest.mark.slow
def test_a_circular_crack_converges():
    errors = [np.abs(k_of(run(circle(h, 8.0), verbose=False)) / (1e6 * CLOSED) - [[1.0], [0], [0]]).max()
              for h in (0.2, 0.1)]
    print(f"\nC3 body of 16 radii, h = 0.2, 0.1: {100 * np.array(errors)} %")
    assert errors[1] <= 0.02


def tada(x):
    """K_I / (sigma sqrt(pi a)) of a single-edge-cracked strip (within 0.5 %)."""
    return 0.265 * (1 - x) ** 4 + (0.857 + 0.265 * x) / (1 - x) ** 1.5


def test_a_crack_across_the_width_in_plane_strain():
    """C4: the strip, load and equation of the 2D edge_crack's gate F1."""
    a = 0.5
    result = run(through(), verbose=False)
    k = k_of(result) / (1e6 * np.sqrt(np.pi * a) * tada(a))
    print(f"\nC4 a/b = {a}: K_I {100 * (k[0].min() - 1):.2f} to {100 * (k[0].max() - 1):.2f} %")
    assert np.abs(k - [[1.0], [0], [0]]).max() <= 0.015
    assert (result.front_end_condition[[0, -1]] == c3.END_CONDITIONS.index("symmetry_plane")).all()


def test_shear_has_the_sign_of_the_convention():
    """The side the normal points to moves away from the crack along its extension: K_II > 0."""
    result = run(through(h=0.1, traction={"z1": (1.0, 0, 0), "z0": (-1.0, 0, 0), "x1": (0, 0, 1.0),
                                          "x0": (0, 0, -1.0)}), verbose=False)
    k = k_of(result)
    assert (k[1] > 0).all() and np.abs(k[2]).max() <= 0.02 * k[1].max()


def _apart(part, whole):
    near = [np.argmin(np.linalg.norm(whole.front.position - x, axis=1)) for x in part.front.position]
    assert not whole.front.front_end.any() and len(whole.front.front_nodes) == 32
    return np.abs(k_of(whole)[:, near] - k_of(part)).max() / k_of(part)[0].max()


@pytest.mark.slow
def test_a_quarter_is_the_whole():
    """C5: the same crack without symmetry planes, a closed front, on the quarter's mesh and its mirror images."""
    quarter, whole = (circle(half=2.5, quarter=q) for q in (True, False))
    for doc in (quarter, whole):
        doc.validate()
    mesh, _front = c3.build_mesh(quarter)
    mirrored = QuadraticMesh3D.from_mesh(joined(joined(mesh.linear_mesh, 0), 1))
    apart = _apart(c3._solve(quarter, mesh, 0.0, False), c3._solve(whole, mirrored, 0.0, False))
    print(f"\nC5: {apart:.2e}")
    assert apart <= 3e-4


@pytest.mark.slow
def test_the_mesh_of_a_whole_crack():
    """Not registered: the run's own meshes of the quarter and of the whole crack, which are cut differently."""
    apart = _apart(*(run(circle(half=2.5, quarter=q), verbose=False) for q in (True, False)))
    print(f"\nquarter and whole, own meshes: {apart:.2e}")
    assert apart <= 1e-2


# ---- C6: units and directions ----------------------------------------------------------------------------------------

@pytest.mark.parametrize("unit", [1e-9, 1e-3, 1e3])
def test_lengths_scale_out(unit):
    base, scaled = (run(through(h=0.1, unit=u), verbose=False) for u in (1.0, unit))
    assert np.allclose(k_of(scaled) / np.sqrt(unit), k_of(base), rtol=0, atol=1e-9 * k_of(base).max())


@pytest.mark.parametrize("turn", [1, 2])
def test_the_crack_may_face_any_axis(turn, plate):
    """The box turned so that x, y, z become the next axes."""
    base = surface() if turn == 1 else through(h=0.1)
    data = json.loads(json.dumps(base.data, default=float))
    move = lambda name: "xyz"[("xyz".index(name[0]) + turn) % 3] + name[1:]
    roll = lambda v: v[-turn:] + v[:-turn]
    turned = copy.deepcopy(data)
    comp, entry = turned["geometry"]["components"]["box"], turned["physics"]["crack"]
    comp["domain"] = {move(k): v for k, v in comp["domain"].items()}
    crack = entry["crack"]
    crack["normal"] = move(crack["normal"])
    for key, value in list(crack.items()):
        if key.endswith("position"):
            crack[key] = roll(value)
        elif key == "semi_axes":
            crack[key] = {move(k): v for k, v in value.items()}
        elif key == "mouth_face":
            crack[key] = move(value)
    entry["supports"] = {move(k): v for k, v in entry["supports"].items()}
    entry["traction"] = {move(k): roll(v) for k, v in entry["traction"].items()}
    a = plate if turn == 1 else run(base, verbose=False)
    b = run(Document.from_dict(turned), verbose=False)
    assert np.allclose(k_of(b), k_of(a), rtol=0, atol=1e-8 * np.nanmax(k_of(a)), equal_nan=True)
    assert np.allclose(np.roll(a.front.position, turn, axis=1), b.front.position, atol=1e-12)


# ---- C2, C9, C10: surface cracks -------------------------------------------------------------------------------------

def test_a_surface_crack(plate):
    """C2 at one shape, C10: which end is free and which on the symmetry plane, and what the summary says of it."""
    s = plate.summary()
    found = s["published_comparison"]
    print(f"\nC2 a/c = 0.67, a/t = 0.4: {100 * found['largest_relative_difference']:.2f} %")
    assert found["available"] and found["largest_relative_difference"] <= 0.05
    ends = {e["condition"]: e["position"]["values"] for e in s["front_ends"]}
    assert ends["free_surface"][1] == 0 and ends["symmetry_plane"][0] == 0 and len(ends) == 2
    free = plate.front_end_condition == c3.END_CONDITIONS.index("free_surface")
    assert np.array_equal(np.isnan(k_of(plate)[0]), free) and free.sum() == 1
    assert s["front_vertices_without_values"] == 1
    assert any("free surface" in w and "leaves them out" in w for w in s["warnings"])
    assert any("free surface" in line for line in plate.log)
    assert s["crack"]["opens_into"] == ["y0"] and s["crack"]["halved_by_symmetry_plane"] == ["x0"]
    assert s["largest_opening_stress_intensity_factor"]["value"] == np.nanmax(k_of(plate)[0])


@pytest.mark.slow
@pytest.mark.parametrize("ac, at", [(1.0, 0.2), (0.6, 0.4), (0.4, 0.6)])
def test_surface_cracks_against_newman_and_raju(ac, at):
    result = run(surface(c=1 / ac, t=1 / at, b=5 / ac, h=0.1), verbose=False)
    found = result.summary()["published_comparison"]
    print(f"\nC2 a/c = {ac}, a/t = {at}: {100 * found['largest_relative_difference']:.2f} %")
    assert found["largest_relative_difference"] <= 0.05


def _comparison(doc):
    doc.validate()
    return c3.published_comparison(doc)


def test_the_equation_answers_only_within_its_range():
    """C9: just inside and just outside each bound."""
    assert _comparison(surface())[0] is not None and _comparison(surface(half=False))[0] is not None
    outside = {
        "c/b < 0.5": surface(c=1.5, b=3.0), "long plate": surface(height=3.9), "a <= c": surface(c=0.95),
        "a/c > 0.2": surface(c=5.0, b=30.0, h=0.05),
        "no other load": surface(traction={**PULL, "y1": (0, 1.0, 0)}),
        "equal tension": surface(traction={"z0": (0, 0, 1.0), "z1": (0, 0, -1.0)}),
        "embedded": circle(), "whole width": through()}
    for words, doc in outside.items():
        case, why = _comparison(doc)
        assert case is None and words in why, (words, why)
    assert _comparison(surface(c=1.5, b=3.01))[0] is not None and _comparison(surface(c=1.0))[0] is not None
    # a deep crack under another load is not to be judged by the authors' equation for bending either
    bent = {"traction": {"z1": (0, 1.0, 0)}}
    assert "TP-1578" in _comparison(surface(t=1.5, **bent))[1] and "TP-1578" not in _comparison(surface(t=2.5, **bent))[1]
    held = surface(traction={"z1": (0, 0, 1.0)}, )
    data = json.loads(json.dumps(held.data, default=float))
    data["physics"]["crack"]["supports"]["z0"] = "roller"
    assert "symmetry plane" in _comparison(Document.from_dict(data))[1]
    data = json.loads(json.dumps(surface(half=False).data, default=float))
    data["geometry"]["components"]["box"]["domain"]["xmax"] = 4.5
    assert "middle" in _comparison(Document.from_dict(data))[1]


def test_the_equation_is_transcribed():
    """Within the 5 % its authors state of table I of NASA TP-1578, away from the surface."""
    table = {(1.0, 0.2): (1.105, 1.067, 1.053, 1.049), (0.6, 0.4): (1.009, 1.062, 1.121, 1.145),
             (0.4, 0.6): (1.113, 1.247, 1.341, 1.370)}
    from scipy.special import ellipe
    for (ac, at), f in table.items():
        k = c3.newman_raju(1.0, 1 / ac, 1 / at, 5 / ac, np.pi / 2 * np.array([0.25, 0.5, 0.75, 1.0]))
        assert np.abs(k / (np.array(f) * np.sqrt(np.pi) / ellipe(1 - ac ** 2)) - 1).max() <= 0.05


# ---- C7: refusals ----------------------------------------------------------------------------------------------------

def _changed(doc, *path, value):
    data = json.loads(json.dumps(doc.data, default=float))
    at = data
    for key in path[:-1]:
        at = at.setdefault(key, {})
    if value is None:
        del at[path[-1]]
    else:
        at[path[-1]] = value
    return Document.from_dict(data)


CRACK = ("physics", "crack", "crack")
LOADED = CRACK[:-1]
REFUSED = [
    (surface, (*CRACK, "semi_axes", "y"), "2.5 m", "E-DOMAIN", "crack.semi_axes.y", "reaches y1"),
    (surface, (*CRACK, "semi_axes", "x"), "9 m", "E-DOMAIN", "crack.semi_axes.x", "reaches x1"),
    (surface, (*CRACK, "semi_axes"), {"x": "1 m", "z": "1 m"}, "E-KEY-MISSING", "crack.semi_axes", "crack plane"),
    (surface, (*CRACK, "semi_axes"), None, "E-KEY-MISSING", "crack.semi_axes", "needs semi_axes"),
    (surface, (*CRACK, "length"), "1 m", "E-CONTRACT", "crack.length", "not length"),
    (surface, (*CRACK, "position"), ["0 m", "0 m", "4 m"], "E-DOMAIN", "crack.position", "inside the box"),
    (surface, (*CRACK, "position"), ["0 m", "-1 m", "0 m"], "E-DOMAIN", "crack.position", "outside the box"),
    (surface, ("physics", "crack", "supports"), {}, "E-CONTRACT", "crack.position", "corner crack"),
    (surface, (*CRACK, "gauge_pressure"), "1 MPa", "E-CONTRACT", "crack.gauge_pressure", "crack faces"),
    (surface, ("physics", "crack", "body_force_density"), ["0 N/m^3", "0 N/m^3", "1 N/m^3"], "E-CONTRACT",
     "body_force_density", "no body force"),
    (surface, ("physics", "crack", "traction"), {"x0": ["1 MPa", "0 MPa", "0 MPa"]}, "E-CONTRACT", "traction.x0",
     "support 'x0' holds"),
    (surface, ("physics", "crack", "traction"), {}, "E-KEY-MISSING", "traction", "at least one"),
    (surface, ("physics", "crack", "traction"), {"left": ["1 MPa", "0 MPa", "0 MPa"]}, "E-SELECTION-UNKNOWN",
     "traction.left", "x0"),
    (surface, ("materials", "steel", "poisson_ratio"), 0.5, "E-DOMAIN", "poisson_ratio", "< 0.5"),
    (surface, ("mesh", "curvature_segments"), 8, "E-KEY-UNKNOWN", "mesh.", "element_size"),
    (surface, (*LOADED, "gauge_pressure"), {"y0": "1 MPa"}, "E-CONTRACT", "gauge_pressure.y0", "opens into 'y0'"),
    (surface, (*LOADED, "traction"), {"y0": ["0 Pa", "1 MPa", "0 Pa"]}, "E-CONTRACT", "traction.y0", "opens into 'y0'"),
    (through, (*CRACK, "length"), "1 m", "E-DOMAIN", "crack.length", "in two"),
    (through, (*CRACK, "mouth_face"), "z1", "E-CONTRACT", "crack.mouth_face", "parallel"),
    (through, (*CRACK, "mouth_position"), ["0.1 m", "0 m", "0 m"], "E-DOMAIN", "crack.mouth_position",
     "must lie on x0"),
]


@pytest.mark.parametrize("make, where, value, code, path, words", REFUSED)
def test_refused_documents(make, where, value, code, path, words):
    with pytest.raises(DocumentError) as caught:
        _changed(make(), *where, value=value).validate()
    assert caught.value.code == code and path in caught.value.path and words in str(caught.value)


@pytest.mark.parametrize("doc, code, path, words", [
    (lambda: surface(h=0.3), "E-DOMAIN", "mesh.element_size", "too coarse"),
    (lambda: surface(traction={"z1": (0, 0, 1.0)}), "E-CONTRACT", "supports", "free to move"),
    (lambda: surface(traction={**PULL, "y1": (0, 0, 1.0), "x1": (0, 0, -1.6)}), "E-CONTRACT", "supports", "turn"),
])
def test_refused_before_the_solve(doc, code, path, words):
    with pytest.raises(DocumentError) as caught:
        run(doc(), verbose=False)
    assert caught.value.code == code and path in caught.value.path and words in str(caught.value)


def test_the_suggested_size_is_accepted():
    with pytest.raises(DocumentError) as caught:
        run(surface(h=0.3), verbose=False)
    size = float(str(caught.value).split("at most ")[1].split(" m")[0])
    doc = surface(h=size)
    doc.validate()
    mesh, front = c3.build_mesh(doc)
    assert crack_mesh3d.first_layer(mesh.linear_mesh, front) < c3.tubes(doc)[:, 0].min()


# ---- C8 and the files ------------------------------------------------------------------------------------------------

def test_the_tubes_agree_and_a_disagreement_is_told(plate, monkeypatch):
    k = np.array([k_of(plate, row) for row in (0, 1)])
    assert np.nanmax(np.abs(k[0] - k[1])) <= c3.TUBE_AGREEMENT * np.nanmax(np.abs(k))
    assert not any("integration tubes" in w for w in plate.warnings)
    monkeypatch.setattr(c3, "TUBE_AGREEMENT", 1e-9)
    assert any("integration tubes" in w for w in plate._tube_warnings())


@pytest.mark.parametrize("radii", [None, [(0.6641e-3, 1.328e-3)]])
def test_one_tube_is_compared_with_a_second(radii):
    """A coarse mesh at the end of a flat ellipse, whose elements reach the centre of curvature: K_II, zero by symmetry, is
    2 MPa m^(1/2) there with the given tube, which is told. The run's own tubes keep clear of it (since 2026-12-24)."""
    crack = dict(shape="elliptical", normal="z", position=(0, 0, 0), semi_axes={"x": 4e-3, "y": 2.5e-3},
                 **({} if radii is None else {"integration_annulus_radii": radii}))
    result = run(document(crack, ((0, 0, -8e-3), (8e-3,) * 3), 0.459e-3, {"x0": "roller", "y0": "roller"}, PULL,
                          load=1e8), verbose=False)
    k = k_of(result)
    if radii is None:
        assert np.abs(k[1]).max() < 0.01 * k[0].min() and not any("integration tube" in w for w in result.warnings)
        assert len(result.front.integration_annulus_radii) == 2
        return
    assert np.abs(k[1]).max() > 0.2 * k[0].min() and any("centre of curvature" in w for w in result.warnings)
    told, = [w for w in result.warnings if "integration tube" in w]
    assert float(told.split("differs by ")[1].split(" %")[0]) > 10 and "refine" in told
    assert len(result.front.integration_annulus_radii) == 1 == len(
        result.front.opening_stress_intensity_factor)
    assert "the given one" in told
    assert [(d.code, d.path) for d in result.doc.diagnostics.warnings] == 2 * [("W-CRACK-TUBES", "physics.crack.crack")]


def test_a_tube_that_cannot_be_compared_is_told(plate):
    alone = copy.copy(plate)
    alone.front, alone.second_tube = copy.copy(plate.front), None
    for name in K:
        object.__setattr__(alone.front, name, getattr(plate.front, name)[:1])
    assert any("could not be compared" in w for w in alone._tube_warnings())
    alone.second_tube = k_of(plate)
    assert not any("integration" in w for w in alone._tube_warnings())


def test_more_unknowns_than_the_iteration_solves_are_refused(monkeypatch):
    monkeypatch.setattr(c3, "MAXIMUM_UNKNOWNS", 1000)
    monkeypatch.setattr(c3, "_solve", lambda *_a: pytest.fail("solved"))
    with pytest.raises(DocumentError) as caught:
        run(through(h=0.1), verbose=False)
    assert caught.value.code == "E-MESH-COUNT" and "the limit is 1,000" in str(caught.value)


def test_a_pressure_pushes_on_the_box():
    pushed = c3.loads_by_side({"gauge_pressure": {side: 2.0 for side in c3.SIDES}})
    assert {side: t.tolist() for side, t in pushed.items()} == {
        "x0": [2, 0, 0], "x1": [-2, 0, 0], "y0": [0, 2, 0], "y1": [0, -2, 0], "z0": [0, 0, 2], "z1": [0, 0, -2]}


def test_a_loaded_end_is_marked_and_told():
    doc = through(h=0.1, a=0.5)
    doc = _changed(_changed(doc, "physics", "crack", "supports", value={"y1": "roller"}), "physics", "crack",
                   "gauge_pressure", value={"y0": "1 MPa"})
    result = run(doc, verbose=False)
    ends = {e["condition"] for e in result.summary()["front_ends"]}
    assert ends == {"loaded_face", "symmetry_plane"} and any("loaded face" in w for w in result.warnings)
    assert [d.code for d in result.doc.diagnostics.warnings] == ["W-CRACK-END"]
    assert np.isnan(k_of(result)[0]).sum() == 1


def test_the_saved_files_hold_the_front(plate, tmp_path):
    plate.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz") as f:
        for name in (*K, "j_integral"):
            assert np.array_equal(f[name], getattr(plate.front, name), equal_nan=True)
        assert np.array_equal(f["front_position"], plate.front.position)
        assert f["front_end_condition"].tolist() == plate.front_end_condition.tolist()
        assert np.isfinite(f["displacement"]).all()
        assert np.array_equal(f["node_coordinates"][f["front_node_ids"]], f["front_position"])
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["front_end_conditions"]["2"] == "free_surface" and summary["physics_type"] == c3.TYPE


# ---- faces that overlap -------------------------------------------------------------------------------------------------
BEHIND = {"z1": (0, 0, 1.0), "x1": (-0.24, 0, 0)}


def overlapping(traction, turn=(0, 1, 2)):
    """A crack across a strip fixed at its foot, coarse; ``turn`` names the axes that x, y and z become."""
    axis = lambda side: "xyz"[turn["xyz".index(side[0])]] + side[1:]
    vector = lambda v: tuple(float(v[turn.index(i)]) for i in range(3))
    box = ((0, 0, -1.5), (1, 0.3, 1.5))
    return document(dict(shape="through", normal=axis("z"), mouth_face=axis("x0"), mouth_position=(0, 0, 0), length=0.5),
                    tuple(vector(end) for end in box), 0.1, {axis("z0"): "fixed"},
                    {axis(side): vector(t) for side, t in traction.items()})


def overlaps(doc):
    result = run(doc, verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-CRACK-FACES-OVERLAP"]


@pytest.mark.parametrize("turn", [(0, 1, 2), (2, 0, 1)])
def test_faces_that_overlap_only_behind_the_front_are_told(turn):
    """The front is open, so K_I does not show it (silent until 2026-12-24)."""
    result, told = overlaps(overlapping(BEHIND, turn))
    assert np.nanmin(result.front.opening_stress_intensity_factor[0]) > 0 and not result.front.faces_overlap.any()
    assert len(told) == 1 and "although K_I is not negative" in told[0].message
    assert result.summary()["crack_faces_overlap"] is True and any("W-CRACK-FACES-OVERLAP" in line for line in result.log)


def test_a_negative_opening_at_the_front_is_the_same_diagnostic_and_an_open_crack_has_none(plate):
    result, told = overlaps(overlapping({"z1": (0, 0, -1.0)}))
    assert len(told) == 1 and "K_I < 0 at" in told[0].message
    assert told[0].path == "physics.crack.crack" and result.summary()["crack_faces_overlap"] is True
    result, told = overlaps(overlapping({"z1": (0, 0, 1.0)}))
    assert not told and result.summary()["crack_faces_overlap"] is False
    assert plate.coded == []


@pytest.mark.parametrize("least, told", [(-0.019, False), (-0.021, True)])
def test_the_overlap_behind_the_front_is_told_from_two_percent_on(plate, least, told):
    mesh = plate.mesh.linear_mesh
    upper = np.setdiff1d(mesh.tagged_faces["crack_upper"], mesh.tagged_faces["crack_lower"])
    moved = np.zeros((plate.mesh.num_nodes, 3))
    moved[upper[:2]] = [[0.0, 0.8, 0.6], [0.0, 0.0, least]]                      # the faces are 1 apart at the first vertex
    assert (c3.overlap_behind_the_front(plate.mesh, moved) is not None) == told


# ---- flat ellipses: tubes that reach the front's centre of curvature ----------------------------------------------------
@pytest.fixture(scope="module")
def flat():
    """Half of an ellipse 1 by 0.65 in shear along its long axis and a pull, coarse."""
    crack = dict(shape="elliptical", normal="z", position=(0, 0, 0), semi_axes={"x": 1.0, "y": 0.65})
    doc = document(crack, ((-1.4, 0, -1.2), (1.4, 1.2, 1.2)), 0.12, {"y0": "roller"},
                   {"z0": (-1, 0, -0.5), "z1": (1, 0, 0.5), "x0": (0, 0, -1), "x1": (0, 0, 1)})
    return run(doc, verbose=False)


def test_k_at_the_ends_of_a_flat_ellipse_in_shear(flat):
    """With the tubes first tried K_II is 9 % off here, and 50 to 150 % in other cracks, while J is right."""
    from galerkin.fracture3d import CrackCurvatureWarning
    front = flat.front
    end = int(np.argmax(front.position[:, 0]))
    k = k_of(flat)[:, end]
    left = front.j_integral[0, end] * 2e11 / (1 - 0.3 ** 2) - k[0] ** 2
    assert abs(k[2]) < 0.01 * abs(k[1]) and abs(k[1]) == pytest.approx(np.sqrt(left), rel=0.05)
    first = c3.solver_arguments(flat.doc, flat.mesh)[1]
    assert front.integration_annulus_radii[0, 1] < 0.95 * first["integration_annulus_radii"][0][1]
    assert not any("integration tubes" in w for w in flat.warnings)
    with pytest.warns(CrackCurvatureWarning, match="centre of curvature"):
        wrong = crack_front_integrals(flat.solid, flat.mesh, **first)
    assert abs(wrong.sliding_stress_intensity_factor[0, end] / k[1] - 1) > 0.08
    assert wrong.j_integral[0, end] == pytest.approx(front.j_integral[0, end], rel=0.01)
