# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.plate2d`` and ``mechanics.shell3d``: plates and shells on a rectangle document.

The types connect a document to ``galerkin.mindlin_plate``, ``galerkin.laminated_plate`` and ``galerkin.shell``,
whose physics their own tests check. Checks registered before the implementation (2026-12-22, amended the same day
before any result):

- I1: each of the four engine paths (Mindlin plate, laminated plate, shell, laminated shell) on its example: SHA-256
  of every result array equal to the engine called here with arguments built here (its own mesh, surface map, plies,
  supports and loads).
- V1: the Scordelis-Lo roof as a document at 32 x 32 against 0.3024 (T. Belytschko et al., Comput. Methods Appl.
  Mech. Engrg. 51 (1985) 221-258) within 2e-2, and bit-identical to solve_shell on the same arc-length map. The
  engine test's angle-parameter roof is compared and reported, not asserted.
- V2: [45/-45] clamped and held in plane, 1 Pa, 64 x 64, against the stored values of an independent scikit-fem
  model (the engine's test): w within 5e-3, u within 1e-2 of the largest stored value.
- V3: the summary's A, B, D of [0/90] graphite/epoxy against D. Roylance's printed values (half a unit of the last
  printed digit).
- I2: each document written all in m and all in mm (geometry, thicknesses, radius) within 1e-10. R: the refusals. S: explain, fix and the saved files.
"""
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import galerkin.laminated_plate
import galerkin.mindlin_plate
import galerkin.shell
from galerkin import rectangle_mesh
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, solve_laminated_plate
from galerkin.mesh import parametric_shell_mesh
from galerkin.mindlin_plate import solve_mindlin_plate
from galerkin.shell import solve_laminated_shell, solve_shell
from simcase import Document, DocumentError, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SIDES = ("left", "right", "bottom", "top")
NAMES = ("plate_mindlin_square", "plate_angle_ply_clamped", "shell_scordelis_lo_roof", "shell_cross_ply_panel")


def _load(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def results():
    return {name: run(Document.from_dict(_load(name)), verbose=False) for name in NAMES}


def _digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def _sha(arrays):
    h = hashlib.sha256()
    for key in sorted(arrays):
        a = np.ascontiguousarray(np.asarray(arrays[key]))
        h.update(key.encode())
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _solved(s):
    """Every array of a galerkin plate or shell result, by field name."""
    return {k: getattr(s, k) for k in ("deflection", "rotation", "displacement", "edges", "frame", "curvature",
                                       "strain", "membrane_force_per_width", "moment_per_width",
                                       "shear_force_per_width", "transverse_shear_strain", "applied_force",
                                       "reaction_force", "strain_energy") if hasattr(s, k)}


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


M1 = dict(youngs_modulus=(25e6, 1e6), poisson_ratio=0.25, shear_modulus=(0.5e6, 0.5e6, 0.2e6),
          linear_expansion_coefficient=(1e-6, 3e-6))
CFRP = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9))
CLAMPED = {s: "clamped" for s in SIDES}


def cylinder(radius):
    """The registered cylinder map, written here: (u, v) -> (u, R sin(v/R), R cos(v/R))."""
    return lambda q: np.stack([q[:, 0], radius * np.sin(q[:, 1] / radius), radius * np.cos(q[:, 1] / radius)], 1)


def direct(name):
    """The engine call for an example, with arguments built here."""
    if name == "plate_mindlin_square":
        return solve_mindlin_plate(rectangle_mesh(1.0, 1.0, 32, 32), youngs_modulus=200e9, poisson_ratio=0.3,
                                   thickness=0.01, gauge_pressure=1e4, supports=CLAMPED)
    if name == "plate_angle_ply_clamped":
        layers = [OrthotropicPly(thickness=0.05, rotation=np.deg2rad(a), **M1) for a in (45, -45)]
        return solve_laminated_plate(rectangle_mesh(1.0, 1.0, 64, 64), layers=layers, gauge_pressure=1.0,
                                     supports=CLAMPED, membrane_supports={s: "fixed" for s in SIDES})
    if name == "shell_scordelis_lo_roof":
        mesh = parametric_shell_mesh(cylinder(25.0), u_range=(0.0, 25.0), v_range=(0.0, 17.453292519943), nx=32,
                                     ny=32)
        return solve_shell(mesh, youngs_modulus=4.32e8, poisson_ratio=0.0, thickness=0.25, traction=(0.0, 0.0, -90.0),
                           held={"left": ("uy", "uz"), "right": ("ux", "ry", "rz"), "bottom": ("uy", "rx", "rz")})
    mesh = parametric_shell_mesh(cylinder(0.1), u_range=(0.0, 0.2), v_range=(-0.05, 0.05), nx=16, ny=16)
    layers = [OrthotropicPly(thickness=0.25e-3, rotation=np.deg2rad(a), **CFRP) for a in (0, 90)]
    return solve_laminated_shell(mesh, layers=layers, material_axis=(1.0, 0.5, 0.0), gauge_pressure=2e4,
                                 held={s: "clamped" for s in SIDES})


# ----------------------------------------------------------------------------- I1, V1, V2, V3

@pytest.mark.parametrize("name", NAMES)
def test_i1_each_example_equals_the_direct_engine_call(results, name):
    assert _sha(_solved(results[name].solved)) == _sha(_solved(direct(name)))


def roof_midpoint(mesh, radius=25.0, length=25.0, half_angle=np.deg2rad(40.0)):
    target = np.array([length, radius * np.sin(half_angle), radius * np.cos(half_angle)])
    return int(np.argmin(np.linalg.norm(np.asarray(mesh.nodes) - target, axis=1)))


def test_v1_the_scordelis_lo_roof_against_the_published_value(results):
    r = results["shell_scordelis_lo_roof"]
    w = -r.solved.displacement[roof_midpoint(r.mesh), 2]
    assert abs(w - 0.3024) <= 2e-2 * 0.3024
    # reported, not asserted (amendment 1): the engine test's roof with the angle as parameter
    angle = parametric_shell_mesh(lambda p: np.stack([p[:, 0], 25.0 * np.sin(p[:, 1]), 25.0 * np.cos(p[:, 1])], 1),
                                  u_range=(0.0, 25.0), v_range=(0.0, np.deg2rad(40.0)), nx=32, ny=32)
    by_angle = solve_shell(angle, youngs_modulus=4.32e8, poisson_ratio=0.0, thickness=0.25,
                           traction=(0.0, 0.0, -90.0),
                           held={"left": ("uy", "uz"), "right": ("ux", "ry", "rz"), "bottom": ("uy", "rx", "rz")})
    print(f"V1 report: w = {w!r}; largest vertex difference to the angle map "
          f"{np.max(np.abs(np.asarray(angle.nodes) - np.asarray(r.mesh.nodes))):.3e} m; midpoint w difference "
          f"{abs(w + by_angle.displacement[roof_midpoint(angle), 2]):.3e} m")


# scikit-fem stored values (tests/galerkin/test_laminated_plate_skfem_values.py): w at a 3 x 3 grid, u at two points
POINTS_W = [(x, y) for y in (0.25, 0.5, 0.75) for x in (0.25, 0.5, 0.75)]
POINTS_U = [(0.25, 0.5), (0.5, 0.25)]
S2_W = [-3.251399035420667e-06, -4.73749003711541e-06, -3.2513990354187103e-06, -4.737490037118116e-06,
        -6.983649211471816e-06, -4.73749003711463e-06, -3.2513990354259283e-06, -4.737490037118979e-06,
        -3.2513990354225876e-06]
S2_U = [[3.0266604787764287e-18, 2.8136691270584347e-07], [2.8136691270236057e-07, -1.5051069611919537e-18]]


def test_v2_the_angle_ply_plate_against_the_independent_stored_values():
    """The stored model has 5/6 of the summed shear stiffness."""
    document = _load("plate_angle_ply_clamped")
    document["physics"]["plate"]["shear_correction_factor"] = 5 / 6
    r = run(Document.from_dict(document), verbose=False)
    nodes = np.asarray(r.mesh.nodes)
    iw = [int(np.argmin(np.hypot(*(nodes - p).T))) for p in POINTS_W]
    iu = [int(np.argmin(np.hypot(*(nodes - p).T))) for p in POINTS_U]
    w, u = np.array(S2_W), np.array(S2_U)
    assert np.max(np.abs(r.solved.deflection[iw] - w)) <= 5e-3 * np.max(np.abs(w))
    assert np.max(np.abs(r.solved.displacement[iu] - u)) <= 1e-2 * np.max(np.abs(u))


def graphite(n=4):
    d = _load("plate_angle_ply_clamped")
    d["mesh"]["subdivision_count"] = [n, n]
    d["materials"] = {"ge": {"orthotropic": {"youngs_modulus": ["230 GPa", "6.6 GPa"], "poisson_ratio": 0.25,
                                             "shear_modulus": ["4.8 GPa", "4.8 GPa", "4.8 GPa"]}}}
    d["physics"]["plate"]["layers"] = [{"material": "ge", "thickness": "0.5 m", "rotation": "0 deg"},
                                       {"material": "ge", "thickness": "0.5 m", "rotation": "90 deg"}]
    return d


def test_v3_the_summarys_laminate_stiffness_against_roylance():
    lam = run(Document.from_dict(graphite()), verbose=False).summary()["laminate"]
    a, b, d = (np.array(lam[k]) for k in ("extensional_stiffness", "coupling_stiffness", "bending_stiffness"))
    printed = [(a[0, 0], 0.1185e12), (a[1, 1], 0.1185e12), (a[0, 1], 0.1653e10), (a[2, 2], 0.4800e10),
               (b[0, 0], -0.2798e11), (b[1, 1], 0.2798e11), (d[0, 0], 0.9876e10), (d[1, 1], 0.9876e10),
               (d[0, 1], 0.1377e9), (d[2, 2], 0.4000e9)]
    for ours, value in printed:
        assert abs(ours - value) <= 0.5e-4 * 10.0 ** np.ceil(np.log10(abs(value))), (ours, value)


# ----------------------------------------------------------------------------- I2

METRES_PER = {"m": 1.0, "mm": 1e-3}


def _length_in(text, unit):
    value, written = text.split()
    return f"{float(value) * METRES_PER[written] / METRES_PER[unit]!r} {unit}"


def _section_lengths(data):
    """Yield (holder, key) for every authored length outside the geometry block."""
    for p in data["physics"].values():
        if "thickness" in p:
            yield p, "thickness"
        for layer in p.get("layers") or []:
            yield layer, "thickness"
        if "radius" in p.get("surface", {}):
            yield p["surface"], "radius"


def with_lengths(data, unit):
    """The same document with the geometry, thicknesses, ply thicknesses and radius all in ``unit``."""
    data = copy.deepcopy(data)
    g = data["geometry"]
    assert g["length_unit"] == "m"
    g["length_unit"] = unit
    g["domain"] = {k: v / METRES_PER[unit] for k, v in g["domain"].items()}
    for holder, key in _section_lengths(data):
        holder[key] = _length_in(holder[key], unit)
    return data


@pytest.mark.parametrize("name", ["plate_mindlin_square", "shell_cross_ply_panel"])
def test_i2_the_same_documents_in_mm_give_the_same_fields(name):
    metres, millimetres = with_lengths(_load(name), "m"), with_lengths(_load(name), "mm")
    # Every length really changes unit between the two documents, thicknesses and radius included.
    lengths = [(a[k], b[k]) for (a, k), (b, _) in zip(_section_lengths(metres), _section_lengths(millimetres))]
    assert lengths and all(m.endswith(" m") and mm.endswith(" mm") for m, mm in lengths), lengths
    a = run(Document.from_dict(millimetres), verbose=False).arrays()
    b = run(Document.from_dict(metres), verbose=False).arrays()
    for key in ("deflection", "rotation", "displacement", "moment_per_width"):
        if key in b:
            x, y = np.asarray(a[key]), np.asarray(b[key])
            assert np.max(np.abs(x - y)) <= 1e-10 * np.max(np.abs(y)), key


# ----------------------------------------------------------------------------- R

P, S = "physics.plate", "physics.roof"


def plate(**changes):
    d = _load("plate_mindlin_square")
    d["physics"]["plate"].update(changes)
    return d


def roof(**changes):
    d = _load("shell_scordelis_lo_roof")
    d["physics"]["roof"].update(changes)
    return d


def laminate(**changes):
    d = _load("plate_angle_ply_clamped")
    d["mesh"]["subdivision_count"] = [4, 4]
    d["physics"]["plate"].update(changes)
    return d


def _without(d, path, key):
    node = d
    for part in path:
        node = node[part]
    node.pop(key)
    return d


REFUSALS = [
    (lambda: plate(thickness="0 m"), "E-DOMAIN", f"{P}.thickness"),
    (lambda: _without(plate(), ("physics", "plate"), "thickness"), "E-KEY-MISSING", f"{P}.thickness"),
    (lambda: plate(layers=[]), "E-DOMAIN", f"{P}.layers"),
    (lambda: laminate(thickness="1 m"), "E-CONTRACT", f"{P}.thickness"),
    (lambda: plate(supports={"front": "clamped"}), "E-SELECTION-UNKNOWN", f"{P}.supports.front"),
    (lambda: plate(supports={"left": "hinged"}), "E-VALUE-FORM", f"{P}.supports.left"),
    (lambda: plate(membrane_supports={"left": "fixed"}), "E-CONTRACT", f"{P}.membrane_supports"),
    (lambda: plate(temperature_change="10 K"), "E-CONTRACT", f"{P}.temperature_change"),
    (lambda: plate(traction=["0 Pa", "0 Pa", "1 Pa"]), "E-CONTRACT", f"{P}.traction"),
    (lambda: plate(element_order=2), "E-CONTRACT", f"{P}.element_order"),
    (lambda: plate(point_forces=[{"position": ["0.5 m", "0.5 m", "0 m"], "force": "1 N"}]), "E-CONTRACT",
     f"{P}.point_forces[0].position"),
    (lambda: plate(shear_correction_factor=0), "E-DOMAIN", f"{P}.shear_correction_factor"),
    (lambda: laminate(layers=[{"material": "nothing", "thickness": "1 m"}]), "E-MATERIAL-UNKNOWN",
     f"{P}.layers[0].material"),
    (lambda: {**laminate(), "materials": {"m1": {"orthotropic": {"youngs_modulus": ["25 MPa"], "poisson_ratio": 0.25,
                                                                 "shear_modulus": ["1 MPa", "1 MPa", "1 MPa"]}}}},
     "E-CONTRACT", "materials.m1.orthotropic.youngs_modulus"),
    (lambda: {**laminate(), "materials": {"m1": {"orthotropic": {"youngs_modulus": ["1 MPa", "25 MPa"],
                                                                 "poisson_ratio": 0.45,
                                                                 "shear_modulus": ["1 MPa", "1 MPa", "1 MPa"]}}}},
     "E-DOMAIN", "materials.m1"),
    (lambda: {**laminate(), "materials": {"m1": {"poisson_ratio": 0.3}}}, "E-PROPERTY-MISSING",
     "materials.m1.youngs_modulus"),
    (lambda: {**laminate(), "materials": {"m1": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3,
                                                 "orthotropic": M1_DOC}}}, "E-CONTRACT", "materials.m1.youngs_modulus"),
    (lambda: {**laminate(temperature_change="-100 K"), "materials": {"m1": {"orthotropic": M1_DOC}}},
     "E-PROPERTY-MISSING", "materials.m1.orthotropic.linear_expansion_coefficient"),
    (lambda: {**laminate(temperature_gradient="100 K/m"), "materials": {"m1": {"youngs_modulus": "1 GPa",
                                                                               "poisson_ratio": 0.3}}},
     "E-PROPERTY-MISSING", "materials.m1.linear_expansion_coefficient"),
    (lambda: {**plate(), "materials": {"x": {"youngs_modulus": "1 GPa"}}}, "E-CONTRACT", "materials"),
    (lambda: {**plate(), "mesh": {"subdivision_count": [4, 4, 4]}}, "E-DOMAIN", "mesh.subdivision_count"),
    (lambda: {**plate(), "mesh": {}}, "E-KEY-MISSING", "mesh.subdivision_count"),
    (lambda: roof(surface={"type": "cylinder"}), "E-KEY-MISSING", f"{S}.surface.radius"),
    (lambda: roof(surface={"type": "cylinder", "radius": "5 m"}), "E-DOMAIN", f"{S}.surface.radius"),
    (lambda: roof(surface={"type": "plane", "radius": "5 m"}), "E-KEY-UNKNOWN", f"{S}.surface.radius"),
    (lambda: roof(surface={"type": "cone", "radius": "5 m"}), "E-VALUE-FORM", f"{S}.surface.type"),
    (lambda: roof(held={"left": ["ux", "ux"]}), "E-CONTRACT", f"{S}.held.left"),
    (lambda: roof(held={"left": ["clamped", "ux"]}), "E-CONTRACT", f"{S}.held.left"),
    (lambda: roof(held={"left": ["uw"]}), "E-VALUE-FORM", f"{S}.held.left[0]"),
    (lambda: roof(held={"front": ["ux"]}), "E-SELECTION-UNKNOWN", f"{S}.held.front"),
    (lambda: roof(held={"left": {}}), "E-CONTRACT", f"{S}.held.left"),
    (lambda: roof(held={"left": {"uw": "1 mm"}}), "E-KEY-UNKNOWN", f"{S}.held.left.uw"),
    (lambda: roof(held={"left": {"ux": "1 deg"}}), "E-UNIT-DIMENSION", f"{S}.held.left.ux"),
    (lambda: roof(held={"left": {"ry": "1 mm"}}), "E-UNIT-DIMENSION", f"{S}.held.left.ry"),
    (lambda: roof(held={"left": {"ux": 0.001}}), "E-UNIT-MISSING", f"{S}.held.left.ux"),
    (lambda: roof(held={"left": ["clamped"], "top": {"ry": "1 deg"}}), "E-CONTRACT", f"{S}.held.top.ry"),
    (lambda: roof(held={"left": {"ux": "1 mm"}, "bottom": ["ux"]}), "E-CONTRACT", f"{S}.held.left.ux"),
    (lambda: roof(material_axis=[1, 0, 0]), "E-CONTRACT", f"{S}.material_axis"),
    (lambda: roof(supports={"left": "clamped"}), "E-CONTRACT", f"{S}.supports"),
    (lambda: roof(traction=["0 Pa", "-90 Pa"]), "E-CONTRACT", f"{S}.traction"),
    (lambda: roof(point_forces=[{"position": ["0 m", "0 m"], "force": ["0 N", "0 N", "1 N"]}]), "E-CONTRACT",
     f"{S}.point_forces[0].position"),
]
M1_DOC = {"youngs_modulus": ["25 MPa", "1 MPa"], "poisson_ratio": 0.25, "shear_modulus": ["1 MPa", "1 MPa", "1 MPa"]}


@pytest.mark.parametrize("make,code,path", REFUSALS, ids=[str(i) for i in range(len(REFUSALS))])
def test_r_refusals_before_any_solve(make, code, path, monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    for module, name in ((galerkin.mindlin_plate, "solve_mindlin_plate"),
                         (galerkin.laminated_plate, "solve_laminated_plate"),
                         (galerkin.shell, "solve_shell"), (galerkin.shell, "solve_laminated_shell")):
        monkeypatch.setattr(module, name, boom)
    err = _refusal(lambda: run(Document.from_dict(make()), verbose=False))
    assert (err.code, err.path) == (code, path), str(err)


# ----------------------------------------------------------------------------- the seam of a closed surface

METRES_PER_RADIUS = {"m": 1.0, "mm": 1e-3, "um": 1e-6, "nm": 1e-9}


def tube(radius, unit, ymax, *, surface="cylinder", ymin=None, **domain):
    """A clamped tube under a sideways traction, its arc from -ymax to ymax written in ``unit``."""
    wall = f"{float(radius.split()[0]) / 50!r} {radius.split()[1]}"
    return {"openphysics": "0.3", "name": "tube", "materials": {}, "mesh": {"subdivision_count": [4, 12]},
            "geometry": {"length_unit": unit, "depth": None,
                         "domain": {"xmin": 0, "xmax": 2, "ymin": -ymax if ymin is None else ymin, "ymax": ymax,
                                    **domain}},
            "physics": {"tube": {"type": "mechanics.shell3d", "surface": {"type": surface, "radius": radius},
                                 "youngs_modulus": "70 GPa", "poisson_ratio": 0.3, "thickness": wall,
                                 "traction": ["0 Pa", "0 Pa", "-1 kPa"], "held": {"left": ["clamped"]}}}}


@pytest.mark.parametrize("radius,unit,ymax", [("1 m", "m", 3.14159265359), ("1 m", "m", 3.141592653589793),
                                              ("1 mm", "mm", 3.141592654), ("1 um", "um", 3.141593),
                                              ("1 nm", "nm", 3.142)])
def test_seam_a_circumference_written_to_the_picometre_is_joined(radius, unit, ymax):
    """pi R is no whole number of picometres, whatever the unit: the ends are joined all the same."""
    done = run(Document.from_dict(tube(radius, unit, ymax)), verbose=False)
    assert len(done.mesh.nodes) == 5 * 12 and done.summary()["mesh"]["closed"] is True
    scale = METRES_PER_RADIUS[unit]
    reference = galerkin.mesh.parametric_shell_mesh(
        lambda q: np.stack([q[:, 0], np.sin(q[:, 1]), np.cos(q[:, 1])], 1), u_range=(0.0, 2.0),
        v_range=(-np.pi, np.pi), nx=4, ny=12)
    direct = galerkin.shell.solve_shell(reference, youngs_modulus=70e9, poisson_ratio=0.3, thickness=0.02,
                                        traction=(0.0, 0.0, -1000.0), held={"left": "clamped"})
    difference = np.abs(done.solved.displacement / scale - direct.displacement).max()
    assert difference <= 1e-9 * np.abs(direct.displacement).max()


@pytest.mark.parametrize("surface,domain", [("cylinder", {}), ("sphere", {"xmin": 1, "xmax": 3})])
@pytest.mark.parametrize("unit,ymax,written", [("m", 3.14159265, "3.14159265359"), ("m", 3.141, "3.14159265359"),
                                               ("mm", 3141.59, "3141.59265359")])
def test_seam_an_almost_closed_surface_is_refused_with_the_number_that_closes_it(surface, domain, unit, ymax, written):
    factor = {"m": 1, "mm": 1000}[unit]
    domain = {"xmax": 2 * factor, **{k: v * factor for k, v in domain.items()}}
    err = _refusal(lambda: Document.from_dict(tube("1 m", unit, ymax, surface=surface, **domain)).validate())
    assert (err.code, err.path) == ("E-DOMAIN", "geometry.domain.ymax")
    assert "almost closed" in str(err) and f'"ymin": -{written}, "ymax": {written}' in str(err)
    Document.from_dict(tube("1 m", unit, float(written), surface=surface, **domain)).validate()   # as told


def test_seam_a_real_slit_and_an_open_panel_stay_open():
    for ymin, ymax in ((-3.13, 3.13), (0, 3.14159265359), (0.0, 3.0)):
        done = run(Document.from_dict(tube("1 m", "m", ymax, ymin=ymin)), verbose=False)
        assert len(done.mesh.nodes) == 5 * 13 and "closed" not in done.summary()["mesh"]


@pytest.mark.parametrize("surface,domain", [("cylinder", {}), ("sphere", {"xmin": 1})])
def test_closed_takes_rounded_ends_as_the_full_circumference(surface, domain):
    """K1, K2: 3.14, 3.1416, 3.142 and the circumference to the picometre are one closed shell, the engine's."""
    def solve(ymax, closed, ymin=None):
        data = tube("1 m", "m", ymax, surface=surface, ymin=ymin, **domain)
        if closed is not None:
            data["physics"]["tube"]["surface"]["closed"] = closed
        return run(Document.from_dict(data), verbose=False)
    exact = solve(3.14159265359, None)
    shape = ((lambda q: np.stack([q[:, 0], np.sin(q[:, 1]), np.cos(q[:, 1])], 1)) if surface == "cylinder" else
             (lambda q: np.stack([np.sin(q[:, 0]) * np.cos(q[:, 1]), np.sin(q[:, 0]) * np.sin(q[:, 1]),
                                  np.cos(q[:, 0])], 1)))
    mesh = galerkin.mesh.parametric_shell_mesh(shape, u_range=(domain.get("xmin", 0.0), 2.0), v_range=(-np.pi, np.pi),
                                               nx=4, ny=12)
    engine = galerkin.shell.solve_shell(mesh, youngs_modulus=70e9, poisson_ratio=0.3, thickness=0.02,
                                        traction=(0.0, 0.0, -1000.0), held={"left": "clamped"})
    assert _digest(exact.solved.displacement) == _digest(engine.displacement)
    for ymax, ymin in ((3.14, None), (3.1416, None), (3.142, -3.14), (3.14159265359, None)):
        done = solve(ymax, True, ymin)
        assert done.summary()["mesh"]["closed"] is True and done.summary()["surface"]["closed"] is True
        for key, value in exact.arrays().items():
            assert _digest(done.arrays()[key]) == _digest(value), (ymax, key)


@pytest.mark.parametrize("radius,unit,ymax,extent", [("1 nm", "nm", 3.14, 2), ("1 mm", "mm", 3.14, 2),
                                                     ("1 km", "m", 3140, 2000)])
def test_closed_at_any_size(radius, unit, ymax, extent):
    """K3."""
    data = tube(radius, unit, ymax, xmax=extent)
    data["physics"]["tube"]["surface"]["closed"] = True
    one = run(Document.from_dict(tube("1 m", "m", 3.14159265359)), verbose=False).solved.displacement
    metres = {"1 nm": 1e-9, "1 mm": 1e-3, "1 km": 1e3}[radius]
    done = run(Document.from_dict(data), verbose=False).solved.displacement / metres
    assert np.abs(done - one).max() <= 1e-9 * np.abs(one).max()


@pytest.mark.parametrize("ymin,ymax,closed,surface,path", [
    (-3.14, 3.1, True, "cylinder", "geometry.domain.ymax"), (-3.18, 3.14, True, "cylinder", "geometry.domain.ymin"),
    (0, 3.14, True, "sphere", "geometry.domain.ymin"), (-3.1415, 3.1415, False, "cylinder", "geometry.domain.ymax"),
    (-1, 1, True, "plane", "physics.tube.surface.closed")])
def test_closed_refusals(ymin, ymax, closed, surface, path):
    """K5: ends too far from pi R, one closed end, a seam mistyped with closed false, and a plane."""
    data = tube("1 m", "m", ymax, ymin=ymin, surface=surface)
    data["physics"]["tube"]["surface"]["closed"] = closed
    if surface == "plane":
        del data["physics"]["tube"]["surface"]["radius"]
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-KEY-UNKNOWN" if surface == "plane" else "E-DOMAIN", path)
    if closed is False:                                                                                          # K6
        assert str(err).index('"closed": true') < str(err).index("3.14159265359")
def ball(xmin, xmax, *, radius="1 m", unit="m", half=3.14159265359, held="left"):
    data = tube(radius, unit, half, surface="sphere", xmin=xmin, xmax=xmax)
    data["mesh"]["subdivision_count"] = [8, 12]
    data["physics"]["tube"]["held"] = {held: ["clamped"]}
    return data


@pytest.mark.parametrize("xmin,xmax,key,number", [
    (0.5, 3.1415926535, "xmax", "3.14159265359"), (0.5, 3.14159265, "xmax", "3.14159265359"),
    (0.5, 3.1407, "xmax", "3.14159265359"), (1e-9, 2.5, "xmin", "0"), (0.0009, 2.5, "xmin", "0"),
    (0.5, 3.1416, "xmax", "3.14159265359"), (0.5, 4, "xmax", "3.14159265359"), (-0.001, 2.5, "xmin", "0")])
def test_pole_a_sphere_that_stops_just_short_of_its_pole_is_refused(xmin, xmax, key, number):
    """Post hoc (an independent review of the seam): 3.1415926535 was solved with 730 times the right deflection."""
    err = _refusal(lambda: Document.from_dict(ball(xmin, xmax)).validate())
    assert (err.code, err.path) == ("E-DOMAIN", f"geometry.domain.{key}") and f'"{key}": {number}' in str(err)


def test_pole_the_numbers_told_join_it_and_a_hole_on_purpose_changes_little():
    whole = run(Document.from_dict(ball(0.5, 3.14159265359)), verbose=False)
    hole = run(Document.from_dict(ball(0.5, 3.14)), verbose=False)
    assert len(whole.mesh.nodes) == 8 * 12 + 1 and len(hole.mesh.nodes) == 9 * 12
    assert hole.peak() == pytest.approx(whole.peak(), rel=1e-3)
    top = run(Document.from_dict(ball(0, 2.5, held="right")), verbose=False)
    assert len(top.mesh.nodes) == 8 * 12 + 1


@pytest.mark.parametrize("radius,unit,number", [("1 nm", "nm", 3.142), ("3.5 m", "m", 10.9955742876),
                                                ("10 m", "m", 31.4159265359), ("1 km", "m", 3141.59265359)])
def test_seam_twelve_digits_close_a_tube_and_a_ball_of_any_radius(radius, unit, number):
    """Post hoc (the same review): the circumference rounded to twelve digits may exceed pi R by more than 1 pm."""
    metres = {"1 nm": 1, "3.5 m": 3.5, "10 m": 10, "1 km": 1000}[radius]
    done = run(Document.from_dict(tube(radius, unit, number, xmax=2 * metres)), verbose=False)
    assert done.summary()["mesh"]["closed"] is True and len(done.mesh.nodes) == 5 * 12
    done = run(Document.from_dict(ball(0.5 * metres, number, radius=radius, unit=unit, half=number)), verbose=False)
    assert done.summary()["mesh"]["closed"] is True and len(done.mesh.nodes) == 8 * 12 + 1


def test_seam_a_circumference_rounded_up_is_told_the_number():
    err = _refusal(lambda: Document.from_dict(tube("1 m", "mm", 3141.6, xmax=2000)).validate())
    assert (err.code, err.path) == ("E-DOMAIN", "physics.tube.surface.radius") and "3141.59265359" in str(err)


def test_r_a_laminated_shell_needs_its_material_axis_and_others_refuse_the_ply_record():
    d = _load("shell_cross_ply_panel")
    d["physics"]["panel"].pop("material_axis")
    err = _refusal(lambda: Document.from_dict(d).validate())
    assert (err.code, err.path) == ("E-KEY-MISSING", "physics.panel.material_axis")
    other = json.loads((EXAMPLES / "induction_rod_in_solenoid.json").read_text(encoding="utf-8"))
    other["materials"]["copper"]["orthotropic"] = M1_DOC
    err = _refusal(lambda: Document.from_dict(other).validate())
    assert (err.code, err.path) == ("E-CONTRACT", "materials.copper.orthotropic")


def test_r_a_point_force_off_the_grid_and_an_unsupported_plate_are_refused():
    d = plate(point_forces=[{"position": ["0.51 m", "0.5 m"], "force": "1 N"}])
    err = _refusal(lambda: run(Document.from_dict(d), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", f"{P}.point_forces[0].position") and "vertex" in str(err)
    d = plate(supports={})
    err = _refusal(lambda: run(Document.from_dict(d), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", P) and "solve refused" in str(err)


def test_post_hoc_an_isotropic_ply_equals_the_direct_engine_call():
    """Post hoc (added after error injection E6 found no test reaching an isotropic ply): a one-ply isotropic
    laminate with a temperature change, in mm, against solve_laminated_plate with its own IsotropicPly."""
    d = laminate()
    d["geometry"]["length_unit"] = "mm"
    d["geometry"]["domain"] = {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 1000}
    d["materials"] = {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3,
                                "linear_expansion_coefficient": "12e-6 1/K"}}
    d["physics"]["plate"]["layers"] = [{"material": "steel", "thickness": "10 mm"}]
    d["physics"]["plate"]["temperature_gradient"] = "1000 K/m"
    r = run(Document.from_dict(d), verbose=False)
    ref = solve_laminated_plate(rectangle_mesh(1.0, 1.0, 4, 4),
                                layers=[IsotropicPly(thickness=0.01, youngs_modulus=200e9, poisson_ratio=0.3,
                                                     linear_expansion_coefficient=12e-6)],
                                gauge_pressure=1.0, temperature_gradient=1000.0, supports=CLAMPED,
                                membrane_supports={s: "fixed" for s in SIDES})
    assert _sha(_solved(r.solved)) == _sha(_solved(ref))


def test_point_forces_on_the_grid_reach_the_engine():
    d = plate(point_forces=[{"position": ["0.5 m", "0.5 m"], "force": "100 N"}])
    r = run(Document.from_dict(d), verbose=False)
    mesh = rectangle_mesh(1.0, 1.0, 32, 32)
    k = int(np.argmin(np.hypot(*(np.asarray(mesh.nodes) - (0.5, 0.5)).T)))
    ref = solve_mindlin_plate(mesh, youngs_modulus=200e9, poisson_ratio=0.3, thickness=0.01, gauge_pressure=1e4,
                              force={k: 100.0}, supports=CLAMPED)
    assert _sha(_solved(r.solved)) == _sha(_solved(ref))


# ----------------------------------------------------------------------------- S

def test_s_explain_fix_and_the_saved_files(results, tmp_path, capsys):
    from simcase.cli import main
    d = _load("shell_cross_ply_panel")
    d["physics"]["panel"]["layers"][0]["thickness"] = "0.25mm"
    path = tmp_path / "panel.json"
    path.write_text(json.dumps(d, indent=1), encoding="utf-8")
    assert main(["fix", "--in-place", str(path)]) == 0
    fixed = json.loads(path.read_text(encoding="utf-8"))
    assert fixed["physics"]["panel"]["layers"][0]["thickness"] == "0.25 mm"
    capsys.readouterr()
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    assert rows["physics.panel.layers[1].rotation"]["value"] == pytest.approx(np.pi / 2, rel=1e-15)
    assert rows["physics.panel.surface.radius"]["value"] == 0.1
    assert rows["materials.cfrp.orthotropic.youngs_modulus"]["value"] == [140e9, 10e9]
    assert rows["physics.panel.material_axis"]["value"] == [1.0, 0.5, 0.0]
    assert _sha(_solved(run(Document.from_dict(fixed), verbose=False).solved)) == \
        _sha(_solved(results["shell_cross_ply_panel"].solved))
    for name, layout in (("plate_mindlin_square", "plate2d-p2-tri-v1"), ("shell_cross_ply_panel",
                                                                         "shell3d-p2-facet-v1")):
        res = results[name]
        out = Path(res.save(tmp_path / name))
        summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        assert summary["field_layout"] == layout and summary["strain_energy"]["unit"] == "J"
        with np.load(out / "fields.npz") as z:
            for key, array in res.arrays().items():
                assert np.array_equal(z[key], array), key
    assert "laminate" in results["shell_cross_ply_panel"].summary()
    assert "laminate" not in results["plate_mindlin_square"].summary()


# ----------------------------------------------------------------------------- the supports' total

@pytest.mark.parametrize("name", NAMES)
def test_the_total_reaction_of_a_run_balances_its_loads(results, name):
    r = results[name]
    summary = r.summary()
    applied = np.atleast_1d(np.sum(np.asarray(r.solved.applied_force), axis=0))
    assert np.abs(np.asarray(summary["reaction_force_total"]) + applied).max() <= 1e-9*np.abs(applied).max()
    assert "W-FORCE-BALANCE" not in {d["code"] for d in summary["diagnostics"]}
    if name.startswith("shell"):
        assert np.allclose(np.sum([s["support_force"]["values"] for s in summary["supports"].values()], axis=0),
                           summary["reaction_force_total"], rtol=1e-12, atol=1e-9*r.force_size())
        assert set(summary["supports"]) == set(r.doc.si["physics"][summary["physics_name"]]["held"])


@pytest.mark.parametrize("name", ["plate_mindlin_square", "shell_cross_ply_panel"])
def test_a_run_whose_forces_do_not_balance_warns(name, monkeypatch, capsys):
    import dataclasses
    from simcase import mechanics_shell
    real = mechanics_shell._engine

    def wrong(function):
        def solve(mesh, **kw):
            s = real(function)(mesh, **kw)
            return dataclasses.replace(s, applied_force=s.applied_force*(1+1e-4))
        return solve
    monkeypatch.setattr(mechanics_shell, "_engine", wrong)
    tree = _load(name)
    tree["mesh"]["subdivision_count"] = [8, 8]
    r = run(Document.from_dict(tree))
    (found,) = [d for d in r.summary()["diagnostics"] if d["code"] == "W-FORCE-BALANCE"]
    assert found["message"] in capsys.readouterr().out and found["message"] in "\n".join(r.log)


# ----------------------------------------------------------------------------- values on held sides

def _bent(**held):
    """A flat sheet whose ends turn; ``held`` replaces sides."""
    d = roof(surface={"type": "plane"}, held={
        "left": {"ux": "0 mm", "uz": "0 mm", "rz": "0 rad", "ry": "0.5 deg"}, "right": {"uz": "0 mm", "ry": "-0.5 deg"},
        "bottom": ["uy", "rx"], "top": ["uy", "rx"], **held})
    del d["physics"]["roof"]["traction"]
    d["mesh"]["subdivision_count"] = [8, 6]
    return d


def test_p9_values_on_held_sides_reach_the_engine_and_the_summary(tmp_path):
    r = run(Document.from_dict(_bent()), verbose=False)
    a, p = float(np.deg2rad(0.5)), r.doc.si["physics"]["roof"]
    engine = solve_shell(r.mesh, youngs_modulus=p["youngs_modulus"], poisson_ratio=p["poisson_ratio"],
                         thickness=p["thickness"], held={"bottom": ("uy", "rx"), "top": ("uy", "rx")},
                         prescribed={"left": {"ux": 0.0, "uz": 0.0, "rz": 0.0, "ry": a}, "right": {"uz": 0.0, "ry": -a}})
    assert _sha(_solved(r.solved)) == _sha(_solved(engine))
    radians = run(Document.from_dict(_bent(left={"ux": "0 m", "uz": "0 m", "rz": "0 rad", "ry": f"{a!r} rad"},
                                           right={"uz": "0 m", "ry": f"{-a!r} rad"})), verbose=False)
    assert np.abs(radians.solved.displacement-r.solved.displacement).max() <= 1e-9*np.abs(r.solved.displacement).max()
    r.save(tmp_path/"out")
    saved = json.loads((tmp_path/"out"/"summary.json").read_text())["supports"]
    assert set(saved) == {"left", "right", "bottom", "top"}
    moment = saved["left"]["support_moment"]
    assert moment["values"] == engine.support_moment["left"].tolist() and moment["unit"] == "N m"
    total = np.sum([s["support_force"]["values"] for s in saved.values()], axis=0)
    assert np.abs(total).max() <= 1e-6*abs(engine.support_moment["left"][1])
    assert "left ux = 0 mm, uz = 0 mm, rz = 0 rad, ry = 0.5 deg" in r.doc.summary()


def test_a_reserve_factor_scales_the_values_of_held_sides_and_holds_the_temperature():
    """The factor of a pulled laminate is that of twice the pull, doubled; the temperature's part does not scale."""
    from simcase import examples
    tree = copy.deepcopy(examples.EXAMPLES["shell_laminate_cylinder"])
    (entry,) = tree["physics"].values()
    tree["mesh"]["subdivision_count"] = [8, 8]
    for key in ("gauge_pressure", "traction", "point_forces"):
        entry.pop(key, None)

    def pulled(move):
        entry["held"] = {"left": ["clamped"], "right": {"ux": f"{move} mm"}}
        entry["temperature_change"] = "-50 K"
        return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    one, two = pulled(0.05), pulled(0.1)
    finite = np.isfinite(one.failure.factor) & (one.failure.factor > 0)
    assert finite.any() and np.abs(one.failure.factor[finite]/(2*two.failure.factor[finite])-1).max() <= 1e-6
    assert "values of the held edges" in one.summary()["failure"]["scaled_load"]


@pytest.mark.parametrize("held", [["clamped"], {c: "0 mm" if c[0] == "u" else "0 rad" for c in ("ux", "uy", "uz", "rx", "ry", "rz")}])
def test_a_laminate_with_temperature_alone_saves_its_infinite_reserve_factor(held, tmp_path, capsys):
    """Through the command line: no load to scale, so the factor is infinite in the arrays and null in the summary; and a
    shell that only expands has no unbalanced force."""
    from simcase import examples
    from simcase.cli import main
    tree = copy.deepcopy(examples.EXAMPLES["shell_laminate_cylinder"])
    (entry,) = tree["physics"].values()
    tree["mesh"]["subdivision_count"] = [4, 4]
    for key in ("gauge_pressure", "traction", "point_forces"):
        entry.pop(key, None)
    entry.update(held={"left": held}, temperature_change="-50 K")
    path = tmp_path/"cool.json"
    path.write_text(json.dumps(tree), encoding="utf-8")
    assert main(["run", str(path), "--out", str(tmp_path/"out")]) == 0
    said = capsys.readouterr().out
    assert "no load to scale" in said and "W-FORCE-BALANCE" not in said
    summary = json.loads((tmp_path/"out"/"summary.json").read_text(encoding="utf-8"), parse_constant=pytest.fail)
    assert summary["failure"]["lowest"]["mechanical_reserve_factor"] is None
    assert summary["failure"]["lowest"]["failure_index"]["value"] > 0
    with np.load(tmp_path/"out"/"fields.npz") as z:
        assert np.isposinf(z["mechanical_reserve_factor"]).all() and np.isfinite(z["failure_index"]).all()
