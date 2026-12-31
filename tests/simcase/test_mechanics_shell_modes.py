# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.plate_modes2d``, ``.plate_buckling2d``, ``.shell_modes3d`` and ``.shell_buckling3d``: the criteria
registered before the implementation (2026-12-23). The engine's physics has its own tests in ``tests/galerkin``;
here documents are compared with the engine called directly and with Navier solutions written without it."""
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import galerkin.plate_shell_buckling as buckling
import galerkin.plate_shell_modes as modes
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import Mesh, parametric_shell_mesh
from simcase import Document, DocumentError, run
from simcase.mechanics_shell import SHELL_COMPONENTS
from plate_shell_cases import cross_ply_section, full
from plate_shell_references import (cylinder_factors, cylinder_modes, isotropic_plate, plate,
                                    plate_factor, plate_modes)

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
NAMES = ("plate_modes_square", "plate_shear_buckling", "shell_modes_panel", "shell_cylinder_buckling")
SIDES = ("left", "right", "bottom", "top")
SIMPLE = dict.fromkeys(SIDES, "simply_supported")
E, NU, RHO = 70e9, 0.3, 2700.0


def _load(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def _entry(data):
    return next(iter(data["physics"].values()))


def _solve(data):
    return run(Document.from_dict(data), verbose=False)


def _refusal(data):
    with pytest.raises(DocumentError) as info:
        _solve(data)
    return info.value


def _digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


@pytest.fixture(scope="module")
def results():
    return {name: _solve(_load(name)) for name in NAMES}


def square(kind, n=8, size=1.0, unit="m", **entry):
    """A simply supported isotropic square plate, thickness 1/100 of its side."""
    metres = {"m": 1.0, "nm": 1e-9}[unit]
    own = ({"mass_density": "2700 kg/m^3"} if kind == "modes" else
           {"membrane_force_per_width": ["-1 kN/m", "0 kN/m", "0 kN/m"]})
    return {"openphysics": "0.3", "name": "square", "materials": {}, "mesh": {"subdivision_count": [n, n]},
            "geometry": {"length_unit": unit, "depth": None,
                         "domain": {"xmin": 0, "xmax": size, "ymin": 0, "ymax": size}},
            "physics": {"plate": {"type": f"mechanics.plate_{kind}2d", "youngs_modulus": "70 GPa", "poisson_ratio": NU,
                                  "thickness": f"{0.01 * size * metres!r} m", "supports": SIMPLE, "mode_count": 1,
                                  **own, **entry}}}


# ----------------------------------------------------------------------------- I: the engine called directly

def flat_mesh(width, height, nx, ny):
    mesh = parametric_shell_mesh(lambda q: np.stack([q[:, 0], q[:, 1], 0 * q[:, 0]], 1), u_range=(0.0, width),
                                 v_range=(0.0, height), nx=nx, ny=ny)
    return Mesh(mesh.nodes[:, :2], mesh.triangles, {}, mesh.boundary_edges)


def cylinder_mesh(radius, length, v0, v1, nx, ny):
    return parametric_shell_mesh(
        lambda q: np.stack([q[:, 0], radius * np.sin(q[:, 1] / radius), radius * np.cos(q[:, 1] / radius)], 1),
        u_range=(0.0, length), v_range=(v0, v1), nx=nx, ny=ny)


def carbon(thickness, *degrees):
    return [OrthotropicPly(thickness=thickness, youngs_modulus=(140e9, 10e9), poisson_ratio=0.3,
                           shear_modulus=(5e9, 5e9, 3.5e9), rotation=np.pi * d / 180) for d in degrees]


def direct(name):
    """The engine's result for an example, from inputs written here."""
    if name == "plate_modes_square":
        return modes.solve_plate_modes(flat_mesh(1.0, 1.0, 24, 24), youngs_modulus=E, poisson_ratio=NU, thickness=0.01,
                                       mass_density=RHO, supports=SIMPLE, mode_count=4)
    if name == "plate_shear_buckling":
        return buckling.solve_laminated_plate_buckling(
            flat_mesh(0.3, 0.2, 24, 16), layers=carbon(0.5e-3, 45, -45, -45, 45), supports=SIMPLE,
            membrane_force_per_width=(0.0, 0.0, -10e3), mode_count=2)
    if name == "shell_modes_panel":
        return modes.solve_laminated_shell_modes(
            cylinder_mesh(0.1, 0.2, -0.05, 0.05, 48, 24), layers=carbon(0.25e-3, 0, 90), material_axis=(1.0, 0.0, 0.0),
            mass_density=1600.0, held=dict.fromkeys(SIDES, "clamped"), mode_count=3)
    return buckling.solve_shell_buckling(
        cylinder_mesh(0.1, 0.2, -np.pi * 0.1, np.pi * 0.1, 12, 48), youngs_modulus=E, poisson_ratio=NU, thickness=5e-3,
        held={"left": ("ux", "uy", "uz"), "right": ("uy", "uz")}, line_force_density={"right": (-1e6, 0.0, 0.0)},
        mode_count=3)


def assert_same_arrays(result, engine):
    arrays = result.arrays()
    renamed = {"frame_transform": "frame"}
    compared = [key for key in arrays if key not in ("node_coordinates", "triangles")]
    assert len(compared) >= 6
    for key in compared:
        assert _digest(arrays[key]) == _digest(getattr(engine, renamed.get(key, key))), key


@pytest.mark.parametrize("name", NAMES)
def test_i1_each_example_equals_the_direct_engine_call(results, name):
    assert_same_arrays(results[name], direct(name))


@pytest.mark.parametrize("path", ["laminated_plate_modes", "plate_buckling", "shell_modes", "laminated_shell_buckling"])
def test_i1_the_other_section_of_each_type_equals_the_direct_engine_call(path):
    """The four engine functions the examples do not reach, the last with every load and prestress supports."""
    if path == "laminated_plate_modes":
        data = _load("plate_shear_buckling")
        data["mesh"]["subdivision_count"] = [6, 4]
        p = _entry(data)
        p.update(type="mechanics.plate_modes2d", membrane_supports=dict.fromkeys(SIDES, "fixed"),
                 shear_correction_factor=0.8)
        del p["membrane_force_per_width"]
        dense = copy.deepcopy(data["materials"]["cfrp"])
        data["materials"] = {"cfrp": {**dense, "mass_density": "1600 kg/m^3"},
                             "wet": {**dense, "mass_density": "1.9 g/cm^3"}}
        p["layers"][0]["material"] = p["layers"][1]["material"] = "wet"
        engine = modes.solve_laminated_plate_modes(
            flat_mesh(0.3, 0.2, 6, 4), layers=carbon(0.5e-3, 45, -45, -45, 45), supports=SIMPLE,
            membrane_supports=dict.fromkeys(SIDES, "fixed"), mass_density=[1900.0, 1900.0, 1600.0, 1600.0],
            shear_correction_factor=0.8, mode_count=2)
    elif path == "plate_buckling":
        data = square("buckling", 6)
        engine = buckling.solve_plate_buckling(flat_mesh(1.0, 1.0, 6, 6), youngs_modulus=E, poisson_ratio=NU,
                                               thickness=0.01, supports=SIMPLE,
                                               membrane_force_per_width=(-1e3, 0.0, 0.0))
    elif path == "shell_modes":
        data = _load("shell_modes_panel")
        data.update(materials={}, mesh={"subdivision_count": [4, 4]})
        p = _entry(data)
        del p["layers"], p["material_axis"]
        p.update(youngs_modulus="70 GPa", poisson_ratio=NU, thickness="1 mm", mass_density="2700 kg/m^3")
        engine = modes.solve_shell_modes(cylinder_mesh(0.1, 0.2, -0.05, 0.05, 4, 4), youngs_modulus=E, poisson_ratio=NU,
                                         thickness=1e-3, mass_density=RHO, held=dict.fromkeys(SIDES, "clamped"),
                                         mode_count=3)
    else:
        data = _load("shell_modes_panel")
        data["mesh"]["subdivision_count"] = [4, 4]
        p = _entry(data)
        p.update(type="mechanics.shell_buckling3d", gauge_pressure="20 kPa", pressure_load="fixed_direction",
                 traction=["0 Pa", "1 kPa", "0 Pa"], mode_count=1,
                 point_forces=[{"position": ["0.1 m", "0 m", "0.1 m"], "force": ["0 N", "0 N", "-5 N"]}],
                 line_force_density={"right": ["-1 kN/m", "0 kN/m", "0 kN/m"]},
                 prestress_held={"left": ["clamped"], "bottom": ["uy", "uz"], "top": ["uy", "uz"]})
        mesh = cylinder_mesh(0.1, 0.2, -0.05, 0.05, 4, 4)
        middle = int(np.argmin(np.linalg.norm(mesh.nodes - [0.1, 0.0, 0.1], axis=1)))
        engine = buckling.solve_laminated_shell_buckling(
            mesh, layers=carbon(0.25e-3, 0, 90), material_axis=(1.0, 0.0, 0.0), held=dict.fromkeys(SIDES, "clamped"),
            gauge_pressure=20e3, pressure_load="fixed_direction", traction=(0.0, 1e3, 0.0),
            force={middle: (0.0, 0.0, -5.0)}, line_force_density={"right": (-1e3, 0.0, 0.0)},
            prestress_held={"left": "clamped", "bottom": ("uy", "uz"), "top": ("uy", "uz")})
    done = _solve(data)
    assert done.function == f"solve_{path}"
    assert_same_arrays(done, engine)


def test_i2_other_units_give_the_same_values(results):
    """The panel and the shear plate in mm, GPa and g/cm^3 against m and Pa."""
    panel = _load("shell_modes_panel")
    panel["geometry"].update(length_unit="mm", domain={"xmin": 0, "xmax": 200, "ymin": -50, "ymax": 50})
    panel["materials"]["cfrp"]["mass_density"] = "1.6 g/cm^3"
    p = _entry(panel)
    p["surface"]["radius"] = "100 mm"
    for layer in p["layers"]:
        layer["thickness"] = "0.00025 m"
    sheet = _load("plate_shear_buckling")
    sheet["geometry"].update(length_unit="m", domain={"xmin": 0, "xmax": 0.3, "ymin": 0, "ymax": 0.2})
    sheet["materials"]["cfrp"]["orthotropic"].update(
        youngs_modulus=["1.4e11 Pa", "1e10 Pa"], shear_modulus=["5e9 Pa", "5000 MPa", "3500 MPa"])
    p = _entry(sheet)
    p["membrane_force_per_width"] = ["0 N/m", "0 N/m", "-10 N/mm"]
    for layer in p["layers"]:
        layer["thickness"] = "0.0005 m"
    for data, name, key in ((panel, "shell_modes_panel", "frequency"), (sheet, "plate_shear_buckling", "load_factor")):
        np.testing.assert_allclose(getattr(_solve(data).solved, key), getattr(results[name].solved, key), rtol=1e-10)
    tube = _load("shell_cylinder_buckling")
    tube["mesh"]["subdivision_count"] = [4, 12]
    metres = copy.deepcopy(tube)
    metres["geometry"].update(length_unit="m", domain={"xmin": 0, "xmax": 0.2, "ymin": -0.314159265359,
                                                       "ymax": 0.314159265359})
    p = _entry(metres)
    p["surface"]["radius"] = "0.1 m"
    p.update(thickness="0.005 m", line_force_density={"right": ["-1000 N/mm", "0 N/m", "0 N/m"]})
    np.testing.assert_allclose(_solve(metres).solved.load_factor, _solve(tube).solved.load_factor, rtol=1e-10)


def test_i3_the_plies_keep_their_own_densities():
    """Turning a stack with two densities over gives the same frequencies; giving both plies one density does not."""
    def stack(*names):
        data = square("modes", 6)
        aluminium = {"youngs_modulus": "70 GPa", "poisson_ratio": NU}
        data["materials"] = {"light": {**aluminium, "mass_density": "1000 kg/m^3"},
                             "heavy": {**aluminium, "mass_density": "8000 kg/m^3"}}
        p = _entry(data)
        for key in ("youngs_modulus", "poisson_ratio", "thickness", "mass_density"):
            del p[key]
        p.update(layers=[{"material": m, "thickness": "50 mm"} for m in names],
                 membrane_supports=dict.fromkeys(SIDES, "fixed"))
        return _solve(data).solved.frequency[0]
    first = stack("light", "heavy")
    assert stack("heavy", "light") == pytest.approx(first, rel=1e-10)
    assert abs(stack("light", "light") / first - 1) > 0.5


# ----------------------------------------------------------------------------- V: Navier solutions

def test_v1_v3_simply_supported_plate(results):
    """V1 (first frequency seen in a prototype) and V3 (seen), 32 x 32, thickness 1/100 of the side."""
    section = dict(e=E, nu=NU, h=0.01)
    reference = plate_modes(isotropic_plate, 3, rho=RHO, **section) / (2 * np.pi)
    done = _solve(square("modes", 32, mode_count=3)).solved
    np.testing.assert_allclose(done.frequency, reference, rtol=5e-3)
    reference = plate_factor(isotropic_plate, force=(-1e3, 0.0), **section)[0]
    assert _solve(square("buckling", 32)).solved.load_factor[0] == pytest.approx(reference, rel=5e-3)


def cross_ply(n):
    data = square("modes", n)
    p = _entry(data)
    for key in ("youngs_modulus", "poisson_ratio", "thickness", "mass_density"):
        del p[key]
    data["materials"] = {"m": {"mass_density": "1 kg/m^3", "orthotropic": {
        "youngs_modulus": ["25 Pa", "1 Pa"], "poisson_ratio": 0.25, "shear_modulus": ["0.5 Pa", "0.5 Pa", "0.2 Pa"]}}}
    p["layers"] = [{"material": "m", "thickness": "25 mm", "rotation": f"{a} deg"} for a in (0, 90, 90, 0)]
    return data


def test_v2_cross_ply_plate():
    section = cross_ply_section((0, 90, 90, 0), 0.1)
    section["a_mat"] = section["b_mat"] = None                    # a symmetric stack: bending modes only
    reference = plate_modes(lambda m, n: plate(m, n, i0=0.1, i2=1e-3 / 12, **section), 1) / (2 * np.pi)
    data = cross_ply(32)
    _entry(data)["shear_correction_factor"] = 5 / 6                # as the reference has it
    assert _solve(data).solved.frequency[0] == pytest.approx(reference[0], rel=1.2e-2)


def test_v4_the_two_signs_of_a_shear():
    plus, minus = (_solve(square("buckling", 16, membrane_force_per_width=["0 N/m", "0 N/m", f"{s} kN/m"]))
                   for s in (1, -1))
    first = plus.solved.load_factor[0]
    assert minus.solved.load_factor[0] == pytest.approx(first, rel=1e-9)
    for result in (plus, minus):
        assert result.summary()["reversed_load_factor"]["value"] == pytest.approx(-first, rel=1e-9)


def eighth(kind, n):
    """One eighth of a cylinder with diaphragm ends, R = 1 m, length 2 m, h/R = 0.05: symmetry at the middle
    (right) and at the planes y = 0 (bottom) and z = 0 (top)."""
    held = {"left": ["uy", "uz", "rx"], "right": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"],
            "top": ["uz", "rx", "ry"]}
    own = {"modes": {"mass_density": "2700 kg/m^3"},
           "buckling": {"line_force_density": {"left": ["1000 kN/m", "0 N/m", "0 N/m"]},
                        "prestress_held": {k: v for k, v in held.items() if k != "left"}}}[kind]
    return {"openphysics": "0.3", "name": "eighth", "materials": {}, "mesh": {"subdivision_count": [n, n]},
            "geometry": {"length_unit": "m", "depth": None,
                         "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1.570796326795}},
            "physics": {"tube": {"type": f"mechanics.shell_{kind}3d", "surface": {"type": "cylinder", "radius": "1 m"},
                                 "youngs_modulus": "70 GPa", "poisson_ratio": NU, "thickness": "50 mm", "held": held,
                                 "mode_count": 1, **own}}}


@pytest.mark.parametrize("n,bound", [(16, 4e-2), *full((32, 1e-2))])
@pytest.mark.parametrize("kind", ["modes", "buckling"])
def test_v5_one_eighth_of_a_cylinder(kind, n, bound):
    odd, even, section = (1, 3, 5, 7), (0, 2, 4, 6, 8, 10, 12), dict(e=E, nu=NU, h=0.05, length=2.0)
    done = _solve(eighth(kind, n)).solved
    if kind == "modes":
        reference = cylinder_modes(odd, even, rho=RHO, **section)[0][0] / (2 * np.pi)
        assert done.frequency[0] == pytest.approx(reference, rel=bound)
    else:
        reference = cylinder_factors(odd, even, axial=-1e6, **section)[0][0]
        assert done.load_factor[0] == pytest.approx(reference, rel=bound)
        force = done.membrane_force_per_width
        scale = np.abs(force).max()                                  # the end force is carried as a uniform -1 MN/m
        assert np.linalg.norm(np.linalg.eigvalsh(np.stack([force[:, [0, 2]], force[:, [2, 1]]], 1))
                              - [-1e6, 0], axis=1).max() <= 1e-6 * scale


def test_v6_the_plate_converges_with_order_two():
    section, error = dict(e=E, nu=NU, h=0.01), []
    f = plate_modes(isotropic_plate, 1, rho=RHO, **section)[0] / (2 * np.pi)
    lam = plate_factor(isotropic_plate, force=(-1e3, 0.0), **section)[0]
    for n in (16, 32, 64):
        error.append([_solve(square("modes", n)).solved.frequency[0] / f - 1,
                      _solve(square("buckling", n)).solved.load_factor[0] / lam - 1])
    error = np.abs(error)
    assert np.all(np.log2(error[:-1] / error[1:]) >= 1.8), error


# ----------------------------------------------------------------------------- C, S, U: seam, summary, scale

def test_c1_a_closed_cylinder_is_joined_and_an_almost_closed_one_refused(results):
    tube = results["shell_cylinder_buckling"]
    assert len(tube.mesh.nodes) == 13 * 48 and tube.summary()["mesh"]["closed"] is True
    assert "closed" not in results["shell_modes_panel"].summary()["mesh"]
    data = _load("shell_cylinder_buckling")
    data["geometry"]["domain"].update(ymin=-314.159, ymax=314.159)
    err = _refusal(data)
    assert (err.code, err.path) == ("E-DOMAIN", "geometry.domain.ymax") and "314.159265359" in str(err)


@pytest.mark.parametrize("name", ["shell_modes3d", "shell_buckling3d"])
def test_closed_is_read_by_the_modes_and_buckling_types(name):
    """K1 and K2 of the ``closed`` key: the rounded and the exact circumference are one tube."""
    data = _load("shell_cylinder_buckling")
    data["mesh"]["subdivision_count"] = [4, 12]
    p = _entry(data)
    if name == "shell_modes3d":
        del p["line_force_density"]
        p.update(type=f"mechanics.{name}", mass_density="2700 kg/m^3")
    exact = _solve(data)
    data["geometry"]["domain"].update(ymin=-314, ymax=314.2)
    p["surface"]["closed"] = True
    rounded = _solve(data)
    assert rounded.summary()["mesh"]["closed"] is True
    assert {k: _digest(v) for k, v in rounded.arrays().items()} == {k: _digest(v) for k, v in exact.arrays().items()}


def test_s1_the_summary_says_what_the_factors_mean(results, tmp_path):
    sheet, tube = results["plate_shear_buckling"], results["shell_cylinder_buckling"]
    s = sheet.summary()
    assert s["critical_load_factor"] == {"value": s["load_factor"]["values"][0], "unit": "1"}
    reverse = s["reversed_load_factor"]["value"]
    assert -s["critical_load_factor"]["value"] < reverse < 0
    assert f"at {-reverse:.6g} times their size" in s["reversed_load_note"]
    assert "smaller magnitude" in s["reversed_load_note"] and reverse not in s["load_factor"]["values"]
    t = tube.summary()
    assert t["reversed_load_factor"] == {"value": None, "unit": "1"} and "was not computed" in t["reversed_load_note"]
    assert "pressure_load" not in t
    for result, summary in ((sheet, s), (tube, t)):
        log = "\n".join(result.log)
        assert "nothing after the first buckling is solved" in summary["buckling_scope"]
        assert summary["buckling_scope"] in log and summary["reversed_load_note"] in log and "below 1" not in log
        assert "nothing after the first buckling is solved" in result.doc.summary()
        out = Path(result.save(tmp_path / summary["physics_name"]))
        text = (out / "summary.json").read_text(encoding="utf-8")
        assert "NaN" not in text
        saved = json.loads(text)
        assert all(saved[key] == summary[key] for key in ("load_factor", "reversed_load_factor", "reversed_load_note"))
        with np.load(out / "fields.npz") as saved:
            assert all(np.array_equal(saved[key], value) for key, value in result.arrays().items())
    f = results["plate_modes_square"].summary()
    assert f["frequency"]["unit"] == "Hz" and f["modal_mass"]["unit"] == "kg" and "buckling_scope" not in f


def test_s1_a_factor_below_one_and_a_pressure_are_said(capsys):
    run(Document.from_dict(square("buckling", 4, membrane_force_per_width=["-1000 kN/m", "0 N/m", "0 N/m"])))
    assert "below 1: the loads as given already exceed the linear buckling load" in capsys.readouterr().out
    data = _load("shell_modes_panel")
    data["mesh"]["subdivision_count"] = [4, 4]
    _entry(data).update(type="mechanics.shell_buckling3d", gauge_pressure="20 kPa", pressure_load="fixed_direction")
    s = _solve(data).summary()
    assert s["pressure_load"] == "fixed_direction" and "3/4" in s["pressure_load_note"]


def released():
    """A tube pulled while both ends are clamped, whose right end is then let go (an independent review's case)."""
    data = _load("shell_cylinder_buckling")
    p = _entry(data)
    del p["line_force_density"]
    p.update(traction=["1 MPa", "0 Pa", "0 Pa"], held={"left": ["clamped"]}, mode_count=1,
             prestress_held={"left": ["clamped"], "right": ["clamped"]})
    return data


def _warnings(document):
    return [(d.code, d.path, d.acknowledged) for d in document.diagnostics if d.severity == "warning"
            and d.code.startswith(("W-PRESTRESS", "W-LOAD"))]


def test_w_a_hold_of_the_static_solution_that_is_released_is_said():
    """Post hoc (an independent review): the reaction there must stay on as a load, or the factor means nothing."""
    path = f"{TUBE}.prestress_held"
    document = Document.from_dict(released())
    document.validate()
    assert _warnings(document) == [("W-PRESTRESS-SUPPORT-RELEASED", path, None)]
    said = next(d.message for d in document.diagnostics if d.code == "W-PRESTRESS-SUPPORT-RELEASED")
    assert "right: ux, uy, uz, rx, ry, rz" in said and "constant load" in said and "left" not in said
    data = released()
    _entry(data)["accept"] = {"W-PRESTRESS-SUPPORT-RELEASED": "the pull stays on"}
    assert _warnings(Document.from_dict(data)) == [("W-PRESTRESS-SUPPORT-RELEASED", path, "the pull stays on")]
    # fewer or the same holds say nothing
    assert _warnings(Document.from_dict(_load("shell_cylinder_buckling"))) == []
    assert _warnings(Document.from_dict(eighth("buckling", 4))) == []


def test_w_bottom_and_top_of_a_closed_tube_are_one_line():
    """Post hoc (an independent review): the seam held as ``top`` and as ``bottom`` is the same hold."""
    def said(held, prestress, force=None, closed=True):
        data = _load("shell_cylinder_buckling")
        p = _entry(data)
        p["held"], p["prestress_held"] = {**p["held"], **held}, {**p["held"], **prestress}
        if force:
            p["line_force_density"][force] = ["1 kN/m", "0 N/m", "0 N/m"]
        if not closed:
            data["geometry"]["domain"].update(ymin=-300, ymax=300)
        document = Document.from_dict(data)
        return [(d.code, d.message) for d in document.diagnostics if d.code.startswith(("W-PRESTRESS", "W-LOAD"))]
    assert said({"top": ["ux"]}, {"bottom": ["ux"]}) == []
    assert said({"top": ["ux", "uy"], "bottom": ["ux", "uy"]}, {"bottom": ["ux", "uy"]}) == []
    assert said({"top": list(SHELL_COMPONENTS), "bottom": ["clamped"]}, {"bottom": ["clamped"]}) == []
    with pytest.raises(DocumentError, match="bottom and top are one edge"):
        said({"top": ["ux"], "bottom": ["uy"]}, {"bottom": ["ux", "uy"]})
    (code, text), = said({"top": ["ux"]}, {"bottom": ["ux", "uz"]})
    assert code == "W-PRESTRESS-SUPPORT-RELEASED" and "holds bottom: uz and held" in text
    (code, text), = said({"top": ["ux"]}, {"top": ["ux"]}, force="bottom")
    assert code == "W-LOAD-ON-SUPPORT" and "(bottom: ux)" in text
    assert [c for c, _ in said({"top": ["ux"]}, {"bottom": ["ux"]}, closed=False)] == ["W-PRESTRESS-SUPPORT-RELEASED"]
    assert said({"top": ["ux"]}, {"top": ["ux"]}, force="bottom", closed=False) == []


def test_w_an_edge_force_on_a_held_component_is_said():
    """Post hoc (an independent review): such a force goes into the support."""
    data = _load("shell_cylinder_buckling")
    data["mesh"]["subdivision_count"] = [4, 12]
    p = _entry(data)
    p["line_force_density"]["left"] = ["5 kN/m", "0 N/m", "0 N/m"]
    document = Document.from_dict(data)
    assert _warnings(document) == [("W-LOAD-ON-SUPPORT", f"{TUBE}.line_force_density", None)]
    assert "(left: ux)" in str([d.message for d in document.diagnostics])
    del p["line_force_density"]["right"]
    err = _refusal(data)
    assert (err.code, err.path) == ("E-DOMAIN", TUBE) and "zero" in str(err) and "give prestress_held" in str(err)


@pytest.mark.parametrize("unit,size", [("nm", 1), ("m", 1000)])
def test_u_plates_and_tubes_of_any_size(unit, size):
    length = size * {"nm": 1e-9, "m": 1.0}[unit]
    small, one = _solve(square("modes", 6, size, unit)), _solve(square("modes", 6))
    assert small.solved.frequency[0] * length == pytest.approx(one.solved.frequency[0], rel=1e-9)

    def tube(radius, unit, metres):
        data = _load("shell_cylinder_buckling")
        data["mesh"]["subdivision_count"] = [4, 12]
        half = round(np.pi * radius, {"nm": 3, "m": 12}[unit])
        data["geometry"].update(length_unit=unit, domain={"xmin": 0, "xmax": 2 * radius, "ymin": -half, "ymax": half})
        p = _entry(data)
        p["surface"]["radius"] = f"{radius} {unit}"
        p.update(thickness=f"{0.05 * metres!r} m", line_force_density={"right": [f"{-1e7 * metres!r} N/m", "0 N/m",
                                                                                 "0 N/m"]})
        return _solve(data).solved.load_factor
    np.testing.assert_allclose(tube(size, unit, length), tube(1, "m", 1.0), rtol=1e-9)


# ----------------------------------------------------------------------------- R: refusals before any solve

def edit(name, *drop, **changes):
    def make():
        data = _load(name)
        p = _entry(data)
        for key in drop:
            del p[key]
        p.update(changes)
        return data
    return make


def density(value):
    def make():
        data = _load("shell_modes_panel")
        if value is None:
            del data["materials"]["cfrp"]["mass_density"]
        else:
            data["materials"]["cfrp"]["mass_density"] = value
        return data
    return make


def cells(name, *counts):
    return lambda: {**_load(name), "mesh": {"subdivision_count": list(counts)}}


PM, PB, SM, SB = NAMES
PLATE, PANEL, TUBE = "physics.plate", "physics.panel", "physics.tube"
FORCE = ["1 N/m", "0 N/m", "0 N/m"]
REFUSALS = [
    (edit(PM, "mode_count"), "E-KEY-MISSING", f"{PLATE}.mode_count"),
    (edit(PM, mode_count=0), "E-DOMAIN", f"{PLATE}.mode_count"),
    (edit(PM, mode_count=101), "E-DOMAIN", f"{PLATE}.mode_count"),
    (edit(PM, "mass_density"), "E-KEY-MISSING", f"{PLATE}.mass_density"),
    (edit(PM, "thickness"), "E-KEY-MISSING", f"{PLATE}.thickness"),
    (edit(PM, gauge_pressure="1 Pa"), "E-CONTRACT", f"{PLATE}.gauge_pressure"),
    (edit(PM, membrane_force_per_width=FORCE), "E-CONTRACT", f"{PLATE}.membrane_force_per_width"),
    (edit(PM, held={"left": ["ux"]}), "E-CONTRACT", f"{PLATE}.held"),
    (edit(PM, supports={"front": "clamped"}), "E-SELECTION-UNKNOWN", f"{PLATE}.supports.front"),
    (edit(PM, element_order=2), "E-CONTRACT", f"{PLATE}.element_order"),
    (edit(PM, frequency="1 Hz"), "E-CONTRACT", f"{PLATE}.frequency"),
    (cells(PM, 200, 200), "E-DOMAIN", "mesh.subdivision_count"),
    (edit(PB, "membrane_force_per_width"), "E-KEY-MISSING", f"{PLATE}.membrane_force_per_width"),
    (edit(PB, membrane_force_per_width=FORCE[:2]), "E-CONTRACT", f"{PLATE}.membrane_force_per_width"),
    (edit(PB, gauge_pressure="1 Pa"), "E-CONTRACT", f"{PLATE}.gauge_pressure"),
    (edit(PB, temperature_change="1 K"), "E-CONTRACT", f"{PLATE}.temperature_change"),
    (edit(PB, mass_density="1 kg/m^3"), "E-CONTRACT", f"{PLATE}.mass_density"),
    (density(None), "E-PROPERTY-MISSING", "materials.cfrp.mass_density"),
    (edit(SM, mass_density="1 kg/m^3"), "E-CONTRACT", f"{PANEL}.mass_density"),
    (edit(SM, traction=["0 Pa", "0 Pa", "1 Pa"]), "E-CONTRACT", f"{PANEL}.traction"),
    (edit(SM, supports={"left": "clamped"}), "E-CONTRACT", f"{PANEL}.supports"),
    (edit(SM, "material_axis"), "E-KEY-MISSING", f"{PANEL}.material_axis"),
    (edit(SM, held={"left": {"uz": "1 mm"}}), "E-CONTRACT", f"{PANEL}.held.left.uz"),
    (cells(SM, 101, 100), "E-DOMAIN", "mesh.subdivision_count"),
    (edit(SB, "line_force_density"), "E-KEY-MISSING", TUBE),
    (edit(SB, gauge_pressure="1 kPa"), "E-KEY-MISSING", f"{TUBE}.pressure_load"),
    (edit(SB, pressure_load="fixed_direction"), "E-CONTRACT", f"{TUBE}.pressure_load"),
    (edit(SB, gauge_pressure="1 kPa", pressure_load="following"), "E-VALUE-FORM", f"{TUBE}.pressure_load"),
    (edit(SB, line_force_density={"front": FORCE}), "E-SELECTION-UNKNOWN", f"{TUBE}.line_force_density.front"),
    (edit(SB, line_force_density={"right": FORCE[:2]}), "E-CONTRACT", f"{TUBE}.line_force_density.right"),
    (edit(SB, prestress_held={"left": ["ux", "ux"]}), "E-CONTRACT", f"{TUBE}.prestress_held.left"),
    (edit(SB, held={"left": {"uz": "1 mm"}}), "E-CONTRACT", f"{TUBE}.held.left.uz"),
    (edit(SB, prestress_held={"left": {"uz": "1 mm"}}), "E-VALUE-FORM", f"{TUBE}.prestress_held.left"),
    (edit(SB, membrane_force_per_width=FORCE), "E-CONTRACT", f"{TUBE}.membrane_force_per_width"),
    (edit(SB, temperature_gradient="1 K/m"), "E-CONTRACT", f"{TUBE}.temperature_gradient"),
    (edit(SB, nonsense=1), "E-KEY-UNKNOWN", f"{TUBE}.nonsense"),
]


@pytest.mark.parametrize("make,code,path", REFUSALS, ids=[f"{i}-{p}" for i, (_, _, p) in enumerate(REFUSALS)])
def test_r_refusals_before_any_solve(make, code, path, monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    for module in (modes, buckling):
        for name in dir(module):
            if name.startswith("solve_"):
                monkeypatch.setattr(module, name, boom)
    err = _refusal(make())
    assert (err.code, err.path) == (code, path), str(err)


@pytest.mark.parametrize("data,code,path,says", [
    (lambda: square("buckling", 4, membrane_force_per_width=FORCE), "E-DOMAIN", f"{PLATE}.membrane_force_per_width",
     "nowhere compressive"),
    (lambda: square("buckling", 4, membrane_force_per_width=["0 N/m"] * 3), "E-DOMAIN",
     f"{PLATE}.membrane_force_per_width", "zero"),
    (lambda: square("modes", 1, mode_count=100), "E-DOMAIN", f"{PLATE}.mode_count", "must not exceed"),
    (lambda: square("modes", 4, supports={}), "E-CONTRACT", PLATE, "refused the document"),
])
def test_r_the_engines_refusals_come_back_at_their_path(data, code, path, says):
    err = _refusal(data())
    assert (err.code, err.path) == (code, path) and says in str(err)
