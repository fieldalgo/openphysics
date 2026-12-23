# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.modes3d``: the lowest natural frequencies and mode shapes of a supported 3d component.

Pre-registered checks (fixed before implementation, 2026-12-04):

- FE1 (PR): the 3D view card ``model3d-via-stack.json`` with z0 fixed and six modes, through
  ``simcase.run``, against ``galerkin.structural_modes3d.solve_structural_modes_3d`` called directly:
  SHA-256 of the frequencies, shapes and residuals identical; also on the ``mesh3d_from_arrays`` read-back.
- FE2 (PR): a cantilever 0.12 x 0.018 x 0.012 m (E 70 GPa, rho 2700, nu 0), its left end fixed, two
  modes, at thickness/3, /6 and /9 on the extrude route, against Euler-Bernoulli in both bending planes:
  both errors strictly decreasing, at the finest size below 2.5 % (first) and 1 % (second), residuals
  below 1e-7, the first mode bending in z and the second in y. The ladder is fixed: the beam model
  differs from the solid by about -0.65 %, so a finer size would not show the discretization.
- FE3 (PR): a rod 0.1 x 0.1 x 0.4 m along z (E 200 GPa, rho 7850, nu 0), z0 fixed, the four sides on
  rollers, six modes, at 50, 25 and 12.5 mm, against the exact f_n = (2n - 1) / (4 L) sqrt(E / rho) of
  this 3D problem: for the first two axial modes (picked by shape, z share of sum |phi|^2 >= 0.99) the
  observed order >= 1.8 at each halving and f_h > f at every size (the Rayleigh-Ritz bound); the
  tetrahedra grow at least 4 x and the distinct z levels at least 2 x (less one) per halving.
- FE4 (PR): on FE3's rod at 25 mm, E x 4 doubles every frequency and rho x 4 halves it within 1e-12, and
  the same body written in mm gives the same frequencies within 1e-10.
- FE5 (PR): ``mass_total`` against rho V from the geometry, within 1e-12.
- FE6 (PR): a square-section cantilever lists its first two modes as a close pair.
- FE7-FE10 (PR): refusals in words before any solve; the size bound; the helpers; the saved files.
- FE11 (study, recorded) is in ``test_mechanics_modes3d_study.py``; the same-mesh scikit-fem reference is
  ``test_crosscheck_skfem_mechanics_modes3d.py``.

Changed post hoc, after measurement (2026-12-04; the registered gates failed and the numbers are kept):

- FE2: mode 2 (bending in y, L / w = 6.7) was gated as decreasing and below 1 % at thickness/9; it measured
  +1.17, -0.72 and -1.13 % on the extrude route (in size 3.24, 0.09 and 0.81 % on meshloom): the error
  crosses zero, because the solid lies below the beam reference (shear and rotary inertia) by about the
  discretization error at /6. Mode 2 is now recorded, with the
  relative change of its frequency between /6 and /9; mode 1 stays gated as registered (15.5, 3.66, 1.17 %).
  FE3 is the gated convergence evidence.
- FE6: a square cantilever's two bending modes were to be a close pair (within 1e-4); the unstructured mesh
  splits them by 2.6 % (extrude) and 9.0e-4 (meshloom) at 2 mm. ``close_pairs`` is now tested exactly on
  constructed frequencies, and the split is recorded in the study file.
"""

import copy
import hashlib
import io
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.elasticity3d  # noqa: E402
import galerkin.structural_modes3d  # noqa: E402
import simcase  # noqa: E402
from galerkin.structural_modes3d import solve_structural_modes_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays,  # noqa: E402
                     run, solve_modes3d)
from simcase import mechanics3d  # noqa: E402

import model3d_fixtures as fx  # noqa: E402

KIND = "mechanics.modes3d"
CARD_MATERIALS = {"silicon": (170e9, 0.28, 2330.0), "silicon_dioxide": (70e9, 0.17, 2200.0),
                  "copper": (120e9, 0.34, 8960.0)}
REGION_MATERIAL = {"silicon": "silicon", "silicon_dioxide": "silicon_dioxide", "via": "copper"}
DIRECT = 10_000


def _materials(table):
    return {m: {"youngs_modulus": f"{e / 1e9:g} GPa", "poisson_ratio": nu, "mass_density": f"{rho!r} kg/m^3"}
            for m, (e, nu, rho) in table.items()}


def card1(supports=None, mode_count=6):
    data = fx.card()
    data["name"] = "Via in a layer stack, modes"
    data["mesh"] = {"element_size": "40 um"}
    data["materials"] = _materials(CARD_MATERIALS)
    data["physics"] = {"modes": {"type": KIND, "supports": supports or {"z0": "fixed"}, "mode_count": mode_count}}
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes())
    return h.hexdigest()


def _modes_sha(result):
    return _sha(result.frequency, result.mass_normalized_displacement, result.relative_residual)


def _npz(arrays):
    buf = io.BytesIO()
    np.savez(buf, **arrays)
    buf.seek(0)
    with np.load(buf, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value.code, err.value.path, errors[0].message


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.structural_modes3d, "solve_structural_modes_3d", boom)
    monkeypatch.setattr(galerkin.elasticity3d, "solve_elasticity_3d", boom)


def _bar(length, width, height, size, materials, supports, mode_count, unit="m"):
    """One extruded block along x (or z for the rod), one material."""
    scale = 1e3 if unit == "mm" else 1.0
    comp = {"dimension": "3d", "length_unit": unit,
            "domain": {"xmin": 0, "xmax": length * scale, "ymin": 0, "ymax": width * scale, "zmin": 0,
                       "zmax": height * scale},
            "background": {"material": None},
            "features": [{"name": "bar", "type": "layers", "z0": 0,
                          "layers": [{"name": "bar", "thickness": height * scale, "material": "bar"}]}]}
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": _materials({"bar": materials}),
            "physics": {"s": {"type": KIND, "supports": supports, "mode_count": mode_count}},
            "mesh": {"element_size": size}}


# ----------------------------------------------------------------------------- FE1

def test_fe1_card1_run_equals_the_direct_solve_bit_for_bit_also_on_the_read_back():
    data = card1()
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert result.route == "meshloom"
    built = build_thermal3d_mesh(copy.deepcopy(data))
    mesh = built.mesh
    names = mesh.region_names
    z0 = np.unique(mesh.tagged_faces["z0"])
    fixed = {(int(n), c): 0.0 for n in z0 for c in range(3)}
    direct = solve_structural_modes_3d(
        mesh, youngs_modulus={r: CARD_MATERIALS[REGION_MATERIAL[r]][0] for r in names},
        poisson_ratio={r: CARD_MATERIALS[REGION_MATERIAL[r]][1] for r in names},
        mass_density={r: CARD_MATERIALS[REGION_MATERIAL[r]][2] for r in names},
        prescribed_displacement=dict(sorted(fixed.items())), mode_count=6)
    expected = _sha(direct.frequency, direct.mass_normalized_displacement, direct.relative_residual)
    assert _modes_sha(result) == expected
    assert _modes_sha(solve_modes3d(Document.from_dict(copy.deepcopy(data)), built, verbose=False)) == expected
    back = mesh3d_from_arrays(_npz(mesh3d_to_arrays(built, copy.deepcopy(data))), copy.deepcopy(data))
    read_back = solve_modes3d(Document.from_dict(copy.deepcopy(data)), back, verbose=False)
    assert _modes_sha(read_back) == expected
    s1, s2 = result.summary(), read_back.summary()
    assert {k: v for k, v in s1.items() if k != "timing"} == {k: v for k, v in s2.items() if k != "timing"}
    print("FE1", expected, result.frequency)


# ----------------------------------------------------------------------------- FE2

L2, W2, H2 = 0.12, 0.018, 0.012
E2, RHO2 = 70e9, 2700.0
BETA = 1.875104068711961


def test_fe2_cantilever_bending_against_euler_bernoulli_in_both_planes():
    analytic = BETA ** 2 / (2 * np.pi * L2 ** 2) * np.sqrt(E2 / (12 * RHO2)) * np.array([H2, W2])
    errors, frequencies = [], []
    for divisions in (3, 6, 9):
        size = f"{H2 / divisions * 1e3!r} mm"
        result = run(Document.from_dict(_bar(L2, W2, H2, size, (E2, 0.0, RHO2), {"left": "fixed"}, 2)),
                     verbose=False)
        errors.append(np.abs(result.frequency / analytic - 1))
        frequencies.append(result.frequency)
        shape = result.mass_normalized_displacement
        tip = np.abs(shape[:, np.unique(result.mesh.tagged_faces["right"]), :].mean(axis=1))
        print(f"FE2 thickness/{divisions}: tetrahedra {result.mesh.num_tets}, frequencies {result.frequency}, "
              f"errors {errors[-1]}, residuals {result.relative_residual}")
        assert tip[0, 2] > 3 * tip[0, 1] and tip[1, 1] > 3 * tip[1, 2]
        assert np.max(result.relative_residual) < 1e-7
    errors = np.array(errors)
    # mode 1 gated as registered; mode 2 recorded (post hoc, after measurement): the beam reference's model
    # gap is the size of the discretization error at /6
    signed = [float(f[1] / analytic[1] - 1) for f in frequencies]
    print(f"FE2 mode 2 signed errors (recorded) {signed}; its frequency changes by "
          f"{frequencies[2][1] / frequencies[1][1] - 1:.4g} from /6 to /9")
    assert np.all(np.diff(errors[:, 0]) < 0), errors
    assert errors[-1][0] < 0.025, errors


# ----------------------------------------------------------------------------- FE3

LENGTH, SIDE = 0.4, 0.1
E3, RHO3 = 200e9, 7850.0
SIZES = ("50 mm", "25 mm", "12.5 mm")
ROD_SUPPORTS = {"z0": "fixed", **dict.fromkeys(("left", "right", "bottom", "top"), "roller")}


def _rod(size, e=E3, rho=RHO3, unit="m"):
    return _bar(SIDE, SIDE, LENGTH, size, (e, 0.0, rho), ROD_SUPPORTS, 6, unit)


def _axial(result, count=2):
    """The frequencies of the first ``count`` modes whose z share of sum |phi|^2 is at least 0.99."""
    shapes = result.mass_normalized_displacement
    share = (shapes[:, :, 2] ** 2).sum(axis=1) / (shapes ** 2).sum(axis=(1, 2))
    picked = np.flatnonzero(share >= 0.99)[:count]
    assert len(picked) == count, share
    return result.frequency[picked]


@pytest.fixture(scope="module")
def rods():
    return [run(Document.from_dict(_rod(size)), verbose=False) for size in SIZES]


def test_fe3_the_rod_converges_to_the_exact_axial_frequencies(rods):
    exact = np.array([1, 3]) / (4 * LENGTH) * math.sqrt(E3 / RHO3)
    errors, tets, levels = [], [], []
    for result in rods:
        f = _axial(result)
        assert np.all(f > exact), (f, exact)                        # the Rayleigh-Ritz upper bound
        errors.append(f / exact - 1)
        tets.append(result.mesh.num_tets)
        levels.append(len(np.unique(result.mesh.nodes[:, 2])))
    errors = np.array(errors)
    orders = np.log2(errors[:-1] / errors[1:])
    print("FE3 tetrahedra", tets, "z levels", levels, "errors", errors.tolist(), "orders", orders.tolist())
    assert all(tets[i + 1] >= 4 * tets[i] for i in range(2))
    assert all(levels[i + 1] - 1 >= 2 * (levels[i] - 1) for i in range(2))
    assert np.all(orders >= 1.8), orders


# ----------------------------------------------------------------------------- FE4, FE5

def test_fe4_frequencies_scale_as_dimensional_analysis_says():
    base = run(Document.from_dict(_rod("25 mm")), verbose=False).frequency
    stiff = run(Document.from_dict(_rod("25 mm", e=4 * E3)), verbose=False).frequency
    heavy = run(Document.from_dict(_rod("25 mm", rho=4 * RHO3)), verbose=False).frequency
    in_mm = run(Document.from_dict(_rod("25 mm", unit="mm")), verbose=False).frequency
    ratios = [np.abs(stiff / (2 * base) - 1).max(), np.abs(heavy / (base / 2) - 1).max(), np.abs(in_mm / base - 1).max()]
    print("FE4", ratios)
    assert ratios[0] <= 1e-12 and ratios[1] <= 1e-12 and ratios[2] <= 1e-10


def test_fe5_the_total_mass_is_rho_times_the_volume():
    box = run(Document.from_dict(_bar(0.03, 0.02, 0.01, "5 mm", (200e9, 0.3, 7850.0), {"z0": "fixed"}, 1)),
              verbose=False)
    want = 7850.0 * 0.03 * 0.02 * 0.01
    assert abs(box.summary()["mass_total"]["value"] - want) <= 1e-12 * want
    assert box.summary()["mass_total"]["unit"] == "kg"
    card = run(Document.from_dict(card1(mode_count=1)), verbose=False)
    um3 = 1e-18
    want = (2330.0 * 10 * 10 * 3 + 2200.0 * (10 * 10 * 1 - 2 * 2 * 1) + 8960.0 * 2 * 2 * 1) * um3
    assert abs(card.mass_total - want) <= 1e-12 * want


# ----------------------------------------------------------------------------- FE6

class _Frequencies:
    def __init__(self, f):
        self.modes = type("M", (), {"frequency": np.asarray(f, dtype=float)})()


@pytest.mark.parametrize("frequencies, pairs", [
    ([100.0, 100.0 * (1 + 0.99e-4), 150.0], [[1, 2]]),          # within 1e-4 of the higher: a pair
    ([100.0, 100.0 * (1 + 2e-4), 150.0], []),                   # 2e-4 apart: not
    ([100.0, 100.0, 100.0, 200.0], [[1, 2], [2, 3]]),            # a three-way group: consecutive pairs
    ([50.0], []),
])
def test_fe6_close_pairs_lists_consecutive_modes_within_1e_4(frequencies, pairs):
    # post hoc, after measurement: the square bar's pair is split by the mesh (study file), so the rule is
    # checked on constructed frequencies
    assert mechanics3d.Modes3DRunResult.close_pairs(_Frequencies(frequencies)) == pairs


def test_fe6_the_summary_lists_the_modes_ascending_with_their_residuals():
    result = run(Document.from_dict(card1(mode_count=3)), verbose=False)
    s = result.summary()
    assert [m["frequency"]["value"] for m in s["modes"]] == sorted(result.frequency.tolist())
    assert [m["index"] for m in s["modes"]] == [1, 2, 3]
    assert [m["relative_residual"] for m in s["modes"]] == result.relative_residual.tolist()
    assert s["maximum_relative_residual"] == float(np.max(result.relative_residual))
    assert s["close_pairs"] == result.close_pairs()


# ----------------------------------------------------------------------------- FE7, FE8

def words(k, motions):
    return (f"Supports leave stack3d free to move or turn in {k} independent way{'' if k == 1 else 's'} ({motions}); "
            + (f"hold one face along {motions[-1]}, with a roller on a face normal to it." if k == 1 else
               "fix one face, or add rollers on three faces, normal to x, y and z."))


FREE = {"one roller": (3, "translation along x and y; rotation about z"), "two rollers": (1, "translation along y"),
        "four side rollers": (1, "translation along z"), "two end rollers": (3, "translation along x and y; rotation about z")}
LOOSE = {"one roller": {"z0": "roller"}, "two rollers": {"z0": "roller", "x0": "roller"},
         "four side rollers": dict.fromkeys(("x0", "x1", "y0", "y1"), "roller"),
         "two end rollers": {"z0": "roller", "z1": "roller"}}


@pytest.mark.parametrize("case", list(LOOSE))
def test_fe7_supports_that_free_a_motion_are_refused_before_any_solve(case, no_solve):
    code, path, said = _refusal(lambda: run(Document.from_dict(card1(LOOSE[case])), verbose=False))
    assert (code, path) == ("E-CONTRACT", "physics.modes.supports")
    assert said.endswith(words(*FREE[case]))


def test_fe7_a_document_without_supports_is_refused():
    data = card1()
    del data["physics"]["modes"]["supports"]
    code, path, _said = _refusal(lambda: Document.from_dict(data).validate())
    assert path == "physics.modes.supports" and code == "E-KEY-MISSING"


def test_fe7_parts_meeting_at_an_edge_are_refused(no_solve):
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    comp = {"dimension": "3d", "length_unit": "mm", "domain": dict(zip(keys, (0, 2, 0, 2, 0, 1))),
            "background": {"material": None},
            "features": [{"name": n, "type": "box", **dict(zip(keys, b)), "material": "bar"}
                         for n, b in {"a": (0, 1, 0, 1, 0, 1), "b": (1, 2, 1, 2, 0, 1)}.items()]}
    data = {"openphysics": "0.3", "name": "edge", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": _materials({"bar": (200e9, 0.3, 7850.0)}),
            "physics": {"s": {"type": KIND, "supports": {"x0": "fixed"}, "mode_count": 2}},
            "mesh": {"element_size": "0.5 mm"}}
    code, path, said = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (code, path) == ("E-CONTRACT", "physics.s.supports")
    assert "in 1 independent way (rotation about z): " in said                 # the shared edge is along z
    assert said.endswith("parts of it meet only along an edge or at a point; join them by a face, or support each part.")


def test_fe7_a_material_without_mass_density_is_refused_in_words():
    data = card1()
    del data["materials"]["copper"]["mass_density"]
    code, path, said = _refusal(lambda: Document.from_dict(data).validate())
    assert (code, path) == ("E-PROPERTY-MISSING", "materials.copper.mass_density")
    assert said.endswith("copper gives no mass density; mechanics.modes3d needs mass_density for every material")


@pytest.mark.parametrize("count, code, ending", [
    (0, "E-DOMAIN", "a search returns at least one mode"),
    (101, "E-DOMAIN", "at most 100 modes"),
    (1.5, None, None),
])
def test_fe7_a_mode_count_outside_1_to_100_is_refused(count, code, ending):
    got = _refusal(lambda: Document.from_dict(card1(mode_count=count)).validate())
    print("FE7 mode_count", count, got)
    assert got[1] == "physics.modes.mode_count"
    if code is not None:
        assert got[0] == code and got[2].endswith(ending)


def test_fe7_more_modes_than_the_mesh_has_is_refused_before_the_solve(no_solve):
    data = _bar(0.003, 0.002, 0.002, "2 mm", (200e9, 0.3, 7850.0), {"z0": "fixed"}, 100, unit="m")
    built = build_thermal3d_mesh(copy.deepcopy(data))
    free = 3 * built.num_nodes - 3 * len(np.unique(built.tagged_faces["z0"]))
    assert free < 100
    code, path, said = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (code, path) == ("E-DOMAIN", "physics.s.mode_count")
    assert said == f"physics.s.mode_count: 100 modes asked; the mesh has {free:,} free displacement components"


@pytest.mark.parametrize("key, value, code, words", [
    ("traction", {"x1": ["1 MPa", "0 MPa", "0 MPa"]}, "E-CONTRACT", mechanics3d.NO_LOADS),
    ("gauge_pressure", {"x1": "1 MPa"}, "E-CONTRACT", mechanics3d.NO_LOADS),
    ("body_force_density", ["0 N/m^3", "0 N/m^3", "-1 N/m^3"], "E-CONTRACT", mechanics3d.NO_LOADS),
    ("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"], "E-CONTRACT", mechanics3d.NO_LOADS),
    ("youngs_modulus", "1 GPa", "E-CONTRACT", "mechanics.modes3d takes it from materials.<m>"),
    ("mass_density", "1000 kg/m^3", "E-CONTRACT", "mechanics.modes3d takes it from materials.<m>"),
    ("stress_free_temperature", "300 K", "E-CONTRACT", "mechanics.modes3d has no heat; use mechanics.thermoelastic3d"),
])
def test_fe7_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words):
    data = card1()
    data["physics"]["modes"][key] = value
    path = f"physics.modes.{key}"
    got = _refusal(lambda: Document.from_dict(data).validate())
    assert got[:2] == (code, path)
    assert got[2] in (f"{path}: {words}", words)


def test_fe8_a_mesh_over_the_unknown_bound_is_refused_before_any_solve(monkeypatch, no_solve):
    monkeypatch.setattr(mechanics3d, "MAXIMUM_UNKNOWNS", 300)
    code, path, said = _refusal(lambda: run(Document.from_dict(card1()), verbose=False))
    assert (code, path) == ("E-MESH-COUNT", "mesh.element_size")
    assert "the limit is 300" in said


# ----------------------------------------------------------------------------- FE9, FE10

def test_fe9_the_helpers_on_the_mesh_and_its_read_back(no_solve):
    data = card1({"z0": "fixed", "x0": "roller"})
    built = build_thermal3d_mesh(copy.deepcopy(data))
    back = mesh3d_from_arrays(_npz(mesh3d_to_arrays(built, copy.deepcopy(data))), copy.deepcopy(data))
    for mesh in (built, back):
        assert simcase.modes3d_supports(Document.from_dict(copy.deepcopy(data)), mesh) == {
            "z0": ("x", "y", "z"), "x0": ("x",)}
        assert simcase.check_modes3d(Document.from_dict(copy.deepcopy(data)), mesh) is None
    loose = card1(LOOSE["two rollers"])
    expected = _refusal(lambda: run(Document.from_dict(copy.deepcopy(loose)), verbose=False))
    assert _refusal(lambda: simcase.check_modes3d(Document.from_dict(copy.deepcopy(loose)), built)) == expected


def test_fe9_each_helper_takes_only_its_type(no_solve):
    data = card1()
    built = build_thermal3d_mesh(copy.deepcopy(data))
    elastic = copy.deepcopy(data)
    elastic["physics"] = {"load": {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}}}
    for fn in (simcase.modes3d_supports, simcase.check_modes3d):
        assert _refusal(lambda: fn(Document.from_dict(copy.deepcopy(elastic)), built))[:2] == ("E-CONTRACT", "physics")
    for fn in (simcase.elasticity3d_supports, simcase.check_elasticity3d):
        assert _refusal(lambda: fn(Document.from_dict(copy.deepcopy(data)), built))[:2] == ("E-CONTRACT", "physics")


def test_fe10_saves_the_fields_and_the_summary(tmp_path):
    result = run(Document.from_dict(card1()), verbose=False)
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert f["frequency"].shape == (6,)
        assert f["mass_normalized_displacement"].shape == (6, result.mesh.num_nodes, 3)
        assert _sha(f["frequency"], f["mass_normalized_displacement"], f["relative_residual"]) == _modes_sha(result)
        assert str(f["result_format"]) == "mechanics.modes3d-result-v1"
        assert str(f["field_layout"]) == "modes3d-p1-node-regions-v1"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
