# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.thermoelastic3d``: steady heat, then thermal stress, on a 3d component.

Pre-registered checks (fixed before implementation, 2026-11-29):

- TS1 (PR): ``model3d-via-stack.json``, the 3D view card ("Via in a layer stack, version 1 geometry"), plus
  solid mechanics, through ``simcase.run``, against the
  steady heat solve followed by ``solve_thermoelasticity_3d`` called directly: SHA-256 of u, sigma and
  the reactions identical; also on the ``mesh3d_from_arrays`` read-back.
- TS2 (PR): one material at a uniform 350 K, stress free at 300 K, rollers on x0, y0 and z0 (3-2-1),
  against u = alpha dT (x - x0): |u - u_ref| <= 1e-10 relative and |sigma| <= 1e-6 E alpha dT.
- TS3 (PR): the powered bar of docs/packages/galerkin/electrothermomechanical_3d.md as a source
  Q = 1000 W/m^3 (bar along z, k = 2, z0 at 300 K, z1 convecting at h = 20), nu = 0, rollers on the
  ends and the four sides, at three sizes, against the closed form written below: at the finest size
  stress <= 15 %, displacement <= 5 %, end forces <= 3 %, and the errors decreasing.
- TS4 (PR): four support sets that free a translation or a rotation, refused in words before any
  solve, 4/4; also a material without a thermal expansion coefficient and a Poisson ratio outside
  (-1, 0.5).
- TS5 (study, recorded only, no gate) is in ``test_mechanics_thermoelastic3d_study.py``.
"""

import copy
import functools
import hashlib
import io
import re

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.thermal3d  # noqa: E402
import galerkin.thermoelasticity3d  # noqa: E402
import simcase  # noqa: E402
from galerkin.thermal3d import solve_steady_heat_3d  # noqa: E402
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays,  # noqa: E402
                     run, solve_thermoelastic3d)

import model3d_fixtures as fx  # noqa: E402

KIND = "mechanics.thermoelastic3d"
CARD_MATERIALS = {  # SI values of the materials below: k W/(m K), E Pa, nu, alpha 1/K
    "silicon": (150.0, 170e9, 0.28, 2.6e-6),
    "silicon_dioxide": (1.4, 70e9, 0.17, 0.5e-6),
    "copper": (400.0, 120e9, 0.34, 17e-6),
}


def _materials(table):
    return {m: {"thermal_conductivity": f"{k} W/(m K)", "youngs_modulus": f"{e / 1e9:g} GPa", "poisson_ratio": nu,
                "linear_expansion_coefficient": f"{a * 1e6:g} ppm/K"} for m, (k, e, nu, a) in table.items()}


def card1(supports=None, size="40 um"):
    data = fx.card()
    data["name"] = "Via in a layer stack, thermal stress"
    data["mesh"] = {"element_size": size}
    data["materials"] = _materials(CARD_MATERIALS)
    data["physics"] = {"stress": {
        "type": KIND, "stress_free_temperature": "300 K",
        "prescribed_temperature": {"z0": "300 K"},
        "convection": {"z1": {"heat_transfer_coefficient": "1000 W/(m^2 K)", "ambient_temperature": "300 K"}},
        "heat_source_density": {"via": "1e15 W/m^3"},
        "supports": supports or {"z0": "fixed", "x0": "roller", "y0": "roller"}}}
    return data


@functools.lru_cache(maxsize=None)
def card1_run():
    """The run of card 1, solved once for the tests that read its values, its files and its counts."""
    return run(Document.from_dict(card1()), verbose=False)


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes())
    return h.hexdigest()


def _solid_sha(result):
    return _sha(result.displacement, result.stress, result.reaction_force)


def _npz(arrays):
    buf = io.BytesIO()
    np.savez(buf, **arrays)
    buf.seek(0)
    with np.load(buf, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


# ----------------------------------------------------------------------------- TS1

def _direct_card1(mesh):
    """model3d-via-stack.json, the 3D view card, solved directly from the galerkin mesh: heat, then
    solve_thermoelasticity_3d."""
    names = mesh.region_names
    material = {"silicon": "silicon", "silicon_dioxide": "silicon_dioxide", "via": "copper"}
    k, e, nu, alpha = ({r: CARD_MATERIALS[material[r]][i] for r in names} for i in range(4))
    z0 = np.unique(mesh.tagged_faces["z0"])
    heat = solve_steady_heat_3d(mesh, thermal_conductivity=k,
                                prescribed_temperature={int(n): 300.0 for n in z0},
                                heat_source_density={r: (1e15 if r == "via" else 0.0) for r in names},
                                convection={"z1": (1000.0, 300.0)})
    fixed = {(int(n), c): 0.0 for n in z0 for c in range(3)}
    fixed.update({(int(n), 0): 0.0 for n in np.unique(mesh.tagged_faces["x0"])})
    fixed.update({(int(n), 1): 0.0 for n in np.unique(mesh.tagged_faces["y0"])})
    solid = solve_thermoelasticity_3d(mesh, temperature=heat.temperature, stress_free_temperature=300.0,
                                      linear_expansion_coefficient=alpha, youngs_modulus=e, poisson_ratio=nu,
                                      prescribed_displacement=dict(sorted(fixed.items())))
    return heat, solid


def test_ts1_card1_run_equals_the_direct_solve_bit_for_bit_also_on_the_read_back():
    data = card1()
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert result.route == "meshloom"
    built = build_thermal3d_mesh(copy.deepcopy(data))
    heat, solid = _direct_card1(built.mesh)
    expected = _sha(solid.displacement, solid.stress, solid.reaction_force)
    assert _sha(heat.temperature) == _sha(result.temperature)
    assert _solid_sha(result) == expected
    on_mesh = solve_thermoelastic3d(Document.from_dict(copy.deepcopy(data)), built, verbose=False)
    assert _solid_sha(on_mesh) == expected
    back = mesh3d_from_arrays(_npz(mesh3d_to_arrays(built, copy.deepcopy(data))), copy.deepcopy(data))
    read_back = solve_thermoelastic3d(Document.from_dict(copy.deepcopy(data)), back, verbose=False)
    assert _solid_sha(read_back) == expected
    s1, s2 = result.summary(), read_back.summary()
    assert {k: v for k, v in s1.items() if k != "timing"} == {k: v for k, v in s2.items() if k != "timing"}
    print("TS1", expected)


def _traction_split(points, faces_by_key, reaction):
    """{key: integral over its faces of t}, where t is linear on the triangles of all the keys together and
    M t = r on their nodes (M the dense P1 boundary mass matrix): the consistent boundary traction."""
    tri = np.unique(np.sort(np.concatenate([np.asarray(f).reshape(-1, 3) for f in faces_by_key.values()]), axis=1),
                    axis=0)
    ids = np.unique(tri)
    where = {n: i for i, n in enumerate(ids.tolist())}
    mass = np.zeros((len(ids), len(ids)))
    for t in tri:
        p = points[t]
        area = 0.5 * np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0]))
        for a in range(3):
            for b in range(3):
                mass[where[int(t[a])], where[int(t[b])]] += area * (2.0 if a == b else 1.0) / 12.0
    t_nodal = np.zeros(len(points))
    t_nodal[ids] = np.linalg.solve(mass, np.asarray(reaction)[ids])
    out = {}
    for key, faces in faces_by_key.items():
        f = np.unique(np.sort(np.asarray(faces).reshape(-1, 3), axis=1), axis=0)
        p = points[f]
        area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        out[key] = float(np.sum(area / 3.0 * t_nodal[f].sum(axis=1)))
    return out


def test_ts1_summary_values_and_the_per_support_reactions():
    result = card1_run()
    s = result.summary()
    assert s["physics_type"] == KIND
    assert s["result_format"] == "mechanics.thermoelastic3d-result-v3"
    assert s["field_layout"] == "thermoelastic3d-p1-node-tet-regions-v1"
    u = np.linalg.norm(result.displacement, axis=1)
    i = int(np.argmax(u))
    assert s["maximum_displacement"] == {"value": float(u[i]), "unit": "m"}
    assert s["maximum_displacement_node"] == i
    assert s["maximum_displacement_position"] == {"unit": "m", "values": result.mesh.nodes[i].tolist()}
    # von Mises from the principal stresses (numpy's eigenvalues of each symmetric sigma), independently
    principal = np.linalg.eigvalsh(result.stress)
    s1, s2, s3 = principal[:, 0], principal[:, 1], principal[:, 2]
    vm = np.sqrt(((s1 - s2) ** 2 + (s2 - s3) ** 2 + (s3 - s1) ** 2) / 2)
    assert np.abs(result.von_mises_stress - vm).max() <= 1e-9 * vm.max()
    for j, r in enumerate(result.mesh.region_names):
        mine = result.von_mises_stress[result.mesh.regions == j]
        assert s["maximum_von_mises_stress_by_region"][r]["value"] == float(mine.max())
    # z0 (fixed) shares its edge with the rollers x0 (in x) and y0 (in y): each component is split by the
    # consistent boundary traction, recomputed here densely and independently of simcase
    reaction = result.reaction_force
    tags = result.mesh.tagged_faces
    axes = {"z0": (0, 1, 2), "x0": (0,), "y0": (1,)}
    want = {k: np.zeros(3) for k in axes}
    for c in range(3):
        keys = [k for k in axes if c in axes[k]]
        for k, v in _traction_split(result.mesh.nodes, {k: tags[k] for k in keys}, reaction[:, c]).items():
            want[k][c] = v
    got = s["reaction_force_by_support"]
    assert list(got) == ["z0", "x0", "y0"]
    for key, vector in want.items():
        assert got[key]["unit"] == "N"
        np.testing.assert_allclose(got[key]["values"], vector, rtol=1e-9, atol=1e-9 * np.abs(reaction).sum())
    assert got["x0"]["values"][1:] == [0.0, 0.0] and got["y0"]["values"][0::2] == [0.0, 0.0]
    total = np.sum([v["values"] for v in got.values()], axis=0)
    np.testing.assert_allclose(total, reaction.sum(axis=0), rtol=0, atol=1e-12 * np.abs(reaction).sum())
    # the heat values of thermal.steady3d, with the convective loss in the balance
    assert s["generated_heat_rate"]["value"] == pytest.approx(1e15 * 2e-6 * 2e-6 * 1e-6, rel=1e-9)
    assert s["relative_conservation_residual"]["value"] <= 1e-10
    assert s["outward_convective_heat_rate"]["value"] > 0


def test_ts1_saves_the_fields_and_the_summary(tmp_path):
    result = card1_run()
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        n, t = result.mesh.num_nodes, result.mesh.num_tets
        assert f["displacement"].shape == (n, 3)
        assert f["stress"].shape == f["strain"].shape == (t, 3, 3)
        assert f["von_mises_stress"].shape == (t,)
        assert f["reaction_force"].shape == (n, 3)
        assert _sha(f["displacement"], f["stress"], f["reaction_force"]) == _solid_sha(result)
        assert str(f["result_format"]) == "mechanics.thermoelastic3d-result-v3"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}


# ----------------------------------------------------------------------------- TS2

E2, NU2, ALPHA2, DT2 = 200e9, 0.3, 12e-6, 50.0
ONE = {"steel": (50.0, E2, NU2, ALPHA2)}


def _one_material(route):
    if route == "extrude":
        features = [{"name": "stack", "type": "layers", "z0": 1, "layers": [
            {"name": "a", "thickness": 2, "material": "steel"}]}]
        domain, background = (1, 4, 2, 4, 1, 3), None
    elif route == "meshloom":
        features = [{"name": "block", "type": "box", "xmin": 1, "xmax": 4, "ymin": 2, "ymax": 4, "zmin": 1,
                     "zmax": 3, "material": "steel"}, {"name": "core", "type": "box", "xmin": 2, "xmax": 3,
                                                       "ymin": 2.5, "ymax": 3.5, "zmin": 1.5, "zmax": 2.5,
                                                       "material": "steel"}]
        domain, background = (1, 4, 2, 4, 1, 3), None
    else:
        features = [{"name": "rod", "type": "cylinder", "cx": 2.5, "cy": 3, "r": 0.6, "zmin": 1, "zmax": 3,
                     "material": "steel"}]
        domain, background = (1, 4, 2, 4, 1, 3), "steel"
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    comp = {"dimension": "3d", "length_unit": "mm", "domain": dict(zip(keys, domain)),
            "background": {"material": background}, "features": features}
    tags = ("left", "bottom", "z0") if route == "extrude" else ("x0", "y0", "z0")
    return {"openphysics": "0.3", "name": "TS2", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": _materials(ONE),
            "physics": {"s": {"type": KIND, "stress_free_temperature": "300 K",
                              "prescribed_temperature": {tags[2]: "350 K"},
                              "supports": dict.fromkeys(tags, "roller")}},
            "mesh": {"element_size": "0.8 mm"}}


@pytest.mark.parametrize("route", ["extrude", "meshloom", "builder"])
def test_ts2_uniform_temperature_with_3_2_1_rollers_is_free_expansion(route):
    result = run(Document.from_dict(_one_material(route)), verbose=False)
    assert result.route == route
    np.testing.assert_array_equal(result.temperature, 350.0)
    x = result.mesh.nodes
    reference = ALPHA2 * DT2 * (x - x.min(axis=0))
    error = np.abs(result.displacement - reference).max() / np.abs(reference).max()
    stress = np.abs(result.stress).max() / (E2 * ALPHA2 * DT2)
    print("TS2", route, result.mesh.num_tets, error, stress)
    assert error <= 1e-10
    assert stress <= 1e-6


# ----------------------------------------------------------------------------- TS3

LENGTH, SIDE = 0.2, 0.05
Q, K3, H3, AMBIENT = 1000.0, 2.0, 20.0, 300.0
E3, ALPHA3 = 70e9, 12e-6
SIZES = ("50 mm", "25 mm", "12.5 mm")
# closed form (written here, independently of the solvers): -k theta'' = Q, theta(0) = 0,
# -k theta'(L) = h theta(L); theta(z) = b z - c z^2
CURV = Q / (2 * K3)
SLOPE = (Q * LENGTH + H3 * CURV * LENGTH ** 2) / (K3 + H3 * LENGTH)
MEAN_RISE = SLOPE * LENGTH / 2 - CURV * LENGTH ** 2 / 3
PEAK_RISE = SLOPE ** 2 / (4 * CURV)
AXIAL_STRESS = -E3 * ALPHA3 * MEAN_RISE                       # -2.8 MPa
END_FORCE = -AXIAL_STRESS * SIDE ** 2                          # 7 kN


def _axial_displacement(z):
    return ALPHA3 * (SLOPE * z ** 2 / 2 - CURV * z ** 3 / 3 - MEAN_RISE * z)


def _bar(size):
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": SIDE, "ymin": 0, "ymax": SIDE, "zmin": 0, "zmax": LENGTH},
            "background": {"material": None},
            "features": [{"name": "bar", "type": "layers", "z0": 0,
                          "layers": [{"name": "bar", "thickness": LENGTH, "material": "bar"}]}]}
    return {"openphysics": "0.3", "name": "powered bar", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": _materials({"bar": (K3, E3, 0.0, ALPHA3)}),
            "physics": {"s": {"type": KIND, "stress_free_temperature": "300 K",
                              "prescribed_temperature": {"z0": "300 K"},
                              "convection": {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)",
                                                    "ambient_temperature": "300 K"}},
                              "heat_source_density": "1000 W/m^3",
                              "supports": dict.fromkeys(("z0", "z1", "left", "right", "bottom", "top"),
                                                        "roller")}},
            "mesh": {"element_size": size}}


def test_ts3_the_powered_bar_converges_to_the_closed_form():
    extrema = np.roots([CURV, -SLOPE, MEAN_RISE])
    peak_u = np.max(np.abs(_axial_displacement(extrema[(extrema > 0) & (extrema < LENGTH)])))
    errors = {"stress": [], "displacement": [], "force": []}
    for size in SIZES:
        result = run(Document.from_dict(_bar(size)), verbose=False)
        mesh = result.mesh
        z = mesh.nodes[:, 2]
        cell_z = z[mesh.tets]
        mean_z2 = (cell_z.sum(axis=1) ** 2 + (cell_z ** 2).sum(axis=1)) / 20     # exact cell mean of z^2
        cell_rise = SLOPE * cell_z.mean(axis=1) - CURV * mean_z2
        strain = np.zeros_like(result.strain)
        strain[:, 2, 2] = ALPHA3 * (cell_rise - MEAN_RISE)
        stress = E3 * (strain - ALPHA3 * cell_rise[:, None, None] * np.eye(3))
        errors["stress"].append(np.abs(result.stress - stress).max() / abs(AXIAL_STRESS))
        errors["displacement"].append(np.abs(result.displacement[:, 2] - _axial_displacement(z)).max() / peak_u)
        forces = result.summary()["reaction_force_by_support"]
        f0, f1 = forces["z0"]["values"][2], forces["z1"]["values"][2]
        errors["force"].append(max(abs(f0 - END_FORCE), abs(f1 + END_FORCE)) / END_FORCE)
    print("TS3", {k: [float(f"{e:.4g}") for e in v] for k, v in errors.items()})
    for key in ("stress", "displacement", "force"):
        assert errors[key][2] < errors[key][1] < errors[key][0], key
    assert errors["stress"][-1] <= 0.15
    assert errors["displacement"][-1] <= 0.05
    assert errors["force"][-1] <= 0.03


# ----------------------------------------------------------------------------- TS4

def words(k, motions):
    """The one-body refusal with its count of independent free motions (6 - rank of the six rigid motions)
    and their names."""
    return (f"Supports leave stack3d free to move or turn in {k} independent way{'' if k == 1 else 's'} ({motions}); "
            + (f"hold one face along {motions[-1]}, with a roller on a face normal to it." if k == 1 else
               "fix one face, or add rollers on three faces, normal to x, y and z."))


FREE = {"one roller (x, y and a turn about z free)": (3, "translation along x and y; rotation about z"),
        "two rollers (y free)": (1, "translation along y"), "four side rollers (z free)": (1, "translation along z"),
        "two end rollers (x, y and a turn about z free)": (3, "translation along x and y; rotation about z")}
LOOSE = {
    "one roller (x, y and a turn about z free)": {"z0": "roller"},
    "two rollers (y free)": {"z0": "roller", "x0": "roller"},
    "four side rollers (z free)": dict.fromkeys(("x0", "x1", "y0", "y1"), "roller"),
    "two end rollers (x, y and a turn about z free)": {"z0": "roller", "z1": "roller"},
}


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", boom)
    monkeypatch.setattr(galerkin.thermoelasticity3d, "solve_thermoelasticity_3d", boom)


@pytest.mark.parametrize("case", list(LOOSE))
def test_ts4_supports_that_free_a_motion_are_refused_in_words_before_any_solve(case, no_solve):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(card1(LOOSE[case])), verbose=False)
    assert err.value.code == "E-CONTRACT"
    assert err.value.path == "physics.stress.supports"
    assert str(err.value).endswith(words(*FREE[case]))


def test_ts4_a_material_without_a_thermal_expansion_coefficient_is_refused_in_words():
    data = card1()
    del data["materials"]["copper"]["linear_expansion_coefficient"]
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    assert err.value.code == "E-PROPERTY-MISSING"
    assert err.value.path == "materials.copper.linear_expansion_coefficient"
    assert "copper gives no thermal expansion coefficient" in str(err.value)


@pytest.mark.parametrize("nu", [0.5, -1, 0.7, -1.5])
def test_ts4_a_poisson_ratio_outside_the_open_range_is_refused(nu):
    data = card1()
    data["materials"]["silicon"]["poisson_ratio"] = nu
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    assert err.value.code == "E-DOMAIN"
    assert err.value.path == "materials.silicon.poisson_ratio"


# ----------------------------------------------------------------------------- other refusals

NO_LOADS = "mechanics.thermoelastic3d does not take loads yet; the supports and the thermal strain are its only data"


@pytest.mark.parametrize("key, value, path, words", [
    ("prescribed_displacement", {"z0": {"x": "0 m"}}, "physics.stress.prescribed_displacement",
     'mechanics.thermoelastic3d takes supports: {boundary: "fixed" | "roller"}; prescribed_displacement is not taken '
     "yet, neither zero components nor a moving support"),
    ("traction", {"z1": ["1 MPa", "0 MPa", "0 MPa"]}, "physics.stress.traction", NO_LOADS),
    ("body_force_density", ["0 N/m^3", "0 N/m^3", "-1 N/m^3"], "physics.stress.body_force_density", NO_LOADS),
    ("youngs_modulus", "1 GPa", "physics.stress.youngs_modulus", "mechanics.thermoelastic3d takes it from materials.<m>"),
])
def test_keys_the_kind_does_not_take_are_refused_by_name(key, value, path, words):
    data = card1()
    data["physics"]["stress"][key] = value
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert err.value.path == path and err.value.code == "E-CONTRACT"
    assert len(errors) == 1 and errors[0].message == f"{path}: {words}"


def test_a_support_kind_other_than_fixed_or_roller_is_refused():
    with pytest.raises(DocumentError) as err:
        Document.from_dict(card1({"z0": "pinned"})).validate()
    assert err.value.path == "physics.stress.supports.z0"


def test_a_support_inside_the_body_is_refused_in_words():
    with pytest.raises(DocumentError) as err:
        Document.from_dict(card1({"z0": "fixed", "via.z0": "roller"})).validate()
    assert str(err.value).startswith("A support needs an outer face; via.z0 is inside")


def test_a_roller_on_a_curved_face_is_refused_in_words():
    data = _one_material("builder")
    comp = data["geometry"]["components"]["c"]
    comp["background"]["material"] = None
    comp["features"] = [{"name": "ball", "type": "sphere", "cx": 2.5, "cy": 3, "cz": 2, "r": 0.9,
                         "material": "steel"}]
    data["physics"]["s"]["supports"] = {"ball.surface": "roller"}
    data["physics"]["s"]["prescribed_temperature"] = {"ball.surface": "350 K"}
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert str(err.value).endswith("a roller needs one plane face normal to x, y or z; ball.surface is not one")


def test_a_document_without_supports_is_refused():
    data = card1()
    del data["physics"]["stress"]["supports"]
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    assert err.value.path == "physics.stress.supports"


def test_unnamed_faces_are_reported_as_traction_free_and_insulated():
    doc = Document.from_dict(card1())
    doc.validate()
    paths = {d.path for d in doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY"}
    assert {"physics.stress.supports.z1", "physics.stress.supports.x1", "physics.stress.supports.y1"} <= paths
    assert "physics.stress.supports.z0" not in paths
    assert {"physics.stress.inward_heat_flux.x0", "physics.stress.inward_heat_flux.y1"} <= paths


def test_a_flux_on_a_selection_that_is_not_a_tag_reaches_the_heat_solve():
    data = card1()
    data["physics"]["stress"]["inward_heat_flux"] = {"domain.z1": "1000 W/m^2"}
    del data["physics"]["stress"]["convection"]
    result = run(Document.from_dict(data), verbose=False)
    s = result.summary()
    assert s["outward_prescribed_heat_rate"]["value"] == pytest.approx(-1000 * 1e-10, rel=1e-9, abs=0)
    assert s["relative_conservation_residual"]["value"] <= 1e-10
    assert "selection:domain.z1" not in s["mesh"]["boundary_tags"]


# ----------------------------------------------------------------------------- the public support check

def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    return err.value.code, err.value.path, str(err.value)


def test_the_supports_give_the_components_each_holds_on_the_mesh_and_its_read_back():
    data = card1()
    built = build_thermal3d_mesh(copy.deepcopy(data))
    back = mesh3d_from_arrays(_npz(mesh3d_to_arrays(built, copy.deepcopy(data))), copy.deepcopy(data))
    expected = {"z0": ("x", "y", "z"), "x0": ("x",), "y0": ("y",)}
    for mesh in (built, back):
        held = simcase.thermoelastic3d_supports(Document.from_dict(copy.deepcopy(data)), mesh)
        assert held == expected and list(held) == ["z0", "x0", "y0"]
        assert simcase.check_thermoelastic3d_supports(Document.from_dict(copy.deepcopy(data)), mesh) is None
    assert simcase.thermoelastic3d_supports(copy.deepcopy(data), built) == expected     # a dict is read too
    one = card1({"z0": "roller", "x0": "fixed"})
    assert simcase.thermoelastic3d_supports(Document.from_dict(one), built) == {"z0": ("z",), "x0": ("x", "y", "z")}


@pytest.mark.parametrize("case", list(LOOSE))
def test_the_support_check_refuses_as_run_does_without_a_solve(case, no_solve):
    data = card1(LOOSE[case])
    built = build_thermal3d_mesh(copy.deepcopy(data))
    expected = _refusal(lambda: run(Document.from_dict(copy.deepcopy(data)), verbose=False))
    got = _refusal(lambda: simcase.check_thermoelastic3d_supports(Document.from_dict(copy.deepcopy(data)), built))
    assert got == expected
    assert got[0] == "E-CONTRACT" and got[1] == "physics.stress.supports" and got[2].endswith(words(*FREE[case]))
    assert len(simcase.thermoelastic3d_supports(Document.from_dict(copy.deepcopy(data)), built)) == len(LOOSE[case])


def test_a_curved_roller_is_refused_by_both_names_as_run_refuses_it(no_solve):
    data = _one_material("builder")
    comp = data["geometry"]["components"]["c"]
    comp["background"]["material"] = None
    comp["features"] = [{"name": "ball", "type": "sphere", "cx": 2.5, "cy": 3, "cz": 2, "r": 0.9,
                         "material": "steel"}]
    data["physics"]["s"]["supports"] = {"ball.surface": "roller"}
    data["physics"]["s"]["prescribed_temperature"] = {"ball.surface": "350 K"}
    built = build_thermal3d_mesh(copy.deepcopy(data))
    expected = _refusal(lambda: run(Document.from_dict(copy.deepcopy(data)), verbose=False))
    for fn in (simcase.thermoelastic3d_supports, simcase.check_thermoelastic3d_supports):
        assert _refusal(lambda: fn(Document.from_dict(copy.deepcopy(data)), built)) == expected


def test_the_support_check_takes_only_this_kind():
    data = card1()
    built = build_thermal3d_mesh(copy.deepcopy(data))
    heat = copy.deepcopy(data)
    heat["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}}
    for m in heat["materials"].values():
        for key in ("youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"):
            m.pop(key)
    for fn in (simcase.thermoelastic3d_supports, simcase.check_thermoelastic3d_supports):
        code, path, _ = _refusal(lambda: fn(Document.from_dict(copy.deepcopy(heat)), built))
        assert (code, path) == ("E-CONTRACT", "physics")


def test_a_support_that_selects_no_mesh_face_is_refused_by_both_names_as_run_refuses_it(monkeypatch, no_solve):
    # a validated name that selects no face of the mesh (made here by emptying x0's faces) is refused by
    # run, thermoelastic3d_supports and check_thermoelastic3d_supports with one code, path and message,
    # and printed with its path once
    import simcase.thermal3d_natural as nat
    from simcase.diagnostics import error_lines
    real = nat.selection_faces
    monkeypatch.setattr(nat, "selection_faces", lambda doc, mesh, built, key: real(doc, mesh, built, key)[:0]
                        if key == "x0" else real(doc, mesh, built, key))
    data = card1()
    built = build_thermal3d_mesh(copy.deepcopy(data))
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    expected = err.value.code, err.value.path, str(err.value)
    assert expected == ("E-SELECTION-UNKNOWN", "physics.stress.supports.x0", "selects no mesh face")
    assert error_lines(err.value.diagnostics) == [
        "physics.stress.supports.x0: selects no mesh face (E-SELECTION-UNKNOWN)"]
    for fn in (simcase.thermoelastic3d_supports, simcase.check_thermoelastic3d_supports):
        assert _refusal(lambda: fn(Document.from_dict(copy.deepcopy(data)), built)) == expected


# ----------------------------------------------------------------------------- bodies that meet at an edge or a point

def touch(k, motions):
    """The edge-or-point refusal with its count (6 x parts - rank): the number follows the rank, not the case."""
    return (f"Supports leave c free to move or turn in {k} independent way{'' if k == 1 else 's'} ({motions}): "
            "parts of it meet only along an edge or at a point; join them by a face, or support each part.")


def _boxes(boxes, supports, prescribed=None, domain=None):
    """One steel component of boxes (mm, background null): ``boxes`` {name: (xmin, xmax, ymin, ymax, zmin, zmax)}."""
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    lo = np.min([b[0::2] for b in boxes.values()], axis=0)
    hi = np.max([b[1::2] for b in boxes.values()], axis=0)
    bounds = domain or (lo[0], hi[0], lo[1], hi[1], lo[2], hi[2])
    comp = {"dimension": "3d", "length_unit": "mm", "domain": dict(zip(keys, map(float, bounds))),
            "background": {"material": None},
            "features": [{"name": n, "type": "box", **dict(zip(keys, map(float, b))), "material": "steel"}
                         for n, b in boxes.items()]}
    return {"openphysics": "0.3", "name": "touching bodies", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": _materials(ONE),
            "physics": {"s": {"type": KIND, "stress_free_temperature": "300 K",
                              "prescribed_temperature": prescribed or {"x0": "350 K"}, "supports": supports}},
            "mesh": {"element_size": "0.5 mm"}}


EDGE = {"a": (0, 1, 0, 1, 0, 1), "b": (1, 2, 1, 2, 0, 1)}            # touch along the edge x = 1, y = 1
CORNER = {"a": (0, 1, 0, 1, 0, 1), "b": (1, 2, 1, 2, 1, 2)}          # touch at the point (1, 1, 1)
CHAIN = {"p1": (0, 1, 1, 2, 0, 1), "p2": (1, 2, 0, 1, 0, 1), "p3": (2, 3, 1, 2, 1, 2)}   # edge, then corner


def _three_ways(data):
    """The refusal of run, of solve_thermoelastic3d on the built mesh and of check_thermoelastic3d_supports."""
    built = build_thermal3d_mesh(copy.deepcopy(data))
    return [_refusal(lambda: run(Document.from_dict(copy.deepcopy(data)), verbose=False)),
            _refusal(lambda: solve_thermoelastic3d(Document.from_dict(copy.deepcopy(data)), built, verbose=False)),
            _refusal(lambda: simcase.check_thermoelastic3d_supports(Document.from_dict(copy.deepcopy(data)), built))]


@pytest.mark.parametrize("case", ["edge", "corner", "chain"])
def test_bodies_that_meet_only_at_an_edge_or_a_point_are_refused_before_any_solve(case, no_solve):
    boxes, supports, prescribed = {"edge": (EDGE, {"x0": "fixed"}, None), "corner": (CORNER, {"x0": "fixed"}, None),
                                   "chain": (CHAIN, {"y0": "fixed"}, {"y0": "350 K"})}[case]
    turns = "rotation about x, y and z"         # the chain: a turn about the edge, three at the point
    free = {"edge": (1, "rotation about z"), "corner": (3, turns), "chain": (4, turns)}[case]
    for code, path, said in _three_ways(_boxes(boxes, supports, prescribed)):
        print(f"touch {case}: {code} {path} {said}")
        assert (code, path) == ("E-CONTRACT", "physics.s.supports")
        assert said.endswith(touch(*free))
        assert said.count("Supports leave") == 1                  # one deficit, reported once


@pytest.mark.parametrize("boxes", [EDGE, CORNER], ids=["edge", "corner"])
def test_a_touching_body_held_on_its_own_solves(boxes):
    result = run(Document.from_dict(_boxes(boxes, {"x0": "fixed", "y1": "fixed"})), verbose=False)
    assert np.isfinite(result.displacement).all() and result.maximum_displacement < 1e-4


def test_an_edge_contact_whose_rotation_a_roller_removes_solves():
    # b turns about the shared edge x = 1, y = 1 only; a roller on b's y1 face (u_y = 0) removes that turn
    touching = run(Document.from_dict(_boxes(EDGE, {"x0": "fixed", "y1": "roller"})), verbose=False)
    bridged = run(Document.from_dict(_boxes({**EDGE, "bridge": (0.5, 1.5, 0.5, 1.5, 0, 1)},
                                            {"x0": "fixed", "y1": "roller"})), verbose=False)
    print(f"edge + roller: max |u| {touching.maximum_displacement!r} m; with a face-connected bridge "
          f"{bridged.maximum_displacement!r} m (reported only)")
    assert np.isfinite(touching.displacement).all()


def test_two_bodies_joined_by_a_full_face_expand_freely():
    joined = {"a": (0, 1, 0, 1, 0, 1), "b": (1, 2, 0, 1, 0, 1)}
    result = run(Document.from_dict(_boxes(joined, dict.fromkeys(("x0", "y0", "z0"), "roller"),
                                           {"x0": "350 K"})), verbose=False)
    np.testing.assert_array_equal(result.temperature, 350.0)
    x = result.mesh.nodes
    reference = ALPHA2 * DT2 * (x - x.min(axis=0))
    assert np.abs(result.displacement - reference).max() / np.abs(reference).max() <= 1e-10
    assert np.abs(result.stress).max() / (E2 * ALPHA2 * DT2) <= 1e-6


# ----------------------------------------------------------------------------- separate bodies

SI = {"si": (150.0, 170e9, 0.28, 2.6e-6)}


def _gap(route, supports, prescribed, layers=(("substrate", 4), ("gap", 2), ("membrane", 1))):
    """Silicon bodies a void gap apart (um, 20 x 20 in plan): extrude-route layers (a layer named gap* is
    void), or meshloom-route boxes at the same levels."""
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    top = float(sum(t for _, t in layers))
    comp = {"dimension": "3d", "length_unit": "um", "domain": dict(zip(keys, (0.0, 20.0, 0.0, 20.0, 0.0, top))),
            "background": {"material": None}}
    if route == "extrude":
        comp["features"] = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": n, "thickness": t, "material": None if n.startswith("gap") else "si"} for n, t in layers]}]
    else:
        comp["features"], z = [], 0.0
        for n, t in layers:
            if not n.startswith("gap"):
                comp["features"].append({"name": n, "type": "box", **dict(zip(keys, (0.0, 20.0, 0.0, 20.0, z, z + t))),
                                         "material": "si"})
            z += t
    return {"openphysics": "0.3", "name": "separate bodies", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": _materials(SI),
            "physics": {"s": {"type": KIND, "stress_free_temperature": "300 K",
                              "prescribed_temperature": prescribed, "supports": supports}},
            "mesh": {"element_size": "4 um"}}


SIDE_FACE = {"extrude": "left", "meshloom": "x0"}     # a side face every body has
ANCHOR = ("physics.s.prescribed_temperature: membrane is a separate body with no fixed temperature and no "
          "convection, so its temperature is not set; give one of its faces a prescribed_temperature or a "
          "convection, or join it by a face to a body that has one.")


@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_a_separate_body_with_no_temperature_is_refused_by_name_before_any_solve(route, no_solve):
    data = _gap(route, {"z0": "fixed", SIDE_FACE[route]: "fixed"}, {"z0": "350 K"})
    built = build_thermal3d_mesh(copy.deepcopy(data))
    for code, path, words in (
            _refusal(lambda: run(Document.from_dict(copy.deepcopy(data)), verbose=False)),
            _refusal(lambda: solve_thermoelastic3d(Document.from_dict(copy.deepcopy(data)), built, verbose=False))):
        print(f"anchor {route}: {code} {path} {words}")
        assert (code, path, words) == ("E-CONTRACT", "physics.s.prescribed_temperature", ANCHOR)


@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_a_separate_body_with_its_own_temperature_solves(route):
    result = run(Document.from_dict(_gap(route, {"z0": "fixed", SIDE_FACE[route]: "fixed"},
                                         {"z0": "350 K", "z1": "350 K"})), verbose=False)
    assert np.isfinite(result.displacement).all() and result.maximum_displacement > 0


def test_several_separate_bodies_are_named_together():
    data = _gap("extrude", {"left": "fixed"}, {"z0": "350 K"},
                layers=(("substrate", 4), ("gap", 2), ("membrane", 1), ("gap2", 2), ("lid", 1)))
    assert _refusal(lambda: run(Document.from_dict(data), verbose=False)) == (
        "E-CONTRACT", "physics.s.prescribed_temperature",
        "physics.s.prescribed_temperature: membrane and lid are separate bodies with no fixed temperature and no "
        "convection, so their temperature is not set; give each one a face with a prescribed_temperature or a "
        "convection, or join each by a face to a body that has one.")


def test_a_body_of_several_regions_is_named_by_them():
    data = _boxes({"base": (0, 1, 0, 1, 0, 1), "membrane": (0, 1, 0, 1, 1.5, 2), "cap": (0, 1, 0, 1, 2, 2.5)},
                  {"x0": "fixed"}, {"z0": "350 K"})
    code, path, words = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (code, path) == ("E-CONTRACT", "physics.s.prescribed_temperature")
    assert words.startswith("physics.s.prescribed_temperature: the body of membrane and cap is a separate body ")


def test_a_convection_anchors_a_body_only_with_a_positive_coefficient():
    import simcase.mechanics3d as m3
    import simcase.thermal3d as t3
    data = _gap("meshloom", {"z0": "fixed", "x0": "fixed"}, {"z0": "350 K"})
    doc = Document.from_dict(data)
    doc.validate()
    built = build_thermal3d_mesh(copy.deepcopy(data))
    mesh = built.mesh
    fixed, _by_key = t3.prescribed_nodes(doc, mesh, built)
    for h, loose in ((1.0, []), (0.0, ["membrane"])):
        assert t3.unanchored_bodies(doc, mesh, "meshloom", fixed, {"z1": (h, 300.0)},
                                    lambda tag: mesh.tagged_faces[tag]) == loose


@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_supports_that_leave_a_separate_body_free_name_it(route, no_solve):
    said = ("Supports leave membrane, a separate body of c, free to move or turn in 6 independent ways "
            "(translation along x, y and z; rotation about x, y and z); fix one of its faces, or add rollers on three of its faces, normal to x, y and z.")
    for code, path, got in _three_ways(_gap(route, {"z0": "fixed"}, {"z0": "350 K", "z1": "350 K"})):
        assert (code, path, got) == ("E-CONTRACT", "physics.s.supports", said)


def _solid_with(monkeypatch, change):
    """Wrap galerkin's elastic solve so that the result it hands to the kind is changed by ``change``."""
    import copy as _copy
    real = galerkin.thermoelasticity3d.solve_thermoelasticity_3d

    def wrapped(*args, **kwargs):
        result = _copy.copy(real(*args, **kwargs))
        change(result)
        return result
    monkeypatch.setattr(galerkin.thermoelasticity3d, "solve_thermoelasticity_3d", wrapped)


def test_the_backstop_refuses_a_solve_whose_free_residual_is_out_of_balance(monkeypatch):
    """The backstop's mechanics, deterministic on every BLAS core: the solve's own result is taken; the same
    result with an out-of-balance force of 1e-6 of the thermal load's scale at a free component (what a
    wrong displacement leaves) is refused with the code, path and words."""
    import simcase.mechanics3d as m3
    data = _boxes({"a": (0, 1, 0, 1, 0, 1)}, {"z0": "fixed"})
    taken = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert m3.free_residual_ratio(taken.solid, _held(taken), m3.load_scale(
        taken.mesh, taken.temperature, m3.mechanics_inputs(taken.doc, taken.mesh, {}))) <= m3.RESIDUAL_TOLERANCE
    free = int(np.setdiff1d(np.arange(taken.mesh.num_nodes), taken.arrays()["prescribed_node_ids"])[0])

    def unbalance(result):
        mech = m3.mechanics_inputs(taken.doc, taken.mesh, {})
        residual = np.array(result.residual_force, dtype=float)
        residual[free, 0] += 1e-6 * m3.load_scale(taken.mesh, taken.temperature, mech)
        object.__setattr__(result, "residual_force", residual)
    _solid_with(monkeypatch, unbalance)
    code, path, words = _refusal(lambda: run(Document.from_dict(copy.deepcopy(data)), verbose=False))
    assert (code, path) == ("E-CONTRACT", "physics.s")
    assert ILL.fullmatch(words), words
    assert "(free residual 1e-06 of the load)" in words


def _held(result):
    a = result.arrays()
    return dict.fromkeys(zip(a["prescribed_node_ids"].tolist(), a["prescribed_components"].tolist()), 0.0)


def test_a_singular_system_past_the_rank_rule_is_refused_or_solved_to_the_tolerance_report_only(monkeypatch):
    """Report only: with the rank rule switched off, the edge-contact document's stiffness is singular. LU
    with a tiny pivot may return one of its solutions with a small residual: on OpenBLAS's SkylakeX core
    the backstop refuses it (free residual about 0.47 of the load), on Haswell and Zen a result comes back
    with a residual near 1e-14. The rank rule is what refuses free motions; this test asserts only that
    the outcome is a refusal or a result within the tolerance, never which, and prints it."""
    import os
    import simcase.mechanics3d as m3
    monkeypatch.setattr(m3, "check_rigid_motions", lambda doc, mesh, fixed, route: None)
    core = os.environ.get("OPENBLAS_CORETYPE", "default")
    try:
        result = run(Document.from_dict(_boxes(EDGE, {"x0": "fixed"})), verbose=False)
    except DocumentError as err:
        print(f"singular past the rank rule, core {core}: refused {err.code} {err.path} {err}")
        assert (err.code, err.path) == ("E-CONTRACT", "physics.s")
        return
    ratio = m3.free_residual_ratio(result.solid, _held(result), m3.load_scale(
        result.mesh, result.temperature, m3.mechanics_inputs(result.doc, result.mesh, {})))
    print(f"singular past the rank rule, core {core}: result, free residual {ratio:.3g} of the load")
    assert ratio <= m3.RESIDUAL_TOLERANCE


@pytest.mark.parametrize("case", ["no rise", "no expansion"])
def test_with_no_thermal_load_the_backstop_takes_an_exact_zero(case):
    # the scale is exactly 0 (T = T0 everywhere, or alpha = 0 in every region): u = 0 is returned and the
    # free residual must then be exactly 0 (the ratio is not used); a nonzero residual would be refused
    import simcase.mechanics3d as m3
    data = _boxes({"a": (0, 1, 0, 1, 0, 1)}, {"z0": "fixed"}, {"x0": "300 K" if case == "no rise" else "350 K"})
    if case == "no expansion":
        data["materials"]["steel"]["linear_expansion_coefficient"] = "0 1/K"
    result = run(Document.from_dict(data), verbose=False)
    mech = m3.mechanics_inputs(result.doc, result.mesh, {})
    assert m3.load_scale(result.mesh, result.temperature, mech) == 0.0
    assert np.all(result.displacement == 0.0) and np.all(result.stress == 0.0)
    assert m3.free_residual_ratio(result.solid, dict.fromkeys(zip(result.arrays()["prescribed_node_ids"].tolist(),
                                                                   result.arrays()["prescribed_components"].tolist()), 0.0),
                                  0.0) == 0.0
def test_the_support_check_passes_a_body_without_temperature_that_run_refuses(no_solve):
    # the check covers size and supports only; run also refuses a body whose temperature nothing sets
    data = _gap("extrude", {"z0": "fixed", "left": "fixed"}, {"z0": "350 K"})
    built = build_thermal3d_mesh(copy.deepcopy(data))
    assert simcase.check_thermoelastic3d_supports(Document.from_dict(copy.deepcopy(data)), built) is None
    assert _refusal(lambda: run(Document.from_dict(copy.deepcopy(data)), verbose=False)) == (
        "E-CONTRACT", "physics.s.prescribed_temperature", ANCHOR)


@pytest.mark.parametrize("case", ["heat source 1e300 W/m^3", "expansion 1e300 1/K"])
def test_a_result_out_of_floating_point_range_is_refused_coded_and_nothing_nonfinite_is_returned(case):
    data = card1()
    if case.startswith("heat"):
        data["physics"]["stress"]["heat_source_density"] = {"via": "1e300 W/m^3"}
    else:
        data["materials"]["copper"]["linear_expansion_coefficient"] = "1e300 1/K"
    code, path, words = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    print(f"nonfinite, {case}: {code} {path} {words}")
    assert (code, path) == ("E-DOMAIN", "physics.stress")
    assert words.startswith("physics.stress: the ")
    assert "not finite" in words


# ----------------------------------------------------------------------------- the constants, each by a case

def test_the_rank_tolerance_holds_a_rotation_held_by_a_lever_of_1e_7_of_the_size(monkeypatch):
    """RIGID_RANK_TOLERANCE = 1e-9 by a case it judges correctly that a tolerance 1e3 larger would not: a
    10 mm cube held at all three components of two corners on the x axis, which leaves the turn about that
    axis to one node held in z at 1e-7 of the size from it (the smallest singular value of the six motions,
    on coordinates scaled by the size, is about 1e-7). The supports hold it, and it is taken; at 1e-6 it
    would be refused. A move downward (1e-12) is not caught by this case: a truly free motion gives singular
    values near 1e-16, far below any tolerance, so no cheap case separates 1e-9 from a smaller one."""
    from types import SimpleNamespace
    from scipy.spatial import Delaunay
    from galerkin.mesh3d import Mesh3D
    import simcase.mechanics3d as m3
    size = 1e-2
    corners = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], dtype=float)
    nodes = np.vstack([corners, [[0.5, 1e-7, 0.0]]]) * size
    mesh = Mesh3D(nodes, Delaunay(nodes).simplices)
    near = len(nodes) - 1
    fixed = {**{(0, c): 0.0 for c in range(3)}, **{(4, c): 0.0 for c in range(3)}, (near, 2): 0.0}
    assert np.allclose(nodes[4], [size, 0, 0])
    doc = SimpleNamespace(si={"physics": {"s": {}}}, component=SimpleNamespace(name="c"))
    assert m3.check_rigid_motions(doc, mesh, fixed, "meshloom") is None
    monkeypatch.setattr(m3, "RIGID_RANK_TOLERANCE", 1e-6)
    with pytest.raises(DocumentError):
        m3.check_rigid_motions(doc, mesh, fixed, "meshloom")


def _strip(length, thickness):
    """A two-layer cantilever strip, 0.2 mm wide, its two layers each half the thickness (mm), held at its
    left end, its z0 face at 301 K and stress free at 300 K, at 0.2 mm (one element through each layer)."""
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": length, "ymin": 0, "ymax": 0.2, "zmin": 0, "zmax": thickness},
            "background": {"material": None},
            "features": [{"name": "strip", "type": "layers", "z0": 0, "layers": [
                {"name": "lower", "thickness": thickness / 2, "material": "a"},
                {"name": "upper", "thickness": thickness / 2, "material": "b"}]}]}
    return {"openphysics": "0.3", "name": "strip", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": _materials({"a": (10.0, 200e9, 0.3, 12e-6), "b": (10.0, 70e9, 0.33, 23e-6)}),
            "physics": {"s": {"type": KIND, "stress_free_temperature": "300 K",
                              "prescribed_temperature": {"z0": "301 K"}, "supports": {"left": "fixed"}}},
            "mesh": {"element_size": "0.2 mm"}}


ILL = re.compile(r"physics\.s: the elastic system is too ill-conditioned to solve accurately \(free residual "
                 r"[0-9.e+-]+ of the load\); the supports hold the body\. A part much longer than it is thick, or "
                 r"very thin layers, cause this: make the part shorter or thicker, or its layers thicker\.")


def test_the_residual_tolerance_by_a_refused_and_an_accepted_strip_each_10x_from_it():
    """RESIDUAL_TOLERANCE = 1e-8 by two strips at least 10x from the line under every CPU setting measured
    (OpenBLAS kernels Haswell and Zen, numpy without X86_V4 or X86_V3 dispatch): 360 x 0.2 x 0.01 mm
    (L/t 36,000), free residual 2.7e-7 to 8.2e-7 of the load, refused; 40 x 0.2 x 0.1 mm (L/t 400),
    7.6e-11 to 1.2e-10, solved. A tolerance of 1e-6 accepts the first, one of 1e-10 refuses the second."""
    code, path, words = _refusal(lambda: run(Document.from_dict(_strip(360, 0.01)), verbose=False))
    print(f"ill-conditioned: {code} {path} {words}")
    assert (code, path) == ("E-CONTRACT", "physics.s")
    assert ILL.fullmatch(words), words
    result = run(Document.from_dict(_strip(40, 0.1)), verbose=False)
    assert np.isfinite(result.displacement).all() and result.maximum_displacement > 0


@pytest.mark.parametrize("alpha", [1e-5, -1e-5])
def test_the_load_scale_is_3k_alpha_rise_times_the_volume_to_the_two_thirds(alpha):
    from galerkin.mesh3d import Mesh3D
    import simcase.mechanics3d as m3
    nodes = 2.0 * np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)     # V = 8/6
    mesh = Mesh3D(nodes, [[0, 1, 2, 3]], regions=np.zeros(1, dtype=int), region_names=["r"])
    mech = {"youngs_modulus": {"r": 200e9}, "poisson_ratio": {"r": 0.25},
            "linear_expansion_coefficient": {"r": alpha}, "stress_free_temperature": 300.0}
    # 200e9 / (1 - 2 x 0.25) x |alpha| x 10 K x (8/6)^(2/3): a contracting material loads as much
    assert m3.load_scale(mesh, np.full(4, 310.0), mech) == pytest.approx(48456549.1421904, rel=1e-13)


@pytest.mark.parametrize("material, k", [("silicon", "1e300"), ("silicon", "1e-300"), ("silicon_dioxide", "1e300"),
                                         ("copper", "1e300")])
def test_a_heat_solve_that_fails_reaches_run_coded_with_its_sentence(material, k):
    data = card1()
    data["materials"][material]["thermal_conductivity"] = f"{k} W/(m K)"
    code, path, words = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    print(f"heat solve, {material} k {k}: {code} {path} {words}")
    assert (code, path) == ("E-CONTRACT", "physics.stress")
    assert words.startswith("physics.stress: the steady heat solve failed: ")


def test_an_elastic_solve_that_fails_reaches_run_coded_with_its_sentence(monkeypatch):
    def refuse(*args, **kwargs):
        raise ValueError("an injected refusal of the elastic solve")
    monkeypatch.setattr(galerkin.thermoelasticity3d, "solve_thermoelasticity_3d", refuse)
    assert _refusal(lambda: run(Document.from_dict(card1()), verbose=False)) == (
        "E-CONTRACT", "physics.stress",
        "physics.stress: the elastic solve failed: an injected refusal of the elastic solve")


def test_a_thermal_strain_out_of_range_is_refused_before_the_elastic_solve_without_a_warning(monkeypatch):
    """The pre-check on the thermal load refuses alpha = 1e300 before galerkin sees it: no solver call and no
    RuntimeWarning (without it, the elastic solve overflows, warns, and the result check refuses after)."""
    import warnings
    calls = []
    monkeypatch.setattr(galerkin.thermoelasticity3d, "solve_thermoelasticity_3d",
                        lambda *a, **k: calls.append(1))
    data = card1()
    data["materials"]["copper"]["linear_expansion_coefficient"] = "1e300 1/K"
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        assert _refusal(lambda: run(Document.from_dict(data), verbose=False))[:2] == ("E-DOMAIN", "physics.stress")
    assert calls == []


@pytest.mark.parametrize("offset, taken", [(0.0, True), (1e-12, True), (1e-6, False)],
                         ids=["plane", "within 1e-9 of the extent", "1e-6 of the extent off the plane"])
def test_a_roller_face_is_one_plane_to_within_its_tolerance(offset, taken):
    """PLANE_TOLERANCE = 1e-9 of the extent on both sides: two triangles normal to x, the second shifted
    along x by ``offset`` of the extent, are one plane face or are refused. A tolerance of 1e-1 would take
    the 1e-6 case."""
    from types import SimpleNamespace
    import simcase.mechanics3d as m3
    nodes = np.array([[0, 0, 0], [0, 1, 0], [0, 0, 1], [0, 1, 1], [1, 0, 0]], dtype=float)
    nodes[3, 0] = offset
    mesh = SimpleNamespace(nodes=nodes)
    faces = np.array([[0, 1, 2], [3, 2, 1]])
    if taken:
        assert m3._roller_axis(None, mesh, faces, "physics.s.supports.x0", "x0") == 0
    else:
        with pytest.raises(DocumentError, match="a roller needs one plane face normal to x, y or z; x0 is not one"):
            m3._roller_axis(None, mesh, faces, "physics.s.supports.x0", "x0")


def test_a_slightly_tilted_roller_face_is_refused():
    """A face whose normal leans 1e-3 rad off x (1 - cos = 5e-7, above 1e-9) is not normal to x."""
    from types import SimpleNamespace
    import simcase.mechanics3d as m3
    t = 1e-3
    nodes = np.array([[0, 0, 0], [t, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=float)
    with pytest.raises(DocumentError, match="x0 is not one"):
        m3._roller_axis(None, SimpleNamespace(nodes=nodes), np.array([[0, 1, 2]]), "physics.s.supports.x0", "x0")


def test_a_2d_component_and_a_study_other_than_single_are_refused():
    data = _boxes({"a": (0, 1, 0, 1, 0, 1)}, {"z0": "fixed"})
    flat = copy.deepcopy(data)
    flat["geometry"]["components"]["c"]["dimension"] = "2d"
    assert _refusal(lambda: Document.from_dict(flat).validate())[:2] == (
        "E-CONTRACT", "geometry.components.c.dimension")
    assert "takes a 3d component; 2d regions take mechanics.thermoelastic2d" in _refusal(
        lambda: Document.from_dict(flat).validate())[2]
    sweep = copy.deepcopy(data)
    sweep["study"] = {"type": "sweep"}
    code, path, words = _refusal(lambda: Document.from_dict(sweep).validate())
    assert (code, path) == ("E-CONTRACT", "study.type"), (code, path, words)


def test_a_convection_with_no_coefficient_does_not_set_a_temperature():
    """h = 0 anchors nothing: a document whose only thermal condition is such a convection is refused."""
    data = _boxes({"a": (0, 1, 0, 1, 0, 1)}, {"z0": "fixed"})
    p = data["physics"]["s"]
    del p["prescribed_temperature"]
    p["convection"] = {"z1": {"heat_transfer_coefficient": "0 W/(m^2 K)", "ambient_temperature": "350 K"}}
    code, path, words = _refusal(lambda: Document.from_dict(data).validate())
    assert (code, path) == ("E-KEY-MISSING", "physics.s.prescribed_temperature")
    assert "steady heat needs a prescribed temperature on an outer face or a positive convection coefficient" in words


def test_two_fixed_temperatures_sharing_nodes_split_their_edge_in_either_order():
    """z0 and x0 share their edge's nodes: the heat rates split the edge (result format v2,
    docs/packages/simcase/thermal_steady3d.md), so they add up to the total reaction and do not depend
    on the key order."""
    def rates_of(prescribed):
        data = _boxes({"a": (0, 1, 0, 1, 0, 1)}, {"z0": "fixed"}, prescribed)
        data["physics"]["s"]["heat_source_density"] = "1e6 W/m^3"   # a heat flow, so the reactions are not 0
        result = run(Document.from_dict(data), verbose=False)
        return result, result.heat_rates_by_boundary()
    result, rates = rates_of({"z0": "350 K", "x0": "350 K"})
    _, swapped = rates_of({"x0": "350 K", "z0": "350 K"})
    reaction = np.asarray(result.heat.reaction_heat_rate)
    z0, x0 = (set(result.by_key[k].tolist()) for k in ("z0", "x0"))
    assert z0 & x0                                              # the shared edge
    assert list(rates) == ["z0", "x0"] and list(swapped) == ["x0", "z0"]
    assert swapped == rates                                     # the same values, to the last bit
    assert sum(rates.values()) == pytest.approx(float(reaction[sorted(z0 | x0)].sum()), rel=1e-12)
    assert result.summary()["result_format"] == "mechanics.thermoelastic3d-result-v3"


# ----------------------------------------------------------------------------- the size bound

def test_the_size_bound_refuses_above_its_limit_on_every_route_before_any_solve(monkeypatch, no_solve):
    import simcase.mechanics3d as m3
    for route in ("extrude", "meshloom", "builder"):
        data = _one_material(route)
        built = build_thermal3d_mesh(copy.deepcopy(data))
        n = int(getattr(built, "mesh", built).num_nodes)
        monkeypatch.setattr(m3, "MAXIMUM_UNKNOWNS", 3 * n - 1)
        words = (f"mesh.element_size: {n:,} nodes × 3 = {3 * n:,} displacement unknowns; the limit is {3 * n - 1:,}. "
                 "Use a larger mesh.element_size; the elastic solve's memory and time grow quickly with size and "
                 "depend on shape.")
        for code, path, message in (_refusal(lambda: run(Document.from_dict(copy.deepcopy(data)), verbose=False)),
                                    _refusal(lambda: solve_thermoelastic3d(Document.from_dict(copy.deepcopy(data)),
                                                                           built, verbose=False)),
                                    _refusal(lambda: simcase.check_thermoelastic3d_supports(
                                        Document.from_dict(copy.deepcopy(data)), built))):
            assert (code, path) == ("E-MESH-COUNT", "mesh.element_size"), route
            assert words in message, message


def test_the_size_limit_is_1_500_000_unknowns_by_the_size_check_alone():
    """MAXIMUM_UNKNOWNS by the real constant (the only place its digits are typed): 500,000 nodes (1,500,000
    unknowns) are taken and 500,001 nodes (1,500,003) refused, through check_size alone, nothing meshed or
    solved. These are exact counts, not measurements: memory and time are in the docs only."""
    from types import SimpleNamespace
    import simcase.mechanics3d as m3
    assert m3.check_size(SimpleNamespace(num_nodes=500_000)) is None
    with pytest.raises(DocumentError) as err:
        m3.check_size(SimpleNamespace(num_nodes=500_001))
    assert (err.value.code, err.value.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert str(err.value).startswith("mesh.element_size: 500,001 nodes × 3 = 1,500,003 displacement unknowns; the "
                                     "limit is 1,500,000.")


def test_the_size_bound_takes_a_mesh_at_its_limit(monkeypatch):
    import simcase.mechanics3d as m3
    data = _one_material("extrude")
    built = build_thermal3d_mesh(copy.deepcopy(data))
    monkeypatch.setattr(m3, "MAXIMUM_UNKNOWNS", 3 * int(built.num_nodes))
    assert np.isfinite(run(Document.from_dict(copy.deepcopy(data)), verbose=False).displacement).all()



# ----------------------------------------------------------------------------- a temperature below 0 K

def test_a_steady_temperature_below_zero_kelvin_is_refused_before_the_elastic_solve(monkeypatch):
    calls = []
    for module, name in ((galerkin.thermal3d, "solve_steady_heat_3d"),
                         (galerkin.thermoelasticity3d, "solve_thermoelasticity_3d")):
        real = getattr(module, name)

        def counted(*args, _real=real, _name=name, **kwargs):
            calls.append(_name)
            return _real(*args, **kwargs)
        monkeypatch.setattr(module, name, counted)
    data = card1()
    data["physics"]["stress"].pop("convection")
    data["physics"]["stress"]["inward_heat_flux"] = {"z1": "-1e11 W/m^2"}
    code, path, words = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    print(f"below 0 K: {code} {path} {words} {calls}")
    assert (code, path) == ("E-DOMAIN", "physics.stress")
    assert words.startswith("physics.stress: the steady temperature falls to ") and words.endswith(
        " K, below 0 K; check the heat flux, sources and convection")
    assert calls == ["solve_steady_heat_3d"]


def test_the_summary_counts_say_which_nodes_are_held_for_heat_and_which_components_for_the_solid():
    result = card1_run()
    summary, arrays = result.summary(), result.arrays()
    assert "prescribed_nodes" not in summary
    assert summary["thermal_prescribed_nodes"] == len(arrays["thermal_prescribed_node_ids"]) == 49
    assert summary["prescribed_dofs"] == len(arrays["prescribed_node_ids"]) == len(arrays["prescribed_components"]) == 208


# ----------------------------------------------------------------------------- TS6

E6, NU6, ALPHA6, DT6, SIDE6 = 200e9, 0.3, 12e-6, 50.0, 10e-3


def _ts6(route):
    """A 10 mm steel cube at a uniform 350 K, stress free at 300 K, rollers on x0, x1, y0, y1 and z0."""
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    box = dict(zip(keys, (0, 10, 0, 10, 0, 10)))
    if route == "extrude":
        features = [{"name": "cube", "type": "layers", "z0": 0, "layers": [{"name": "cube", "thickness": 10,
                                                                           "material": "steel"}]}]
        tags = {"x0": "left", "x1": "right", "y0": "bottom", "y1": "top", "z0": "z0"}
    else:
        features = [{"name": "cube", "type": "box", **box, "material": "steel"}]
        tags = {t: t for t in ("x0", "x1", "y0", "y1", "z0")}
    comp = {"dimension": "3d", "length_unit": "mm", "domain": box, "background": {"material": None},
            "features": features}
    return {"openphysics": "0.3", "name": "TS6", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": _materials({"steel": (50.0, E6, NU6, ALPHA6)}),
            "physics": {"s": {"type": KIND, "stress_free_temperature": "300 K",
                              "prescribed_temperature": {tags["x0"]: "350 K"},
                              "supports": {tags[t]: "roller" for t in ("x0", "x1", "y0", "y1", "z0")}}},
            "mesh": {"element_size": "2.5 mm"}}, tags


@pytest.mark.parametrize("route", ["extrude", "meshloom"])
def test_ts6_a_cube_held_on_five_sides_matches_the_closed_form_with_poisson_coupling(route):
    """TS6 (PR, pre-registered 2026-11-29): nu = 0.3 against the closed form
    sigma_xx = sigma_yy = -E alpha dT / (1 - nu), sigma_zz = shear = 0, eps_zz = alpha dT (1 + nu) / (1 - nu),
    von Mises = E alpha dT / (1 - nu), reactions +-|sigma| A on x0/x1 and y0/y1; each <= 1e-9 relative."""
    data, tags = _ts6(route)
    result = run(Document.from_dict(data), verbose=False)
    np.testing.assert_array_equal(result.temperature, 350.0)
    sxx = -E6 * ALPHA6 * DT6 / (1 - NU6)
    want = np.diag([sxx, sxx, 0.0])
    stress_error = np.abs(result.stress - want).max() / abs(sxx)
    ezz = ALPHA6 * DT6 * (1 + NU6) / (1 - NU6)
    strain_error = np.abs(result.strain[:, 2, 2] - ezz).max() / ezz
    vm_error = np.abs(result.von_mises_stress - abs(sxx)).max() / abs(sxx)
    force = -sxx * SIDE6 ** 2
    got = result.reaction_force_by_support()
    reactions = {"x0": (0, force), "x1": (0, -force), "y0": (1, force), "y1": (1, -force)}
    force_error = max(abs(got[tags[k]][c] - f) / force for k, (c, f) in reactions.items())
    print("TS6", route, result.mesh.num_tets, stress_error, strain_error, vm_error, force_error)
    assert stress_error <= 1e-9
    assert strain_error <= 1e-9
    assert vm_error <= 1e-9
    assert force_error <= 1e-9


# ----------------------------------------------------------------------------- default-boundary notes by faces

def _notes(data):
    doc = Document.from_dict(data)
    doc.validate()
    return sorted((d.path, d.message) for d in doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY")


def test_a_face_named_by_a_selection_or_provenance_name_is_not_reported_unsupported_or_insulated():
    # a box whose every condition names its face by provenance (domain.z0, domain.z1), not by tag
    data = _boxes({"a": (0, 1, 0, 1, 0, 1)}, {"domain.z0": "fixed"}, {"domain.z0": "350 K"})
    data["physics"]["s"]["inward_heat_flux"] = {"domain.z1": "1 W/m^2"}
    notes = _notes(data)
    print("notes", notes)
    paths = {p for p, _m in notes}
    for tag in ("z0", "z1"):
        assert f"physics.s.inward_heat_flux.{tag}" not in paths
    assert "physics.s.supports.z0" not in paths
    for tag in ("x0", "x1", "y0", "y1"):
        assert f"physics.s.inward_heat_flux.{tag}" in paths and f"physics.s.supports.{tag}" in paths
    assert "physics.s.supports.z1" in paths


def test_tag_named_documents_keep_their_default_boundary_notes():
    import test_mechanics_thermoelastic3d_study as s5
    expected = {
        "card1": [("physics.stress.inward_heat_flux.x0", "boundary 'x0' has no thermal condition: it is insulated"),
                  ("physics.stress.inward_heat_flux.x1", "boundary 'x1' has no thermal condition: it is insulated"),
                  ("physics.stress.inward_heat_flux.y0", "boundary 'y0' has no thermal condition: it is insulated"),
                  ("physics.stress.inward_heat_flux.y1", "boundary 'y1' has no thermal condition: it is insulated"),
                  ("physics.stress.supports.x1", "boundary 'x1' has no support: it is traction free"),
                  ("physics.stress.supports.y1", "boundary 'y1' has no support: it is traction free"),
                  ("physics.stress.supports.z1", "boundary 'z1' has no support: it is traction free")]}
    assert _notes(card1()) == expected["card1"]
    strip = _notes(s5.strip("0.4 mm"))
    print("strip notes", strip)
    # patch.z0 is part of z0: z0 is partly supported, with the plan's face count, and not listed as unsupported
    assert ("physics.s.supports.z0", "boundary 'z0' is partly supported: 1 of 2 faces have no support; they are "
            "traction free") in strip
    assert ("physics.s.supports.z0", "boundary 'z0' has no support: it is traction free") not in strip


def test_the_shared_default_boundary_count_counts_the_plan_s_faces_by_route():
    from simcase import thermal3d as t3
    strip = Document.from_dict(__import__("test_mechanics_thermoelastic3d_study").strip("0.4 mm"))
    strip.validate()
    plan = t3._plan(strip)
    got = t3.default_boundaries(plan, strip.component, ["patch.z0", "x0"], "physics.s.supports")
    assert got["z0"] == (1, 2) and got["x0"] == (0, got["x0"][1]) and got["z1"][0] == got["z1"][1] > 0
    extrude = Document.from_dict(_one_material("extrude"))
    extrude.validate()
    plan = t3._plan(extrude)
    assert t3.default_boundaries(plan, extrude.component, ["left"], "w") == {t: (0 if t == "left" else 1, 1)
                                                                            for t in plan.tags}


# ----------------------------------------------------------------------------- I-THIN-LAYER on the extrude route

def _thin(kind):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 5, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 1.1},
            "background": {"material": None},
            "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                {"name": "steel", "thickness": 1, "material": "steel"},
                {"name": "copper", "thickness": 0.1, "material": "copper"}]}]}
    materials = _materials({"steel": (50.0, 200e9, 0.3, 12e-6), "copper": (400.0, 120e9, 0.34, 17e-6)})
    physics = {"type": kind, "prescribed_temperature": {"z0": "350 K"}}
    if kind == KIND:
        physics.update({"stress_free_temperature": "300 K", "supports": {"z0": "fixed"}})
    else:
        materials = {m: {"thermal_conductivity": v["thermal_conductivity"]} for m, v in materials.items()}
    return {"openphysics": "0.3", "name": "thin layer", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": materials, "physics": {"s": physics}, "mesh": {"element_size": "0.5 mm"}}


def test_the_extrude_route_reports_a_thin_layer_as_thermal_steady3d_does():
    mine = run(Document.from_dict(_thin(KIND)), verbose=False).doc.diagnostics
    heat = run(Document.from_dict(_thin("thermal.steady3d")), verbose=False).doc.diagnostics
    codes = sorted({d.code for d in mine})
    print("thin layer codes", codes)
    assert codes == ["I-DEFAULT-BOUNDARY", "I-STRESS-UNBOUNDED", "I-THIN-LAYER"]
    thin = [(d.code, d.path, d.message) for d in mine if d.code == "I-THIN-LAYER"]
    assert thin == [(d.code, d.path, d.message) for d in heat if d.code == "I-THIN-LAYER"] and thin


# ----------------------------------------------------------------------------- heat conditions that overlap

def _heat_case(case):
    data = card1()
    p = data["physics"]["stress"]
    if case == "convection on the fixed face":
        p["convection"] = {"z0": p["convection"]["z1"]}
    elif case == "flux on the fixed face":
        p.pop("convection")
        p["inward_heat_flux"] = {"z0": "1 W/m^2"}
    elif case == "flux on a face fixed by another name":
        p.pop("convection")
        p["prescribed_temperature"] = {"domain.z1": "300 K"}
        p["inward_heat_flux"] = {"z1": "1 W/m^2"}
    elif case == "two names on one face":
        p.pop("convection")
        p["inward_heat_flux"] = {"z1": "1 W/m^2", "domain.z1": "1 W/m^2"}
    else:                                            # a void bottom layer on the extrude route: z0 holds no face
        data = _one_material("extrude")
        data["geometry"]["components"]["c"]["features"][0]["layers"] = [
            {"name": "gap", "thickness": 0.5, "material": None}, {"name": "a", "thickness": 1.5, "material": "steel"}]
        data["physics"]["s"]["prescribed_temperature"] = {"top": "350 K"}
        data["physics"]["s"]["convection"] = {"z0": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                    "ambient_temperature": "300 K"}}
        data["physics"]["s"]["supports"] = {"left": "fixed"}
    return data


HEAT_REFUSALS = {
    "convection on the fixed face": ("E-CONTRACT", "physics.stress.convection.z0",
                                     "physics.stress.convection.z0: z0 has a fixed temperature; a convection cannot act "
                                     "on a fully prescribed-temperature face"),
    "flux on the fixed face": ("E-CONTRACT", "physics.stress.inward_heat_flux.z0",
                               "physics.stress.inward_heat_flux.z0: z0 has a fixed temperature; a heat flux cannot act "
                               "on a fully prescribed-temperature face"),
    "flux on a face fixed by another name": ("E-CONTRACT", "physics.stress.inward_heat_flux.z1",
                                             "physics.stress.inward_heat_flux.z1: z1 names faces that domain.z1 holds at a "
                                             "fixed temperature; a heat flux cannot act on a fully prescribed-temperature face"),
    "two names on one face": ("E-CONTRACT", "physics.stress.inward_heat_flux.domain.z1",
                              "z1 and domain.z1 share faces; give each outer face one heat flux or convection key."),
    "a name with no face": ("E-SELECTION-UNKNOWN", "physics.s.convection.z0", "selects no mesh face"),
}


@pytest.mark.parametrize("case", list(HEAT_REFUSALS))
def test_heat_conditions_that_overlap_or_select_nothing_are_refused_coded_before_any_solve(case, no_solve):
    code, path, words = _refusal(lambda: run(Document.from_dict(_heat_case(case)), verbose=False))
    print(f"heat {case}: {code} {path} {words}")
    want = HEAT_REFUSALS[case]
    assert (code, path) == want[:2]
    assert words.endswith(want[2])
