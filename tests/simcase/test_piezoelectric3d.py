# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``piezoelectric.static3d``: 3D static piezoelectricity of a supported 3d component (kind ``piezoelectric3d``).

The type connects a document to ``galerkin.piezoelectric3d.solve_piezoelectric_3d``; the engine's physics is
checked by its own tests. Checks registered before implementation (2026-12-15):

- D1: the shipped example through ``simcase.run`` against the engine called directly on the same mesh with
  arguments this test builds itself: SHA-256 of displacement, potential, stress, flux density and electrode
  charges identical; also ``solve_piezoelectric3d`` on the ``mesh3d_from_arrays`` read-back.
- D2: (a) the body in metres and in millimetres within 1e-10; (b) the same values in other units ("0.1 kV",
  tensors in MPa) bit for bit; (c) voltage x 2 and a traction x 2 double the fields within 1e-12.
- D3: refusals with their code and path before any solve.
- D4: a laterally rolled plate (thickness mode) through the document path against refsol.thickness_mode, exact
  in P1: <= 1e-10.
- D5: the saved files (arrays, units).
Report only (asked on review, not a judgement): the example's tip deflection against the 1D series-bimorph
formula delta = (3/2) d31 V L^2 / t^2 (Smits, Dalke and Cooney, Sensors and Actuators A 28 (1991) 41-61, a
cantilever beam in plane stress); the 3d plate differs by its width, the clamp and the P1 mesh in bending.
"""
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import epsilon_0

import galerkin.piezoelectric3d
from galerkin.piezoelectric3d import solve_piezoelectric_3d
from refsol.piezoelectric import thickness_mode
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_piezoelectric3d, mesh3d_from_arrays,
                     mesh3d_to_arrays, piezoelectric3d_supports, run, solve_piezoelectric3d)

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "piezoelectric_bimorph.json"
KIND = "piezoelectric.static3d"
PATH = "physics.bimorph"


def bimorph(**physics):
    """The shipped document on the 0.5 mm linear mesh it had when these checks were registered; it is shipped on 1 mm at element_order 2."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    entry = data["physics"]["bimorph"]
    data["mesh"]["element_size"] = "0.5 mm"
    del entry["element_order"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def in_metres(data):
    comp = data["geometry"]["components"]["bimorph"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    for layer in comp["features"][0]["layers"]:
        layer["thickness"] = layer["thickness"] / 1000
    data["mesh"]["element_size"] = "0.0005 m"
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a)).tobytes())
    return h.hexdigest()


def _result_sha(r):
    s = r.solid
    return _sha(s.displacement, s.electric_potential, s.stress, s.electric_flux_density,
                np.array([s.charge[k] for k in sorted(s.charge)]))


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.piezoelectric3d, "solve_piezoelectric_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(bimorph()), verbose=False)


def _materials(data):
    """The engine's material tables by region (a region is named after its material), built here from the
    document's numbers (GPa and C/m^2)."""
    out = {"elasticity_tensor": {}, "piezoelectric_stress_coefficient": {}, "relative_permittivity": {}}
    for name, m in data["materials"].items():
        out["elasticity_tensor"][name] = np.array(m["elasticity_tensor"]["values"], float).reshape(6, 6) * 1e9
        out["piezoelectric_stress_coefficient"][name] = np.array(
            m["piezoelectric_stress_coefficient"]["values"], float).reshape(3, 6)
        out["relative_permittivity"][name] = np.array(m["relative_permittivity"]["values"], float).reshape(3, 3)
    return out


# ----------------------------------------------------------------------------- D1

def test_d1_the_example_equals_the_direct_solve_bit_for_bit_also_on_the_read_back(example):
    data = bimorph()
    mesh = build_thermal3d_mesh(data)
    held = np.unique(np.asarray(mesh.tagged_faces["left"]))
    materials = _materials(data)
    assert sorted(materials["elasticity_tensor"]) == sorted(mesh.region_names)
    direct = solve_piezoelectric_3d(
        mesh, **materials, prescribed_displacement={int(n): (0.0, 0.0, 0.0) for n in held},
        electrodes={"z0": (np.unique(np.asarray(mesh.tagged_faces["z0"])), 0.0),
                    "z1": (np.unique(np.asarray(mesh.tagged_faces["z1"])), 100.0)})
    assert _result_sha(example) == _sha(direct.displacement, direct.electric_potential, direct.stress,
                                        direct.electric_flux_density, np.array([direct.charge["z0"],
                                                                                direct.charge["z1"]]))
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert _result_sha(solve_piezoelectric3d(Document.from_dict(bimorph()), back, verbose=False)) == \
        _result_sha(example)


# ----------------------------------------------------------------------------- D2

def test_d2a_the_same_body_in_metres_gives_the_same_response(example):
    metres = run(Document.from_dict(in_metres(bimorph())), verbose=False)
    for a, b in ((example.displacement, metres.displacement), (example.electric_potential, metres.electric_potential)):
        assert np.max(np.abs(np.asarray(b) - np.asarray(a))) <= 1e-10 * np.max(np.abs(a))
    q, r = np.array([example.charge[k] for k in ("z0", "z1")]), np.array([metres.charge[k] for k in ("z0", "z1")])
    assert np.max(np.abs(r - q)) <= 1e-10 * np.max(np.abs(q))


def test_d2b_other_units_give_the_same_result_bit_for_bit(example):
    data = bimorph(electric_potential={"z0": "0 kV", "z1": "0.1 kV"})
    for m in data["materials"].values():
        m["elasticity_tensor"] = {"unit": "MPa", "values": [v * 1000 for v in m["elasticity_tensor"]["values"]]}
    assert _result_sha(run(Document.from_dict(data), verbose=False)) == _result_sha(example)


def test_d2c_twice_the_voltage_and_the_load_double_the_fields():
    once = run(Document.from_dict(bimorph(traction={"right": ["0 Pa", "0 Pa", "-1 kPa"]})), verbose=False)
    twice = run(Document.from_dict(bimorph(electric_potential={"z0": "0 V", "z1": "200 V"},
                                           traction={"right": ["0 Pa", "0 Pa", "-2 kPa"]})), verbose=False)
    for a, b in ((once.displacement, twice.displacement), (once.electric_potential, twice.electric_potential),
                 (once.solid.stress, twice.solid.stress)):
        a, b = np.asarray(a), np.asarray(b)
        assert np.max(np.abs(b - 2 * a)) <= 1e-12 * np.max(np.abs(2 * a))


# ----------------------------------------------------------------------------- D3

REFUSED = [
    ("prescribed_displacement", {"left": ["0 m", "0 m", "0 m"]}, "E-CONTRACT", "supports"),
    ("frequency", "1 kHz", "E-CONTRACT", "static"),
    ("mode_count", 3, "E-CONTRACT", "static"),
    ("youngs_modulus", "70 GPa", "E-CONTRACT", "full tensors"),
    ("plane", "strain", "E-CONTRACT", "2D key"),
    ("stress_free_temperature", "293.15 K", "E-CONTRACT", "no heat"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_d3_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(bimorph(**{key: value})))
    assert (err.code, err.path) == (code, f"{PATH}.{key}")
    assert words in str(err)


def _material(data, key, value):
    data["materials"]["pzt4_poled_up"][key] = value
    return data


def _values(n):
    return {"unit": "GPa", "values": [1.0] * n}


@pytest.mark.parametrize("change,code,path", [
    (lambda d: _material(d, "elasticity_tensor", _values(35)), "E-VALUE-FORM", "elasticity_tensor"),
    (lambda d: _material(d, "elasticity_tensor", {"unit": "GPa", "values": [float(i) for i in range(36)]}),
     "E-DOMAIN", "elasticity_tensor"),
    (lambda d: _material(d, "relative_permittivity", {"values": [-1.0, 0, 0, 0, 1, 0, 0, 0, 1]}), "E-DOMAIN",
     "relative_permittivity"),
    (lambda d: _material(d, "piezoelectric_stress_coefficient", {"unit": "C/m^2", "values": [0.0] * 17}),
     "E-VALUE-FORM", "piezoelectric_stress_coefficient"),
], ids=["35-values", "non-symmetric", "indefinite-permittivity", "17-piezo-values"])
def test_d3_bad_material_tensors_are_refused_at_their_path(change, code, path, no_solve):
    err = _refusal(lambda: Document.from_dict(change(bimorph())).validate())
    assert (err.code, err.path) == (code, f"materials.pzt4_poled_up.{path}")


def test_d3_a_missing_tensor_is_refused(no_solve):
    data = bimorph()
    del data["materials"]["pzt4_poled_up"]["elasticity_tensor"]
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.pzt4_poled_up.elasticity_tensor")


def test_d3_a_permittivity_tensor_is_refused_for_other_types(no_solve):
    data = json.loads((EXAMPLE.parent / "harmonic_plate.json").read_text(encoding="utf-8"))
    data["materials"]["aluminium"]["relative_permittivity"] = {"values": [1.0] * 9}
    err = _refusal(lambda: Document.from_dict(data))
    assert err.code == "E-VALUE-FORM" and err.path == "materials.aluminium.relative_permittivity"


@pytest.mark.parametrize("physics,code,path", [
    (dict(supports=None), "E-KEY-MISSING", f"{PATH}.supports"),
    (dict(electric_potential={}), "E-KEY-MISSING", f"{PATH}.electric_potential"),
    (dict(electric_potential={"z0": "0 V", "nowhere": "1 V"}), "E-SELECTION-UNKNOWN",
     f"{PATH}.electric_potential.nowhere"),
    (dict(floating_electrodes=["z1"]), "E-CONTRACT", f"{PATH}.floating_electrodes[0]"),
    (dict(surface_charge_density={"z1": "1e-5 C/m^2"}), "E-CONTRACT", f"{PATH}.surface_charge_density.z1"),
], ids=["no-supports", "no-voltage", "unknown-boundary", "voltage-and-floating", "charge-on-electrode"])
def test_d3_physics_refusals(physics, code, path, no_solve):
    err = _refusal(lambda: Document.from_dict(bimorph(**physics)).validate())
    assert (err.code, err.path) == (code, path)


def test_d3_study_and_plots(no_solve):
    data = bimorph()
    data["results"]["plots"] = True
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-CONTRACT", "results.plots")
    data = bimorph()
    data["study"] = {"type": "sweep", "parameter": "x", "values": [1, 2]}
    with pytest.raises(DocumentError):
        Document.from_dict(data).validate()


def test_d3_a_rigid_motion_is_refused_before_the_solve(no_solve):
    err = _refusal(lambda: run(Document.from_dict(bimorph(supports={"z0": "roller"})), verbose=False))
    assert err.path.startswith(PATH)


def test_d3_the_helpers(no_solve):
    data = bimorph()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert piezoelectric3d_supports(data, back) == {"left": ("x", "y", "z")}
    assert check_piezoelectric3d(data, back) is None


# ----------------------------------------------------------------------------- D4

def _plate():
    data = bimorph()
    comp = data["geometry"]["components"]["bimorph"]
    comp["domain"] = {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5}
    comp["features"][0]["layers"] = [{"name": "plate", "thickness": 0.5, "material": "pzt4_poled_up"}]
    del data["materials"]["pzt4_poled_down"]
    data["physics"]["bimorph"] = {"type": KIND, "supports": {"z0": "fixed", "left": "roller", "right": "roller",
                                                             "bottom": "roller", "top": "roller"},
                                  "electric_potential": {"z0": "0 V", "z1": "100 V"}}
    data["mesh"]["element_size"] = "0.25 mm"
    return data


def test_d4_the_thickness_mode_through_the_document_path():
    r = run(Document.from_dict(_plate()), verbose=False)
    mat = _materials(bimorph())
    material = dict(elasticity_tensor=mat["elasticity_tensor"]["pzt4_poled_up"],
                    piezoelectric_stress_coefficient=mat["piezoelectric_stress_coefficient"]["pzt4_poled_up"],
                    relative_permittivity=mat["relative_permittivity"]["pzt4_poled_up"])
    z = r.mesh.nodes[:, 2]
    ref = thickness_mode(z, **material, thickness=0.5e-3, kind="voltage", electric_potential=100.0)
    u = np.asarray(r.displacement)
    assert np.max(np.abs(u[:, 2] - ref.displacement)) <= 1e-10 * np.max(np.abs(ref.displacement))
    assert np.max(np.abs(np.asarray(r.electric_potential) - ref.electric_potential)) <= 1e-10 * 100
    q = 1e-6 * ref.surface_charge_density
    assert abs(r.charge["z1"] - q) <= 1e-10 * abs(q)


# ----------------------------------------------------------------------------- D5

def test_d5_saves_the_fields_and_the_summary(example, tmp_path):
    out = example.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert _sha(f["displacement"]) == _sha(example.displacement)
        assert _sha(f["electric_potential"]) == _sha(example.electric_potential)
        assert f["stress"].shape == (example.mesh.num_tets, 9)
        assert f["electric_flux_density"].shape == (example.mesh.num_tets, 3)
        assert str(f["result_format"]) == "piezoelectric.static3d-result-v1"
        assert str(f["field_layout"]) == "piezoelectric3d-p1-node-tet-regions-v1"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == KIND
    assert summary["electrode_charge"]["z1"] == {"value": example.charge["z1"], "unit": "C"}
    assert summary["electrode_potential"]["z1"] == {"value": 100.0, "unit": "V"}
    assert summary["reaction_force_by_support"]["left"]["unit"] == "N"


# ----------------------------------------------------------------------------- report

def test_report_tip_deflection_against_the_1d_series_bimorph(example, record_property):
    """Report only: |delta| = (3/2) |d31| V L^2 / t^2 with d31 = (e s^E)_31 of the lower layer; the sign of the
    deflection follows the poling convention of the layers and is reported, not compared."""
    mat = _materials(bimorph())
    c, e = mat["elasticity_tensor"]["pzt4_poled_up"], mat["piezoelectric_stress_coefficient"]["pzt4_poled_up"]
    d31 = (e @ np.linalg.inv(c))[2, 0]
    L, t, V = 20e-3, 1e-3, 100.0
    formula = 1.5 * d31 * V * L ** 2 / t ** 2
    x = example.mesh.nodes
    tip = np.isclose(x[:, 0], L)
    fe = float(np.mean(np.asarray(example.displacement)[tip, 2]))
    record_property("report", dict(fe_tip=fe, formula=float(formula), magnitude_ratio=abs(fe / float(formula)),
                                   d31=float(d31)))
    assert np.isfinite(fe) and fe != 0.0


def _locking(result):
    return [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]


def test_a_bimorph_on_few_elements_says_it_is_too_stiff(example):
    """2 elements through the thickness: 0.61 of the beam formula (the report above)."""
    [found] = _locking(example)
    assert found.path == "mesh.element_size" and "strain energy is about 39 % off" in found.message and found.acknowledged is None
    [accepted] = _locking(run(Document.from_dict(bimorph(accept={"W-P1-LOCKING": "a sketch"})), verbose=False))
    assert accepted.acknowledged == "a sketch"


def test_a_layer_on_a_soft_plate_is_reported_although_most_energy_is_even():
    """The upper layer passive, 3 GPa, and of a permittivity that leaves it no voltage: the lower one stretches evenly, the pair bends 0.58
    of what it should."""
    data = bimorph()
    shear, first = 3.0/2.7, 0.35*3.0/(1.35*0.3)
    tensor = np.diag([2*shear]*3 + [shear]*3)
    tensor[:3, :3] += first
    data["materials"]["pzt4_poled_down"] = {"elasticity_tensor": {"unit": "GPa", "values": tensor.ravel().tolist()},
                                            "piezoelectric_stress_coefficient": {"unit": "C/m^2", "values": [0]*18},
                                            "relative_permittivity": {"values": (1e6*np.eye(3)).ravel().tolist()}}
    [found] = _locking(run(Document.from_dict(data), verbose=False))
    energy, uneven = (float(part.split(" %")[0]) for part in found.message.split("about ")[1:3])
    assert energy < 4 and uneven > 20 and "without the even strain" in found.message
    data["physics"]["bimorph"]["element_order"] = 2
    data["mesh"]["element_size"] = "1 mm"
    assert not _locking(run(Document.from_dict(data), verbose=False))


def test_the_shipped_bimorph_deflects_as_a_resolved_one():
    """6.87 um, extrapolated from four meshes; the linear mesh it was shipped on gave 4.50 um."""
    r = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False)
    tip = np.isclose(r.node_coordinates[:, 0], 20e-3)
    assert abs(r.displacement[tip, 2].mean()) == pytest.approx(6.87e-6, rel=0.015) and not _locking(r)


def test_a_plate_that_only_thickens_says_nothing():
    """The thickness mode of D4, exact on linear tetrahedra; its material is strained evenly and stressed only by its supports."""
    assert not _locking(run(Document.from_dict(_plate()), verbose=False))


def test_a_single_strip_that_turns_sideways_is_reported():
    """100 V stretch it by 97 nm; on 2 linear elements its end moves 29 nm sideways as well, and 1 nm
    on a fine second-order one."""
    data = _plate()
    comp = data["geometry"]["components"]["bimorph"]
    comp["domain"] = {"xmin": 0, "xmax": 8, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1}
    comp["features"][0]["layers"] = [{"name": "plate", "thickness": 1, "material": "pzt4_poled_up"}]
    data["mesh"]["element_size"] = "0.5 mm"
    data["physics"]["bimorph"]["supports"] = {"left": "fixed"}

    def end(order):
        data["physics"]["bimorph"]["element_order"] = order
        r = run(Document.from_dict(data), verbose=False)
        return r, r.displacement[np.isclose(r.node_coordinates[:, 0], 8e-3)].mean(axis=0)

    (linear, coarse), (quadratic, right) = end(1), end(2)
    assert abs(coarse[2]) > 0.25*abs(coarse[0]) and abs(right[2]) < 0.05*abs(right[0]) and coarse[0] == pytest.approx(right[0], rel=0.03)
    [found] = _locking(linear)
    assert "turn sideways" in found.message and not _locking(quadratic)


# ----------------------------------------------------------------------------- E2, element_order 2 (registered 2026-12-24)

def _second_order(data, size):
    [entry] = data["physics"].values()
    entry["element_order"] = 2
    data["mesh"]["element_size"] = size
    return data


def test_e2_the_document_equals_the_direct_second_order_solve(tmp_path):
    from galerkin import QuadraticMesh3D
    data = _second_order(bimorph(), "1.5 mm")
    r = run(Document.from_dict(data), verbose=False)
    mesh = build_thermal3d_mesh(data)
    direct = solve_piezoelectric_3d(mesh, **_materials(data), prescribed_displacement={"left": (0.0, 0.0, 0.0)},
                                    electrodes={"z0": ("z0", 0.0), "z1": ("z1", 100.0)}, element_order=2)
    for mine, theirs in ((r.displacement, direct.displacement), (r.electric_potential, direct.electric_potential),
                         (r.solid.stress, direct.stress), (r.charge["z1"], direct.charge["z1"])):
        assert np.max(np.abs(np.asarray(mine) - theirs)) <= 1e-10*np.max(np.abs(theirs))
    assert not _locking(r)
    nodes = QuadraticMesh3D(mesh).num_nodes
    out = r.save(tmp_path / "out")
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["element_order"] == 2 and summary["mesh"]["quadratic_nodes"] == nodes
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert str(f["field_layout"]) == "piezoelectric3d-p2-node-tet-regions-v1"
        assert f["node_coordinates"].shape == f["displacement"].shape == (nodes, 3) and f["tetrahedra"].shape[1] == 10
    reaction = r.reaction_force_by_support()["left"]
    assert np.max(np.abs(reaction)) <= 1e-8*np.abs(r.solid.reaction_force).sum()


def test_e2_the_thickness_mode():
    r = run(Document.from_dict(_second_order(_plate(), "0.5 mm")), verbose=False)
    mat = _materials(bimorph())
    ref = thickness_mode(r.node_coordinates[:, 2], **{k: v["pzt4_poled_up"] for k, v in mat.items()}, thickness=0.5e-3,
                         kind="voltage", electric_potential=100.0)
    assert np.max(np.abs(r.displacement[:, 2] - ref.displacement)) <= 1e-10*np.max(np.abs(ref.displacement))
    assert np.max(np.abs(r.electric_potential - ref.electric_potential)) <= 1e-10*100


def test_e2_a_mesh_above_the_bound_is_refused_before_the_solve(no_solve):
    error = _refusal(lambda: run(Document.from_dict(_second_order(bimorph(), "0.4 mm")), verbose=False))
    assert error.code == "E-MESH-COUNT" and "76,000" in str(error)


@pytest.mark.parametrize("even, ratio", [(1, 0.90), (1000, 0.996)])
def test_e2_the_beam_formula_holds_where_its_field_is_even(even, ratio):
    """A bimorph as wide as it is thick. The formula leaves out that the bending strain makes the field vary through a layer, which stiffens
    it; a permittivity 1000 times larger keeps the field even."""
    data = _second_order(bimorph(), "0.5 mm")
    data["geometry"]["components"]["bimorph"]["domain"]["ymax"] = 1
    for material in data["materials"].values():
        values = material["relative_permittivity"]["values"]
        material["relative_permittivity"]["values"] = [even*v for v in values]
    r = run(Document.from_dict(data), verbose=False)
    mat = _materials(bimorph())
    d31 = (mat["piezoelectric_stress_coefficient"]["pzt4_poled_up"] @ np.linalg.inv(mat["elasticity_tensor"]["pzt4_poled_up"]))[2, 0]
    tip = np.isclose(r.node_coordinates[:, 0], 20e-3)
    assert abs(r.displacement[tip, 2].mean()) == pytest.approx(ratio*abs(1.5*d31*100.0*20**2), rel=0.01)
