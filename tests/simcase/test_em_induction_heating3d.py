# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.induction_heating3d``: 3D eddy-current loss of stranded solenoids as the source of steady heat, one way.

The type connects a document to ``galerkin.eddy_current3d.solve_eddy_current_3d`` and
``galerkin.induction_heating3d.solve_steady_induction_heat_3d``, whose physics their own tests check. Checks
registered before the implementation (2026-12-20):

- X1-X4: a copper rod (a = 1 mm) inside a full-height solenoid (H0 = 2e4 A/m), the outer cylinder at 300 K, at
  delta/a = 1 and 0.5, on three mesh levels, against the closed form of ``induction3d_reference`` (SciPy Bessel
  functions and quadrature): total loss <= 1e-2 at the finest level, decreasing, least-squares order >= 1; centre rise
  <= 1e-2 and nodal maximum / rise <= 2e-2 at the finest level, decreasing; element loss density relative L2 <= 1e-1,
  decreasing; heat balance <= 1e-10. The closed form's Lommel loss agrees with its quadrature to 1e-10.
- I1: the example against the two galerkin solves called by this test with arguments it builds itself (its own winding
  field); also on the read-back. I2: mm and m within 1e-10. I3: two half-height coils equal one coil within 1e-9.
- R: the refusals; S: explain, fix and the saved files.
"""
import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.eddy_current3d  # noqa: E402
from galerkin.eddy_current3d import StrandedCoil, solve_eddy_current_3d  # noqa: E402
from galerkin.induction_heating3d import solve_steady_induction_heat_3d  # noqa: E402
from galerkin.magnetostatics3d import curl_current_density  # noqa: E402
from induction3d_reference import MU0, Cylinder  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays,  # noqa: E402
                     mesh3d_to_arrays, run, solve_induction_heating3d)

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "induction_rod_in_solenoid.json"
A, SIGMA, HEIGHT, OUTER = 1e-3, 5.8e7, 0.5e-3, 3e-3
TURNS, CURRENT = 1, 10.0
H0 = TURNS / HEIGHT * CURRENT
LEVELS = ((0.5, 2.0), (0.5 / 2 ** 0.5, 2 ** 1.5), (0.25, 4.0))      # (element_size mm, delta / rod element_size)


def frequency(ratio):
    delta = ratio * A
    return 2 / (MU0 * SIGMA * delta ** 2) / (2 * math.pi)


def reference(ratio):
    return Cylinder(a=A, sigma=SIGMA, frequency=frequency(ratio), h0=H0, k_in=50.0, k_out=0.5, outer=OUTER, wall=300.0)


def document(ratio=0.5, level=0, **physics):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    h, per = LEVELS[level]
    data["mesh"]["element_size"] = f"{h!r} mm"
    data["geometry"]["components"]["coax"]["features"][3]["element_size"] = f"{ratio * A * 1e3 / per!r} mm"
    entry = data["physics"]["heat"]
    entry["frequency"] = f"{frequency(ratio)!r} Hz"
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a))
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


def _rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), np.finfo(float).tiny))


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.eddy_current3d, "solve_eddy_current_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.load(str(EXAMPLE)), verbose=False)


# ----------------------------------------------------------------------------- X: the closed form

def test_the_closed_form_lommel_loss_equals_its_quadrature():
    for ratio in (1.0, 0.5):
        ref = reference(ratio)
        for s in (0.3 * A, A):
            assert abs(ref.loss_inside_by_quadrature(s) / ref.loss_inside(s) - 1) <= 1e-10


def errors(result, ref):
    """X1 total loss, X2 centre rise and nodal maximum, X3 loss density, X4 balance: relative errors."""
    total = ref.loss_per_length * HEIGHT
    x = np.asarray(result.mesh.nodes)
    r = np.hypot(x[:, 0], x[:, 1])
    t = np.asarray(result.temperature)
    exact = ref.temperatures(r)
    rise = ref.temperature(0.0) - 300.0
    centre = int(np.argmin(r ** 2 + (x[:, 2] - HEIGHT / 2) ** 2))
    tets = np.asarray(result.mesh.tets)
    rod = np.asarray(result.mesh.regions) == list(result.mesh.region_names).index("rod")
    centroid = x[tets[rod]].mean(axis=1)
    volume = result.mesh.volumes()[rod]
    p = ref.loss_density(np.hypot(centroid[:, 0], centroid[:, 1]))
    q = np.asarray(result.loss_density)[rod]
    s = result.solved
    return {"X1": abs(result.induced_power / total - 1),
            "X2 centre": abs((t[centre] - 300.0) / (exact[centre] - 300.0) - 1),
            "X2 maximum": float(np.max(np.abs(t - exact)) / rise),
            "X3": float(np.sqrt(np.sum(volume * (q - p) ** 2) / np.sum(volume * p ** 2))),
            "X4": max(abs(s.generated_heat_rate / s.induced_power - 1), abs(s.outward_heat_rate / s.induced_power - 1))}


@pytest.mark.parametrize("ratio", [1.0, 0.5], ids=["delta-a", "delta-half-a"])
def test_x_the_rod_in_a_solenoid_converges_to_the_closed_form(ratio):
    ref = reference(ratio)
    found = [errors(run(Document.from_dict(document(ratio, level)), verbose=False), ref) for level in range(3)]
    finest = found[-1]
    assert finest["X1"] <= 1e-2, found
    assert finest["X2 centre"] <= 1e-2 and finest["X2 maximum"] <= 2e-2, found
    assert finest["X3"] <= 1e-1, found
    for key in ("X1", "X2 centre", "X2 maximum", "X3"):
        assert found[0][key] > found[1][key] > found[2][key], (key, found)
    h = np.log([level[0] for level in LEVELS])
    order = np.polyfit(h, np.log([f["X1"] for f in found]), 1)[0]
    assert order >= 1.0, (order, found)
    assert all(f["X4"] <= 1e-10 for f in found), found


# ----------------------------------------------------------------------------- I1 to I3

def winding(cx, cy, b, c, z0, z1, turns):
    """The registered winding field, written here: T = z_hat (turns / (z1 - z0)) tau(r) chi(z) per ampere."""
    def field(p):
        r = np.hypot(p[:, 0] - cx, p[:, 1] - cy)
        tau = np.clip((c - r) / (c - b), 0.0, 1.0)
        inside = ((p[:, 2] >= z0) & (p[:, 2] <= z1)).astype(float)
        out = np.zeros_like(p)
        out[:, 2] = turns / (z1 - z0) * tau * inside
        return out
    return field


def direct(data):
    built = build_thermal3d_mesh(data)
    mesh = getattr(built, "mesh", built)
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)
    sigma = np.where(regions == names.index("rod"), SIGMA, 0.0)
    coil = curl_current_density(mesh, winding(0.0, 0.0, 1.5e-3, 2e-3, 0.0, HEIGHT, TURNS))
    eddy = solve_eddy_current_3d(mesh, angular_frequency=2 * math.pi * float(data["physics"]["heat"]["frequency"]
                                                                              .split()[0]),
                                 electrical_conductivity=sigma, relative_permeability=np.ones(mesh.num_tets),
                                 stranded_coils=[StrandedCoil(coil, 0.0)])
    held = {int(n): 300.0 for n in np.unique(mesh.tagged_faces["void"])}
    kappa = {r: (50.0 if r == "rod" else 0.5) for r in names}
    return mesh, solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy, electrical_conductivity=sigma,
                                                current=[CURRENT], thermal_conductivity=kappa,
                                                prescribed_temperature=held)


def _solved_sha(s):
    return _sha(s.thermal.temperature, s.loss_density, s.eddy_current.magnetic_flux_density, s.eddy_current.impedance,
                s.induced_power)


def test_i1_the_example_equals_the_direct_engine_calls_bit_for_bit(example):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    mesh, solved = direct(data)
    assert _solved_sha(example.solved) == _solved_sha(solved)
    back = mesh3d_from_arrays(mesh3d_to_arrays(build_thermal3d_mesh(data), data), data)
    again = solve_induction_heating3d(Document.from_dict(data), back, verbose=False)
    assert _solved_sha(again.solved) == _solved_sha(solved)


def in_metres(data):
    comp = data["geometry"]["components"]["coax"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    for f in comp["features"]:
        for key in ("cx", "cy", "r", "zmin", "zmax"):
            f[key] = f[key] / 1000
        if "element_size" in f:
            f["element_size"] = f"{float(f['element_size'].split()[0]) / 1000!r} m"
    data["mesh"]["element_size"] = f"{float(data['mesh']['element_size'].split()[0]) / 1000!r} m"
    coil = data["physics"]["heat"]["coils"]["solenoid"]
    for key in ("inner_radius", "outer_radius", "zmin", "zmax"):
        coil[key] = f"{float(coil[key].split()[0]) / 1000!r} m"
    coil["center"] = ["0 m", "0 m"]
    return data


def test_i2_the_same_document_in_metres_gives_the_same_fields(example):
    metres = run(Document.from_dict(in_metres(json.loads(EXAMPLE.read_text(encoding="utf-8")))), verbose=False)
    assert _rel(metres.temperature, example.temperature) <= 1e-10
    assert _rel(metres.loss_density, example.loss_density) <= 1e-10


def split_in_z(data):
    """The example with every cylinder cut at z = 0.25 mm (two features each), so the mesh has that plane."""
    comp = data["geometry"]["components"]["coax"]
    features = []
    for f in comp["features"]:
        for half, (z0, z1) in (("lower", (0, 0.25)), ("upper", (0.25, 0.5))):
            features.append({**f, "id": f"{f['id']}_{half}", "name": f"{f['name']}_{half}", "zmin": z0, "zmax": z1})
    comp["features"] = features
    data["physics"]["heat"]["prescribed_temperature"] = {"shell_lower.side": "300 K", "shell_upper.side": "300 K"}
    return data


def test_i3_two_half_height_coils_equal_one_coil():
    data = split_in_z(json.loads(EXAMPLE.read_text(encoding="utf-8")))
    whole = run(Document.from_dict(data), verbose=False)
    one = data["physics"]["heat"]["coils"]["solenoid"]
    # one turn over each half height at 5 A: the ampere-turns per metre of the one coil (one turn cannot be halved,
    # so the current is)
    halves = {"lower": {**one, "zmax": "0.25 mm", "turns": 1, "current": "5 A"},
              "upper": {**one, "zmin": "0.25 mm", "turns": 1, "current": "5 A"}}
    data["physics"]["heat"]["coils"] = halves
    split = run(Document.from_dict(data), verbose=False)
    assert _rel(split.loss_density, whole.loss_density) <= 1e-9
    assert _rel(split.temperature, whole.temperature) <= 1e-9
    # post hoc (after an injected fault that took the flux density of the first coil only passed): the flux density
    # at the coil currents too
    b_split, b_whole = split.arrays()["magnetic_flux_density"], whole.arrays()["magnetic_flux_density"]
    assert _rel(b_split.imag, b_whole.imag) <= 1e-9 and _rel(b_split.real, b_whole.real) <= 1e-9
    assert len(split.summary()["coils"]) == 2


# ----------------------------------------------------------------------------- R: refusals

def _coil(**changes):
    coil = copy.deepcopy(json.loads(EXAMPLE.read_text(encoding="utf-8"))["physics"]["heat"]["coils"]["solenoid"])
    coil.update(changes)
    return {"solenoid": coil}


REFUSALS = [
    (dict(frequency="0 Hz"), None, "E-DOMAIN", "physics.heat.frequency"),
    (dict(coils={}), None, "E-KEY-MISSING", "physics.heat.coils"),
    (dict(coils={f"c{k}": _coil()["solenoid"] for k in range(9)}), None, "E-DOMAIN", "physics.heat.coils"),
    (dict(coils=_coil(inner_radius="2 mm")), None, "E-DOMAIN", "physics.heat.coils.solenoid.inner_radius"),
    (dict(coils=_coil(zmax="0 mm")), None, "E-DOMAIN", "physics.heat.coils.solenoid.zmax"),
    (dict(coils=_coil(turns=0)), None, "E-DOMAIN", "physics.heat.coils.solenoid.turns"),
    (dict(coils=_coil(current="0 A")), None, "E-DOMAIN", "physics.heat.coils.solenoid.current"),
    (dict(coils=_coil(center=["0 mm", "0 mm", "0 mm"])), None, "E-CONTRACT", "physics.heat.coils.solenoid.center"),
    (dict(coils=_coil(type="helix")), None, "E-VALUE-FORM", "physics.heat.coils.solenoid.type"),
    (dict(prescribed_temperature=None), None, "E-KEY-MISSING", "physics.heat.prescribed_temperature"),
    (dict(heat_source_density="1 W/m^3"), None, "E-CONTRACT", "physics.heat.heat_source_density"),
    (dict(element_order=2), None, "E-CONTRACT", "physics.heat.element_order"),
    (dict(initial_temperature="300 K"), None, "E-CONTRACT", "physics.heat.initial_temperature"),
    (dict(flux_walls=["nowhere"]), None, "E-SELECTION-UNKNOWN", "physics.heat.flux_walls"),
    (None, dict(electrical_conductivity="0 S/m"), "E-CONTRACT", "materials"),
    (None, dict(electrical_conductivity="-1 S/m"), "E-DOMAIN", "materials.copper.electrical_conductivity"),
    (None, dict(relative_permeability=0), "E-DOMAIN", "materials.copper.relative_permeability"),
]


@pytest.mark.parametrize("physics,material,code,path", REFUSALS, ids=[str(i) for i in range(len(REFUSALS))])
def test_r_refusals_by_name_before_meshing(physics, material, code, path, no_solve, monkeypatch):
    import simcase.thermal3d as t3

    def no_mesh(*args, **kwargs):
        raise AssertionError("a mesh was built")
    monkeypatch.setattr(t3, "build", no_mesh)
    data = document(0.5, 0, **(physics or {}))
    if material:
        data["materials"]["copper"].update(material)
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == (code, path), str(err)
    assert str(err).count(path) <= 1


def test_r_a_coil_through_the_conductor_is_refused_on_the_mesh(no_solve):
    data = document(0.5, 0, coils=_coil(inner_radius="0.5 mm", outer_radius="1.5 mm"))
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.heat.coils.solenoid")
    assert "conducting region(s) rod" in str(err)


def test_r_a_coil_outside_the_mesh_is_refused(no_solve):
    data = document(0.5, 0, coils=_coil(zmin="1 mm", zmax="2 mm"))
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.heat.coils.solenoid") and "no current" in str(err)


def test_r_a_temperature_dependent_conductivity_is_refused(no_solve):
    data = document()
    data["materials"]["copper"]["relative_permeability"] = {"re": 1, "im": 0.1}
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert err.path == "materials.copper.relative_permeability" and "real" in str(err)


# ----------------------------------------------------------------------------- S: slots, explain, fix, saved files

def test_s_explain_fix_and_the_saved_files(example, tmp_path, capsys):
    from simcase.cli import main
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    data["physics"]["heat"]["coils"]["solenoid"]["current"] = "10A"
    path = tmp_path / "coil.json"
    path.write_text(json.dumps(data, indent=1), encoding="utf-8")
    assert main(["fix", "--in-place", str(path)]) == 0
    fixed = json.loads(path.read_text(encoding="utf-8"))
    assert fixed["physics"]["heat"]["coils"]["solenoid"]["current"] == "10 A"
    assert main(["validate", str(path)]) == 0
    capsys.readouterr()
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    assert rows["physics.heat.frequency"]["unit"] == "Hz"
    c = "physics.heat.coils.solenoid"
    assert rows[f"{c}.current"]["value"] == 10.0 and rows[f"{c}.turns"]["value"] == 1
    assert rows[f"{c}.inner_radius"]["value"] == pytest.approx(1.5e-3, rel=1e-15)
    assert rows[f"{c}.center"]["value"] == [0.0, 0.0]
    assert rows['physics.heat.prescribed_temperature["shell.side"]']["value"] == 300.0
    assert rows["materials.air.electrical_conductivity"]["default"] is True
    by_fix = run(Document.from_dict(fixed), verbose=False)
    assert _solved_sha(by_fix.solved) == _solved_sha(example.solved)
    out = Path(example.save(tmp_path / "out"))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "em.induction_heating3d-result-v1"
    assert summary["field_layout"] == "induction3d-p1-node-tet-regions-v1"
    assert summary["balance"]["induced_power"]["value"] == pytest.approx(example.induced_power, rel=1e-15)
    assert summary["coils"]["solenoid"]["turns"] == 1 and summary["field_units"]["heat_source_density"] == "W/m^3"
    with np.load(out / "fields.npz") as z:
        assert z["temperature"].shape == (example.mesh.num_nodes,)
        assert z["heat_source_density"].shape == (example.mesh.num_tets,)
        assert z["magnetic_flux_density"].shape == (example.mesh.num_tets, 3)
        assert z["magnetic_flux_density"].dtype == np.complex128
        assert np.array_equal(z["heat_source_density"], np.asarray(example.loss_density))
        assert np.array_equal(z["temperature"], np.asarray(example.temperature))
