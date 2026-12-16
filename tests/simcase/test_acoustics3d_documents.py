# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``acoustics.pressure3d`` and ``acoustics.modes3d``: the 3D acoustics of a fluid alone on one 3d component.

The types connect a document to ``galerkin.acoustics3d.solve_acoustic_pressure_3d`` (once per frequency) and
``solve_acoustic_modes_3d``. Checks registered before implementation (2026-12-16, amendment 1 before any
measurement), air c = 343 m/s, rho = 1.2 kg/m^3:

- A1: the shipped duct example through ``simcase.run`` against the engine called directly on the same mesh with
  arguments this test builds itself: SHA-256 of the frequencies and pressures identical; also
  ``solve_acoustics3d`` on the ``mesh3d_from_arrays`` read-back.
- A2: the shipped box-modes example against the engine called directly: max |lambda_run - lambda_eng| <= 1e-10
  max lambda (lambda = (2 pi f)^2); each mode's mass-weighted cosine with the engine's shape >= 1 - 1e-10; each
  saved shape has max |p| = 1 exactly and the sign rule (first node with |p| >= 0.1 positive). The engine's
  eigensolver starts from a random vector, so the modes are not compared bit for bit.
- A3: a plane wave in a 0.2 x 0.15 x 1 m duct (velocity 1 mm/s at z0, Z = rho c at z1, 343 Hz) against
  ``refsol.acoustics.tube``: at 25 mm max |p - p_ex| / (rho c v) <= 3e-2, observed order 50 -> 25 mm >= 1.6.
- A4: the same duct driven by 1 Pa at z0, rigid at z1, 300 Hz, against p0 cos(k (L - z)) / cos(k L): at 25 mm
  max error / max |p_ex| <= 3e-2, order >= 1.6.
- A5: a rigid 0.5 x 0.4 x 0.3 m box, seven modes, against ``refsol.acoustics.rigid_box_modes``: f_0 <= 1e-4 f_1;
  the other six within 2e-2 at 25 mm and approached from above; the order of their largest error >= 1.6.
- A6: the box with z1 pressure-released, five modes, against f = c/2 sqrt((l/Lx)^2 + (m/Ly)^2 + ((n+1/2)/Lz)^2):
  within 2e-2 at 25 mm, from above.
- A7: scikit-fem (lazily imported) assembles P1 stiffness, mass, impedance and load on our 50 mm meshes: the A3
  pressure within 1e-9 of max |p|; dense eigenpairs of the A5 box: the six nonzero frequencies within 1e-9, both
  first modes <= 1e-4 f_1, the mass-weighted cosines >= 1 - 1e-8.
- A8: metres and millimetres give pressures within 1e-10 and lambda within 1e-10 (relative); twice the velocity
  gives twice the pressure within 1e-12.
- A9: refusals before any solve, with their code and path, the path written once.
- A10: the engine's refusal of a singular (resonant) system reaches ``run`` as E-DOMAIN at
  ``physics.<name>.frequency`` with the engine's sentence (a stand-in engine).
- A11: the saved files (complex pressures, real shapes, units, time convention); the helpers on the mesh
  read-back and their refusal of another type.
- A12: two runs of the modes document save the same shapes within 1e-8 (relative max difference).
"""
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import galerkin.acoustics3d
from galerkin.acoustics3d import solve_acoustic_modes_3d, solve_acoustic_pressure_3d
from galerkin.assembly3d import assemble_mass_3d
from refsol.acoustics import rigid_box_modes, tube
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_acoustics3d, check_harmonic3d,
                     mesh3d_from_arrays, mesh3d_to_arrays, run, solve_acoustics3d)
from simcase import acoustics3d

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
DUCT = EXAMPLES / "acoustic_duct.json"
BOX = EXAMPLES / "acoustic_box_modes.json"
C, RHO = 343.0, 1.2
DUCT_LENGTH = 1.0
BOX_SIZE = (0.5, 0.4, 0.3)
PATH_P, PATH_M = "physics.response", "physics.modes"


def duct(element_size="50 mm", **physics):
    data = json.loads(DUCT.read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = element_size
    entry = data["physics"]["response"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def box(element_size="50 mm", **physics):
    data = json.loads(BOX.read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = element_size
    entry = data["physics"]["modes"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def in_metres(data):
    comp = next(iter(data["geometry"]["components"].values()))
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    for layer in comp["features"][0]["layers"]:
        layer["thickness"] = layer["thickness"] / 1000
    size = data["mesh"]["element_size"]
    data["mesh"]["element_size"] = f"{float(size.split()[0]) / 1000!r} m"
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a)).tobytes())
    return h.hexdigest()


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


def _validated(data):
    return Document.from_dict(data).validate()


def _run(data):
    return run(Document.from_dict(data), verbose=False)


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.acoustics3d, "solve_acoustic_pressure_3d", boom)
    monkeypatch.setattr(galerkin.acoustics3d, "solve_acoustic_modes_3d", boom)


@pytest.fixture(scope="module")
def duct_example():
    return _run(duct())


@pytest.fixture(scope="module")
def box_example():
    return _run(box())


def _mass(mesh):
    """The P1 mass matrix int phi_i phi_j / (rho c^2) of the mesh, the weight of the mode comparisons."""
    return assemble_mass_3d(mesh, np.full(int(mesh.num_tets), 1.0 / (RHO * C * C))).tocsr()


def _cosines(mass, a, b):
    """|a_j^T M b_j| / sqrt(a_j^T M a_j b_j^T M b_j) per column."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ma, mb = mass @ a, mass @ b
    return np.abs(np.sum(a * mb, axis=0)) / np.sqrt(np.sum(a * ma, axis=0) * np.sum(b * mb, axis=0))


# ----------------------------------------------------------------------------- A1, A2

def test_a1_the_duct_example_is_the_engine_called_directly(duct_example):
    data = duct()
    mesh = build_thermal3d_mesh(data)
    direct = np.array([solve_acoustic_pressure_3d(mesh, frequency=f, mass_density=RHO, speed_of_sound=C,
                                                  outward_normal_velocity={"z0": 1e-3},
                                                  specific_acoustic_impedance={"z1": 411.6}).acoustic_pressure
                       for f in (200.0, 343.0)])
    assert _sha(np.array([200.0, 343.0]), direct) == _sha(duct_example.frequency, duct_example.acoustic_pressure)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_acoustics3d(data, back, verbose=False)
    assert _sha(again.frequency, again.acoustic_pressure) == _sha(duct_example.frequency,
                                                                  duct_example.acoustic_pressure)


def test_a2_the_box_modes_are_the_engine_called_directly(box_example):
    data = box()
    mesh = build_thermal3d_mesh(data)
    direct = solve_acoustic_modes_3d(mesh, mass_density=RHO, speed_of_sound=C, mode_count=7)
    lam_run = (2 * np.pi * np.asarray(box_example.frequency)) ** 2
    lam_eng = (2 * np.pi * np.asarray(direct.frequency)) ** 2
    assert np.max(np.abs(lam_run - lam_eng)) <= 1e-10 * lam_eng.max()
    shapes = np.asarray(box_example.acoustic_pressure)
    assert shapes.shape == (7, mesh.num_nodes)
    assert np.all(_cosines(_mass(mesh), shapes.T, direct.acoustic_pressure) >= 1 - 1e-10)
    assert np.all(np.abs(shapes).max(axis=1) == 1.0)
    for row in shapes:
        assert row[np.flatnonzero(np.abs(row) >= acoustics3d.SIGN_THRESHOLD)[0]] > 0


# ----------------------------------------------------------------------------- A3, A4: the duct

def _plane_wave_error(element_size):
    r = _run(duct(element_size, frequency="343 Hz"))
    z = np.asarray(r.mesh.nodes)[:, 2]
    exact = tube(z, length=DUCT_LENGTH, speed_of_sound=C, mass_density=RHO, frequency=343.0,
                 outward_normal_velocity=1e-3, specific_acoustic_impedance=RHO * C).acoustic_pressure
    return float(np.max(np.abs(r.acoustic_pressure[0] - exact)) / (RHO * C * 1e-3))


def _standing_wave_error(element_size):
    r = _run(duct(element_size, frequency="300 Hz", outward_normal_velocity=None, specific_acoustic_impedance=None,
                  prescribed_acoustic_pressure={"z0": "1 Pa"}))
    z = np.asarray(r.mesh.nodes)[:, 2]
    k = 2 * np.pi * 300.0 / C
    exact = np.cos(k * (DUCT_LENGTH - z)) / np.cos(k * DUCT_LENGTH)
    return float(np.max(np.abs(r.acoustic_pressure[0] - exact)) / np.max(np.abs(exact)))


def test_a3_a_plane_wave_leaves_through_the_matched_end():
    coarse, fine = _plane_wave_error("50 mm"), _plane_wave_error("25 mm")
    assert fine <= 3e-2
    assert np.log2(coarse / fine) >= 1.6


def test_a4_a_pressure_driven_standing_wave():
    coarse, fine = _standing_wave_error("50 mm"), _standing_wave_error("25 mm")
    assert fine <= 3e-2
    assert np.log2(coarse / fine) >= 1.6


# ----------------------------------------------------------------------------- A5, A6: the box

def _rigid_errors(element_size):
    r = _run(box(element_size))
    exact = rigid_box_modes(length=BOX_SIZE, speed_of_sound=C, frequency_limit=700.0).resonant_frequency[:7]
    f = np.asarray(r.frequency)
    return f, exact


def test_a5_rigid_box_modes():
    f50, exact = _rigid_errors("50 mm")
    f25, _ = _rigid_errors("25 mm")
    assert f25[0] <= 1e-4 * f25[1]
    rel25 = (f25[1:] - exact[1:]) / exact[1:]
    rel50 = (f50[1:] - exact[1:]) / exact[1:]
    assert np.all(np.abs(rel25) <= 2e-2)
    assert np.all(rel25 >= -1e-12)
    assert np.log2(np.max(np.abs(rel50)) / np.max(np.abs(rel25))) >= 1.6


def test_a6_a_pressure_release_face():
    r = _run(box("25 mm", mode_count=5, prescribed_acoustic_pressure={"z1": "0 Pa"}))
    lx, ly, lz = BOX_SIZE
    idx = np.array([(l, m, n) for l in range(4) for m in range(4) for n in range(4)])
    exact = np.sort(0.5 * C * np.sqrt((idx[:, 0] / lx) ** 2 + (idx[:, 1] / ly) ** 2 + ((idx[:, 2] + 0.5) / lz) ** 2))[:5]
    rel = (np.asarray(r.frequency) - exact) / exact
    assert np.all(np.abs(rel) <= 2e-2)
    assert np.all(rel >= -1e-12)


# ----------------------------------------------------------------------------- A7: scikit-fem

def _skfem(mesh):
    import skfem
    from skfem.helpers import dot, grad
    m = skfem.MeshTet(np.asarray(mesh.nodes, dtype=float).T, np.asarray(mesh.tets, dtype=np.int64).T)
    basis = skfem.Basis(m, skfem.ElementTetP1())

    @skfem.BilinearForm
    def stiffness(u, v, w):
        return dot(grad(u), grad(v)) / RHO

    @skfem.BilinearForm
    def mass(u, v, w):
        return u * v / (RHO * C * C)

    @skfem.BilinearForm
    def surface(u, v, w):
        return u * v

    @skfem.LinearForm
    def ones(v, w):
        return v
    return skfem, m, basis, stiffness, mass, surface, ones


def test_a7_scikit_fem_driven_duct(duct_example):
    skfem, m, basis, stiffness, mass, surface, ones = _skfem(duct_example.mesh)
    z = m.p[2]
    end = m.facets_satisfying(lambda x: np.isclose(x[2], DUCT_LENGTH))
    start = m.facets_satisfying(lambda x: np.isclose(x[2], 0.0))
    fb_end, fb_start = skfem.FacetBasis(m, basis.elem, facets=end), skfem.FacetBasis(m, basis.elem, facets=start)
    k_mat, m_mat = stiffness.assemble(basis), mass.assemble(basis)
    b_end, load = surface.assemble(fb_end), ones.assemble(fb_start)
    worst = 0.0
    for j, f in enumerate((200.0, 343.0)):
        omega = 2 * np.pi * f
        system = (k_mat - omega ** 2 * m_mat - 1j * omega / (RHO * C) * b_end).tocsc()
        p = skfem.solve(system, 1j * omega * 1e-3 * load)
        ours = duct_example.acoustic_pressure[j]
        worst = max(worst, float(np.max(np.abs(p - ours)) / np.max(np.abs(ours))))
    assert z.size == duct_example.mesh.num_nodes
    assert worst <= 1e-9


def test_a7_scikit_fem_box_modes(box_example):
    from scipy.linalg import eigh
    skfem, m, basis, stiffness, mass, _surface, _ones = _skfem(box_example.mesh)
    k_mat, m_mat = stiffness.assemble(basis).toarray(), mass.assemble(basis).toarray()
    values, vectors = eigh(k_mat, m_mat, subset_by_index=[0, 6])
    f_ref = np.sqrt(np.maximum(values, 0.0)) / (2 * np.pi)
    f_run = np.asarray(box_example.frequency)
    assert np.all(np.abs(f_run[1:] - f_ref[1:]) <= 1e-9 * f_ref[1:])
    assert f_run[0] <= 1e-4 * f_run[1] and f_ref[0] <= 1e-4 * f_ref[1]
    from scipy.sparse import csr_matrix
    cos = _cosines(csr_matrix(m_mat), vectors, np.asarray(box_example.acoustic_pressure).T)
    assert np.all(cos >= 1 - 1e-8)


# ----------------------------------------------------------------------------- A8

def test_a8_metres_millimetres_and_linearity(duct_example, box_example):
    metres = _run(in_metres(duct()))
    ref = duct_example.acoustic_pressure
    assert np.max(np.abs(metres.acoustic_pressure - ref)) <= 1e-10 * np.max(np.abs(ref))
    double = _run(duct(outward_normal_velocity={"z0": "2 mm/s"}))
    assert np.max(np.abs(double.acoustic_pressure - 2 * ref)) <= 1e-12 * np.max(np.abs(2 * ref))
    modes_m = _run(in_metres(box()))
    lam_m = (2 * np.pi * np.asarray(modes_m.frequency)) ** 2
    lam = (2 * np.pi * np.asarray(box_example.frequency)) ** 2
    assert np.max(np.abs(lam_m - lam)) <= 1e-10 * lam.max()


# ----------------------------------------------------------------------------- A9 refusals

def test_a9_format_and_mesh_keys(no_solve):
    data = duct()
    data["openphysics"] = "0.2"
    with pytest.raises(DocumentError):
        _validated(data)
    data = duct()
    del data["mesh"]["element_size"]
    err = _refusal(lambda: _validated(data))
    assert (err.code, err.path) == ("E-KEY-MISSING", "mesh.element_size")


def test_a9_materials(no_solve):
    data = duct()
    del data["materials"]["air"]["speed_of_sound"]
    err = _refusal(lambda: _validated(data))
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.air.speed_of_sound")
    assert str(err).count("materials.air.speed_of_sound") == 1
    data = duct()
    del data["materials"]["air"]["mass_density"]
    err = _refusal(lambda: _validated(data))
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.air.mass_density")
    data = duct()
    data["materials"]["air"]["youngs_modulus"] = "1 GPa"
    err = _refusal(lambda: _validated(data))
    assert (err.code, err.path) == ("E-CONTRACT", "materials.air") and "mechanics.vibroacoustic3d" in str(err)


@pytest.mark.parametrize("frequency,ending", [
    ({"unit": "Hz", "values": [200, 0]}, "every frequency is finite and above 0 Hz (a fluid has no static response)"),
    ({"unit": "Hz", "values": [100, 100]}, "each frequency once (a value is repeated)"),
    ({"unit": "Hz", "values": list(range(1, 102))}, "give 1 to 100 frequencies (found 101)"),
])
def test_a9_frequencies(frequency, ending, no_solve):
    err = _refusal(lambda: _validated(duct(frequency=frequency)))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH_P}.frequency")
    assert str(err).endswith(f"{ending} (E-DOMAIN)") and str(err).count(f"{PATH_P}.frequency") == 1


@pytest.mark.parametrize("count,ending", [(0, "a search returns at least one mode"), (101, "at most 100 modes")])
def test_a9_mode_count(count, ending, no_solve):
    err = _refusal(lambda: _validated(box(mode_count=count)))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH_M}.mode_count")
    assert str(err).endswith(f"{ending} (E-DOMAIN)") and str(err).count(f"{PATH_M}.mode_count") == 1


def test_a9_boundary_values(no_solve):
    where = f"{PATH_P}.specific_acoustic_impedance.z1"
    err = _refusal(lambda: _validated(duct(specific_acoustic_impedance={"z1": "0 Pa s/m"})))
    assert (err.code, err.path) == ("E-DOMAIN", where) and str(err).count(where) == 1
    err = _refusal(lambda: _validated(duct(specific_acoustic_impedance={"z1": "-5 Pa s/m"})))
    assert (err.code, err.path) == ("E-DOMAIN", where)
    where = f"{PATH_P}.specific_acoustic_impedance.z0"
    err = _refusal(lambda: _validated(duct(specific_acoustic_impedance={"z0": "411.6 Pa s/m"})))
    assert (err.code, err.path) == ("E-CONTRACT", where) and "one acoustic condition" in str(err)
    where = f"{PATH_P}.outward_normal_velocity.front"
    err = _refusal(lambda: _validated(duct(outward_normal_velocity={"front": "1 mm/s"})))
    assert (err.code, err.path) == ("E-SELECTION-UNKNOWN", where) and str(err).count(where) == 1


def test_a9_no_drive(no_solve):
    err = _refusal(lambda: _validated(duct(outward_normal_velocity={"z0": "0 m/s"})))
    assert (err.code, err.path) == ("E-KEY-MISSING", PATH_P) and "needs a drive" in str(err)
    err = _refusal(lambda: _validated(duct(outward_normal_velocity=None)))
    assert (err.code, err.path) == ("E-KEY-MISSING", PATH_P)


def test_a9_modes_take_a_zero_pressure_only(no_solve):
    where = f"{PATH_M}.prescribed_acoustic_pressure.z1"
    err = _refusal(lambda: _validated(box(prescribed_acoustic_pressure={"z1": "1 Pa"})))
    assert (err.code, err.path) == ("E-DOMAIN", where) and str(err).count(where) == 1


@pytest.mark.parametrize("key,value", [("outward_normal_velocity", {"z0": "1 mm/s"}),
                                       ("specific_acoustic_impedance", {"z0": "411.6 Pa s/m"}),
                                       ("frequency", "100 Hz")])
def test_a9_modes_refuse_the_driven_keys(key, value, no_solve):
    err = _refusal(lambda: _validated(box(**{key: value})))
    assert err.path == f"{PATH_M}.{key}"


@pytest.mark.parametrize("key,value", [("supports", {"z0": "fixed"}), ("traction", {"z0": ["1 Pa", 0, 0]}),
                                       ("mode_count", 3), ("pml", {}), ("element_order", 2),
                                       ("speed_of_sound", "343 m/s")])
def test_a9_keys_the_pressure_type_does_not_read(key, value, no_solve):
    err = _refusal(lambda: _validated(duct(**{key: value})))
    assert err.path.startswith(f"{PATH_P}.{key}")


def test_a9_study_plots_and_dimension(no_solve):
    data = duct()
    data["study"] = {"type": "sweep", "parameter": "x", "values": [1, 2]}
    with pytest.raises(DocumentError):
        _validated(data)
    data = duct()
    data["results"]["plots"] = True
    err = _refusal(lambda: _validated(data))
    assert err.path == "results.plots"
    data = duct()
    data["geometry"]["components"]["duct"]["dimension"] = "2d"
    with pytest.raises(DocumentError):
        _validated(data)


def test_a9_a_mesh_above_the_bound_and_too_many_modes(monkeypatch, no_solve):
    monkeypatch.setattr(acoustics3d, "MAXIMUM_UNKNOWNS", 100)
    err = _refusal(lambda: _run(duct()))
    assert (err.code, err.path) == ("E-MESH-COUNT", "mesh.element_size")
    monkeypatch.undo()
    monkeypatch.setattr(galerkin.acoustics3d, "solve_acoustic_modes_3d",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("a solve ran")))
    err = _refusal(lambda: _run(box("200 mm", mode_count=100)))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH_M}.mode_count")


# ----------------------------------------------------------------------------- A10

def test_a10_a_singular_system_is_refused_at_the_frequency(monkeypatch):
    sentence = "singular acoustic system: the frequency is a resonance of the cavity"

    def singular(*args, **kwargs):
        raise ValueError(sentence)
    monkeypatch.setattr(galerkin.acoustics3d, "solve_acoustic_pressure_3d", singular)
    err = _refusal(lambda: _run(duct()))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH_P}.frequency")
    assert sentence in str(err) and str(err).count(f"{PATH_P}.frequency") == 1


# ----------------------------------------------------------------------------- A11

def test_a11_saves_the_pressure_fields_and_the_summary(duct_example, tmp_path):
    out = duct_example.save(tmp_path / "out")
    n = duct_example.mesh.num_nodes
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert f["frequency"].tolist() == [200.0, 343.0]
        assert f["acoustic_pressure"].dtype == np.complex128 and f["acoustic_pressure"].shape == (2, n)
        assert _sha(f["acoustic_pressure"]) == _sha(duct_example.acoustic_pressure)
        assert str(f["result_format"]) == "acoustics.pressure3d-result-v1"
        assert str(f["field_layout"]) == "acoustics-pressure3d-p1-node-tet-regions-v1"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == "acoustics.pressure3d" and summary["time_convention"] == "exp(-i omega t)"
    first = summary["frequencies"][0]
    assert first["maximum_acoustic_pressure_amplitude"] == {"value": float(duct_example.maximum_pressure_amplitude[0]),
                                                            "unit": "Pa"}
    assert summary["specific_acoustic_impedance"] == {"z1": {"value": 411.6, "unit": "Pa s/m"}}


def test_a11_saves_the_mode_shapes(box_example, tmp_path):
    out = box_example.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert f["frequency"].shape == (7,) and f["acoustic_pressure"].dtype == np.float64
        assert f["acoustic_pressure"].shape == (7, box_example.mesh.num_nodes)
        assert str(f["result_format"]) == "acoustics.modes3d-result-v1"
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["mode_count"] == 7 and summary["modes"][1]["frequency"]["unit"] == "Hz"
    assert summary["field_units"]["acoustic_pressure"] == "Pa"
    assert summary["field_locations"]["acoustic_pressure"] == "modes_nodes"


def test_a11_the_helpers_on_the_mesh_read_back(no_solve):
    for data in (duct(), box()):
        mesh = build_thermal3d_mesh(data)
        back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
        assert check_acoustics3d(data, back) is None


def test_a11_each_helper_takes_only_its_types(no_solve):
    data = duct()
    mesh = build_thermal3d_mesh(data)
    harmonic = copy.deepcopy(data)
    harmonic["physics"] = {"h": {"type": "mechanics.harmonic3d", "supports": {"left": "fixed"},
                                 "gauge_pressure": {"z1": "1 kPa"}, "frequency": "100 Hz"}}
    harmonic["materials"]["air"] = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"}
    for fn, doc, name in ((check_acoustics3d, harmonic, "check_acoustics3d"),
                          (check_harmonic3d, data, "check_harmonic3d")):
        err = _refusal(lambda: fn(doc, mesh))
        assert err.code == "E-CONTRACT" and name in str(err)


# ----------------------------------------------------------------------------- A12

def test_a12_two_runs_save_the_same_shapes(box_example):
    again = _run(box())
    a, b = np.asarray(box_example.acoustic_pressure), np.asarray(again.acoustic_pressure)
    assert np.max(np.abs(a - b)) <= 1e-8 * np.max(np.abs(a))
