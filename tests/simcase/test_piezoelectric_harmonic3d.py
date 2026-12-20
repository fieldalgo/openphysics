# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``piezoelectric.harmonic3d``: the lossless steady response of a piezoelectric 3d component at a list of
frequencies, with the admittance and impedance of a driven electrode.

The type connects a document to ``galerkin.piezoelectric3d.solve_piezoelectric_harmonic_3d``, whose physics its own
tests check. Checks registered before the implementation (2026-12-20):

- I1: the example through ``simcase.run`` against a direct engine call built by this test (P1 and P2): SHA-256 of
  every array equal; also on the ``mesh3d_from_arrays`` read-back. I2: mm against m within 1e-10.
- TH1: the charge per volt of a laterally rolled column driven across its thickness against
  Q/V = C0 / (1 - k_t^2 tan(g) / g), g = omega t / (2 v^D), written here, at f/f_a = 1e-3, 0.3, 0.6, 1.2, 1.5:
  P2 at h = t/16 within 1e-5, P1 at h = t/64 within 2e-3; Y = -i omega Q / V and Z = 1 / Y by definition to 1e-12.
- RE: the engine's refusal at an undamped resonance is E-DOMAIN at the frequency with the engine's words.
- RF: refusals before any solve (damping keys by name among them); SE: explain; S: the saved files.
"""
import copy
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import epsilon_0

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.piezoelectric3d  # noqa: E402
from galerkin.piezoelectric3d import solve_piezoelectric_harmonic_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_piezoelectric_harmonic3d,  # noqa: E402
                     mesh3d_from_arrays, mesh3d_to_arrays, run, solve_piezoelectric_harmonic3d)

ROOT = Path(__file__).resolve().parents[2]
EXAMPLE = ROOT / "examples" / "simcase" / "piezo_thickness_admittance.json"
RHO = 7500.0
C33E, E33, EPS33 = 115e9, 15.1, 635.0 * epsilon_0
T = 1e-3
AREA = 0.0625e-3 ** 2
RATIOS = (1e-3, 0.3, 0.6, 1.2, 1.5)


def admittance_doc(**physics):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    entry = data["physics"]["drive"]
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
        h.update(str((a.shape, a.dtype.str)).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _response_sha(r):
    return _sha(r.dof_coordinates, r.frequency, r.displacement, r.electric_potential, r.reaction_force,
                *[d[k] for d in (r.charge, r.electrode_potential, r.electrode_current) for k in sorted(d)])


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
    monkeypatch.setattr(galerkin.piezoelectric3d, "solve_piezoelectric_harmonic_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(admittance_doc()), verbose=False)


# ----------------------------------------------------------------------------- closed form (written here)

def thickness_closed_form():
    """(f_a, k_t, v^D, C0) of the laterally clamped column."""
    c33d = C33E + E33 ** 2 / EPS33
    v = math.sqrt(c33d / RHO)
    return v / (2 * T), math.sqrt(E33 ** 2 / (c33d * EPS33)), v, EPS33 * AREA / T


def charge_per_volt(f):
    fa, kt, v, c0 = thickness_closed_form()
    g = 2 * math.pi * f * T / (2 * v)
    return c0 / (1 - kt ** 2 * math.tan(g) / g)


def at_ratios(order, h_mm):
    fa = thickness_closed_form()[0]
    data = admittance_doc(element_order=order, frequency={"unit": "Hz", "values": [r * fa for r in RATIOS]})
    data["mesh"]["element_size"] = f"{h_mm!r} mm"
    return data


# ----------------------------------------------------------------------------- I1, I2

def direct_call(data):
    mesh = build_thermal3d_mesh(data)
    entry = data["physics"]["drive"]
    regions = list(mesh.region_names)
    from simcase import piezoelectric3d
    doc = Document.from_dict(data)
    c, e, eps = piezoelectric3d.material_tensors(doc, "pzt4")
    f = doc.si["physics"]["drive"]["frequency"]
    return mesh, solve_piezoelectric_harmonic_3d(
        mesh, elasticity_tensor={r: c for r in regions}, piezoelectric_stress_coefficient={r: e for r in regions},
        relative_permittivity={r: eps for r in regions}, mass_density={r: RHO for r in regions},
        frequency=np.array([float(v) for v in f] if isinstance(f, list) else [float(f)]),
        electrodes={"z0": ("z0", 0.0), "z1": ("z1", 1.0)},
        prescribed_displacement={"left": (0.0, None, None), "right": (0.0, None, None),
                                 "bottom": (None, 0.0, None), "top": (None, 0.0, None)},
        element_order=entry.get("element_order", 1))


@pytest.mark.parametrize("order", [1, 2])
def test_i1_the_example_equals_a_direct_engine_call_bit_for_bit(order, example):
    data = admittance_doc(element_order=order)
    result = example if order == 2 else run(Document.from_dict(data), verbose=False)
    mesh, direct = direct_call(data)
    assert _response_sha(result.response) == _response_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_piezoelectric_harmonic3d(Document.from_dict(data), back, verbose=False)
    assert _response_sha(again.response) == _response_sha(direct)


def test_i2_the_same_body_in_metres_gives_the_same_response(example):
    data = admittance_doc()
    comp = data["geometry"]["components"]["column"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    comp["features"][0]["layers"][0]["thickness"] /= 1000
    data["mesh"]["element_size"] = "0.0000625 m"
    metres = run(Document.from_dict(data), verbose=False)
    for a, b in ((metres.admittance, example.admittance), (metres.response.displacement,
                                                            example.response.displacement)):
        assert np.max(np.abs(a - b)) <= 1e-10 * np.max(np.abs(b))


# ----------------------------------------------------------------------------- TH1

@pytest.mark.parametrize("order,h_mm,bound", [(2, 0.0625, 1e-5), (1, 1 / 64, 2e-3)])
def test_th1_the_charge_per_volt_matches_the_thickness_closed_form(order, h_mm, bound):
    result = run(Document.from_dict(at_ratios(order, h_mm)), verbose=False)
    fa = thickness_closed_form()[0]
    for j, ratio in enumerate(RATIOS):
        got = float(np.real(result.charge["z1"][j]))
        want = charge_per_volt(ratio * fa)
        assert abs(got - want) <= bound * abs(want), (ratio, got, want)
        assert np.imag(result.charge["z1"][j]) == 0


def test_th1_admittance_and_impedance_follow_their_definitions(example):
    q = np.asarray(example.charge["z1"])
    omega = 2 * np.pi * example.frequency
    y = example.admittance
    assert np.max(np.abs(y - (-1j * omega * q / 1.0))) <= 1e-12 * np.max(np.abs(y))
    for yj, zj in zip(y, example.impedance):
        assert abs(zj * yj - 1) <= 1e-12
    rows = example.summary()["frequencies"]
    assert rows[0]["admittance"]["unit"] == "S" and rows[0]["impedance"]["unit"] == "Ohm"
    assert rows[0]["admittance"]["time_convention"] == "exp(-i omega t)"
    assert abs(rows[0]["admittance"]["im"] - y[0].imag) <= 1e-12 * abs(y[0].imag)


def test_two_driven_electrodes_give_no_admittance_and_say_why():
    data = admittance_doc(electric_potential={"z0": "-1 V", "z1": "1 V"}, frequency="0.5 MHz")
    result = run(Document.from_dict(data), verbose=False)
    assert result.admittance is None and "admittance" not in result.arrays()
    summary = result.summary()
    assert summary["driven_electrode"] is None and "exactly one electrode" in summary["admittance_reason"]
    assert "admittance" not in summary["frequencies"][0]


def test_a_gauge_pressure_equals_its_traction():
    pressed = run(Document.from_dict(admittance_doc(gauge_pressure={"z1": "1 kPa"}, frequency="0.5 MHz")),
                  verbose=False)
    pulled = run(Document.from_dict(admittance_doc(traction={"z1": ["0 Pa", "0 Pa", "-1000 Pa"]},
                                                   frequency="0.5 MHz")), verbose=False)
    assert _response_sha(pressed.response) == _response_sha(pulled.response)


def test_zero_hz_is_the_static_solve_with_zero_admittance():
    # 0 Hz needs every rigid motion held: z0 on a roller too; the static charge per volt of the stress-free column
    # is C0 / (1 - k_t^2)
    supports = {"left": "roller", "right": "roller", "bottom": "roller", "top": "roller", "z0": "roller"}
    data = admittance_doc(supports=supports, frequency={"unit": "Hz", "values": [0, 1e5]})
    result = run(Document.from_dict(data), verbose=False)
    assert result.admittance[0] == 0 and result.impedance[0] is None and result.impedance[1] is not None
    assert result.summary()["frequencies"][0]["impedance"] is None
    _fa, kt, _v, c0 = thickness_closed_form()
    q0 = float(np.real(result.charge["z1"][0]))
    assert abs(q0 - c0 / (1 - kt ** 2)) <= 1e-9 * q0


# ----------------------------------------------------------------------------- RE

def test_the_engine_refusal_at_a_resonance_is_e_domain_at_the_frequency_with_its_words(monkeypatch):
    def singular(*args, **kwargs):
        raise ValueError("piezoelectric harmonic solve is singular at 2.007e+06 Hz (an undamped resonance)")
    monkeypatch.setattr(galerkin.piezoelectric3d, "solve_piezoelectric_harmonic_3d", singular)
    err = _refusal(lambda: run(Document.from_dict(admittance_doc()), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.drive.frequency")
    assert "piezoelectric harmonic solve is singular at 2.007e+06 Hz (an undamped resonance)" in str(err)
    assert "lossless" in str(err)


def test_a_body_left_free_at_zero_hz_is_refused_at_its_supports():
    data = admittance_doc(supports={"left": "roller"}, frequency={"unit": "Hz", "values": [0]})
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.drive.supports")


# ----------------------------------------------------------------------------- RF

REFUSED = [
    ("mode_count", 2, "piezoelectric.modes3d"),
    ("ground_electrodes", ["z0"], "electric_potential"),
    ("terminal_electrode", "z1", "electric_potential"),
    ("loss_factor", 0.01, "lossless"),
    ("damping_ratio", 0.01, "lossless"),
    ("mass_proportional_damping_coefficient", "1 1/s", "lossless"),
    ("stiffness_proportional_damping_coefficient", "1e-9 s", "lossless"),
    ("prescribed_electric_potential", {"z1": "1 V"}, "electrodes by boundary"),
    ("mass_density", "7500 kg/m^3", "materials.<m>"),
    ("convection", {"z1": {}}, "no heat"),
]


@pytest.mark.parametrize("key,value,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_keys_the_type_does_not_take_are_refused_by_name(key, value, words, no_solve):
    err = _refusal(lambda: Document.from_dict(admittance_doc(**{key: value})))
    path = f"physics.drive.{key}"
    assert (err.code, err.path) == ("E-CONTRACT", path)
    assert words in str(err) and str(err).count(path) == 1


VALIDATION = [
    ({"electric_potential": None}, "E-KEY-MISSING", "physics.drive.electric_potential"),
    ({"floating_electrodes": ["z1"]}, "E-CONTRACT", "physics.drive.floating_electrodes[0]"),
    ({"surface_charge_density": {"z1": "1 C/m^2"}}, "E-CONTRACT", "physics.drive.surface_charge_density.z1"),
    ({"traction": {"z1": ["0 Pa", "0 Pa", "1 Pa"]}, "gauge_pressure": {"z1": "1 Pa"}}, "E-CONTRACT",
     "physics.drive.gauge_pressure.z1"),
    ({"frequency": {"unit": "Hz", "values": [1e6, 1e6]}}, "E-DOMAIN", "physics.drive.frequency"),
    ({"frequency": {"unit": "Hz", "values": list(range(1, 1002))}}, "E-DOMAIN", "physics.drive.frequency"),
    ({"frequency": "0 Hz", "supports": None}, "E-DOMAIN", "physics.drive.frequency"),
    ({"electric_potential": {"inside": "1 V", "z0": "0 V"}}, "E-SELECTION-UNKNOWN",
     "physics.drive.electric_potential.inside"),
]


@pytest.mark.parametrize("physics,code,path", VALIDATION, ids=[str(i) for i in range(len(VALIDATION))])
def test_documents_out_of_contract_are_refused_before_the_solve(physics, code, path, no_solve):
    err = _refusal(lambda: Document.from_dict(admittance_doc(**physics)).validate())
    assert (err.code, err.path) == (code, path)
    assert str(err).count(path) == 1


def test_a_negative_frequency_is_refused(no_solve):
    err = _refusal(lambda: Document.from_dict(admittance_doc(frequency="-1 Hz")).validate())
    assert err.code in ("E-DOMAIN", "E-VALUE-DOMAIN") and err.path == "physics.drive.frequency"


# ----------------------------------------------------------------------------- SE, S

def test_explain_lists_the_inputs_with_their_si_values(tmp_path):
    path = tmp_path / "doc.json"
    path.write_text(json.dumps(admittance_doc()), encoding="utf-8")
    out = subprocess.run([sys.executable, "-m", "simcase", "explain", str(path)], capture_output=True, text=True,
                         cwd=ROOT)
    assert out.returncode == 0, out.stderr
    for words in ("physics.drive.electric_potential.z1: 1 V = 1.0 V", "physics.drive.frequency:",
                  "materials.pzt4.mass_density: 7500 kg/m^3 = 7500.0 kg/m^3", "physics.drive.element_order: 2"):
        assert words in out.stdout, (words, out.stdout[:3000])


def test_the_saved_files(example, tmp_path):
    out = example.save(tmp_path / "out")
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "piezoelectric.harmonic3d-result-v1"
    assert summary["field_layout"] == "piezoelectric-harmonic3d-p2-node-tet-regions-v1"
    assert summary["field_units"]["admittance"] == "S" and summary["field_units"]["displacement"] == "m"
    assert summary["driven_electrode"] == "z1" and len(summary["frequencies"]) == 5
    with np.load(Path(out) / "fields.npz") as z:
        assert z["admittance"].shape == (5,) and np.iscomplexobj(z["admittance"])
        assert z["displacement"].shape == (5, example.quadratic.num_nodes, 3)


def test_the_check_answers_as_run_and_refuses_other_types():
    data = admittance_doc()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert check_piezoelectric_harmonic3d(data, back) is None
    other = copy.deepcopy(data)
    other["physics"]["drive"] = {"type": "piezoelectric.modes3d", "ground_electrodes": ["z0"],
                                 "terminal_electrode": "z1", "mode_count": 1}
    err = _refusal(lambda: check_piezoelectric_harmonic3d(other, back))
    assert err.code == "E-CONTRACT" and "piezoelectric.harmonic3d document" in str(err)


# ----------------------------------------------------------------------------- RF, registered rows added after b4f4ae3

@pytest.mark.parametrize("change,code,path", [
    (lambda d: d.update(results={"plots": True}), "E-CONTRACT", "results.plots"),
    (lambda d: d.update(study={"type": "sweep"}), "E-CONTRACT", "study.type"),
    (lambda d: d["physics"]["drive"].update(frequency={"unit": "Hz", "values": []}), "E-DOMAIN",
     "physics.drive.frequency"),
    (lambda d: d["physics"]["drive"].update(prescribed_displacement={"z0": ["0 m", "0 m", "0 m"]}), "E-CONTRACT",
     "physics.drive.prescribed_displacement"),
    (lambda d: d["materials"]["pzt4"].pop("mass_density"), "E-PROPERTY-MISSING", "materials.pzt4.mass_density"),
], ids=["plots", "study", "no-frequency", "prescribed_displacement", "no-mass-density"])
def test_registered_document_refusals(change, code, path, no_solve):
    data = admittance_doc()
    change(data)
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == (code, path)
    assert str(err).count(path) == 1
