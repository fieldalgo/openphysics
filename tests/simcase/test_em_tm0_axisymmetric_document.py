# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""em.tm0_axisymmetric documents: TM0 scattering of bodies of revolution through simcase.

Criteria registered before the document path produced a result (summarized in
docs/packages/simcase/em_axisymmetric.md, "Validation"):

- D1: the document result equals solve_axisymmetric_tm0 called on the document's own mesh with the
  same SI inputs, bit for bit (S, input and characteristic impedance, propagation constant, powers,
  saved fields);
- T1: a coaxial line 0.2-0.5 mm, 10 mm long, against refsol.axisymmetric_tm0.coax_cascade (air at
  30 GHz, eps_r 4 + 0.08i at 15 GHz, mu_r 2 at 30/sqrt(2) GHz), element sizes 0.05, 0.025, 0.0125 mm:
  Z0 and k of both ports within 1e-12, finest |S21 - ref| and |S11 - ref| <= 2e-3, observed order of
  the S21 error over the last pair >= 1.5;
- T2: the air line with an eps_r 4 slab 3.5 <= z <= 6.5 mm at 30 GHz, same levels: finest |S11 - ref|
  and |S21 - ref| <= 2e-3, observed order of the larger over the last pair >= 1.5;
- T4: a radial line r 0.5..5 mm, gap 0.2 mm, 30 GHz, same levels, against refsol.radial_line: matched
  (ports left and right) and shorted (port left only), finest relative error of Z_in <= 2e-3 and
  observed order >= 1.5 each; Z0 of the right port within 1e-12 of refsol's wave impedance at R;
- T6: a coax opening through a conducting plane into a hemisphere (open boundary), 10-100 GHz, element
  sizes 0.2, 0.1, 0.05 mm: |1 - |S11|^2 - P_rad/P_inc| <= 1e-10 at every level and frequency, and
  max_f |S11(L+1) - S11(L)| strictly decreasing.
"""
import copy
import json

import numpy as np
import pytest
from scipy.constants import c as LIGHT, epsilon_0, mu_0
from scipy.special import hankel1, hankel2

import em_axisymmetric_documents as docs
from refsol import axisymmetric_tm0 as ref
from simcase import Document, DocumentError, run
from simcase import em_axisymmetric as common
from simcase import em_tm0_axisymmetric as kind

MM = 1e-3
LEVELS = ("0.05 mm", "0.025 mm", "0.0125 mm")
QUANTITIES = ("frequency", "scattering_parameter", "input_impedance", "characteristic_impedance",
              "propagation_constant", "incident_power", "radiated_power", "joule_power", "magnetic_field",
              "electric_field")


def _order(errors):
    errors = np.abs(np.asarray(errors, dtype=float))
    return np.log2(errors[:-1] / errors[1:])


def _run(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


# -- D1 -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("which", ["lossy_coax", "radial", "flange"])
def test_d1_the_document_result_is_the_engine_result_on_its_own_mesh(which):
    from galerkin.axisymmetric_tm0 import solve_axisymmetric_tm0
    tree = {"lossy_coax": lambda: docs.coax_line({"values": [10, 15], "unit": "GHz"}, "0.1 mm", eps=4 + 0.08j,
                                                 slab=(3.5, 6.5, 2.0)),
            "radial": lambda: docs.radial_line("30 GHz", "0.1 mm"),
            "flange": lambda: docs.open_flange({"values": [10, 30], "unit": "GHz"}, "0.3 mm")}[which]()
    doc = Document.from_dict(copy.deepcopy(tree))
    result = run(doc, verbose=False)
    mesh, region_materials, _ = common.mesh(Document.from_dict(copy.deepcopy(tree)))
    direct = solve_axisymmetric_tm0(mesh, **kind.solver_call(doc, mesh, region_materials))
    assert np.array_equal(result.mesh.nodes, mesh.nodes) and np.array_equal(result.mesh.triangles, mesh.triangles)
    assert result.ports == list(direct.ports)
    for key in QUANTITIES:
        assert np.array_equal(getattr(result, key), np.asarray(getattr(direct, key)), equal_nan=True), key


# -- T1 / T2: coaxial line and slab -------------------------------------------------------------------------

@pytest.mark.slow
@pytest.mark.parametrize("eps, mu, f", [(1.0, 1.0, 30e9), (4 + 0.08j, 1.0, 15e9), (1.0, 2.0, float(30e9 / np.sqrt(2)))],
                         ids=["air", "lossy", "mu2"])
def test_t1_coax_line_through_a_document(eps, mu, f):
    exact = ref.coax_cascade(position=(0.2 * MM, 0.5 * MM), length=[10 * MM], frequency=f,
                             relative_permittivity=eps, relative_permeability=mu)
    s21, s11 = [], []
    for size in LEVELS:
        res = _run(docs.coax_line(f"{f!r} Hz", size, eps=eps, mu=mu))
        s21.append(res.scattering_parameter[0, 1, 0])
        s11.append(res.scattering_parameter[0, 0, 0])
        for port in (0, 1):
            assert abs(res.characteristic_impedance[0, port] / exact.characteristic_impedance[0] - 1) <= 1e-12
            assert abs(res.propagation_constant[0, port] / exact.propagation_constant[0] - 1) <= 1e-12
    e21 = [abs(v - exact.scattering_parameter[1, 0]) for v in s21]
    e11 = [abs(v - exact.scattering_parameter[0, 0]) for v in s11]
    assert e21[-1] <= 2e-3 and e11[-1] <= 2e-3, (e21, e11)
    assert _order(e21)[-1] >= 1.5, e21


@pytest.mark.slow
def test_t2_dielectric_slab_through_a_document():
    f = 30e9
    exact = ref.coax_cascade(position=(0.2 * MM, 0.5 * MM), length=[3.5 * MM, 3 * MM, 3.5 * MM], frequency=f,
                             relative_permittivity=[1.0, 4.0, 1.0]).scattering_parameter
    errors = []
    for size in LEVELS:
        S = _run(docs.coax_line("30 GHz", size, slab=(3.5, 6.5, 4.0))).scattering_parameter[0]
        errors.append((abs(S[0, 0] - exact[0, 0]), abs(S[1, 0] - exact[1, 0])))
    assert errors[-1][0] <= 2e-3 and errors[-1][1] <= 2e-3, errors
    assert _order([max(e) for e in errors])[-1] >= 1.5, errors


# -- T4: radial line ----------------------------------------------------------------------------------------

def _input_impedance(s11, k, r1, d):
    """Z_in = V/I at r1 (V = -E_z d, I = 2 pi r1 H_phi) of the engine's radial-port S11, vacuum."""
    eta = np.sqrt(mu_0 / epsilon_0)
    h = hankel1(1, k * r1) - s11 * hankel2(1, k * r1)
    e_z = 1j * eta * (hankel1(0, k * r1) - s11 * hankel2(0, k * r1))
    return -e_z * d / (2 * np.pi * r1 * h)


@pytest.mark.slow
def test_t4_radial_line_through_a_document():
    f = 30e9
    k = 2 * np.pi * f / LIGHT
    r1, r2, gap = docs.R1 * MM, docs.R_OUT * MM, docs.GAP * MM
    short = ref.radial_line(position=(r1, r2), thickness=gap, frequency=f, kind="short").input_impedance
    matched = ref.radial_line(position=(r1, r2), thickness=gap, frequency=f, kind="matched").wave_impedance
    at_rim = ref.radial_line(position=(r2, 2 * r2), thickness=gap, frequency=f).wave_impedance
    shorted, open_ = [], []
    for size in LEVELS:
        one = _run(docs.radial_line("30 GHz", size, ports=("left",)))
        shorted.append(abs(_input_impedance(one.scattering_parameter[0, 0, 0], k, r1, gap) / short - 1))
        two = _run(docs.radial_line("30 GHz", size))
        open_.append(abs(_input_impedance(two.scattering_parameter[0, 0, 0], k, r1, gap) / matched - 1))
        # the outgoing wave's V/I at R; the engine's V = +int E_z dz is refsol's -V
        assert abs(two.characteristic_impedance[0, 1] / (-at_rim) - 1) <= 1e-12
    for errors in (shorted, open_):
        assert errors[-1] <= 2e-3 and _order(errors)[-1] >= 1.5, errors


# -- T6: open flange ----------------------------------------------------------------------------------------

@pytest.mark.slow
def test_t6_open_flange_conserves_power_and_refines_monotonically():
    frequency = {"values": [10, 30, 60, 100], "unit": "GHz"}
    values = []
    for size in ("0.2 mm", "0.1 mm", "0.05 mm"):
        res = _run(docs.open_flange(frequency, size))
        s11 = res.scattering_parameter[:, 0, 0]
        balance = 1 - np.abs(s11) ** 2 - res.radiated_power[:, 0] / res.incident_power[:, 0]
        assert np.max(np.abs(balance)) <= 1e-10, balance
        values.append(s11)
    diffs = [np.max(np.abs(values[i + 1] - values[i])) for i in range(len(values) - 1)]
    assert all(a > b for a, b in zip(diffs, diffs[1:])), diffs


# -- results, summary and files -------------------------------------------------------------------------------

def test_summary_files_and_fields(tmp_path):
    doc = Document.from_dict(docs.coax_line({"values": [10, 20], "unit": "GHz"}, "0.1 mm", eps=4 + 0.08j))
    assert "ports ['bottom', 'top']" in doc.summary()
    result = run(doc, verbose=False)
    out = result.save(tmp_path / "out")
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == kind.TYPE and summary["result_format"] == kind.RESULT_FORMAT
    assert summary["fields_saved"] is True and summary["field_layout"] == kind.FIELD_LAYOUT
    assert summary["field_units"]["magnetic_field"] == "A/m" and summary["field_units"]["electric_field"] == "V/m"
    assert summary["field_units"]["scattering_parameter"] == "1" and summary["field_units"]["node_coordinates"] == "m"
    assert summary["scattering_parameter"]["unit"] == "1" and summary["input_impedance"]["unit"] == "Ohm"
    ports, frequencies, s = kind.read_scattering_json(out / "scattering.json")
    assert ports == ["bottom", "top"] and frequencies == [1e10, 2e10]
    assert np.array_equal(s, result.scattering_parameter)
    rows = (out / "scattering.csv").read_text(encoding="utf-8").splitlines()
    assert rows[0] == ",".join(kind._CSV_HEADER) and len(rows) == 1 + 2 * 4
    with np.load(out / "fields.npz") as saved:
        assert saved["magnetic_field"].shape == (2, 2, len(result.mesh.triangles))
        assert saved["electric_field"].shape == (2, 2, len(result.mesh.triangles), 2)
        assert np.array_equal(saved["scattering_parameter"], result.scattering_parameter)
    with pytest.raises(FileExistsError):
        result.save(out)


def test_fields_are_left_out_when_not_saved(tmp_path):
    tree = docs.radial_line("30 GHz", "0.1 mm")
    tree["results"] = {"save_fields": False}
    result = _run(tree)
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz") as saved:
        assert "magnetic_field" not in saved and "electric_field" not in saved
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["fields_saved"] is False and summary["input_impedance"]["re"][0][0] is None   # radial port


# -- refusals ------------------------------------------------------------------------------------------------

def _physics(tree):
    return tree["physics"]["em"]


def _refused(tree, match, path=None):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    text = str(caught.value)
    assert match in text, text
    if path is not None:
        assert caught.value.path == path or any(d.path == path for d in caught.value.diagnostics), text


@pytest.mark.parametrize("edit, match, path", [
    (lambda t: _physics(t).update(ports=[]), "name at least one port", "physics.em.ports"),
    (lambda t: _physics(t).update(ports=["bottom", "bottom"]), "listed twice", "physics.em.ports[1]"),
    (lambda t: _physics(t).update(ports=["lid"]), "'lid' is not a boundary name", "physics.em.ports[0]"),
    (lambda t: _physics(t).update(magnetic_walls=["top"]), "'top' is also in ports", "physics.em.magnetic_walls[0]"),
    (lambda t: _physics(t).update(open_boundary="bottom"), "'bottom' is also in ports", "physics.em.open_boundary[0]"),
    (lambda t: _physics(t).update(reference_impedance={"left": "50 Ohm"}), "'left' is not one of the ports",
     "physics.em.reference_impedance.left"),
    (lambda t: _physics(t).update(frequency="0 Hz"), "frequencies > 0 Hz", "physics.em.frequency"),
    (lambda t: t["materials"]["line"].update(relative_permittivity={"re": 2.0, "im": -0.1}), "passive",
     "materials.line.relative_permittivity.im"),
    (lambda t: t["materials"]["line"].update(relative_permeability=-1.0), "real part > 0", None),
    (lambda t: t.update(results={"plots": True}), "headless", "results.plots"),
])
def test_refusals_name_the_document_path(edit, match, path):
    tree = docs.coax_line("30 GHz", "0.1 mm")
    edit(tree)
    _refused(tree, match, path)


def test_the_axis_is_not_a_port():
    tree = docs.open_flange("30 GHz", "0.3 mm")
    _physics(tree)["ports"] = ["axis"]
    _refused(tree, "'axis' is the symmetry axis", "physics.em.ports[0]")


def test_the_solvers_own_refusals_name_the_physics_entry():
    # a frequency above the coax's TM01 cutoff is the solver's refusal, at the physics entry
    with pytest.raises(DocumentError) as caught:
        _run(docs.coax_line("2 THz", "0.1 mm"))
    assert caught.value.code == "E-CONTRACT" and caught.value.path == "physics.em", str(caught.value)
    assert "'bottom'" in str(caught.value)


def test_stage_api_is_refused():
    import simcase
    doc = Document.from_dict(docs.coax_line("30 GHz", "0.1 mm"))
    with pytest.raises(DocumentError, match="use run\\(document\\) for em.tm0_axisymmetric"):
        simcase.build_mesh(doc)
