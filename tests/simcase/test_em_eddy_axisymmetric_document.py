# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""em.eddy_current_axisymmetric documents: the coil impedance matrix through simcase.

Criteria registered before the document path produced a result (summarized in
docs/packages/simcase/em_axisymmetric.md, "Validation"):

- D1: the document result equals coil_impedance_matrix called on the document's own mesh with the
  same SI inputs, bit for bit;
- E1: X-E1 (a copper cylinder in a long solenoid) through a document against
  refsol.eddy_current_axisymmetric.coil_on_cylinder_impedance, delta/a in {1, 0.3}, three levels
  (global element size 0.1/2^L mm, cylinder size (delta/8)/2^L): finest relative error of R and of L
  <= 5e-3, |error| strictly decreasing, observed order of the last pair >= 1.5;
- E2: the X-E1 document at 0 Hz (level 1, mu_r 100) has R = 0 and L equal to
  galerkin.magnetostatics.inductance_matrix x N^2 on the same mesh,
  |L_doc - N^2 L_ms| <= 1e-10 max|N^2 L_ms|;
- E3: two coils over a plate: Z symmetric within 1e-12 max|Z| (L within 1e-12 max|L|), eigenvalues
  of R >= -1e-12 max|Z|, eigenvalues of L >= 0.
"""
import copy
import json
import math

import numpy as np
import pytest
from scipy.constants import mu_0

import em_axisymmetric_documents as docs
from refsol import eddy_current_axisymmetric as reference
from simcase import Document, DocumentError, run
from simcase import em_axisymmetric as common
from simcase import em_eddy_axisymmetric as kind


def _engine(tree):
    """(document result, direct engine result on the document's own mesh)."""
    from galerkin.eddy_current_axisymmetric import coil_impedance_matrix
    doc = Document.from_dict(copy.deepcopy(tree))
    result = run(doc, verbose=False)
    mesh, region_materials, _ = common.mesh(Document.from_dict(copy.deepcopy(tree)))
    direct = coil_impedance_matrix(mesh, **kind.solver_call(doc, mesh, region_materials))
    return result, direct, mesh


# -- D1 -----------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("which", ["cylinder", "two_coils"])
def test_d1_the_document_result_is_the_engine_result_on_its_own_mesh(which):
    tree = (docs.cylinder({"values": [0, 1000, 30000], "unit": "Hz"}) if which == "cylinder"
            else docs.two_coils({"values": [0, 3000, 30000], "unit": "Hz"}))
    result, direct, mesh = _engine(tree)
    assert np.array_equal(result.mesh.nodes, mesh.nodes) and np.array_equal(result.mesh.triangles, mesh.triangles)
    assert result.coils == list(direct.coils)
    for key in ("frequency", "impedance", "resistance", "inductance"):
        assert np.array_equal(getattr(result, key), getattr(direct, key)), key


# -- E1: X-E1 through a document ---------------------------------------------------------------------------

def _order(errors):
    errors = np.abs(np.asarray(errors, dtype=float))
    return np.log2(errors[:-1] / errors[1:])


@pytest.mark.slow
@pytest.mark.parametrize("ratio", [1.0, 0.3])
def test_e1_cylinder_in_a_solenoid_through_a_document(ratio):
    a = docs.CYLINDER["a"] * 1e-3
    delta = ratio * a
    f = 1.0 / (np.pi * mu_0 * docs.SIGMA * delta ** 2)
    g = docs.CYLINDER
    exact = reference.coil_on_cylinder_impedance(
        position=(g["a"] * 1e-3, g["b"] * 1e-3, g["c"] * 1e-3), length=g["h"] * 1e-3,
        electrical_conductivity=docs.SIGMA, frequency=f)
    z_ref = complex(exact.impedance)                         # refsol: Z = R - i omega L, exp(-i omega t)
    r_ref, l_ref = z_ref.real, -z_ref.imag / (2 * np.pi * f)
    r_err, l_err = [], []
    for level in range(3):
        size = f"{0.1 / 2 ** level!r} mm"
        rod = f"{delta * 1e3 / 8 / 2 ** level!r} mm"
        result = run(Document.from_dict(docs.cylinder(f"{f!r} Hz", element_size=size, cylinder_size=rod)),
                     verbose=False)
        r_err.append((result.resistance[0, 0, 0] - r_ref) / r_ref)
        l_err.append((result.inductance[0, 0, 0] - l_ref) / l_ref)
    for errors in (r_err, l_err):
        assert abs(errors[-1]) <= 5e-3, errors
        assert abs(errors[0]) > abs(errors[1]) > abs(errors[2]), errors
        assert _order(errors)[-1] >= 1.5, errors


# -- E2: X-E4 through a document ---------------------------------------------------------------------------

def test_e2_zero_frequency_is_the_magnetostatic_inductance_on_the_same_mesh():
    from galerkin.magnetostatics import inductance_matrix
    tree = docs.cylinder("0 Hz", mu_r=100.0, element_size="0.05 mm", cylinder_size="0.0625 mm")
    result, _direct, mesh = _engine(tree)
    assert np.all(result.resistance == 0)
    mu_r = {r: (100.0 if r == "rod" else 1.0) for r in mesh.region_names}
    static = inductance_matrix(mesh, relative_permeability=mu_r, conductors={"coil": "winding"},
                               coordinate_system="axisymmetric")
    expected = np.asarray(static) * 1 ** 2                       # one turn: N^2 L_ms
    # relative to the largest entry (the registered form, amended before the result)
    assert np.max(np.abs(result.inductance[0] - expected)) <= 1e-10 * np.max(np.abs(expected))


# -- E3: identities ------------------------------------------------------------------------------------------

@pytest.mark.parametrize("frequency", ["0 Hz", "3 kHz", "30 kHz"])
def test_e3_reciprocity_and_passivity_of_two_coils(frequency):
    result = run(Document.from_dict(docs.two_coils(frequency)), verbose=False)
    z, r, l = result.impedance[0], result.resistance[0], result.inductance[0]
    scale = np.max(np.abs(z)) if np.any(z) else np.max(np.abs(l))
    assert np.max(np.abs(z - z.T)) <= 1e-12 * max(scale, 1e-300)
    assert np.max(np.abs(l - l.T)) <= 1e-12 * np.max(np.abs(l))
    assert np.min(np.linalg.eigvalsh((r + r.T) / 2)) >= -1e-12 * max(scale, 1e-300)
    assert np.min(np.linalg.eigvalsh((l + l.T) / 2)) >= 0


# -- results, summary and files -------------------------------------------------------------------------------

def test_summary_files_and_units(tmp_path):
    doc = Document.from_dict(docs.two_coils({"values": [0, 3000], "unit": "Hz"}))
    assert "coils: low (region low, 40 turns), high (region high, 60 turns)" in doc.summary()
    result = run(doc, verbose=False)
    out = result.save(tmp_path / "out")
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == kind.TYPE and summary["result_format"] == kind.RESULT_FORMAT
    assert summary["impedance"]["unit"] == "Ohm" and summary["inductance"]["unit"] == "H"
    assert summary["time_convention"] == "exp(-i omega t)" and summary["coordinate_system"] == "axisymmetric"
    assert summary["coils"] == {"low": {"region": "low", "turn_count": 40}, "high": {"region": "high", "turn_count": 60}}
    coils, frequencies, z, r, l = kind.read_impedance_json(out / "impedance.json")
    assert coils == ["low", "high"] and frequencies == [0.0, 3000.0]
    assert np.array_equal(z, result.impedance) and np.array_equal(r, result.resistance)
    assert np.array_equal(l, result.inductance)
    rows = (out / "impedance.csv").read_text(encoding="utf-8").splitlines()
    assert rows[0] == ",".join(kind._CSV_HEADER) and len(rows) == 1 + 2 * 4
    with np.load(out / "fields.npz") as saved:
        assert np.array_equal(saved["impedance"], result.impedance)
        assert set(saved.files) - {"metadata_json"} <= set(summary["field_units"]) | {"triangles", "triangle_regions",
                                                                                         "region_names"}
    with pytest.raises(FileExistsError):
        result.save(out)


def test_the_command_line_runs_a_document(tmp_path):
    import subprocess
    import sys
    path = tmp_path / "coil.json"
    path.write_text(json.dumps(docs.cylinder("1 kHz")), encoding="utf-8")
    done = subprocess.run([sys.executable, "-m", "simcase", "run", "-q", "-o", str(tmp_path / "out"), str(path)],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert (tmp_path / "out" / "impedance.json").is_file()


# -- refusals ------------------------------------------------------------------------------------------------

def _refused(tree, match, path=None, code=None):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    text = str(caught.value)
    assert match in text, text
    if path is not None:
        assert any(d.path == path for d in caught.value.diagnostics) or caught.value.path == path, text
    if code is not None:
        assert code in text or any(d.code == code for d in caught.value.diagnostics), text


def _changed(edit, frequency="1 kHz"):
    tree = docs.cylinder(frequency)
    edit(tree)
    return tree


def _physics(tree):
    return tree["physics"]["em"]


def _component(tree):
    return tree["geometry"]["components"]["c"]


@pytest.mark.parametrize("edit, match, path", [
    (lambda t: _physics(t)["coils"]["coil"].update(region="nowhere"), "'nowhere' is not a material region",
     "physics.em.coils.coil.region"),
    (lambda t: _physics(t)["coils"].update(other={"region": "winding", "turn_count": 2}),
     "also the winding of coil 'coil'", "physics.em.coils.other.region"),
    (lambda t: t["materials"]["wire"].update(electrical_conductivity="1 S/m"), "a stranded coil carries no eddy",
     "materials.wire.electrical_conductivity"),
    (lambda t: t["materials"]["copper"].update(relative_permeability={"re": 2, "im": 0.1}), "a real relative_perm",
     "materials.copper.relative_permeability"),
    (lambda t: _physics(t).update(flux_walls=["axis"]), "'axis' is the symmetry axis", "physics.em.flux_walls[0]"),
    (lambda t: _physics(t).update(flux_walls=["right", "right"]), "listed twice", "physics.em.flux_walls[1]"),
    (lambda t: _physics(t).update(flux_walls=["lid"]), "'lid' is not a boundary name", "physics.em.flux_walls[0]"),
    (lambda t: _physics(t).update(coils={}), "name at least one coil", "physics.em.coils"),
    (lambda t: _physics(t)["coils"]["coil"].update(turn_count=0), "turn_count", None),
    (lambda t: t.update(results={"save_fields": True}), "has no field to save", "results.save_fields"),
    (lambda t: t.update(study={"type": "sweep", "parameter": "physics.em.frequency",
                               "values": {"unit": "Hz", "values": [1000, 2000]}}), "supports only", "study.type"),
    (lambda t: _component(t).update(dimension="2d", depth=None), "write \"axisymmetric\"",
     "geometry.components.c.dimension"),
    (lambda t: _component(t)["background"].update(material=None), "needs a background material", None),
    (lambda t: _component(t)["features"][0].update(material="steel"), "has no record in materials", None),
])
def test_refusals_name_the_document_path(edit, match, path):
    _refused(_changed(edit), match, path)


def test_a_flux_wall_on_an_interface_selection_is_refused():
    tree = docs.cylinder("1 kHz")
    _component(tree)["selections"] = {"skin": {"boundary": {"between": ["rod", "background"]}}}
    _physics(tree)["flux_walls"] = ["skin"]
    _refused(tree, "holds an interface between two regions", "physics.em.flux_walls[0]")


def test_the_solvers_own_refusals_come_back_as_geometry_errors():
    # an annulus (xmin > 0) has no axis: without a flux wall the potential is not fixed anywhere
    tree = docs.cylinder("1 kHz")
    _component(tree)["domain"]["xmin"] = 0.5
    for f in _component(tree)["features"]:
        if f["name"] == "rod":
            f.update(x=0.5, w=0.5)
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(tree), verbose=False)
    assert caught.value.code == "E-CONTRACT" and caught.value.path == "physics.em", str(caught.value)


def test_stage_api_is_refused():
    import simcase
    doc = Document.from_dict(docs.cylinder("1 kHz"))
    with pytest.raises(DocumentError, match="use run\\(document\\) for em.eddy_current_axisymmetric"):
        simcase.build_mesh(doc)
