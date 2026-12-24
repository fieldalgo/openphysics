# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``piezoelectric.harmonic3d`` with material losses: ``materials.<m>.mechanical_loss_factor`` and
``materials.<m>.loss_tangent`` reach ``galerkin.piezoelectric3d.solve_piezoelectric_harmonic_3d`` as region tables
(checks registered 2026-12-20, row S; the engine's physics is checked by tests/galerkin/test_piezoelectric3d_damping.py).

- S1: a document with both losses against the engine called directly with arguments this test builds, P1 and P2:
  SHA-256 of every output equal; also on the ``mesh3d_from_arrays`` read-back.
- S2: the loss keys are refused for ``piezoelectric.modes3d`` and ``piezoelectric.static3d`` with code and path;
  negative and above-1 values are E-DOMAIN at their material path; viscous damping keys stay refused.
- SE: explain lists the loss keys.
"""
import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin.piezoelectric3d import solve_piezoelectric_harmonic_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays,  # noqa: E402
                     piezoelectric3d, run, solve_piezoelectric_harmonic3d)

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
ETA, TAN_DELTA = 0.01, 0.004


def lossy(order=2, **materials):
    data = json.loads((EXAMPLES / "piezo_thickness_admittance.json").read_text(encoding="utf-8"))
    data["materials"]["pzt4"].update({"mechanical_loss_factor": ETA, "loss_tangent": TAN_DELTA, **materials})
    data["physics"]["drive"]["element_order"] = order
    # 2.007 MHz is the column's lossless resonance: finite with loss
    data["physics"]["drive"]["frequency"] = {"unit": "MHz", "values": [0.5, 2.007314, 2.5]}
    return data


def _sha(r):
    h = hashlib.sha256()
    for a in (r.dof_coordinates, r.frequency, r.displacement, r.electric_potential, r.reaction_force,
              *[d[k] for d in (r.charge, r.electrode_potential, r.electrode_current) for k in sorted(d)]):
        a = np.ascontiguousarray(np.asarray(a))
        h.update(str((a.shape, a.dtype.str)).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    assert len([d for d in err.value.diagnostics if d.severity == "error"]) == 1
    return err.value


@pytest.mark.parametrize("order", [1, 2])
def test_s1_a_lossy_document_equals_the_direct_engine_call(order):
    data = lossy(order)
    result = run(Document.from_dict(data), verbose=False)
    mesh = build_thermal3d_mesh(data)
    regions = list(mesh.region_names)
    c, e, eps = piezoelectric3d.material_tensors(Document.from_dict(data), "pzt4")
    direct = solve_piezoelectric_harmonic_3d(
        mesh, elasticity_tensor={r: c for r in regions}, piezoelectric_stress_coefficient={r: e for r in regions},
        relative_permittivity={r: eps for r in regions}, mass_density={r: 7500.0 for r in regions},
        frequency=np.array([0.5e6, 2.007314e6, 2.5e6]), electrodes={"z0": ("z0", 0.0), "z1": ("z1", 1.0)},
        prescribed_displacement={"left": (0.0, None, None), "right": (0.0, None, None),
                                 "bottom": (None, 0.0, None), "top": (None, 0.0, None)},
        element_order=order, mechanical_loss_factor={r: ETA for r in regions},
        loss_tangent={r: TAN_DELTA for r in regions})
    assert _sha(result.response) == _sha(direct)
    assert np.all(np.isfinite(result.admittance)) and np.all(result.admittance.real > 0)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert _sha(solve_piezoelectric_harmonic3d(Document.from_dict(data), back, verbose=False).response) == _sha(direct)


def test_s1_zero_losses_equal_the_lossless_document():
    data = lossy(mechanical_loss_factor=0, loss_tangent=0.0)
    plain = copy.deepcopy(data)
    for key in ("mechanical_loss_factor", "loss_tangent"):
        del plain["materials"]["pzt4"][key]
    plain["physics"]["drive"]["frequency"] = {"unit": "MHz", "values": [0.5, 2.5]}
    data["physics"]["drive"]["frequency"] = {"unit": "MHz", "values": [0.5, 2.5]}
    a = run(Document.from_dict(data), verbose=False)
    b = run(Document.from_dict(plain), verbose=False)
    assert _sha(a.response) == _sha(b.response)


@pytest.mark.parametrize("key", ["mechanical_loss_factor", "loss_tangent"])
@pytest.mark.parametrize("example,entry", [("piezo_thickness_resonator.json", "pzt4"),
                                           ("piezoelectric_bimorph.json", "pzt4_poled_up")])
def test_s2_other_types_refuse_the_loss_keys(key, example, entry):
    data = json.loads((EXAMPLES / example).read_text(encoding="utf-8"))
    data["materials"][entry][key] = 0.01
    err = _refusal(lambda: Document.from_dict(data).validate())
    path = f"materials.{entry}.{key}"
    assert (err.code, err.path) == ("E-CONTRACT", path)
    readers = {"loss_tangent": "piezoelectric.harmonic3d only",       # a porous frame that moves has the other one too
               "mechanical_loss_factor": "piezoelectric.harmonic3d, acoustics.thermoviscous2d and acoustics.pressure3d "}
    assert readers[key] in str(err) and str(err).count(path) == 1


@pytest.mark.parametrize("key", ["mechanical_loss_factor", "loss_tangent"])
@pytest.mark.parametrize("value", [-0.1, 1.5])
def test_s2_loss_values_outside_0_to_1_are_e_domain(key, value):
    err = _refusal(lambda: Document.from_dict(lossy(**{key: value})).validate())
    path = f"materials.pzt4.{key}"
    assert (err.code, err.path) == ("E-DOMAIN", path)
    assert str(err).count(path) == 1


@pytest.mark.parametrize("key", ["loss_factor", "damping_ratio", "mass_proportional_damping_coefficient"])
def test_s2_viscous_damping_keys_stay_refused_and_name_the_material_losses(key):
    data = lossy()
    data["physics"]["drive"][key] = 0.01
    err = _refusal(lambda: Document.from_dict(data))
    assert (err.code, err.path) == ("E-CONTRACT", f"physics.drive.{key}")
    assert "mechanical_loss_factor" in str(err) and "loss_tangent" in str(err)


def test_se_explain_lists_the_loss_keys(tmp_path):
    path = tmp_path / "doc.json"
    path.write_text(json.dumps(lossy()), encoding="utf-8")
    out = subprocess.run([sys.executable, "-m", "simcase", "explain", str(path)], capture_output=True, text=True,
                         cwd=ROOT)
    assert out.returncode == 0, out.stderr
    for words in ('materials.pzt4.mechanical_loss_factor: "0.01" = 0.01',
                  'materials.pzt4.loss_tangent: "0.004" = 0.004'):
        assert words in out.stdout, (words, out.stdout[:3000])
