# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``em.driven3d`` example: a guide with a lossy dielectric slab, against TE10 closed forms.

The references are written in ``waveguide_reference.py``. Bounds (registered before the example existed): the
empty guide within 2e-3 at order 2 and h = a / 4; the lossless slab within 1e-2 at h = a / 8, closer than at a / 4;
the lossy slab's lost power fraction within 1e-2 of the closed form's and positive; reciprocity within 1e-9 of
max |S|; the example solved on its mesh equal to ``simcase.run`` bit for bit.
"""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, build_thermal3d_mesh, examples, solve_em_driven3d  # noqa: E402
from waveguide_reference import empty_guide, lost_power_fraction, slab_guide  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "em_driven3d_dielectric_slab.json"
A, LENGTH, Z1, Z2, F = 0.02, 0.04, 0.015, 0.025, 10e9


def example(element_size=None, eps=None):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    if element_size:
        data["mesh"]["element_size"] = element_size
    if eps is not None:
        data["materials"]["dielectric"]["relative_permittivity"] = eps
    return data


def run(data):
    return simcase.run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def test_the_example_is_printed_by_simcase_example():
    assert examples.EXAMPLES["em_driven3d_dielectric_slab"] == example()


def test_a1_the_empty_guide_is_exp_i_beta_l():
    data = example()
    data["geometry"]["components"]["guide"]["features"] = []
    data["materials"] = {}
    s = run(data).scattering_parameter
    assert np.max(np.abs(s - empty_guide(F, A, LENGTH))) <= 2e-3


def test_a2_the_lossless_slab_converges_to_the_closed_form():
    ref = slab_guide(F, A, LENGTH, Z1, Z2, 2.2)
    coarse = np.max(np.abs(run(example("5 mm", 2.2)).scattering_parameter - ref))
    fine = np.max(np.abs(run(example("2.5 mm", 2.2)).scattering_parameter - ref))
    assert fine <= 1e-2 and fine < coarse, (coarse, fine)


def test_a2_a3_the_lossy_slab_loses_the_closed_form_s_power_and_is_reciprocal():
    s = run(example()).scattering_parameter
    lost = lost_power_fraction(s)
    ref = lost_power_fraction(slab_guide(F, A, LENGTH, Z1, Z2, 2.2 + 0.02j))
    assert np.all(np.abs(lost - ref) <= 1e-2) and np.all(lost > 0), (lost, ref)
    assert np.all((lost >= -1e-9) & (lost <= 1))
    assert abs(s[0, 1] - s[1, 0]) <= 1e-9 * np.max(np.abs(s))


def test_i5_the_example_solved_on_its_mesh_equals_run_bit_for_bit():
    data = example()
    ref = run(data)
    got = solve_em_driven3d(copy.deepcopy(data), build_thermal3d_mesh(data), verbose=False)
    a, b = got.arrays(), ref.arrays()
    assert set(a) == set(b) and len(got.fields) == 2
    for key in a:
        assert np.asarray(a[key]).tobytes() == np.asarray(b[key]).tobytes(), key


def test_the_cli_saves_the_fields_and_the_scattering_layout(tmp_path):
    from simcase.cli import main
    assert main(["run", str(EXAMPLE), "-o", str(tmp_path / "out"), "-q"]) in (0, None)
    saved = np.load(tmp_path / "out" / "fields.npz")
    ref = run(example())
    assert saved["electric_field"].shape == (2, len(ref.mesh.tets), 3)
    assert saved["scattering_parameter"].tobytes() == ref.scattering_parameter.tobytes()
    ports, frequencies, matrices, order = simcase.em_driven3d.read_scattering_json(tmp_path / "out" / "scattering.json")
    assert (ports, frequencies, order) == (["port_in", "port_out"], [F], 2)
    assert matrices[0].tobytes() == ref.scattering_parameter.tobytes()
