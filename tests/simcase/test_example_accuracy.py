# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The values that the corrected examples print are near the true ones (docs/packages/simcase/example_accuracy.md).

The references were computed on 2027-01-02 on finer meshes: for the bracket ten-node tetrahedra (scikit-fem), for the others the same
type on smaller elements. Registered before measuring: within 5 %, or the document says how far off it is.
"""
import json
import runpy
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

ROOT = Path(__file__).resolve().parents[2]


def solved(name):
    data = json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))
    return run(Document.from_dict(data), verbose=False)


def test_the_bimorph_bends_as_far_as_on_a_fine_second_order_mesh():
    result = solved("piezoelectric_bimorph")
    assert np.linalg.norm(result.displacement, axis=1).max() == pytest.approx(6.895e-6, rel=0.05)
    assert not [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]


def test_the_capacitor_discharge_heats_the_plate_as_on_a_fine_mesh():
    assert solved("transient_eddy_capacitor_discharge").joule_power.max() == pytest.approx(186.5, rel=0.05)


def test_the_cohesive_beam_cracks_as_far_as_on_a_fine_mesh():
    solution = solved("cohesive_double_cantilever_beam").solution
    assert solution.delaminated_length[-1] - 0.010 == pytest.approx(2.695e-3, rel=0.05)
    assert solution.force_per_depth.max() == pytest.approx(9568.0, rel=0.05)


def test_the_tension_bar_answers_as_on_a_fine_mesh():
    reference = [2.406e-6, 3.041e-6, 1.398e-5, 2.343e-5, 1.957e-5, 8.418e-6]
    np.testing.assert_allclose(solved("prestressed_harmonic_tension_bar").maximum_displacement_amplitude, reference, rtol=0.05)


def test_the_motor_bracket_says_how_far_off_it_is():
    """Links take linear tetrahedra only, so 5 % is out of reach in twice the time: 13 %, as the accepted warning says."""
    result = solved("motor_bracket_modes")
    first = float(result.summary()["modes"][0]["frequency"]["value"])
    assert 1.12 < first / 409.8 < 1.14
    [warning] = [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert "13 % above the 410 Hz" in warning.acknowledged


def test_the_python_cantilevers_bend_as_on_a_fine_second_order_mesh():
    example = lambda name: runpy.run_path(str(ROOT / "examples" / "galerkin" / f"{name}.py"))  # noqa: E731
    first, _, tip = example("cantilever_frequency_response_3d")["cantilever_frequency_response"]()
    assert first == pytest.approx(681.0, rel=0.01)
    assert abs(tip[0]) == pytest.approx(3.1935e-6, rel=0.01) and abs(tip[3]) == pytest.approx(77.43e-6, rel=0.01)
    _, response = example("cantilever_random_vibration_3d")["cantilever_random_vibration"]()
    assert response.natural_frequency[0] == pytest.approx(686.8, rel=0.01)
    first, _, tip = example("structural_transient_3d")["cantilever_pulse"]()
    assert first == pytest.approx(681.0, rel=0.01) and tip.max() == pytest.approx(2.989e-6, rel=0.01)
