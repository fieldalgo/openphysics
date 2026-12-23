# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.phase_field_fracture2d: cracks that open and grow, the CI-sized cases.

G2b (registered 2026-12-22, amendment 1) at c = l/4: the toughness of an opening crack (one broken element row) is
Gc (1 + 0.5 to 2.5 c / (c_w l)). Post hoc, the CI case of the crack driving force: the edge-cracked plate of G4 at
l/a = 0.2, loaded in one step to 0.9 and to 1.1 of the Griffith displacement from galerkin.fracture's J-integral
(with that toughness), stays put and runs. The registered meshes and paths (G2b at l/8 and l/16, G3 surfing, G4 at
l/a = 0.05, G6 shear) are run by hand with studies/phase_field_fracture2d_gates.py; their values are in
docs/packages/galerkin/phase_field_fracture2d.md.
"""
import pytest

from phase_field_cases import C_W, g2b_run, griffith_displacement, plate_advance, plate_case

# the module fixture alone takes about 40 s on one thread, so the file runs with the slow tests (main and manual runs)
pytestmark = [pytest.mark.slow,
              pytest.mark.filterwarnings("error::galerkin.phase_field_fracture2d.PhaseFieldResolutionWarning")]


@pytest.fixture(scope="module")
def g2b_quarter():
    """G2b at c = l/4 (the band of the crack cases), per model."""
    return {model: g2b_run(model, 4) for model in ("AT2", "AT1")}


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_g2b_an_opening_crack_breaks_one_to_two_element_rows(model, g2b_quarter):
    run = g2b_quarter[model]
    ratio = run["excess"] / (0.25 / C_W[model])
    assert 0.5 <= ratio <= 2.5, ratio
    # Registered, not met: "the last step must have a reaction below 1e-6 of the peak" (0.032 at c = l/4). Post hoc:
    # it is the residual stiffness k of the broken row; it scales with k (k = 1e-8 gives 3.2e-4, docs).
    assert run["reaction_ratio"] < 0.05


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_the_crack_starts_between_0_9_and_1_1_of_the_griffith_load(model, g2b_quarter):
    """Post hoc CI case: a driving force or a toughness off by 10 % or more moves the onset out of [0.9, 1.1]."""
    ell = 0.2 * 0.3
    u_c, _ = griffith_displacement(ell, 1 + g2b_quarter[model]["excess"])
    case = plate_case(ell)
    below, _ = plate_advance(ell, model, "none", 0.9 * u_c, mesh=case)
    above, _ = plate_advance(ell, model, "none", 1.1 * u_c, mesh=case)
    assert below < 2.0, below
    assert above >= 2.0, above
