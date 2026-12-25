# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion, the P2D cell: the 1 mV voltage step estimate judged on S1-S6 and S11, and the
documentation example (P4) (slow).

The cases, the true error and the criteria are in lithium_ion_step_cases.py; the other cases are in
test_lithium_ion_step_estimate_small_errors.py and test_lithium_ion_step_estimate_s9.py. Every number printed here is
recorded on docs/packages/galerkin/lithium_ion.md ("Step estimate"); criteria that are registered, not met are
reported, not asserted.
"""
import warnings

import pytest

from lithium_ion_step_cases import LIMIT, check_case, judged

pytestmark = pytest.mark.slow


@pytest.mark.parametrize("name", ["S1", "S2", "S3", "S4", "S5", "S6", "S11"])
def test_a1_step_case(name):
    c = check_case(name)
    if judged(c) and c["error"] < LIMIT / 2:
        assert not c["warned"], f"P2: {name} is below LIMIT / 2 and warned"


# -- A1, P4: the documentation example gives no step warning ---------------------------------------------------------

DOC_EXAMPLE = """
import numpy as np
from galerkin import lithium_ion as li

c_ref = 1000.0                                  # the reference concentration of the made-up laws, mol/m^3
law = lambda f, df: li.ConcentrationLaw(f, (0.0, 1e5), df)
electrolyte = li.Electrolyte(
    initial_concentration=1200.0, transference_number=0.3,
    diffusion_coefficient=law(lambda c: 2.5e-10 * np.exp(-0.6 * (c / c_ref - 1)),
                              lambda c: -0.6 / c_ref * 2.5e-10 * np.exp(-0.6 * (c / c_ref - 1))),
    electrical_conductivity=law(lambda c: 1.2 * c / c_ref * np.exp(1 - c / c_ref),
                                lambda c: 1.2 / c_ref * np.exp(1 - c / c_ref) * (1 - c / c_ref)),
    thermodynamic_factor=law(lambda c: 1 + 0.6 * c / c_ref, lambda c: np.full_like(c, 0.6 / c_ref)))
negative = li.Electrode(
    thickness=80e-6, particle_radius=6e-6, porosity=0.33, active_material_volume_fraction=0.57,
    bruggeman_exponent=1.7, electrical_conductivity=150.0, maximum_concentration=30000.0,
    diffusion_coefficient=2e-14, intercalation_rate_constant=2e-6, initial_electrode_stoichiometry=0.8,
    open_circuit_potential=lambda x: 0.2 - 0.1 * x + 0.05 * np.log((1 - x) / x))
positive = li.Electrode(
    thickness=70e-6, particle_radius=4e-6, porosity=0.35, active_material_volume_fraction=0.55,
    bruggeman_exponent=1.6, electrical_conductivity=4.0, maximum_concentration=50000.0,
    diffusion_coefficient=1e-14, intercalation_rate_constant=1e-6, initial_electrode_stoichiometry=0.4,
    open_circuit_potential=lambda x: 4.0 - 0.6 * x + 0.05 * np.log((1 - x) / x))
cell = li.Cell(negative_electrode=negative, separator=li.Separator(thickness=20e-6, porosity=0.45,
               bruggeman_exponent=1.6), positive_electrode=positive, electrolyte=electrolyte, temperature=298.15)
head = 1e-3 * 1.2 ** np.arange(50)             # graded times: a small first step, growing steps
times = np.concatenate([[0.0], head[head < 5.0], np.arange(5.0, 4001.0, 5.0)])
result = li.solve_constant_current_discharge(cell, current_density=25.0, time=times, elements=(16, 4, 14),
                                             lower_voltage_cut_off=3.0)
"""


def test_a1_p4_the_documentation_example_gives_no_warning():
    scope = {}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        exec(DOC_EXAMPLE, scope)
    r = scope["result"]
    print(f"A1 P4 documentation example: {r.termination} at {r.time[-1]:.3f} s, largest estimate "
          f"{r.maximum_voltage_step_error_estimate * 1e3:.3g} mV, warnings {[str(w.message)[:60] for w in caught]}")
    assert r.termination == "voltage cut-off" and not caught
