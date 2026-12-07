# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Added after the results: the closed-form references of test_linear_buckling3d agree with refsol.buckling.

test_linear_buckling3d writes its Engesser column references and Bryan's plate reference by hand. This
cross-check, added after the convergence results, compares them with the independent implementation in
refsol.buckling to 1e-12. The registered references and gates in test_linear_buckling3d are unchanged.
"""
import numpy as np
import pytest
from refsol import buckling

import test_linear_buckling3d as case

COLUMNS = {  # case: (refsol kind, inertia, area, the reference written in test_linear_buckling3d)
    "a": ("clamped-free", case.B**4/12, case.B**2, case.engesser(np.pi**2/4, case.B**4/12, case.B**2)),
    "b": ("clamped-clamped", case.B**4/12, case.B**2, case.engesser(4*np.pi**2, case.B**4/12, case.B**2)),
    "c": ("pinned-pinned", 1.5*case.B*case.B**3/12, 1.5*case.B**2,
          case.engesser(np.pi**2, 1.5*case.B*case.B**3/12, 1.5*case.B**2)),
}


def test_cowper_factor_matches_refsol():
    assert abs(case.KAPPA/buckling.cowper_shear_correction(poisson_ratio=case.NU, kind="rectangle") - 1) <= 1e-12


@pytest.mark.parametrize("name", sorted(COLUMNS))
def test_engesser_column_references_match_refsol(name):
    kind, inertia, area, written = COLUMNS[name]
    result = buckling.shear_column(youngs_modulus=case.E, shear_modulus=case.G, second_moment_of_area=inertia,
                                   cross_section_area=area, shear_correction_factor=case.KAPPA, length=case.L,
                                   kind=kind, shear_model="engesser")
    assert abs(written/result.critical_force - 1) <= 1e-12, (written, result.critical_force)
    if kind == "clamped-clamped":
        assert result.mode_symmetry == "symmetric"


@pytest.mark.parametrize("thickness", [0.002, 0.001])
def test_bryan_plate_reference_matches_refsol(thickness):
    side = 0.1
    rigidity = case.E*thickness**3/(12*(1 - case.NU**2))
    written = 4*np.pi**2*rigidity/side**2                      # as in test_linear_buckling3d.plate
    result = buckling.plate_simply_supported(youngs_modulus=case.E, poisson_ratio=case.NU, thickness=thickness,
                                             length=(side, side))
    assert abs(written/result.critical_force_per_length - 1) <= 1e-12, (written, result.critical_force_per_length)
    assert result.half_wave_count == (1, 1)
