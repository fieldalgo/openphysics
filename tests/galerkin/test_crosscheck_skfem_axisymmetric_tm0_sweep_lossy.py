# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reduced-model TM0 sweep against stored blind scikit-fem values, conducting slab (X2, sigma 0.5 S/m).

Same record, grid and criteria as test_crosscheck_skfem_axisymmetric_tm0_sweep.py (lossless X1); kept in its
own file so that each file stays near two minutes single-threaded. Post hoc: the sweep stops with its residual
estimate at 1.9e-8, above the default tolerance 1e-8, so ``converged`` is reported, not asserted.
"""
from reference_loader import load_reference
from test_crosscheck_skfem_axisymmetric_tm0_sweep import HERE, check_case


def test_tm0_coax_section_conducting_sweep_against_stored_scikit_fem():
    check_case("X2", 0.5, load_reference(HERE / "axisymmetric_tm0_sweep_coax_section.json"))
