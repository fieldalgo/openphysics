# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.rans: every solve warns that the module is experimental, naming the skin-friction error and the page,
and the capability tables mark the row experimental."""
import warnings
from pathlib import Path

import pytest

import rans_cases as rc
from galerkin.rans import RansExperimentalWarning, solve_rans_spalart_allmaras_2d

ROOT = Path(__file__).resolve().parents[2]


def test_every_solve_warns_once_with_the_friction_error_and_the_page():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result, _exact, _mesh = rc.solve_ms1(8, start="exact")
    ours = [w for w in caught if w.category is RansExperimentalWarning]
    assert len(ours) == 1
    text = str(ours[0].message)
    assert "13 to 17 %" in text and "2.6 to 6.6 %" in text and "skin friction" in text and "docs/packages/galerkin/rans.md#validation" in text
    assert ours[0].filename == __file__ or ours[0].filename.endswith("rans_cases.py")    # points at the caller
    assert result.iteration_count >= 0


def test_a_refused_call_warns_too():
    with pytest.warns(RansExperimentalWarning), pytest.raises(ValueError, match="mass_density"):
        solve_rans_spalart_allmaras_2d(rc.ms1_mesh(8), mass_density=0.0, dynamic_viscosity=1e-6, wall_tags=("bottom",))


def test_the_capability_tables_mark_the_row_experimental():
    en = (ROOT / "docs" / "capabilities.md").read_text(encoding="utf-8")
    ko = (ROOT / "docs" / "locales" / "ko" / "pages" / "capabilities.md").read_text(encoding="utf-8")
    assert "Turbulence (RANS, Spalart-Allmaras) (experimental)" in en
    assert "난류(RANS, Spalart-Allmaras)(실험적)" in ko
