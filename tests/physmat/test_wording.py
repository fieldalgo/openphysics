# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``told_apart``: a refusal that compares two values never shows them as the same number."""
import math
from pathlib import Path

import pytest

from physmat import _wording
from physmat.kernels import told_apart

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("values, spec, texts", [
    ((1.0, 2.0), ".6g", ["1", "2"]),                                       # as before where they read differently
    ((300.0, 1000.0, 1200.4), ".6g", ["300", "1000", "1200.4"]),
    ((1.0, 1.0000001), ".6g", ["1", "1.0000001"]),
    ((100.0, 100.0 + 1e-7), ".6g", ["100", "100.0000001"]),
    ((5.0, 5.0), ".6g", ["5", "5"]),                                       # equal values stay short
    ((0.0, 1e-300), ".6g", ["0", "1e-300"]),
    ((300.02, 300.0, 1000.0), (".4g", ".6g", ".6g"), ["300.02", "300", "1000"]),
    ((0.501, 0.5), ".2f", ["0.501", "0.500"]),
    ((-1.0, 1.0), ".3e", ["-1.000e+00", "1.000e+00"])])
def test_texts(values, spec, texts):
    assert told_apart(*values, spec=spec) == texts


@pytest.mark.parametrize("value", [1.0, 1.1, 1e-9, 299.99, 6.02e23])
def test_neighbouring_doubles_read_differently(value):
    a, b = told_apart(value, math.nextafter(value, math.inf), spec=".3g")
    assert float(a) != float(b)


def test_galerkin_has_the_same_file():
    other = ROOT / "packages" / "galerkin" / "src" / "galerkin" / "_wording.py"
    assert other.read_text(encoding="utf-8") == Path(_wording.__file__).read_text(encoding="utf-8")
