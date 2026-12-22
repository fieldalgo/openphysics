# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The guided engine examples (docs/gallery.md, "Guided examples") run with --quick, draw their picture
and stay physically plausible. The bounds guard against a broken example; they are not acceptance gates."""
from pathlib import Path
import runpy

from PIL import Image
import pytest

ROOT = Path(__file__).resolve().parents[2]


def quick(name, tmp_path):
    picture = tmp_path / f"{name}.png"
    module = runpy.run_path(str(ROOT / "examples" / "galerkin" / f"{name}.py"))
    results = module["main"](["--quick", "--output", str(picture)])
    with Image.open(picture) as image:
        assert image.format == "PNG" and min(image.size) > 300
    return results


def test_chip_cooling_channel(tmp_path):
    (values,) = quick("chip_cooling_channel", tmp_path)
    assert values["pressure_drop"] == pytest.approx(12 * 1.8e-5 * 0.5 * 0.060 / 0.008**2, rel=1e-8)
    assert values["chip_temperature_rise"] == pytest.approx(27.31, rel=0.01)  # the finest mesh of the guide
    assert 9.9 < values["outlet_heat_rate_per_depth"] < 10.0
