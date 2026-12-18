# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The tests' PEC Mie series (mie_pec_series.py) against stored miepython 3.4.0 values (code-to-code, M4).

The stored record (reference_values/miepython/pec_sphere_ka1.json) holds miepython's unnormalized amplitudes
S1, S2 (exp(-i omega t)) of a perfectly conducting sphere with ka = 1 at 18 angles, and Q_sca, generated in a
separate environment. miepython is never imported here. The analytical gates of test_radiation3d_mie.py use
mie_pec_series.py; this test checks that series. Gate, registered before the comparison: largest relative
difference <= 1e-10 for S1, S2 and Q_sca.
"""
from pathlib import Path

import numpy as np
from reference_loader import load_reference

import mie_pec_series

HERE = Path(__file__).resolve().parent


def test_m4_series_against_miepython():
    ref = load_reference(HERE / "reference_values/miepython/pec_sphere_ka1.json")
    a = ref.arrays
    x = float(ref.inputs["size_parameter"])
    s1, s2 = mie_pec_series.amplitudes(x, np.asarray(a["mu"]))
    gaps = [np.max(np.abs(s1 - a["s1"]) / np.abs(a["s1"])), np.max(np.abs(s2 - a["s2"]) / np.abs(a["s2"])),
            abs(mie_pec_series.scattering_efficiency(x) - float(a["qsca"][0])) / float(a["qsca"][0])]
    print("miepython PEC sphere: S1, S2, Q_sca relative differences", gaps)
    assert max(gaps) <= 1e-10
