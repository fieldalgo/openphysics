# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``combine_modal_responses`` with the Lindley-Yow coefficient against the published reactions of the piping benchmark BM3 of
NUREG/CR-6645, on modes from a separate frame model (``piping_benchmark_reference``).

The bounds, 5 % for each of the 30 reactions and 1 % for their median, were set after a trial of the formula on that model and
before it was in the package (2026-12-24).
"""
import numpy as np
import piping_benchmark_reference as bm3
import pytest

from galerkin.response_spectrum3d import DesignSpectrum, combine_modal_responses, rigid_response_coefficient


@pytest.fixture(scope="module")
def model():
    frequency, modal, whole = bm3.solve()
    f = frequency[:bm3.MODES]
    spectrum = DesignSpectrum(modal_damping_ratio=0.01, frequency=bm3.SPECTRUM_FREQUENCY, spectral_acceleration=bm3.SPECTRUM)
    peaks = modal[:bm3.MODES] * spectrum.spectral_acceleration_at(frequency=f)[:, None]
    missing = (whole - modal[:bm3.MODES].sum(axis=0)) * bm3.ZERO_PERIOD
    return f, spectrum, peaks, missing


def test_the_frame_model_has_the_published_frequencies(model):
    assert np.abs(model[0] / bm3.PUBLISHED_FREQUENCY - 1).max() < 0.0055


def test_the_thirty_reactions_are_the_published_ones(model):
    f, spectrum, peaks, missing = model
    share = rigid_response_coefficient(frequency=f, spectrum=spectrum, zero_period_acceleration=bm3.ZERO_PERIOD)
    assert share.min() > 0.1 and share.max() <= 1
    more = dict(frequency=f, modal_damping_ratio=0.01, combination="cqc")
    error = np.abs(combine_modal_responses(peaks, **more, rigid_response_coefficient=share, missing_mass_response=missing)
                   / bm3.PUBLISHED_REACTION - 1)
    print(f"BM3: median {np.median(error):.2%}, largest {error.max():.2%}")
    assert error.max() < 0.05 and np.median(error) <= 0.01
    apart = np.sqrt(combine_modal_responses(peaks, **more) ** 2 + missing ** 2)              # the ordinary combination
    assert np.median(np.abs(apart / bm3.PUBLISHED_REACTION - 1)) > 0.2
