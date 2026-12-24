"""galerkin._magnetostatics_p2._ray_integrals leaves out the series terms below rounding: the values are those of the full
56-term series bit for bit."""

import numpy as np

import galerkin._magnetostatics_p2 as ms


def _all_terms(a, x, kmax):
    sums, power = np.zeros((len(x), kmax + 1)), np.ones_like(x)
    for n in range(56):
        sums += power[:, None]/(n + 1.0 + np.arange(kmax + 1))[None, :]
        power = power*(-x)
    return sums/a[:, None]


def test_the_short_series_equals_the_full_one_bit_for_bit():
    rng = np.random.default_rng(5)
    x = np.concatenate([[0.0, 0.5, -0.5, 1e-300, -1e-18, 1e-9], rng.uniform(-0.5, 0.5, 20000),
                        rng.choice([-1.0, 1.0], 20000)*10.0**rng.uniform(-18, np.log10(0.5), 20000)])
    a = 2.0**rng.integers(-20, 7, len(x))                                # powers of two: b/a gives x back exactly
    for kmax in (2, 3):
        assert np.array_equal(ms._ray_integrals(a, a*x, kmax), _all_terms(a, x, kmax))
    assert ms._ray_integrals(np.zeros(0), np.zeros(0), 3).shape == (0, 4)
