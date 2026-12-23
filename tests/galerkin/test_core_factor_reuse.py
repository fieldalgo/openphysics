"""galerkin.core.factor_reuse: a factor is reused only for a bitwise-identical matrix, and released first."""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from galerkin.core.factor_reuse import KeptFactor, factor_bytes


def _matrix(scale=1.0):
    n = 30
    main = np.full(n, 4.0) * scale
    off = np.full(n - 1, -1.0)
    return sp.diags([off, main, off], [-1, 0, 1], format="csc")


class _Counting:
    def __init__(self):
        self.calls = 0

    def __call__(self, matrix):
        self.calls += 1
        return splu(matrix)


def test_identical_matrix_reuses_the_factor():
    counting = _Counting()
    kept = KeptFactor(counting)
    a = kept(_matrix())
    b = kept(_matrix())                        # a new object with the same arrays
    assert b is a and counting.calls == 1


def test_reused_solution_is_bitwise_a_fresh_factor():
    kept = KeptFactor(splu)
    rhs = np.linspace(-1.0, 2.0, 30)
    kept(_matrix())
    reused = kept(_matrix()).solve(rhs)
    fresh = splu(_matrix()).solve(rhs)
    assert reused.tobytes() == fresh.tobytes()


@pytest.mark.parametrize("change", ["value", "pattern", "dtype", "signed_zero"])
def test_any_change_factors_again(change):
    counting = _Counting()
    kept = KeptFactor(counting)
    base = _matrix()
    if change == "signed_zero":                # an explicitly stored +0.0 at (0, 5)
        coo = base.tocoo()
        base = sp.csc_matrix((np.append(coo.data, 0.0), (np.append(coo.row, 0), np.append(coo.col, 5))),
                             shape=base.shape)
        assert np.count_nonzero(base.data == 0.0) == 1
    first = kept(base)
    other = base.copy()
    if change == "value":
        other.data[3] = np.nextafter(other.data[3], np.inf)
    elif change == "pattern":
        other = (other + sp.csc_matrix(([1e-30], ([0], [7])), shape=other.shape)).tocsc()
    elif change == "dtype":
        other = other.astype(np.complex128)
    else:
        other.data[other.data == 0.0] = -0.0
        assert np.array_equal(other.data, base.data)     # equal as numbers, not as bits
    second = kept(other)
    assert second is not first and counting.calls == 2


def test_old_factor_released_before_the_next():
    seen = []

    def factor(matrix):
        seen.append(kept._lu is None)          # nothing kept while a new factor is made
        return splu(matrix)

    kept = KeptFactor(factor)
    kept(_matrix())
    kept(_matrix(2.0))
    assert seen == [True, True]


def test_a_failing_factor_is_not_kept():
    singular = sp.csc_matrix(([1.0], ([0], [0])), shape=(30, 30))
    kept = KeptFactor(splu)
    for _ in range(2):                         # the same refusal each time
        with pytest.raises(RuntimeError):
            kept(singular)
    assert kept._lu is None


def test_release_drops_the_kept_factor():
    counting = _Counting()
    kept = KeptFactor(counting)
    kept(_matrix())
    kept.release()
    kept(_matrix())
    assert counting.calls == 2


def test_a_factor_above_the_keep_limit_is_not_kept():
    counting = _Counting()
    kept = KeptFactor(counting, keep_limit=0)
    first = kept(_matrix())
    second = kept(_matrix())
    assert second is not first and counting.calls == 2 and kept._lu is None
    roomy = KeptFactor(_Counting(), keep_limit=10 * factor_bytes(first, np.float64))
    assert roomy(_matrix()) is roomy(_matrix())
