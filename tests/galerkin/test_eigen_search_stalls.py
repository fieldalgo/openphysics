# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the eigenvalue solves do when ARPACK stalls among equal eigenvalues (galerkin.core.eigen.arpack_search), and the
count of the buckling factors of a large frame (galerkin.frame3d)."""
import ast
import pickle
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import galerkin
from galerkin import _missing_modes, frame3d
from galerkin.core.eigen import EigenSearchError, arpack_search

COLUMNS, ELEMENTS = 26, 24                 # 3,744 free unknowns, above the 3,000 up to which a frame is solved densely


def _frame(columns, elements=ELEMENTS):
    """Identical columns, clamped below and pressed above."""
    section = frame3d.rectangle_section(width=0.02, height=0.034, poisson_ratio=0.3)
    nodes, members, held, force = [], [], {}, {}
    for c in range(columns):
        first = len(nodes)
        nodes += [(3.0 * c, 0.0, j / elements) for j in range(elements + 1)]
        members += [frame3d.Member(first + j, first + j + 1, section=section, youngs_modulus=2e11, shear_modulus=2e11 / 2.6,
                                   mass_density=7850.0, orientation=(1, 0, 0)) for j in range(elements)]
        held[first], force[first + elements] = "clamped", (0.0, 0.0, -1.0)
    return np.array(nodes), members, dict(held=held, force=force)


def _buckling(columns, count):
    nodes, members, loads = _frame(columns)
    return frame3d.solve_frame_buckling_3d(nodes, members, mode_count=count, torsional_buckling=False, **loads).load_factor


def _stalled(found=0):
    return spla.ArpackNoConvergence("ARPACK error -1: No convergence", np.full(found, 0.5), np.zeros((4, found)))


def test_a_search_that_converges_is_scipys_to_the_bit_and_one_that_stalls_is_widened():
    matrix = sp.diags(np.arange(1.0, 201.0)).tocsc()
    options = dict(k=4, which="LA", v0=np.ones(200))
    values, vectors = spla.eigsh(matrix, **options)
    same, same_vectors = arpack_search(spla.eigsh, matrix, **options)
    assert np.array_equal(values, same) and np.array_equal(vectors, same_vectors)
    widened, _ = arpack_search(spla.eigsh, matrix, maxiter=1, **options)
    assert np.allclose(np.sort(widened), [197.0, 198.0, 199.0, 200.0], rtol=1e-12)


def test_a_search_that_never_converges_says_what_to_do():
    spaces = []

    def solver(operator, **options):
        spaces.append(options.get("ncv"))
        raise _stalled(2)
    with pytest.raises(ValueError, match=r"only 2 of 6.*Ask for another number of modes") as caught:
        arpack_search(solver, sp.eye(500), k=6)
    assert isinstance(caught.value, spla.ArpackNoConvergence) and len(caught.value.eigenvalues) == 2
    assert spaces == [None, 60, 160]


def _no_shifts():
    return spla.ArpackError(3)


def test_a_restart_without_shifts_is_a_stall_and_other_arpack_errors_are_not():
    """ARPACK's error 3, which hundreds of equal eigenvalues also end in, is not an ArpackNoConvergence."""
    matrix, calls = sp.diags(np.arange(1.0, 201.0)).tocsc(), []

    def solver(operator, error=_no_shifts(), **options):
        calls.append(options)
        if len(calls) == 1:
            raise error
        return spla.eigsh(operator, **options)
    values, _ = arpack_search(solver, matrix, k=4, which="LA", v0=np.ones(200))
    assert np.allclose(np.sort(values), [197.0, 198.0, 199.0, 200.0], rtol=1e-12) and calls[1]["ncv"] == 60
    calls.clear()
    with pytest.raises(spla.ArpackError, match="error -9:") as caught:
        arpack_search(solver, matrix, k=4, error=spla.ArpackError(-9))
    assert len(calls) == 1 and not isinstance(caught.value, EigenSearchError)

    def never(operator, **options):
        raise _no_shifts()
    with pytest.raises(EigenSearchError, match="only 0 of 4") as caught:
        arpack_search(never, matrix, k=4)
    assert caught.value.eigenvectors.shape == (200, 0)


def test_the_search_for_missing_modes_goes_on_after_a_restart_without_shifts(monkeypatch):
    values = np.repeat([1.0, 2.0, 3.0], [30, 30, 90])
    calls = _first_call(monkeypatch, lambda real, args, options: (_ for _ in ()).throw(_no_shifts()), _missing_modes, "eigsh")
    unit = np.eye(150)
    found = np.r_[0:25, 30:40]                                         # five of the first thirty are missing
    lowest, _ = _missing_modes.complete(values[found], unit[:, found], mass=sp.eye(150, format="csc"), shift=-1.0,
                                        inverse=lambda x: x/(values + 1.0), count_below=lambda cut: int(np.sum(values < cut)))
    assert np.allclose(lowest, np.repeat([1.0, 2.0], [30, 5]), rtol=1e-12)
    assert "ncv" not in calls[0] and calls[1]["ncv"] == _missing_modes.WIDER


def test_the_error_of_a_search_survives_a_pickle():
    error = EigenSearchError("only 2 of 6", np.array([1.0, 1.0]), np.zeros((4, 2)))
    again = pickle.loads(pickle.dumps(error))
    assert type(again) is EigenSearchError and str(again) == "only 2 of 6" and np.array_equal(again.eigenvalues, error.eigenvalues)


def _first_call(monkeypatch, change, module=spla, name="eigsh"):
    """``module``'s eigsh with its first call changed: ``change(real, args, options)`` answers it."""
    real, calls = spla.eigsh, []

    def eigsh(*args, **options):
        calls.append(options)
        return change(real, args, options) if len(calls) == 1 else real(*args, **options)
    monkeypatch.setattr(module, name, eigsh)
    return calls


def _missed(real, args, options):
    values, vectors = real(*args, **options)
    keep = np.argsort(values)[:-3]                                    # three of the 26 copies of the lowest factor
    return values[keep], vectors[:, keep]


@pytest.mark.parametrize("change", [lambda real, args, options: real(*args, **{**options, "maxiter": 1}), _missed],
                         ids=["stalled", "copies missed"])
def test_the_factors_of_many_identical_columns_are_all_found(change, monkeypatch):
    one = _buckling(1, 2)
    calls = _first_call(monkeypatch, change)
    factors = _buckling(COLUMNS, 28)
    assert len(calls) >= 2
    assert np.allclose(factors, [one[0]] * COLUMNS + [one[1]] * 2, rtol=1e-7) and one[1] > 2 * one[0]


def test_a_large_frame_with_an_exactly_singular_factor_is_a_mechanism():
    nodes, members, loads = _frame(150, 8)
    held = dict.fromkeys(loads["held"], "pinned")
    with pytest.raises(ValueError, match="the frame is a mechanism or not supported enough"):
        frame3d.solve_frame_buckling_3d(nodes, members, held=held, force=loads["force"])


def test_a_frame_whose_factors_are_not_found_names_the_equal_ones(monkeypatch):
    def eigsh(*args, **options):
        raise _stalled(3)
    monkeypatch.setattr(spla, "eigsh", eigsh)
    with pytest.raises(ValueError, match=r"3 of the 3 that it found are equal, 2\..*torsional_buckling=False"):
        _buckling(COLUMNS, 2)


def test_every_search_goes_through_the_wider_ones_or_handles_the_stall_itself():
    """A bare eigs or eigsh of a galerkin module lets ARPACK's own error, which names no remedy, reach the user."""
    bare = []
    for path in sorted(Path(galerkin.__file__).parent.rglob("*.py")):
        text = path.read_text(encoding="utf-8")
        if "eigs" not in text:
            continue
        tree = ast.parse(text)
        handled = {id(node) for part in ast.walk(tree) if isinstance(part, ast.Try)
                   and any("Arpack" in ast.dump(handler.type) for handler in part.handlers if handler.type)
                   for statement in part.body for node in ast.walk(statement)}
        bare += [f"{path.name}:{node.lineno}" for node in ast.walk(tree) if isinstance(node, ast.Call)
                 and getattr(node.func, "attr", getattr(node.func, "id", "")) in ("eigs", "eigsh") and id(node) not in handled]
    assert not bare
    assert issubclass(EigenSearchError, ValueError)
