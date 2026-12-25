# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The checkpoint of the long melting studies (galerkin.melting_convection._solve(checkpoint=...)): a run stopped
after a saved step and started again continues to the same result, bit for bit, as a run never stopped."""
from dataclasses import fields

import numpy as np
import pytest

import melting_convection_cases as cases
from galerkin import melting_convection as mc

N, STEPS, EVERY, STOP_AFTER = 8, 48, 8, 40     # the restart after step 40, once the front has moved


class _Stopped(Exception):
    pass


def _run(monkeypatch, path, stop_after=None):
    _mesh, kwargs = cases.e1(N, STEPS)
    if stop_after is not None:
        save = mc._save_checkpoint

        def save_then_stop(target, state):
            save(target, state)
            if state["next"] - 1 == stop_after:
                raise _Stopped
        monkeypatch.setattr(mc, "_save_checkpoint", save_then_stop)
    try:
        return mc._solve(_mesh, checkpoint=None if path is None else (path, EVERY), **kwargs)
    finally:
        monkeypatch.undo()


def _same(a, b):
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return np.array_equal(np.asarray(a), np.asarray(b))
    if isinstance(a, (tuple, list)):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, dict) or hasattr(a, "items"):
        return set(a) == set(b) and all(_same(a[k], b[k]) for k in a)
    return a == b


def test_a_resumed_run_equals_an_uninterrupted_one_bit_for_bit(monkeypatch, tmp_path):
    reference = _run(monkeypatch, None)
    path = tmp_path / "e1.ckpt"
    with pytest.raises(_Stopped):
        _run(monkeypatch, path, stop_after=STOP_AFTER)
    assert path.exists()
    melted = (reference.liquid_fraction > 0.5).sum(axis=1)
    assert melted[STOP_AFTER] > melted[1]        # the front has crossed a node before the stop
    resumed = _run(monkeypatch, path)
    for field in fields(reference):
        assert _same(getattr(reference, field.name), getattr(resumed, field.name)), field.name


def test_a_checkpoint_of_another_run_is_refused(monkeypatch, tmp_path):
    path = tmp_path / "e1.ckpt"
    with pytest.raises(_Stopped):
        _run(monkeypatch, path, stop_after=EVERY)
    _mesh, kwargs = cases.e1(N, STEPS, cstar=1e6)
    with pytest.raises(ValueError, match="belongs to another run"):
        mc._solve(_mesh, checkpoint=(path, EVERY), **kwargs)
