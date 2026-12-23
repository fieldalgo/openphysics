# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow with two separate fluid parts against stored values of an independent scikit-fem solution
(separate-fluid-parts registration, check P3).

The record (reference_values/scikit-fem/buoyant_flow_parts.json) is a blind scikit-fem assembly and full Newton
solve of the same discretization, written from the case text and stored before this engine computed the case:
double glazing on [0, 24/11] x [0, 1] (24 x 8 cells), two air gaps (x < 1 and x > 13/11) with a conducting pane
between them (k 5, rho_c 0), Ra 1e4 per gap width, Pr 0.71, the registered corner split per gap, no stabilization,
each gap's pressure with zero mean over that gap. Values are compared at coordinate keys rounded to 1e-12.

Threshold, registered before the comparison: max |difference| / range <= 1e-9 for u, p and T.

The fault injections P7 are judged against the same record, so they are here too.
"""
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

import buoyant_flow_cases as cases
import galerkin.buoyant_flow as bf
from galerkin.buoyant_flow import BuoyantFlowConvergenceError
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9


@pytest.fixture(scope="module")
def stored():
    return load_reference(HERE / "buoyant_flow_parts.json")


def test_the_record(stored):
    assert stored.record["comparison"] == "same-discretization"
    assert stored.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_buoyant_flow_parts.py"]


def test_the_double_glazing_equals_scikit_fem_s(stored):
    values = stored.arrays
    _mesh, result = cases.glazing(1e4)
    assert [p["enclosed"] for p in result.fluid_parts] == [True, True]
    worst = {}
    for name, ours, points in (
            ("velocity", result.velocity, cases.velocity_points(result)),
            ("pressure", result.pressure, result.fluid_mesh.nodes),
            ("temperature", result.temperature, cases.temperature_points(result))):
        theirs = cases.keyed(values[f"glazing_{name}_points"], values[f"glazing_{name}"])
        mine = cases.keyed(points, ours)
        assert mine.shape == theirs.shape, (name, mine.shape, theirs.shape)
        assert np.array_equal(mine[:, :2], theirs[:, :2]), name
        span = max(float(np.ptp(theirs[:, 2:])), np.finfo(float).tiny)
        worst[name] = float(np.max(np.abs(mine[:, 2:] - theirs[:, 2:]))) / span
    print("P3 glazing: " + ", ".join(f"{k} {v:.2e}" for k, v in worst.items()))
    assert max(worst.values()) <= THRESHOLD, worst


# ------------------------------------------------------------------------------------------------- P7

def _p3_misfit(result):
    stored = load_reference(HERE / "buoyant_flow_parts.json")
    out = {}
    for name, points, values in (("velocity", cases.velocity_points(result), np.asarray(result.velocity)),
                                 ("pressure", result.fluid_mesh.nodes, np.asarray(result.pressure)),
                                 ("temperature", cases.temperature_points(result), np.asarray(result.temperature))):
        theirs = cases.keyed(stored.arrays[f"glazing_{name}_points"], stored.arrays[f"glazing_{name}"])
        mine = cases.keyed(points, values)
        out[name] = float(np.max(np.abs(mine[:, 2:] - theirs[:, 2:]))) / float(np.ptp(theirs[:, 2:]))
    return out


def _caught(label, monkeypatch_target, monkeypatch, replacement):
    monkeypatch.setattr(*monkeypatch_target, replacement)
    try:
        _mesh, result = cases.glazing(1e4)
    except (BuoyantFlowConvergenceError, ValueError, RuntimeError) as e:
        print(f"P7 {label}: refused: {type(e).__name__}: {str(e)[:160]}")
        return True
    misfit = _p3_misfit(result)
    print(f"P7 {label}: P3 misfit " + ", ".join(f"{k} {v:.1e}" for k, v in misfit.items()))
    return max(misfit.values()) > 1e-9


def test_p7a_only_the_first_part_holds_a_pressure_node(monkeypatch):
    original = bf._Coupled.__init__

    def init(self, *args, **kwargs):
        original(self, *args, **kwargs)
        part = self.parts[1]
        part.free_p = np.arange(part.flow.n1)
        self.free_p = np.concatenate([q.free_p + q.p_offset for q in self.parts])
    caught = _caught("(a) one pressure node held", (bf._Coupled, "__init__"), monkeypatch, init)
    # Registered: caught by P2-P6. Registered, not met: not caught (P3 misfit u 1.2e-10, p 6.5e-11, T 2.3e-11, as the
    # honest run). The second part's constant pressure is then free and the Jacobian singular, but SuperLU factors
    # it (a rounding-level pivot) and the zero-mean shift removes that constant afterwards, so no field changes.
    print(f"P7 (a) caught by P2-P6: {caught}")
    # amendment 2: P8 sees it (the second part's first pressure node is a free unknown, no longer exactly 0)
    raw = cases.raw_held_pressures(monkeypatch)
    print(f"P7 (a) against P8: held-node pressures before the shift {raw}")
    assert raw[1] != 0.0


def test_p7b_the_second_part_not_shifted_to_zero_mean(monkeypatch):
    original = bf._Coupled.zero_mean

    def first_only(self, pressure):
        shifted = original(self, pressure)
        part = self.parts[1]
        shifted[self.pressure_slice(part)] = pressure[self.pressure_slice(part)]
        return shifted
    assert _caught("(b) second part not shifted", (bf._Coupled, "zero_mean"), monkeypatch, first_only)


def test_p7c_the_parts_dof_maps_swapped(monkeypatch):
    original = bf._Coupled.__init__

    def init(self, *args, **kwargs):
        original(self, *args, **kwargs)
        a, b = self.parts
        a.dof_map, b.dof_map = b.dof_map, a.dof_map
        self.P = sp.hstack([sp.csr_matrix((np.ones(2 * q.flow.n2), (np.concatenate([q.dof_map, q.dof_map + self.n_t]),
                                                                    np.arange(2 * q.flow.n2))),
                                          (2 * self.n_t, 2 * q.flow.n2)) for q in self.parts], format="csr")
    assert _caught("(c) dof maps swapped", (bf._Coupled, "__init__"), monkeypatch, init)


def test_p7d_one_gauge_across_both_parts(monkeypatch):
    def together(self, pressure):
        weights = np.concatenate([q.flow.mean for q in self.parts])
        return pressure - (weights @ pressure) / weights.sum()
    assert _caught("(d) one gauge for both parts", (bf._Coupled, "zero_mean"), monkeypatch, together)
