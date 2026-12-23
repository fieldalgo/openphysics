# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive_elasticity at the registered sizes, and the corner problem at a small one.

Registered before any result, with N the nodes and slopes fitted over N in [N_end/30, N_end]:
- B: the traction-free 3 pi/2 corner to 5e4 nodes, adaptive slope <= -0.45, uniform in [-0.32, -0.22] and the
  adaptive error <= 0.35 times the uniform one at the same N; the smooth problems (stiffness jump with contrast 1,
  pressurized ring) <= -0.45 both ways;
- I: estimate over true error in [0.5, 20] for N >= 1000 and max/min <= 2 in the window, per problem;
- S: plate with a hole to 3e4 nodes, |peak - 3| <= 0.09 and an error no larger than a uniform mesh with at least as
  many nodes.
These rows are defined only when OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1. By default the corner problem runs to 5e3 nodes
and is held to the bound [0.5, 20] of I.
"""
import os

import numpy as np
import pytest

import adaptive_elasticity_cases as cases

HEAVY = os.environ.get("OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY") == "1"


def window(rows):
    return [r for r in rows if r["N"] >= rows[-1]["N"]/30]


def slope(rows):
    return cases.fit_slope([r["N"] for r in window(rows)], [r["error"] for r in window(rows)])


def uniform_error_at(rows, n):
    """The uniform error at n nodes, interpolated in log-log."""
    return float(np.exp(np.interp(np.log(n), np.log([r["N"] for r in rows]), np.log([r["error"] for r in rows]))))


def check_index(rows):
    assert all(0.5 <= r["index"] <= 20 for r in rows if r["N"] >= 1000), rows
    index = [r["index"] for r in window(rows)]
    assert max(index) <= 2*min(index), index


def test_the_window_and_the_slope_of_a_known_rate():
    rows = [{"N": n, "error": 3.0*n**-0.5} for n in (10, 100, 1_000, 5_000, 30_000)]
    assert [r["N"] for r in window(rows)] == [1_000, 5_000, 30_000]
    assert abs(slope(rows) + 0.5) < 1e-12
    assert abs(uniform_error_at(rows, 300)/(3.0*300**-0.5) - 1) < 1e-12


def test_i_corner_small():
    rows = [r for r in cases.run("L", 5_000) if r["N"] >= 1000]
    assert len(rows) >= 2
    assert all(0.5 <= r["index"] <= 20 for r in rows), rows


if HEAVY:
    @pytest.mark.parametrize("plane", ["strain", "stress"])
    def test_b_corner(plane, record_property):
        adaptive = cases.run("L", 50_000, plane=plane)
        uniform = cases.run("L", 50_000, plane=plane, uniform=True)
        out = {"adaptive": slope(adaptive), "uniform": slope(uniform),
               "ratio": adaptive[-1]["error"]/uniform_error_at(uniform, adaptive[-1]["N"])}
        record_property("summary", out)
        record_property("rows", {"adaptive": adaptive, "uniform": uniform})
        assert uniform[-1]["N"] >= adaptive[-1]["N"] or uniform[-1]["N"] >= 50_000
        assert out["adaptive"] <= -0.45 and -0.32 <= out["uniform"] <= -0.22 and out["ratio"] <= 0.35, out
        check_index(adaptive)
        check_index(uniform)

    @pytest.mark.parametrize("name", ["J", "R"])
    def test_b_smooth(name, record_property):
        adaptive, uniform = cases.run(name, 50_000), cases.run(name, 50_000, uniform=True)
        record_property("summary", {"adaptive": slope(adaptive), "uniform": slope(uniform)})
        record_property("rows", {"adaptive": adaptive, "uniform": uniform})
        assert slope(adaptive) <= -0.45 and slope(uniform) <= -0.45
        check_index(adaptive)
        check_index(uniform)

    def test_s_plate_with_a_hole(record_property):
        adaptive, uniform = cases.run("K", 30_000), cases.run("K", 30_000, uniform=True)
        larger = next((r for r in uniform if r["N"] >= adaptive[-1]["N"]), None)
        if larger is None:
            uniform = cases.run("K", adaptive[-1]["N"], uniform=True)
            larger = uniform[-1]
        record_property("rows", {"adaptive": adaptive, "uniform": uniform})
        assert abs(adaptive[-1]["peak"] - 3) <= 0.09, adaptive[-1]
        assert adaptive[-1]["error"] <= larger["error"], (adaptive[-1], larger)
        check_index(adaptive)

    def test_n_near_incompressible_reported(record_property):
        # Reported only: the estimate loosens and P1 plane strain locks as nu approaches 1/2.
        record_property("index", {nu: [(r["N"], r["error"], r["index"]) for r in cases.run("R", 5_000, nu=nu)]
                                  for nu in (0.3, 0.45, 0.49, 0.499)})
