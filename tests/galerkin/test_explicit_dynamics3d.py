# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit finite-strain dynamics on linear tetrahedra (galerkin.explicit_dynamics3d).

The criteria were registered before the judged runs (docs/packages/galerkin/explicit_dynamics3d.md); the cases
and their references are in explicit_dynamics_cases.py. The slow tests run the judgement ladders.
"""
import contextlib
import io
import re
from pathlib import Path

import numpy as np
import pytest

import explicit_dynamics_cases as cases
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import box_mesh

pytest.importorskip("skfem")


def _cube(n=2):
    return box_mesh(1.0, 1.0, 1.0, n, n, n)


# -- C12, C13: an independent assembly, the other models ---------------------------------------------------------

def test_c12_scikit_fem_assembly_with_an_independent_leapfrog():
    row = cases.skfem_comparison(3, 400)
    assert row["peak_displacement"] > 0.2          # finite strain: the tip moves tens of per cent of the length
    assert row["rel"] <= 1e-12, row


def test_c13_mooney_rivlin_and_ogden():
    for name, row in cases.model_checks().items():
        assert row["force_vs_energy"] <= 1e-7, (name, row)
        assert row["tangent"] <= 1e-6, (name, row)
        assert row["spin"]["angular"] <= 1e-10 and row["spin"]["energy"] <= 1e-4, (name, row)


# -- C5-d, C5-e: the stable-step bound and the return to a checked state --------------------------------------------

def test_c5d_estimate_tangent_matches_finite_differences():
    assert cases.tangent_check()["worst"] <= 1e-6


def test_c5e_fast_compression_returns_to_a_checked_state():
    row = cases.rollback_case()
    assert row["rollbacks"] >= 1, row


def test_equal_steps_keep_dense_outputs_stable():
    # Regression (found in the first judged run): shortening only the last step before each output excited the
    # highest mode and inverted an element after a few periods at a strain of 2e-4.
    row = cases.bar_vibration(40, periods=8, per_period=50)
    assert abs(row["vs_discrete"]) <= 1e-3, row


# -- C8: stops and refusals --------------------------------------------------------------------------------------------

def _kwargs(**extra):
    out = dict(youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0, time=[0.0, 1e-3])
    out.update(extra)
    return out


def test_c8_inverted_element_stops_with_the_last_valid_state():
    mesh = _cube(2)
    top = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 1.0))]
    bottom = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))]
    mu, lam = cases._lame(1e6, 0.3)
    cd = np.sqrt((lam + 2*mu)/1000.0)
    with pytest.raises(ed.ExplicitDynamicsError, match="inverted") as info:
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 2.0/(0.3*cd)]),
                                      prescribed_velocity={(k, 2): -0.3*cd for k in top},
                                      prescribed_displacement={(k, c): 0.0 for k in bottom for c in range(3)})
    error = info.value
    assert error.element is not None and error.result.time[-1] > 0
    last = error.result.displacement[-1]
    assert last.shape == (mesh.num_nodes, 3) and np.all(np.isfinite(last)) and np.all(np.diff(error.result.time) > 0)


@pytest.mark.parametrize("extra, match", [
    (dict(poisson_ratio=0.46), "not supported"),
    (dict(poisson_ratio=-1.0), "between -1 and 0.5"),
    (dict(time_step=1.0), "above the stable-step estimate"),
    (dict(time=[0.0, 0.0]), "strictly increasing"),
    (dict(time="0 1"), "time"),
    (dict(safety_factor=1.5), "safety_factor"),
    (dict(safety_factor=0.0), "safety_factor"),
    (dict(prescribed_displacement={(0, 0): 0.0}, prescribed_velocity={(0, 0): 0.0}), "both"),
    (dict(prescribed_displacement={(0, 3): 0.0}), "components"),
    (dict(initial_velocity=np.zeros((2, 3))), "initial_velocity"),
])
def test_c8_refusals(extra, match):
    with pytest.raises((ValueError, TypeError), match=match):
        ed.solve_explicit_dynamics_3d(_cube(1), **_kwargs(**extra))


def test_c8_fixed_step_above_a_later_estimate_stops():
    mesh = _cube(2)
    body = cases.body_of(mesh, 1e6, 0.3, 1000.0)
    est = body.stable_step(np.zeros((body.n, 3)))
    top = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 1.0))]
    bottom = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))]
    with pytest.raises(ed.ExplicitDynamicsError, match="above the stable-step estimate"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 400*est]), time_step=0.999*est,
                                      prescribed_displacement={**{(k, 2): (lambda t: -0.25*min(1.0, t/(200*est)))
                                                                  for k in top},
                                                               **{(k, c): 0.0 for k in bottom for c in range(3)}})


# -- C10: determinism -------------------------------------------------------------------------------------------------

def test_c10_repeated_runs_are_bit_identical():
    runs = [cases.bar_wave(20, "free", outputs=19) for _ in range(2)]
    assert runs[0] == {**runs[1], "seconds": runs[0]["seconds"]}


def test_result_is_read_only_with_units():
    mesh = _cube(1)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = 0.1
    r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(), initial_velocity=v0)
    assert r.units["angular_momentum"] == "kg m^2/s" and r.units["impulse"] == "N s"
    with pytest.raises(ValueError):
        r.displacement[0, 0, 0] = 1.0
    assert np.allclose(r.linear_momentum, r.linear_momentum[0])          # free translation: momentum kept


# -- the judgement ladders (slow) ------------------------------------------------------------------------------------

@pytest.mark.slow
def test_c1_bar_wave():
    free = [cases.bar_wave(n, "free") for n in (40, 80, 160)]
    fixed = cases.bar_wave(160, "fixed")
    print("\nC1", free, fixed)
    assert free[-1]["rel"] <= 2e-2
    assert cases.orders([f["rel"] for f in free])[-1] >= 1.8
    assert abs(free[-1]["end_peak_over_2V0"] - 1) <= 2e-2
    assert abs(fixed["end_stress_over_2rhocV0"] - 1) <= 2e-2
    assert abs(fixed["mid_peak_time_rel"]) <= 1e-2
    assert free[-1]["energy"] <= 1e-3 and free[-1]["momentum"] <= 1e-9


@pytest.mark.slow
def test_c2_free_axial_vibration():
    row = cases.bar_vibration(80)
    assert abs(row["vs_discrete"]) <= 1e-3 and abs(row["vs_exact"]) <= 5e-3, row
    assert max(abs(x) for x in row["modes_vs_exact"]) <= 2e-2, row


@pytest.mark.slow
def test_c3_manufactured_finite_strain():
    space = [cases.manufactured_run(n, time_step_ratio=0.5) for n in (4, 8, 16)]
    assert cases.orders([r["l2"] for r in space])[-1] >= 1.8, space
    assert space[-1]["energy"] <= 1e-3, space[-1]
    assert cases.time_ladder()["orders"][-1] >= 1.9


@pytest.mark.slow
def test_c4_free_spinning_cube():
    row = cases.spinning()
    assert row["angular"] <= 1e-10 and row["linear"] <= 1e-12, row
    assert row["strain_over_K0"] <= 1e-4 and row["total"] <= 1e-4 and row["energy"] <= 1e-4, row


@pytest.mark.slow
@pytest.mark.parametrize("name", ["bar", "cube", "cube perturbed"])
def test_c5_critical_step(name):
    row = cases.critical(name)
    below, above = row["runs"][0.99], row["runs"][1.01]
    assert below["stopped"] is None and below["shadow_rise"] <= 1e-4, row
    assert above["stopped"] is not None or above["growth"] >= 1e6, row
    assert row["estimate"] <= row["dt_true"], row
    if name != "cube perturbed":
        assert row["ratio"] >= 0.5, row


@pytest.mark.slow
def test_c5b_damped_critical_step():
    row = cases.critical("cube", alpha_factor=0.1)
    assert row["runs"][0.99]["stopped"] is None and row["runs"][0.99]["shadow_rise"] <= 1e-4, row


@pytest.mark.slow
def test_c6_against_the_implicit_engine():
    coarse, fine = (cases.implicit_comparison(n) for n in (40, 80))
    assert fine["rel"] <= 3e-2 and fine["rel"] < coarse["rel"], (coarse, fine)


@pytest.mark.slow
def test_c7c_long_undamped_run():
    assert cases.long_run()["drift"] <= 1e-4


# -- the worked example of the docs, English and Korean ---------------------------------------------------------------

def _docs_example(page):
    text = (Path(__file__).resolve().parents[2]/page).read_text(encoding="utf-8")
    return re.search(r"```python\n(.*?)```", text, re.S).group(1)


def test_docs_example_runs():
    pages = ["docs/packages/galerkin/explicit_dynamics3d.md",
             "docs/locales/ko/pages/packages/galerkin/explicit_dynamics3d.md"]
    blocks = [_docs_example(p) for p in pages]
    assert blocks[0] == blocks[1]
    namespace = {}
    with contextlib.redirect_stdout(io.StringIO()) as out:
        exec(compile(blocks[0], "explicit_dynamics3d.md", "exec"), namespace)
    assert "peak far-end velocity" in out.getvalue()
    far = np.flatnonzero(namespace["mesh"].nodes[:, 0] == 1.0)
    assert abs(namespace["result"].velocity[:, far, 0].max()/1.0 - 1) <= 0.1
