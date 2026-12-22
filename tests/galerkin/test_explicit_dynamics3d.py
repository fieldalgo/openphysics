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


@pytest.mark.parametrize("nu", [-0.5, 0.0, 0.3, 0.45])
def test_screened_stable_step_equals_the_full_maximum(nu):
    # The Neo-Hookean screening bound is above every element's 9 x 9 value, and the screened search returns the
    # maximum of the generic route (tangent of hyperelasticity3d) over all elements.
    rng = np.random.default_rng(11)
    mesh = _cube(5)
    body = ed._Body(mesh, 1e6, nu, 1000.0, None)
    for amplitude in (0.0, 1e-4, 0.01, 0.03):
        u = amplitude*rng.standard_normal((mesh.num_nodes, 3))
        fast = np.concatenate([body.element_bounds(u, part) for part in body._parts()])
        assert np.all(body.screening_bounds(u) >= fast)
        screened = body.stable_step(u)
        body.neo_hookean = False
        generic = np.concatenate([body.element_bounds(u, part) for part in body._parts()])
        full = body.stable_step(u)
        f0, w0 = body.internal(u)
        body.neo_hookean = True
        f1, w1 = body.internal(u)
        assert np.max(np.abs(fast/generic - 1)) <= 1e-13
        assert abs(screened/full - 1) <= 1e-13 and screened == 2/np.sqrt(np.max(fast))
        # rounding against the stress scale (mu h^2 for a nodal force, mu V for the energy): at small strain both
        # are cancellations of larger terms
        assert np.max(np.abs(f1 - f0)) <= 1e-14*(np.max(np.abs(f0)) + 1e6*0.2**2)
        assert abs(w1 - w0) <= 1e-14*(abs(w0) + 1e6)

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


def test_a_node_in_no_tetrahedron_is_refused():
    # Regression (review of the first version): such a node has no mass, and a = 0/0 gave nan displacements
    # with only a RuntimeWarning.
    from galerkin.mesh3d import Mesh3D
    cube = _cube(2)
    mesh = Mesh3D(np.vstack([cube.nodes, [[5.0, 5.0, 5.0]]]), cube.tets, boundary=cube.boundary)
    with pytest.raises(ValueError, match=r"belong to no tetrahedron .*: 27;"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs())


def test_prescribed_displacement_history_is_not_evaluated_outside_the_run():
    # Regression (review of the first version): the history was evaluated before time[0] and after time[-1],
    # so a ramp starting at time[0] got half its velocity there and a bounded signal raised.
    mesh = _cube(2)
    t0, t1, rate = 0.25, 0.25 + 2e-3, 0.01
    top = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 1.0))]
    bottom = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))]
    def ramp(t):
        if not t0 <= t <= t1:
            raise ValueError(f"outside the measured range: {t!r}")
        return -rate*(t - t0)
    r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=np.linspace(t0, t1, 5)),
                                      prescribed_displacement={**{(k, 2): ramp for k in top},
                                                               **{(k, c): 0.0 for k in bottom for c in range(3)}})
    assert np.allclose(r.velocity[:, top, 2], -rate, rtol=1e-6, atol=0.0)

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
