# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor's resolution check from the solved carrier density.

Registration bfc1384c... with amendment 1 (the cell width along grad psi) and amendment 2 (only where the bias makes a
layer, n + p > 2 |N_D - N_A|; threshold 0.25 chosen from the G10 table, then decided by the held-out cases H1-H3,
written and committed before they ran). Both amendments are post hoc. With the registered threshold 1, D1 is
registered, not met. Material numbers are test inputs ("silicon-like").
"""
import warnings

import numpy as np
import pytest

from galerkin import semiconductor as sc
from galerkin.mesh import layered_rectangle_mesh
from test_semiconductor import mos_solve, mos_surface_potential_exact
from test_semiconductor_elimination_order import G10, graded_mos

GATES = [-1.0, 0.0, 0.5, 1.0, 2.0]


def judged(rows, finest):
    """D1's gate on (error V, ratio) rows: every error above 1e-3 V is warned; no point of ``finest`` is."""
    missed = [(e, r) for e, r in rows if e > 1e-3 and not r > sc.DEBYE_CELL_LIMIT]
    loud = [(e, r) for e, r in finest if r > sc.DEBYE_CELL_LIMIT]
    return missed, loud


def g10_rows(eps_oxide, phi_ms):
    rows, finest = [], []
    for kind in ("uniform", "graded"):
        for level in (1, 2, 4):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                if kind == "uniform":
                    _, sweep, interface = mos_solve(level, GATES, phi_ms, eps_oxide)
                else:
                    sweep, interface = graded_mos(level, GATES, phi_ms, eps_oxide)
            for g, r in zip(GATES, sweep):
                row = (abs(r.electric_potential[interface].mean() - mos_surface_potential_exact(g, phi_ms, eps_oxide)),
                       r.solver["debye_cell_ratio"])
                rows.append(row)
                if kind == "graded" and level == 4:
                    finest.append(row)
    return rows, finest


@pytest.mark.slow
@pytest.mark.parametrize("eps_oxide, phi_ms", G10)
def test_d1_the_g10_table(eps_oxide, phi_ms):
    """Every point off by more than 1 mV is warned and the graded finest level is not (measured: > 1 mV from ratio
    0.38 up; the finest graded level at most 0.12)."""
    missed, loud = judged(*g10_rows(eps_oxide, phi_ms))
    assert not missed and not loud, (missed, loud)


HELD_OUT = {"H1": dict(n_a=1e24, oxide=5e-9, gates=[1.0, 2.0, 3.0]),
            "H2": dict(n_a=1e23, oxide=15e-9, gates=[1.0, 2.0, 3.0]),
            "H3": dict(n_a=-1e23, oxide=10e-9, gates=[0.5, 1.0, 2.0])}


def held_out_rows(case):
    """The registered held-out meshes: oxide in 10 cells, a 10 nm interface layer of h = 1, 0.5, 0.2, 0.1, 0.05 nm,
    190 nm in 190 cells, 800 nm in 50; one row of cells 10 nm tall."""
    c = HELD_OUT[case]
    ox = c["oxide"]
    doping = dict(acceptor_concentration=c["n_a"]) if c["n_a"] > 0 else dict(donor_concentration=-c["n_a"])
    rows, finest = [], []
    for h in (1e-9, 0.5e-9, 0.2e-9, 0.1e-9, 0.05e-9):
        mesh = layered_rectangle_mesh([ox, ox + 10e-9, ox + 200e-9, ox + 1000e-9], 1e-8,
                                      [10, int(round(10e-9 / h)), 190, 50], 1,
                                      region_names=["oxide", "interface", "near", "far"])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            sweep = sc.solve_drift_diffusion(
                mesh, relative_permittivity={"oxide": 3.9, "interface": 11.7, "near": 11.7, "far": 11.7},
                temperature=300.0, intrinsic_carrier_concentration=1e16, electron_mobility=0.14, hole_mobility=0.045,
                electron_lifetime=1e-7, hole_lifetime=1e-7, insulator_regions=["oxide"], ohmic_contacts={"right": 0.0},
                gate_contacts={"left": c["gates"]}, work_function_difference={"left": 0.0}, **doping)
        interface = np.isclose(mesh.nodes[:, 0], ox, rtol=0, atol=1e-15)
        for g, r in zip(c["gates"], sweep):
            exact = mos_surface_potential_exact(g, 0.0, 3.9, n_a=c["n_a"], oxide=ox)
            row = (abs(r.electric_potential[interface].mean() - exact), r.solver["debye_cell_ratio"])
            rows.append(row)
            if h == 0.05e-9:
                finest.append(row)
    return rows, finest


@pytest.mark.slow
@pytest.mark.parametrize("case", sorted(HELD_OUT))
def test_the_held_out_cases_decide_the_threshold(case):
    """Amendment 2 (c): H1 (N_A 1e24, 5 nm oxide), H2 (15 nm oxide), H3 (an n-substrate accumulation) meet D1's gate
    (measured: warned from 0.9 mV at ratios 0.37-2.6; the 0.05 nm mesh at most 0.20)."""
    missed, loud = judged(*held_out_rows(case))
    assert not missed and not loud, (missed, loud)


@pytest.mark.slow
def test_d4_the_doping_density_in_place_of_n_plus_p_fails(monkeypatch):
    """With the doping's Debye length at the same layer nodes, H3's points off by more than 1 mV go unwarned."""
    def doping_density(problem, psi, n, p):
        tri, edges, shape, eps, free, doping = problem.debye_geometry
        layer = free & (n + p > 2.0 * doping)
        grad = np.einsum("ek,ekd->ed", psi[tri], shape)
        size = np.linalg.norm(grad, axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            direction = np.nan_to_num(grad / size[:, None])
        width = np.where(size > 0, np.abs(np.einsum("ekd,ed->ek", edges, direction)).max(axis=1),
                         np.linalg.norm(edges, axis=2).max(axis=1))
        h = np.zeros(len(eps))
        for k in range(3):
            np.maximum.at(h, tri[:, k], width)
        length = np.sqrt(sc._EPSILON_0 * eps * problem.vt / (sc._ELEMENTARY_CHARGE * np.maximum(doping, 1e10)))
        ratio = np.where(layer, h / length, 0.0)
        k = int(np.argmax(ratio))
        coarse = layer & (ratio > sc.DEBYE_CELL_LIMIT)
        return float(ratio[k]), k, (float(np.min(length[coarse])) if np.any(coarse) else None)

    monkeypatch.setattr(sc, "_debye_info", doping_density)
    missed, _ = judged(*held_out_rows("H3"))
    assert missed


def test_d3_one_warning_per_sweep_names_the_first_point_and_a_cell_size():
    """G10's uniform level 1 at eps_ox 11.7, phi_ms -0.9 V: every point after the equilibrium is warned, once."""
    with pytest.warns(RuntimeWarning) as caught:
        _, sweep, _ = mos_solve(1, [0.5, 1.0, 2.0], -0.9, 11.7)
    words = [str(w.message) for w in caught if "inversion or accumulation layer" in str(w.message)]
    assert len(words) == 1
    ratios = [sweep.equilibrium.solver["debye_cell_ratio"]] + [r.solver["debye_cell_ratio"] for r in sweep]
    first = next(k for k, r in enumerate(ratios) if r > sc.DEBYE_CELL_LIMIT)
    assert ("the equilibrium" if first == 0 else f"bias point {first} of 3") in words[0]
    smallest = min(r.solver["debye_length_min"] for r in [sweep.equilibrium, *sweep]
                   if r.solver["debye_length_min"] is not None)
    assert f"Cells of at most {sc.DEBYE_CELL_LIMIT * smallest:.3g} m across it would do" in words[0]


def test_a_resolved_pn_strip_is_not_warned():
    """A pn strip at 0.3 V forward, 10 nm cells: only the junction's nodes, where the net doping passes through 0,
    count as a layer, and their ratio stays far below the threshold (measured 0.006); nothing warns."""
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-7, [100, 100], 1, region_names=["p", "n"])
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        sweep = sc.solve_drift_diffusion(mesh, relative_permittivity=11.7, temperature=300.0, electron_mobility=0.14,
                                         hole_mobility=0.045, intrinsic_carrier_concentration=1e16,
                                         donor_concentration={"p": 0.0, "n": 1e23},
                                         acceptor_concentration={"p": 1e23, "n": 0.0}, electron_lifetime=1e-7,
                                         hole_lifetime=1e-7, ohmic_contacts={"left": 0.3, "right": 0.0})
    assert sweep[0].solver["debye_cell_ratio"] < 0.1 and sweep[0].solver["debye_length_min"] is None
