# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S7 of the 3D reacting-species verification (amendment 1 item 10): the iterative path against the direct one.

The case: unit cube, one species A, u = (1, 0, 0) m/s, D = 2.5e-3 m^2/s, a first-order reaction k = 10 1/s (S6a's
first problem on the cube: Da 10, Pe 400), inlet x0 by MassTransfer(u, 1), the other faces natural, SUPG. S7a
(default run): box_mesh n = 16 (4,913 unknowns), "direct" against "gmres": concentrations equal to 1e-8 relative,
Newton iterations within +-1, the closure as S4 (Newton's tolerance 1e-12, set by the test), and "auto" takes the
path that MAX_DIRECT_UNKNOWNS names (set below and at the case's size). S7b (slow): n = 38 (59,319 unknowns), the same
gates but "auto". S7c (about 1,000,000 unknowns by GMRES, peak RSS <= 8 GB) is a study:
studies/species_transport3d_long_cases.py s7c.
"""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh3d import box_mesh
from species_transport3d_cases import closure_share, first_order


def s7_run(n, linear_solver):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    return st3.solve_species_transport_3d(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=2.5e-3)], reactions=[first_order(k=10.0)],
        advection_velocity=(1.0, 0.0, 0.0), stabilization="supg", linear_solver=linear_solver,
        mass_transfer={"x0": {"A": st.MassTransfer(mass_transfer_coefficient=1.0, bulk_concentration=1.0)}})


def _compare(n, monkeypatch, record_property, iterative="gmres"):
    direct, krylov = s7_run(n, "direct"), s7_run(n, iterative)
    a, b = krylov.concentration["A"], direct.concentration["A"]
    difference = float(np.abs(a - b).max() / np.abs(b).max())
    with monkeypatch.context() as m:
        m.setattr(st3, "NEWTON_TOLERANCE", 1e-12)
        closures = {s: closure_share(s7_run(n, s).balance["A"]) for s in ("direct", iterative)}
    record_property("difference", difference)
    record_property("iterations", [direct.iteration_count, krylov.iteration_count])
    record_property("closures", closures)
    print(f"\nS7 n = {n}: difference {difference:.2e}, Newton iterations direct {direct.iteration_count}, gmres "
          f"{krylov.iteration_count}; closures {closures}")
    assert direct.linear_solver == "direct" and krylov.linear_solver == "gmres"
    assert difference <= 1e-8, difference
    assert abs(direct.iteration_count - krylov.iteration_count) <= 1
    assert max(closures.values()) <= 1e-10, closures


def test_s7a_gmres_equals_direct(monkeypatch, record_property):
    _compare(16, monkeypatch, record_property)
    unknowns = 17 ** 3
    for limit, path in ((unknowns - 1, "gmres"), (unknowns, "direct")):
        monkeypatch.setattr(st3, "MAX_DIRECT_UNKNOWNS", limit)
        assert s7_run(16, "auto").linear_solver == path


@pytest.mark.slow
def test_s7b_gmres_equals_direct_at_sixty_thousand_unknowns(monkeypatch, record_property):
    assert 39 ** 3 > st3.MAX_DIRECT_UNKNOWNS                             # "auto" takes GMRES (checked in _compare)
    _compare(38, monkeypatch, record_property, iterative="auto")
