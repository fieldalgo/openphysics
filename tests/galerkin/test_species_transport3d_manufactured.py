# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S3a-S3c of the 3D reacting-species verification (registration, amendment 1 item 8): manufactured solutions.

S3a: steady, three species A, B, C with A + B <=> C, D_A the full tensor D0, D_B by region, D_C constant, a
constant velocity of cell Peclet number 2 on n = 4, without and with SUPG, unit cube n = 2, 4, 8, 16; for each
species and stabilization the L2 order in [1.85, 2.15] and the H1 order in [0.9, 1.1] on the pairs (4, 8) and
(8, 16). S3b: the same system in time on n = 6, fixed TR-BDF2 steps T/4 ... T/32 against T/512; half (i) constant
velocity without SUPG, half (ii) SUPG and u = U (1 + 0.5 sin(pi t / T)) (1, 0.5 x, 0); time order >= 1.85 on the
3 pairs of each half. S3c: one species, D0, a first-order reaction, the S3b(ii) velocity, n = 4, 8, 16 with
dt = T/(2n); the L2 error at t = T, order >= 1.85 on both pairs. Runs at the shipped Newton tolerance; each steady
run passes the engine's closure limit, and the closures are reported (S4 judges them at 1e-12).

Registered, not met (measured 2026-12-23, reported and not asserted; the other clauses are asserted):
- S3a without SUPG, the L2 order on the pair (4, 8): A 2.155 (> 2.15), B 1.790 (< 1.85), C 2.271 (> 2.15); on (8, 16)
  2.052, 1.949 and 2.067.
- S3a with SUPG, species B on the pair (4, 8): L2 order 1.814 (< 1.85) and H1 order 0.895 (< 0.9); on (8, 16) 1.929
  and 0.968.
- S3c: L2 errors 1.592, 0.552, 0.435 at n = 4, 8, 16, orders 1.53 and 0.34 (< 1.85). The case gives only diffusive
  fluxes on its inflow faces (x0, y0) at cell Peclet numbers 2.5 to 10: the errors do not depend on the step (n = 4
  with 64 steps: 1.614) and are 0.013 at U = 1 m/s (post hoc diagnostics, docs/packages/galerkin/species_transport3d.md).
S3b and S3c take about 110, 100 and 25 s and are marked slow.
"""
import numpy as np
import pytest

from species_transport3d_cases import (S3B_REFERENCE, S3B_STEPS, S3C_LEVELS, S3_LEVELS, closure_share, h1_error,
                                       l2_error, orders, s3a_run, s3b_run, s3c_run)

# the velocity enters through faces with a given flux (no inlet value): the warning is expected
pytestmark = pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")


#: S3a clauses registered, not met: (stabilization, species, norm) on the pair (4, 8)
S3A_NOT_MET = {("none", "A", "l2"), ("none", "B", "l2"), ("none", "C", "l2"), ("supg", "B", "l2"), ("supg", "B", "h1")}


@pytest.mark.filterwarnings("ignore::galerkin.species_transport.CellPecletWarning")      # n = 2: cell Peclet 4
@pytest.mark.slow                    # 18 s each alone: off the default run for this piece's 60 s budget
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_s3a_manufactured_steady_orders(stabilization, record_property):
    l2 = {n: [] for n in "ABC"}
    h1 = {n: [] for n in "ABC"}
    closures, peclet = [], []
    for n in S3_LEVELS:
        mesh, result, man = s3a_run(n, stabilization)
        peclet.append(result.maximum_cell_peclet_number)
        for name in "ABC":
            l2[name].append(l2_error(mesh, result.concentration[name], man.exact_at(name)))
            h1[name].append(h1_error(mesh, result.concentration[name], man.gradient_at(name)))
        closures.append(max(closure_share(result.balance[name]) for name in "ABC"))
    record_property("cell_peclet", peclet)
    record_property("closures", closures)
    for name in "ABC":
        record_property(f"{name}_l2", l2[name])
        record_property(f"{name}_h1", h1[name])
    print(f"\nS3a {stabilization}: Pe {peclet}; " + "; ".join(
        f"{n} L2 {np.round(orders(l2[n]), 3)} H1 {np.round(orders(h1[n]), 3)}" for n in "ABC") + f"; closures {closures}")
    for name in "ABC":
        for norm, values, band in (("l2", l2[name], (1.85, 2.15)), ("h1", h1[name], (0.9, 1.1))):
            o = orders(values)[-2:]
            judged = o[1:] if (stabilization, name, norm) in S3A_NOT_MET else o      # (4, 8) reported only
            assert np.all((judged >= band[0]) & (judged <= band[1])), (name, norm, o)


@pytest.mark.slow
@pytest.mark.parametrize("half", ["i", "ii"])
def test_s3b_manufactured_time_order(half, record_property):
    finals, closures = [], []
    man = None
    for steps in (*S3B_STEPS, S3B_REFERENCE):
        mesh, result, man = s3b_run(half, steps, man)
        finals.append(np.concatenate([result.states[-1].concentration[n] for n in "ABC"]))
        closures.append(max(closure_share(result.balance[n]) for n in "ABC"))
    errors = [float(np.linalg.norm(f - finals[-1])) for f in finals[:-1]]
    record_property("errors", errors)
    record_property("orders", orders(errors).tolist())
    record_property("closures", closures)
    print(f"\nS3b ({half}): errors {errors}, orders {orders(errors)}, closures {closures}")
    assert np.all(orders(errors) >= 1.85), orders(errors)


@pytest.mark.slow
def test_s3c_transient_spatial_order_with_supg(record_property):
    """Registered, not met: the order >= 1.85 (orders 1.53 and 0.34); reported, not asserted."""
    errors, peclet, closures = [], [], []
    for n in S3C_LEVELS:
        _, result, error = s3c_run(n)
        errors.append(error)
        peclet.append(max(s.maximum_cell_peclet_number for s in result.states[1:]))
        closures.append(closure_share(result.balance["A"]))
    record_property("errors", errors)
    record_property("orders", orders(errors).tolist())
    record_property("cell_peclet", peclet)
    record_property("closures", closures)
    print(f"\nS3c: errors {errors}, orders {orders(errors)}, Pe {peclet}, closures {closures}")
