# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The long registered cases of galerkin.species_transport, judged by hand outside required CI.

Each command runs one registered case with its registered setup and bounds, prints the numbers with "met" or
"not met" and asserts nothing. These runs are the judgment; the tests keep a short case of each as a regression
check. The judged numbers and times are on docs/packages/galerkin/species_transport.md (Validation).

    python studies/species_transport_long_cases.py v6            # V6 Taylor-Aris, 1600 x 16 (about 7 min)
    python studies/species_transport_long_cases.py v7-temporal   # V7 temporal order, nx = 128 (hours)
    python studies/species_transport_long_cases.py v8            # V8 SUPG ladder 64, 128, 256 (about an hour)
    python studies/species_transport_long_cases.py v8-galerkin   # V8 without SUPG, report only (about 10 min)
    python studies/species_transport_long_cases.py v8b-1d        # V8b: the registered tau on a 1D line
"""
import argparse
import sys

import numpy as np

sys.path[:0] = ["tests/galerkin", "tests/_support"]

from species_transport_cases import orders, rotating, taylor_aris  # noqa: E402

from galerkin import species_transport as st  # noqa: E402
from galerkin import _p1_transport as p1  # noqa: E402


def verdict(ok):
    return "met" if ok else "not met"


def v6():
    measured, exact, pe = taylor_aris(1600, 16, np.arange(10.0, 20.0 + 1e-9, 0.5))
    deviation = abs(measured - exact) / exact
    print(f"V6: D_eff measured {measured:.6e}, Taylor-Aris {exact:.6e}, deviation {deviation:.3%}, max cell Peclet "
          f"{pe:.2f}; within 3%: {verdict(deviation <= 0.03)}")


def v7_temporal():
    import test_species_transport_manufactured as man
    mesh, kwargs, exact, _ = man._problem(128, transient=True)
    T = 0.5
    initial = {n: (lambda f: lambda p: f(p[:, 0], p[:, 1], 0.0) + 0 * p[:, 0])(exact[n]) for n in "ABC"}

    def final(steps):
        r = st.solve_species_transport(mesh, time=np.linspace(0.0, T, steps + 1), time_stepping="fixed",
                                       initial_concentration=initial, **kwargs)
        return np.concatenate([r.states[-1].concentration[n] for n in "ABC"])
    reference = final(1024)
    errors = [float(np.linalg.norm(final(steps) - reference)) for steps in (8, 16, 32, 64)]
    o = orders(errors)[-2:]
    print(f"V7 temporal: errors {errors}, orders {orders(errors)}; registered order in [1.85, 2.15]: "
          f"{verdict(bool(np.all((o >= 1.85) & (o <= 2.15))))}")


def v8():
    errors, minima = [], []
    for nx in (64, 128, 256):
        _, c, e, _ = rotating(nx, "supg")
        errors.append(e)
        minima.append(float(c.min()))
        print(f"  nx {nx}: L2 {e:.4e}, minimum {c.min():.4e}", flush=True)
    print(f"V8 SUPG: L2 {errors}, orders {orders(errors)}, minima {minima}")
    print(f"  L2(128) <= 0.10: {verdict(errors[1] <= 0.10)}; order >= 1.4: {verdict(orders(errors)[-1] >= 1.4)}; "
          f"minimum >= -1% of the peak: {verdict(min(minima) >= -0.01)}")


def v8_galerkin():
    _, c, e, result = rotating(128, "none")
    print(f"V8 Galerkin (report only): L2 {e:.4e}, minimum {c.min():.4e}, "
          f"max cell Peclet {result.states[-1].maximum_cell_peclet_number:.1f}")


def v8b_1d():
    """The registered tau, from the engine's own supg_tau, in 1D linear elements: nodally exact if tau is right."""
    L, u, n = 1.0, 1.0, 50
    D = u * (L / n) / (2 * 10.0)
    h = L / n
    tau, pe = p1.supg_tau(u, h, D, 0.0)
    N = n + 1
    K = (2 * np.eye(N) - np.eye(N, k=1) - np.eye(N, k=-1)) / h
    C = (np.eye(N, k=1) - np.eye(N, k=-1)) / 2
    A = (D + u * u * tau) * K + u * C
    b = np.zeros(N)
    A[0], A[-1] = 0, 0
    A[0, 0] = A[-1, -1] = 1
    b[-1] = 1
    c = np.linalg.solve(A, b)
    xs = np.linspace(0, L, N)
    exact = (np.exp(u * (xs - L) / D) - np.exp(-u * L / D)) / (1 - np.exp(-u * L / D))
    print(f"V8b 1D line: cell Peclet {float(pe):.1f}, tau {float(tau):.4e}, max nodal error "
          f"{np.abs(c - exact).max():.3e}, minimum {c.min():.3e}")


COMMANDS = {"v6": v6, "v7-temporal": v7_temporal, "v8": v8, "v8-galerkin": v8_galerkin, "v8b-1d": v8b_1d}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=sorted(COMMANDS))
    COMMANDS[parser.parse_args().command]()
