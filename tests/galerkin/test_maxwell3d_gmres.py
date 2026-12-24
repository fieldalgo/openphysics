# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d with solver="gmres" (order 1, auxiliary-space preconditioned GMRES), registered before the code.

M1: field (edge line integrals) relative 2-norm difference and |S - S_direct| at most 1e-8 against the direct solve,
on the guide of test_maxwell3d.py at m = 6: empty at 1.3 and 1.7 f_c, a dielectric slab eps_r = 4, a lossy slab
eps_r = 4 + 0.5i (two ports, 10 GHz) and an absorbing end (one port, 10 GHz). M4: without the gradient correction the
empty guide at 1.5 f_c, m = 6, needs at least 2 times the iterations (run with a cap of 2 times the full count minus
one, so not converging shows it). The mesh dependence (M2) and size (M3) are study runs.
"""
import numpy as np
import pytest

import test_maxwell3d as tm
from galerkin import _amg
from galerkin import _maxwell3d_iterative as iterative
from galerkin.maxwell3d import scattering_matrix_3d, solve_time_harmonic_electric_field_3d

pytest.importorskip("pyamg")

FC = tm.C0/(2*tm.A)


def _case(f, eps=None, end="port"):
    mesh = tm.guide(6, slab=eps is not None)
    perm = 1.0 if eps is None else {"vacuum": 1.0, "slab": eps}
    ports = ["z0", "z1"] if end == "port" else ["z0"]
    return mesh, dict(frequency=f, relative_permittivity=perm, port_faces=ports,
                      absorbing_faces=["z1"] if end == "abc" else None)


CASES = {"empty 1.3 fc": lambda: _case(1.3*FC), "empty 1.7 fc": lambda: _case(1.7*FC),
         "slab 4": lambda: _case(10e9, 4.0), "slab 4+0.5i": lambda: _case(10e9, 4.0 + 0.5j),
         "absorbing end": lambda: _case(10e9, None, "abc")}


@pytest.mark.parametrize("name", list(CASES))
def test_m1_agreement_with_the_direct_solve(name, record_property):
    mesh, kwargs = CASES[name]()
    direct = solve_time_harmonic_electric_field_3d(mesh, driven_port="z0", **kwargs)
    iterate = solve_time_harmonic_electric_field_3d(mesh, driven_port="z0", solver="gmres", **kwargs)
    count = iterative.LAST["iterations"]
    d, i = direct.electric_field_line_integral, iterate.electric_field_line_integral
    field = float(np.linalg.norm(i - d)/np.linalg.norm(d))
    s_direct = scattering_matrix_3d(mesh, **kwargs).scattering_parameter
    s_iterate = scattering_matrix_3d(mesh, solver="gmres", **kwargs).scattering_parameter
    s = float(np.max(np.abs(s_iterate - s_direct)))
    record_property(name, {"field": field, "s": s, "iterations": count})
    assert iterative.LAST["residual"] <= 1e-10
    assert field <= 1e-8 and s <= 1e-8, (field, s)


def test_m4_without_the_gradient_correction(monkeypatch, record_property):
    mesh, kwargs = _case(1.5*FC)
    solve_time_harmonic_electric_field_3d(mesh, driven_port="z0", solver="gmres", **kwargs)
    full = iterative.LAST["iterations"]
    monkeypatch.setitem(iterative.INJECT, "gradient", False)
    monkeypatch.setattr(iterative, "MAX_ITERATIONS", 2*full - 1)    # converging within this cap is under 2 times
    try:
        solve_time_harmonic_electric_field_3d(mesh, driven_port="z0", solver="gmres", **kwargs)
        converged = True
    except ValueError:
        converged = False
    record_property("m4", {"full": full, "without_gradient": iterative.LAST["iterations"], "converged": converged})
    assert not converged


def test_gmres_refusals(monkeypatch):
    mesh, kwargs = _case(1.5*FC)
    with pytest.raises(ValueError, match="element_order=2 only with a pml"):
        solve_time_harmonic_electric_field_3d(mesh, driven_port="z0", solver="gmres", element_order=2, **kwargs)
    with pytest.raises(ValueError, match="'direct' or 'gmres'"):
        scattering_matrix_3d(mesh, solver="minres", **kwargs)
    with pytest.raises(ValueError, match="strictly between 0 and 1"):
        scattering_matrix_3d(mesh, solver="gmres", relative_tolerance=0.0, **kwargs)
    monkeypatch.setattr(iterative, "MAX_ITERATIONS", 5)
    with pytest.raises(ValueError, match="GMRES stopped after 5 iterations") as refusal:
        scattering_matrix_3d(mesh, solver="gmres", **kwargs)
    message = str(refusal.value)                               # names what was measured, and no cause it did not find
    assert f"relative residual of {iterative.LAST['residual']:.3e}" in message and "11,022 free edges" in message
    assert 'solver="direct"' in message and "GiB" in message and "resonance" not in message
    monkeypatch.undo()

    def missing(option='preconditioner="amg"'):
        raise _amg.AMGUnavailableError(f'{option} needs PyAMG, an optional dependency: pip install "galerkin[amg]"')

    monkeypatch.setattr(_amg, "require", missing)
    with pytest.raises(_amg.AMGUnavailableError, match='solver="gmres"'):
        scattering_matrix_3d(mesh, solver="gmres", **kwargs)
    scattering_matrix_3d(mesh, **kwargs)                       # the direct default never needs PyAMG
