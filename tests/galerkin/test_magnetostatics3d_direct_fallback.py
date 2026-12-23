# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``direct_fallback`` of the 3D magnetostatic solves: off, an iteration that is not accepted factors nothing."""
import numpy as np
import pytest

from galerkin import _curl_iterate, box_mesh, magnetostatics3d
from galerkin.magnetostatics3d import curl_current_density, inductance_matrix_3d, solve_magnetostatics_3d

CUBE = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)


def source():
    def potential(x):
        out = np.zeros(np.shape(x))
        out[..., 2] = np.prod(x*(1 - x), axis=-1)
        return out
    return curl_current_density(CUBE, potential)


def test_it_belongs_to_the_iteration():
    with pytest.raises(ValueError, match='belongs to solver="hx-pcg"'):
        solve_magnetostatics_3d(CUBE, current_density=source(), direct_fallback=False)
    with pytest.raises(TypeError, match="direct_fallback"):
        solve_magnetostatics_3d(CUBE, current_density=source(), direct_fallback="no")


def test_a_failed_iteration_is_refused_without_a_factorization(monkeypatch):
    pytest.importorskip("pyamg")
    J = source()
    direct = solve_magnetostatics_3d(CUBE, current_density=J)
    for call in (lambda **kw: solve_magnetostatics_3d(CUBE, current_density=J, solver="hx-pcg", **kw),
                 lambda **kw: inductance_matrix_3d(CUBE, current_densities=[J], currents=[2.0], solver="hx-pcg",
                                                   **kw)[2]):
        accepted = call(direct_fallback=False)
        assert accepted.solver_info["path"] == "hx-pcg"
        field = np.asarray(accepted.magnetic_flux_density).reshape(direct.magnetic_flux_density.shape)
        assert np.max(np.abs(field - direct.magnetic_flux_density)) <= 1e-9*np.max(np.abs(field))
        with monkeypatch.context() as patch:
            patch.setattr(_curl_iterate, "solve", lambda *args, **kwargs: None)
            assert call().solver_info["path"] == "direct-fallback"
            patch.setattr(magnetostatics3d.spla, "splu", lambda *args, **kwargs: pytest.fail("a factorization"))
            with pytest.raises(ValueError, match="direct_fallback is off, so nothing was factored"):
                call(direct_fallback=False)


@pytest.mark.parametrize("library", ["jax", "torch"])
def test_a_live_solve_takes_it_too(library, monkeypatch):
    pytest.importorskip("pyamg")
    module = pytest.importorskip(library)
    if library == "jax":
        module.config.update("jax_enable_x64", True)
        permeability = module.numpy.full(CUBE.num_tets, 2.0)
    else:
        permeability = module.full((CUBE.num_tets,), 2.0, dtype=module.float64)
    solve = {"current_density": source(), "relative_permeability": permeability, "solver": "hx-pcg",
             "direct_fallback": False}
    assert solve_magnetostatics_3d(CUBE, **solve).solver_info["path"] == "hx-pcg"
    monkeypatch.setattr(_curl_iterate, "solve", lambda *args, **kwargs: None)
    with pytest.raises(ValueError, match="direct_fallback is off"):
        solve_magnetostatics_3d(CUBE, **solve)
