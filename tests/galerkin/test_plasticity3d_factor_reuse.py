"""3D J2 plasticity: the kept increment-start factor gives bitwise the answers of factoring every time.

The factor is kept only below _plasticity3d_common._KEEP_FACTOR_BYTES. The same load path is solved with the
bound as shipped (the factor is kept) and lowered to 0 (never kept, as before the reuse). Every returned array must
be bitwise equal, and the kept side must make fewer factorizations, so both sides of the bound are exercised.
"""
import numpy as np

import galerkin._plasticity3d_common as common
from galerkin.mesh3d import box_mesh
from galerkin.plasticity3d import solve_j2_plasticity_3d

E, NU, SY = 200e9, 0.3, 250e6


def _solve(monkeypatch, keep_bytes):
    calls = []
    real = common.splu

    def counting(matrix, *args, **kwargs):
        calls.append(matrix.shape[0])
        return real(matrix, *args, **kwargs)

    monkeypatch.setattr(common, "splu", counting)
    monkeypatch.setattr(common, "_KEEP_FACTOR_BYTES", keep_bytes)
    mesh = box_mesh(1.0, 1.0, 4.0, 2, 2, 8)
    base = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))
    held = {(int(i), c): 0.0 for i in base for c in range(3)}
    factors = [0.2, 0.4, 0.6, 0.8, 1.0, 1.1, 1.2, 0.8, 0.4, 0.0]   # elastic, yielding, elastic unloading
    result = solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                                    isotropic_hardening_modulus=E / 20, prescribed_displacement=held,
                                    traction={"z1": np.array([0.0, 0.0, SY])}, load_factors=factors)
    arrays = {name: getattr(result, name) for name in sorted(vars(result))
              if isinstance(getattr(result, name), np.ndarray)}
    return arrays, len(calls)


def test_kept_factor_is_bitwise_the_factor_made_every_time(monkeypatch):
    kept, kept_calls = _solve(monkeypatch, common._KEEP_FACTOR_BYTES)
    fresh, fresh_calls = _solve(monkeypatch, 0)
    assert kept_calls < fresh_calls
    assert kept.keys() == fresh.keys() and kept
    for name in kept:
        assert kept[name].dtype == fresh[name].dtype and kept[name].shape == fresh[name].shape, name
        assert kept[name].tobytes() == fresh[name].tobytes(), name
