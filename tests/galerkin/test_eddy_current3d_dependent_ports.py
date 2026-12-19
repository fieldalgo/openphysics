# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D eddy currents: the admittance of dependent ports (galerkin.eddy_current3d).

Registered before the change (2026-12-19). Y = Z^-1 is omitted (``admittance`` is None) when
sigma_min(Z) <= 1e-10 sigma_max(Z). Two coils on one winding without resistance give
Z = [[z, z], [z, z]] (sigma_min / sigma_max 9.0e-17 on Linux); before, Y was inverted anyway (entries
of order 1e18 on Linux). The smallest ratio over the existing eddy-current tests is 2.3e-4.
E1 dependent ports, E2 independent ports keep Y = inv(Z) exactly, E3 the threshold on synthetic Z,
E5 no port.
"""
import numpy as np
import pytest

import induction_heating3d_cases as cases
from galerkin.eddy_current3d import StrandedCoil, _admittance, port_coefficients, solve_eddy_current_3d


@pytest.fixture(scope="module")
def xe1():
    mesh, _, _ = cases.xe1_mesh(0.3, 0)
    kw = cases.xe1_eddy(mesh, 1.0, 0.3)
    return mesh, kw, kw["stranded_coils"][0]


def test_e1_dependent_ports_have_no_admittance(xe1):
    mesh, kw, coil = xe1
    lossless = StrandedCoil(coil.current_density, 0.0)
    res = solve_eddy_current_3d(mesh, **dict(kw, stranded_coils=(lossless, lossless)))
    s = np.linalg.svd(res.impedance, compute_uv=False)
    print(f"E1: sigma_min / sigma_max = {s[-1] / s[0]:.2e}")
    assert s[-1] <= 1e-10 * s[0]
    assert res.admittance is None
    with pytest.raises(ValueError, match="singular"):
        port_coefficients(res, voltages=[1.0, 1.0])
    # Z and the current drive stay available: 5 A split over the two halves of the winding
    c = port_coefficients(res, currents=[2.0, 3.0])
    assert np.allclose(c, [2.0, 3.0])


def test_e2_independent_ports_keep_the_inverse(xe1):
    mesh, kw, coil = xe1
    one = solve_eddy_current_3d(mesh, **kw)
    second = StrandedCoil(coil.current_density, float(abs(one.impedance[0, 0])))
    two = solve_eddy_current_3d(mesh, **dict(kw, stranded_coils=(coil, second)))
    assert two.admittance is not None
    assert np.array_equal(two.admittance, np.linalg.inv(two.impedance))
    assert np.all(np.isfinite(port_coefficients(two, voltages=[1.0, 0.0])))
    assert np.array_equal(one.admittance, np.linalg.inv(one.impedance))


@pytest.mark.parametrize("ratio, kept", [(1e-9, True), (1e-11, False), (0.0, False)])
def test_e3_threshold_on_a_synthetic_impedance(ratio, kept):
    rng = np.random.default_rng(3)
    u, _ = np.linalg.qr(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2)))
    v, _ = np.linalg.qr(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2)))
    z = u @ np.diag([1.0, ratio]) @ v.conj().T
    y = _admittance(z)
    if kept:
        assert np.array_equal(y, np.linalg.inv(z))
    else:
        assert y is None


def test_e3_a_non_finite_or_zero_impedance_has_no_admittance():
    assert _admittance(np.array([[np.nan + 0j]])) is None
    assert _admittance(np.zeros((2, 2), dtype=complex)) is None


def test_e5_no_port_keeps_the_empty_admittance():
    y = _admittance(np.zeros((0, 0), dtype=complex))
    assert y.shape == (0, 0) and y.dtype == complex
