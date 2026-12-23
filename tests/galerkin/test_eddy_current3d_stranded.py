# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D eddy currents with stranded coils and current drive: the registered gates that were met.

Registration of 2026-12-07 with its erratum (the smallest mesh size is the
written number, 0.003125 s for S1 and 0.00125 s for S2, not the "min(...)" formula). Full series
and verdicts in docs/packages/galerkin/eddy_current_3d.md (stranded coils); the criterion not met
is asserted in test_eddy_current3d_stranded_registered.py, kept out of batches.

The registered meshes are pinned on Linux by their counts and SHA-256. Gmsh does not promise the same mesh on
another OS (macOS gives other counts), so on macOS and Windows ``test_registered_meshes`` asserts the counts and
hashes on the registered meshes stored in ``platform_values/`` and the written heights on the platform's own
meshes, whose counts are recorded, not asserted.
"""
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.eddy_current3d import (Conductor, StrandedCoil, port_coefficients, port_values,
                                     region_conductivity, solve_eddy_current_3d)
from galerkin.magnetostatics3d import curl_current_density, inductance_matrix_3d
from magnetostatics3d_cases import (SOLENOID, TRANSFORMER, gmsh_command, mesh_sha256, region_faces,
                                    solenoid_impedance_per_length, solenoid_mesh, solenoid_winding_field,
                                    transformer_mesh, transformer_mutual_per_length,
                                    transformer_self_inductance_per_length, transformer_winding_field,
                                    wire_impedance_per_length)
from platform_values import ON_LINUX, load_mesh3d

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
S = (1.0, 0.8, 0.63, 0.5)
S1_SHA256 = "0acda3ed90f0f6f7bfe009344096fe8ea2ceb8c8f72a2d9c633fb10712378d59"
S2_SHA256 = "33b0571a15b37915f119db9c03ecf56d842d91c816314cfb715b2d2fa5965b28"
STORED = Path(__file__).parent / "platform_values"


def _omega(delta, sigma):
    return 2 / (mu_0 * sigma * delta ** 2)


def _height(mesh):
    return float(np.ptp(mesh.nodes[:, 2]))


def _orders(errors):
    return [np.log(errors[i] / errors[i + 1]) / np.log(S[i] / S[i + 1]) for i in range(len(errors) - 1)]


@lru_cache(maxsize=None)
def _solenoid(mesh, ratio):
    g = SOLENOID
    sigma = 0.0 if ratio is None else g["sigma"]
    om = _omega(g["a"] if ratio is None else ratio * g["a"], g["sigma"])
    w = curl_current_density(mesh, solenoid_winding_field)
    res = solve_eddy_current_3d(mesh, angular_frequency=om,
                                electrical_conductivity=region_conductivity(mesh, {"core": sigma}),
                                stranded_coils=(StrandedCoil(w, 0.0),))
    return res, w, om, complex(solenoid_impedance_per_length(om, sigma))


@lru_cache(maxsize=None)
def _transformer(mesh, ratio):
    g = TRANSFORMER
    om = _omega(ratio * g["r_w"], g["sigma"])
    term = (region_faces(mesh, "wire", "z0"), region_faces(mesh, "wire", "z1"))
    kw = dict(angular_frequency=om, electrical_conductivity=region_conductivity(mesh, {"wire": g["sigma"]}),
              flux_walls=["z0", "z1", "side"], conductors=(Conductor("wire", term),))
    w = curl_current_density(mesh, transformer_winding_field)
    return solve_eddy_current_3d(mesh, stranded_coils=(StrandedCoil(w, 0.0),), **kw), kw, om


def _structural(res):
    """S0 on one solve: (symmetry, loss, reconstruction) as in the registration."""
    Z = res.impedance
    p = Z.shape[0]
    sym = np.abs(Z - Z.T).max() / np.abs(Z).max()
    loss = recon = 0.0
    for I in [np.eye(p)[k] for k in range(p)] + [np.ones(p)]:
        c = port_coefficients(res, currents=I)
        e = res.electric_field[:, :p] @ c
        m = len(res.stranded_resistance)
        P = 0.5 * np.real(np.conj(e) @ (res.conductance @ e)) + 0.5 * np.sum(res.stranded_resistance * np.abs(I[p - m:]) ** 2)
        loss = max(loss, abs(0.5 * np.real(np.conj(I) @ Z @ I) - P) / (0.5 * np.abs(Z).max() * np.vdot(I, I).real))
        recon = max(recon, np.abs(port_values(res, c)[0] - I).max())
        recon = max(recon, np.abs(port_values(res, port_coefficients(res, voltages=I))[1] - I).max())
    return sym, loss, recon


@needs_gmsh
def test_registered_meshes(record_property):
    """The registered mesh rule at s = 1: smallest size (and layer height) 0.003125 m for S1 and
    0.00125 m for S2, the hashes sent before any solve (S1 13,392 tetrahedra, S2 19,320)."""
    m1, m2 = solenoid_mesh(1.0), transformer_mesh(1.0)
    assert _height(m1) == pytest.approx(0.003125, rel=1e-12, abs=0)
    assert _height(m2) == pytest.approx(0.00125, rel=1e-12, abs=0)
    if not ON_LINUX:
        record_property("platform_gmsh_meshes", json.dumps({
            "S1": [int(len(m1.nodes)), int(m1.num_tets), mesh_sha256(m1) == S1_SHA256],
            "S2": [int(len(m2.nodes)), int(m2.num_tets), mesh_sha256(m2) == S2_SHA256]}))
        m1, m2 = load_mesh3d(STORED / "solenoid_s1.npz"), load_mesh3d(STORED / "transformer_s2.npz")
    assert (m1.num_tets, m2.num_tets) == (13392, 19320)
    assert (mesh_sha256(m1), mesh_sha256(m2)) == (S1_SHA256, S2_SHA256)


@needs_gmsh
def test_structural_checks_s1():
    """S0 at s = 1 for every S1 case: compatibility <= 1e-12 (record 6.0e-15), loss and port
    reconstruction (records 2.9e-16, 2.2e-16); with sigma = 0 the impedance is j omega L of
    inductance_matrix_3d on the same mesh and source to 1e-10 (record 2.2e-12)."""
    mesh = solenoid_mesh(1.0)
    for ratio in (None, 1.0, 0.5, 0.25):
        res, w, om, _ = _solenoid(mesh, ratio)
        sym, loss, recon = _structural(res)
        assert res.compatibility <= 1e-12 and sym <= 1e-10 and loss <= 1e-10 and recon <= 1e-12
        if ratio is None:
            link, _, _ = inductance_matrix_3d(mesh, current_densities=[w], currents=[1.0])
            Z = res.impedance[0, 0]
            assert abs(Z - 1j * om * link[0, 0]) <= 1e-10 * abs(Z)
            assert Z.real == 0.0


@needs_gmsh
def test_structural_checks_s2():
    """S0 at s = 1 for every S2 case: compatibility, Z12 = Z21 (record 4.9e-17), loss (7.3e-16) and
    reconstruction (1.1e-14); the current-driven wire Z11 equals 1/Y11 of the voltage-driven solve
    without the coil to 1e-10 (record 3.8e-15)."""
    mesh = transformer_mesh(1.0)
    for ratio in (4.0, 1.0, 0.25):
        res, kw, _ = _transformer(mesh, ratio)
        sym, loss, recon = _structural(res)
        assert res.compatibility <= 1e-12 and sym <= 1e-10 and loss <= 1e-10 and recon <= 1e-12
        only = solve_eddy_current_3d(mesh, **kw)
        assert abs(res.impedance[0, 0] - 1 / only.admittance[0, 0]) <= 1e-10 * abs(res.impedance[0, 0])


@needs_gmsh
@pytest.mark.slow
@pytest.mark.parametrize("ratio", [None, 1.0, 0.5, 0.25])
def test_solenoid_with_conducting_core(ratio):
    """S1, four meshes: finest |Z' - Z'_ref|/|Z'_ref| <= 1e-2, R' and X' each <= 3e-2 (X' only for the
    sigma = 0 core, whose R' is 0 exactly), last two orders of |Z' - Z'_ref| >= 1.0. Records, finest:
    5.1e-4, 5.0e-4, 5.9e-4, 9.5e-4 (delta/a = inf, 1, 0.5, 0.25); orders 1.6-1.9."""
    err, last = [], None
    for s in S:
        mesh = solenoid_mesh(s)
        res, _, _, ref = _solenoid(mesh, ratio)
        z = complex(res.impedance[0, 0]) / _height(mesh)
        err.append(abs(z - ref) if ratio is not None else abs(z.imag - ref.imag))
        last = (z, ref)
    z, ref = last
    assert err[-1] <= 1e-2 * abs(ref)
    if ratio is not None:
        assert abs(z.real - ref.real) <= 3e-2 * abs(ref.real)
        assert abs(z.imag - ref.imag) <= 3e-2 * abs(ref.imag)
    assert min(_orders(err)[-2:]) >= 1.0


@needs_gmsh
@pytest.mark.slow
@pytest.mark.parametrize("ratio", [4.0, 1.0, 0.25])
def test_current_transformer(ratio):
    """S2, four meshes: the mutual Z21 = j omega M' H and the wire Z11 = Z'_wire H, each finest within
    1e-2 (wire R and X each within 3e-2) with last two orders >= 1.0; the toroid's own Z22 finest
    within 1e-2 (its orders are in the registered file). Records, finest: mutual 1.7e-5, wire
    1.6e-4 / 2.2e-4 / 3.2e-4 (delta/r_w = 4, 1, 0.25), toroid 4.3e-3."""
    g = TRANSFORMER
    M, Lt = transformer_mutual_per_length(), transformer_self_inductance_per_length()
    e21, e11 = [], []
    for s in S:
        mesh = transformer_mesh(s)
        res, _, om = _transformer(mesh, ratio)
        Z = res.impedance / _height(mesh)
        zw = complex(wire_impedance_per_length(g["r_w"], g["b"], g["sigma"], om))
        e21.append(abs(Z[1, 0] - 1j * om * M))
        e11.append(abs(Z[0, 0] - zw))
    assert e21[-1] <= 1e-2 * om * M and min(_orders(e21)[-2:]) >= 1.0
    assert e11[-1] <= 1e-2 * abs(zw) and min(_orders(e11)[-2:]) >= 1.0
    assert abs(Z[0, 0].real - zw.real) <= 3e-2 * zw.real and abs(Z[0, 0].imag - zw.imag) <= 3e-2 * zw.imag
    assert abs(Z[1, 1] - 1j * om * Lt) <= 1e-2 * om * Lt


@needs_gmsh
def test_refusals():
    mesh = solenoid_mesh(2.0)
    sigma = region_conductivity(mesh, {"core": SOLENOID["sigma"]})
    w = curl_current_density(mesh, solenoid_winding_field)
    bad = w.copy()
    bad[mesh.regions == 0] = 1.0
    with pytest.raises(ValueError, match="vanish where sigma"):
        solve_eddy_current_3d(mesh, angular_frequency=1e3, electrical_conductivity=sigma,
                              stranded_coils=(StrandedCoil(bad, 0.0),))
    lumpy = np.zeros_like(w)
    lumpy[mesh.regions == 2, 2] = 1.0                    # axial current that stops at the layer faces
    with pytest.raises(ValueError, match="divergence free"):
        solve_eddy_current_3d(mesh, angular_frequency=1e3, electrical_conductivity=sigma,
                              stranded_coils=(StrandedCoil(lumpy, 0.0),))
    with pytest.raises(ValueError, match="resistance"):
        solve_eddy_current_3d(mesh, angular_frequency=1e3, electrical_conductivity=sigma,
                              stranded_coils=(StrandedCoil(w, -1.0),))
    res = solve_eddy_current_3d(mesh, angular_frequency=1e3, electrical_conductivity=sigma,
                                stranded_coils=(StrandedCoil(w, 2.0),))
    assert res.impedance[0, 0].real == pytest.approx(2 * res.dissipated_power[0], rel=1e-12, abs=0)   # R_dc + 2 P_eddy
    with pytest.raises(ValueError, match="exactly one"):
        port_coefficients(res)
