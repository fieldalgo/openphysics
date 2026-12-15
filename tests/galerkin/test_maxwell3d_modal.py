# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d modal (TEM) ports: analytic coax line, invariants and refusals.

The analytic reference is the coax TEM line: S21 = exp(+i beta L) (exp(-i omega t)), S11 = 0, with
beta = k0 sqrt(eps_r). The port mode is the P1 Laplace potential's edge differences on each port annulus.
"""
import numpy as np
import pytest

from coax_meshes3d import coax, tem_mode
from galerkin.core.spaces import EdgeSpace3D
from galerkin.maxwell3d import ModalPorts3DResult, solve_modal_ports_3d, tangential_face_mass_3d

A, B, LENGTH, EPS = .25e-3, 1e-3, 5e-3, 4.0
C0 = 299792458.0


def line(nr=1, nt=12, nz=2):
    mesh, tri, layer = coax(A, B, LENGTH, nr, nt, nz)
    return mesh, [tem_mode(mesh, tri, layer, 0, A), tem_mode(mesh, tri, layer, nz, A)]


def solve(mesh, modes, frequency=1e9, **kw):
    kw.setdefault("relative_permittivity", EPS)
    return solve_modal_ports_3d(mesh, frequency=frequency, port_faces=["near", "far"], modes=modes, **kw)


def test_coax_tem_line_converges_to_the_analytic_transmission():
    errors = []
    for config in [(1, 12, 2), (2, 24, 4), (4, 48, 8)]:
        res = solve(*line(*config))
        s = res.scattering_parameter[0]
        exact = np.exp(1j * 2 * np.pi * 1e9 / C0 * np.sqrt(EPS) * LENGTH)
        errors.append(abs(s[1, 0] - exact))
        assert max(abs(s[0, 0]), abs(s[1, 1])) < .02
        assert np.max(np.abs(s - s.T)) <= 1e-8                     # E4 reciprocity
        assert res.relative_residual.max() <= 1e-8
        assert np.all(np.sum(np.abs(s) ** 2, axis=0) <= 1 + 1e-8)  # lossless: no power gain
    print("|S21 - exact|:", [f"{e:.2e}" for e in errors])
    assert errors[0] > errors[1] > errors[2]
    assert errors[-1] < .02


def test_frequency_sweep_equals_single_calls_and_result_surface():
    mesh, modes = line(2, 16, 3)
    sweep = solve(mesh, modes, [5e8, 1e9, 2e9])
    assert isinstance(sweep, ModalPorts3DResult)
    assert sweep.units["electric_field_line_integral"] == "V" and sweep.units["frequency"] == "Hz"
    space = EdgeSpace3D(mesh)
    assert sweep.electric_field_line_integral.shape == (3, space.num_edges, 2)
    assert sweep.scattering_parameter.shape == (3, 2, 2) and sweep.relative_residual.shape == (3, 2)
    for n, f in enumerate([5e8, 1e9, 2e9]):
        one = solve(mesh, modes, f)
        np.testing.assert_allclose(one.scattering_parameter[0], sweep.scattering_parameter[n], rtol=0, atol=1e-13)
    for name in ("frequency", "scattering_parameter", "electric_field_line_integral", "relative_residual"):
        assert not getattr(sweep, name).flags.writeable


def test_positive_mode_scale_and_port_order_do_not_change_s():
    mesh, modes = line(2, 16, 3)
    base = solve(mesh, modes).scattering_parameter[0]
    scaled = solve(mesh, [3.0 * modes[0], 0.5 * modes[1]]).scattering_parameter[0]
    np.testing.assert_allclose(scaled, base, rtol=0, atol=1e-12)
    swapped = solve_modal_ports_3d(mesh, frequency=1e9, relative_permittivity=EPS, port_faces=["far", "near"],
                                   modes=modes[::-1]).scattering_parameter[0]
    np.testing.assert_allclose(swapped, base[::-1, ::-1], rtol=0, atol=1e-12)


def test_tangential_face_mass_is_symmetric_and_integrates_the_mode():
    mesh, modes = line(2, 16, 3)
    mass = tangential_face_mass_3d(mesh, ["near"])
    assert abs(mass - mass.T).max() <= 1e-15 * abs(mass).max()
    # the TEM mode's energy tends to the annulus capacitance per permittivity, 2 pi / ln(b/a) (phi 1 -> 0)
    errors = []
    for nr, nt in [(2, 16), (4, 32), (8, 64)]:
        fine, tri, layer = coax(A, B, LENGTH, nr, nt, 1)
        e = tem_mode(fine, tri, layer, 0, A)
        errors.append(abs(e @ (tangential_face_mass_3d(fine, ["near"]) @ e) / (2 * np.pi / np.log(B / A)) - 1))
    assert errors[0] > errors[1] > errors[2] and errors[-1] < .01
    with pytest.raises(ValueError):
        tangential_face_mass_3d(mesh, [])
    with pytest.raises(TypeError):
        tangential_face_mass_3d(mesh.nodes, ["near"])


@pytest.mark.parametrize("change", ["shape", "boolean", "nan", "off_face", "zero", "text"])
def test_bad_modes_are_refused(change):
    mesh, modes = line()
    modes = np.array(modes)
    if change == "shape":
        bad, error = modes[:, :-1], ValueError
    elif change == "boolean":
        bad, error = modes.astype(object), TypeError
        bad[0, 0] = True
    elif change == "nan":
        bad, error = modes.copy(), ValueError
        bad[0, np.flatnonzero(modes[0])[0]] = np.nan
    elif change == "off_face":
        bad, error = modes.copy(), ValueError
        bad[0] = modes[1]
    elif change == "zero":
        bad, error = np.zeros_like(modes), ValueError
    else:
        bad, error = "modes", TypeError
    with pytest.raises(error):
        solve(mesh, bad)


@pytest.mark.parametrize("frequency", [0, -1, [1e9, 1e9], [1e9, 5e8], [], [[1e9]], True, float("nan")])
def test_bad_frequencies_are_refused(frequency):
    mesh, modes = line()
    with pytest.raises((TypeError, ValueError)):
        solve(mesh, modes, frequency)


def test_port_medium_must_be_uniform_real_and_tags_valid():
    def half(centroids):
        return (centroids[:, 0] > 0).astype(int), ["left", "right"]
    mesh, tri, layer = coax(A, B, LENGTH, 1, 12, 2, regions=half)
    modes = [tem_mode(mesh, tri, layer, 0, A), tem_mode(mesh, tri, layer, 2, A)]
    with pytest.raises(ValueError):
        solve(mesh, modes, relative_permittivity={"left": 4.0, "right": 2.0})
    with pytest.raises(ValueError):
        solve(mesh, modes, relative_permittivity=4.0 + 0.1j)
    with pytest.raises(ValueError):
        solve_modal_ports_3d(mesh, frequency=1e9, relative_permittivity=EPS, port_faces=["near", "nowhere"],
                             modes=modes)
    with pytest.raises(ValueError):
        solve_modal_ports_3d(mesh, frequency=1e9, relative_permittivity=EPS, port_faces=["near", "far"],
                             modes=modes, absorbing_faces=["far"])
    with pytest.raises(ValueError):
        solve_modal_ports_3d(mesh, frequency=1e9, relative_permittivity=EPS, port_faces=[], modes=modes)
