# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.maxwell3d with a Cartesian perfectly matched layer: the TE10 waveguide criteria W0-W4 and Y1,
registered before the layer was written (docs/packages/galerkin/maxwell3d.md, Perfectly matched layer).

Guide a = 0.02 m (x), b = 0.01 m (y); meshes box_mesh(a, b, 0.06, 2m, m, 6m); inner box z in [0, 0.04], layer on
z1 only, d = 0.02 m, port z0, 10 GHz. sigma_max follows from the target continuous reflection R_c:
R_c = exp(-2 beta sigma_max d / (3 omega)), and the continuous S11 at the port is
S11_c = -exp(2 i beta (0.04 + d)) R_c. m = 12 and order 2 at m = 6 are slow.
"""
from functools import lru_cache

import numpy as np
import pytest
import scipy.sparse as sp

from galerkin.acoustics3d import PMLBox as AcousticPMLBox
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.maxwell3d import PMLBox, scattering_matrix_3d, solve_time_harmonic_electric_field_3d

A, B, L, D, F = 0.02, 0.01, 0.04, 0.02, 10e9
C0 = 299792458.0
OMEGA = 2.0 * np.pi * F
K0 = OMEGA / C0
BETA = np.sqrt(K0 * K0 - (np.pi / A) ** 2)
ABC_REFLECTION = (K0 - BETA) / (K0 + BETA)                     # 0.2034


def sigma_max(reflection, thickness=D):
    return -3.0 * OMEGA * np.log(reflection) / (2.0 * BETA * thickness)


def layer(reflection, thickness=D):
    return PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(A, B, L),
                  pml_thickness={"z1": thickness}, pml_absorption_rate={"z1": sigma_max(reflection, thickness)})


def s11_continuous(reflection, thickness=D):
    return -np.exp(2j * BETA * (L + thickness)) * reflection


@lru_cache(maxsize=None)
def mesh(m, thickness=D):
    return box_mesh(A, B, L + thickness, 2 * m, m, int(round(2 * m * (L + thickness) / A)))


@lru_cache(maxsize=None)
def s11(m, reflection, order=1):
    res = solve_time_harmonic_electric_field_3d(mesh(m), frequency=F, relative_permittivity=1.0, port_faces=["z0"],
                                                driven_port="z0", pml=layer(reflection), element_order=order)
    return complex(res.scattering_parameter[0])


def magnitude_error(m, reflection, order=1):
    return abs(abs(s11(m, reflection, order)) - reflection) / reflection


def complex_error(m, reflection, order=1):
    exact = s11_continuous(reflection)
    return abs(s11(m, reflection, order) - exact) / abs(exact)


def test_pml_box_is_the_acoustic_class():
    assert PMLBox is AcousticPMLBox


def test_w0_first_order_absorbing_end_matches_the_closed_form():
    res = solve_time_harmonic_electric_field_3d(box_mesh(A, B, L, 12, 6, 24), frequency=F, relative_permittivity=1.0,
                                                port_faces=["z0"], driven_port="z0", absorbing_faces=["z1"])
    value = abs(res.scattering_parameter[0])
    print(f"W0: |S11| = {value:.5f}, closed form {ABC_REFLECTION:.5f}")
    assert abs(value - ABC_REFLECTION) <= 5e-3


def test_w1a_w2_order_one_m6():
    w1a = magnitude_error(6, 0.1)
    w2 = abs(s11(6, 1e-8))
    print(f"W1a m=6: {w1a:.3e}; W2 m=6: |S11| = {w2:.3e}")
    assert w1a <= 3e-2
    assert w2 <= 1.0e-2


@pytest.mark.slow
def test_w1_w2_order_one_m12():
    w1a = magnitude_error(12, 0.1)
    errors = [complex_error(m, 0.1) for m in (3, 6, 12)]
    rate = np.log2(errors[1] / errors[2])
    w2 = [abs(s11(m, 1e-8)) for m in (3, 6, 12)]
    print(f"W1a m=12: {w1a:.3e}; W1b complex errors m=3,6,12: {['%.3e' % e for e in errors]}, order 6->12 {rate:.3f}")
    print(f"W2 |S11| m=3,6,12: {['%.3e' % v for v in w2]}")
    assert w1a <= 3e-2
    assert errors[2] <= 5e-2
    assert rate >= 1.5
    assert w2[2] <= 0.5 * w2[1]


def test_w3_order_two_m3():
    w1a = magnitude_error(3, 0.1, order=2)
    w2 = abs(s11(3, 1e-8, order=2))
    print(f"W3 order 2 m=3: W1a {w1a:.3e}; |S11| strong {w2:.3e}")
    assert w1a <= 3e-2
    assert w2 <= 1.0e-2


@pytest.mark.slow
def test_w3_w4_order_two_m6():
    w1a = magnitude_error(6, 0.1, order=2)
    ratio = complex_error(6, 0.1, order=2) / complex_error(6, 0.1, order=1)
    print(f"W3 order 2 m=6: W1a {w1a:.3e}; W4 complex error ratio order 2 / order 1 at m=6: {ratio:.3e}")
    assert w1a <= 3e-2
    assert ratio <= 0.25


@pytest.mark.parametrize("order", [1, 2])
def test_y1_system_is_complex_symmetric(order):
    from galerkin.maxwell3d import _setup
    captured = {}
    import galerkin.maxwell3d as module
    original = module._factor

    def spy(system, free, symmetric=False):
        captured["system"] = sp.csr_matrix(system)
        return original(system, free, symmetric)

    module._factor = spy
    try:
        _setup(mesh(3), F, 1.0, ["z0"], None, order, pml=layer(1e-4))
    finally:
        module._factor = original
    a = captured["system"]
    gap = abs(a - a.T).max()
    print(f"Y1 order {order}: max |A - A^T| / max |A| = {gap / abs(a).max():.2e}")
    assert gap <= 1e-14 * abs(a).max()


def test_passivity_post_hoc():
    """Post hoc, not registered: the layer-terminated guide is passive, |S11| <= 1."""
    for reflection in (1e-1, 1e-4):
        assert abs(s11(3, reflection)) <= 1.0


def test_refusals():
    good = layer(1e-4)
    guide = mesh(3)
    kw = dict(frequency=F, relative_permittivity=1.0, port_faces=["z0"], driven_port="z0")
    with pytest.raises(TypeError, match="PMLBox"):
        solve_time_harmonic_electric_field_3d(guide, pml={"z1": D}, **kw)
    short = PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(A, B, L),
                   pml_thickness={"z1": D / 2}, pml_absorption_rate={"z1": 1e9})
    with pytest.raises(ValueError, match="pml_thickness"):
        solve_time_harmonic_electric_field_3d(guide, pml=short, **kw)
    with pytest.raises(ValueError, match="reaches into the perfectly matched layer"):
        solve_time_harmonic_electric_field_3d(guide, frequency=F, relative_permittivity=1.0, port_faces=["z0", "z1"],
                                              driven_port="z0", pml=good)
    with pytest.raises(ValueError, match="reaches into the perfectly matched layer"):
        scattering_matrix_3d(guide, frequency=F, relative_permittivity=1.0, port_faces=["z0"], absorbing_faces=["z1"],
                             pml=good)
    # post hoc (decided when the iterative solver landed): the layer is refused with solver="gmres"
    with pytest.raises(ValueError, match="not offered with solver='gmres'"):
        solve_time_harmonic_electric_field_3d(guide, pml=good, solver="gmres", **kw)
    zc = guide.nodes[guide.tets][:, :, 2].mean(axis=1)
    lossy = Mesh3D(guide.nodes, guide.tets, regions=(zc > L).astype(int), region_names=["vacuum", "outer"],
                   tagged_faces=guide.tagged_faces)
    with pytest.raises(ValueError, match="must be vacuum"):
        solve_time_harmonic_electric_field_3d(lossy, frequency=F, relative_permittivity={"vacuum": 1.0, "outer": 2.0},
                                              port_faces=["z0"], driven_port="z0", pml=good)
