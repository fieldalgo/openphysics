# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``higher_mode_error`` of ``scattering_matrix_3d``: the higher modes on ports near a dielectric that fills half the width,
against mode matching with the same first-order port condition."""
import numpy as np
import pytest
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from scipy.constants import speed_of_light

from galerkin import maxwell3d
from galerkin.maxwell3d import PMLBox, scattering_matrix_3d, solve_time_harmonic_electric_field_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from partly_filled_guide import partly_filled_guide

A, B, CELL, EPS, FREQUENCY = 0.02, 0.008, 0.002, 6.0, 11e9
K0 = 2.0 * np.pi * FREQUENCY / speed_of_light


def solved(before, after, fill, order=2, frequency=FREQUENCY, **options):
    """A slab 6 mm long over ``fill`` of the width, ``before`` and ``after`` cells of 2 mm from the ports."""
    cells = before + 3 + after
    mesh = box_mesh(A, B, cells * CELL, 10, 4, cells)
    x, _, z = mesh.nodes[mesh.tets].mean(axis=1).T
    slab = (x < fill * A) & (z > before * CELL) & (z < (before + 3) * CELL)
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=slab.astype(int), region_names=["air", "slab"], tagged_faces=mesh.tagged_faces)
    result = scattering_matrix_3d(mesh, frequency=frequency, relative_permittivity={"air": 1.0, "slab": EPS},
                                  port_faces=["z0", "z1"], element_order=order, **options)
    here = (A, 2.0 * np.pi * frequency / speed_of_light, EPS, 0.0, fill * A, before * CELL, 3 * CELL, after * CELL)
    return result, partly_filled_guide(*here), partly_filled_guide(*here, first_order_ports=True)


def test_the_solve_is_that_of_the_first_order_ports_and_the_estimate_its_modes():
    result, true, first_order = solved(2, 3, 0.5)
    s = result.scattering_parameter[:, 0]
    assert abs(s - first_order[:, 0]).max() < 0.02 < 0.2 < abs(s - true[:, 0]).max()      # not a matter of the mesh
    k = np.pi / A * np.arange(1, 6)                                                       # the modes up to 5.5 pi / a
    beta = np.sqrt(K0 ** 2 - k ** 2 + 0j)
    expected = abs(first_order[:, :5]) ** 2 @ (abs(beta - beta[0]) / (2.0 * beta[0].real))
    assert result.higher_mode_error[:, 0] == pytest.approx(expected, rel=0.05)
    assert not result.higher_mode_error.flags.writeable


@pytest.mark.parametrize("order", [1, 2])
def test_far_ports_and_an_even_slab_have_none(order):
    assert solved(1, 1, 1.0, order)[0].higher_mode_error.max() < 5e-3                      # the whole width, 2 mm away
    assert solved(12, 12, 0.5, order)[0].higher_mode_error.max() < 5e-3


@pytest.mark.parametrize("frequency", [FREQUENCY, 14.7e9])                                # 14.7 GHz is 0.98 of the next cutoff
def test_ports_that_absorb_their_higher_modes(frequency):
    result, true, _ = solved(2, 3, 0.5, frequency=frequency, higher_modes=True)
    s = result.scattering_parameter
    assert abs(s[:, 0] - true[:, 0]).max() < 0.03 and abs(s - s.T).max() < 1e-12
    assert abs((abs(s) ** 2).sum(axis=0) - 1.0).max() < 1e-3 and result.higher_mode_error.max() < 1e-4
    field = solve_time_harmonic_electric_field_3d(
        box_mesh(A, B, 6 * CELL, 6, 2, 6), frequency=frequency, relative_permittivity=1.0, port_faces=["z0", "z1"],
        driven_port="z0", higher_modes=True)
    assert abs(field.scattering_parameter[0]) < 0.05


def test_higher_modes_is_refused_where_it_is_not_offered():
    mesh = box_mesh(A, B, 0.01, 4, 2, 4)
    kw = dict(frequency=FREQUENCY, relative_permittivity=1.0, port_faces=["z0", "z1"])
    with pytest.raises(ValueError, match="higher_modes is not offered with solver='gmres'"):
        scattering_matrix_3d(mesh, solver="gmres", higher_modes=True, **kw)
    with pytest.raises(TypeError, match="higher_modes must be a bool"):
        scattering_matrix_3d(mesh, higher_modes=1, **kw)


def block(material, order):
    """A block over a part of the width and the height, 1 mm from port z0: a conductor (its cells left out) or a dielectric."""
    n, cells = ((5, 2, 6) if order == 2 else (10, 2, 8)), 12e-3
    mesh = box_mesh(A, B, cells, *n)
    nodes = mesh.nodes.copy()
    first, step = nodes[:, 2] > 0, cells / n[2]
    nodes[first, 2] = 1e-3 + (nodes[first, 2] - step) * (cells - 1e-3) / (cells - step)
    x, y, z = nodes[mesh.tets].mean(axis=1).T
    inside = (x < 0.6 * A) & (y < 0.5 * B) & (z > 1e-3) & (z < 6e-3)
    if material != "metal":
        return Mesh3D(nodes, mesh.tets, regions=inside.astype(int), region_names=["air", "block"], tagged_faces=mesh.tagged_faces)
    tets = mesh.tets[~inside]
    used, tets = np.unique(tets, return_inverse=True)
    tets = tets.reshape(-1, 4)
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 3, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 1]]])
    _, index, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    outer, nodes = faces[index[count == 1]], nodes[used]
    ends = {tag: (np.abs(nodes[outer][..., 2] - z) < 1e-9).all(axis=1) for tag, z in (("z0", 0.0), ("z1", cells))}
    return Mesh3D(nodes, tets, tagged_faces={"z0": outer[ends["z0"]], "z1": outer[ends["z1"]], "wall": outer[~ends["z0"] & ~ends["z1"]]})


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("material", ["metal", "dielectric"])
def test_a_lossless_guide_loses_no_power_at_its_ports(material, order):
    kw = dict(frequency=13e9, relative_permittivity=1.0 if material == "metal" else {"air": 1.0, "block": 6.0},
              port_faces=["z0", "z1"], element_order=order)
    s = scattering_matrix_3d(block(material, order), higher_modes=True, **kw).scattering_parameter
    assert abs(s.conj().T @ s - np.eye(2)).max() < 1e-10 and abs(s - s.T).max() < 1e-10
    s = scattering_matrix_3d(block(material, order), **kw).scattering_parameter
    assert abs((abs(s) ** 2).sum(axis=0) - 1.0).max() > 1e-3


@pytest.mark.parametrize("order", [1, 2])
def test_a_resonance_of_the_closed_guide_changes_nothing(order, monkeypatch):
    """The matrix without its ports is that of a closed cavity, singular at its resonances: there another factor answers."""
    made, plain = [], maxwell3d._ModalPortFactor

    class Watched(plain):
        def __init__(self, *arguments):
            super().__init__(*arguments)
            made.append(self)

        def true(self):
            """S with the ports written into the matrix, which is then regular."""
            whole = csc_matrix(self.system - 1j * csc_matrix(self.vectors * self.gammas) @ csc_matrix(self.vectors).T)
            lu = splu(whole)
            ports, beta = self.vectors[:, self.beyond == 0.0], self.gammas[self.beyond == 0.0].real
            x = lu.solve(ports.astype(complex))
            x += lu.solve(ports - whole @ x)
            return -2j * np.sqrt(np.outer(beta, beta)) * (ports.T @ x) - np.eye(len(beta))
    monkeypatch.setattr(maxwell3d, "_ModalPortFactor", Watched)
    mesh = block("dielectric", order)

    def solve(frequency, eps=6.0, **options):
        kw = {"port_faces": ["z0", "z1"], **options}
        s = scattering_matrix_3d(mesh, frequency=frequency, relative_permittivity={"air": 1.0, "block": eps}, element_order=order,
                                 higher_modes=True, **kw).scattering_parameter
        return s, made[-1]
    # the closed resonance nearest to 12 GHz: inverse iteration on K - k^2 M, whose two terms two frequencies tell apart
    square = lambda f: (2.0 * np.pi * f / speed_of_light) ** 2                               # noqa: E731
    first, second = (solve(f)[1].system.real.tocsc() for f in (12e9, 13e9))
    mass = (first - second) / (square(13e9) - square(12e9))
    lu, x = splu(first), np.cos(1.7 * np.arange(first.shape[0]))
    for _ in range(200):
        x = lu.solve(mass @ x)
        x /= np.sqrt(x @ (mass @ x))
    f = np.sqrt(square(12e9) + x @ (first @ x)) * speed_of_light / (2.0 * np.pi)
    assert 10e9 < f < 14.5e9
    inner = np.unique(mesh.nodes[:, 2])[-3]
    layer = PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(A, B, inner), pml_thickness={"z1": 12e-3 - inner},
                   pml_absorption_rate={"z1": 3e11})
    one = {"port_faces": ["z0"]}
    for options in ({}, {"eps": 6.0 + 1e-9j}, one, {**one, "absorbing_faces": ["z1"]}, {**one, "pml": layer}):
        for shift in (0.0, 1e-14, 1e-9):
            s, factor = solve(f * (1.0 + shift), **options)
            if not options:                                          # the other systems have resonances of their own
                assert factor.iterated == (shift < 1e-10)
            assert abs(s - factor.true()).max() < 1e-9
