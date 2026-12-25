# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S between rectangular ports of different size is a ratio of powers: a step into a narrower guide against mode matching."""
import numpy as np
import pytest

from galerkin import maxwell3d
from galerkin.maxwell3d import scattering_matrix_3d, solve_time_harmonic_electric_field_3d, sweep_scattering_3d
from galerkin.mesh3d import Mesh3D, box_mesh

A, B, OPEN, LENGTH, FREQUENCY = 0.02, 0.01, 0.015, 0.015, 13e9
#: mode matching without finite elements (160 modes in the narrow guide), unit incident power, ports 15 mm from the step
REFERENCE = np.array([[0.05533 - 0.09945j, 0.90991 - 0.39889j],
                      [0.90991 - 0.39889j, -0.11063 - 0.02670j]])
KEYS = dict(relative_permittivity=1.0, port_faces=["wide", "narrow"])


def stepped(before, cells=8, opening=OPEN):
    """The guide 0 < x < A over a length ``before`` and 0 < x < ``opening`` over LENGTH beyond it, on cells of A / ``cells``."""
    box = box_mesh(A, B, before + LENGTH, cells, cells // 2, round((before + LENGTH) * cells / A))
    x, _, z = box.nodes[box.tets].mean(axis=1).T
    used, tets = np.unique(box.tets[(z < before) | (x < opening)], return_inverse=True)
    nodes, tets = box.nodes[used], tets.reshape(-1, 4)
    faces = tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)             # wound outward
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    faces = faces[first[count == 1]]
    height = nodes[faces][..., 2]
    wide, narrow = (height < 1e-9).all(axis=1), (height > before + LENGTH - 1e-9).all(axis=1)
    return Mesh3D(nodes, tets, tagged_faces={"wide": faces[wide], "narrow": faces[narrow], "wall": faces[~(wide | narrow)]})


@pytest.fixture(scope="module")
def step():
    return stepped(LENGTH)


def test_a_step_is_reciprocal_keeps_the_power_and_is_that_of_mode_matching(step):
    error = []
    for mesh in (step, stepped(LENGTH, 12)):                            # even elements of 2.5 and 1.67 mm
        s = scattering_matrix_3d(mesh, frequency=FREQUENCY, element_order=2, **KEYS).scattering_parameter
        assert abs(s[0, 1] - s[1, 0]) <= 1e-10
        assert np.max(np.abs(1.0 - np.sum(np.abs(s) ** 2, axis=0))) <= 5e-3
        error.append(np.max(np.abs(s - REFERENCE)))
    assert error[1] <= 0.8 * error[0] and error[0] <= 0.015             # slow beside a sharp edge, but towards it


@pytest.mark.parametrize("order", [1, 2])
def test_the_driven_column_is_that_of_the_matrix(step, order):
    matrix = scattering_matrix_3d(step, frequency=FREQUENCY, element_order=order, **KEYS).scattering_parameter
    for d, port in enumerate(KEYS["port_faces"]):
        column = solve_time_harmonic_electric_field_3d(step, frequency=FREQUENCY, driven_port=port, element_order=order, **KEYS)
        assert np.max(np.abs(column.scattering_parameter - matrix[:, d])) <= 1e-12


def test_the_sweep_follows_the_ports_over_the_band(step):
    frequency = np.linspace(11.5e9, 14e9, 5)
    swept = sweep_scattering_3d(step, frequency=frequency, **KEYS).scattering_parameter
    for f, s in zip(frequency, swept):
        assert np.max(np.abs(s - scattering_matrix_3d(step, frequency=f, **KEYS).scattering_parameter)) <= 1e-6


def test_the_higher_mode_estimate_holds_for_either_port():
    """A port 5 mm from a step to 12.5 mm: the error of S11 and of S22 against mode matching, each beside its own column's estimate.
    Taken to the power of the port that receives instead, the second column would say a third."""
    reference = np.array([0.22511 + 0.22649j, 0.19663 + 0.25162j])
    result = scattering_matrix_3d(stepped(0.005, opening=0.0125), frequency=FREQUENCY, element_order=2, **KEYS)
    actual = np.abs(np.diag(result.scattering_parameter) - reference)
    assert np.sum(result.higher_mode_error, axis=0) == pytest.approx(actual, rel=0.35)


def test_the_factor_between_equal_ports_is_exactly_one():
    mesh = box_mesh(A, B, 0.02, 4, 2, 4)
    power = maxwell3d._port_powers([maxwell3d._port(mesh, tag) for tag in ("z0", "z1")], [211.3, 211.3])
    assert np.sqrt(power / power[0]).tolist() == [1.0, 1.0]


def test_a_narrow_port_below_its_cutoff_or_filled_is_refused(step):
    """No power wave is made of a mode that carries no power, and the fill of a port is not guessed."""
    for call in (scattering_matrix_3d, sweep_scattering_3d):
        frequency = 9e9 if call is scattering_matrix_3d else [8e9, 9e9, 9.5e9]                            # TE10: 7.5 and 10 GHz
        with pytest.raises(ValueError, match="band of port 'narrow'"):
            call(step, frequency=frequency, **KEYS)
    x, _, z = step.nodes[step.tets].mean(axis=1).T
    filled = Mesh3D(step.nodes, step.tets, regions=(z > LENGTH).astype(int), region_names=["air", "fill"], tagged_faces=step.tagged_faces)
    fill = dict(relative_permittivity={"air": 1.0, "fill": 2.0}, port_faces=["wide", "narrow"])
    for f in (FREQUENCY, 9e9):                              # 9 GHz: below the cutoff of an empty port, not of the filled one, so the fill is the reason
        with pytest.raises(ValueError, match="'narrow' must be vacuum"):
            scattering_matrix_3d(filled, frequency=f, **fill)
        with pytest.raises(ValueError, match="'narrow' must be vacuum"):
            sweep_scattering_3d(filled, frequency=[f, 1.01 * f, 1.02 * f], **fill)
