# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""LockingWarning of the harmonic, transient, explicit and buckling solves on linear tetrahedra, against closed forms."""
import warnings

import numpy as np
import pytest

from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.explicit_dynamics3d import solve_explicit_dynamics_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.random_vibration3d import solve_random_vibration_3d
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.structural_modes3d import LockingWarning
from galerkin.structural_transient3d import solve_structural_transient_3d

E, RHO, L, H = 200e9, 7800.0, 0.1, 0.01
MATERIAL = dict(youngs_modulus=E, poisson_ratio=0.3)
#: first bending frequency of the cantilever (Euler-Bernoulli)
FIRST = 1.8751040687**2*np.sqrt(E*H**2/12/RHO/L**4)/(2*np.pi)


def beam(cells):
    mesh = box_mesh(L, H, H, 10*cells, cells, cells)
    return mesh, {(int(node), axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}


def told(solve, *args, **kwargs):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve(*args, **kwargs)
    return result, [str(w.message) for w in caught if w.category is LockingWarning]


def rod(cells, waves, frequencies=1):
    """A rod held at x = 0 that can only move along x, driven at its end at ``waves`` wavelengths over its length."""
    mesh = box_mesh(1.0, 0.1, 0.1, cells, 1, 1)
    held = {(int(node), 0): 0.0 for node in mesh.boundary["x0"]} | {(n, axis): 0.0 for n in range(mesh.num_nodes) for axis in (1, 2)}
    k = 2*np.pi*waves*np.linspace(1/frequencies, 1, frequencies)
    result, said = told(solve_structural_harmonic_3d, mesh, youngs_modulus=E, poisson_ratio=0.0, mass_density=RHO,
                        prescribed_displacement=held, frequency=k*np.sqrt(E/RHO)/(2*np.pi), traction={"x1": (1.0, 0, 0)})
    tip = result.displacement[:, mesh.boundary["x1"], 0].real.mean(axis=1)
    return tip/(np.tan(k)/(E*k)), said


def test_a_bent_bar_driven_below_its_first_frequency():
    for cells in (1, 2):
        mesh, held = beam(cells)
        drive = dict(mass_density=RHO, prescribed_displacement=held, frequency=[0.3*FIRST], traction={"x1": (0, 0, 1e5)}, **MATERIAL)
        soft, said = told(solve_structural_harmonic_3d, mesh, **drive)
        assert len(said) == 1 and "1 of 1 frequencies" in said[0]
        fine = QuadraticMesh3D(mesh)
        drive["prescribed_displacement"] = {(int(n), a): 0.0 for n in np.flatnonzero(fine.nodes[:, 0] == 0) for a in range(3)}
        right, said = told(solve_structural_harmonic_3d, fine, **drive)
        assert not said
        assert abs(soft.displacement).max() < 0.65*abs(right.displacement).max()


def test_a_wave_needs_enough_elements_and_no_bending_is_involved():
    ratio, said = rod(12, 1.8)                                  # 7 elements to a wavelength
    assert abs(ratio[0] - 1) > 0.2 and said
    ratio, said = rod(60, 1.8)                                  # 33
    assert abs(ratio[0] - 1) < 0.05 and not said


def test_a_sweep_across_resonances_of_a_fine_mesh_does_not_warn():
    ratio, said = rod(60, 1.8, 21)
    assert np.median(abs(ratio - 1)) < 0.02 and not said
    assert rod(8, 1.8, 21)[1]


def test_a_step_load_and_a_random_vibration():
    mesh, held = beam(2)
    run = dict(mass_density=RHO, prescribed_displacement=held, **MATERIAL)
    assert told(solve_structural_transient_3d, mesh, time=np.linspace(0, 1/FIRST, 41), traction={"x1": (0, 0, 1e5)}, **run)[1]
    assert not told(solve_structural_transient_3d, mesh, time=np.linspace(0, 1e-4, 41), traction={"x1": (1e5, 0, 0)},
                    **run | dict(poisson_ratio=0.0))[1]
    assert told(solve_random_vibration_3d, mesh, excitation_direction=(0, 0, 1), modal_damping_ratio=0.02, mode_count=2,
                frequency=[100.0, 5000.0], base_acceleration_spectral_density=[1.0, 1.0], **run)[1]


def test_a_column_buckles_below_the_load_computed():
    euler = np.pi**2*E*H**4/12/(4*L**2)/H**2
    for order, wrong in ((1, True), (2, False)):
        mesh, held = beam(2)
        if order == 2:
            mesh = QuadraticMesh3D(mesh)
            held = {(int(n), a): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0) for a in range(3)}
        found, said = told(solve_linear_buckling_3d, mesh, prescribed_displacement=held, traction={"x1": (-1.0, 0, 0)}, **MATERIAL)
        assert (found.load_factor[0] > 1.3*euler) == wrong == bool(said)
        if not wrong:
            assert found.load_factor[0] == pytest.approx(euler, rel=0.02)


def test_explicit_dynamics_in_bending_but_not_in_a_turn_or_a_pull():
    """A step load at the tip: twice the static deflection at most, of which one element through gives a third."""
    mesh, held = beam(1)
    load = 1e5
    run = dict(mass_density=RHO, time=np.linspace(0, 0.6/FIRST, 13), **MATERIAL)
    bent, said = told(solve_explicit_dynamics_3d, mesh, prescribed_displacement=held, traction={"x1": (0, 0, load)}, **run)
    assert said and bent.displacement[..., 2].max() < 0.5*2*load*H**2*L**3/(3*E*H**4/12)
    pulled = run | dict(time=np.linspace(0, 1e-4, 11), poisson_ratio=0.0)
    assert not told(solve_explicit_dynamics_3d, mesh, prescribed_displacement=held, traction={"x1": (1e7, 0, 0)}, **pulled)[1]
    spin = 2000.0*np.column_stack([-mesh.nodes[:, 2], 0*mesh.nodes[:, 0], mesh.nodes[:, 0]])
    spun, said = told(solve_explicit_dynamics_3d, mesh, initial_velocity=spin, **run | dict(time=np.linspace(0, 5e-4, 6)))
    assert not said and abs(spun.displacement).max() > 0.05


@pytest.mark.parametrize("named", [True, False])
def test_explicit_dynamics_names_the_body(named):
    """Two bars side by side, one with 1 element through its thickness that bends and one that rests."""
    one = box_mesh(L, H, H, 10, 1, 1)
    other = one.nodes + [0, 0, 5*H]
    mesh = Mesh3D(np.vstack([one.nodes, other]), np.vstack([one.tets, one.tets + one.num_nodes]),
                  **(dict(regions=np.repeat([0, 1], one.num_tets), region_names=["rests", "bends"]) if named else {}))
    push = np.zeros((mesh.num_nodes, 3))
    push[one.num_nodes:, 2] = 10*(one.nodes[:, 0]/L)**2
    held = {(int(node), axis): 0.0 for node in np.flatnonzero(mesh.nodes[:, 0] == 0) for axis in range(3)}
    _, [said] = told(solve_explicit_dynamics_3d, mesh, mass_density=RHO, prescribed_displacement=held, initial_velocity=push,
                     time=np.linspace(0, 0.4/FIRST, 13), **MATERIAL)
    assert f"in one of the 2 separate bodies, {one.num_tets} tetrahedra{" of 'bends'" if named else ''} around (0.05, 0.005, 0.055) m" in said
