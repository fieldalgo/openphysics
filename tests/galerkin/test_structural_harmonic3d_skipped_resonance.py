# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``skipped_resonance``: the peak between the frequencies of a harmonic sweep, against a sweep fine enough to show it."""
import warnings

import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.response_spectrum3d import next_natural_frequency
from galerkin.structural_harmonic3d import skipped_resonance, solve_structural_harmonic_3d

MESH = QuadraticMesh3D(box_mesh(0.5, 0.05, 0.03, 5, 1, 1))
BODY = dict(youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7800.0,
            prescribed_displacement={(int(n), c): 0.0 for n in np.flatnonzero(MESH.nodes[:, 0] == 0) for c in range(3)})
ACROSS = dict(BODY, traction={"x1": (0.0, 0.0, 1e4)})


def natural(number):
    """Hz, of mode 1, 2, ...; a bar bends across its thickness first, then across its width."""
    return next_natural_frequency(MESH, **BODY, mode_count=number - 1) if number > 1 else (
        solve_first())


def solve_first():
    from galerkin.structural_modes3d import solve_structural_modes_3d
    return float(solve_structural_modes_3d(MESH, **BODY, mode_count=1).frequency[0])


def sweep(frequency, load=ACROSS, **damping):
    response = solve_structural_harmonic_3d(MESH, **load, frequency=frequency, **damping)
    return response, skipped_resonance(MESH, response=response, **load, **damping)


def largest(response):
    return np.sqrt((np.abs(response.displacement)**2).sum(axis=2)).max()


@pytest.mark.parametrize("damping", ["mass", "stiffness"])
def test_the_peak_is_that_of_a_fine_sweep(damping):
    """2 % at the first mode; the coarse sweep has points at 0.5 and 1.5 times its frequency."""
    first = solve_first()
    omega = 2*np.pi*first
    key, value = {"mass": ("mass_proportional_damping_coefficient", 2*0.02*omega),
                  "stiffness": ("stiffness_proportional_damping_coefficient", 2*0.02/omega)}[damping]
    coarse, found = sweep(first*np.array([1.5, 0.1, 0.5]), **{key: value})                # in any order
    fine, none = sweep(first*np.linspace(0.96, 1.04, 41), **{key: value})
    assert found.frequency == pytest.approx(first, rel=1e-6) and found.damping_ratio == pytest.approx(0.02, rel=1e-6)
    assert (found.below, found.above, found.searched_to) == (0.5*first, 1.5*first, None)
    assert found.displacement_amplitude == pytest.approx(largest(fine), rel=2e-3) and found.displacement_amplitude > 10*largest(coarse)
    assert none is None or none.displacement_amplitude < 1.001*largest(fine)


def test_the_spacing_advised_shows_the_peak():
    """The advice of the document warning: points no more than 0.8 zeta f apart miss at most 10 %, wherever they fall."""
    first = solve_first()
    beta = 2*0.02/(2*np.pi*first)
    for shift in (0.0, 0.25, 0.5):
        response, found = sweep(first*(1 + 0.8*0.02*(np.arange(-4, 5) + shift)), stiffness_proportional_damping_coefficient=beta)
        if shift:
            assert found.displacement_amplitude < 1.1*largest(response)
        else:
            assert found is None                                                       # the peak itself is in the sweep


def test_the_strongest_of_several_is_named_and_the_unloaded_ones_are_not():
    """The bar bends across its thickness (loaded) and across its width (not loaded, at another frequency)."""
    first, second = natural(1), natural(2)
    alpha = 2*0.01*2*np.pi*first
    _response, found = sweep([0.5*first, 0.7*(first + second), 9*first], mass_proportional_damping_coefficient=alpha)
    assert found.frequency == pytest.approx(first, rel=1e-6) and found.count >= 2            # with its second bending mode
    _response, found = sweep([1.05*first, 1.3*second], mass_proportional_damping_coefficient=alpha)
    assert found is None
    both = dict(BODY, traction={"x1": (0.0, 1e4, 1e4)})
    assert sweep([1.05*first, 1.3*second], load=both, mass_proportional_damping_coefficient=alpha)[1].frequency == pytest.approx(second, rel=1e-6)


def test_without_damping_there_is_no_amplitude():
    first = solve_first()
    _response, found = sweep([0.5*first, 0.9*first, 1.2*first])
    assert found.displacement_amplitude is None and found.damping_ratio == 0 and found.frequency == pytest.approx(first, rel=1e-6)
    assert sweep([0.5*first, 0.9*first])[1] is None and sweep([0.9*first])[1] is None


def test_an_overdamped_mode_has_no_peak():
    first = solve_first()
    assert sweep([0.5*first, 1.5*first], mass_proportional_damping_coefficient=2*0.8*2*np.pi*first)[1] is None


def test_how_far_it_looked():
    """Twenty modes of this bar end below 200 kHz."""
    first = solve_first()
    found = sweep([0.5*first, 1.5*first, 2e5], mass_proportional_damping_coefficient=10.0)[1]
    assert first < found.searched_to < 2e5


def test_the_locking_warning_is_not_said_twice():
    mesh = box_mesh(0.5, 0.05, 0.03, 10, 1, 1)
    held = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    body = dict(ACROSS, prescribed_displacement=held, stiffness_proportional_damping_coefficient=1e-6)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        response = solve_structural_harmonic_3d(mesh, **body, frequency=[10.0, 1000.0])
        # the shape of the mesh before the solve, and the response after it, each once
        assert [w.category.__name__ for w in caught] == ["LinearTetrahedraLockingWarning", "LockingWarning"]
        assert skipped_resonance(mesh, response=response, **body) is not None and len(caught) == 2


def test_only_a_response_is_taken():
    with pytest.raises(ValueError, match="response must be"):
        skipped_resonance(MESH, response=[1.0], **ACROSS)
