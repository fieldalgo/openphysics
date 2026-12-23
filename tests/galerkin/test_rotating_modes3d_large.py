# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of static_deformation="large" of galerkin.rotating_modes3d, and of the warning of "small".

Criteria were fixed before the first run. The judge of which form is right is a blade that the centrifugal force bends
far, against a geometrically exact beam that shares nothing with galerkin (tests/_support/exact_beam.py).
"""
import warnings

import numpy as np
import pytest
from scipy import linalg, sparse

import buckling3d_cases as C
import rotating_cases as R
from exact_beam import CLAMP, ExactBeam
from galerkin._large_static3d import LargeStatic
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import LargeStaticDeformationWarning, campbell_diagram_3d, solve_rotating_modes_3d

STEEL = dict(youngs_modulus=R.E, poisson_ratio=R.NU, mass_density=R.RHO)
LENGTH, WIDTH, DEPTH = 0.2, 0.015, 0.01
OBLIQUE = np.array([1.0, 0.0, 1.0]) / np.sqrt(2)
#: rad/s at which the beam's tip moves by 0.1 and 0.2 of its length
SPEEDS = {"0.1 L": 548.0, "0.2 L": 810.0}


def blade(n, scale=1.0, pressure=1.0, cells=20):
    base = box_mesh(LENGTH * scale, WIDTH * scale, DEPTH * scale, cells * n, n, n)
    base = Mesh3D(base.nodes - np.array([0, WIDTH / 2, DEPTH / 2]) * scale, base.tets.copy(),
                  tagged_faces=base.tagged_faces)
    mesh = QuadraticMesh3D.from_mesh(base)
    clamp = {(int(i), c): 0.0 for i in C.on_plane(mesh.nodes, 0, 0.0, LENGTH * scale) for c in range(3)}
    return dict(mesh=mesh, youngs_modulus=R.E * pressure, poisson_ratio=R.NU, mass_density=R.RHO * pressure,
                prescribed_displacement=clamp, rotation_axis=OBLIQUE, position=(0, 0, 0), mode_count=4)


def quiet(**given):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", LargeStaticDeformationWarning)
        return solve_rotating_modes_3d(**given)


@pytest.fixture(scope="module")
def beam():
    out = {}
    for name, speed in SPEEDS.items():
        exact = ExactBeam(length=LENGTH, width=WIDTH, depth=DEPTH, young=R.E, poisson=R.NU, density=R.RHO)
        tip = exact.settle(CLAMP, spin=speed * OBLIQUE)
        out[name] = tip, exact.omega(CLAMP, 4, spin=speed * OBLIQUE).real / (2 * np.pi)
    return out


def errors(given, result, reference):
    mesh, (tip, frequency) = given["mesh"], reference
    moved = result.displacement[C.at(mesh.nodes, LENGTH, 0, 0, LENGTH)]
    return np.linalg.norm(moved - tip) / np.linalg.norm(tip), np.max(np.abs(result.frequency / frequency - 1))


@pytest.mark.parametrize("name", [pytest.param("0.1 L", marks=pytest.mark.slow), "0.2 L"])
def test_a_blade_bent_by_its_spin_follows_the_exact_beam(beam, name):
    given = blade(2)
    large = quiet(angular_velocity=SPEEDS[name], static_deformation="large", **given)
    assert max(errors(given, large, beam[name])) <= 1e-2
    # the form for small displacements is the wrong one here
    small = quiet(angular_velocity=SPEEDS[name], **given)
    assert min(errors(given, small, beam[name])) >= 0.03


@pytest.mark.slow
def test_the_bent_blade_converges():
    values = [quiet(angular_velocity=SPEEDS["0.2 L"], static_deformation="large", **blade(n)).frequency for n in (1, 2, 4)]
    for column in np.array(values).T:
        assert C.order_and_tail(column)[0] >= 1.8


@pytest.mark.parametrize("fault", ["no initial displacement", "no stress"])
def test_injected_faults_miss_the_beam(monkeypatch, beam, fault):
    original = LargeStatic.tangent

    def broken(self, u, stress=None):
        if stress is None and self.final:
            du = self.displacement_gradient(u)
            if fault == "no stress":
                return original(self, u, stress=np.zeros_like(du))
            return original(self, np.zeros_like(u)) + original(self, u) - original(self, u, stress=np.zeros_like(du))
        return original(self, u, stress)

    solved = LargeStatic.equilibrium

    def equilibrium(self, **given):
        self.final = False                                       # the static solution stays right
        u = solved(self, **given)
        self.final = True
        return u

    monkeypatch.setattr(LargeStatic, "tangent", broken)
    monkeypatch.setattr(LargeStatic, "equilibrium", equilibrium)
    given = blade(1)
    result = quiet(angular_velocity=SPEEDS["0.2 L"], static_deformation="large", **given)
    assert errors(given, result, beam["0.2 L"])[1] > 0.02          # 0.012 without the fault


def test_small_and_large_agree_as_the_speed_falls():
    given, base = blade(1), 0.2 * SPEEDS["0.1 L"]
    rest = [solve_rotating_modes_3d(angular_velocity=0.0, static_deformation=form, **given).frequency
            for form in ("small", "large")]
    np.testing.assert_allclose(rest[1], rest[0], rtol=1e-9)
    gaps = []
    for speed in (base, base / 2, base / 4):
        pair = [quiet(angular_velocity=speed, static_deformation=form, **given).frequency for form in ("small", "large")]
        gaps.append(np.max(np.abs(pair[1] - pair[0]) / rest[0]))
    assert np.all(np.log2(np.array(gaps[:-1]) / gaps[1:]) >= 1.9), gaps


@pytest.mark.parametrize("quadratic", [False, True], ids=["P1", "P2"])
def test_tangent_and_the_turn_that_costs_nothing(quadratic):
    """The tangent against differences, and an identity of a deformed free body: turned about the spin axis it stays in
    equilibrium. The free equilibrium is found without supports, whose reactions would break the identity."""
    solid, a, centre = R.free_block(quadratic)
    static = LargeStatic(solid.mesh, youngs_modulus={"a": 200.0, "b": 70.0}, poisson_ratio={"a": 0.3, "b": 0.2})
    size, rng = static.size, np.random.default_rng(0)
    u, v = 0.15 * np.sin(solid.mesh.nodes @ rng.standard_normal((3, 3))).ravel(), rng.standard_normal(size)
    slope = (static.internal(u + 1e-5 * v) - static.internal(u - 1e-5 * v)) / 2e-5
    assert np.max(np.abs(static.tangent(u) @ v - slope)) <= 1e-7 * np.max(np.abs(slope))

    across = sparse.kron(solid.scalar_mass, sparse.csr_matrix(np.eye(3) - np.outer(a, a)), format="csr")
    offset, u = (solid.mesh.nodes - centre).ravel(), np.zeros(size)
    for squared in (0.4, 0.8):                                    # Green strains of about 2 % and 5 %
        for _ in range(12):
            residual = squared * (across @ (offset + u)) - static.internal(u)
            u += linalg.lstsq((static.tangent(u) - squared * across).toarray(), residual, cond=1e-10)[0]
        turn = np.cross(a, (offset + u).reshape(-1, 3)).ravel()
        force = squared * (across @ turn)
        assert np.linalg.norm(static.tangent(u) @ turn - force) <= 1e-9 * np.linalg.norm(force)
        du = static.displacement_gradient(u)
        geometric = static.tangent(u) - static.tangent(u, stress=np.zeros_like(du))
        assert np.linalg.norm((solid.elastic + geometric) @ turn - force) >= 1e-3 * np.linalg.norm(force)


def test_units_do_not_matter():
    given, speed = blade(1, cells=8), SPEEDS["0.1 L"]
    reference = quiet(angular_velocity=speed, static_deformation="large", **given)
    for length in (1e-9, 1e-3, 1e3):
        for force in (1e-9, 1e3):
            ours = quiet(angular_velocity=speed / length, static_deformation="large",
                         **blade(1, scale=length, pressure=force / length ** 2, cells=8))
            np.testing.assert_allclose(ours.frequency * length, reference.frequency, rtol=1e-8)
            np.testing.assert_allclose(ours.displacement / length, reference.displacement, atol=1e-8 * LENGTH)


def test_a_static_load_beside_the_spin():
    """At rest an end force bends the blade like the exact beam; the traction keeps its direction."""
    exact = ExactBeam(length=LENGTH, width=WIDTH, depth=DEPTH, young=R.E, poisson=R.NU, density=R.RHO)
    force = 0.6 * R.E * WIDTH * DEPTH ** 3 / 12 / LENGTH ** 2
    tip = exact.settle(CLAMP, tip_force=(0, 0, force))
    given = blade(2)
    result = quiet(angular_velocity=0.0, static_deformation="large", traction={"x1": (0, 0, force / (WIDTH * DEPTH))}, **given)
    frequency = exact.omega(CLAMP, 4).real / (2 * np.pi)
    assert max(errors(given, result, (tip, frequency))) <= 1e-2


def test_the_small_form_warns_outside_its_range():
    given = blade(1)
    with pytest.warns(LargeStaticDeformationWarning, match='static_deformation="large"'):
        solve_rotating_modes_3d(angular_velocity=SPEEDS["0.1 L"], **given)
    straight = {**given, "rotation_axis": (0, 0, 1)}                # the same speed only stretches it
    with warnings.catch_warnings():
        warnings.simplefilter("error", LargeStaticDeformationWarning)
        campbell_diagram_3d(**{**straight, "angular_velocity": [0.0, SPEEDS["0.1 L"], SPEEDS["0.2 L"]]})


def test_limits_of_the_large_form():
    given = blade(1, cells=8)
    straight = {**given, "rotation_axis": (0, 0, 1)}
    with pytest.warns(LargeStaticDeformationWarning, match="linear stress-strain law"):
        solve_rotating_modes_3d(angular_velocity=1.2e4, static_deformation="large", **straight)
    # spun about a point beyond its tip the blade is compressed: past buckling, straight, it is in unstable equilibrium
    inward = {**straight, "position": (2 * LENGTH, 0, 0)}
    unstable = quiet(angular_velocity=2.5e3, static_deformation="large", **inward)
    assert np.max(unstable.growth_rate) > 1.0
    with pytest.raises(ValueError, match="no static equilibrium"):
        quiet(angular_velocity=1e5, static_deformation="large", **inward)
    with pytest.raises(ValueError, match="temperature"):
        solve_rotating_modes_3d(angular_velocity=1.0, static_deformation="large", stress_free_temperature=300.0, **given)
    with pytest.raises(ValueError, match="static_deformation"):
        solve_rotating_modes_3d(angular_velocity=1.0, static_deformation="huge", **given)
