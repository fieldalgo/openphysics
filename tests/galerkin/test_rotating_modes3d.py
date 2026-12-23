# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.rotating_modes3d. Criteria were fixed before the first 3D run.

One test condition was corrected after the first results: the identities of a free body hold only when the
centrifugal force is in equilibrium by itself, so the body spins about a principal axis of inertia through its
mass centre (in a general orientation), not about any axis.
"""
import numpy as np
import pytest

import buckling3d_cases as C
import rotating_cases as R
from galerkin import _pencil3d, rotating_modes3d
from galerkin.buckling3d import RULE14
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import (SpinningSolid, campbell_diagram_3d, critical_speeds_3d,
                                       solve_rotating_modes_3d)

STEEL = dict(youngs_modulus=R.E, poisson_ratio=R.NU, mass_density=R.RHO)
LENGTH = 10 * C.B                                         # the pinned shaft, L/b = 10
REST = [R.fixed_frame_shaft_omega(LENGTH, k, 0.0)[2] for k in (1, 2)]
SPEEDS = np.array([0.3, 0.8, 1.5]) * REST[0]


def shaft(n, width=C.B, depth=C.B):
    mesh, pinned = R.shaft_mesh(10, n, width, depth)
    return dict(mesh=mesh, prescribed_displacement=pinned, prestress_displacement=R.static_supports(mesh, 10),
                **STEEL, **R.AXIS)


def bending(given, speed):
    """omega of the forward and backward whirls (rotating frame; forward negative below its critical speed is not
    distinguished) of the first two half-wave numbers, keyed (k, sense), from the modes with a clear whirl."""
    result = solve_rotating_modes_3d(angular_velocity=speed, mode_count=6, **given)
    assert np.max(np.abs(result.growth_rate)) <= 1e-6 * REST[0]
    whirling = [(2 * np.pi * f, np.sign(w)) for f, w in zip(result.frequency, result.whirl) if abs(w) > 0.9]
    out = {}
    for k in (1, 2):
        backward, forward = R.fixed_frame_shaft_omega(LENGTH, k, speed)[1:3] - speed
        for name, reference in (("forward", forward), ("backward", backward)):
            same = [w for w, s in whirling if s == np.sign(reference)]
            out[k, name] = min(same, key=lambda w: abs(w - abs(reference))) * np.sign(reference), reference
    return out


def test_the_shaft_references_in_the_two_frames_agree():
    for k in (1, 2):
        for speed in SPEEDS:
            rotating = np.sort(np.abs(R.shaft_omega(LENGTH, k, speed).real))[:4:2]
            fixed = np.sort(np.abs(R.fixed_frame_shaft_omega(LENGTH, k, speed)[1:3] - speed))
            np.testing.assert_allclose(rotating, fixed, rtol=1e-9)


@pytest.mark.parametrize("speed", SPEEDS, ids=["0.3", "0.8", "1.5"])
def test_a_spinning_shaft_follows_the_gyroscopic_beam(speed):
    """Frequencies, whirl senses and the gyroscopic split of the fixed-frame frequencies, also above the critical speed."""
    found = bending(shaft(2), speed)
    for (k, _), (ours, reference) in found.items():
        assert abs(ours - reference) <= 5e-3 * REST[k - 1], (k, ours, reference)
    split = found[2, "forward"][0] + found[2, "backward"][0] + 2 * speed
    reference = found[2, "forward"][1] + found[2, "backward"][1] + 2 * speed
    assert abs(split / reference - 1) <= 0.03


@pytest.mark.slow
@pytest.mark.parametrize("speed", SPEEDS, ids=["0.3", "0.8", "1.5"])
def test_the_spinning_shaft_converges(speed):
    found = [bending(shaft(n), speed) for n in (1, 2, 4)]
    for key in found[0]:
        ours, reference = found[2][key]
        assert abs(ours - reference) <= 5e-3 * REST[key[0] - 1]
        assert C.order_and_tail([f[key][0] for f in found])[0] >= 3, key


def test_critical_speeds_of_the_shaft():
    given = shaft(2)
    found = critical_speeds_3d(mode_count=4, **given)
    reference = np.repeat([R.shaft_critical_speed(LENGTH, k, C.B, C.B, 0) for k in (1, 2)], 2)
    assert np.max(np.abs(found.angular_velocity / reference - 1)) <= 5e-3
    # A sweep brackets the zero within 1e-5: a frequency just below, none but a growing mode just above. The mesh splits
    # the two bending planes a little, W1 < W2, and between them the growth rate is sqrt((W - W1) (W2 - W)).
    sweep = campbell_diagram_3d(angular_velocity=found.angular_velocity[0] * np.array([1 - 1e-5, 1 + 1e-5]), mode_count=1,
                                **given)
    assert sweep.frequency[0, 0] > 0 and abs(sweep.growth_rate[0, 0]) <= 1e-6 * REST[0]
    first, second = found.angular_velocity[:2]
    expected = np.sqrt((sweep.angular_velocity[1] - first) * (second - sweep.angular_velocity[1]))
    assert sweep.frequency[1, 0] == 0 and abs(sweep.growth_rate[1, 0] / expected - 1) <= 0.03


def test_unequal_bending_stiffness_is_unstable_between_its_critical_speeds():
    given = shaft(2, C.B, 1.2 * C.B)
    ends = np.array([R.shaft_critical_speed(LENGTH, 1, C.B, 1.2 * C.B, plane) for plane in (0, 1)])
    assert np.max(np.abs(critical_speeds_3d(mode_count=2, **given).angular_velocity / ends - 1)) <= 5e-3
    middle = ends.mean()
    growth = campbell_diagram_3d(angular_velocity=[0.95 * ends[0], middle, 1.05 * ends[1]], mode_count=3, **given).growth_rate
    reference = np.max(R.shaft_omega(LENGTH, 1, middle, C.B, 1.2 * C.B).imag)
    assert reference > 0 and abs(np.max(growth[1]) / reference - 1) <= 0.03
    assert np.max(np.abs(growth[[0, 2]])) <= 1e-6 * REST[0]


def blade(n, eta):
    """(flap, lag) in units of sqrt(E I / (rho A)) / L^2."""
    mesh, clamp, scale = R.blade_mesh(20, n)
    result = solve_rotating_modes_3d(mesh, prescribed_displacement=clamp, angular_velocity=eta * scale,
                                     mode_count=2, **STEEL, **R.AXIS)
    tip = np.abs(result.mass_normalized_displacement[:, C.on_plane(mesh.nodes, 0, 20 * C.B, 20 * C.B)]).mean(axis=1)
    flap = int(tip[1, 2] > tip[0, 2])
    omega = 2 * np.pi * result.frequency / scale
    return np.array([omega[flap], omega[1 - flap]])


@pytest.mark.parametrize("n", [2, pytest.param(4, marks=pytest.mark.slow)])
def test_a_spinning_blade_stiffens_like_the_euler_bernoulli_blade(n):
    rest, rest_beam = blade(n, 0), R.blade_omega(0)[0]
    assert np.max(np.abs(rest / rest_beam - 1)) <= 1e-2
    for eta in (2, 5):
        flap = R.blade_omega(eta)[0]
        reference = np.array([flap, np.sqrt(flap ** 2 - eta ** 2)])
        ours = blade(n, eta)
        assert np.max(np.abs(ours / reference - 1)) <= 1e-2
        slopes = (ours ** 2 - rest ** 2) / eta ** 2 - (reference ** 2 - rest_beam ** 2) / eta ** 2
        assert np.max(np.abs(slopes)) <= 0.02


@pytest.mark.slow
@pytest.mark.parametrize("eta", [0, 5])
def test_the_blade_converges(eta):
    values = np.array([blade(n, eta) for n in (1, 2, 4)])
    for column in values.T:
        assert C.order_and_tail(column)[0] >= 1.8


@pytest.mark.parametrize("waves", [2, 3])
def test_a_free_spinning_ring(waves):
    """Hoop tension, spin softening and Coriolis force together: the split alone comes from the Coriolis force."""
    ratio = 0.05
    mesh = R.ring_mesh(96, ratio)
    at = lambda x, y: int(np.argmin(np.linalg.norm(mesh.nodes - [x, y, 0], axis=1)))
    held = {(at(1, 0), 1): 0.0, (at(-1, 0), 1): 0.0, (at(0, 1), 0): 0.0, **{(at(*p), 2): 0.0 for p in ((1, 0), (-1, 0), (0, 1))}}
    solid = SpinningSolid(mesh, prescribed_displacement={}, prestress_displacement=held, allow_rigid_modes=True,
                          **STEEL, **R.AXIS, **R.NO_LOADS)
    speed = 0.5 * R.ring_omega(2, 0.0, ratio)[1]
    reference = R.ring_omega(waves, speed, ratio)
    ours = [R.omega_near(solid, speed, w) for w in reference]
    assert np.max(np.abs(np.imag(ours))) <= 1e-6 * reference[0]
    low, high = np.real(ours)
    assert max(abs(low / reference[0] - 1), abs(high / reference[1] - 1)) <= 0.02
    assert abs((high - low) / (4 * waves * speed / (waves ** 2 + 1)) - 1) <= 0.01


@pytest.mark.parametrize("quadratic", [False, True], ids=["P1", "P2"])
def test_identities_of_a_free_body(quadratic):
    """Exact on any mesh, so checks of the assembly and not of its accuracy: the virial of the centrifugal stress, the
    small turn about the spin axis that costs nothing, and a translation, which circles at the spin speed."""
    solid, a, centre = R.free_block(quadratic)
    offset, norm = solid.mesh.nodes - centre, np.linalg.norm
    volumes = (solid.mesh.linear_mesh if quadratic else solid.mesh).volumes()
    weights = RULE14[1] if quadratic else np.ones(1)
    virial, stress = solid.unit_load.T @ offset, np.einsum("t,q,tqij->ij", volumes, weights, solid.unit_stress)
    assert np.max(np.abs(stress - virial)) <= 1e-9 * np.max(np.abs(virial))

    turn = np.cross(a, offset).ravel()
    k, stiffening, softening = solid.stiffness @ turn, solid.stiffening @ turn, solid.softening @ turn
    assert norm(k + stiffening - softening) <= 1e-9 * norm(softening)
    assert norm(k - softening) >= 0.1 * norm(softening) and norm(k + stiffening) >= 0.1 * norm(softening)

    first = np.linalg.svd(a[None])[2][1]
    shift = np.tile(first - 1j * np.cross(a, first), (len(offset), 1)).ravel()     # still in the fixed frame
    speed = 0.7
    inertia = speed ** 2 * (solid.mass @ shift)
    rest = solid.stiffness @ shift + speed ** 2 * ((solid.stiffening - solid.softening) @ shift) - inertia
    coriolis = 1j * speed ** 2 * (solid.coriolis @ shift)
    assert norm(rest - coriolis) <= 1e-8 * norm(inertia) < norm(rest)


def block(quadratic, turn=np.eye(3), length=1.0, pressure=1.0, count=6):
    """A cantilever spinning about a skew axis; E / rho is fixed, so omega L does not depend on the units."""
    base = box_mesh(6.0, 1.2, 0.9, 6, 2, 2)
    mesh = Mesh3D(base.nodes @ turn.T * length, base.tets.copy())
    mesh = QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh
    clamp = {(int(i), c): 0.0 for i in np.flatnonzero(np.abs(mesh.nodes @ turn[:, 0]) < 1e-9 * length) for c in range(3)}
    return dict(mesh=mesh, youngs_modulus=2e11 * pressure, poisson_ratio=0.3, mass_density=7850.0 * pressure,
                prescribed_displacement=clamp, rotation_axis=turn @ [0.3, 0.8, 0.5],
                position=turn @ [-0.4, 0.2, 0.1] * length, mode_count=count)


@pytest.mark.parametrize("quadratic", [False, True], ids=["P1", "P2"])
def test_rest_reversal_orientation_and_units(quadratic):
    given, speed = block(quadratic), 300.0
    spinning = solve_rotating_modes_3d(angular_velocity=speed, **given)
    critical = critical_speeds_3d(**block(quadratic, count=2)).angular_velocity
    static = {k: v for k, v in given.items() if k not in ("rotation_axis", "position")}
    np.testing.assert_allclose(solve_rotating_modes_3d(angular_velocity=0.0, **given).frequency,
                               solve_prestressed_modes_3d(**static).frequency, rtol=1e-8)
    back = solve_rotating_modes_3d(angular_velocity=-speed, **given)
    np.testing.assert_allclose(back.frequency, spinning.frequency, rtol=1e-8)
    np.testing.assert_allclose(back.whirl, spinning.whirl, atol=1e-6)
    turned = solve_rotating_modes_3d(angular_velocity=speed, **block(quadratic, turn=R.TURN))
    np.testing.assert_allclose(turned.frequency, spinning.frequency, rtol=1e-8)
    for length in (1e-9, 1e-6, 1e-3, 1e3):
        for force in (1e-9, 1.0, 1e3):
            units = dict(length=length, pressure=force / length ** 2)
            ours = solve_rotating_modes_3d(angular_velocity=speed / length, **block(quadratic, **units))
            np.testing.assert_allclose(ours.frequency * length, spinning.frequency, rtol=1e-8)
            np.testing.assert_allclose(critical_speeds_3d(**block(quadratic, count=2, **units)).angular_velocity * length,
                                       critical, rtol=1e-8)


def test_static_loads_shift_the_critical_speed():
    """A shaft pulled at its ends: the beam's critical speed with the tension's P q^2 on both bending planes."""
    given = shaft(2)
    tension = 0.3 * R.E * C.B ** 4 / 12 * (np.pi / LENGTH) ** 2
    s = tension / C.B ** 2
    pulled = critical_speeds_3d(traction={"z0": (0, 0, -s), "z1": (0, 0, s)}, **given).angular_velocity[0]
    rise = (pulled / critical_speeds_3d(**given).angular_velocity[0]) ** 2 - 1
    assert abs(rise / 0.3 - 1) <= 0.05


def test_a_lost_mode_is_found_by_the_count(monkeypatch):
    original, calls = rotating_modes3d.eigs, []

    def blind(operator, k, **options):
        values, vectors = original(operator, k=k, **options)
        keep = np.argsort(-np.abs(values))[2:] if not calls else slice(None)      # the lowest pair is dropped once
        calls.append(k)
        return values[keep], vectors[:, keep]

    given = shaft(1)
    reference = solve_rotating_modes_3d(angular_velocity=SPEEDS[1], mode_count=3, **given).frequency
    monkeypatch.setattr(rotating_modes3d, "eigs", blind)
    found = solve_rotating_modes_3d(angular_velocity=SPEEDS[1], mode_count=3, **given).frequency
    np.testing.assert_allclose(found, reference, rtol=1e-8)
    assert len(calls) == 2


@pytest.mark.parametrize("fault", ["no stress", "no softening", "no coriolis", "coriolis reversed"])
def test_injected_faults_are_seen(monkeypatch, fault):
    """Reversing the Coriolis force leaves every frequency as it is and only swaps the whirl senses."""
    original = SpinningSolid.__init__

    def broken(self, *a, **k):
        original(self, *a, **k)
        name, factor = {"no stress": ("stiffening", 0), "no softening": ("softening", 0), "no coriolis": ("coriolis", 0),
                        "coriolis reversed": ("coriolis", -1)}[fault]
        setattr(self, name, factor * getattr(self, name))

    monkeypatch.setattr(SpinningSolid, "__init__", broken)
    if fault == "no stress":
        with pytest.raises((AssertionError, ValueError)):
            test_a_spinning_blade_stiffens_like_the_euler_bernoulli_blade(2)
    else:
        with pytest.raises((AssertionError, ValueError)):
            test_a_spinning_shaft_follows_the_gyroscopic_beam(SPEEDS[1])


def test_refusals():
    given = block(False)
    for change, message in (({"rotation_axis": (0, 0, 0)}, "rotation_axis"), ({"position": (0, 0)}, "three components"),
                            ({"angular_velocity": np.inf}, "angular_velocity"), ({"mode_count": 0}, "mode_count"),
                            ({"prescribed_displacement": {}}, "rigid-body"), ({"mode_count": 10 ** 6}, "mode_count")):
        with pytest.raises(ValueError, match=message):
            solve_rotating_modes_3d(**{"angular_velocity": 1.0, **given, **change})
    with pytest.raises(ValueError, match="one-dimensional"):
        campbell_diagram_3d(angular_velocity=1.0, **given)
    mesh = box_mesh(6.0, 1.0, 1.0, 2, 1, 1)
    clamp = {(int(i), c): 0.0 for i in mesh.boundary["x0"] for c in range(3)}
    with pytest.raises(ValueError, match="critical speed"):                  # most shapes only stiffen
        critical_speeds_3d(mesh, prescribed_displacement=clamp, mode_count=24, **STEEL, **R.AXIS)


def test_the_lowest_modes_of_the_full_spectrum_below_between_and_above_the_critical_speeds():
    """No mode is lost: a small bar with unequal bending stiffness against a dense solution of its first-order pencil."""
    given = shaft(1, C.B, 1.2 * C.B)
    names = ("mesh", "youngs_modulus", "poisson_ratio", "mass_density", "prescribed_displacement",
             "prestress_displacement", "rotation_axis", "position")
    solid = SpinningSolid(**{k: given[k] for k in names}, **R.NO_LOADS)
    assert solid.free.size > _pencil3d.DENSE                      # the iterative path is the one under test
    first, second = critical_speeds_3d(mode_count=2, **given).angular_velocity
    for speed in (0.5 * first, (first + second) / 2, 1.3 * first, 3 * first):
        k = (solid.stiffness + speed ** 2 * (solid.stiffening - solid.softening)).toarray()
        c, m = speed * solid.coriolis.toarray(), solid.mass.toarray()
        scale = 1 / np.sqrt(np.diag(solid.elastic.toarray()))
        k, c, m = (scale[:, None] * a * scale for a in (k, c, m * REST[0] ** 2))
        c = c * REST[0]
        zero, one = np.zeros_like(k), np.eye(len(k))
        inverse = np.linalg.eigvals(np.block([[-np.linalg.solve(k, c), -np.linalg.solve(k, m)], [one, zero]]))
        rate = REST[0] / inverse[np.abs(inverse) > 1e-13 * np.max(np.abs(inverse))]
        rate = rate[(rate.imag <= 0) & (rate.real >= -1e-6 * np.abs(rate))]       # one of each set +-rate, conjugates
        reference = 1j * rate[np.argsort(np.abs(rate))][:8]
        ours = solve_rotating_modes_3d(angular_velocity=speed, mode_count=8, **given)
        omega = 2 * np.pi * ours.frequency + 1j * ours.growth_rate
        assert np.max(np.abs(omega - reference) / np.abs(reference)) <= 1e-7, speed
        unstable = lambda w: int(np.sum(w.imag > 1e-6 * np.abs(w)))
        assert unstable(omega) == unstable(reference) == int(first < speed < second)


def test_a_blade_that_can_only_flap_has_no_critical_speed():
    """Its tension stiffens it at every speed: a named error, not an empty result."""
    mesh, clamp, _ = R.blade_mesh(20, 1)
    flap_only = {**clamp, **{(i, c): 0.0 for i in range(mesh.num_nodes) for c in (0, 1)}}
    with pytest.raises(ValueError, match="no critical speed|only 0 critical"):
        critical_speeds_3d(mesh, prescribed_displacement=flap_only, prestress_displacement=clamp, mode_count=1,
                           **STEEL, **R.AXIS)


def test_the_critical_speed_warning_does_not_advise_what_the_function_refuses():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(0.2, 0.02, 0.005, 6, 1, 1))        # a blade that bends far before 13,000 rad/s
    clamp = {(int(n), a): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] == 0) for a in range(3)}
    with pytest.warns(rotating_modes3d.LargeStaticDeformationWarning, match="sweep the speed with campbell_diagram_3d"):
        critical_speeds_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0,
                           prescribed_displacement=clamp, rotation_axis=(0, 0, 1), position=(0, 0, 0))


def test_the_static_state_is_counted_on_its_own_supports():
    """A bar spun about a point beyond its tip is pressed by the centrifugal force. As a cantilever it buckles at some
    speed; held at both ends for the vibration it does not. The count is that of the dense K + Omega^2 K_sigma."""
    given = shaft(1)
    nodes = given["mesh"].nodes
    along = int(np.argmax(np.ptp(nodes, axis=0)))
    low, high = nodes[:, along].min(), nodes[:, along].max()
    ends = {name: {(int(n), c): 0.0 for n in np.flatnonzero(np.isclose(nodes[:, along], at)) for c in range(3)}
            for name, at in (("low", low), ("high", high))}
    axis, point = np.zeros(3), np.zeros(3)
    axis[(along + 1) % 3], point[along] = 1.0, low + 2 * (high - low)
    given = {**given, "rotation_axis": axis, "position": point, "prescribed_displacement": {**ends["low"], **ends["high"]}}
    del given["prestress_displacement"]
    speeds = np.array([0.0, 2e3, 4e3, 8e3, 1.6e4])
    solid = SpinningSolid(**given, prestress_displacement=ends["low"], traction=None, body_force_density=None,
                          temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)
    loose = np.setdiff1d(np.arange(nodes.size), [3 * n + c for n, c in ends["low"]])
    k, g = (m[loose][:, loose].toarray() for m in (solid.static_loaded, solid.static_stiffening))
    dense = [int(np.sum(np.linalg.eigvalsh(k + w ** 2 * g) < 0)) for w in speeds]
    diagram = campbell_diagram_3d(angular_velocity=speeds, prestress_displacement=ends["low"], **given)
    assert diagram.unstable_static_modes.tolist() == dense and dense[0] == 0 < dense[-1], dense
    one = solve_rotating_modes_3d(angular_velocity=speeds[-1], prestress_displacement=ends["low"], **given)
    assert one.unstable_static_modes == dense[-1]
    assert not np.any(campbell_diagram_3d(angular_velocity=speeds[-1:], **given).unstable_static_modes)
