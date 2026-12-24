# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies of a wheel under centrifugal, thermal and other cyclic preload, from one sector
(docs/packages/galerkin/cyclic_symmetry3d.md#vibration-under-a-preload). Gates C1 to C9, registered on 2026-12-24 before the code."""
import gc
import warnings
import weakref

import cyclic_cases as C
import numpy as np
import pytest
from scipy import integrate, linalg
from scipy.spatial.transform import Rotation

from galerkin import _cyclic3d, _pencil3d, cyclic_symmetry3d
from galerkin.cyclic_symmetry3d import (CoriolisWarning, NearBucklingWarning, WheelLoad3D, solve_cyclic_elasticity_3d,
                                        solve_cyclic_modes_3d)
from galerkin.mesh3d import Mesh3D
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import SpinningSolid, solve_rotating_modes_3d

NU = 0.3
UNIT = dict(youngs_modulus=1.0, poisson_ratio=NU, mass_density=1.0)
AXIS = dict(rotation_axis=(0, 0, 1), position=(0, 0, 0))
HOT = dict(stress_free_temperature=300.0, linear_expansion_coefficient=1e-5)


def quiet(solve, *args, **data):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", CoriolisWarning)
        warnings.simplefilter("ignore", NearBucklingWarning)
        return solve(*args, **data)


def lifted(wheel, quadratic):
    return (QuadraticMesh3D(wheel.sector), QuadraticMesh3D(wheel.whole)) if quadratic else (wheel.sector, wheel.whole)


def ring_held(mesh, radius, components=(0, 1, 2)):
    """All nodes on the cylinder of ``radius``, with the middles of its edges."""
    linear = getattr(mesh, "linear_mesh", mesh)
    on = np.abs(np.hypot(linear.nodes[:, 0], linear.nodes[:, 1]) - radius) < 1e-9
    nodes = np.flatnonzero(on)
    if linear is not mesh:
        nodes = np.concatenate([nodes, linear.num_nodes + np.flatnonzero(on[mesh.edges].all(axis=1))])
    return {(int(n), c): 0.0 for n in nodes for c in components}


def small_wheel(count, axis):
    return C.Wheel(count, [0.0, 0.6, 1.0] if axis else [0.4, 0.7, 1.0], 2 if count < 5 else 1, [0.0, 0.3]), 0.6 if axis else 0.4


def every_frequency(wheel, sector, held, **load):
    """All eigenfrequencies of the wheel, from all indices with their copies."""
    out = []
    for n in range(wheel.count // 2 + 1):
        marked = np.zeros((sector.num_nodes, 3), dtype=bool)
        marked[tuple(np.array(list(held)).T)] = True
        geometry = [wheel.geometry[name] for name in ("cut_faces", "sector_count", "rotation_axis", "position")]
        size = _cyclic3d.Sector(sector, *geometry).reduction(n, marked).basis.shape[1]
        found = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, prescribed_displacement=held, harmonic_indices=[n], mode_count=size, **load)
        out.append(np.repeat(found.frequency[0], found.multiplicity[0]))
    return np.sort(np.concatenate(out))


@pytest.mark.parametrize("quadratic", [False, True], ids=["linear", "quadratic"])
@pytest.mark.parametrize("count, axis", [(2, False), (3, False), (5, False), (6, False), (3, True), (6, True)])
def test_c1_the_complete_spectrum_of_a_spinning_wheel(count, axis, quadratic):
    wheel, radius = small_wheel(count, axis)
    sector, whole = lifted(wheel, quadratic)
    held = ring_held(whole, radius)
    solid = SpinningSolid(whole, **UNIT, **AXIS, prescribed_displacement=held, prestress_displacement=None, traction=None, body_force_density=None,
                          temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)
    rest = linalg.eigh(solid.elastic.toarray(), solid.mass.toarray(), eigvals_only=True)

    def spectrum(speed):
        return linalg.eigh((solid.elastic + speed ** 2 * (solid.stiffening - solid.softening)).toarray(), solid.mass.toarray(), eigvals_only=True)
    # 0.3 of the lowest frequency, and a speed that changes its square by more than 30 %
    fast = next(speed for speed in np.sqrt(rest[0]) * np.arange(1.0, 6.0, 0.25) if abs(spectrum(speed)[0] / rest[0] - 1) > 0.3)
    for speed in (0.3 * np.sqrt(rest[0]), fast):
        exact = spectrum(speed)
        if exact[0] <= 0:
            with pytest.raises(ValueError, match="above a critical speed of harmonic index"):
                every_frequency(wheel, sector, ring_held(sector, radius), angular_velocity=speed)
            continue
        found = (2 * np.pi * every_frequency(wheel, sector, ring_held(sector, radius), angular_velocity=speed)) ** 2
        assert len(found) == len(exact)
        error = np.max(np.abs(found - exact) / exact)
        print("C1", count, axis, quadratic, "change of the lowest", exact[0] / rest[0] - 1, "error", error)
        assert error <= 1e-10


def warm(mesh, count):
    """A temperature that repeats in every sector and varies in all directions."""
    r, angle = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]), np.arctan2(mesh.nodes[:, 1], mesh.nodes[:, 0])
    return 300.0 + 400.0 * r ** 2 + 300.0 * r ** count * np.cos(count * angle) + 200.0 * mesh.nodes[:, 2]


def turned(wheel, tag, vector):
    """The dead traction ``vector`` of the sector, turned with every copy, on the whole wheel."""
    return {f"{tag}{s}": tuple(wheel.turn(s) @ vector) for s in range(wheel.count)}


@pytest.mark.parametrize("quadratic", [False, True], ids=["linear", "quadratic"])
@pytest.mark.parametrize("count", [3, 6])
def test_c2_temperature_and_traction(count, quadratic):
    wheel, radius = small_wheel(count, False)
    sector, whole = lifted(wheel, quadratic)
    pull = np.array([2e-3, 1e-3, -1e-3])
    for sector_load, whole_load in (
            (dict(temperature=warm(sector, count), **HOT), dict(temperature=warm(whole, count), **HOT)),
            (dict(traction={"rim": tuple(pull)}, body_force_density=(0.0, 0.0, 1e-3)), dict(traction=turned(wheel, "rim", pull), body_force_density=(0.0, 0.0, 1e-3)))):
        exact = solve_prestressed_modes_3d(whole, **UNIT, prescribed_displacement=ring_held(whole, radius), mode_count=8, **whole_load).frequency
        found = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, prescribed_displacement=ring_held(sector, radius), mode_count=8, **sector_load)
        got = np.sort(np.repeat(found.frequency, found.multiplicity, axis=0).ravel())[:8]
        rest = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, prescribed_displacement=ring_held(sector, radius), mode_count=1)
        print("C2", count, quadratic, np.max(np.abs(got / exact - 1)), "effect", found.frequency[0, 0] / rest.frequency[0, 0] - 1)
        assert np.max(np.abs(got / exact - 1)) <= 1e-8
        assert found.coriolis_shift is None and found.displacement.shape == (sector.num_nodes, 3)


def test_c3_the_static_state():
    wheel, radius = small_wheel(5, False)
    sector = QuadraticMesh3D(wheel.sector)
    data = dict(prescribed_displacement=ring_held(sector, radius), angular_velocity=0.05, traction={"rim": (1e-3, 0.0, 2e-3)})
    static = solve_cyclic_elasticity_3d(sector, **wheel.geometry, **UNIT, **data)
    found = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, **data)
    assert np.max(np.abs(found.displacement - static.displacement[0])) <= 1e-10 * np.max(np.abs(static.displacement))


# ---- C4: the Coriolis force -------------------------------------------------------------------------------------------

def test_c4_the_shift_is_the_first_order_of_the_whole_solution():
    wheel, radius = small_wheel(5, False)
    sector, whole = QuadraticMesh3D(wheel.sector), QuadraticMesh3D(wheel.whole)
    hold = ring_held(sector, radius)
    first = solve_cyclic_modes_3d(sector, **wheel.geometry, **UNIT, prescribed_displacement=hold, harmonic_indices=[0, 1, 2], mode_count=3)
    base = 2 * np.pi * first.frequency.min()
    errors, seen = [], []
    for part in (0.01, 0.03, 0.1):
        found = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, prescribed_displacement=hold, mode_count=3, angular_velocity=part * base)
        full = solve_rotating_modes_3d(whole, **UNIT, **AXIS, prescribed_displacement=ring_held(whole, radius), angular_velocity=part * base, mode_count=18).frequency
        signs = [found.frequency + found.coriolis_shift[..., wave] for wave in (0, 1)]
        for value, size in zip(np.concatenate(signs), np.concatenate([found.relative_coriolis_size] * 2)):
            for f, c in zip(value, size):
                if f < 0.97 * full.max():
                    apart = np.min(np.abs(full - f)) / f
                    seen.append((part, apart, c))
                    assert apart <= 3 * c + 1e-4
        shift = found.coriolis_shift[..., 0]
        moving = np.unravel_index(np.argmax(np.abs(shift)), shift.shape)
        assert abs(shift[moving]) > 0.2 * part * base / 2 / np.pi and moving[0] in (1, 2)
        errors.append(max(np.min(np.abs(full - s[moving])) / s[moving] for s in signs))
    orders = np.diff(np.log(errors)) / np.diff(np.log([0.01, 0.03, 0.1]))
    print("C4 errors", errors, "orders", orders, "largest gap over size", max(a / c for _, a, c in seen if c > 1e-6))
    assert np.all(orders >= 1.9)
    still = np.argmax(found.relative_coriolis_size[0])      # index 0: no first order, but a second
    assert found.relative_coriolis_size[0, still] > 0.01 and abs(found.coriolis_shift[0, still, 0]) < 1e-9 * found.frequency[0, still]
    with pytest.warns(CoriolisWarning, match="harmonic index 0"):
        solve_cyclic_modes_3d(sector, **wheel.geometry, **UNIT, prescribed_displacement=hold, harmonic_indices=[0], mode_count=3, angular_velocity=0.1 * base)


@pytest.mark.parametrize("count", [3, 4])
def test_c4_pairs_of_one_index_split(count):
    """Waves of order N round a plain disc lie in index 0 as a pair of real modes, each without a first order of its own."""
    wheel = C.Wheel(count, [0.5, 0.75, 1.0], 12 // count, [0.0, 0.3])
    sector, whole = QuadraticMesh3D(wheel.sector), QuadraticMesh3D(wheel.whole)
    hold, speed = ring_held(sector, 0.5), 0.005
    found = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, prescribed_displacement=hold, harmonic_indices=[0], mode_count=12, angular_velocity=speed)
    pairs = [i for i in range(11) if np.isclose(found.frequency[0, i], found.frequency[0, i + 1], rtol=1e-3) and abs(found.coriolis_shift[0, i, 0]) > 1e-6]
    assert pairs
    full = solve_rotating_modes_3d(whole, **UNIT, **AXIS, prescribed_displacement=ring_held(whole, 0.5), angular_velocity=speed, mode_count=60).frequency
    for i in pairs:
        if found.frequency[0, i + 1] < 0.97 * full.max():
            assert found.coriolis_shift[0, i, 0] == pytest.approx(-found.coriolis_shift[0, i + 1, 0], rel=1e-2)
            for k in (i, i + 1):
                shift = found.coriolis_shift[0, k, 0]
                value = found.frequency[0, k] + shift
                print("C4 pair", count, found.frequency[0, k], shift, np.min(np.abs(full - value)))
                assert np.min(np.abs(full - value)) <= 0.05 * abs(shift)


def lobed(size):
    """A disc of three sectors whose radius has six waves that grow towards the rim: it splits the pairs of index 0 a little."""
    move = lambda r, angle, z: (r * (1 + size * (r - 0.5) / 0.5 * np.cos(6 * angle)), angle, z)                  # noqa: E731
    return C.Wheel(3, [0.5, 0.75, 1.0], 4, [0.0, 0.3], move=move)


@pytest.mark.parametrize("speed", [0.02, 0.05])
def test_c4c_a_pair_cut_by_the_number_of_modes(speed):
    wheel = lobed(0.0)
    sector = QuadraticMesh3D(wheel.sector)
    data = dict(**wheel.geometry, **UNIT, prescribed_displacement=ring_held(sector, 0.5), harmonic_indices=[0], angular_velocity=speed)
    whole = quiet(solve_cyclic_modes_3d, sector, **data, mode_count=6)
    assert np.isclose(whole.frequency[0, 4], whole.frequency[0, 5], rtol=1e-9) and whole.coriolis_shift[0, 5, 0] > 0.2 * speed / 2 / np.pi
    for count in range(1, 6):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            found = solve_cyclic_modes_3d(sector, **data, mode_count=count)
        assert np.max(np.abs(found.coriolis_shift - whole.coriolis_shift[:, :count])[0] / found.frequency[0, :, None]) <= 1e-9
        large = max(np.max(np.abs(found.coriolis_shift[0]) / found.frequency[0, :, None]), found.relative_coriolis_size.max()) > 0.01
        assert any(issubclass(w.category, CoriolisWarning) for w in caught) == large


@pytest.mark.parametrize("size", [0.0, 0.002, 0.01, 0.02])
def test_c4d_a_pair_that_the_shape_splits_a_little(size):
    wheel = lobed(size)
    sector, whole = QuadraticMesh3D(wheel.sector), QuadraticMesh3D(wheel.whole)
    found = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, prescribed_displacement=ring_held(sector, 0.5), mode_count=6, angular_velocity=0.02)
    full = solve_rotating_modes_3d(whole, **UNIT, **AXIS, prescribed_displacement=ring_held(whole, 0.5), angular_velocity=0.02, mode_count=30).frequency
    waves = found.frequency[..., None] + found.coriolis_shift
    judged = (np.abs(found.coriolis_shift) > 1e-3 * found.frequency[..., None]) & (waves < 0.97 * full.max())
    gaps = np.min(np.abs(full - waves[judged][:, None]), axis=1) / waves[judged]
    print("C4d", size, "waves", judged.sum(axis=(1, 2)), "split", found.frequency[0, 5] / found.frequency[0, 4] - 1, "largest gap", gaps.max())
    assert judged[0].any() and judged[1].any() and gaps.max() <= 5e-4


def test_a_shift_that_cannot_be_determined_is_not_zero(monkeypatch):
    """Without the further modes a returned one may have a neighbour that nobody has seen."""
    wheel = lobed(0.0)
    sector = QuadraticMesh3D(wheel.sector)
    data = dict(**wheel.geometry, **UNIT, prescribed_displacement=ring_held(sector, 0.5), harmonic_indices=[0], mode_count=5, angular_velocity=0.05)
    monkeypatch.setattr(cyclic_symmetry3d, "NEIGHBOURS", 0)
    with pytest.warns(CoriolisWarning, match="not determined for . mode.*too many modes lie close together"):
        found = solve_cyclic_modes_3d(sector, **data)
    assert np.isnan(found.coriolis_shift[0, 4]).all()


# ---- C5, C6: closed forms ---------------------------------------------------------------------------------------------

def plate(radii, thickness, count):
    """Narrow sectors: wide flat elements would be too stiff."""
    return C.Wheel(count, radii, 1, [0.0, thickness])


def membrane(n, s):
    """Lamb and Southwell: omega^2 / Omega^2 of a spinning membrane with n nodal diameters and s circles."""
    return ((n + 2 * s) * (n + 2 * s + 2) * (3 + NU) - n * n * (1 + 3 * NU)) / 8


def test_the_membrane_form_is_the_energy_of_its_shape():
    for n in (1, 2, 3):
        tension = lambda r: ((3 + NU) * (1 - r * r) + (3 + NU) - (1 + 3 * NU) * r * r) / 8                       # noqa: E731
        energy = integrate.quad(lambda r: tension(r) * n * n * r ** (2 * n - 1), 0, 1)[0]
        assert energy * (2 * n + 2) == pytest.approx(membrane(n, 0), rel=1e-12)
    assert membrane(1, 0) == pytest.approx(1)


def test_c5_a_thin_disc_that_spins():
    hub = 0.05
    wheel = plate(np.r_[hub, np.linspace(0.1, 1.0, 13)], 0.004, 48)
    sector = QuadraticMesh3D(wheel.sector)
    data = dict(prescribed_displacement=ring_held(sector, hub), harmonic_indices=[2, 3], mode_count=2)
    rest = (2 * np.pi * solve_cyclic_modes_3d(sector, **wheel.geometry, **UNIT, **data).frequency) ** 2
    print("C5 at rest", np.sqrt(rest))
    for times in (1.0, 3.0, 8.0):
        for row, n in enumerate((2, 3)):
            speed = times * np.sqrt(rest[row, 0])
            found = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, **{**data, "harmonic_indices": [n]}, angular_velocity=speed)
            ratio = ((2 * np.pi * found.frequency[0]) ** 2 - rest[row]) / speed ** 2
            print("C5", n, times, "ratio over the membrane", ratio / [membrane(n, 0), membrane(n, 1)])
            assert ratio[0] >= 0.98 * membrane(n, 0)
            if times == 8.0:
                assert ratio == pytest.approx([membrane(n, 0), membrane(n, 1)], rel=0.05)
            assert found.relative_coriolis_size.max() < 0.01      # along the axis


def test_c6_a_disc_heated_to_its_buckling():
    thickness, expansion = 0.02, 1e-5
    wheel = plate(np.linspace(0.0, 1.0, 13), thickness, 60)
    sector = QuadraticMesh3D(wheel.sector)
    exact = 14.682 * thickness ** 2 / (12 * (1 - NU ** 2)) * (1 - NU) / expansion
    data = dict(**wheel.geometry, **UNIT, prescribed_displacement=ring_held(sector, 1.0), stress_free_temperature=0.0, linear_expansion_coefficient=expansion)

    def squares(part, **more):
        return solve_cyclic_modes_3d(sector, **data, temperature=np.full(sector.num_nodes, part * exact), **{**dict(harmonic_indices=[0]), **more}).frequency[0, 0] ** 2
    with warnings.catch_warnings():
        warnings.simplefilter("error", NearBucklingWarning)
        half = squares(0.5)
    with pytest.warns(NearBucklingWarning, match="harmonic index 0"):
        near = squares(0.92)
    critical = 0.5 + 0.42 * half / (half - near)
    print("C6 critical over closed form", critical)
    assert critical == pytest.approx(1, rel=0.03)
    for asked in ([0], [2], None):
        with pytest.raises(ValueError, match="have buckled the wheel: .* in harmonic index 0"):
            squares(1.1 * critical, harmonic_indices=asked)


# ---- C7, C8 -----------------------------------------------------------------------------------------------------------

def test_c7_refusals():
    wheel, radius = small_wheel(6, False)
    sector = wheel.sector
    held = ring_held(sector, radius)

    def solve(**data):
        return quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **{**UNIT, **data})
    for text, data in {
        "couples the harmonic indices": dict(traction={"rim": WheelLoad3D(body_force_density=(0, 0, 1))}),
        "free to move across its axis or to tilt": dict(prescribed_displacement=None, angular_velocity=0.01),
        "takes zeros only": dict(prestress_displacement={(0, 0): 1e-3}, angular_velocity=0.01),
        "needs a preload": dict(prestress_displacement=held),
        "angular_velocity": dict(angular_velocity=np.inf),
        "carries no load": dict(traction={"low": (0, 0, 1e-3)}),
        "need a temperature": dict(stress_free_temperature=300.0),
        "needs stress_free_temperature": dict(temperature=np.full(sector.num_nodes, 300.0)),
        "one value .K. per node": dict(temperature=np.ones(3), **HOT),
        "must repeat in every sector": dict(temperature=300 + sector.nodes[:, 0], **HOT),
    }.items():
        with pytest.raises(ValueError, match=text):
            solve(**{**dict(prescribed_displacement=held), **data})
    with pytest.raises(ValueError, match="move the wheel as a whole"):
        solve(traction={"rim": (0.0, 0.0, 1e-3)})
    # A free wheel that is heated keeps its rigid motions; one that hangs on the axis may still turn about it while it spins.
    free = solve(temperature=warm(sector, 6), **HOT, mode_count=3)
    assert free.rigid_mode_count.tolist() == [2, 2, 0, 0] and np.all(free.frequency[:, 2:] > 0)
    upright = {(n, c): 0.0 for (n, c) in held if c == 2}
    ring = solve(prescribed_displacement=upright, temperature=warm(sector, 6), **HOT, mode_count=3)
    assert ring.rigid_mode_count[0] == 1 and np.all(ring.frequency[0, 1:] > 0)


def test_c7_above_a_critical_speed():
    """A tube held at one end has a critical speed near its bending frequency; its other indices still have an answer above it."""
    wheel = C.Wheel(6, [0.1, 0.15], 1, np.linspace(0.0, 1.5, 7))
    sector, whole = QuadraticMesh3D(wheel.sector), QuadraticMesh3D(wheel.whole)
    held, whole_held = ({(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 2] < 1e-9) for c in range(3)} for mesh in (sector, whole))
    data = dict(**wheel.geometry, **UNIT, prescribed_displacement=held)
    bending = 2 * np.pi * solve_cyclic_modes_3d(sector, **data, harmonic_indices=[1]).frequency[0, 0]
    assert quiet(solve_cyclic_modes_3d, sector, **data, harmonic_indices=[1], angular_velocity=0.8 * bending).frequency[0, 0] > 0
    with pytest.raises(ValueError, match="above a critical speed of harmonic index 1: .*solve_rotating_modes_3d"):
        quiet(solve_cyclic_modes_3d, sector, **data, angular_velocity=1.1 * bending)
    assert quiet(solve_cyclic_modes_3d, sector, **data, harmonic_indices=[0, 2], angular_velocity=1.1 * bending).frequency.min() > 0
    full = solve_rotating_modes_3d(whole, **UNIT, **AXIS, prescribed_displacement=whole_held, angular_velocity=1.1 * bending, mode_count=2)
    assert np.all(np.abs(full.growth_rate) < 1e-6 * bending)      # stable there, as the refusal says


def test_c8_position_axis_sign_unit_and_no_preload():
    wheel, radius = small_wheel(6, False)
    sector = QuadraticMesh3D(wheel.sector)
    held, temperature = ring_held(sector, radius), warm(sector, 6)
    load = dict(prescribed_displacement=held, mode_count=3, angular_velocity=0.1, temperature=temperature, **HOT)
    base = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, **load)
    back = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, **{**load, "angular_velocity": -0.1})
    np.testing.assert_allclose(back.frequency, base.frequency, rtol=1e-12)
    np.testing.assert_allclose(back.coriolis_shift, base.coriolis_shift[..., ::-1], rtol=1e-6, atol=1e-12)      # C4e
    turn = Rotation.from_rotvec([0.4, -0.7, 0.3]).as_matrix()
    linear = wheel.sector
    moved = QuadraticMesh3D(Mesh3D(linear.nodes @ turn.T + [1.0, 2.0, -0.5], linear.tets, tagged_faces=linear.tagged_faces))
    other = quiet(solve_cyclic_modes_3d, moved, cut_faces=("low", "high"), sector_count=6, rotation_axis=turn[:, 2], position=(1.0, 2.0, -0.5), **UNIT, **load)
    np.testing.assert_allclose(other.frequency, base.frequency, rtol=1e-9)
    np.testing.assert_allclose(other.coriolis_shift, base.coriolis_shift, rtol=1e-6, atol=1e-10)
    tiny = QuadraticMesh3D(Mesh3D(linear.nodes * 1e-3, linear.tets, tagged_faces=linear.tagged_faces))
    scaled = quiet(solve_cyclic_modes_3d, tiny, **wheel.geometry, **UNIT, **{**load, "angular_velocity": 100.0})
    np.testing.assert_allclose(scaled.frequency, 1e3 * base.frequency, rtol=1e-9)
    plain = solve_cyclic_modes_3d(sector, **wheel.geometry, **UNIT, prescribed_displacement=held, mode_count=3)
    zero = solve_cyclic_modes_3d(sector, **wheel.geometry, **UNIT, prescribed_displacement=held, mode_count=3, angular_velocity=0.0)
    assert plain.mass_normalized_displacement.tobytes() == zero.mass_normalized_displacement.tobytes() and plain.displacement is None


def test_static_supports_of_their_own():
    """A disc free on its rim while it is heated has no stress; clamped then, it vibrates as if it had not been heated."""
    wheel, radius = small_wheel(6, False)
    sector = QuadraticMesh3D(wheel.sector)
    held = ring_held(sector, 1.0)
    hot = dict(temperature=np.full(sector.num_nodes, 900.0), **HOT)
    rest = solve_cyclic_modes_3d(sector, **wheel.geometry, **UNIT, prescribed_displacement=held).frequency
    loose = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, prescribed_displacement=held, prestress_displacement={}, **hot).frequency
    fixed = quiet(solve_cyclic_modes_3d, sector, **wheel.geometry, **UNIT, prescribed_displacement=held, **hot).frequency
    np.testing.assert_allclose(loose, rest, rtol=1e-9)
    assert np.all(fixed[:, 0] < rest[:, 0] * (1 - 1e-4))


@pytest.mark.parametrize("held", [(), (2,)], ids=["free", "roller"])
@pytest.mark.parametrize("quadratic", [False, True])
def test_an_even_temperature_does_nothing_to_a_wheel_that_may_expand(held, quadratic):
    """Its stress is a remainder of rounding, which was once taken for a load on the rigid motions, and the wheel for buckled."""
    wheel = C.Wheel(6, [0.3, 0.65, 1.0], 3, [0.0, 0.2], cells=lambda i, j: i < 1 or j == 1)
    mesh = QuadraticMesh3D(wheel.sector) if quadratic else wheel.sector
    fixed = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 2] == 0) for c in held}
    data = dict(**wheel.geometry, **UNIT, prescribed_displacement=fixed, mode_count=8 if held == () else 5)
    cold = quiet(solve_cyclic_modes_3d, mesh, **data)
    for rise in (1e-3, 500.0):
        hot = quiet(solve_cyclic_modes_3d, mesh, **data, temperature=np.full(mesh.num_nodes, 300.0 + rise), **HOT)
        assert np.array_equal(hot.rigid_mode_count, cold.rigid_mode_count) and cold.rigid_mode_count[0] == (2 if held == () else 1)
        np.testing.assert_allclose(hot.frequency, cold.frequency, rtol=1e-8)


def test_no_factor_outlives_the_search_for_complex_modes(monkeypatch):
    """SciPy's complex search leaves reference cycles, which once kept the factor of every index until the collector ran: 12.7 GB with 14,151 nodes."""
    kept, factorize = [], _pencil3d.factorize

    def watched(matrix):
        solve, negative = factorize(matrix)
        kept.append(weakref.ref(solve))
        return solve, negative
    monkeypatch.setattr(_pencil3d, "factorize", watched)
    wheel = C.Wheel(5, np.linspace(0.4, 1, 6), 6, [0, 0.1, 0.2, 0.3])
    gc.collect()
    gc.disable()
    try:
        solve_cyclic_modes_3d(wheel.sector, **wheel.geometry, **UNIT, harmonic_indices=[1, 2], mode_count=3)
        alive = sum(ref() is not None for ref in kept)
    finally:
        gc.enable()
    assert len(kept) >= 4 and alive == 0
