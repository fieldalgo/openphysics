# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustics3d_boundary: radiation and scattering by closed surfaces against closed forms.

The registered judgement runs to 2,562 nodes (studies/acoustics3d_boundary_judgement.py, values in
docs/packages/galerkin/acoustics3d_boundary.md). Here the same quantities run on 162 and 642 nodes, where the second
order gives four times the registered bounds, and one registered cell (rigid sphere, ka = 3) runs to 2,562 nodes.
"""
from pathlib import Path
import re
import tracemalloc
import warnings

import numpy as np
import pytest

import acoustics3d_boundary_cases as cases
from galerkin import _boundary_elements3d as elements
from galerkin import acoustics3d_boundary as module
from galerkin.acoustics3d_boundary import AcousticExterior3DResult, ClosedSurface3D, PlaneWave
from galerkin.acoustics3d_boundary import solve_acoustic_exterior_3d

WAVE = PlaneWave(direction=(0.0, 0.0, 1.0), acoustic_pressure=1.0)
FLUID = {"mass_density": cases.RHO, "speed_of_sound": cases.C}


@pytest.fixture(autouse=True)
def _worker_threads(monkeypatch):
    """All CPUs: the results are the same bit for bit (test_rotation_translation_and_threads), the wait is shorter."""
    monkeypatch.setenv("OPENPHYSICS_GALERKIN_THREADS", "auto")


def _solve(surface, k, **loads):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)                  # coarse meshes on purpose
        return solve_acoustic_exterior_3d(surface, frequency=cases.frequency(k), **FLUID, **loads)


def _outward(q, k):
    """outward_normal_velocity (positive leaves the fluid) of dp/dn = q along the normal into the fluid."""
    return q / (-1j * k * cases.C * cases.RHO)


# -- quadrature -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("kind", ["same", "edge", "vertex"])
def test_singular_rules_cover_the_pair_exactly(kind):
    x, y, weights = elements.singular_rule(kind, 5)

    def mean(a, b, c):
        f = [1, 1, 2, 6, 24, 120, 720]
        return 2.0 * f[a] * f[b] * f[c] / f[a + b + c + 2]
    for m in ((0, 0, 0), (1, 0, 0), (0, 2, 0), (1, 1, 1), (0, 1, 2)):
        for n in ((0, 0, 0), (0, 0, 1), (0, 1, 1), (2, 0, 0)):
            value = np.sum(weights * np.prod(x ** m, axis=1) * np.prod(y ** n, axis=1))
            assert value == pytest.approx(mean(*m) * mean(*n), rel=1e-13, abs=0)


# -- closed forms of the sphere (K1, K2, K3, K6, K7) ------------------------------------------------------------------

BOUNDS = {1.0: 2e-3, 3.0: 5e-3, 8.0: 4e-2}                             # registered at 2,562 nodes


@pytest.mark.parametrize("k", [1.0, 3.0, 8.0])
def test_sphere_radiation_and_scattering(k):
    angle = np.linspace(0.0, np.pi, 37)
    directions = np.stack([np.sin(angle), 0 * angle, np.cos(angle)], axis=1)
    history = []
    for m in (4, 8):
        mesh = cases.sphere_mesh(m)
        surface = ClosedSurface3D(*mesh)
        cosine = surface.nodes[:, 2]
        tilt = cases.normals(*mesh)[:, 2].astype(complex)
        q = np.stack([np.ones(len(tilt)), tilt, 0 * tilt], axis=1)
        p = module._solve_loads(surface, k, q, [None, None, WAVE])
        exact = [cases.pulsating(k), cases.oscillating(k, cosine), cases.rigid_surface(k, cosine)]
        errors = [cases.relative_error(*mesh, p[:, i], exact[i]) for i in range(3)]
        rigid = AcousticExterior3DResult(surface, cases.frequency(k), cases.RHO, cases.C, WAVE, p[:, 2],
                                         0 * tilt, 0.0, 0 * tilt)
        reference = cases.rigid_far(k, np.cos(angle))
        errors.append(np.linalg.norm(rigid.far_field_amplitude(directions) - reference) / np.linalg.norm(reference))
        reference = cases.rigid_field(k, 1.5, np.cos(angle))
        errors.append(np.linalg.norm(rigid.acoustic_pressure_at(1.5 * directions) - reference)
                      / np.linalg.norm(reference))
        history.append(errors)
    coarse, fine = np.array(history)
    print(f"ka={k:g} pulsating, oscillating, rigid, far field, r=1.5:", fine, "orders", np.log2(coarse / fine))
    assert np.all(np.log2(coarse / fine) >= 1.8)
    assert np.all(fine[:3] <= 4.0 * BOUNDS[k])
    if k == 3.0:
        assert np.all(fine[3:] <= 4e-2)


@pytest.mark.slow
def test_k3_registered_ladder_ka3():
    errors = []
    for m in (4, 8, 16):
        mesh = cases.sphere_mesh(m)
        surface = ClosedSurface3D(*mesh)
        result = _solve(surface, 3.0, incident=WAVE)
        errors.append(cases.relative_error(*mesh, result.acoustic_pressure,
                                           cases.rigid_surface(3.0, surface.nodes[:, 2])))
    print("rigid sphere ka=3:", errors)
    assert np.log2(errors[1] / errors[2]) >= 1.8
    assert errors[2] <= BOUNDS[3.0]


def test_power_and_energy_balance():
    k = 3.0
    mesh = cases.sphere_mesh(6)
    surface = ClosedSurface3D(*mesh)
    moving = _solve(surface, k, outward_normal_velocity=-1e-3 * cases.normals(*mesh)[:, 2])     # translation +z
    rigid = _solve(surface, k, incident=WAVE)
    z, w = np.polynomial.legendre.leggauss(24)
    phi = 2 * np.pi * np.arange(48) / 48
    s = np.sqrt(1 - z ** 2)
    sphere = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.repeat(z[:, None], 48, 1)], axis=2)
    weight = np.repeat(w, 48) * 2 * np.pi / 48
    far = np.sum(weight * np.abs(moving.far_field_amplitude(sphere.reshape(-1, 3))) ** 2) / (2 * cases.RHO * cases.C)
    exact = 1e-6 * cases.oscillating_power(k)
    scattered = np.sum(weight * np.abs(rigid.far_field_amplitude(sphere.reshape(-1, 3))) ** 2)
    extinction = 4 * np.pi / k * rigid.far_field_amplitude([[0.0, 0.0, 1.0]])[0].imag
    print("power surface, far against exact:", moving.radiated_power / exact - 1, far / exact - 1,
          "optical theorem:", extinction / scattered - 1)
    surface_work = module.surface_power(surface, moving.acoustic_pressure, moving.outward_normal_velocity)
    assert moving.radiated_power == pytest.approx(exact, rel=4e-2, abs=0)
    assert moving.radiated_power == pytest.approx(surface_work, rel=1e-3, abs=0)            # both definitions
    assert far == pytest.approx(exact, rel=4e-2, abs=0)
    assert extinction == pytest.approx(scattered, rel=4e-2, abs=0)
    assert rigid.radiated_power == 0.0


# -- fictitious frequencies (K4) --------------------------------------------------------------------------------------

#: the interior resonances of these meshes themselves, off the smooth body's (pi, 4.493409, pi sqrt 3): the wavenumbers
#: where the uncoupled matrix is nearest to singular, from the study's search
RESONANCES = [("sphere", 4, 3.177803958165952), ("sphere", 6, 4.516467616107638), ("cube", 4, 5.438814054940885)]


@pytest.mark.parametrize("body, m, k", RESONANCES)
def test_no_failure_at_the_meshs_interior_resonances(body, m, k):
    source = np.array([0.1, 0.05, -0.08])
    mesh = cases.sphere_mesh(m) if body == "sphere" else cases.cube_mesh(m)
    surface = ClosedSurface3D(*mesh)
    geometry = surface.geometry

    def run(k, coupled=True):
        alpha = elements.coupling(k, geometry.equivalent_radius) if coupled else 0j
        if body == "sphere":
            matrix, _ = elements.assemble(geometry, k, alpha)
            load, exact = module.incident_load(geometry, k, alpha, WAVE), cases.rigid_surface(k, surface.nodes[:, 2])
        else:
            matrix, load = elements.assemble(geometry, k, alpha,
                                             cases.mean_flux(k, *mesh, [source]).astype(complex)[:, None])
            load, exact = load[:, 0], cases.monopole(k, surface.nodes, source)[0]
        return cases.relative_error(*mesh, np.linalg.solve(matrix, load), exact), matrix
    at, matrix = run(k)
    neighbours = 0.5 * (run(0.97 * k)[0] + run(1.03 * k)[0])
    uncoupled = run(k, coupled=False)[0]
    scale = 1 / np.sqrt(geometry.lumped_mass())
    condition = np.linalg.cond(matrix * scale[:, None] * scale)
    print(f"{body} k={k}: uncoupled {uncoupled:.3e}, coupled {at:.3e}, neighbours {neighbours:.3e}, "
          f"condition {condition:.2f}")
    assert uncoupled >= 5 * at                                       # the case does sit on the resonance
    assert at <= 1.1 * neighbours
    assert condition <= (10 if body == "sphere" else 20)


# -- other bodies, low frequency, invariance (K9, K10, K12) -----------------------------------------------------------

@pytest.mark.parametrize("body, k", [("cube", 2.0), ("cube", 6.0), ("two spheres", 2.0)])
def test_point_sources_inside_other_bodies(body, k):
    cube = body == "cube"
    sources = [np.array([0.1, 0.05, -0.08])] if cube else [np.array([-1.1, 0.2, 0.1]), np.array([1.4, -0.1, 0.2])]
    errors = []
    for m in ((4, 8) if cube else (3, 6)):
        mesh = cases.cube_mesh(m) if cube else cases.two_spheres_mesh(m)
        surface = ClosedSurface3D(*mesh)
        assert surface.num_bodies == (1 if cube else 2)
        result = _solve(surface, k, outward_normal_velocity=_outward(cases.mean_flux(k, *mesh, sources), k))
        exact = sum(cases.monopole(k, surface.nodes, s)[0] for s in sources)
        errors.append(cases.relative_error(*mesh, result.acoustic_pressure, exact))
    print(body, k, errors, "order", np.log2(errors[0] / errors[1]))
    assert np.log2(errors[0] / errors[1]) >= 1.8
    assert errors[1] <= 4e-2


@pytest.mark.parametrize("k", [1e-3, 1e-2])
def test_low_frequency(k):
    mesh = cases.sphere_mesh(8)
    result = _solve(ClosedSurface3D(*mesh), k, outward_normal_velocity=np.full(1280, _outward(1.0, k)))
    error = cases.relative_error(*mesh, result.acoustic_pressure, cases.pulsating(k))
    power = result.radiated_power / (cases.pulsating_power(k) * abs(_outward(1.0, k)) ** 2) - 1
    print(f"pulsating ka={k:g}: pressure {error:.3e}, power {power:.3e}")
    assert error <= 3e-3
    assert abs(power) <= 3e-2


@pytest.mark.parametrize("k, in_wave", [(1e-2, False), (1e-2, True), (1e-1, False)])
def test_power_of_a_slow_translation(k, in_wave):
    """The resistive part of the surface pressure is of order k^3 of it: far below its discretization error."""
    mesh = cases.sphere_mesh(8)
    speed = 1e-3 * np.exp(0.25j * np.pi)
    own, work = cases.translating_power_in_wave(k, speed, 1.0)
    amplitude = own / abs(work) if in_wave else 0.0                   # the wave does as much work as the sound carries
    own, work = cases.translating_power_in_wave(k, speed, amplitude)
    wave = PlaneWave(direction=(0, 0, 1), acoustic_pressure=amplitude) if in_wave else None
    power = _solve(ClosedSurface3D(*mesh), k, outward_normal_velocity=-speed * cases.normals(*mesh)[:, 2],
                   incident=wave).radiated_power
    print(f"translating ka={k:g}, in a wave {in_wave}: {power / (own + work.real) - 1:.3e}")
    assert abs(power - own - work.real) <= 3e-2 * (own + abs(work))


@pytest.mark.parametrize("size", [0.01, 1.0, 20.0])
def test_power_directions_suffice(size, monkeypatch):
    nodes, triangles = cases.sphere_mesh(5)
    nodes = nodes * np.array([1.0, 1.0, 4.0])
    geometry = ClosedSurface3D(nodes, triangles).geometry
    k = size / 4.0
    pressure = np.exp(1j * k * (nodes @ [0.3, 0.5, 0.81])) * (1.0 + nodes[:, 0])
    derivative = (cases.normals(nodes, triangles) @ [0.2, 0.1, 1.0]).astype(complex)
    body = np.zeros(len(triangles), dtype=int)
    value = elements.far_intensity(geometry, k, pressure, derivative, body)
    rule = elements.sphere_rule
    monkeypatch.setattr(elements, "sphere_rule", lambda count: rule(count + 10))
    assert elements.far_intensity(geometry, k, pressure, derivative, body) == pytest.approx(value, rel=1e-10, abs=0)


def _spheres(m, distance):
    """Two unit spheres and a point off the centre of each."""
    sources = np.array([[0.1 - distance / 2, 0.2, 0.1], [distance / 2 - 0.15, -0.1, 0.2]])
    return ClosedSurface3D(*cases.two_spheres_mesh(m, distance)), sources


@pytest.mark.parametrize("k, distance, sign", [(1e-2, 2.5, 1), (1e-2, 2.5, -1), (3.0, 100.0, 1), (3.0, 1000.0, -1)])
def test_power_of_two_bodies(k, distance, sign):
    """Point sources of equal or opposite strength: opposite ones at low frequency nearly cancel."""
    surface, sources = _spheres(4, distance)
    q = sum(a * cases.mean_flux(k, surface.nodes, surface.triangles, [s]) for a, s in zip((1, sign), sources))
    power = _solve(surface, k, outward_normal_velocity=_outward(q, k)).radiated_power
    exact = cases.monopole_pair_power(k, np.linalg.norm(sources[0] - sources[1]), 1, sign)
    print(f"two spheres {distance:g} m apart, k={k:g}, sign {sign}: {power / exact - 1:.3e}")
    assert power == pytest.approx(exact, rel=3e-2, abs=0)


@pytest.mark.parametrize("k", [1e-2, 3.0])
@pytest.mark.parametrize("sign", [1, -1])
def test_power_by_body_is_the_whole_integral(k, sign):
    nodes, faces = cases.sphere_mesh(3)
    cube, sides = cases.cube_mesh(2)
    surface = ClosedSurface3D(np.concatenate([nodes, 0.4 * nodes + [8.0, 0.3, 0.0], cube + [0.0, -8.0, 0.5]]),
                              np.concatenate([faces, faces + len(nodes), sides + 2 * len(nodes)]))
    body, geometry = surface.triangle_body, surface.geometry
    velocity = np.where(body == 1, sign, 1.0) * geometry.normal[:, 0] * (1 + 0j)
    pressure = module._solve_loads(surface, k, velocity[:, None], [None])[:, 0]
    whole = elements.far_degree(k * np.linalg.norm(geometry.nodes, axis=1).max()) + 1
    parts = 2 * elements._body_degrees(geometry, k, body)[1].max() + 1
    assert elements._intensity_by_body(geometry, k, pressure, velocity, body, parts) == pytest.approx(
        elements._whole_intensity(geometry, k, pressure, velocity, whole), rel=1e-9, abs=0)


@pytest.mark.filterwarnings("ignore:the longest edge")
def test_power_directions_do_not_grow_with_the_distance_and_are_bounded():
    plans = [elements._intensity_plan(s.geometry, 3.0, s.triangle_body)
             for s in (_spheres(3, d)[0] for d in (30.0, 100.0, 1e3, 1e4))]
    assert [p[0] for p in plans] == ["bodies"] * 4 and len({p[1] for p in plans}) == 1
    surface = ClosedSurface3D(*cases.sphere_mesh(2))
    velocity = np.full(surface.num_triangles, -1e-3)
    with pytest.warns(UserWarning, match="integrated on the surface instead"):
        result = solve_acoustic_exterior_3d(surface, frequency=cases.frequency(1000.0), **FLUID,
                                            outward_normal_velocity=velocity)
    assert result.radiated_power == module.surface_power(surface, result.acoustic_pressure,
                                                          result.outward_normal_velocity)


def test_rotation_translation_and_threads(monkeypatch):
    nodes, triangles = cases.sphere_mesh(4)
    nodes = nodes * np.array([1.0, 0.7, 0.5])                                                   # an ellipsoid
    velocity = 1e-3 * np.exp(1j * np.arange(len(triangles)))
    wave = np.array([1.0, 2.0, 2.0]) / 3.0
    spin = np.linalg.qr(np.random.default_rng(1).standard_normal((3, 3)))[0]
    spin = spin * np.sign(np.linalg.det(spin))
    shift = np.array([60.0, -80.0, 0.0])
    points = np.array([[1.8, 0.4, 0.3], [-0.2, 2.0, 1.0]])
    k = 3.0

    def run(points, nodes, wave, amplitude=1.0):
        result = _solve(ClosedSurface3D(nodes, triangles), k, outward_normal_velocity=velocity,
                        incident=PlaneWave(direction=wave, acoustic_pressure=amplitude))
        return result.acoustic_pressure, result.acoustic_pressure_at(points)
    base = run(points, nodes, wave)
    turned = run(points @ spin.T, nodes @ spin.T, spin @ wave)
    moved = run(points + shift, nodes + shift, wave, np.exp(-1j * k * (wave @ shift)))
    for surface_or_point in range(2):
        size = np.linalg.norm(base[surface_or_point])
        assert np.linalg.norm(turned[surface_or_point] - base[surface_or_point]) <= 1e-9 * size
        assert np.linalg.norm(moved[surface_or_point] - base[surface_or_point]) <= 1e-8 * size
    geometry = ClosedSurface3D(nodes, triangles).geometry
    monkeypatch.setenv("OPENPHYSICS_GALERKIN_THREADS", "1")
    one = elements.assemble(geometry, k, 0.3j, velocity[:, None])
    monkeypatch.setenv("OPENPHYSICS_GALERKIN_THREADS", "4")
    four = elements.assemble(geometry, k, 0.3j, velocity[:, None])
    assert one[0].tobytes() == four[0].tobytes() and one[1].tobytes() == four[1].tobytes()


# -- the sign of the velocity (K17) -----------------------------------------------------------------------------------

def test_expanding_sphere_has_a_negative_outward_velocity():
    k, speed = 1.0, 1e-3
    surface = ClosedSurface3D(*cases.sphere_mesh(4), face_tags={"skin": np.arange(320)})
    result = _solve(surface, k, outward_normal_velocity={"skin": -speed})
    exact = 1j * k * cases.C * cases.RHO * speed * cases.pulsating(k)              # dp/dr = i omega rho v
    phase = np.degrees(np.angle(result.acoustic_pressure / exact))
    print("largest phase difference, degrees:", np.abs(phase).max())
    assert np.abs(phase).max() <= 5.0
    assert result.radiated_power > 0.0
    flipped = _solve(surface, k, outward_normal_velocity={"skin": speed})
    assert np.abs(np.degrees(np.angle(flipped.acoustic_pressure / exact))).min() >= 175.0


def test_same_velocity_number_as_the_finite_element_solver():
    from galerkin.acoustics3d import solve_acoustic_pressure_3d
    from galerkin.mesh3d import Mesh3D
    inner, faces = cases.sphere_mesh(4)
    count, layers = len(inner), 16
    radii = np.linspace(1.0, 4.0, layers + 1)
    nodes = np.concatenate([r * inner for r in radii])
    low = np.sort(faces, axis=1)                                         # one global order: matching prism diagonals
    tets = np.concatenate([np.concatenate([
        np.stack([low[:, 0], low[:, 1], low[:, 2], low[:, 2] + count], 1),
        np.stack([low[:, 0], low[:, 1], low[:, 1] + count, low[:, 2] + count], 1),
        np.stack([low[:, 0], low[:, 0] + count, low[:, 1] + count, low[:, 2] + count], 1)]) + n * count
        for n in range(layers)])
    corner = nodes[tets]
    negative = np.linalg.det(corner[:, 1:] - corner[:, :1]) < 0
    tets[negative] = tets[negative][:, [1, 0, 2, 3]]
    mesh = Mesh3D(nodes, tets, tagged_faces={"body": faces[:, ::-1], "far": faces + layers * count})
    k, number = 1.0, -1e-3
    volume = solve_acoustic_pressure_3d(mesh, frequency=cases.frequency(k), **FLUID,
                                        outward_normal_velocity={"body": number},
                                        specific_acoustic_impedance={"far": cases.RHO * cases.C})
    boundary = _solve(ClosedSurface3D(inner, faces), k, outward_normal_velocity=np.full(len(faces), number))
    gap = cases.relative_error(inner, faces, volume.acoustic_pressure[:count], boundary.acoustic_pressure)
    print("finite elements against boundary elements:", gap)
    assert gap <= 0.25


# -- refusals and warnings (K13) --------------------------------------------------------------------------------------

def test_public_result_is_the_internal_solution_and_carries_units():
    surface = ClosedSurface3D(*cases.sphere_mesh(3))
    result = _solve(surface, 2.0, incident=WAVE)
    zero = np.zeros((surface.num_triangles, 1), complex)
    k = 2 * np.pi * result.frequency / result.speed_of_sound
    assert np.array_equal(result.acoustic_pressure, module._solve_loads(surface, k, zero, [WAVE])[:, 0])
    assert result.units["acoustic_pressure"] == "Pa" and not result.acoustic_pressure.flags.writeable


def test_surface_refusals():
    nodes, triangles = cases.sphere_mesh(2)
    with pytest.raises(ValueError, match="open: 3 edges"):
        ClosedSurface3D(nodes, triangles[1:])
    with pytest.raises(ValueError, match="more than two triangles"):
        ClosedSurface3D(nodes, np.concatenate([triangles, triangles[:1], triangles[:1, ::-1]]))
    with pytest.raises(ValueError, match="inward winding"):
        ClosedSurface3D(nodes, triangles[:, ::-1])
    mixed = triangles.copy()
    mixed[0] = mixed[0, ::-1]
    with pytest.raises(ValueError, match="inconsistent winding"):
        ClosedSurface3D(nodes, mixed)
    with pytest.raises(ValueError, match="unused nodes"):
        ClosedSurface3D(np.concatenate([nodes, [[9.0, 9.0, 9.0]]]), triangles)
    with pytest.raises(ValueError, match="inside another"):
        ClosedSurface3D(np.concatenate([nodes, 0.5 * nodes]), np.concatenate([triangles, triangles + len(nodes)]))
    flat = nodes.copy()
    a, b, c = triangles[0]
    flat[a] = 0.5 * (flat[b] + flat[c])
    with pytest.raises(ValueError, match="degenerate triangle"):
        ClosedSurface3D(flat, triangles)
    top = int(np.argmax(nodes[:, 2]))                                    # two spheres that share one node
    other = nodes * [1, 1, -1] + [0, 0, 2 * nodes[top, 2]]
    renumber = np.where(np.arange(len(nodes)) < top, np.arange(len(nodes)), np.arange(len(nodes)) - 1) + len(nodes)
    renumber[top] = top
    with pytest.raises(ValueError, match="touch in a single node"):
        ClosedSurface3D(np.concatenate([nodes, np.delete(other, top, axis=0)]),
                        np.concatenate([triangles, renumber[triangles][:, ::-1]]))
    cube, faces = cases.cube_mesh(2)
    for shift in ([1.0, 0.0, 0.0], [1.0, 0.13, 0.07]):                                      # face to face, gap 0
        with pytest.raises(ValueError, match="two bodies touch"):
            ClosedSurface3D(np.concatenate([cube, cube + shift]), np.concatenate([faces, faces + len(cube)]))
    with pytest.raises(ValueError, match="distinct triangle ids"):
        ClosedSurface3D(nodes, triangles, face_tags={"a": [0, 0]})
    with pytest.raises(TypeError, match="SI numbers only"):
        ClosedSurface3D([["1 m", 0, 0]], triangles)


def test_argument_and_point_refusals():
    surface = ClosedSurface3D(*cases.sphere_mesh(4), face_tags={"a": [0, 1], "b": [1, 2]})
    for bad, message in (({"c": 1.0}, "unknown face tag"), ({"a": 1.0, "b": 1.0}, "shares triangles"),
                         (np.ones(3), "one finite number per triangle"), (None, "nothing to solve")):
        with pytest.raises(ValueError, match=message):
            _solve(surface, 1.0, outward_normal_velocity=bad)
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(surface, 1.0, outward_normal_velocity={"a": "1 mm/s"})
    with pytest.raises(TypeError, match="PlaneWave"):
        _solve(surface, 1.0, incident=(0, 0, 1))
    with pytest.raises(ValueError, match="not all zero"):
        PlaneWave(direction=(0, 0, 0), acoustic_pressure=1.0)
    result = _solve(surface, 1.0, incident=WAVE)
    with pytest.raises(ValueError, match="point 1 lies inside a body"):
        result.acoustic_pressure_at([[2.0, 0, 0], [0.2, 0, 0]])
    with pytest.raises(ValueError, match="lies on the surface"):
        result.acoustic_pressure_at(surface.nodes[:1])
    with pytest.raises(TypeError, match="SI numbers only"):
        result.acoustic_pressure_at([["2 m", 0, 0]])
    with pytest.raises(TypeError, match="SI numbers only"):
        result.far_field_amplitude([["1", 0, 0]])
    with pytest.raises(ValueError, match="must not be zero"):
        result.far_field_amplitude([[0.0, 0, 0]])


def test_memory_limit_refuses_before_the_matrix(monkeypatch):
    surface = ClosedSurface3D(*cases.sphere_mesh(8))
    needed = elements.workspace_bytes(surface.num_triangles, surface.num_nodes)
    assert needed > 16 * surface.num_nodes ** 2

    def reached(*args, **kwargs):
        raise AssertionError("allocated the matrix")
    monkeypatch.setattr(elements, "assemble", reached)
    tracemalloc.start()
    try:
        with pytest.raises(MemoryError, match="642 nodes need about .* over memory_limit"):
            _solve(surface, 1.0, incident=WAVE, memory_limit=needed - 1)
        assert tracemalloc.get_traced_memory()[1] < 2 ** 20
    finally:
        tracemalloc.stop()
    with pytest.raises(AssertionError, match="allocated the matrix"):
        _solve(surface, 1.0, incident=WAVE, memory_limit=needed)


def test_warnings_name_the_coarse_place():
    surface = ClosedSurface3D(*cases.sphere_mesh(3))                      # longest edge 0.42

    def messages(function):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            value = function()
        said = [str(w.message) for w in caught]
        drawn = [text for text in said if "change its volume by about -6.2%" in text]                     # of these coarse spheres
        assert len(drawn) == (type(value) is AcousticExterior3DResult)
        return value, [text for text in said if text not in drawn]

    def solve(surface, k):
        return lambda: solve_acoustic_exterior_3d(surface, frequency=cases.frequency(k), **FLUID, incident=WAVE)
    edge = surface.geometry.longest.max()
    result, quiet = messages(solve(surface, 0.99 * 2 * np.pi / (6 * edge)))
    assert quiet == []
    assert "of the wavelength" in messages(solve(surface, 1.01 * 2 * np.pi / (6 * edge)))[1][0]
    assert messages(lambda: result.acoustic_pressure_at([[2.0, 0, 0]]))[1] == []
    assert "1 of 2 points" in messages(lambda: result.acoustic_pressure_at([[2.0, 0, 0], [1.2, 0, 0]]))[1][0]
    assert messages(solve(ClosedSurface3D(*cases.two_spheres_mesh(3, 2.6)), 1.0))[1] == []
    assert "two bodies are" in messages(solve(ClosedSurface3D(*cases.two_spheres_mesh(3, 2.1)), 1.0))[1][0]


def _convex(points, m):
    from scipy.spatial import ConvexHull
    points = np.array(points, dtype=float)
    faces = ConvexHull(points).simplices
    corner = points[faces]
    outward = np.einsum("ti,ti->t", np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]),
                        corner[:, 0] - points.mean(axis=0)) > 0
    return cases._split(points, np.where(outward[:, None], faces, faces[:, ::-1]), m)


def _plate(thickness):
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1.0, 1.0, thickness, 3, 3, 1)
    used, faces = np.unique(mesh.outward_boundary_faces(), return_inverse=True)
    return mesh.nodes[used], faces.reshape(-1, 3)


def _narrow(mesh):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        module.warn_resolution(ClosedSurface3D(*mesh), 0.1)
    return [str(w.message) for w in caught]


def test_thin_bodies_warn_and_ordinary_edges_do_not():
    edge = 2 ** 0.5 / 3
    for ratio in (0.3, 0.1, 0.02):
        message, = _narrow(_plate(ratio * edge))
        assert "facing surfaces of one body" in message
        assert float(re.search(r"are (\S+) m apart", message).group(1)) == pytest.approx(ratio * edge, rel=1e-2)
    wedges = [[[0, 0, z] for z in (0, 1)] + [[1, 0, z] for z in (0, 1)]
              + [[np.cos(a), np.sin(a), z] for z in (0, 1)] for a in np.radians([90, 60, 45])]
    tetrahedron = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    ell_nodes, ell_faces = _ell()
    for mesh in (cases.cube_mesh(4), _plate(edge), (ell_nodes, ell_faces),
                 *(_convex(points, 5) for points in (*wedges, tetrahedron))):
        assert _narrow(mesh) == []
    message, = _narrow(cases.sphere_mesh(4))                                       # no thin part, but 3.5 % of a sphere is missing
    assert "change its volume by about -3.5%" in message


def _bar(sides, radius, m):
    a = 2 * np.pi * np.arange(sides) / sides
    return _convex([[radius * np.cos(b), radius * np.sin(b), z] for z in (0, 1) for b in a], m)


def test_sides_with_one_element_across_and_odd_bars_warn():
    """A bar with three sides and no node inside them was up to 33 % off without a word; the opposite sides of a thin one with five
    are 36 degrees from parallel."""
    for mesh in (_bar(3, 0.3, 1), _bar(4, 0.8, 1)):
        message, = _narrow(mesh)
        assert "of a body's surface is sides with one element across" in message
    joined = [np.concatenate(v) for v in zip(cases.cube_mesh(4), (_bar(3, 0.3, 1)[0] + 5, _bar(3, 0.3, 1)[1] + len(cases.cube_mesh(4)[0])))]
    assert "one element across" in _narrow(joined)[0]                       # of the worst body, not of all of them
    message, = _narrow(_bar(5, 0.03, 3))
    assert "facing surfaces of one body" in message and "under 0.2 of" in message
    for mesh in (_bar(3, 0.3, 3), _bar(4, 0.8, 2), _bar(5, 0.06, 3), _bar(6, 0.8, 2)):
        assert _narrow(mesh) == []


def test_a_round_body_of_few_triangles_warns_and_a_faceted_one_does_not():
    """A rigid sphere of 26 nodes scattered 20 % off without a word. The estimate against the volume that the sphere's triangles lack."""
    def lacking(mesh):
        surface = ClosedSurface3D(*mesh)
        return elements.lacking_volume(surface.geometry, surface.triangle_body, surface.body_volume), surface
    for m in (3, 4, 6, 10):
        found, surface = lacking(cases.sphere_mesh(m))
        assert found == pytest.approx(4 * np.pi / 3 / surface.body_volume - 1, rel=0.05)
    for mesh in (cases.cube_mesh(3), _bar(5, 0.8, 2), _bar(6, 0.8, 2), _plate(0.2), _ell()):
        assert np.abs(lacking(mesh)[0]).max() < 1e-12
    nodes, faces = cases.sphere_mesh(2)
    message, = _narrow((nodes, faces))
    assert "if a body here is round, its flat faces change its volume by about -" in message
    assert "the radiated power at low frequencies by about twice as much" in message
    module.warn_resolution(ClosedSurface3D(*cases.sphere_mesh(8)), 0.1)                                # 2.0 %: quiet
    cube = cases.cube_mesh(3)
    found, _surface = lacking((np.concatenate([cube[0] + 5, nodes]), np.concatenate([cube[1], faces + len(cube[0])])))
    assert abs(found[0]) < 1e-12 and found[1] == pytest.approx(lacking((nodes, faces))[0][0], rel=1e-9)


def _drawn_cylinder(sides, parts, height=2.0):
    """A cylinder of radius 1 drawn with ``sides`` flat sides, each split into ``parts`` by ``parts``, and its two caps into fans of rings."""
    corner = np.exp(2j * np.pi * np.arange(sides) / sides)
    rim = np.concatenate([a + (b - a) * np.arange(parts) / parts for a, b in zip(corner, np.roll(corner, -1))])
    n, nodes = len(rim), []
    for j in range(parts + 1):
        nodes += [(z.real, z.imag, height * j / parts) for z in rim]
    faces = [t for j in range(parts) for i in range(n) for a, b in [(j * n + i, j * n + (i + 1) % n)] for t in ((a, b, b + n), (a, b + n, a + n))]
    for level, z in ((0, 0.0), (parts, height)):
        ring = [level * n + i for i in range(n)]
        turn = 1 if level else -1
        for q in range(parts - 1, 0, -1):
            inner = [len(nodes) + i for i in range(n)]
            nodes += [(p.real * q / parts, p.imag * q / parts, z) for p in rim]
            for i in range(n):
                a, b, c, d = ring[i], ring[(i + 1) % n], inner[(i + 1) % n], inner[i]
                faces += [(a, b, c)[::turn], (a, c, d)[::turn]]
            ring = inner
        nodes.append((0.0, 0.0, z))
        faces += [(ring[i], ring[(i + 1) % n], len(nodes) - 1)[::turn] for i in range(n)]
    return np.array(nodes), np.array(faces)


@pytest.mark.parametrize("sides", [7, 8, 12])
def test_splitting_the_flat_sides_of_a_round_body_does_not_hide_its_missing_volume(sides):
    """Independent review: with more elements on every flat side the warning went away, and the power stayed 15 % off."""
    found = []
    for parts in (1, 2, 4):
        surface = ClosedSurface3D(*_drawn_cylinder(sides, parts))
        found.append(elements.lacking_volume(surface.geometry, surface.triangle_body, surface.body_volume)[0])
        true = 2 * np.pi / surface.body_volume[0] - 1
        assert found[-1] == pytest.approx(true, rel=0.06)
    assert np.ptp(found) < 1e-9 * found[0]
    message, = [t for t in _narrow(_drawn_cylinder(sides, 4)) if "volume" in t]
    assert "splitting these triangles where they lie does not change the shape" in message
    hexagon = ClosedSurface3D(*_drawn_cylinder(6, 2))                                                   # a real six-sided bar
    assert abs(elements.lacking_volume(hexagon.geometry, hexagon.triangle_body, hexagon.body_volume)[0]) < 1e-12


def test_a_small_chamfer_does_not_round_the_box():
    """Independent review: a box of 1 m with its edges cut by 5 cm was said to lack 65 % of its volume, and more for a smaller cut."""
    found = []
    for cut in (0.02, 0.05, 0.1):
        points = [[sign[k] * (0.5 if k == j else 0.5 - cut) for k in range(3)]
                  for sign in np.array(np.meshgrid([1, -1], [1, -1], [1, -1])).T.reshape(-1, 3) for j in range(3)]
        surface = ClosedSurface3D(*_convex(points, 2))
        found.append(elements.lacking_volume(surface.geometry, surface.triangle_body, surface.body_volume)[0])
        # rounded edges drawn as one flat strip each lack 12 segments of a quarter circle
        assert found[-1] == pytest.approx(12 * cut ** 2 * (np.pi / 4 - 0.5) / surface.body_volume[0], rel=0.25)
    assert found[0] < found[1] < module.LACKING


@pytest.mark.parametrize("around, down", [(400, 6), (400, 20), (30, 8)])
def test_a_belt_of_small_turns_is_not_one_flat_face(around, down):
    """Independent review: neighbours within one degree joined all the way round a sphere, and the estimate was 8e15."""
    polar, turn = np.pi * np.arange(1, down) / down, 2 * np.pi * np.arange(around) / around
    ring = [[np.sin(p) * np.cos(t), np.sin(p) * np.sin(t), np.cos(p)] for p in polar for t in turn]
    nodes = np.array([[0.0, 0.0, 1.0], *ring, [0.0, 0.0, -1.0]])

    def at(row, k):
        return 1 + row * around + k % around
    faces = [t for k in range(around) for t in ((0, at(0, k), at(0, k + 1)), (len(nodes) - 1, at(down - 2, k + 1), at(down - 2, k)))]
    faces += [t for r in range(down - 2) for k in range(around)
              for t in ((at(r, k), at(r + 1, k), at(r + 1, k + 1)), (at(r, k), at(r + 1, k + 1), at(r, k + 1)))]
    surface = ClosedSurface3D(nodes, np.array(faces))
    true = 4 * np.pi / 3 / surface.body_volume[0] - 1
    assert elements.lacking_volume(surface.geometry, surface.triangle_body, surface.body_volume)[0] == pytest.approx(true, rel=0.2)


def test_a_moving_body_is_warned_of_less_missing_volume_than_a_scattering_one():
    surface = ClosedSurface3D(*_drawn_cylinder(14, 2))
    with pytest.warns(UserWarning, match="radiated power at low frequencies by about twice as much"):
        module.warn_resolution(surface, 0.1, moving=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        module.warn_resolution(surface, 0.1, moving=False)
    surface = ClosedSurface3D(*_drawn_cylinder(11, 2))
    with pytest.warns(UserWarning, match="scattered sound at low frequencies by about as much"):
        module.warn_resolution(surface, 0.1, moving=False)


def _ell():
    """An L-shaped body of unit cubes, three cells per edge."""
    from galerkin.mesh3d import Mesh3D, box_mesh
    block = box_mesh(2.0, 2.0, 1.0, 6, 6, 3)
    centre = block.nodes[block.tets].mean(axis=1)
    tets = block.tets[~((centre[:, 0] > 1) & (centre[:, 1] > 1))]
    used, tets = np.unique(tets, return_inverse=True)
    mesh = Mesh3D(block.nodes[used], tets.reshape(-1, 4))
    used, faces = np.unique(mesh.outward_boundary_faces(), return_inverse=True)
    return mesh.nodes[used], faces.reshape(-1, 3)


@pytest.mark.parametrize("gap", [0.1, 1e-3, 1e-9])
def test_the_smallest_gap_between_bodies_is_named(gap):
    nodes, faces = cases.cube_mesh(4)
    message, = _narrow((np.concatenate([nodes, nodes + [0.13, 0.07, 1.0 + gap]]),
                        np.concatenate([faces, faces + len(nodes)])))
    assert "two bodies" in message
    assert float(re.search(r"are (\S+) m apart", message).group(1)) == pytest.approx(gap, rel=1e-3, abs=0)


def test_pressure_very_close_to_the_surface():
    k, source = 2.0, np.array([0.1, 0.05, -0.08])
    mesh = cases.cube_mesh(8)
    result = _solve(ClosedSurface3D(*mesh), k, outward_normal_velocity=_outward(cases.mean_flux(k, *mesh, [source]), k))
    nodal = np.abs(result.acoustic_pressure / cases.monopole(k, mesh[0], source)[0] - 1).max()
    distance = np.array([1e-1, 1e-3, 1e-6])[:, None]
    points = np.concatenate([[0.5, 0.13, 0.21] + distance * [1, 0, 0], [0.5, 0.49, 0.21] + distance * [1, 0, 0],
                             [0.5, 0.5, 0.1] + distance * [0.5 ** 0.5, 0.5 ** 0.5, 0]])
    with pytest.warns(UserWarning, match="closer to the surface"):
        error = np.abs(result.acoustic_pressure_at(points) / cases.monopole(k, points, source)[0] - 1)
    print("near the surface:", error, "largest nodal error", nodal)
    assert error.max() <= 2.0 * nodal


def test_documented_example_runs_in_both_languages():
    docs = Path(__file__).resolve().parents[2] / "docs"
    pages = [docs / "packages/galerkin/acoustics3d_boundary.md",
             docs / "locales/ko/pages/packages/galerkin/acoustics3d_boundary.md"]
    blocks = [re.search(r"```python\n(.*?)```", page.read_text(encoding="utf-8"), re.S).group(1) for page in pages]
    english, korean = ([line.split("#")[0].rstrip() for line in block.splitlines()] for block in blocks)
    assert english == korean
    names = {}
    exec(compile(blocks[0], "acoustics3d_boundary.md", "exec"), names)
    k, a = 2 * np.pi * 1000.0 / 343.0, 0.1
    exact = 1j * k * 1.2 * 343.0 * 1e-3 * a / (1j * k * a - 1)                     # an expanding sphere
    result = names["result"]
    assert np.max(np.abs(result.acoustic_pressure / exact - 1)) <= 2e-2
    assert result.far_field_amplitude([[1.0, 0, 0]])[0] == pytest.approx(exact * a * np.exp(-1j * k * a), rel=2e-2, abs=0)
    area = 4 * np.pi * a ** 2
    assert result.radiated_power == pytest.approx(0.5 * 1e-3 * area * exact.real, rel=2e-2, abs=0)
    assert names["echo"].radiated_power == 0.0


def test_the_resolution_warning_points_at_the_line_that_called_the_solver():
    surface = ClosedSurface3D(*cases.sphere_mesh(1))

    def caller():
        return solve_acoustic_exterior_3d(surface, frequency=cases.frequency(8.0), **FLUID, incident=WAVE)

    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        caller()
    lines = [w.lineno for w in seen if "of the wavelength" in str(w.message) and w.filename == __file__]
    assert lines == [caller.__code__.co_firstlineno + 1]
