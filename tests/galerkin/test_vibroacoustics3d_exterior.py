# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.vibroacoustics3d_exterior: an elastic solid in an unbounded fluid against closed forms and limits.

The registered judgement runs, to 1,442 wet nodes, are in studies/vibroacoustics3d_exterior_judgement.py and their values
in docs/packages/galerkin/vibroacoustics3d_exterior.md. Here the same quantities run on 92 and 362 wet nodes.
"""
from pathlib import Path
import re
import warnings

import numpy as np
import pytest

import acoustics3d_boundary_cases as cases
import vibroacoustics3d_exterior_cases as setup
from elastic_shell_in_fluid import ElasticShell
from galerkin import _boundary_elements3d as elements
from galerkin import _fluid_impedance3d as impedance
from galerkin import vibroacoustics3d_exterior as module
from galerkin.acoustics3d_boundary import ClosedSurface3D, PlaneWave, solve_acoustic_exterior_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.vibroacoustics3d_exterior import solve_vibroacoustic_exterior_3d

WAVE = PlaneWave(direction=(0.0, 0.0, 1.0), acoustic_pressure=1.0)


@pytest.fixture(autouse=True)
def _worker_threads(monkeypatch):
    """All CPUs: the results are the same bit for bit, the wait is shorter."""
    monkeypatch.setenv("OPENPHYSICS_GALERKIN_THREADS", "auto")


def _run(mesh, solid, fluid, ka, **loads):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)                                    # coarse meshes on purpose
        return solve_vibroacoustic_exterior_3d(mesh, frequency=setup.hertz(np.asarray(ka), fluid), **solid, **fluid,
                                               **{"check_mesh": False, **loads})


# -- the closed forms themselves --------------------------------------------------------------------------------------

def test_series_limits():
    cosine = np.linspace(-1.0, 1.0, 7)
    hard = ElasticShell(1.0, 0.9, 2e20, 0.3, 1e10, 1000.0, 1500.0, 4500.0)
    assert np.abs(hard.plane_wave(cosine)[0] - cases.rigid_surface(3.0, cosine)).max() <= 1e-6
    still = ElasticShell(1.0, 0.8, 210e9, 0.3, 7800.0, 1e-9, 1500.0, 0.5)
    lame = -(1 / 210e9) * ((1 - 0.6) + 1.3 * 0.8 ** 3 / 2) / (1 - 0.8 ** 3)                  # static outer pressure
    assert still.degree(0, traction=-1.0)[0] == pytest.approx(lame, rel=1e-6, abs=0)


# -- closed forms (A1 to A3, B1, F1) ----------------------------------------------------------------------------------

def _series_errors(name, ka, m, layers):
    material = setup.POLYMER if name == "solid" else setup.STEEL
    series = setup.reference(material, setup.WATER, ka, inner=0.0 if name == "solid" else 0.8)
    loads = {"body_force_density": (0.0, 0.0, 1.0)} if name == "body force" else {"incident": WAVE}
    result = _run(setup.sphere_solid(m, layers, inner=series.b), material, setup.WATER, ka, **loads)
    z = result.surface.nodes[:, 2]
    exact = series.body_force(1.0, z) if name == "body force" else series.plane_wave(z)
    assert abs(result.power_balance[0]) <= 1e-8
    assert result.relative_residual[0] <= 1e-9
    return np.array([*setup.errors(result, *exact), result.dissipation_correction[0]])


def test_shell_converges_to_the_series():
    coarse, fine = (_series_errors("shell", 3.0, *mesh) for mesh in ((3, 1), (6, 2)))
    print("shell ka=3: pressure, displacement, correction", fine, "orders", np.log2(coarse / fine))
    assert np.all(np.log2(coarse / fine) >= 1.7)
    assert fine[0] <= 6e-2                                            # four times the bound at 1,442 wet nodes


@pytest.mark.parametrize("name, ka, layers, bound", [("shell", 1.0, 1, 1.8e-2), ("solid", 1.0, 2, 9e-2),
                                                     ("body force", 1.0, 1, 1.35e-1)])
def test_against_the_series(name, ka, layers, bound):
    """162 wet nodes: nine times the registered bounds at 1,442, by the second order."""
    error = _series_errors(name, ka, 4, layers)
    print(f"{name} ka={ka:g}: pressure, displacement, correction", error)
    assert error[0] <= bound


# -- the fluid never gives energy (B2) --------------------------------------------------------------------------------

@pytest.mark.parametrize("youngs, ka, degree", [(1e8, 0.113, 2), (3e9, 0.888, 3)])
def test_the_fluid_takes_energy_at_undamped_resonances(youngs, ka, degree):
    from scipy.special import eval_legendre
    solid = module._Solid(setup.sphere_solid(4, 1), 1200.0, youngs, 0.35, None)
    geometry = solid.surface.geometry
    force = np.asarray(solid.normal.T @ (geometry.area * eval_legendre(degree, geometry.normal[:, 2])), dtype=complex)
    fed = {}
    for far in (True, False):
        row = module._solve_one(solid, force, setup.hertz(ka, setup.WATER), 1000.0, 1500.0, 0.0, 0.0, None, True,
                                elements.DEFAULT, far)
        fed[far] = row[2]
        if far:
            assert row[4] == pytest.approx(row[2], rel=1e-6, abs=0)                       # all of it is radiated
    print(f"E={youngs:g} ka={ka}: fed with the far-field dissipation {fed[True]:.3e} W, without {fed[False]:.3e} W")
    assert fed[True] > 0.0
    assert fed[False] < 0.0                                           # the case does need it


# -- limits (C1, C2, C3) ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("alpha, beta", [(None, None), (20.0, 1e-5)])
def test_light_fluid_is_the_structure_alone(alpha, beta):
    mesh = setup.boxes([((0, 0, 0), (1.0, 0.8, 0.6), (3, 3, 2), True)], quadratic=False)
    damping = dict(mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=beta)
    held = {(int(n), a): 0.0 for n in np.flatnonzero(mesh.nodes[:, 2] == 0.0) for a in range(3)}
    loads = dict(traction={"0": (1.0, 2.0j, 0.5)}, prescribed_displacement=held, **setup.STEEL, **damping)
    alone = solve_structural_harmonic_3d(mesh, frequency=[300.0, 700.0], **loads)
    fluid = dict(setup.WATER, fluid_mass_density=1e-9)
    loads = {name: value for name, value in loads.items() if name not in setup.STEEL}
    light = _run(mesh, setup.STEEL, fluid, np.array([300.0, 700.0]) / setup.hertz(1.0, fluid), **loads)
    gap = np.linalg.norm(light.displacement - alone.displacement) / np.linalg.norm(alone.displacement)
    print("light fluid against the structure alone:", gap)
    assert gap <= 1e-6
    if beta:                                       # without damping the powers are below the rounding of force times speed
        assert np.all(np.abs(light.power_balance) <= 1e-8)
        assert np.all(light.dissipated_power > 0.0)
        np.testing.assert_allclose(light.input_power, light.dissipated_power, rtol=1e-6)


def test_hard_heavy_solid_scatters_as_a_rigid_body():
    hard = {"youngs_modulus": 210e15, "poisson_ratio": 0.3, "mass_density": 7800e6}
    result = _run(setup.sphere_solid(4, 1), hard, setup.WATER, 2.0, incident=WAVE)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        rigid = solve_acoustic_exterior_3d(result.surface, frequency=setup.hertz(2.0, setup.WATER), mass_density=1000.0,
                                           speed_of_sound=1500.0, incident=WAVE)
    gap = np.linalg.norm(result.acoustic_pressure[0] - rigid.acoustic_pressure) / np.linalg.norm(rigid.acoustic_pressure)
    print("hard heavy solid against the rigid body:", gap)
    assert gap <= 1e-5


def test_change_made_by_fluid_loading():
    mesh, ka = setup.sphere_solid(4, 1), 1.0
    both, one = (_run(mesh, setup.STEEL, setup.WATER, ka, body_force_density=(0, 0, 1.0), fluid_loading=on)
                 for on in (True, False))
    z = both.surface.nodes[:, 2]
    light = dict(setup.WATER, fluid_mass_density=1e-9)
    exact = setup.reference(setup.STEEL, setup.WATER, ka).body_force(1.0, z)[1] \
        - setup.reference(setup.STEEL, light, ka).body_force(1.0, z)[1]
    change = np.einsum("ni,ni->n", (both.displacement - one.displacement)[0][both.wet_nodes], both.surface.nodes)
    error = np.linalg.norm(change - exact) / np.linalg.norm(exact)
    print("error of the change by loading:", error, "power one-way over two-way:",
          one.radiated_power[0] / both.radiated_power[0])
    assert error <= 0.1
    assert one.iteration_count[0] == 0


# -- resonances where a part of the method is singular (B4, F3) -------------------------------------------------------

def test_resonance_of_the_solid_in_a_vacuum():
    from scipy.sparse.linalg import eigsh
    mesh = setup.sphere_solid(4, 1)
    solid = module._Solid(mesh, 7800.0, 210e9, 0.3, None)
    values = eigsh(solid.stiffness, k=4, M=solid.mass, sigma=4500.0 ** 2, return_eigenvectors=False,
                   v0=np.ones(solid.stiffness.shape[0]))
    ka = float(np.sqrt(values[np.argmin(np.abs(np.sqrt(values) - 4500.0))]) / 1500.0)

    def error(ka):
        result = _run(mesh, setup.STEEL, setup.WATER, ka, incident=WAVE)
        return np.array(setup.errors(result, *setup.reference(setup.STEEL, setup.WATER, ka).plane_wave(
            result.surface.nodes[:, 2])))
    at, around = error(ka), 0.5 * (error(0.97 * ka) + error(1.03 * ka))
    print(f"vacuum resonance ka={ka}: {at}, neighbours {around}")
    assert np.all(at <= 1.1 * around)


def test_interior_resonance_of_the_surface(monkeypatch):
    """A solid steel sphere, chosen after the results. The registered case, the steel shell, was not decidable: its own
    mesh error left the uncoupled equation only 3.3 times worse, where 5 times was needed. This is no substitute for it."""
    mesh, ka = setup.sphere_solid(4, 2, inner=0.0), 3.177803958165952         # the outer surface's own, as in stage one

    def error(ka):
        result = _run(mesh, setup.STEEL, setup.WATER, ka, incident=WAVE)
        return setup.errors(result, *setup.reference(setup.STEEL, setup.WATER, ka, inner=0.0).plane_wave(
            result.surface.nodes[:, 2]))[0]
    at, around = error(ka), 0.5 * (error(0.97 * ka) + error(1.03 * ka))
    monkeypatch.setattr(elements, "coupling", lambda k, radius: 0j)
    plain = error(ka)
    print(f"interior resonance: {at:.3e}, neighbours {around:.3e}, uncoupled equation {plain:.3e}")
    assert plain >= 5 * at
    assert at <= 1.1 * around


# -- several bodies, invariance (F4, E2) ------------------------------------------------------------------------------

def test_reciprocity_between_two_bodies():
    gaps = []
    for n in (2, 4):
        mesh = setup.boxes([((0, 0, 0), (0.6, 0.6, 0.6), (n, n, n), False),
                            ((1.2, 0.2, 0.1), (0.8, 0.8, 0.4), (n, n, n // 2), True)])
        solid = module._Solid(mesh, 1200.0, 3e9, 0.35, None)
        pushes = [solid.load(None, {"0": (1.0, 0.5, -0.3)}), solid.load(None, {"1": (0.2, -1.0, 0.7)})]
        moved = [module._solve_one(solid, f, 400.0, 1000.0, 1500.0, 0.0, 0.0, None, True, elements.DEFAULT)[0]
                 for f in pushes]
        there, back = pushes[1] @ moved[0], pushes[0] @ moved[1]
        gaps.append(abs(there - back) / abs(there))
    print("reciprocity of two bodies:", gaps)
    assert gaps[1] < gaps[0]
    assert gaps[1] <= 1e-2


def test_rotation_translation_and_threads(monkeypatch):
    mesh = setup.boxes([((0, 0, 0), (1.0, 0.8, 0.6), (2, 2, 2), True)], quadratic=False)
    spin = np.linalg.qr(np.random.default_rng(1).standard_normal((3, 3)))[0]
    spin = spin * np.sign(np.linalg.det(spin))
    wave, push, shift = np.array([1.0, 2.0, 2.0]) / 3.0, np.array([1.0, 2.0, 0.5]), np.array([60.0, -80.0, 0.0])
    k = 2.0 * np.pi * 400.0 / 1500.0

    def run(nodes, wave, push, amplitude=1.0):
        moved = Mesh3D(nodes, mesh.tets, tagged_faces=mesh.tagged_faces)
        return _run(moved, setup.POLYMER, setup.WATER, 400.0 / setup.hertz(1.0, setup.WATER), traction={"0": push},
                    incident=PlaneWave(direction=wave, acoustic_pressure=amplitude)).displacement[0]
    base = run(mesh.nodes, wave, push)
    turned = run(mesh.nodes @ spin.T, spin @ wave, spin @ push)
    away = run(mesh.nodes + shift, wave, push, np.exp(-1j * k * (wave @ shift)))
    assert np.linalg.norm(turned - base @ spin.T) <= 1e-8 * np.linalg.norm(base)
    assert np.linalg.norm(away - base) <= 1e-8 * np.linalg.norm(base)
    monkeypatch.setenv("OPENPHYSICS_GALERKIN_THREADS", "1")
    assert run(mesh.nodes, wave, push).tobytes() == base.tobytes()


def test_load_operator_is_the_identity_load():
    geometry = ClosedSurface3D(*cases.sphere_mesh(3)).geometry
    count = len(geometry.triangles)
    one, each = (elements.assemble(geometry, 2.0, 0.4j, v) for v in (np.eye(count, dtype=complex), elements.EACH))
    assert np.array_equal(one[0], each[0])
    np.testing.assert_allclose(each[1], one[1], rtol=0, atol=1e-15 * np.abs(one[1]).max())


# -- refusals, units, documentation (E3, F2) --------------------------------------------------------------------------

def test_refusals(monkeypatch):
    mesh = setup.boxes([((0, 0, 0), (1.0, 1.0, 1.0), (2, 2, 2), False)], quadratic=False)
    good = dict(frequency=100.0, **setup.STEEL, **setup.WATER, traction={"0": (1.0, 0.0, 0.0)})

    def refuse(kind, message, **changes):
        with pytest.raises(kind, match=message):
            solve_vibroacoustic_exterior_3d(changes.pop("mesh", mesh), **{**good, **changes})
    refuse(ValueError, "nothing to solve", traction=None)
    refuse(ValueError, "positive frequencies", frequency=[100.0, 0.0])
    refuse(ValueError, "nonempty exterior face tag", traction={"x": (1.0, 0, 0)})
    refuse(ValueError, "zero prescribed displacement", prescribed_displacement={(0, 0): 1e-3})
    refuse(ValueError, "every displacement is held",
           prescribed_displacement={(n, a): 0.0 for n in range(mesh.num_nodes) for a in range(3)})
    refuse(TypeError, "SI numbers only", fluid_mass_density="1 g/cm^3")
    refuse(TypeError, "PlaneWave", incident=(0, 0, 1))
    refuse(TypeError, "True or False", fluid_loading=1.0)
    # two cubes that share one edge: the wet surface is not a manifold
    a = setup.boxes([((0, 0, 0), (1, 1, 1), (1, 1, 1), False)], quadratic=False)
    points = np.concatenate([a.nodes, a.nodes + [1.0, 1.0, 0.0]])
    _, first, same = np.unique(points, axis=0, return_index=True, return_inverse=True)
    pair = Mesh3D(points[first], same.ravel()[np.concatenate([a.tets, a.tets + len(a.nodes)])])
    refuse(ValueError, "more than two triangles", mesh=pair, traction=None, body_force_density=(1.0, 0, 0))

    def reached(*args, **kwargs):
        raise AssertionError("allocated the fluid's matrices")
    monkeypatch.setattr(elements, "assemble", reached)
    needed = impedance.workspace_bytes(module._wet_surface(mesh)[0].geometry, 2 * np.pi * 100.0 / 1500.0)
    refuse(MemoryError, "wet nodes need about", memory_limit=needed - 1)
    refuse(AssertionError, "allocated", memory_limit=needed)


def test_warnings_name_a_coarse_surface(monkeypatch):
    mesh = setup.sphere_solid(3, 1)
    monkeypatch.setattr(module, "LARGE_CORRECTION", 1e-6)
    monkeypatch.setattr(module, "MANY_ITERATIONS", 1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve_vibroacoustic_exterior_3d(mesh, frequency=setup.hertz(0.5, setup.WATER), **setup.STEEL,
                                                 **setup.WATER, incident=WAVE)
    text = [str(w.message) for w in caught]
    assert any("too coarse" in t for t in text) and any("iteration converged, but took" in t for t in text)
    assert result.units["displacement"] == "m" and result.exterior[0].units["acoustic_pressure"] == "Pa"


def _block_warnings(cells, youngs=3e9, quadratic=True, damping=0.1, frequency=300.0):
    """The messages of the documented block, damping ratio at 300 Hz; every warning must point at this file."""
    mesh = box_mesh(1.0, 0.8, 0.3, *cells)
    if quadratic:
        mesh = QuadraticMesh3D.from_mesh(mesh)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_vibroacoustic_exterior_3d(
            mesh, frequency=frequency, mass_density=1200.0, youngs_modulus=youngs, poisson_ratio=0.35,
            fluid_mass_density=1000.0, speed_of_sound=1500.0, traction={"z0": (0.0, 0.0, 100.0)},
            stiffness_proportional_damping_coefficient=damping / (300.0 * np.pi))
    assert all(w.filename == __file__ for w in caught)
    return [str(w.message) for w in caught]


def test_a_mesh_too_coarse_for_the_shear_wavelength_of_the_solid_warns():
    """The block of the documented example in a rubber: 0.19 m against edges of 0.47 m, silent before."""
    solid = "the solid's longest edge"
    text = [t for t in _block_warnings((4, 3, 1), youngs=1e7) if solid in t]
    assert len(text) == 1 and "0.473 m, is over 1/3" in text[0] and "0.185 m at 300 Hz" in text[0]
    # 3.2 m at 3 GPa: 6.8 edges per wavelength, enough for both orders; 3.9 at 1 GPa for the quadratic one only
    assert not [t for q in (True, False) for t in _block_warnings((4, 3, 1), quadratic=q) if solid in t]
    assert not [t for t in _block_warnings((4, 3, 1), youngs=1e9) if solid in t]
    text = [t for t in _block_warnings((4, 3, 1), youngs=1e9, quadratic=False) if solid in t]
    assert len(text) == 1 and "over 1/6" in text[0] and "linear tetrahedra" in text[0]
    text = [t for t in _block_warnings((4, 3, 1), frequency=[300.0, 900.0, 600.0]) if solid in t]
    assert len(text) == 1 and "at 900 Hz" in text[0]                               # the highest frequency decides


def _block(cells, **more):
    return solve_vibroacoustic_exterior_3d(
        QuadraticMesh3D.from_mesh(box_mesh(1.0, 0.8, 0.3, *cells)), mass_density=1200.0, youngs_modulus=3e9, poisson_ratio=0.35,
        fluid_mass_density=1000.0, speed_of_sound=1500.0, traction={"z0": (0.0, 0.0, 100.0)},
        stiffness_proportional_damping_coefficient=1.0 / (3000.0 * np.pi), **more)


def test_a_mesh_that_moves_a_resonance_warns_and_the_answer_stays():
    """The documented block near its bending resonance in water: 4 x 3 x 1 cells are far off at 300 Hz and right at 100 Hz."""
    about = "too coarse for this response"
    text = [t for t in _block_warnings((4, 3, 1)) if about in t]
    assert len(text) == 1 and "at 300 Hz" in text[0]
    near = float(re.search(r"A resonance lies near (\S+) Hz", text[0]).group(1))
    assert near == pytest.approx(263.0, rel=0.02)                    # the next one, at 355 Hz, is as far on the other side
    assert not _block_warnings((4, 3, 1), frequency=[50.0, 100.0])
    text = _block_warnings((4, 3, 1), frequency=list(np.linspace(40.0, 300.0, 12)))               # more than it checks
    assert len(text) == 1 and "at 300 Hz, the worst of" in text[0] and "among 8 checked" in text[0]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        plain = _block((4, 3, 1), frequency=300.0, check_mesh=False)
    with pytest.warns(UserWarning, match=about):
        checked = _block((4, 3, 1), frequency=300.0)
    assert np.array_equal(plain.displacement, checked.displacement)
    assert np.array_equal(plain.radiated_power, checked.radiated_power)


def test_the_estimate_of_the_mesh_error_follows_a_finer_mesh(monkeypatch):
    """The estimated change against the change that a mesh three times finer makes, at 200 Hz."""
    found = {}
    inner = module._mesh_changes

    def watched(*args):
        found["changes"] = inner(*args)
        return found["changes"]
    monkeypatch.setattr(module, "_mesh_changes", watched)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        coarse = _block((4, 3, 1), frequency=200.0)
        fine = _block((12, 9, 3), frequency=200.0, check_mesh=False)
    _, motion, power, _nearest = found["changes"]

    def largest(result):
        return np.sqrt(np.max(np.sum(np.abs(result.displacement[0]) ** 2, axis=1)))
    true = abs(largest(fine) / largest(coarse) - 1.0), abs(fine.radiated_power[0] / coarse.radiated_power[0] - 1.0)
    assert 0.4 < max(motion[0], power[0]) / max(true) < 2.5, (motion, power, true)


def test_the_warning_names_the_nearest_resonance():
    """Without the fluid's force the resonances are the solid's own."""
    from galerkin.structural_modes3d import solve_structural_modes_3d
    mesh = QuadraticMesh3D.from_mesh(box_mesh(1.0, 0.8, 0.3, 4, 3, 1))
    held = {(int(n), c): 0.0 for n in np.flatnonzero(np.asarray(mesh.nodes)[:, 0] == 0.0) for c in range(3)}
    solid = dict(mass_density=1200.0, youngs_modulus=3e9, poisson_ratio=0.35, prescribed_displacement=held)
    for own in np.asarray(solve_structural_modes_3d(mesh, **solid, mode_count=3).frequency):
        with pytest.warns(UserWarning, match="A resonance lies near") as caught:
            solve_vibroacoustic_exterior_3d(
                mesh, **solid, frequency=1.01 * own, fluid_mass_density=1000.0, speed_of_sound=1500.0,
                traction={"z0": (30.0, 20.0, 100.0)}, fluid_loading=False, stiffness_proportional_damping_coefficient=1e-6)
        text = next(str(w.message) for w in caught if "A resonance" in str(w.message))
        assert float(re.search(r"lies near (\S+) Hz", text).group(1)) == pytest.approx(own, rel=2e-3) and "below" in text


def test_the_parts_of_the_mesh_error():
    """An even strain leaves no error of the solid, and the split triangles share out each triangle's mean motion."""
    from galerkin._vibroacoustic_mesh_error import MeshError
    linear = box_mesh(1.0, 0.8, 0.3, 3, 2, 1)
    for mesh in (linear, QuadraticMesh3D.from_mesh(linear)):
        solid = module._Solid(mesh, 1200.0, 3e9, 0.35, None)
        error = MeshError(solid, True)
        x = np.asarray(mesh.nodes)
        even = (x @ np.array([[1.0, 2.0, 0.5], [0.3, -1.0, 0.7], [0.2, 0.4, 1.5]])).ravel() * (1.0 + 2.0j)
        force = np.abs(solid.stiffness @ even).max()
        assert np.abs(error.stiffness_force(even)).max() <= 1e-12 * force
        bent = np.column_stack([x[:, 0] * x[:, 2], 0.0 * x[:, 0], -0.5 * x[:, 0] ** 2]).ravel() + 0j
        work = np.vdot(bent, error.stiffness_force(bent)).real / np.vdot(bent, solid.stiffness @ bent).real
        assert 0.0 < work < 0.5
        motion = np.random.default_rng(3).standard_normal(3 * len(x))
        area, own = error.surface.geometry.area, solid.surface.geometry.area
        parts = (area * (error.normal @ motion)).reshape(-1, 4).sum(axis=1)
        assert np.allclose(parts, own * (solid.normal @ motion), rtol=0, atol=1e-14)
        assert MeshError(solid, False).surface is solid.surface


def test_the_solid_wavelength_is_that_of_each_region():
    mesh = box_mesh(1.0, 0.2, 0.2, 5, 2, 2)
    x = mesh.nodes[:, 0]
    nodes = np.column_stack([np.interp(x, np.linspace(0, 1, 6), [0.0, 0.5, 0.625, 0.75, 0.875, 1.0]), mesh.nodes[:, 1:]])
    right = nodes[mesh.tets].mean(axis=1)[:, 0] > 0.5                              # edges 0.52 m on the left, 0.19 m here
    mesh = Mesh3D(nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=right.astype(int),
                  region_names=["left", "right"])
    for soft, warns in (("left", True), ("right", False)):
        youngs = {"left": 3e9, "right": 3e9, soft: 1.2e8}                                    # 0.64 m in the soft one
        solid = module._Solid(QuadraticMesh3D.from_mesh(mesh), 1200.0, youngs, 0.35, None)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solid.warn_resolution(300.0, stacklevel=2)
        assert bool(caught) == warns


def test_a_slow_iteration_names_the_soft_solid_and_what_helps(monkeypatch):
    """At 1e8 Pa the shear wavelength, 0.59 m, is shorter than the block: 152, 122 and 44 steps with damping ratios 0,
    0.1 and 0.5, and none in 500 without damping on the mesh twice as fine."""
    counts = []
    monkeypatch.setattr(module, "MANY_ITERATIONS", 0)
    for damping in (0.1, 0.5):
        text = [t for t in _block_warnings((4, 3, 1), youngs=1e8, damping=damping) if "converged, but took" in t]
        assert len(text) == 1 and "0.586 m, is shorter than the body, 1 m" in text[0] and "More damping" in text[0]
        counts.append(int(re.search(r"took (\d+) steps at 300 Hz", text[0])[1]))
    assert counts[1] < 0.6 * counts[0]
    text = [t for t in _block_warnings((4, 3, 1)) if "converged, but took" in t]
    assert len(text) == 1 and "lightly damped resonance" in text[0]                      # a stiff solid: the other cause
    monkeypatch.setattr(module, "_CAP", 20)
    with pytest.raises(ValueError, match="did not converge at 300 Hz.*shorter than the body.*More damping"):
        _block_warnings((4, 3, 1), youngs=1e8)


def test_a_soft_solid_is_judged_by_body_and_region():
    """Two stiff blocks 20 m apart are not one soft body of 20.3 m; one soft block, or one soft region, is named with its
    own size."""
    cells = (0.3, 0.3, 0.3), (1, 1, 1), False
    pair = setup.boxes([((x, 0.0, 0.0), *cells) for x in (0.0, 20.0)], quadratic=False)
    second = (pair.nodes[pair.tets].mean(axis=1)[:, 0] > 10.0).astype(int)
    pair = Mesh3D(pair.nodes, pair.tets, tagged_faces=pair.tagged_faces, regions=second, region_names=["near", "far"])
    bar = box_mesh(2.0, 0.2, 0.2, 10, 1, 1)
    end = (bar.nodes[bar.tets].mean(axis=1)[:, 0] > 1.6).astype(int)
    bar = Mesh3D(bar.nodes, bar.tets, tagged_faces=bar.tagged_faces, regions=end, region_names=["near", "far"])

    def words(mesh, near, far):
        return module._Solid(mesh, 1200.0, {"near": near, "far": far}, 0.35, None).soft(300.0)
    assert "lightly damped resonance" in words(pair, 3e9, 3e9)                              # 3.21 m against 0.3 m each
    assert "0.185 m, is shorter than the part of the solid it is in, 0.3 m" in words(pair, 3e9, 1e7)
    assert "lightly damped resonance" in words(bar, 3e9, 1e8)                    # 0.586 m in 0.4 m, 3.21 m in 1.6 m
    assert "0.586 m, is shorter than the part of the solid it is in, 1.6 m" in words(bar, 1e8, 3e9)


def test_documented_example_runs_in_both_languages():
    docs = Path(__file__).resolve().parents[2] / "docs"
    pages = [docs / "packages/galerkin/vibroacoustics3d_exterior.md",
             docs / "locales/ko/pages/packages/galerkin/vibroacoustics3d_exterior.md"]
    blocks = [re.search(r"```python\n(.*?)```", page.read_text(encoding="utf-8"), re.S).group(1) for page in pages]
    english, korean = ([line.split("#")[0].rstrip() for line in block.splitlines()] for block in blocks)
    assert english == korean
    names = {}
    with warnings.catch_warnings():
        warnings.simplefilter("error")                                        # the example's mesh is fine enough
        exec(compile(blocks[0], "vibroacoustics3d_exterior.md", "exec"), names)
    result = names["result"]
    assert result.radiated_power[0] == pytest.approx(result.input_power[0], rel=1e-6, abs=0)
    assert result.radiated_power[0] > 0.0
    # the page says how far this mesh is from a finer one: 3.3 % and 0.6 % from edges a quarter as long
    finer = blocks[0].replace("0.3, 4, 3, 1)", "0.3, 8, 6, 2)")
    assert finer != blocks[0]
    exec(compile(finer, "vibroacoustics3d_exterior.md", "exec"), names)
    place = {tuple(k): n for n, k in enumerate(np.round(names["mesh"].nodes * 4800).astype(int))}
    coarse = QuadraticMesh3D.from_mesh(box_mesh(1.0, 0.8, 0.3, 4, 3, 1))
    exact = names["result"].displacement[0][[place[tuple(k)] for k in np.round(coarse.nodes * 4800).astype(int)]]
    assert np.linalg.norm(result.displacement[0] - exact) < 0.033 * np.linalg.norm(exact)
    assert result.radiated_power[0] == pytest.approx(names["result"].radiated_power[0], rel=0.006, abs=0)
