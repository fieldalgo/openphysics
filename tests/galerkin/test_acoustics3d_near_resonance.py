# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The pressure in a long duct beside an undamped resonance, where the rounding of the assembled stiffness moves the
resonance itself.

The reference is a dense solve written here in extended precision from the nodes of the linear tetrahedra.
"""
import numpy as np
import pytest
import scipy.linalg

from galerkin import acoustics3d
from galerkin.acoustics3d import PMLBox, solve_acoustic_pressure_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

EXTENDED = np.longdouble
DENSITY, SPEED, CELLS = 1.2, 343.0, 12


def solve(matrix, rhs):
    a = np.column_stack([matrix, rhs])
    n = len(a)
    for k in range(n):
        i = k + int(np.argmax(np.abs(a[k:, k])))
        a[[k, i]] = a[[i, k]]
        a[k + 1:] -= np.outer(a[k + 1:, k] / a[k, k], a[k])
    x = np.zeros(n, dtype=EXTENDED)
    for k in range(n - 1, -1, -1):
        x[k] = (a[k, n] - a[k, k + 1:n] @ x[k + 1:]) / a[k, k]
    return x


class Duct:
    """A duct 1 m long and 1/ratio wide, 1 Pa at its start and rigid elsewhere; askew: turned out of the axes."""

    def __init__(self, ratio, askew=False):
        self.mesh = box_mesh(1.0, 1 / ratio, 1 / ratio, CELLS, 1, 1)
        along = self.mesh.nodes[:, 0]
        if askew:
            turn = np.linalg.qr(np.random.default_rng(5).normal(size=(3, 3)))[0]
            turn[:, 0] *= np.sign(np.linalg.det(turn))
            self.mesh = Mesh3D(self.mesh.nodes @ turn.T + [0.3, -0.2, 0.1], self.mesh.tets, tagged_faces=self.mesh.tagged_faces)
        n = self.mesh.num_nodes
        self.stiffness, self.mass = (np.zeros((n, n), dtype=EXTENDED) for _ in range(2))
        self.elements = []
        for tet in self.mesh.tets:
            x = self.mesh.nodes[tet].astype(EXTENDED)
            a, b, c = x[1:] - x[0]
            det = a @ np.cross(b, c)
            g = np.array([np.cross(b, c), np.cross(c, a), np.cross(a, b)]) / det
            g = np.vstack([-g.sum(axis=0), g])
            volume = abs(det) / 6
            self.elements.append((tet, volume / EXTENDED(DENSITY) * g, g))
            self.stiffness[np.ix_(tet, tet)] += volume / EXTENDED(DENSITY) * (g @ g.T)
            self.mass[np.ix_(tet, tet)] += volume / (EXTENDED(DENSITY) * EXTENDED(SPEED) ** 2) / 20 * (np.ones((4, 4)) + np.eye(4))
        self.along = along
        self.free = np.flatnonzero(along > 0)
        self.held = np.where(along == 0, EXTENDED(1), EXTENDED(0))

    def pressure(self, frequency):
        operator = self.stiffness - EXTENDED(2 * np.pi * frequency) ** 2 * self.mass
        p = self.held.copy()
        p[self.free] = solve(operator[np.ix_(self.free, self.free)], -(operator @ p)[self.free])
        for _ in range(4):               # the assembled matrix is not exact enough in extended precision either
            left = -EXTENDED(2 * np.pi * frequency) ** 2 * (self.mass @ p) + self.forces(p)
            p[self.free] -= solve(operator[np.ix_(self.free, self.free)], left[self.free])
        return p

    def forces(self, p):
        """The stiffness times p, from the gradients of the pressure differences in each element."""
        out = np.zeros(len(p), dtype=EXTENDED)
        for tet, weighted, g in self.elements:
            out[tet] += weighted @ (g.T @ (p[tet] - p[tet[0]]))
        return out

    def resonance(self):
        k, m = (a[np.ix_(self.free, self.free)] for a in (self.stiffness, self.mass))
        x = np.sin(np.pi / 2 * self.along[self.free]).astype(EXTENDED)
        value = x @ k @ x / (x @ m @ x)
        for _ in range(4):
            x = solve(k - value * (1 - EXTENDED(1e-4)) * m, m @ x)
            x = x / np.abs(x).max()
            full = np.zeros(len(self.along), dtype=EXTENDED)
            full[self.free] = x
            value = x @ self.forces(full)[self.free] / (x @ m @ x)
        return float(np.sqrt(value) / (2 * np.pi))


@pytest.mark.skipif(np.finfo(EXTENDED).eps > 1e-18, reason="needs 80-bit extended precision")
@pytest.mark.parametrize("ratio, askew", [(300, False), (1000, False), (1000, True), (3000, True)])
def test_the_pressure_beside_a_resonance_is_right(ratio, askew, monkeypatch):
    kept, original = [], acoustics3d._corrected_pressure

    def corrected(*arguments):
        kept.append(original(*arguments)[1])
        return original(*arguments)
    monkeypatch.setattr(acoustics3d, "_corrected_pressure", corrected)
    duct = Duct(ratio, askew)
    first = duct.resonance()
    for distance in (-1e-5, 1e-6, -1e-7):
        frequency = first * (1 + distance)
        found = solve_acoustic_pressure_3d(duct.mesh, frequency=frequency, mass_density=DENSITY, speed_of_sound=SPEED,
                                           prescribed_acoustic_pressure={"x0": 1.0}).acoustic_pressure
        expected = duct.pressure(frequency)
        error = np.abs(found - expected).max() / np.abs(expected).max()
        assert error <= 1e-6 and (kept[-1] == 0 or error <= 10 * kept[-1])


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("extra", [{}, {"specific_acoustic_impedance": {"x1": 400.0 + 100.0j}},
                                   {"pml": PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(0.75, 0.3, 0.3),
                                                  pml_thickness={"x1": 0.25}, pml_absorption_rate={"x1": 3000.0})}])
def test_a_right_solution_is_returned_as_solved(order, extra, monkeypatch):
    mesh = box_mesh(1.0, 0.3, 0.3, 8, 3, 3)
    mesh = mesh if order == 1 else QuadraticMesh3D(mesh)
    inputs = dict(frequency=120.0, mass_density=DENSITY, speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0}, **extra)
    pressure = solve_acoustic_pressure_3d(mesh, **inputs).acoustic_pressure
    monkeypatch.setattr(acoustics3d, "_corrected_pressure", lambda solved, *a: (solved, 0.0))
    assert np.array_equal(pressure, solve_acoustic_pressure_3d(mesh, **inputs).acoustic_pressure)


@pytest.mark.parametrize("order", [1, 2])
def test_both_products_are_those_of_the_matrix(order):
    from galerkin.acoustics3d import _Differences, _Gradients, _matrices, _space
    mesh = box_mesh(1.0, 0.8, 0.7, 2, 2, 2)
    linear, quad, _ = _space(mesh if order == 1 else QuadraticMesh3D(mesh))
    random = np.random.default_rng(0)
    density = random.uniform(1.0, 5.0, linear.num_tets)
    stiffness, _mass = _matrices(linear, quad, density, np.full(linear.num_tets, SPEED))
    n = stiffness.shape[0]
    p = random.normal(size=n) + 1j * random.normal(size=n)
    expected = stiffness @ p
    for product in (_Differences(stiffness), _Gradients(linear, quad, 1 / density)):
        assert np.abs(product(p) - expected).max() <= 1e-13 * np.abs(expected).max()
        assert product.cancellation(p) >= 1


@pytest.mark.parametrize("order", [1, 2])
def test_the_products_know_the_density_in_an_absorber(order, monkeypatch):
    """With the gas density in the foam the correction would ask for more, and change a right answer."""
    from galerkin.porous_acoustics import DelanyBazleyMiki
    mesh = box_mesh(1.0, 0.3, 0.3, 8, 3, 3)
    foam = (mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 0.6).astype(int)
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=foam, region_names=["air", "foam"])
    mesh = mesh if order == 1 else QuadraticMesh3D(mesh)
    inputs = dict(frequency=120.0, mass_density=DENSITY, speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0},
                  porous_regions={"foam": DelanyBazleyMiki(airflow_resistivity=1e4)})
    pressure = solve_acoustic_pressure_3d(mesh, **inputs).acoustic_pressure
    monkeypatch.setattr(acoustics3d, "_corrected_pressure", lambda solved, *a: (solved, 0.0))
    assert np.array_equal(pressure, solve_acoustic_pressure_3d(mesh, **inputs).acoustic_pressure)


def test_the_refusal_far_below_every_resonance_does_not_blame_one(monkeypatch):
    monkeypatch.setattr(acoustics3d, "_corrected_pressure", lambda solved, *a: (solved, 1e-4))
    mesh = box_mesh(1.0, 1e-3, 1e-3, 12, 1, 1)
    layer = PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(0.75, 1e-3, 1e-3), pml_thickness={"x1": 0.25},
                   pml_absorption_rate={"x1": 3000.0})
    inputs = dict(mass_density=DENSITY, speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0})
    with pytest.raises(ValueError, match="the wavelength is 343 times the length of this long, thin mesh"):
        solve_acoustic_pressure_3d(mesh, frequency=1.0, pml=layer, **inputs)
    for more in (dict(frequency=343.0, pml=layer), dict(frequency=1.0)):
        with pytest.raises(ValueError, match="too close to a resonance of the cavity"):
            solve_acoustic_pressure_3d(mesh, **more, **inputs)


def test_a_frequency_that_cannot_be_resolved_is_refused():
    duct = Duct(1000)
    with pytest.raises(ValueError, match="singular acoustic system"):
        solve_acoustic_pressure_3d(duct.mesh, frequency=duct.resonance() * (1 + 1e-14), mass_density=DENSITY,
                                   speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0})


# ----------------------------------------------------------------------------- thin layers inside, and moving frames

@pytest.mark.skipif(np.finfo(EXTENDED).eps > 1e-18, reason="needs 80-bit extended precision")
@pytest.mark.parametrize("impedance", [1500j, -40000j])
def test_the_pressure_with_a_layer_inside_is_right_beside_a_resonance(impedance):
    """Against a dense solve in extended precision of the duct cut in two, with the layer's term written in the pressures."""
    duct = Duct(1000, askew=True)
    mesh = duct.mesh
    faces, count = mesh.faces()
    faces = faces[count == 2]
    faces = faces[np.all(np.abs(duct.along[faces] - 0.5) < 1e-9, axis=1)]
    p = mesh.nodes[faces]
    ahead = mesh.nodes[duct.along == 1].mean(axis=0) - mesh.nodes[duct.along == 0].mean(axis=0)
    back = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]) @ ahead < 0
    faces[back] = faces[back][:, [0, 2, 1]]
    layered = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, interior_faces={"layer": faces})
    inputs = dict(mass_density=DENSITY, speed_of_sound=SPEED, prescribed_acoustic_pressure={"x0": 1.0}, interior_impedances={"layer": impedance})
    first = solve_acoustic_pressure_3d(layered, frequency=50.0, **inputs)
    one, two = first.interior_impedance_faces["layer"]
    n = len(first.acoustic_pressure)
    along = duct.along[first.node_origin]
    stiffness, mass, layer = (np.zeros((n, n), dtype=EXTENDED) for _ in range(3))
    for cell, (_tet, weighted, g) in zip(first.cells, duct.elements):
        stiffness[np.ix_(cell, cell)] += weighted @ g.T
        mass[np.ix_(cell, cell)] += np.linalg.norm(weighted[0]) / np.linalg.norm(g[0]) * EXTENDED(DENSITY) / (
            EXTENDED(DENSITY) * EXTENDED(SPEED) ** 2) / 20 * (np.ones((4, 4)) + np.eye(4))
    for a, b in zip(one, two):
        x = mesh.nodes[first.node_origin[a]].astype(EXTENDED)
        c = np.cross(x[1] - x[0], x[2] - x[0])
        block = np.sqrt(c @ c) / 2 / 12 * (np.ones((3, 3)) + np.eye(3))
        for rows, columns, sign in ((a, a, 1), (b, b, 1), (a, b, -1), (b, a, -1)):
            layer[np.ix_(rows, columns)] += sign * block
    free, held = np.flatnonzero(along > 0), np.where(along == 0, EXTENDED(1), EXTENDED(0))
    by = 1 / EXTENDED((1j * impedance).real)                             # -1j w / Z = -w / (1j Z) * (1j)^2: real for a reactance
    everything = [(cell, weighted, g) for cell, (_tet, weighted, g) in zip(first.cells, duct.elements)]

    def operator(w):
        return stiffness - w ** 2 * mass + w * by * layer

    def left(p, w):
        out = -w ** 2 * (mass @ p) + w * by * (layer @ p)
        for cell, weighted, g in everything:
            out[cell] += weighted @ (g.T @ (p[cell] - p[cell[0]]))
        return out

    def pressure(w):
        p, matrix = held.copy(), operator(w)[np.ix_(free, free)]
        for _ in range(6):
            p[free] -= solve(matrix, left(p, w)[free])
        return p
    # the resonance nearest to 100 Hz: from the pencil in (p, w p) in double precision, then by inverse and Newton steps in extended
    k, m, b = (block[np.ix_(free, free)].astype(float) for block in (stiffness, mass, by * layer))
    zero, same = np.zeros_like(m), np.eye(len(m))
    values = scipy.linalg.eigvals(np.block([[zero, same], [k, b]]), np.block([[same, zero], [zero, m]]))
    nearest = int(np.argmin(np.abs(values - 2 * np.pi * 100)))
    w = EXTENDED(values[nearest].real)
    full = np.zeros(n, dtype=EXTENDED)
    x = solve(operator(w)[np.ix_(free, free)], np.ones(len(free), dtype=EXTENDED))
    full[free] = x / np.abs(x).max()
    for _ in range(4):
        w -= full @ left(full, w) / (full @ ((-2 * w * mass + by * layer) @ full))
    for distance in (1e-6, -1e-7):
        frequency = float(w / (2 * np.pi)) * (1 + distance)
        found = solve_acoustic_pressure_3d(layered, frequency=frequency, **inputs)
        expected = pressure(EXTENDED(2 * np.pi * frequency))
        assert np.abs(found.acoustic_pressure - expected).max() <= 1e-6 * np.abs(expected).max()


@pytest.mark.parametrize("start, modulus, band, steps, field", [
    (0.9, 4e7, (150.0, 200.0), 12, 0), (0.1, 6e5, (28.0, 45.0), 9, 1)])
def test_an_almost_lossless_moving_frame_gives_one_answer_however_the_mesh_lies(start, modulus, band, steps, field, monkeypatch):
    """At the largest pressure of a short slab, and at the largest displacement of one that fills most of the duct, where the
    rounding of the frame's own assembled stiffness moves the resonance."""
    from galerkin.porous_acoustics import JohnsonChampouxAllard, MovingFrame
    width = 1 / 3000
    turn = np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)))[0]
    turn[:, 0] *= np.sign(np.linalg.det(turn))
    box = box_mesh(1.0, width, width, 10, 1, 1)
    foam = (box.nodes[box.tets].mean(axis=1)[:, 0] > start).astype(int)
    tags = {tag: faces for tag, faces in box.tagged_faces.items() if tag in ("x0", "x1")}
    for tag in ("y0", "y1", "z0", "z1"):
        faces = box.tagged_faces[tag]
        deep = box.nodes[faces][:, :, 0].mean(axis=1) > start
        tags |= {f"{tag}:gas": faces[~deep], f"{tag}:foam": faces[deep]}
    absorber = JohnsonChampouxAllard(porosity=0.9, airflow_resistivity=0.01, tortuosity=1.1, viscous_characteristic_length=0.1,
                                     thermal_characteristic_length=0.2, dynamic_viscosity=1.84e-5, thermal_conductivity=0.026,
                                     specific_heat_capacity=1005.0, ambient_temperature=293.0)
    inputs = dict(mass_density=DENSITY, speed_of_sound=SPEED, outward_normal_velocity={"x0": 1.0}, bonded_walls=("x1",),
                  sliding_walls=tuple(tag for tag in tags if tag.endswith(":foam")), porous_regions={"foam": MovingFrame(
                      absorber=absorber, frame_mass_density=50.0, frame_youngs_modulus=modulus, poisson_ratio=0.3, mechanical_loss_factor=0.0)})
    straight, turned = (QuadraticMesh3D(Mesh3D(nodes, box.tets, regions=foam, region_names=["gas", "foam"], tagged_faces=tags))
                        for nodes in (box.nodes, box.nodes @ turn.T))

    def answer(mesh, frequency):
        r = solve_acoustic_pressure_3d(mesh, frequency=frequency, **inputs)
        return r.acoustic_pressure, r.frame_displacement
    low, high = band
    for _ in range(steps):                                               # towards the largest response
        trial = np.linspace(low, high, 7)
        best = int(np.argmax([np.nanmax(np.abs(answer(straight, f)[field])) for f in trial]))
        low, high = trial[max(best - 1, 0)], trial[min(best + 1, 6)]
    peak = (low + high) / 2

    def spread():
        (p, u), (q, v) = answer(straight, peak), answer(turned, peak)
        on = ~np.isnan(u[:, 0])
        return max(np.abs(p - q).max() / np.abs(p).max(), np.abs(u[on] - v[on] @ turn).max() / np.abs(u[on]).max())
    now = spread()
    monkeypatch.setattr(acoustics3d, "_corrected", lambda solved, *a: (solved, 0.0))
    assert now <= 1e-7 < spread()


def test_the_elastic_forces_of_a_frame_come_from_differences():
    """Those of the assembled matrix, except that a frame that moves as a whole has none: there the matrix leaves its rounding."""
    from galerkin._moving_frame3d import Frames
    turn = np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)))[0]
    box = box_mesh(1.0, 1e-3, 1e-3, 6, 1, 1)
    mesh = Mesh3D(box.nodes @ turn.T, box.tets)
    cells = QuadraticMesh3D(mesh).tets
    frames = Frames(mesh, cells, int(cells.max()) + 1, 100.0, [(np.arange(len(cells)), 50.0, 1.0, 3e5 - 2e3j, 2e5 - 1e3j)], [], [])
    assembled = frames.own + frames.inert
    rng = np.random.default_rng(1)
    u = rng.normal(size=3 * frames.count) + 1j * rng.normal(size=3 * frames.count)
    forces = frames.strains(u)
    assert np.abs(forces - assembled @ u).max() <= 1e-13 * np.abs(forces).max()
    whole = np.ones(3 * frames.count)
    assert not np.any(frames.strains(whole)) and np.any(assembled @ whole)
    assert frames.strains.cancellation(u) >= 1


def test_a_wrong_displacement_alone_is_corrected():
    """Fields are judged one by one: here the second is off by 1e-3 of itself and 1e-12 of the first."""
    y, exact = np.array([1.0, 1.001e-9], dtype=complex), np.array([1.0, 1e-9])
    fields = tuple(((lambda v, k=k: v[k:k + 1]), lambda v: 1.0) for k in range(2))
    parts = (lambda v: np.array([v[0], 0]), lambda v: np.array([0, v[1]]))
    found, left = acoustics3d._corrected(y, lambda r: r, np.zeros(2, dtype=complex), np.arange(2), parts, lambda v: 0 * v, exact, fields)
    assert abs(found[1] - exact[1]) <= 1e-12 * exact[1] and left <= 1e-12
