# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Rounding of the harmonic and transient solves of slender bodies: corrected against the element stresses where the
assembled forces do not balance, and only there.

The reference is written here: elastic forces from the element strains, with displacements relative to each element's
first vertex, and every linear solve refined with its factor until it stops changing.
"""
import itertools

import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import _elasticity3d, structural_harmonic3d
from galerkin._solid_operators3d import SolidOperators
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.structural_transient3d import solve_structural_transient_3d

E, NU, RHO, WEIGHT = 2.1e11, 0.3, 7850.0, 7.7e4


class Bar:
    """A steel cantilever 1 m long under its own weight: 40 cells of six tetrahedra, length/thickness ``ratio``."""

    def __init__(self, ratio, mass_damping=0.0, stiffness_damping=0.0, supported=True):
        square = np.array([(b, c) for b in (0.0, 1.0) for c in (0.0, 1.0)]) / ratio
        nodes = np.array([(x, *corner) for x in np.linspace(0, 1, 41) for corner in square])
        tets = []
        for i, order in itertools.product(range(40), itertools.permutations(range(3))):
            step, tet = [0, 0, 0], [4 * i]
            for axis in order:
                step[axis] = 1
                tet.append(4 * (i + step[0]) + 2 * step[1] + step[2])
            if np.linalg.det(nodes[tet[1:]] - nodes[tet[0]]) < 0:
                tet[1], tet[2] = tet[2], tet[1]
            tets.append(tet)
        self.mesh = Mesh3D(nodes=nodes, tets=np.array(tets))
        self.omega = 3.516 / ratio * np.sqrt(E / RHO / 12)                 # of the beam's first bending mode, rad/s
        self.alpha, self.beta = 2 * mass_damping * self.omega, 2 * stiffness_damping / self.omega
        held = np.flatnonzero(nodes[:, 0] == 0) if supported else []
        self.free = np.setdiff1d(np.arange(3 * len(nodes)), [3 * n + c for n in held for c in range(3)])
        self.inputs = dict(youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, body_force_density=[0, 0, -WEIGHT],
                           prescribed_displacement={(int(n), c): 0.0 for n in held for c in range(3)},
                           mass_proportional_damping_coefficient=self.alpha,
                           stiffness_proportional_damping_coefficient=self.beta)
        corners = nodes[tets]
        self.tets = np.array(tets)
        inverse = np.linalg.inv(corners[:, 1:] - corners[:, :1])                 # row i: x_i - x_0; gradients in columns
        self.gradients = np.concatenate([-inverse.sum(axis=2, keepdims=True), inverse], axis=2).transpose(0, 2, 1)
        self.volumes = np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1])) / 6
        self.load = np.zeros((len(nodes), 3))
        np.add.at(self.load[:, 2], self.tets, -WEIGHT * self.volumes[:, None] / 4)
        self.load = self.load.ravel()[self.free]
        lumps = np.einsum("t,ab->tab", RHO * self.volumes / 20, np.ones((4, 4)) + np.eye(4))
        self.mass = self._matrix(np.einsum("tab,ij->taibj", lumps, np.eye(3)))
        g, v = self.gradients, self.volumes
        lame, shear = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
        self.moduli = lame, shear
        self.stiffness = self._matrix(np.einsum("t,tai,tbj->taibj", lame * v, g, g) + np.einsum("t,taj,tbi->taibj", shear * v, g, g)
                                      + np.einsum("t,tak,tbk,ij->taibj", shear * v, g, g, np.eye(3)))

    def _matrix(self, blocks):
        from scipy.sparse import coo_matrix
        dofs = (3 * self.tets[:, :, None] + np.arange(3)).reshape(len(self.tets), 12)
        rows, columns = np.repeat(dofs, 12, axis=1).ravel(), np.tile(dofs, 12).ravel()
        n = 3 * self.mesh.num_nodes
        return coo_matrix((blocks.ravel(), (rows, columns)), shape=(n, n)).tocsr()[self.free][:, self.free]

    def elastic(self, x):
        u = np.zeros(3 * self.mesh.num_nodes, dtype=x.dtype)
        u[self.free] = x
        local = u.reshape(-1, 3)[self.tets]
        slope = np.einsum("tai,taj->tij", local - local[:, :1], self.gradients)
        lame, shear = self.moduli
        stress = shear * (slope + slope.transpose(0, 2, 1)) + lame * np.trace(slope, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        force = np.zeros((self.mesh.num_nodes, 3), dtype=x.dtype)
        np.add.at(force, self.tets, np.einsum("t,tij,taj->tai", self.volumes, stress, self.gradients))
        return force.ravel()[self.free]

    def solve(self, a, b, rhs):
        """(a M + b K) x = rhs, refined."""
        factor = splu((a * self.mass + b * self.stiffness).tocsc())

        def refined(rhs):
            x = factor.solve(rhs)
            for _ in range(8):
                x = x + factor.solve(rhs - a * (self.mass @ x) - b * self.elastic(x))
            return x
        return refined if rhs is None else refined(rhs)

    def path(self, dt, steps):
        """The displacement, velocity and acceleration of the average-acceleration rule from rest, (steps + 1, dofs)."""
        h = dt / 2
        solve = self.solve(1 + h * self.alpha, h * h + h * self.beta, None)
        u, v = np.zeros(len(self.free)), np.zeros(len(self.free))
        a = self.solve(1.0, 0.0, self.load)
        rows = [(u, v, a)]
        for _ in range(steps):
            middle = solve(self.mass @ v + h * (self.load - self.elastic(u)))
            u, v, a = u + dt * middle, 2 * middle - v, 4 * (middle - v) / dt - a
            rows.append((u, v, a))
        return [np.array(field) for field in zip(*rows)]


class QuadraticBar(Bar):
    """The same bar on ten-node tetrahedra: vertices, then the middles of the edges 01, 12, 20, 03, 13, 23."""
    EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))

    def __init__(self, ratio, mass_damping=0.0, stiffness_damping=0.0):
        super().__init__(ratio, mass_damping, stiffness_damping)
        self.mesh = QuadraticMesh3D(self.mesh)
        self.tets = np.asarray(self.mesh.tets)
        held = np.flatnonzero(self.mesh.nodes[:, 0] == 0)
        self.free = np.setdiff1d(np.arange(3 * self.mesh.num_nodes), [3 * n + c for n in held for c in range(3)])
        self.inputs["prescribed_displacement"] = {(int(n), c): 0.0 for n in held for c in range(3)}
        corner = (5 + 3 * np.sqrt(5)) / 20
        self.slopes = np.einsum("qak,tkj->tqaj", [self.shape((1 - corner) / 3 + np.eye(4)[q] * (4 * corner - 1) / 3)[1] for q in range(4)],
                                self.gradients)
        x, w = np.polynomial.legendre.leggauss(4)
        x, w, shapes = (x + 1) / 2, w / 2, np.zeros((10, 10))
        for (a, wa), (b, wb), (c, wc) in itertools.product(zip(x, w), repeat=3):            # the cube folded onto the tetrahedron
            point = np.array([a, (1 - a) * b, (1 - a) * (1 - b) * c])
            values = self.shape(np.r_[1 - point.sum(), point])[0]
            shapes += 6 * wa * wb * wc * (1 - a) ** 2 * (1 - b) * np.outer(values, values)
        self.load = np.zeros((self.mesh.num_nodes, 3))
        np.add.at(self.load[:, 2], self.tets, -WEIGHT * np.outer(self.volumes, shapes.sum(axis=1)))
        self.load = self.load.ravel()[self.free]
        self.mass = self._matrix(np.einsum("t,ab,ij->taibj", RHO * self.volumes, shapes, np.eye(3)))
        lame, shear = self.moduli
        g, v = self.slopes, self.volumes / 4
        self.stiffness = self._matrix(np.einsum("t,tqai,tqbj->taibj", lame * v, g, g) + np.einsum("t,tqaj,tqbi->taibj", shear * v, g, g)
                                      + np.einsum("t,tqak,tqbk,ij->taibj", shear * v, g, g, np.eye(3)))

    def shape(self, at):
        """(10,) values and (10, 4) derivatives by the barycentric coordinates."""
        edges = np.array(self.EDGES)
        slope = np.zeros((10, 4))
        slope[range(4), range(4)] = 4 * at - 1
        for k, (i, j) in enumerate(edges):
            slope[4 + k, i], slope[4 + k, j] = 4 * at[j], 4 * at[i]
        return np.r_[at * (2 * at - 1), 4 * at[edges[:, 0]] * at[edges[:, 1]]], slope

    def _matrix(self, blocks):
        from scipy.sparse import coo_matrix
        nodes = blocks.shape[1]
        if nodes == 4:
            return super()._matrix(blocks)
        dofs = (3 * self.tets[:, :, None] + np.arange(3)).reshape(len(self.tets), 30)
        rows, columns = np.repeat(dofs, 30, axis=1).ravel(), np.tile(dofs, 30).ravel()
        n = 3 * self.mesh.num_nodes
        return coo_matrix((blocks.ravel(), (rows, columns)), shape=(n, n)).tocsr()[self.free][:, self.free]

    def elastic(self, x):
        u = np.zeros(3 * self.mesh.num_nodes, dtype=x.dtype)
        u[self.free] = x
        local = u.reshape(-1, 3)[self.tets]
        slope = np.einsum("tai,tqaj->tqij", local - local[:, :1], self.slopes)
        lame, shear = self.moduli
        stress = shear * (slope + slope.swapaxes(2, 3)) + lame * np.trace(slope, axis1=2, axis2=3)[..., None, None] * np.eye(3)
        force = np.zeros((self.mesh.num_nodes, 3), dtype=x.dtype)
        np.add.at(force, self.tets, np.einsum("t,tqij,tqaj->tai", self.volumes / 4, stress, self.slopes))
        return force.ravel()[self.free]


def apart(found, expected):
    return np.abs(found - expected).max() / np.abs(expected).max()


@pytest.mark.parametrize("ratio", [2000, 5000])
def test_a_slender_bar_at_0_hz_is_the_static_solve(ratio):
    bar = Bar(ratio)
    static = {k: v for k, v in bar.inputs.items() if "damping" not in k and k != "mass_density"}
    expected = solve_elasticity_3d(bar.mesh, **static).displacement
    result = solve_structural_harmonic_3d(bar.mesh, frequency=[0.0], **bar.inputs)
    assert apart(result.displacement[0], expected) <= 1e-9
    assert len(result.rounding_correction) == 1 and max(result.rounding_correction[0]) <= 1e-8
    solid = SolidOperators(bar.mesh, E, NU, RHO)                                      # and the reaction is that of the element forces
    carried = (solid.forces(result.displacement[0]) - solid.load([0, 0, -WEIGHT], None)).ravel()
    held = np.setdiff1d(np.arange(carried.size), bar.free)
    assert apart(result.reaction_force[0].ravel()[held], carried[held]) <= 1e-14


@pytest.mark.parametrize("damping", [(0.0, 0.0), (0.01, 0.01)])
def test_the_harmonic_response_of_a_slender_bar(damping):
    bar = Bar(3000, *damping)
    omega = bar.omega * np.array([0.5, 0.95, 2.5])
    result = solve_structural_harmonic_3d(bar.mesh, frequency=omega / (2 * np.pi), **bar.inputs)
    for j, w in enumerate(2 * np.pi * result.frequency):
        expected = bar.solve(-w * w - 1j * w * bar.alpha, 1 - 1j * w * bar.beta, bar.load.astype(complex))
        assert apart(result.displacement[j].ravel()[bar.free], expected) <= 1e-9
    assert any(result.rounding_correction)


@pytest.mark.parametrize("ratio, steps_a_period, steps, damping", [
    (300, 20, 100, (0.0, 0.0)), (1000, 200, 60, (0.01, 0.01)), (5000, 20, 200, (0.0, 0.0)), (5000, 2000, 30, (0.0, 0.0))])
def test_the_transient_response_of_a_slender_bar(ratio, steps_a_period, steps, damping):
    bar = Bar(ratio, *damping)
    dt = 2 * np.pi / bar.omega / steps_a_period
    result = solve_structural_transient_3d(bar.mesh, time=dt * np.arange(steps + 1), **bar.inputs)
    displacement, velocity, acceleration = bar.path(dt, steps)
    assert apart(result.displacement.reshape(steps + 1, -1)[:, bar.free], displacement) <= 1e-9
    assert apart(result.velocity.reshape(steps + 1, -1)[:, bar.free], velocity) <= 1e-9
    assert apart(result.acceleration.reshape(steps + 1, -1)[:, bar.free], acceleration) <= 1e-6
    assert len(result.rounding_correction) == 2 and max(result.rounding_correction) <= 1e-6


@pytest.mark.parametrize("bar", [Bar(20), QuadraticBar(20)], ids=["linear", "ten-node"])
def test_the_element_forces_are_those_of_the_stiffness(bar):
    """A body thick enough for the assembled stiffness: real and complex displacements."""
    solid = SolidOperators(bar.mesh, E, NU, RHO)
    u = np.random.default_rng(3).normal(size=(2, bar.mesh.num_nodes, 3))
    for field in (u[0], u[0] + 1j * u[1]):
        assert apart(solid.forces(field).ravel(), solid.stiffness @ field.ravel()) <= 1e-12
    assert not np.any(solid.forces(np.full((bar.mesh.num_nodes, 3), 0.1)))                      # a translation, to the last digit


@pytest.mark.parametrize("ratio, damping", [(300, (0.0, 0.0)), (1500, (0.01, 0.01))])
def test_ten_node_tetrahedra_in_a_slender_bar(ratio, damping):
    """Both solves against the reference; before, each refused these bars."""
    bar = QuadraticBar(ratio, *damping)
    omega = 2 * np.pi * (bar.omega * np.array([0.5, 0.95, 2.5]) / (2 * np.pi))
    result = solve_structural_harmonic_3d(bar.mesh, frequency=omega / (2 * np.pi), **bar.inputs)
    for j, w in enumerate(omega):
        expected = bar.solve(-w * w - 1j * w * bar.alpha, 1 - 1j * w * bar.beta, bar.load.astype(complex))
        assert apart(result.displacement[j].ravel()[bar.free], expected) <= 1e-9
    assert all(max(left) <= 1e-6 for left in result.rounding_correction) and len(result.rounding_correction) == 3
    dt = 2 * np.pi / bar.omega / 40
    result = solve_structural_transient_3d(bar.mesh, time=dt * np.arange(41), **bar.inputs)
    displacement, velocity, _acceleration = bar.path(dt, 40)
    assert apart(result.displacement.reshape(41, -1)[:, bar.free], displacement) <= 1e-9
    assert apart(result.velocity.reshape(41, -1)[:, bar.free], velocity) <= 1e-9
    assert len(result.rounding_correction) == 2 and max(result.rounding_correction) <= 1e-6


def test_forces_that_do_not_settle_are_refused_with_both_reasons(monkeypatch):
    rng = np.random.default_rng(1)
    forces = SolidOperators.forces
    monkeypatch.setattr(SolidOperators, "forces",
                        lambda *a: (lambda f: f * (1 + 1e-2 * rng.standard_normal(f.shape)))(forces(*a)))
    bar = Bar(5000)
    with pytest.raises(ValueError, match="structural harmonic response at 0 Hz: rounding leaves the displacement unresolved") as static:
        solve_structural_harmonic_3d(bar.mesh, frequency=[0.0], **bar.inputs)
    assert "resonance" not in str(static.value) and "use a frame, plate or shell model" in str(static.value)
    with pytest.raises(ValueError, match="close to a resonance.*give the damping"):
        solve_structural_harmonic_3d(bar.mesh, frequency=[0.4 * bar.omega / 2 / np.pi], **bar.inputs)
    dt = 2 * np.pi / bar.omega / 20
    with pytest.raises(ValueError, match="step equilibrium is unresolved.*every step corrected against the element stresses: "
                                         "structural time step: rounding leaves"):
        solve_structural_transient_3d(bar.mesh, time=dt * np.arange(5), **bar.inputs)


def test_a_static_refusal_does_not_speak_of_a_resonance():
    """At 0 Hz neither damping nor another frequency helps; beside a resonance both do."""
    bar = QuadraticBar(4000)
    with pytest.raises(ValueError, match="^numerically singular structural stiffness at 0 Hz. The body is too slender") as static:
        solve_structural_harmonic_3d(bar.mesh, frequency=[0.0], **bar.inputs)
    assert "resonance" not in str(static.value) and "damping" not in str(static.value)
    with pytest.raises(ValueError, match="^numerically singular structural dynamic stiffness at "):
        solve_structural_harmonic_3d(bar.mesh, frequency=[bar.omega * (1 + 1e-6) / 2 / np.pi], **bar.inputs)


def test_an_ordinary_bar_is_not_corrected(monkeypatch):
    bar = Bar(20)
    assert solve_structural_harmonic_3d(bar.mesh, frequency=[0.0, 1.0], **bar.inputs).rounding_correction == ()
    monkeypatch.setattr(SolidOperators, "forces", lambda *a: pytest.fail("the element forces were computed"))
    result = solve_structural_transient_3d(bar.mesh, time=1e-4 * np.arange(20), **bar.inputs)
    assert result.rounding_correction == ()


def test_a_corrected_path_calls_a_load_function_again_from_the_start():
    bar = Bar(1000)
    times = 2 * np.pi / bar.omega / 20 * np.arange(6)
    seen = []

    def weight(t):
        seen.append(t)
        return [0.0, 0.0, -WEIGHT]
    result = solve_structural_transient_3d(bar.mesh, time=times, **{**bar.inputs, "body_force_density": weight})
    plain = solve_structural_transient_3d(bar.mesh, time=times, **bar.inputs)
    assert result.rounding_correction and seen[-len(times):] == list(times) and len(seen) > len(times)
    assert result.displacement.tobytes() == plain.displacement.tobytes()


def test_a_free_slender_bar_keeps_its_momentum():
    bar = Bar(1000, stiffness_damping=0.01, supported=False)
    spin = np.zeros((bar.mesh.num_nodes, 3))
    spin[:, 2] = 0.1 + 0.2 * bar.mesh.nodes[:, 0]
    times = 2 * np.pi / bar.omega / 20 * np.arange(41)
    result = solve_structural_transient_3d(bar.mesh, time=times, initial_velocity=spin, **bar.inputs)
    momentum = np.array([(bar.mass @ v.ravel()).reshape(-1, 3).sum(axis=0) for v in result.velocity[[0, -1]]])
    impulse = times[-1] * bar.load.reshape(-1, 3).sum(axis=0)
    assert np.abs(momentum[1] - momentum[0] - impulse).max() <= 1e-10 * np.abs(impulse).max()


@pytest.mark.parametrize("kind, ratio, damping", [(Bar, 20, 0.0), (Bar, 100, 0.0), (Bar, 100, 1e-8), (Bar, 1000, 1e-8),
                                                  (QuadraticBar, 20, 0.0), (QuadraticBar, 60, 1e-8), (QuadraticBar, 150, 1e-8)])
def test_next_to_a_resonance_the_answer_is_right(kind, ratio, damping):
    # 1e-5 from the first resonance the forces balance to 1e-6 with a displacement wrong by up to a percent: the rounding of
    # the assembled stiffness moves the resonance itself.
    bar = kind(ratio, mass_damping=damping)
    vector = np.random.default_rng(0).normal(size=len(bar.free))
    solve = bar.solve(-(0.99 * bar.omega) ** 2, 1.0, None)
    for _ in range(40):
        vector = solve(bar.mass @ vector)
        vector /= np.abs(vector).max()
    first = np.sqrt(vector @ bar.elastic(vector) / (vector @ (bar.mass @ vector)))
    for side in (1 - 1e-5, 1 + 1e-5):
        omega = 2 * np.pi * (side * first / (2 * np.pi))
        expected = bar.solve(-omega ** 2 - 1j * omega * bar.alpha, 1.0 + 0j, bar.load.astype(complex))
        result = solve_structural_harmonic_3d(bar.mesh, frequency=[omega / (2 * np.pi)], **bar.inputs)
        error = apart(result.displacement[0].ravel()[bar.free], expected)
        assert error <= 1e-7
        if result.rounding_correction:
            assert error <= 10 * result.rounding_correction[0][0]


def test_a_solution_with_a_small_correction_is_returned_as_solved(monkeypatch):
    bar = Bar(20)
    frequency = [0.0, 0.5 * bar.omega / (2 * np.pi)]
    result = solve_structural_harmonic_3d(bar.mesh, frequency=frequency, **bar.inputs)
    monkeypatch.setattr(structural_harmonic3d._ElementForces, "corrected", lambda self, u, *a: (u, ()))
    plain = solve_structural_harmonic_3d(bar.mesh, frequency=frequency, **bar.inputs)
    for name in ("displacement", "stress", "reaction_force", "relative_residual"):
        assert np.array_equal(getattr(result, name), getattr(plain, name))


def test_the_ratio_of_complex_corrections_is_real():
    import warnings
    first = np.array([1.0 + 1.0j, 2.0 - 1.0j])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert _elasticity3d._following(first, 0.75 * first) == pytest.approx(3.0)
        assert _elasticity3d._following(first, 0.75j * first) == 1.0
