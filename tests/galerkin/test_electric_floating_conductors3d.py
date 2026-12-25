# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady conduction with good conductors that no terminal touches, inside insulators.

The reference takes the limit of a small conductivity ratio r in stages, each a small dense problem of its own. The good
conductor that carries the current does not feel the insulator; the insulator sees every conductor as one potential; and
that conductor then carries what the insulator lets through. Its error is of the order of r."""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from galerkin import _floating_conductors, _spd_solve
from galerkin.electric3d import solve_steady_electric_3d
from galerkin.mesh3d import box_mesh

VOLTS = {"x0": 6., "x1": 1.}


def _solve(mesh, sigma, **options):
    return solve_steady_electric_3d(mesh, electrical_conductivity=sigma, prescribed_electric_potential=VOLTS, **options)


def _cells(count):
    """A cube of ``count`` cells an edge, and the distance of each tetrahedron's cell from the middle, in cells."""
    mesh = box_mesh(1., 1., 1., count, count, count)
    cell = np.floor(mesh.nodes[mesh.tets].mean(axis=1)*count)
    return mesh, np.max(np.abs(cell - (count - 1)/2), axis=1)


class Stages:
    """Dense solves on some of the elements at a time."""

    def __init__(self, mesh):
        self.tets, corners = mesh.tets, mesh.nodes[mesh.tets]
        edges = corners[:, 1:] - corners[:, :1]
        inner = np.linalg.inv(edges).transpose(0, 2, 1)
        self.gradients = np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1)
        self.volumes, self.count = np.abs(np.linalg.det(edges))/6, mesh.num_nodes

    def matrix(self, elements):
        K = np.zeros((self.count, self.count))
        t, g = self.tets[elements], self.gradients[elements]
        np.add.at(K, (t[:, :, None], t[:, None, :]), np.einsum("t,tai,tbi->tab", self.volumes[elements], g, g))
        return K

    def solve(self, elements, held, values, load=0., tied=()):
        """The potential on ``elements`` with the nodes ``held`` at ``values`` and the nodes ``tied`` at one potential."""
        merge = np.eye(self.count)
        if len(tied):
            merge[:, tied[0]] = np.isin(np.arange(self.count), tied)
            merge[tied[1:], tied[1:]] = 0.
        K, own = merge.T @ self.matrix(elements) @ merge, np.unique(self.tets[elements])
        free = np.setdiff1d(own, np.concatenate([held, tied[1:]]))
        out = np.zeros(self.count)
        out[held] = values
        out[free] = np.linalg.solve(K[np.ix_(free, free)], (merge.T @ (load - self.matrix(elements) @ out))[free])
        return merge @ out

    def field(self, elements, potential):
        return -np.einsum("ti,tij->tj", potential[self.tets[elements]], self.gradients[elements])


def loose_conductor(mesh, inside):
    """The potential in a medium of 1 S/m, without the engine, about a conductor ``inside`` that is infinitely good and that
    symmetry puts at the middle of 6 V and 1 V; and the current into ``x0`` (A)."""
    tets, corners = mesh.tets[~inside], mesh.nodes[mesh.tets[~inside]]
    inner = np.linalg.inv(corners[:, 1:] - corners[:, :1]).transpose(0, 2, 1)
    gradients = np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1)
    volumes = np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1]))/6
    local = np.einsum("t,tai,tbi->tab", volumes, gradients, gradients)
    K = sp.csr_array((local.ravel(), (np.repeat(tets, 4, axis=1).ravel(), np.tile(tets, 4).ravel())), shape=(mesh.num_nodes,)*2)
    potential, held = np.zeros(mesh.num_nodes), np.zeros(mesh.num_nodes, dtype=bool)
    for nodes, value in ((mesh.boundary["x0"], 6.), (mesh.boundary["x1"], 1.), (np.unique(mesh.tets[inside]), 3.5)):
        potential[nodes], held[nodes] = value, True
    potential[~held] = spsolve(K[~held][:, ~held].tocsc(), -(K @ potential)[~held])
    return potential, (K @ potential)[mesh.boundary["x0"]].sum()


def _close(got, want, tolerance):
    assert np.max(np.linalg.norm(got - want, axis=1)) <= tolerance*np.max(np.linalg.norm(want, axis=1))


@pytest.mark.parametrize("ratio", [1e-12, 1e-16, 1e-22, 1e-100])
def test_a_conductor_in_an_insulator_in_a_conductor(ratio):
    """Until 2026-12-25 the core took any potential, and the field in the insulator was wrong by any factor without a word."""
    mesh, distance = _cells(6)
    outer, core = distance > 2, distance < 1
    shell, stages = ~outer & ~core, Stages(mesh)
    ends = np.concatenate([mesh.boundary["x0"], mesh.boundary["x1"]])
    given = np.where(mesh.nodes[ends, 0] < .5, 6., 1.)
    potential = stages.solve(outer, ends, given)
    within = np.unique(mesh.tets[core])
    touching = np.intersect1d(np.unique(mesh.tets[shell]), np.unique(mesh.tets[outer]))
    around = stages.solve(shell, touching, potential[touching], tied=within)
    inside = stages.solve(core, within[:1], 0., load=-stages.matrix(shell) @ around)
    result = _solve(mesh, np.where(shell, ratio, 1.))
    _close(result.electric_field[outer], stages.field(outer, potential), 1e-11 + 10*ratio)
    _close(result.electric_field[shell], stages.field(shell, around), 1e-10 + 10*ratio)
    _close(result.current_density[core], ratio*stages.field(core, inside), 1e-9 + 10*ratio)
    assert result.electric_potential[within] == pytest.approx(3.5, rel=1e-10, abs=0)


@pytest.mark.parametrize("ratio", [1e-12, 1e-14, 1e-18])
def test_a_conductor_in_an_insulator_in_a_floating_conductor(ratio):
    """An insulator from terminal to terminal holds a hollow conductor, and that a second insulator with a core in it."""
    mesh, distance = _cells(9)
    outer, hollow, core = distance > 3, distance == 3, distance == 0
    inner, stages = ~(outer | hollow | core), Stages(mesh)
    ends = np.concatenate([mesh.boundary["x0"], mesh.boundary["x1"]])
    metal, within = np.unique(mesh.tets[hollow]), np.unique(mesh.tets[core])
    potential = stages.solve(outer, ends, np.where(mesh.nodes[ends, 0] < .5, 6., 1.), tied=metal)
    along = stages.solve(hollow, metal[:1], 0., load=-stages.matrix(outer) @ potential)
    touching = np.intersect1d(np.unique(mesh.tets[inner]), metal)
    cavity = stages.solve(inner, touching, along[touching], tied=within)
    inside = stages.solve(core, within[:1], 0., load=-stages.matrix(inner) @ cavity)
    result = _solve(mesh, np.where(outer | inner, ratio, 1.))
    _close(result.electric_field[outer], stages.field(outer, potential), 1e-10 + 10*ratio)
    _close(result.electric_field[hollow], ratio*stages.field(hollow, along), 1e-9 + 10*ratio)
    _close(result.electric_field[inner], ratio*stages.field(inner, cavity), 1e-9 + 10*ratio)
    _close(result.electric_field[core], ratio**2*stages.field(core, inside), 1e-8 + 10*ratio)


@pytest.mark.parametrize("ratio", [1e16, 1e300])
@pytest.mark.parametrize("preconditioner", [None, "diagonal"])
def test_a_loose_conductor_far_better_than_its_medium(ratio, preconditioner, monkeypatch):
    """The medium sees one potential, with no net current; an iteration leaves this to the factorization."""
    monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 20)
    mesh, _ = _cells(6)
    cell = np.floor(mesh.nodes[mesh.tets].mean(axis=1)*6)
    inside, stages = np.all((cell >= [1, 2, 3]) & (cell <= [2, 3, 4]), axis=1), Stages(mesh)
    ends, within = np.concatenate([mesh.boundary["x0"], mesh.boundary["x1"]]), np.unique(mesh.tets[inside])
    potential = stages.solve(~inside, ends, np.where(mesh.nodes[ends, 0] < .5, 6., 1.), tied=within)
    currents = stages.matrix(~inside) @ potential
    result = _solve(mesh, np.where(inside, ratio, 1.), preconditioner=preconditioner)
    assert np.max(np.abs(result.electric_potential - potential)) <= 1e-11
    assert result.inward_current["x0"] == pytest.approx(currents[mesh.boundary["x0"]].sum(), rel=1e-11, abs=0)
    load = np.where(np.isin(np.arange(mesh.num_nodes), within), -currents, 0.)
    _close(result.current_density[inside], stages.field(inside, stages.solve(inside, within[:1], 0., load=load)), 1e-9)
    assert result.solver_path["factorized"]


@pytest.mark.parametrize("ratio", [1e9, 1e10])
def test_a_thin_layer_ends_the_corrections(ratio):
    """In elements 1e-5 as thin as the others a round of the correction changes the field by more than 1e-11 for ever."""
    mesh = box_mesh(1., 1., 1., 6, 4, 3)
    x = mesh.nodes[:, 0]
    layer = (x[mesh.tets].min(axis=1) > .49) & (x[mesh.tets].max(axis=1) < .68)
    x[x > .51] -= (1 - 1e-5)/6
    exact = 5/(np.ptp(x) - 1e-5/6*(1 - 1/ratio))
    result = _solve(mesh, np.where(layer, ratio, 1.))
    assert np.max(np.abs(result.current_density - [exact, 0., 0.])) <= 1e-8*exact


def test_conductors_that_need_no_correction_are_left_alone(monkeypatch):
    monkeypatch.setattr(_floating_conductors.FloatingConductors, "corrected", lambda *a: pytest.fail("corrected"))
    mesh, distance = _cells(6)
    for ratio in (1., 1e2, 1e5):
        _solve(mesh, np.where(distance < 1, ratio, 1.))


def test_currents_below_every_digit_are_refused():
    """The core's own field is 1e-80 times that of the medium, below what three parts of a potential can hold."""
    mesh, distance = _cells(9)
    with pytest.raises(ValueError, match="power balance"):
        _solve(mesh, np.where((distance == 0) | (distance == 3), 1., 1e-40))


def test_a_field_that_does_not_settle_is_refused(monkeypatch):
    monkeypatch.setattr(_floating_conductors, "ROUNDS", 1)
    mesh, distance = _cells(6)
    with pytest.raises(ValueError, match="small current that an insulator lets through"):
        _solve(mesh, np.where((distance > 1) & (distance < 2), 1e-16, 1.))


def _by_definition(tets, sigma, fixed):
    """The node sets of the loose conductors, from what they are: for every conductivity, the bodies of the elements that have
    it or better, without a terminal, and with everything outside that touches them poorer by the factor."""
    out = set()
    for least in np.unique(sigma):
        left = [set(t) for t in tets[sigma >= least].tolist()]
        while left:
            body, grown = left.pop(), True
            while grown:
                grown = False
                for other in [t for t in left if body & t]:
                    body, grown = body | other, True
                    left.remove(other)
            outside = [value for t, value in zip(tets.tolist(), sigma) if body & set(t) and not body >= set(t)]
            if not any(fixed[list(body)]) and max(outside) <= least/_floating_conductors.GAP:
                out.add(tuple(sorted(body)))
    return out


def test_every_loose_conductor_is_found():
    """Whatever conductivities there are elsewhere, and conductors in conductors."""
    mesh = box_mesh(1., 1., 1., 8, 3, 3)
    fixed = np.zeros(mesh.num_nodes, dtype=bool)
    fixed[mesh.boundary["x0"]] = fixed[mesh.boundary["x1"]] = True
    cell = (mesh.nodes[mesh.tets].mean(axis=1)*[8, 3, 3]).astype(int) @ [9, 3, 1]
    counts = []
    for seed in range(40):
        rng = np.random.default_rng(seed)
        sigma = 10.**np.where(rng.random(72) < .08, rng.uniform(-4, 0, 72), rng.choice([-9., -9., -8., -5.], 72))[cell]
        got = {tuple(nodes.tolist()) for nodes in _floating_conductors._loose(mesh.tets, sigma, fixed)}
        assert got == _by_definition(mesh.tets, sigma, fixed)
        counts.append(len(got))
    assert max(counts) > 1 and sum(counts) > 20


def test_materials_elsewhere_do_not_hide_a_loose_conductor():
    """Ten cells of the outer conductor of 1e5 to 3e-14 S/m leave no gap in the list of conductivities."""
    mesh, distance = _cells(7)
    cell = np.floor(mesh.nodes[mesh.tets].mean(axis=1)*7).astype(int)
    sigma = np.where((distance == 3) | (distance == 0), 6e7, 1e-15)
    for number, value in enumerate([1e5, 3e2, 5., 1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 3e-14]):
        sigma[np.all(cell == [number % 7, 0, number//7], axis=1)] = value
    result, shell, core = _solve(mesh, sigma), (distance > 0) & (distance < 3), np.unique(mesh.tets[distance == 0])
    stages = Stages(mesh)
    touching = np.intersect1d(np.unique(mesh.tets[shell]), np.unique(mesh.tets[distance == 3]))
    around = stages.solve(shell, touching, result.electric_potential[touching], tied=core)
    _close(result.electric_field[shell], stages.field(shell, around), 1e-9)


def test_the_parts_whose_fields_are_judged_apart():
    """One for each material, also beside one that is little better, and for each of two bodies of one material."""
    mesh = box_mesh(1., 1., 1., 5, 2, 2)
    cell = np.minimum((5*mesh.nodes[mesh.tets].mean(axis=1)[:, 0]).astype(int), 4)
    sigma = np.array([1., 1.004, 1.5, 1e-15, 1.])[cell]
    parts = _floating_conductors.alike(mesh.tets, sigma, mesh.num_nodes)
    names = [set(parts[cell == number].tolist()) for number in range(5)]
    assert [len(name) for name in names] == [1]*5 and names[0] == names[1]
    assert len(set.union(*names)) == 4
