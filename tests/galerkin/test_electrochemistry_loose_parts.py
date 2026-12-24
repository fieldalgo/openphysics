# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Current distributions refuse a separate part of the electrolyte in which nothing sets a concentration or a potential.

Registered on 2026-12-23. The models are squares of a grid, apart or joined at a corner. Before the check such a part kept
its start value as if it were the answer. The reference is the rank of the Jacobian.
"""
import numpy as np
import pytest

import galerkin.electrochemistry as ec
from galerkin.electrochemistry import (ElectrodeReaction, ElectrolyteBulk, PorousElectrode, Species,
                                       solve_secondary_current_distribution, solve_tertiary_current_distribution)
from galerkin.mesh import Mesh, rectangle_mesh

CU = Species(name="Cu", charge_number=2, diffusion_coefficient=7e-10)
SO4 = Species(name="SO4", charge_number=-2, diffusion_coefficient=1e-9)
OX = Species(name="Ox", charge_number=0, diffusion_coefficient=1e-9)


def squares(shape=(3, 1), keep=lambda i, j: i != 1, size=1e-3):
    """Kept unit cells of a grid. Edge tags: "held" on x = 0, "far" on the largest x, "rest"."""
    m = rectangle_mesh(1.0 * shape[0], 1.0 * shape[1], 2 * shape[0], 2 * shape[1])
    cell = np.floor(m.nodes[m.triangles].mean(axis=1)).astype(int)
    used, local = np.unique(m.triangles[[bool(keep(i, j)) for i, j in cell]], return_inverse=True)
    nodes, tri = m.nodes[used], local.reshape(-1, 3)
    edges = np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    _, first, count = np.unique(np.sort(edges, axis=1), axis=0, return_index=True, return_counts=True)
    outer = edges[first[count == 1]]
    x = nodes[outer][:, :, 0]
    held, far = np.isclose(x, 0).all(axis=1), np.isclose(x, shape[0]).all(axis=1)
    tags = {"held": outer[held], "far": outer[far], "rest": outer[~held & ~far]}
    return Mesh(nodes * size, tri, {k: np.unique(v) for k, v in tags.items()}, tags, np.zeros(len(tri), int), ["a"])


APART, CORNER = squares(), squares((2, 2), lambda i, j: i == j)
SALT = dict(species=[CU, SO4], temperature=300.0)
BULK = {"held": ElectrolyteBulk(concentration={"Cu": 100.0, "SO4": 100.0}, electric_potential=0.0)}


def plating(potential, order=1.0):
    return ElectrodeReaction(exchange_current_density=1.0, electrode_potential=potential, electrons=2, stoichiometry={"Cu": 1},
                             cathodic_orders={"Cu": order} if order else {}, reference_concentration={"Cu": 100.0} if order else {})


@pytest.mark.parametrize("size", [1e-9, 1e-6, 1e-3, 1.0, 1e3])
def test_a_loose_part_is_refused_by_place_and_unknown(size, monkeypatch):
    def solved(*_args, **_kwargs):
        raise AssertionError("solved before the refusal")
    monkeypatch.setattr(ec._Solver, "solve", solved)
    mesh = squares(size=size)
    place = f"part of the electrolyte about x = {2.5 * size:.6g} m, y = {0.5 * size:.6g} m"
    for start in (100.0, 50.0):
        with pytest.raises(ValueError, match="nothing sets the concentration of Cu and the electric potential in") as caught:
            solve_tertiary_current_distribution(mesh, **SALT, bulk=BULK, initial_concentration={"Cu": start, "SO4": start})
        assert place in str(caught.value)
    # stored salt sets the concentration, but not the potential
    with pytest.raises(ValueError, match="nothing sets the electric potential in"):
        solve_tertiary_current_distribution(mesh, **SALT, bulk=BULK, time=[0.0, 1.0])
    supported = dict(species=[OX], temperature=300.0, transport="supporting-electrolyte", electrical_conductivity=1.0)
    with pytest.raises(ValueError, match="nothing sets the concentration of Ox in"):
        solve_tertiary_current_distribution(mesh, **supported, bulk={"held": ElectrolyteBulk(concentration={"Ox": 1.0}, electric_potential=0.0)},
                                            prescribed_electric_potential={"far": 0.0})
    # one electrode sets the potential against the concentration, not the salt
    with pytest.raises(ValueError, match="nothing sets"):
        solve_tertiary_current_distribution(mesh, **SALT, bulk=BULK, electrodes={"far": plating(0.0)})


def test_a_part_that_something_sets_is_solved():
    both = {**BULK, "far": ElectrolyteBulk(concentration={"Cu": 50.0, "SO4": 50.0}, electric_potential=0.1)}
    x = APART.nodes[:, 0]
    found = solve_tertiary_current_distribution(APART, **SALT, bulk=both)
    assert found.concentration["Cu"][x > 1.5e-3] == pytest.approx(50.0) and found.concentration["Cu"][x < 1.5e-3] == pytest.approx(100.0)
    # joined at a corner the parts share its values
    joined = solve_tertiary_current_distribution(CORNER, **SALT, bulk=BULK, initial_concentration={"Cu": 50.0, "SO4": 50.0})
    assert joined.concentration["Cu"] == pytest.approx(100.0)
    stored = solve_tertiary_current_distribution(APART, **SALT, bulk=BULK, prescribed_electric_potential={"far": 0.0},
                                                 initial_concentration={"Cu": 50.0, "SO4": 50.0}, time=[0.0, 1.0])
    assert stored.states[-1].concentration["Cu"][x > 1.5e-3] == pytest.approx(50.0)


def test_a_derivative_that_vanishes_at_the_start_does_not_count_as_loose(monkeypatch):
    """A second-order reaction does not feel the first of a concentration that starts at zero."""
    def solved(*_args, **_kwargs):
        raise InterruptedError("reached the solve")
    monkeypatch.setattr(ec._Solver, "solve", solved)
    second = ElectrodeReaction(exchange_current_density=1.0, electrode_potential=0.1, electrons=1, stoichiometry={"Fe3": 1, "Fe2": -1},
                               cathodic_orders={"Fe3": 2.0}, anodic_orders={"Fe2": 2.0}, reference_concentration={"Fe3": 1.0, "Fe2": 1.0})
    iron = [Species(name="Fe3", charge_number=3, diffusion_coefficient=1e-9), Species(name="Fe2", charge_number=2, diffusion_coefficient=1e-9)]
    x_wall = {"far": {"Fe2": 1.0}}
    with pytest.raises(InterruptedError):
        solve_tertiary_current_distribution(
            squares((1, 1), lambda i, j: True), species=iron, temperature=300.0, transport="supporting-electrolyte", electrical_conductivity=1.0,
            bulk={}, prescribed_concentration=x_wall, electrodes={"held": second}, prescribed_electric_potential={"far": 0.0},
            initial_concentration={"Fe3": 0.0, "Fe2": 0.0})


IRON = [Species(name="Fe3", charge_number=3, diffusion_coefficient=6e-10), Species(name="Fe2", charge_number=2, diffusion_coefficient=7e-10)]


def iron(order_fe2=0.0):
    return ElectrodeReaction(exchange_current_density=1.0, electrode_potential=0.1, electrons=1, stoichiometry={"Fe3": 1, "Fe2": -1},
                             cathodic_orders={"Fe3": 1.0}, anodic_orders={"Fe2": order_fe2} if order_fe2 else {},
                             reference_concentration={"Fe3": 1.0, "Fe2": 1.0})


def test_a_species_without_a_value_is_refused_beside_one_with_a_value():
    """The balance of Fe2 depends on the potential and on Fe3, but no equation depends on the level of Fe2 itself."""
    mesh = squares((1, 1), lambda i, j: True)
    kw = dict(species=IRON, temperature=300.0, transport="supporting-electrolyte", electrical_conductivity=1.0, bulk={},
              prescribed_electric_potential={"far": 0.0}, initial_concentration={"Fe3": 1.0, "Fe2": 1.0})
    with pytest.raises(ValueError, match="nothing sets the concentration of Fe2 in the separate part"):
        solve_tertiary_current_distribution(mesh, **kw, electrodes={"held": iron()}, prescribed_concentration={"far": {"Fe3": 1.0}})
    found = solve_tertiary_current_distribution(mesh, **kw, electrodes={"held": iron()}, prescribed_concentration={"far": {"Fe3": 1.0, "Fe2": 1.0}})
    assert np.all(np.isfinite(found.concentration["Fe2"]))


def stirred(speed, size=1e-3):
    """A circulation that is zero on the walls of a square; its discrete divergence is not exactly zero."""
    def velocity(points):
        x, y = np.pi * points.T / size
        return speed * np.stack([np.sin(x)**2 * np.sin(2 * y), -np.sin(2 * x) * np.sin(y)**2], axis=1)
    return velocity


@pytest.mark.parametrize("speed", [1e-12, 1e-9, 1e-5])
def test_a_flow_does_not_hide_a_species_without_a_value(speed):
    """A constant added to Fe2 changes its own balance a little where the discrete flow is not free of divergence."""
    m = rectangle_mesh(1e-3, 1e-3, 8, 8)
    kw = dict(species=IRON, temperature=300.0, transport="supporting-electrolyte", electrical_conductivity=1.0, bulk={},
              prescribed_electric_potential={"right": 0.0}, initial_concentration={"Fe3": 1.0, "Fe2": 1.0},
              electrodes={"left": iron()}, advection_velocity=stirred(speed))
    with pytest.raises(ValueError, match="nothing sets the concentration of Fe2 in the separate part"):
        solve_tertiary_current_distribution(m, **kw, prescribed_concentration={"right": {"Fe3": 1.0}})
    found = solve_tertiary_current_distribution(m, **kw, prescribed_concentration={"right": {"Fe3": 1.0, "Fe2": 1.0}})
    assert np.all(np.isfinite(found.concentration["Fe2"]))


@pytest.mark.parametrize("given, washed", [({}, "Fe3 and Fe2"), ({"left": {"Fe3": 1.0}}, "Fe2")])
def test_a_species_that_the_flow_washes_out_is_named(given, washed):
    """A channel whose inlet brings none of a species: its steady concentration is zero. It once ended in a ZeroDivisionError."""
    m = rectangle_mesh(1e-3, 1e-3, 8, 8)

    def velocity(points):
        y = points[:, 1] / 1e-3
        return np.stack([4e-3 * y * (1 - y), 0 * y], axis=1)

    def solve(fe2):
        return solve_tertiary_current_distribution(
            m, species=IRON, temperature=300.0, transport="supporting-electrolyte", electrical_conductivity=1.0, bulk={},
            prescribed_electric_potential={"left": 0.1, "right": 0.0}, prescribed_concentration=given, advection_velocity=velocity,
            outflow_boundaries=("right",), initial_concentration={"Fe3": 1.0 if given else fe2, "Fe2": fe2})
    with pytest.raises(ec.ElectrochemistryConvergenceError, match=f"the concentration of {washed} falls to zero"):
        solve(1.0)
    assert not solve(0.0).concentration["Fe2"].any()                       # the advice of the message


@pytest.mark.parametrize("supporting", [False, True])
def test_the_verdict_is_the_rank_of_the_jacobian(monkeypatch, supporting):
    """Random boundary data on random squares; the state for the rank is not a special one."""
    class Captured(Exception):
        pass

    def capture(self, u0, prev=None, dt=None):
        n = self.asm.N
        rng = np.random.default_rng(0)
        u = u0 + np.repeat([0.2 * (np.abs(u0[b * n:(b + 1) * n]).max() or 1.0) if b < self.asm.unknown_species else 0.01
                            for b in range(self.asm.fields)], n) * rng.random(len(u0))
        a = self.system(np.where(self.fixed, self.values, u), prev, dt)[3].toarray()[np.ix_(~self.fixed, ~self.fixed)]
        for _ in range(8):
            across, down = np.abs(a).max(axis=1), np.abs(a).max(axis=0)
            if not across.min() or not down.min():
                raise Captured(True)
            a = a / np.sqrt(across)[:, None] / np.sqrt(down)[None, :]
        values = np.linalg.svd(a, compute_uv=False)
        assert not 1e-14 < values[-1] / values[0] < 1e-10, "neither singular nor regular"
        raise Captured(bool(values[-1] <= 1e-14 * values[0]))
    monkeypatch.setattr(ec._Solver, "solve", capture)
    check, seen = ec._Solver.refuse_undetermined_parts, set()
    for seed in range(80):
        rng = np.random.default_rng(seed)
        shape = tuple(int(v) for v in rng.integers(1, 4, 2))
        cells = rng.random(shape) < 0.6
        cells[0, 0] = cells[-1, -1] = True
        mesh = squares(shape, lambda i, j, cells=cells: cells[i, j])
        tags = [t for t in ("held", "far", "rest") if len(mesh.boundary_edges[t])]
        kind = {t: str(rng.choice(["bulk", "bulk without potential", "electrode", "order 0", "wall", "potential"])) for t in tags}
        bulk = {t: ElectrolyteBulk(concentration={"Cu": 100.0, "SO4": 100.0}, electric_potential=0.0 if k == "bulk" else None) for t, k in kind.items() if "bulk" in k}
        electrodes = {t: plating(0.1, 1.0 if k == "electrode" else 0.0) for t, k in kind.items() if k in ("electrode", "order 0")}
        time = None if rng.random() < 0.7 else [0.0, 1.0]

        def call():
            potential = {t: 0.0 for t, k in kind.items() if k == "potential"}
            if not supporting:
                solve_tertiary_current_distribution(mesh, **SALT, bulk=bulk, electrodes=electrodes, time=time,
                                                    initial_concentration={"Cu": 80.0, "SO4": 80.0}, prescribed_electric_potential=potential)
                return
            walls = {t: {s: 1.0 for s, on in (("Fe3", k != "bulk"), ("Fe2", k == "bulk without potential")) if on}
                     for t, k in kind.items() if k in ("bulk without potential", "wall")}
            solve_tertiary_current_distribution(
                mesh, species=IRON, temperature=300.0, transport="supporting-electrolyte", electrical_conductivity=1.0, bulk={}, time=time,
                electrodes={t: iron(1.0 if k == "electrode" else 0.0) for t, k in kind.items() if k in ("electrode", "order 0")},
                prescribed_concentration=walls, initial_concentration={"Fe3": 0.8, "Fe2": 0.8},
                prescribed_electric_potential=potential | {t: 0.0 for t, k in kind.items() if k == "bulk"})
        verdicts = []
        for method in (check, lambda *_args: None):
            monkeypatch.setattr(ec._Solver, "refuse_undetermined_parts", method)
            try:
                call()
            except Captured as found:
                verdicts.append(found.args[0])
            except ValueError as exc:
                assert "nothing sets" in str(exc)
                verdicts.append("refused")
        assert verdicts[0] == ("refused" if verdicts[1] else False), (seed, kind, verdicts)
        seen.add(verdicts[1])
    assert seen == {True, False}


def test_the_secondary_distribution_needs_a_level_on_every_part():
    kw = dict(electrical_conductivity=1.0, temperature=300.0, prescribed_electric_potential={"held": 1.0})
    for load in ({}, {"inward_current_density": {"far": 1.0}}):
        with pytest.raises(ValueError, match="nothing sets the electric potential in the separate part"):
            solve_secondary_current_distribution(APART, **kw, **load)
    x = APART.nodes[:, 0]
    electrode = ElectrodeReaction(exchange_current_density=1.0, electrode_potential=0.5)
    found = solve_secondary_current_distribution(APART, **kw, electrodes={"far": electrode})
    assert found.electric_potential[x > 1.5e-3] == pytest.approx(0.5)


def test_a_porous_electrode_without_a_collector_is_held_by_its_reaction():
    """The solid of a porous electrode has a level of its own: its reaction ties it to the electrolyte."""
    m = rectangle_mesh(1e-3, 1e-3, 4, 2)
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, (m.nodes[m.triangles].mean(axis=1)[:, 0] > 0.5e-3).astype(int),
                ["free", "porous"])
    reaction = ElectrodeReaction(exchange_current_density=1.0, equilibrium_potential=0.2, kinetics="linear")
    porous = PorousElectrode(reaction=reaction, specific_interfacial_area=1e4, electrical_conductivity=100.0, porosity=0.4)
    kw = dict(electrical_conductivity=1.0, temperature=300.0, porous_regions={"porous": porous})
    found = solve_secondary_current_distribution(mesh, **kw, prescribed_electric_potential={"left": 0.0, "right": 0.1})
    solid = found.electrode_potential[np.isfinite(found.electrode_potential)]
    assert 0.2 < solid.min() and solid.max() < 0.3                          # the current passes through it, none leaves it
