# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.reduced_basis: reduced-basis steady heat with region-wise conductivity.

The criteria were fixed before the implementation (docs/packages/galerkin/reduced_basis.md,
"Validation"):

- R1 thermal block (2x2 regions, k in [0.1, 1]^4, T = 0 on the boundary, Q = 1, 64x64 mesh; 500 training
  rows from seed 0, 200 test rows from seed 1): the greedy with relative_tolerance 1e-5 stops at N <= 60, the
  largest relative X error over the test rows is <= 1e-4, and it is <= 1e-3 times that at N = 1.
- R2 the error bound holds: effectivity in [1, gamma/alpha] within 1e-6 wherever the error is >= 1e-8.
- R3 the affine system is the public solve: <= 1e-12 of max |T| (planar and 3D), and a basis spanning the whole
  free space reproduces the public solve to <= 1e-10 with a relative bound <= 1e-6.
- R4 series conduction through three layers (exact in P1): the greedy with 1e-9 stops at N <= 3 and every node
  is within 1e-9 x 100 K of the analytical temperature, planar and 3D.
R1 over every N, POD beside the greedy and the mesh sweep, R2 over every N of R1, and R6 (online speed) run
only with OPENPHYSICS_REDUCED_BASIS_FULL=1 (defined only then, never skipped). R5 (pyMOR) compares with
stored values in its own test.
"""
import os
import time

import numpy as np
import pytest

from galerkin.mesh import Mesh, layered_rectangle_mesh, rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.reduced_basis import AffineSteadyHeat, ReducedSteadyHeatSolution, reduce_steady_heat

FULL = os.environ.get("OPENPHYSICS_REDUCED_BASIS_FULL") == "1"


def log_uniform(seed, count, low, high, q):
    rng = np.random.default_rng(seed)
    return np.exp(rng.uniform(np.log(low), np.log(high), (count, q)))


def thermal_block(n):
    m = rectangle_mesh(1.0, 1.0, n, n)
    c = m.nodes[m.triangles].mean(axis=1)
    reg = (c[:, 0] > 0.5).astype(int) + 2*(c[:, 1] > 0.5).astype(int)
    m = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, reg, ["b00", "b10", "b01", "b11"])
    edge = np.unique(np.concatenate([m.boundary[k] for k in m.boundary]))
    return AffineSteadyHeat(m, thermal_conductivity={k: (0.1, 1.0) for k in m.region_names},
                            prescribed_temperature={int(i): 0.0 for i in edge}, heat_source_density=1.0)


def box_regions(n, split):
    b = box_mesh(1.0, 1.0, 1.0, n, n, n)
    reg = split(b.nodes[b.tets].mean(axis=1))
    return Mesh3D(b.nodes, b.tets, regions=reg, region_names=[f"r{i}" for i in range(int(reg.max()) + 1)],
                  tagged_faces=b.tagged_faces)


def layered(dimension):
    if dimension == 2:
        m = layered_rectangle_mesh([0.3, 0.8, 1.0], 0.1, [6, 10, 4], 2)
        left, right = m.boundary["left"], m.boundary["right"]
    else:
        b = box_mesh(1.0, 0.2, 0.2, 20, 4, 4)
        cx = b.nodes[b.tets].mean(axis=1)[:, 0]
        m = Mesh3D(b.nodes, b.tets, regions=(cx > 0.3).astype(int) + (cx > 0.8).astype(int),
                   region_names=["layer0", "layer1", "layer2"], tagged_faces=b.tagged_faces)
        left, right = m.boundary["x0"], m.boundary["x1"]
    pres = {int(i): 300.0 for i in left}
    pres.update({int(i): 400.0 for i in right})
    return AffineSteadyHeat(m, thermal_conductivity={k: (0.1, 10.0) for k in m.region_names},
                            prescribed_temperature=pres)


def layered_exact(x, k, widths=(0.3, 0.5, 0.2)):
    widths = np.array(widths)
    starts = np.cumsum(widths) - widths
    q = 100.0/np.sum(widths/k)
    return 300.0 + q*(np.clip(x[:, None] - starts, 0, widths)/k).sum(axis=1)


def xnorm(problem, v):
    return float(np.sqrt(v @ (problem.inner_product @ v)))


def error_table(problem, rom, rows):
    """(relative X error, effectivity, gamma/alpha) per row."""
    out = []
    for k in rows:
        exact = problem.free_temperature(thermal_conductivity=k)
        s = rom.solve(thermal_conductivity=k)
        e = xnorm(problem, exact - s.temperature[problem.free_nodes])
        bound = s.relative_error_bound*np.linalg.norm(s.coefficients)
        ratio = problem.continuity_upper_bound(thermal_conductivity=k)/problem.coercivity_lower_bound(
            thermal_conductivity=k)
        out.append((e/xnorm(problem, exact), bound/e if e > 0 else np.nan, ratio))
    return np.array(out)


def assert_bound_holds(table):
    rel, eff, ratio = table.T
    mask = rel >= 1e-8
    assert np.all(eff[mask] >= 1 - 1e-6), eff[mask].min()
    assert np.all(eff[mask] <= ratio[mask]*(1 + 1e-6)), (eff[mask]/ratio[mask]).max()
    return int(mask.sum())


# -- R1 --------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def block():
    problem = thermal_block(64)
    train, test = log_uniform(0, 500, 0.1, 1.0, 4), log_uniform(1, 200, 0.1, 1.0, 4)
    assert not {tuple(r) for r in train} & {tuple(r) for r in test}
    rom = reduce_steady_heat(problem, train, method="greedy", relative_tolerance=1e-5, iteration_limit=60)
    return problem, train, test, rom


def test_r1_greedy_meets_the_registered_out_of_training_error(block):
    problem, train, test, rom = block
    assert rom.greedy_bounds[-1] <= 1e-5 and rom.basis_size <= 60                     # R1a
    final = error_table(problem, rom, test)
    first = error_table(problem, reduce_steady_heat(problem, train, relative_tolerance=1e-5, iteration_limit=1),
                        test)
    print(f"N = {rom.basis_size}, test max relative X error {final[:, 0].max():.2e} (N=1: {first[:, 0].max():.2e})")
    assert final[:, 0].max() <= 1e-4                                                    # R1b
    assert final[:, 0].max() <= 1e-3*first[:, 0].max()                                  # R1c
    assert_bound_holds(final)                                                           # R2 at the final N
    assert_bound_holds(first)                                                           # and at N = 1


if FULL:
    def test_r1_every_basis_size_pod_and_meshes(block):
        problem, train, test, rom = block
        curve = []
        for n in range(1, rom.basis_size + 1):
            part = reduce_steady_heat(problem, train, relative_tolerance=1e-5, iteration_limit=n)
            np.testing.assert_allclose(part.basis, rom.basis[:, :n], rtol=0, atol=1e-12)
            table = error_table(problem, part, test)
            assert_bound_holds(table)                                                   # R2, every N
            curve.append(table[:, 0].max())
        pod = [error_table(problem, reduce_steady_heat(problem, train, method="pod", relative_tolerance=1e-15,
                                                       iteration_limit=n), test)[:, 0].max()
               for n in range(1, rom.basis_size + 1)]                                    # R1d, report only
        sizes = {n: reduce_steady_heat(thermal_block(n), train, relative_tolerance=1e-5,
                                       iteration_limit=60).basis_size for n in (32, 64, 128)}  # R1e, report only
        print("greedy", ["%.1e" % x for x in curve], "\npod", ["%.1e" % x for x in pod], "\nsizes", sizes)
        assert curve[-1] <= 1e-4 and curve[-1] <= 1e-3*curve[0]

    def test_r6_online_solve_is_at_least_ten_times_faster():
        m = box_regions(30, lambda c: (c[:, 0] > 0.5).astype(int) + 2*(c[:, 1] > 0.5).astype(int))
        p = AffineSteadyHeat(m, thermal_conductivity={k: (0.1, 1.0) for k in m.region_names},
                             prescribed_temperature={int(i): 0.0 for i in m.boundary["z0"]}, heat_source_density=1.0)
        rom = reduce_steady_heat(p, log_uniform(0, 200, 0.1, 1.0, 4), relative_tolerance=1e-5, iteration_limit=60)
        test = log_uniform(1, 50, 0.1, 1.0, 4)
        full, online = [], []
        for k in test[:5]:
            t = time.perf_counter()
            p.solve(thermal_conductivity=k)
            full.append(time.perf_counter() - t)
        for k in test:
            t = time.perf_counter()
            rom.solve(thermal_conductivity=k)
            online.append(time.perf_counter() - t)
        ratio = np.median(full)/np.median(online)
        print(f"nodes {len(m.nodes)}, N = {rom.basis_size}, full {np.median(full):.3f} s, "
              f"online {np.median(online)*1e3:.2f} ms, ratio {ratio:.0f}")
        assert ratio >= 10


# -- R3 --------------------------------------------------------------------------------------

def test_r3a_affine_system_is_the_public_planar_solve():
    p = thermal_block(64)
    for k in log_uniform(2, 20, 0.1, 1.0, 4):
        full = p.solve(thermal_conductivity=k).temperature
        mine = p.free_temperature(thermal_conductivity=k)
        assert np.max(np.abs(full[p.free_nodes] - mine)) <= 1e-12*np.max(np.abs(full))


def test_r3a_affine_system_is_the_public_3d_solve():
    m = box_regions(8, lambda c: (c[:, 0] > 1/3).astype(int) + (c[:, 0] > 2/3).astype(int))
    p = AffineSteadyHeat(m, thermal_conductivity={"r0": (0.1, 1.0), "r1": (0.1, 1.0), "r2": (0.1, 1.0)},
                         prescribed_temperature={int(i): 300.0 for i in m.boundary["z0"]}, heat_source_density=1e3)
    for k in log_uniform(2, 20, 0.1, 1.0, 3):
        full = p.solve(thermal_conductivity=k).temperature
        mine = p.free_temperature(thermal_conductivity=k)
        assert np.max(np.abs(full[p.free_nodes] - mine)) <= 1e-12*np.max(np.abs(full))


def test_r3b_a_basis_of_the_whole_free_space_reproduces_the_public_solve():
    p = thermal_block(16)
    rom = reduce_steady_heat(p, log_uniform(0, 5, 0.1, 1.0, 4), relative_tolerance=1.0, iteration_limit=1)
    for i in range(len(p.free_nodes)):
        unit = np.zeros(len(p.free_nodes))
        unit[i] = 1.0
        rom._extend(unit)        # test only: fills the span with unit vectors (no public way to give a basis)
    assert rom.basis_size == len(p.free_nodes)
    for k in log_uniform(2, 20, 0.1, 1.0, 4):
        full = p.solve(thermal_conductivity=k).temperature
        s = rom.solve(thermal_conductivity=k)
        assert np.max(np.abs(s.temperature - full)) <= 1e-10*np.max(np.abs(full))
        assert s.relative_error_bound <= 1e-6


# -- R4 (and R2 on the 3D case) ------------------------------------------------------------------

@pytest.mark.parametrize("dimension", [2, 3])
def test_r4_series_conduction_through_three_layers(dimension):
    p = layered(dimension)
    train, test = log_uniform(0, 200, 0.1, 10.0, 3), log_uniform(1, 50, 0.1, 10.0, 3)
    rom = reduce_steady_heat(p, train, relative_tolerance=1e-9, iteration_limit=10)
    assert rom.greedy_bounds[-1] <= 1e-9 and rom.basis_size <= 3, rom.greedy_bounds
    x = p.mesh.nodes[:, 0]
    worst = max(np.max(np.abs(rom.solve(thermal_conductivity=k).temperature - layered_exact(x, k))) for k in test)
    assert worst <= 1e-9*100.0, worst
    if dimension == 3:
        checked = sum(assert_bound_holds(error_table(p, reduce_steady_heat(p, train, relative_tolerance=1e-9,
                                                                            iteration_limit=n), test))
                      for n in range(1, rom.basis_size + 1))
        assert checked > 0


# -- interface -----------------------------------------------------------------------------------

def test_solution_surface_and_check():
    p = layered(2)
    rom = reduce_steady_heat(p, log_uniform(0, 20, 0.1, 10.0, 3), relative_tolerance=1e-9, iteration_limit=10)
    s = rom.solve(thermal_conductivity={"layer0": 1.0, "layer1": 2.0, "layer2": 3.0})
    assert isinstance(s, ReducedSteadyHeatSolution) and s.units["temperature"] == "K"
    assert s.temperature.shape == (p.mesh.num_nodes,)
    assert dict(s.thermal_conductivity) == {"layer0": 1.0, "layer1": 2.0, "layer2": 3.0}
    check = rom.check(thermal_conductivity=[1.0, 2.0, 3.0])
    assert check.relative_error <= 1e-12 and check.maximum_temperature_difference <= 1e-9
    pod = reduce_steady_heat(p, log_uniform(0, 20, 0.1, 10.0, 3), method="pod", relative_tolerance=1e-8)
    assert pod.basis_size <= 3 and pod.singular_values[0] > 0
    np.testing.assert_allclose(pod.basis.T @ (p.inner_product @ pod.basis), np.eye(pod.basis_size), atol=1e-12)


def test_grouped_regions_and_fixed_regions():
    m = rectangle_mesh(1.0, 1.0, 8, 8)
    c = m.nodes[m.triangles].mean(axis=1)
    m = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges,
             (c[:, 0] > 0.5).astype(int) + 2*(c[:, 1] > 0.5).astype(int), ["a", "b", "c", "d"])
    pres = {int(i): 0.0 for i in m.boundary["left"]}
    p = AffineSteadyHeat(m, thermal_conductivity={("a", "d"): (0.5, 2.0), "b": (1.0, 3.0), "c": 4.0},
                         prescribed_temperature=pres, heat_source_density={"a": 1.0, "b": 0.0, "c": 2.0, "d": 0.0})
    assert p.parameter_keys == (("a", "d"), "b") and p.has_fixed_regions
    table = p.thermal_conductivity_table(thermal_conductivity={("a", "d"): 1.0, "b": 2.0})
    assert table == {"a": 1.0, "b": 2.0, "c": 4.0, "d": 1.0}
    # with a fixed region alpha includes 1: ratios 1/1 and 2/sqrt(3)
    assert p.coercivity_lower_bound(thermal_conductivity=[1.0, 2.0]) == pytest.approx(1.0)
    train = np.column_stack([log_uniform(0, 50, 0.5, 2.0, 1), log_uniform(1, 50, 1.0, 3.0, 1)])
    rom = reduce_steady_heat(p, train, relative_tolerance=1e-8,
                             iteration_limit=30)
    check = rom.check(thermal_conductivity=[0.7, 2.5])
    assert check.relative_error <= 1e-6 and check.effectivity >= 1 - 1e-6


@pytest.mark.parametrize("name,value", [("inward_heat_flux", {"left": 1.0}), ("convection", {"left": (1.0, 300.0)}),
                                        ("radiation", {"left": (0.5, 300.0)}),
                                        ("natural_convection", {"left": (1.0, 300.0)}),
                                        ("enclosure_radiation", {"left": (0.5, 300.0)}),
                                        ("thermal_contact_conductance", {("a", "b"): 1.0}),
                                        ("motion", object())])
def test_excluded_inputs_are_refused_by_name(name, value):
    p = layered(2)
    kwargs = dict(thermal_conductivity={k: (1.0, 2.0) for k in p.mesh.region_names},
                  prescribed_temperature=dict(p.prescribed_temperature))
    with pytest.raises(ValueError, match=rf"does not take {name} in this version"):
        AffineSteadyHeat(p.mesh, **kwargs, **{name: value})


def test_other_refusals():
    p = layered(2)
    pres = dict(p.prescribed_temperature)
    names = p.mesh.region_names
    with pytest.raises(ValueError, match="cartesian"):
        AffineSteadyHeat(p.mesh, thermal_conductivity={k: (1.0, 2.0) for k in names}, prescribed_temperature=pres,
                         coordinate_system="axisymmetric")
    with pytest.raises(ValueError, match="no value for region"):
        AffineSteadyHeat(p.mesh, thermal_conductivity={"layer0": (1.0, 2.0)}, prescribed_temperature=pres)
    with pytest.raises(ValueError, match="more than once"):
        AffineSteadyHeat(p.mesh, thermal_conductivity={"layer0": (1.0, 2.0), ("layer0", "layer1"): 1.0,
                                                       "layer2": 1.0}, prescribed_temperature=pres)
    with pytest.raises(ValueError, match="no \\(lower, upper\\) pair"):
        AffineSteadyHeat(p.mesh, thermal_conductivity={k: 1.0 for k in names}, prescribed_temperature=pres)
    with pytest.raises(ValueError, match="0 < lower <= upper"):
        AffineSteadyHeat(p.mesh, thermal_conductivity={**{k: 1.0 for k in names}, "layer0": (2.0, 1.0)},
                         prescribed_temperature=pres)
    with pytest.raises(TypeError, match="real number"):
        AffineSteadyHeat(p.mesh, thermal_conductivity={**{k: (1.0, 2.0) for k in names}, "layer0": object()},
                         prescribed_temperature=pres)
    with pytest.raises(ValueError, match="no regions"):
        AffineSteadyHeat(rectangle_mesh(1, 1, 2, 2), thermal_conductivity={"x": (1.0, 2.0)},
                         prescribed_temperature={0: 1.0})
    q = AffineSteadyHeat(p.mesh, thermal_conductivity={k: (1.0, 2.0) for k in names}, prescribed_temperature=pres)
    with pytest.raises(ValueError, match="outside its bounds"):
        q.parameter_values(thermal_conductivity=[1.0, 3.0, 1.0])
    with pytest.raises(ValueError, match="exactly the parameters"):
        q.parameter_values(thermal_conductivity={"layer0": 1.0})
    with pytest.raises(ValueError, match="method"):
        reduce_steady_heat(q, [[1.0, 1.0, 1.0]], method="svd")
    with pytest.raises(ValueError, match="relative_tolerance"):
        reduce_steady_heat(q, [[1.0, 1.0, 1.0]], relative_tolerance=0.0)
    with pytest.raises(ValueError, match="iteration_limit"):
        reduce_steady_heat(q, [[1.0, 1.0, 1.0]], iteration_limit=0)
    with pytest.raises(ValueError, match="training is empty"):
        reduce_steady_heat(q, [])
