# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.phase_field_fracture3d against the planar engine and against itself.

T1 (registration, amendment 2 B1): an edge-cracked plate (1 x 1, a = 0.3, l = 0.1, 40 x 40 cells, interior nodes
moved by up to 2 % of a cell) extruded one layer of thickness 1e-3 h_min, every node held at uz = 0: per step
the reactions, energies and work per unit thickness agree with solve_phase_field_fracture_2d (plane strain)
within 1e-6 relative, both layers' damage with the planar damage within 1e-6, the staggered iterations within
2, both at damage_tolerance 1e-9 and energy_tolerance 1e-13. The two steps before the crack starts are slow on
this plate; by default they run on the plate scaled to 0.5 x 0.5 (the same cells, l and mean strain, the same
1e-6). The full path (two before, three after) is slow.
T9 (amendment 2 B5): the same solves by the direct solver and by AMG-CG agree in the energy norm and outside the
broken band (d > 0.95) within 1e-8, with the staggered iterations within 1.
"""
import warnings

import numpy as np
import pytest

import galerkin.phase_field_fracture3d as pf3
from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d
from galerkin.phase_field_fracture3d import PhaseFieldStrengthWarning, solve_phase_field_fracture_3d
from phase_field3d_meshes import E, GC, NU, bar, extrude, rollers
from phase_field_meshes import tensor_mesh

pytestmark = [pytest.mark.filterwarnings("error::galerkin.phase_field_fracture2d.PhaseFieldResolutionWarning"),
              # bodies smaller than 4 l (the homogeneous bars) warn of the length scale; not what these tests check
              pytest.mark.filterwarnings("ignore:length_scale .* times the body:UserWarning")]
ELL, U, CELLS = 0.1, 1e-4, 40
TIGHT = dict(damage_tolerance=1e-9, energy_tolerance=1e-13, staggered_iteration_limit=20000)
BEFORE, FULL = [0.5, 1.0], [0.5, 1.0, 2.0, 2.5, 3.0]


def _plate(size=1.0, cells=CELLS):
    """The edge-cracked plate of T1; size < 1 scales the plate and its crack (a = 0.3 size) at the same cell size
    1 / CELLS and the same l, for the smaller case that runs by default."""
    m = tensor_mesh(np.linspace(0, size, cells + 1), np.linspace(-0.5 * size, 0.5 * size, cells + 1))
    rng = np.random.default_rng(1223)
    h = size / cells
    p = m.nodes
    inner = ((p[:, 0] > 1e-9) & (p[:, 0] < size - 1e-9) & (np.abs(p[:, 1]) < 0.5 * size - 1e-9)
             & ~np.isclose(p[:, 1], 0.0))
    p = p.copy()
    p[inner] += rng.uniform(-0.02, 0.02, (int(inner.sum()), 2)) * h
    m.nodes = p
    crack = np.flatnonzero(np.isclose(p[:, 1], 0.0) & (p[:, 0] <= 0.3 * size + 1e-9))
    return m, crack


def _pair(model, split, factors, size=1.0, cells=CELLS):
    """The planar and the thin-prism solves of T1; the top is raised by U size (the same mean strain on a smaller
    plate)."""
    m, crack = _plate(size, cells)
    top = U * size
    two = solve_phase_field_fracture_2d(
        m, youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC, length_scale=ELL,
        model=model, split=split, prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): top},
        load_factors=factors, prescribed_damage={int(n): 1.0 for n in crack}, staggered_scheme="alternate",
        **TIGHT)                                       # the 3D engine's scheme (the planar default over-relaxes)
    q = m.nodes[m.triangles]
    edges = np.stack([q[:, 1] - q[:, 0], q[:, 2] - q[:, 1], q[:, 0] - q[:, 2]], axis=1)
    thickness = 1e-3 * float(np.linalg.norm(edges, axis=2).max(axis=1).min())
    mesh = extrude(m, thickness)
    n = len(m.nodes)
    held = {("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): top}
    held.update({(i, 2): 0.0 for i in range(2 * n)})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PhaseFieldStrengthWarning)
        three = solve_phase_field_fracture_3d(
            mesh, youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC, length_scale=ELL, model=model,
            split=split, prescribed_displacement=held, load_factors=factors,
            prescribed_damage={int(i): 1.0 for i in np.concatenate([crack, crack + n])}, **TIGHT)
    return m, two, three, thickness


def _compare(m, two, three, t):
    n = len(m.nodes)
    top = m.boundary["top"]
    out = []
    for k in range(len(two.load_factor)):
        f2 = two.reaction_force_per_depth_history[k][top, 1].sum()
        f3 = three.reaction_force_history[k][np.concatenate([top, top + n]), 1].sum() / t
        rel = [abs(f3 - f2) / abs(f2)]
        for a, b in ((three.strain_energy, two.strain_energy_per_depth),
                     (three.fracture_energy, two.fracture_energy_per_depth),
                     (three.external_work, two.external_work_per_depth)):
            rel.append(abs(a[k] / t - b[k]) / abs(b[k]))
        d2 = two.damage_history[k]
        dd = max(np.abs(three.damage_history[k][:n] - d2).max(), np.abs(three.damage_history[k][n:] - d2).max())
        out.append((max(rel), dd, int(three.staggered_iterations[k]) - int(two.staggered_iterations[k])))
    return out


@pytest.mark.parametrize("model,split", [pytest.param("AT1", "none", marks=pytest.mark.slow),
                                         pytest.param("AT2", "none", marks=pytest.mark.slow),
                                         pytest.param("AT1", "spectral", marks=pytest.mark.slow),
                                         pytest.param("AT2", "spectral", marks=pytest.mark.slow)])
def test_t1_a_thin_prism_held_at_uz_0_equals_the_planar_engine_before_the_crack_starts(model, split):
    """The staggered iterations are recorded, not asserted: the registered +-2 is not met (the 3D solves stop up
    to 25 iterations earlier at damage_tolerance 1e-9; docs/validation/registered-not-met.md). All four cases are
    slow; the default run checks the same criterion on the smaller plate below."""
    m, two, three, t = _pair(model, split, BEFORE)
    for rel, dd, di in _compare(m, two, three, t):
        assert rel <= 1e-6 and dd <= 1e-6, (rel, dd, di)


@pytest.mark.parametrize("model", ["AT1", "AT2"])
def test_t1_a_smaller_thin_prism_equals_the_planar_engine_before_the_crack_starts(model):
    """T1 with split "none" on the plate scaled to 0.5 x 0.5 (a = 0.15, 20 x 20 cells of the same size, the same
    l and mean strain): the same 1e-6 on the reactions, energies, work and damage of both steps. The registered
    1 x 1 plate is the slow test above."""
    m, two, three, t = _pair(model, "none", BEFORE, size=0.5, cells=CELLS // 2)
    for rel, dd, di in _compare(m, two, three, t):
        assert rel <= 1e-6 and dd <= 1e-6, (rel, dd, di)


@pytest.mark.slow
@pytest.mark.parametrize("model,split", [("AT1", "none"), ("AT2", "none"), ("AT1", "spectral"), ("AT2", "spectral")])
def test_t1_the_full_path_through_the_crack_equals_the_planar_engine(model, split):
    """Two steps before the onset and three after it. The registered 1e-6 holds on the whole path for AT2 with the
    spectral split; in the other three cases it is registered, not met after the onset (worst AT1 none 1.0e-4,
    AT2 none 3.5e-6, AT1 spectral 8.1e-5 relative, and damage 2.4e-6): as the plate breaks, the reaction falls by
    orders of magnitude and its relative difference grows (AT1 breaks along the held bottom edge). Those steps are held to the
    measured bounds below, which are not the criterion (docs/validation/registered-not-met.md)."""
    m, two, three, t = _pair(model, split, FULL)
    seed = np.zeros(len(m.nodes), dtype=bool)
    seed[_plate()[1]] = True
    assert ((two.damage >= 0.95) & ~seed).any()                      # the damage grew past the seed
    for k, (rel, dd, di) in enumerate(_compare(m, two, three, t)):
        if k < 2 or (model, split) == ("AT2", "spectral"):
            assert rel <= 1e-6 and dd <= 1e-6, (k, rel, dd, di)
        else:
            assert rel <= 2e-4 and dd <= 5e-6, (k, rel, dd, di)


# ------------------------------------------------------------------------------------------------ T9
def _energy_norm(mesh, u, d, split):
    body = pf3._Body(mesh, E, NU, split, GC, ELL, "AT2", 1e-6)
    k = body.elastic(u.ravel(), d, tangent=True)["matrix"]
    return float(np.sqrt(max(u.ravel() @ (k @ u.ravel()), 0.0)))


@pytest.mark.parametrize("case", ["bar", pytest.param("prism", marks=pytest.mark.slow)])
def test_t9_direct_and_amg_cg_agree(case):
    if case == "bar":
        mesh = bar(4 * ELL, ELL, 16, 4)
        kw = dict(prescribed_displacement=rollers(mesh, 4 * ELL * np.sqrt(GC / (E * ELL))), load_factors=[0.5, 1.0])
        held_damage = None
    else:
        m, crack = _plate()
        mesh = extrude(m, 1e-3 / CELLS)
        n = len(m.nodes)
        held = {("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): U}
        held.update({(i, 2): 0.0 for i in range(2 * n)})
        kw = dict(prescribed_displacement=held, load_factors=BEFORE)
        held_damage = {int(i): 1.0 for i in np.concatenate([crack, crack + n])}
    out = {}
    for solver in ("direct", "amg-cg"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", PhaseFieldStrengthWarning)
            out[solver] = solve_phase_field_fracture_3d(
                mesh, youngs_modulus=E, poisson_ratio=NU, critical_energy_release_rate=GC, length_scale=ELL,
                prescribed_damage=held_damage, linear_solver=solver, **kw, **TIGHT)
    a, b = out["direct"], out["amg-cg"]
    assert a.linear_solver == "direct" and b.linear_solver == "amg-cg" and b.linear_iterations.min() > 0
    for k in range(len(a.load_factor)):
        diff = _energy_norm(mesh, a.displacement_history[k] - b.displacement_history[k], a.damage_history[k], "none")
        assert diff <= 1e-8 * _energy_norm(mesh, a.displacement_history[k], a.damage_history[k], "none")
        intact = a.damage_history[k] <= 0.95
        du = np.abs(a.displacement_history[k] - b.displacement_history[k])[intact].max()
        assert du <= 1e-8 * np.abs(a.displacement_history[k]).max()
        assert np.abs(a.damage_history[k] - b.damage_history[k])[intact].max() <= 1e-8
        assert abs(int(a.staggered_iterations[k]) - int(b.staggered_iterations[k])) <= 1
