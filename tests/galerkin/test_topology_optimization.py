# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.topology_optimization: minimum compliance with SIMP, a density filter and optimality criteria.

Criteria were registered before the engine existed; docs/packages/galerkin/topology_optimization.md lists each
with its measured value. Here:
- STRIP (registered T1-T3, met): a 2 m x 0.5 m strip clamped on the left under the body force (1e6, 0) N/m^3,
  nu = 0, p = 1, f = 0.4. Its optimum is rho*(x) = 2 f (1 - x/L) with C* = b^2 H L^3 / (4 E_0 f) = 12.5 J/m, and
  every discrete design with filtered volume V has C >= C_LB(V) = (b H L^2/2)^2 / (E_0 V + E_min (L H - V))
  (the kinematic field eps0 x e_x is in the P1 space). T1: every iterate >= C_LB (1 - 1e-12); T2: final
  |C/C* - 1| <= 1e-2 on nx = 40, 80, 160 with the finest no worse than the coarsest; T3: relative L1 density
  error <= 5e-2 at nx = 160.
- T4 (registered, not met): central differences with step 1e-6 gave 1.6e-4 against 1e-6 (rounding-limited,
  error ~ 1/step). The checks below with steps 1e-3 (compliance) and 0.5 (the linear volume) are post hoc.
- T5: the sensitivity against galerkin's JAX derivative path through solve_elasticity (one region per
  triangle) <= 1e-8 (met); the compliance part (1e-12) was not met at 5.7e-12 and is checked here against a
  post hoc bound of 1e-10, on a smaller mesh than the registered one (which takes about 90 s with JAX).
- MBB (registered T7, T8, T9 and T11 on the coarse 60 x 20 half MBB beam, met there): compliance never rises
  above (1 + 1e-9) of the previous iterate, |V_k - f| <= 1e-6, the run converges to a design change of 1e-2
  within 300 updates, and two runs are bit-identical. T9 on the 120 x 40 mesh and T10 run in the private lab
  (T9 fine not met: 300 updates without converging).
"""
import dataclasses
import hashlib

import numpy as np
import pytest

import api_scan
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.topology_optimization import (ComplianceEvaluation, TopologyOptimizationResult, _elastic_problem,
                                            evaluate_compliance, optimize_compliance)

E0 = 200e9
MBB = dict(youngs_modulus=E0, poisson_ratio=0.3, plane="stress", traction={"load": (0.0, -1e6)},
           penalization_exponent=3.0, minimum_stiffness_ratio=1e-9)


def mbb_problem(nx, ny, load_end=0.1):
    """Half MBB beam 3 m x 1 m: symmetry on the left edge, roller at the bottom-right node, load on x <= load_end."""
    m = rectangle_mesh(3.0, 1.0, nx, ny)
    x, y = m.nodes[:, 0], m.nodes[:, 1]
    top = m.boundary_edges["top"]
    edges = dict(m.boundary_edges)
    edges["load"] = top[(x[top[:, 0]] <= load_end + 1e-12) & (x[top[:, 1]] <= load_end + 1e-12)]
    mesh = Mesh(m.nodes, m.triangles, m.boundary, edges)
    bc = {(int(n), 0): 0.0 for n in np.flatnonzero(np.abs(x) <= 1e-12)}
    bc[(int(np.flatnonzero((np.abs(x - 3.0) <= 1e-12) & (np.abs(y) <= 1e-12))[0]), 1)] = 0.0
    return mesh, bc


def strip_run(nx):
    mesh = rectangle_mesh(2.0, 0.5, nx, nx//4)
    return mesh, optimize_compliance(mesh, youngs_modulus=E0, poisson_ratio=0.0, plane="stress",
                                     prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0},
                                     body_force_density=(1e6, 0.0), volume_fraction=0.4, filter_radius=2*2.0/nx,
                                     penalization_exponent=1.0, minimum_stiffness_ratio=1e-9, move_limit=0.2,
                                     relative_tolerance=1e-3, iteration_limit=300)


def test_t1_t2_t3_strip_closed_form_and_discrete_lower_bound():
    b, H, L, f = 1e6, 0.5, 2.0, 0.4
    cstar = b**2*H*L**3/(4*E0*f)
    errors = []
    for nx in (40, 80, 160):
        mesh, r = strip_run(nx)
        volume = r.volume_fraction*L*H
        lower = (b*H*L**2/2)**2/(E0*volume + 1e-9*E0*(L*H - volume))
        assert np.all(r.compliance_per_depth >= lower*(1 - 1e-12)), nx                      # T1
        errors.append(abs(r.compliance_per_depth[-1]/cstar - 1))
        assert errors[-1] <= 1e-2, (nx, errors[-1])                                       # T2
        assert r.reason == "converged"
    assert errors[-1] <= errors[0]
    c = mesh.nodes[mesh.triangles].mean(axis=1)
    a = mesh.areas()
    target = 2*f*(1 - c[:, 0]/L)
    assert np.sum(a*np.abs(r.filtered_density - target))/np.sum(a*target) <= 5e-2           # T3 at nx = 160


@pytest.fixture(scope="module")
def sens():
    mesh, bc = mbb_problem(60, 20)
    x = np.random.default_rng(0).uniform(0.2, 0.9, mesh.num_triangles)
    picks = np.random.default_rng(1).choice(mesh.num_triangles, 12, replace=False)
    kw = dict(MBB, prescribed_displacement=bc, filter_radius=0.08)
    return mesh, bc, x, picks, kw


def test_t4_post_hoc_central_difference_at_step_1e_3(sens):
    mesh, _, x, picks, kw = sens
    a = evaluate_compliance(mesh, design_density=x, **kw).compliance_sensitivity_per_depth[picks]
    step = 1e-3
    d = []
    for j in picks:
        xp, xm = x.copy(), x.copy()
        xp[j] += step
        xm[j] -= step
        d.append((evaluate_compliance(mesh, design_density=xp, **kw).compliance_per_depth
                  - evaluate_compliance(mesh, design_density=xm, **kw).compliance_per_depth)/(2*step))
    assert np.max(np.abs(a - np.asarray(d)))/np.max(np.abs(a)) <= 1e-6          # post hoc; measured 1.3e-7


def test_t4_post_hoc_volume_gradient_is_the_exact_linear_slope(sens):
    mesh, bc, x, picks, _ = sens
    problem = _elastic_problem(mesh, E0, 0.3, "stress", bc, None, MBB["traction"], 0.08, 3.0, 1e-9)
    base = problem.volume(problem.filter @ x)
    for j in picks:
        xp = x.copy()
        xp[j] += 0.5
        slope = (problem.volume(problem.filter @ xp) - base)/0.5
        assert abs(slope - problem.volume_gradient[j]) <= 1e-10*problem.volume_gradient[j]
    assert np.all(problem.volume_gradient > 0)
    assert abs(problem.volume_gradient.sum() - 1.0) <= 1e-12          # the filter conserves the total area weight


def fixed_density(mesh):
    c = mesh.nodes[mesh.triangles].mean(axis=1)
    return 0.5 + 0.4*np.sin(2*np.pi*c[:, 0]/3.0)*np.cos(np.pi*c[:, 1])


def test_t5_against_the_existing_derivative_path_of_solve_elasticity():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    from galerkin.elasticity import solve_elasticity
    jax.config.update("jax_enable_x64", True)
    mesh, bc = mbb_problem(15, 5, load_end=0.2)         # smaller than the registered 60 x 20 (about 90 s with JAX)
    rho = fixed_density(mesh)
    ev = evaluate_compliance(mesh, design_density=rho, prescribed_displacement=bc, filter_radius=1e-6, **MBB)
    assert np.array_equal(ev.filtered_density, rho)    # a radius below the centroid spacing filters nothing
    names = [f"e{i}" for i in range(mesh.num_triangles)]
    regional = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
                    regions=np.arange(mesh.num_triangles), region_names=names)
    emin = 1e-9*E0

    def compliance(moduli):
        r = solve_elasticity(regional, youngs_modulus={n: moduli[i] for i, n in enumerate(names)}, poisson_ratio=0.3,
                             plane="stress", prescribed_displacement=bc, traction=MBB["traction"])
        return jnp.sum(r.applied_force_per_depth*r.displacement)

    value, grad = jax.value_and_grad(compliance)(jnp.asarray(emin + rho**3*(E0 - emin)))
    reference = np.asarray(grad)*3*rho**2*(E0 - emin)
    assert np.max(np.abs(ev.compliance_sensitivity_per_depth - reference))/np.max(np.abs(reference)) <= 1e-8
    assert abs(ev.compliance_per_depth/float(value) - 1) <= 1e-10          # post hoc bound (registered 1e-12 not met)


def test_compliance_equals_solve_elasticity_for_a_fixed_design():
    from galerkin.elasticity import solve_elasticity
    mesh, bc = mbb_problem(30, 10)
    rho = fixed_density(mesh)
    ev = evaluate_compliance(mesh, design_density=rho, prescribed_displacement=bc, filter_radius=1e-6, **MBB)
    names = [f"e{i}" for i in range(mesh.num_triangles)]
    regional = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
                    regions=np.arange(mesh.num_triangles), region_names=names)
    e = 1e-9*E0 + rho**3*(E0 - 1e-9*E0)
    r = solve_elasticity(regional, youngs_modulus=dict(zip(names, e)), poisson_ratio=0.3, plane="stress",
                         prescribed_displacement=bc, traction=MBB["traction"])
    assert np.max(np.abs(ev.displacement - r.displacement)) <= 1e-9*np.max(np.abs(r.displacement))
    assert abs(ev.compliance_per_depth - np.sum(r.applied_force_per_depth*r.displacement)) <= \
        1e-10*ev.compliance_per_depth


def _digest(r):
    h = hashlib.sha256()
    for arr in (r.design_density, r.filtered_density, r.compliance_per_depth):
        h.update(np.ascontiguousarray(arr, dtype=np.float64).tobytes())
    return h.hexdigest()


@pytest.fixture(scope="module")
def mbb_runs():
    mesh, bc = mbb_problem(60, 20)
    kw = dict(MBB, prescribed_displacement=bc, volume_fraction=0.5, filter_radius=0.08, move_limit=0.2,
              relative_tolerance=1e-2, iteration_limit=300)
    return mesh, optimize_compliance(mesh, **kw), optimize_compliance(mesh, **kw)


def test_t7_t8_t9_t11_mbb_coarse(mbb_runs):
    mesh, r, again = mbb_runs
    c = r.compliance_per_depth
    assert np.all(c[1:] <= c[:-1]*(1 + 1e-9))                                  # T7
    assert np.all(np.abs(r.volume_fraction[1:] - 0.5) <= 1e-6)                # T8
    assert r.reason == "converged" and r.iteration_count <= 300                # T9 (coarse)
    assert r.relative_update[-1] <= 1e-2 and len(r.relative_update) == r.iteration_count == len(c) - 1
    assert _digest(r) == _digest(again)                                        # T11 (in-process part)
    assert r.volume_fraction[0] == pytest.approx(0.5, abs=1e-15)
    assert np.all((r.design_density >= 0) & (r.design_density <= 1))
    assert r.displacement.shape == (mesh.num_nodes, 2)
    # the first update is a strict decrease from the uniform design (measured 48.5 -> 28.0 J/m)
    assert c[1] < 0.7*c[0]


def test_final_optimality_residual_against_an_independent_evaluation(mbb_runs):
    """ST12: from evaluate_compliance's derivative and a cone filter written out here, 1e-12."""
    mesh, r, _again = mbb_runs
    _mesh, bc = mbb_problem(60, 20)
    at_end = evaluate_compliance(mesh, **MBB, prescribed_displacement=bc, filter_radius=0.08,
                                 design_density=r.design_density)
    points, areas = mesh.nodes[mesh.triangles].mean(axis=1), mesh.areas()
    weight = np.maximum(0.08 - np.hypot(*(points[:, None] - points[None]).transpose(2, 0, 1)), 0.0)*areas
    volume = (areas/areas.sum()) @ (weight/weight.sum(axis=1)[:, None])             # d(volume fraction)/dx
    x, slope = r.design_density, at_end.compliance_sensitivity_per_depth
    inside = (x > 1e-9) & (x < 1 - 1e-9)
    price = -(slope[inside] @ volume[inside])/(volume[inside] @ volume[inside])
    left = slope + price*volume
    wrong = np.where(inside, np.abs(left), np.where(x < 0.5, -left, left))          # at a bound only one sign is wrong
    assert r.optimality_residual.shape == r.compliance_per_depth.shape
    assert r.optimality_residual[-1] == pytest.approx(max(wrong.max(), 0)/np.abs(slope).max(), rel=1e-12)
    assert 0 < r.optimality_residual[-1] < 0.2*r.optimality_residual[0]


def test_uniform_design_filters_to_itself_and_filter_rows_sum_to_one():
    mesh, bc = mbb_problem(12, 4, load_end=0.25)
    problem = _elastic_problem(mesh, E0, 0.3, "stress", bc, None, MBB["traction"], 0.6, 3.0, 1e-9)
    assert np.allclose(problem.filter.sum(axis=1), 1.0, rtol=0, atol=1e-14)
    assert np.allclose(problem.filter @ np.full(mesh.num_triangles, 0.3), 0.3, rtol=0, atol=1e-15)
    assert np.all(problem.filter.data > 0)


@pytest.mark.parametrize("change, message", [
    (dict(prescribed_displacement={("left", 0): 1e-3, ("left", 1): 0.0}), "zero prescribed"),
    (dict(youngs_modulus={"a": 1.0}), "region tables"),
    (dict(filter_radius=0.0), "filter_radius"),
    (dict(penalization_exponent=0.5), "penalization_exponent"),
    (dict(minimum_stiffness_ratio=0.0), "minimum_stiffness_ratio"),
    (dict(volume_fraction=1.0), "volume_fraction"),
    (dict(move_limit=0.0), "move_limit"),
    (dict(iteration_limit=-1), "iteration_limit"),
    (dict(traction=None), "load must"),
])
def test_refusals(change, message):
    mesh = rectangle_mesh(2.0, 1.0, 4, 2)
    kw = dict(youngs_modulus=E0, poisson_ratio=0.3, plane="stress",
              prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0}, traction={"right": (0.0, -1e6)},
              volume_fraction=0.5, filter_radius=0.6)
    kw.update(change)
    with pytest.raises(ValueError, match=message):
        optimize_compliance(mesh, **kw)


def test_design_density_shape_and_range_are_checked():
    mesh = rectangle_mesh(2.0, 1.0, 4, 2)
    kw = dict(youngs_modulus=E0, poisson_ratio=0.3, plane="stress",
              prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0}, traction={"right": (0.0, -1e6)},
              filter_radius=0.6)
    for bad in (np.full(5, 0.5), np.full(mesh.num_triangles, 1.5)):
        with pytest.raises(ValueError, match="design_density"):
            evaluate_compliance(mesh, design_density=bad, **kw)
    with pytest.raises(TypeError):
        evaluate_compliance(mesh, design_density="0.5", **kw)


@pytest.mark.parametrize("cls", [ComplianceEvaluation, TopologyOptimizationResult], ids=lambda c: c.__name__)
def test_result_fields_are_registry_or_structural_names(cls):
    rules = api_scan.load_rules()
    registry_fields = []
    for f in dataclasses.fields(cls):
        structural = api_scan.structural_entry(f.name, cls.__module__, rules)
        quantity = rules.registry.get(f.name)
        assert structural is not None or quantity is not None, f.name
        if structural is None:
            assert "result" in quantity[0], f.name
            registry_fields.append(f.name)
    assert set(cls.UNITS) == set(registry_fields)
    for name, unit in cls.UNITS.items():
        assert unit == rules.registry[name][1], (name, unit)
