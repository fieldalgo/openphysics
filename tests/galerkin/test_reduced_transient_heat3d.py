# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reduced basis (POD-greedy) for transient 3D heat against the public backward Euler solver.

The cases (T1, T2, T2f), gates and predictions were registered before any code or result; see
docs/packages/galerkin/reduced_transient_heat3d.md. Training: 256 log-uniform parameters (seed 0). Test set:
64 log-uniform parameters (seed 1), disjoint from the training set. The space-time norm is
|||v|||^2 = ||v^K||_M^2 + sum_k dt ||v^k||_mu^2 on the free nodes, of T - lift (lift = 300 K here).
"""
import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.reduced_transient_heat3d import ReducedTransientHeat3DResult, build_reduced_transient_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d

T0 = 300.0


def regioned(box, labels, names):
    return Mesh3D(box.nodes, box.tets, regions=labels, region_names=names, tagged_faces=box.tagged_faces)


def slab():
    box = box_mesh(1.0, 0.1, 0.1, 40, 2, 2)
    centroid = box.nodes[box.tets].mean(axis=1)
    return regioned(box, (centroid[:, 0] > 0.5).astype(int), ["a", "b"])


def halves(n=16):
    box = box_mesh(1.0, 1.0, 0.25, n, n, n//4)
    centroid = box.nodes[box.tets].mean(axis=1)
    return regioned(box, (centroid[:, 0] > 0.5).astype(int), ["left", "right"])


CASES = {
    "T1": dict(mesh=slab, names=("a", "b", "x1"), fixed="x0", capacity=1e6, time=np.linspace(0.0, 2000.0, 41),
               range={"thermal_conductivity": {"a": (1.0, 10.0), "b": (1.0, 10.0)},
                      "heat_transfer_coefficient": {"x1": (10.0, 100.0)}},
               source=None, ambient={"x1": 400.0}),
    "T2": dict(mesh=halves, names=("left", "right", "z1"), fixed="z0", capacity=2e6, time=np.linspace(0.0, 1.25e5, 51),
               range={"thermal_conductivity": {"left": (0.5, 2.0), "right": (0.5, 2.0)},
                      "heat_transfer_coefficient": {"z1": (5.0, 50.0)}},
               source={"left": 1e5, "right": 0.0}, ambient={"z1": 290.0}),
}


def build(case, mesh=None, **options):
    spec = CASES[case]
    mesh = spec["mesh"]() if mesh is None else mesh
    model = build_reduced_transient_heat_3d(
        mesh, parameter_range=spec["range"], volumetric_heat_capacity=spec["capacity"], time=spec["time"],
        initial_temperature=T0, prescribed_temperature={int(i): T0 for i in mesh.boundary[spec["fixed"]]},
        heat_source_density=spec["source"], ambient_temperature=spec["ambient"], **options)
    return mesh, model


def full(case, mesh, mu):
    spec = CASES[case]
    region, tag = spec["names"][:2], spec["names"][2]
    return solve_transient_heat_3d(
        mesh, thermal_conductivity=dict(zip(region, mu[:2])), volumetric_heat_capacity=spec["capacity"],
        time=spec["time"], initial_temperature=np.full(mesh.num_nodes, T0),
        prescribed_temperature={int(i): T0 for i in mesh.boundary[spec["fixed"]]},
        heat_source_density=spec["source"], convection={tag: (mu[2], spec["ambient"][tag])}).temperature


def sample_set(bounds, seed=1, size=64):
    logs = np.log(np.asarray(bounds))
    return np.exp(logs[:, 0] + np.random.default_rng(seed).random((size, len(logs)))*(logs[:, 1] - logs[:, 0]))


def online(case, model, mu, reconstruct=True):
    names = CASES[case]["names"]
    return model.solve(thermal_conductivity=dict(zip(names[:2], mu[:2])),
                       heat_transfer_coefficient={names[2]: mu[2]}, reconstruct=reconstruct)


def space_time(model, mu, history):
    """|||w||| of a (K+1, nodes) temperature history (free nodes, minus T0)."""
    affine = model._affine
    free = affine.pieces.free
    w = history[:, free] - T0
    stiffness = sum(t*op for t, op in zip(mu, affine.operators))
    dt = affine.dt
    final = w[-1]
    return np.sqrt(final @ (affine.mass @ final) + dt*sum(v @ (stiffness @ v) for v in w[1:]))


@pytest.fixture(scope="module", params=["T1", "T2"])
def built(request):
    mesh, model = build(request.param)
    return request.param, mesh, model


def test_gates_on_the_test_set(built, record_property):
    # Registered: (1) N <= max_basis (default 80; predictions T1 <= 15, T2 <= 40, reported); (2) eta >= 1 where the
    # relative error exceeds 1e-12; (3) max eta <= 100 (empirical); (4) relative space-time error <= 1e-4 and
    # final-time nodal error / max|T_h^K - 300| <= 1e-3 at every test parameter, with the count of relative bounds
    # above 1e-5 reported. Failing parameters are listed with their values.
    case, mesh, model = built
    assert model.reduced_basis_size <= 80
    tests = sample_set(model.parameter_bounds)
    assert not (tests[:, None, :] == model.training_parameters[None]).all(axis=2).any()
    rows = []
    for mu in tests:
        exact = full(case, mesh, mu)
        result = online(case, model, mu)
        error = space_time(model, mu, result.temperature - exact + T0)
        size = space_time(model, mu, exact)
        reduced_size = space_time(model, mu, result.temperature)
        rows.append({"mu": mu.tolist(), "relative": error/size, "bound": result.relative_error_bound,
                     "eta": result.relative_error_bound*reduced_size/error if error else np.inf,
                     "final_nodal": float(np.max(np.abs(result.temperature[-1] - exact[-1]))
                                          / np.max(np.abs(exact[-1] - T0)))})
    kept = [r for r in rows if r["relative"] > 1e-12]
    etas = [r["eta"] for r in kept]
    failing = [r for r in rows if r["relative"] > 1e-4 or r["final_nodal"] > 1e-3]
    summary = {"basis_size": model.reduced_basis_size, "training_bound_max": float(model.training_bound.max()),
               "relative_max": max(r["relative"] for r in rows), "final_nodal_max": max(r["final_nodal"] for r in rows),
               "bound_max": max(r["bound"] for r in rows), "bound_median": float(np.median([r["bound"] for r in rows])),
               "bound_above_tolerance": [r for r in rows if r["bound"] > 1e-5],
               "eta_min": min(etas, default=None), "eta_median": float(np.median(etas)) if etas else None,
               "eta_max": max(etas, default=None), "excluded": len(rows) - len(kept), "failing": failing}
    record_property(case, summary)
    assert all(e >= 1.0 for e in etas), summary
    assert not failing, failing
    assert max(etas, default=0.0) <= 100.0, summary


def test_full_trajectory_matches_the_engine(built):
    # Registered (5): the adapter's backward Euler trajectory equals solve_transient_heat_3d to <= 1e-10 (max over
    # steps and nodes, relative to max|T - 300|) at mu_bar and 4 test parameters.
    case, mesh, model = built
    affine = model._affine
    for mu in [model.reference_parameter, *sample_set(model.parameter_bounds)[:4]]:
        exact = full(case, mesh, mu)
        trajectory = affine.trajectory(mu)
        ours = np.stack([affine.reconstruct(trajectory[:, k]) for k in range(trajectory.shape[1])])
        assert np.max(np.abs(ours - exact))/np.max(np.abs(exact - T0)) <= 1e-10


def test_properties(built):
    # Registered (6): X-orthonormal basis to 1e-12; same-seed builds bit identical in one process.
    case, mesh, model = built
    gram = model.basis.T @ (model._affine.inner @ model.basis)
    assert np.max(np.abs(gram - np.eye(len(gram)))) <= 1e-12
    _, again = build(case, mesh)
    assert np.array_equal(model.basis, again.basis)
    assert np.array_equal(model.chosen_parameters, again.chosen_parameters)
    assert np.array_equal(model.training_bound, again.training_bound)


def test_result_surface(built):
    case, mesh, model = built
    mu = model.reference_parameter
    result = online(case, model, mu)
    assert isinstance(result, ReducedTransientHeat3DResult)
    steps = len(CASES[case]["time"])
    assert result.temperature.shape == (steps, mesh.num_nodes)
    assert result.reduced_coefficients.shape == (steps, model.reduced_basis_size)
    assert not result.temperature.flags.writeable
    bare = online(case, model, mu, reconstruct=False)
    assert bare.temperature is None and bare.relative_error_bound == result.relative_error_bound
    import json
    from importlib import resources
    quantities = json.loads(resources.files("physmat").joinpath("quantities.json").read_text())["quantities"]
    for name, unit in result.units.items():
        assert name in quantities and quantities[name]["unit"] == unit, name


def test_refusals():
    mesh = slab()
    spec = CASES["T1"]
    fixed = {int(i): T0 for i in mesh.boundary["x0"]}
    ok = dict(parameter_range=spec["range"], volumetric_heat_capacity=1e6, time=spec["time"], initial_temperature=T0,
              prescribed_temperature=fixed, ambient_temperature={"x1": 400.0})
    with pytest.raises(ValueError, match="uniform grid"):
        build_reduced_transient_heat_3d(mesh, **{**ok, "time": [0.0, 1.0, 3.0]})
    with pytest.raises(ValueError, match="increase strictly"):
        build_reduced_transient_heat_3d(mesh, **{**ok, "time": [0.0, 0.0, 1.0]})
    with pytest.raises(ValueError, match="initial_temperature"):
        build_reduced_transient_heat_3d(mesh, **{**ok, "initial_temperature": np.full(mesh.num_nodes, np.nan)})
    with pytest.raises(ValueError, match="volumetric_heat_capacity"):
        build_reduced_transient_heat_3d(mesh, **{**ok, "volumetric_heat_capacity": 0.0})
    with pytest.raises(ValueError, match="0 < low <= high"):
        build_reduced_transient_heat_3d(mesh, **{**ok, "parameter_range": {
            "thermal_conductivity": {"a": (0.0, 1.0), "b": (1.0, 2.0)}, "heat_transfer_coefficient": {"x1": (1, 2)}}})
    with pytest.raises(ValueError, match="max_basis 1 reached"):
        build_reduced_transient_heat_3d(mesh, **ok, max_basis=1)
    with pytest.raises(ValueError, match="relative_tolerance"):
        build_reduced_transient_heat_3d(mesh, **ok, relative_tolerance=-1.0)
    with pytest.raises(TypeError, match="SI numbers only"):
        build_reduced_transient_heat_3d(mesh, **{**ok, "volumetric_heat_capacity": "1 MJ/(m^3 K)"})
    with pytest.raises(TypeError, match="P1 galerkin.Mesh3D"):
        build_reduced_transient_heat_3d(object(), **ok)
    _, model = build("T1", mesh)
    with pytest.raises(ValueError, match="outside the trained range"):
        model.solve(thermal_conductivity={"a": 20.0, "b": 2.0}, heat_transfer_coefficient={"x1": 20.0})


@pytest.mark.slow
def test_speed_reported(record_property):
    # Registered (8), reported only: medians over 16 test parameters on T2 and T2f (32 x 32 x 8); prediction
    # full/online >= 100 on T2f.
    import platform
    import time
    report = {"platform": f"{platform.machine()} {platform.system()} Python {platform.python_version()}"}
    for label, n in (("T2", 16), ("T2f", 32)):
        mesh = halves(n)
        start = time.perf_counter()
        _, model = build("T2", mesh)
        offline = time.perf_counter() - start
        bare, rebuilt, whole = [], [], []
        for mu in sample_set(model.parameter_bounds)[:16]:
            start = time.perf_counter()
            online("T2", model, mu, reconstruct=False)
            bare.append(time.perf_counter() - start)
            start = time.perf_counter()
            online("T2", model, mu)
            rebuilt.append(time.perf_counter() - start)
            start = time.perf_counter()
            full("T2", mesh, mu)
            whole.append(time.perf_counter() - start)
        report[label] = {"nodes": mesh.num_nodes, "basis_size": model.reduced_basis_size, "offline_s": offline,
                         "online_s": float(np.median(bare)), "reconstruct_s": float(np.median(rebuilt)),
                         "full_s": float(np.median(whole)), "full_over_online": float(np.median(whole)/np.median(bare))}
    record_property("speed", report)
