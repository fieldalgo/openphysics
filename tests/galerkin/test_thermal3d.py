# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D P1 steady heat (docs/packages/galerkin/thermal3d.md) against refsol.thermal3d.

M4  manufactured sine product on an extruded box: L2 order >= 1.8, H1 order >= 0.9
    over sizes 0.2, 0.1, 0.05; layered slab along z exact to <= 1e-10; heat balance
    <= 1e-10 on every solve.
M5  refusals: bad regions, nodes off the boundary, conflicting face temperatures,
    an unanchored component, live inputs.
"""
import sys
import types

import numpy as np
import pytest

from galerkin import Mesh3D, box_mesh, from_mesher
from galerkin.kernels import dirichlet_from_faces, source_load_3d
from galerkin.thermal3d import solve_steady_heat_3d

meshine = pytest.importorskip("meshine")
refsol = pytest.importorskip("refsol")
from refsol import thermal3d as exact  # noqa: E402

LENGTHS = (1.0, 0.8, 0.6)


def extruded(h, z=(0.0, LENGTHS[2]), materials=None):
    from meshine import Domain, box_sides, extrude, generate, rectangle
    d = Domain(size=h)
    d.add_region("box", rectangle(0, 0, LENGTHS[0], LENGTHS[1]))
    return from_mesher(extrude(generate(d, box_sides(0, LENGTHS[0], 0, LENGTHS[1])), list(z),
                               materials, size=h))


def _tet_rule():
    """Collapsed 4x4x4 Gauss rule on the reference tetrahedron: barycentric weights summing to 1/6."""
    x, w = np.polynomial.legendre.leggauss(4)
    x, w = 0.5 * (x + 1), 0.5 * w
    u, v, s = np.meshgrid(x, x, x, indexing="ij")
    wu, wv, ws = np.meshgrid(w, w, w, indexing="ij")
    a, b, c = u, v * (1 - u), s * (1 - u) * (1 - v)
    weight = (wu * wv * ws * (1 - u) ** 2 * (1 - v)).ravel()
    lam = np.stack([1 - a - b - c, a, b, c], axis=-1).reshape(-1, 4)
    return lam, weight


def _errors(mesh, result, k):
    lam, wq = _tet_rule()
    p = mesh.nodes[mesh.tets]
    vol6 = 6.0 * mesh.volumes()
    xq = np.einsum("qk,tkd->tqd", lam, p)
    fields = exact.sine_product(xq.reshape(-1, 3), length=LENGTHS, thermal_conductivity=k, reference_temperature=300.0, temperature_difference=1.0)
    u = fields.temperature.reshape(xq.shape[:2])
    gu = -fields.heat_flux.reshape(xq.shape) / k
    uh = np.einsum("qk,tk->tq", lam, result.temperature[mesh.tets])
    guh = -result.heat_flux / k
    e2 = ((uh - u) ** 2 * wq * vol6[:, None]).sum()
    g2 = (((guh[:, None, :] - gu) ** 2).sum(axis=2) * wq * vol6[:, None]).sum()
    return np.sqrt(e2), np.sqrt(g2)


def _manufactured(h, k=2.5):
    mesh = extruded(h)
    source = lambda c: exact.sine_product(c, length=LENGTHS, thermal_conductivity=k, reference_temperature=300.0, temperature_difference=1.0).heat_source_density
    bc = dirichlet_from_faces(mesh, dict.fromkeys(mesh.tagged_faces, 300.0))
    result = solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=bc, heat_source_density=source)
    assert result.relative_conservation_residual <= 1e-10
    return mesh, result


@pytest.mark.slow
def test_m4_manufactured_sine_product_converges_at_second_order():
    sizes = (0.2, 0.1, 0.05)
    l2, h1 = zip(*(_errors(*_manufactured(h), 2.5) for h in sizes))
    order_l2 = np.polyfit(np.log(sizes), np.log(l2), 1)[0]
    order_h1 = np.polyfit(np.log(sizes), np.log(h1), 1)[0]
    print(f"M4 L2 {list(l2)} order {order_l2:.3f}; H1 {list(h1)} order {order_h1:.3f}")
    assert order_l2 >= 1.8, (order_l2, l2)
    assert order_h1 >= 0.9, (order_h1, h1)


def test_manufactured_solution_on_a_coarse_mesh_is_close_and_balanced():
    mesh, result = _manufactured(0.2)
    nodal = exact.sine_product(mesh.nodes, length=LENGTHS, thermal_conductivity=2.5, reference_temperature=300.0, temperature_difference=1.0).temperature
    assert np.abs(result.temperature - nodal).max() < 0.2       # amplitude 1 K, h = 0.2 m
    assert np.array_equal(result.prescribed_node_ids, mesh.boundary_nodes())
    assert abs(result.generated_heat_rate.sum() + result.reaction_heat_rate.sum()) <= 1e-10 * np.abs(result.generated_heat_rate).sum()
    # the source load integrates Q exactly for a constant per tetrahedron
    assert abs(result.generated_heat_rate.sum() - (result.heat_source_density * mesh.volumes()).sum()) <= 1e-12 * abs(result.generated_heat_rate).sum()
    assert np.all(result.reaction_heat_rate[np.setdiff1d(np.arange(mesh.num_nodes), result.prescribed_node_ids)] == 0)


def test_m4_layered_slab_is_reproduced_exactly():
    z = (0.0, 0.2, 0.3, 0.6)
    k = {"substrate": 1.0, "die": 0.01, "mold": 0.5}
    mesh = extruded(0.15, z, {"box": ["substrate", "die", "mold"]})
    bc = dirichlet_from_faces(mesh, {"z0": 320.0, "z1": 300.0})
    result = solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=bc)
    fields = exact.layered_slab(mesh.nodes, position=z, thermal_conductivity=[k[n] for n in
                                ("substrate", "die", "mold")], prescribed_temperature=(320.0, 300.0))
    error = np.abs(result.temperature - fields.temperature).max() / 20.0
    centroids = mesh.nodes[mesh.tets].mean(axis=1)
    flux_error = np.abs(result.heat_flux - exact.layered_slab(
        centroids, position=z, thermal_conductivity=[1.0, 0.01, 0.5],
        prescribed_temperature=(320.0, 300.0)).heat_flux).max() / abs(fields.heat_flux[0, 2])
    print(f"M4 layered slab temperature error {error:.3e}, flux error {flux_error:.3e}, "
          f"balance {result.relative_conservation_residual:.3e}")
    assert error <= 1e-10
    assert flux_error <= 1e-9
    assert result.relative_conservation_residual <= 1e-10
    # reactions: heat enters at the hot face and leaves at the cold one, flux x area
    area = LENGTHS[0] * LENGTHS[1]
    hot = result.reaction_heat_rate[np.unique(mesh.tagged_faces["z0"])].sum()
    assert abs(hot - fields.heat_flux[0, 2] * area) <= 1e-9 * abs(hot)
    assert np.array_equal(result.thermal_conductivity, mesh.by_region(k))


def test_region_sources_on_the_box_mesh_balance_and_use_every_region():
    base = box_mesh(*LENGTHS, 4, 3, 3)
    regions = (base.nodes[base.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh = Mesh3D(base.nodes, base.tets, base.boundary, regions, ["left", "right"],
                  tagged_faces=base.tagged_faces)
    bc = dirichlet_from_faces(mesh, {"x0": 300.0})
    result = solve_steady_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": 10.0}, prescribed_temperature=bc,
                                  heat_source_density={"left": 0.0, "right": 1e4})
    assert result.relative_conservation_residual <= 1e-10
    assert abs(result.generated_heat_rate.sum() - 1e4 * 0.5 * LENGTHS[1] * LENGTHS[2]) <= 1e-9 * result.generated_heat_rate.sum()
    assert np.all(result.temperature >= 300.0 - 1e-9)
    assert np.array_equal(result.heat_source_density, np.where(regions == 1, 1e4, 0.0))
    assert np.allclose(source_load_3d(mesh, result.heat_source_density), result.generated_heat_rate)


def test_m5_refusals(monkeypatch):
    mesh = extruded(0.3)
    bc = dirichlet_from_faces(mesh, {"z0": 300.0})
    with pytest.raises(ValueError, match="match mesh.region_names"):
        solve_steady_heat_3d(mesh, thermal_conductivity={"air": 1.0}, prescribed_temperature=bc)
    with pytest.raises(ValueError, match="> 0"):
        solve_steady_heat_3d(mesh, thermal_conductivity=-1.0, prescribed_temperature=bc)
    with pytest.raises(ValueError, match="exterior mesh boundary"):
        interior = int(np.setdiff1d(np.arange(mesh.num_nodes), mesh.boundary_nodes())[0])
        solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature={interior: 300.0})
    with pytest.raises(ValueError, match="different temperatures"):
        dirichlet_from_faces(mesh, {"z0": 300.0, "left": 310.0})
    with pytest.raises(ValueError, match="unknown face tag"):
        dirichlet_from_faces(mesh, {"lid": 300.0})
    with pytest.raises(ValueError, match="needs a Dirichlet node"):
        solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature={})
    with pytest.raises(ValueError, match="centroids"):
        solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature=bc, heat_source_density=lambda c: c)
    with pytest.raises(TypeError, match="Mesh3D"):
        solve_steady_heat_3d({"nodes": mesh.nodes}, thermal_conductivity=1.0, prescribed_temperature=bc)

    class Array:
        pass
    monkeypatch.setitem(sys.modules, "jax", types.SimpleNamespace(Array=Array))
    # live data are taken (tests/galerkin/test_heat3d_derivatives.py), except with a nonlinear or contact term
    face = next(iter(mesh.tagged_faces))
    with pytest.raises(TypeError, match="not taken with radiation"):
        solve_steady_heat_3d(mesh, thermal_conductivity=Array(), prescribed_temperature=bc,
                             radiation={face: (0.5, 300.0)})
    with pytest.raises(TypeError, match="not taken with natural_convection"):
        solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature={**bc, 0: Array()},
                             natural_convection={face: (2.0, 300.0)})
    with pytest.raises(TypeError, match="not taken with thermal_contact_conductance"):
        solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature=bc,
                             heat_source_density={"box": Array()}, thermal_contact_conductance={(face, face): 1.0})


def test_a_balance_refusal_carries_the_balance_that_failed(monkeypatch):
    """A solve refused at the heat balance gives the normalized balance as ``balance_error`` on the
    ValueError: |sum of the nodal rates| / the sum of their magnitudes. The slab of M4 with a source
    has only prescribed temperatures, so the solve is attempted once; its accepted balance, recomputed
    from the result's rates, is the value a gate that refuses every balance reports. The accepted
    balance is rounding: some platforms give exactly 0, so the refusal is forced by a gate below any
    balance rather than by half the measured one."""
    import galerkin.thermal3d as thermal3d
    z = (0.0, 0.2, 0.3, 0.6)
    k = {"substrate": 1.0, "die": 0.01, "mold": 0.5}
    mesh = extruded(0.15, z, {"box": ["substrate", "die", "mold"]})
    bc = dirichlet_from_faces(mesh, {"z0": 320.0, "z1": 300.0})
    q = {"substrate": 0.0, "die": 3e3, "mold": 0.0}
    result = solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=bc, heat_source_density=q)
    rates = (result.generated_heat_rate, result.reaction_heat_rate)
    balance = abs(sum(float(r.sum()) for r in rates)) / sum(float(np.abs(r).sum()) for r in rates)
    assert 0 <= balance <= 1e-10
    assert balance == pytest.approx(result.relative_conservation_residual, rel=1e-12)
    monkeypatch.setattr(thermal3d, "_BALANCE_TOLERANCE", -np.inf)
    with pytest.raises(ValueError, match="heat balance tolerance") as refused:
        solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=bc, heat_source_density=q)
    assert type(refused.value) is ValueError
    assert refused.value.balance_error == pytest.approx(balance, rel=1e-12)
    # other refusals carry no balance
    with pytest.raises(ValueError) as other:
        solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature={})
    assert not hasattr(other.value, "balance_error")
