# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D eddy currents (A*-V) on Nedelec tetrahedra: gauge with conductors, impedance, DC limit.

Cases follow the stage-2 pre-registration recorded in docs/packages/galerkin/eddy_current_3d.md;
the tests run the coarse end of each series.
"""
import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.core.spaces import EdgeSpace3D
from galerkin.core.tets import tet_gradients
from galerkin.eddy_current3d import Conductor, region_conductivity, solve_eddy_current_3d
from galerkin.edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d
from galerkin.magnetostatics3d import _gauge, conduction_current_density, inductance_matrix_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from magnetostatics3d_cases import (BOX_WALLS, faces_between, gmsh_command, wire_impedance_per_length,
                                    wire_mesh)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
SIGMA = 5.8e7


def _box_with(conducting, n=(6, 6, 3)):
    mesh = box_mesh(1.0, 1.0, 0.5, *n)
    cen = mesh.nodes[mesh.tets].mean(axis=1)
    mask = conducting(cen)
    return Mesh3D(mesh.nodes, mesh.tets, regions=mask.astype(int), region_names=["air", "metal"],
                  tagged_faces=mesh.tagged_faces), mask


def _square_ring(c):
    dx, dy = np.abs(c[:, 0] - 0.5), np.abs(c[:, 1] - 0.5)
    return (np.maximum(dx, dy) < 0.34) & (np.maximum(dx, dy) > 0.17) & (np.abs(c[:, 2] - 0.25) < 0.09)


def _block(c):
    return (np.abs(c[:, 0] - 0.5) < 0.2) & (np.abs(c[:, 1] - 0.5) < 0.2) & (np.abs(c[:, 2] - 0.25) < 0.09)


def _bar_to_walls(c):
    return (np.abs(c[:, 0] - 0.5) < 0.2) & (np.abs(c[:, 1] - 0.5) < 0.2)


@pytest.mark.parametrize("shape,walls", [(_block, BOX_WALLS), (_square_ring, BOX_WALLS), (_square_ring, []),
                                         (_bar_to_walls, ["z0", "z1"]), (_block, ["x0"])])
def test_tree_size_is_the_kernel_dimension_with_conductors(shape, walls):
    """The nullity of K + sigma M on the free edges (dense eigenvalues) equals the tree size:
    a block, a ring (a hole in the air around which the air is not simply connected), the ring
    with no wall, a bar joining two walls, a block and one wall."""
    mesh, mask = _box_with(shape)
    assert mask.any()
    space = EdgeSpace3D(mesh)
    faces = np.concatenate([mesh.tagged_faces[w] for w in walls]) if walls else np.zeros((0, 3), int)
    g = _gauge(space, faces, merged_edges=np.unique(space.tet_edges[mask]))
    A = (assemble_curlcurl_3d(space) + assemble_edge_mass_3d(space, mask.astype(float))).toarray()
    free = g.free_edges
    ev = np.linalg.eigvalsh(A[np.ix_(free, free)])
    nullity = int(np.count_nonzero(ev < 1e-9 * ev.max()))
    assert nullity == g.kernel_dimension == len(g.tree_edges)
    cot = g.cotree_edges
    evc = np.linalg.eigvalsh(A[np.ix_(cot, cot)])
    assert evc.min() > 1e-9 * evc.max()


def _bars(mesh_n=(6, 6, 4)):
    """Two bars two cells apart: metal in contact is refused."""
    mesh = box_mesh(1.0, 1.0, 0.5, *mesh_n)
    cen = mesh.nodes[mesh.tets].mean(axis=1)
    one = (np.abs(cen[:, 0] - 0.25) < 0.084) & (np.abs(cen[:, 1] - 0.5) < 0.2)
    two = (np.abs(cen[:, 0] - 0.75) < 0.084) & (np.abs(cen[:, 1] - 0.5) < 0.2)
    regions = np.where(one, 1, np.where(two, 2, 0))
    m = Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=["air", "one", "two"],
               tagged_faces=mesh.tagged_faces)

    def term(name, x0):
        f = m.tagged_faces[name]
        q = m.nodes[f].mean(axis=1)
        return f[(np.abs(q[:, 0] - x0) < 0.084) & (np.abs(q[:, 1] - 0.5) < 0.2)]

    conductors = [Conductor("one", (term("z0", 0.25), term("z1", 0.25))),
                  Conductor("two", (term("z0", 0.75), term("z1", 0.75)))]
    return m, conductors


def test_reciprocity_power_balance_and_gauge_independence():
    m, conductors = _bars()
    sigma = region_conductivity(m, {"one": SIGMA, "two": 2 * SIGMA})
    # 50 Hz: at 5 kHz the power factor is 1e-4 and rounding alone leaves 2e-8 of the loss
    kw = dict(angular_frequency=2 * np.pi * 50.0, electrical_conductivity=sigma, flux_walls=BOX_WALLS,
              conductors=conductors)
    r = solve_eddy_current_3d(m, **kw)
    Z = r.impedance
    assert abs(Z[0, 1] - Z[1, 0]) <= 1e-10 * np.abs(Z).max()
    assert np.all(Z.diagonal().real > 0) and np.all(r.dissipated_power > 0)
    # 1/2 Re(V I*) with V = 1 in column k equals the ohmic loss of that excitation
    supplied = 0.5 * np.real(np.conj(np.diag(r.current)))
    assert np.allclose(supplied, r.dissipated_power, rtol=1e-10, atol=0)
    dfs = solve_eddy_current_3d(m, tree="dfs", **kw)
    assert not np.array_equal(r.gauge.tree_edges, dfs.gauge.tree_edges)
    B = r.magnetic_flux_density
    assert np.abs(B - dfs.magnetic_flux_density).max() <= 1e-10 * np.abs(B).max()


def test_dependent_conductors_are_refused():
    """One conductor given twice: the admittance matrix is singular, and its inverse was returned as an impedance of 1e15
    times the right one. Two conductors whose admittances differ by 1e6 are independent all the same."""
    m, (one, two) = _bars()
    kw = dict(angular_frequency=2 * np.pi * 5e3, flux_walls=BOX_WALLS,
              electrical_conductivity=region_conductivity(m, {"one": SIGMA, "two": 1e-6 * SIGMA}))
    for dependent in ([one, one], [one, two, one]):
        with pytest.raises(ValueError, match="share metal at a terminal"):
            solve_eddy_current_3d(m, conductors=dependent, **kw)
    assert solve_eddy_current_3d(m, conductors=[one, two], **kw).impedance.shape == (2, 2)


def _touching(second_top):
    """Two square bars of one metal side by side between z = 0 and 1; the second ends at ``second_top``. In air."""
    mesh = box_mesh(1.0, 1.0, 1.0, 8, 4, 4)
    x, y, z = mesh.nodes[mesh.tets].mean(axis=1).T
    inside = np.abs(y - 0.5) < 0.25
    p, q = inside & (x > 0.25) & (x < 0.5), inside & (x > 0.5) & (x < 0.75) & (z > 1 - second_top) & (z < second_top)
    m = Mesh3D(mesh.nodes, mesh.tets, regions=np.where(p, 1, np.where(q, 2, 0)), region_names=["air", "p", "q"],
               tagged_faces=mesh.tagged_faces)
    ends = {}
    for name, mask in (("p", p), ("q", q)):
        own = np.unique(m.tets[mask])
        ends[name] = tuple(m.tagged_faces[w][np.isin(m.tagged_faces[w], own).all(axis=1)] for w in ("z0", "z1"))
    return m, ends


def test_metal_that_touches_a_driven_conductor():
    """The unit potential is solved in the conductor alone, so what touches it must not carry a terminal or meet a wall:
    each of two bars in contact had a fifth of its resistance, and so had one bar beside metal that is not driven."""
    from galerkin.circuit_eddy_current3d import _conductor_potentials
    from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d
    m, ends = _touching(1.0)
    metal = region_conductivity(m, {"p": SIGMA, "q": SIGMA})
    p, q = (Conductor(n, ends[n]) for n in "pq")
    kw = dict(electrical_conductivity=metal, flux_walls=BOX_WALLS)
    transient = dict(time=np.linspace(0.0, 1.0, 3), conductor_voltage={0: lambda t: t})
    with pytest.raises(ValueError, match="share metal at a terminal"):
        solve_eddy_current_3d(m, angular_frequency=1e-3, conductors=[p, q], **kw)
    with pytest.raises(ValueError, match="share metal at a terminal"):
        solve_transient_eddy_current_3d(m, conductors=[p, q], **transient, **kw)
    with pytest.raises(ValueError, match="meets a flux wall"):
        solve_eddy_current_3d(m, angular_frequency=1e-3, conductors=[p], **kw)
    with pytest.raises(ValueError, match="meets a flux wall"):
        solve_transient_eddy_current_3d(m, conductors=[p], **transient, **kw)
    walls = np.concatenate([m.tagged_faces[w] for w in BOX_WALLS])
    with pytest.raises(ValueError, match="meets a flux wall"):
        _conductor_potentials(m, {"p": p}, metal, np.unique(walls), walls)
    # the same bar where the other metal does not conduct: L / (sigma S)
    alone = solve_eddy_current_3d(m, angular_frequency=1e-3, conductors=[p], flux_walls=BOX_WALLS,
                                  electrical_conductivity=region_conductivity(m, {"p": SIGMA})).impedance[0, 0].real
    assert alone == pytest.approx(1.0 / (SIGMA * 0.25 * 0.5), rel=1e-6)
    # metal that ends short of the walls takes a part of the current: between one bar and the two side by side
    m, ends = _touching(0.8)
    part = solve_eddy_current_3d(m, angular_frequency=1e-3, conductors=[Conductor("p", ends["p"])], flux_walls=BOX_WALLS,
                                 electrical_conductivity=region_conductivity(m, {"p": SIGMA, "q": SIGMA})).impedance[0, 0].real
    assert 0.5 * alone < part < 0.99 * alone


def test_another_piece_of_the_conductors_region_is_other_metal():
    """A region of two bars, both ending on the walls, of which one is driven and a bridge of another region joins them: the
    potential of the driven bar is zero on the other, whose walls draw current. Without the bridge the other bar is idle."""
    mesh = box_mesh(1.0, 1.0, 1.0, 8, 4, 5)
    x, y, z = mesh.nodes[mesh.tets].mean(axis=1).T
    inside = np.abs(y - 0.5) < 0.25
    bars, bridge = inside & (np.abs(np.abs(x - 0.5) - 0.25) < 0.125), inside & (np.abs(x - 0.5) < 0.125) & (np.abs(z - 0.5) < 0.1)
    m = Mesh3D(mesh.nodes, mesh.tets, regions=np.where(bars, 1, np.where(bridge, 2, 0)), region_names=["air", "p", "q"],
               tagged_faces=mesh.tagged_faces)
    driven = np.unique(m.tets[bars & (x < 0.5)])
    ends = tuple(m.tagged_faces[w][np.isin(m.tagged_faces[w], driven).all(axis=1)] for w in ("z0", "z1"))
    kw = dict(angular_frequency=1e-3, flux_walls=BOX_WALLS, conductors=[Conductor("p", ends)])
    with pytest.raises(ValueError, match="meets a flux wall"):
        solve_eddy_current_3d(m, electrical_conductivity=region_conductivity(m, {"p": SIGMA, "q": SIGMA}), **kw)
    alone = solve_eddy_current_3d(m, electrical_conductivity=region_conductivity(m, {"p": SIGMA}), **kw).impedance[0, 0].real
    assert alone == pytest.approx(1.0 / (SIGMA * 0.25 * 0.5), rel=1e-6)


def test_refusals():
    m, conductors = _bars()
    sigma = region_conductivity(m, {"one": SIGMA, "two": SIGMA})
    base = dict(angular_frequency=1e3, electrical_conductivity=sigma, flux_walls=BOX_WALLS, conductors=conductors)
    with pytest.raises(ValueError, match="angular_frequency"):
        solve_eddy_current_3d(m, **dict(base, angular_frequency=0.0))
    with pytest.raises(ValueError, match=">= 0"):
        solve_eddy_current_3d(m, **dict(base, electrical_conductivity=-sigma))
    with pytest.raises(ValueError, match="finite real"):
        solve_eddy_current_3d(m, **dict(base, electrical_conductivity=sigma * (1 + 1j)))
    with pytest.raises(TypeError, match="region_conductivity"):
        solve_eddy_current_3d(m, **dict(base, electrical_conductivity={"one": 1.0}))
    with pytest.raises(ValueError, match="zero conductivity"):
        solve_eddy_current_3d(m, **dict(base, electrical_conductivity=region_conductivity(m, {"one": SIGMA})))
    with pytest.raises(ValueError, match="on flux walls"):
        solve_eddy_current_3d(m, **dict(base, flux_walls=["x0", "x1", "y0", "y1"]))
    with pytest.raises(ValueError, match="at least one"):
        solve_eddy_current_3d(m, **dict(base, conductors=()))
    with pytest.raises(TypeError, match="Conductor"):
        solve_eddy_current_3d(m, **dict(base, conductors=[("one", None)]))


def _wire(ratio, s, a=0.01, b=0.03):
    """E2 mesh: one layer whose height equals the skin mesh size delta/4 * s (decided after results).

    The registration fixed one or two layers but no length. With a fixed 0.002 m slab, refining only
    the cross-section left R stuck at 1.7 % (a/delta = 3): the in-plane parts of the vertical-edge
    basis functions put an O((dz/delta)^2) floor on the error. Exploration on the registered series
    (s = 1 -> 0.18) with the height tied to the skin size: a/delta = 1, R 1.18e-2 -> 4.1e-4 and
    L 1.6e-3 -> 9.6e-5; a/delta = 3, R 6.2e-3 -> 3.2e-4 and L 2.3e-3 -> 2.5e-4. Z' is per length,
    so the reference values are unaffected.
    """
    delta = a / ratio
    skin = delta / 4 * s
    mesh = wire_mesh(a, b, skin, skin, a / 3 * s, 1)
    term = (faces_between(mesh, "z0", 0, a), faces_between(mesh, "z1", 0, a))
    return mesh, term, delta, skin


@needs_gmsh
@pytest.mark.parametrize("ratio,bound", [(1.0, 1.5e-2), (3.0, 1.0e-2)])
def test_wire_internal_impedance(ratio, bound):
    """E2 at s = 1 (the coarse end): R' and L' against the Bessel internal impedance plus the gap."""
    a, b = 0.01, 0.03
    mesh, term, delta, length = _wire(ratio, 1.0)
    omega = 2 / (mu_0 * SIGMA * delta ** 2)
    r = solve_eddy_current_3d(mesh, angular_frequency=omega,
                              electrical_conductivity=region_conductivity(mesh, {"wire": SIGMA}),
                              flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", term)])
    Z = r.impedance[0, 0]
    ref = wire_impedance_per_length(a, b, SIGMA, omega) * length
    assert abs(Z.real / ref.real - 1) <= bound
    assert abs(Z.imag / ref.imag - 1) <= bound
    # the 2D twin: galerkin.eddy_current on the z0 cross-section (flux wall at r = b)
    from galerkin.eddy_current import impedance_matrix
    from galerkin.mesh import Mesh
    f = mesh.tagged_faces["z0"]
    nodes = np.unique(f)
    loc = np.full(mesh.num_nodes, -1)
    loc[nodes] = np.arange(len(nodes))
    xy = mesh.nodes[nodes][:, :2]
    tri = loc[f]
    plane = Mesh(xy, tri, {"side": np.flatnonzero(np.isclose(np.hypot(xy[:, 0], xy[:, 1]), b, rtol=1e-6))},
                 regions=(np.hypot(*xy[tri].mean(axis=1).T) > a).astype(int), region_names=["wire", "air"])
    twin = impedance_matrix(plane, frequency=omega / (2 * np.pi), electrical_conductivity={"wire": SIGMA, "air": 0.0},
                            conductors={"wire": "wire"}, prescribed_magnetic_vector_potential={"side": 0.0})
    r2, l2 = twin.resistance_per_length[0, 0, 0] * length, twin.inductance_per_length[0, 0, 0] * length
    r_err, l_err = Z.real / ref.real - 1, Z.imag / ref.imag - 1
    assert abs(Z.real / r2 - 1) <= max(abs(r_err), abs(r2 / ref.real - 1))
    assert abs(Z.imag / omega / l2 - 1) <= max(abs(l_err), abs(l2 * omega / ref.imag - 1))
    assert 0.5 * np.real(np.conj(r.current[0, 0])) == pytest.approx(r.dissipated_power[0], rel=1e-10, abs=0)


@needs_gmsh
def test_dc_limit_matches_magnetostatics_and_dc_resistance():
    """E3: at a/delta = 0.05 on one mesh, L(f) = stage-1 inductance and R(f) = length/(sigma area)
    to 1e-6 (the analytic gap is (a/delta)^4/48 = 1.3e-7)."""
    a = 0.01
    mesh, term, _, length = _wire(1.0, 0.5)
    J, _ = conduction_current_density(mesh, "wire", current=1.0, terminals=term)
    L1, _, _ = inductance_matrix_3d(mesh, current_densities=[J], currents=[1.0], flux_walls=["z0", "z1", "side"])
    _, vol = tet_gradients(mesh)
    r_dc = length / (SIGMA * vol[mesh.regions == 0].sum() / length)
    delta = a / 0.05
    omega = 2 / (mu_0 * SIGMA * delta ** 2)
    r = solve_eddy_current_3d(mesh, angular_frequency=omega,
                              electrical_conductivity=region_conductivity(mesh, {"wire": SIGMA}),
                              flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", term)])
    Z = r.impedance[0, 0]
    assert abs(Z.imag / omega / L1[0, 0] - 1) <= 1e-6
    assert abs(Z.real / r_dc - 1) <= 1e-6


@needs_gmsh
@pytest.mark.parametrize("ratio", [0.5, 2.0])
def test_conducting_sphere_in_a_uniform_field(ratio):
    """E1 at s = 1 (the coarse end): loss and dipole moment against refsol.eddy_current_3d.

    refsol works in exp(-i omega t); this module in exp(+j omega t), so its wall potential and
    moment are the complex conjugates. The moment is m = 1/2 int r x J dV over the sphere.
    """
    from refsol.eddy_current_3d import sphere_fields, sphere_response
    from galerkin._magnetostatics3d_common import EDGE_HEADS as _J, EDGE_TAILS as _I
    from magnetostatics3d_cases import conducting_sphere_mesh
    a, half, b0 = 0.1, 0.2, 1e-3
    delta = a / ratio
    omega = 2 / (mu_0 * SIGMA * delta ** 2)
    kw = dict(radius=a, electrical_conductivity=SIGMA, frequency=omega / (2 * np.pi), magnetic_flux_density=b0)
    response = sphere_response(**kw)
    mesh = conducting_sphere_mesh(a, half, min(a / 5, delta / 3), a / 2)
    r = solve_eddy_current_3d(mesh, angular_frequency=omega,
                              electrical_conductivity=region_conductivity(mesh, {"sphere": SIGMA}),
                              flux_walls=["box"],
                              wall_vector_potential=lambda p: np.conj(sphere_fields(p, **kw).magnetic_vector_potential))
    g, vol = tet_gradients(mesh)
    inside = mesh.regions == 0
    q = np.full((4, 4), 0.1381966011250105)
    np.fill_diagonal(q, 0.5854101966249685)
    W = ((q[None, :, _I, None] * g[inside][:, None, _J, :] - q[None, :, _J, None] * g[inside][:, None, _I, :])
         * r.space.signs[inside][:, None, :, None])
    E = np.einsum("tqed,te->tqd", W, r.electric_field[r.space.tet_edges[inside], 0])
    points = np.einsum("qa,tad->tqd", q, mesh.nodes[mesh.tets[inside]])
    moment = 0.5 * np.sum(vol[inside, None] / 4 * np.cross(points, SIGMA * E)[:, :, 2])
    reference = np.conj(response.magnetic_dipole_moment)
    assert abs(r.dissipated_power[0] / response.absorbed_power - 1) <= 3e-2   # record: 2.4e-2, 8.3e-3
    assert abs(moment / reference - 1) <= 3e-2                                # record: 2.4e-2, 2.2e-2
    assert r.dissipated_power[0] > 0


def test_sphere_reference_low_frequency_limit():
    """refsol's sphere loss tends to pi sigma omega^2 B0^2 a^5 / 15 (uniform-field induction)."""
    from refsol.eddy_current_3d import sphere_response
    a, b0 = 0.1, 1e-3
    delta = a / 0.01
    omega = 2 / (mu_0 * SIGMA * delta ** 2)
    p = sphere_response(radius=a, electrical_conductivity=SIGMA, frequency=omega / (2 * np.pi),
                        magnetic_flux_density=b0).absorbed_power
    assert p == pytest.approx(np.pi * SIGMA * omega ** 2 * b0 ** 2 * a ** 5 / 15, rel=1e-6, abs=0)
