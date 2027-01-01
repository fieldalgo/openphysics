# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetic solves on a mesh with a hole: a void shaped like a ring.

H1: a coil through the hole has no solution and is refused on every path; H1b: a conductor or a flux wall around the
tube of the void closes the hole, a cut one does not; H2: other loads are solved, against a solve without a gauge; H3:
without a hole the unknowns are the old ones, in the old order; H4: a sound solve with a large permeability ratio
passes; H5: injected faults.
"""
import circuit_eddy3d_cases as d3
import magnetostatics3d_cases as g3
import numpy as np
import pytest
from galerkin import _mesh_holes3d as holes
from galerkin import magnetostatics3d as ms
from galerkin.eddy_current3d import StrandedCoil, solve_eddy_current_3d
from galerkin.magnetostatics import FrohlichBH
from galerkin.mesh3d import Mesh3D
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d

WALLS = g3.BOX_WALLS
IRON = {"iron": FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=2.0)}
LINKS = "links a hole through the mesh: 1 ampere-turns"
needs_gmsh = pytest.mark.skipif(g3.gmsh_command() is None, reason="Gmsh not found")


def static(mesh, density, **more):
    return ms.solve_magnetostatics_3d(mesh, current_density=density, **dict(dict(flux_walls=WALLS), **more))


def harmonic(mesh, density, w=1.0, sigma=0.0, **more):
    return solve_eddy_current_3d(mesh, angular_frequency=w, electrical_conductivity=sigma,
                                 stranded_coils=[StrandedCoil(density)], flux_walls=WALLS, **more)


def transient(mesh, density, steps=2, **more):
    return solve_transient_eddy_current_3d(mesh, time=np.arange(steps + 1)*1e-3, electrical_conductivity=0.0,
                                           flux_walls=WALLS, stranded_coils=[StrandedCoil(density, 1e-6)], **more)


@pytest.fixture(scope="module")
def hollow():
    full = g3.toroid_mesh(14)
    return d3.without(full, d3.ring(full))


def _iron(mesh):
    z = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    return Mesh3D(mesh.nodes, mesh.tets, regions=(z > 0.65).astype(int), region_names=["air", "iron"],
                  tagged_faces=mesh.tagged_faces)


def _live(mesh, density):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    return jax.grad(lambda s: static(mesh, s*jax.numpy.asarray(density)).magnetic_energy)(1.0)


PATHS = {
    "static": static,
    "static, dfs": lambda m, j: static(m, j, tree="dfs"),
    "static, second excitation": lambda m, j: static(m, np.stack([ms.curl_current_density(m, d3.aside), j], axis=2)),
    "nonlinear": lambda m, j: static(_iron(m), j, magnetic_material=IRON),
    "derivative": _live,
    "inductance": lambda m, j: ms.inductance_matrix_3d(m, current_densities=[j], currents=[1.0], flux_walls=WALLS),
    "harmonic": harmonic,
    "transient, current": lambda m, j: transient(m, j, coil_current={0: 1.0}),
    "transient, voltage": lambda m, j: transient(m, j, coil_voltage={0: 1.0}),
    "transient, open": transient,
    "transient, nonlinear": lambda m, j: transient(_iron(m), j, coil_current={0: 1.0}, magnetic_material=IRON),
}


@pytest.mark.parametrize("path", PATHS)
def test_h1_a_coil_through_a_hole_is_refused(path, hollow, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("factorized")
    monkeypatch.setattr("scipy.sparse.linalg.splu", forbidden)
    monkeypatch.setattr("galerkin.transient_eddy_current3d.splu", forbidden)
    with pytest.raises(ValueError, match=LINKS) as refusal:
        PATHS[path](hollow, d3.through(hollow))
    assert ("excitation 1" in str(refusal.value)) == ("second" in path)


@pytest.mark.parametrize("solve", [static, harmonic], ids=["static", "harmonic"])
def test_h1_the_iteration_does_not_run_either(solve, hollow):
    pytest.importorskip("pyamg")
    with pytest.raises(ValueError, match=LINKS):
        solve(hollow, d3.through(hollow), solver="hx-pcg")


def test_h1_turned_scaled_and_two_rings(hollow):
    for angles, factor in (((0.3, 0.2, 0.1), 1.0), ((1.1, 0.7, 2.0), 1e-3)):
        mesh, matrix = d3.turned(hollow, angles, factor)
        density = d3.through(hollow) @ matrix.T/factor**3
        for solve in (static, harmonic, transient):
            with pytest.raises(ValueError, match=LINKS):
                solve(mesh, density)
    full = g3.toroid_mesh(14)
    two = d3.without(full, d3.ring(full, 0.0, 0.2) | d3.ring(full, 0.4, 0.6))
    x, y, z = two.nodes.T
    around_one = d3.linking(two, x, y, z - 0.1, (0.1, 0.3, 0.5), (0.1, 0.2), square=True)
    for solve in (static, harmonic, transient):
        with pytest.raises(ValueError, match=LINKS):
            solve(two, around_one)


@needs_gmsh
def test_h1_h2_an_unstructured_mesh():
    mesh = d3.torus_mesh()
    middle = np.array([0.5, 0.5, 0.5])
    inside = ms.curl_current_density(mesh, lambda p: d3.bore(p, middle, 0.32))
    first, second = (static(mesh, inside, tree=tree).magnetic_energy for tree in ("bfs", "dfs"))
    assert first > 0 and abs(second/first - 1) <= 1e-8
    axis = np.array([1.0, 0.3, 0.0])/np.hypot(1.0, 0.3)
    normal = np.array([0, 0, 1])*np.cos(0.4) + np.cross(axis, [0, 0, 1])*np.sin(0.4)
    q = mesh.nodes - middle
    density = d3.linking(mesh, q @ axis, q @ np.cross(normal, axis), q @ normal, (0.11, 0.25, 0.42), (0.08, 0.28))
    for solve in (static, harmonic, transient):
        with pytest.raises(ValueError, match=LINKS):
            solve(mesh, density)


# -- H1b ---------------------------------------------------------------------------------------------------------------

SLEEVE_SIGMA = 6e7


def _sleeve():
    """(mesh, density, centres): a ring void 0.2 to 0.3 m from the axis and a coil through it that leaves room for a
    band around the tube of the void at x > 0, |y| < 0.1."""
    full = g3.toroid_mesh(14)
    x, y, z = full.nodes[full.tets].mean(axis=1).T
    r = np.maximum(np.abs(x), np.abs(y))
    mesh = d3.without(full, (r > 0.2) & (r < 0.3) & (z > 0.2) & (z < 0.4))
    x, y, z = mesh.nodes.T
    density = d3.linking(mesh, x, y, z - 0.3, (0.1, 0.4, 0.6), (0.2, 0.3), square=True)
    return mesh, density, mesh.nodes[mesh.tets].mean(axis=1)


def _band(centres):
    x, y, z = centres.T
    return (x > 0.1) & (x < 0.4) & (np.abs(y) < 0.1) & (z > 0.1) & (z < 0.5)


def _loop_resistance(mesh, band):
    """The DC resistance of the band as a closed loop, from a cut through its outer leg at z = 0.3."""
    named = Mesh3D(mesh.nodes, mesh.tets, regions=band.astype(int), region_names=["air", "band"],
                   tagged_faces=mesh.tagged_faces)
    faces = np.concatenate([mesh.tets[band][:, c] for c in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])])
    faces = np.unique(np.sort(faces, axis=1), axis=0)
    p = mesh.nodes[faces]
    faces = faces[np.all(np.abs(p[:, :, 2] - 0.3) < 1e-9, axis=1) & (p[:, :, 0].mean(axis=1) > 0.3)]
    p = mesh.nodes[faces]
    down = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])[:, 2] < 0
    faces[down] = faces[down][:, [0, 2, 1]]
    _, info = ms.conduction_current_density(named, "band", current=1.0, cut_faces=faces)
    return 1.0/(SLEEVE_SIGMA*info["conductance_ratio"])


def test_h1b_a_conductor_around_the_void_closes_the_hole(record_property):
    mesh, density, centres = _sleeve()
    band = _band(centres)
    with pytest.raises(ValueError, match=LINKS):                       # a conductor does nothing at zero frequency
        static(mesh, density)
    row = {}
    for w in (1e-3, 1.0, 1e6):
        z = [harmonic(mesh, density, w, np.where(band, SLEEVE_SIGMA, 0.0), tree=tree).impedance[0, 0]
             for tree in ("bfs", "dfs")]
        row[w] = abs(z[1]/z[0] - 1)
        if w == 1e-3:
            row["resistance"] = abs(z[0].real/_loop_resistance(mesh, band) - 1)
    record_property("h1b", {str(k): float(v) for k, v in row.items()})
    assert row.pop("resistance") <= 1e-6 and max(row.values()) <= 1e-8, row
    cut = np.where(band & (centres[:, 2] < 0.4), SLEEVE_SIGMA, 0.0)
    for w in (1e-3, 1e6):
        with pytest.raises(ValueError, match=f"{LINKS}.* and no conductor closes"):
            harmonic(mesh, density, w, cut)


def test_h1b_a_wall_around_the_void_closes_the_hole(record_property):
    mesh, density, _ = _sleeve()
    faces = np.sort(np.concatenate([mesh.tets[:, c] for c in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])]), axis=1)
    faces, count = np.unique(faces, axis=0, return_counts=True)
    faces = faces[count == 1]
    x, y, z = mesh.nodes[faces].mean(axis=1).T
    tube = (x > 0.15) & (x < 0.35) & (np.abs(y) < 0.1) & (z > 0.1) & (z < 0.5)

    def value(keep, tree):
        walled = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=dict(mesh.tagged_faces, band=faces[keep]))
        return ms.inductance_matrix_3d(walled, current_densities=[density], currents=[1.0], tree=tree,
                                       flux_walls=list(WALLS) + ["band"])[0][0, 0]
    first, second = value(tube, "bfs"), value(tube, "dfs")
    record_property("h1b", {"L": float(first), "trees": float(abs(second/first - 1))})
    assert first > 0 and abs(second/first - 1) <= 1e-8
    with pytest.raises(ValueError, match=LINKS):
        value(tube & (z < 0.39), "bfs")


# -- H2, H4 ------------------------------------------------------------------------------------------------------------

def _without_gauge(result, load, held=None):
    """Energy of the same problem from conjugate gradients on every edge off the walls."""
    space, walls = result.space, result.gauge.wall_edges
    x = np.zeros((space.num_edges, 1))
    if held is not None:
        x[walls, 0] = held[walls]
    free = np.setdiff1d(np.arange(space.num_edges), walls)
    zero = 0.0*result.stiffness
    x = x + d3.solve_without_gauge(result.stiffness, zero, 0.0, free, load[:, None] - result.stiffness @ x)
    return 0.5*float(x[:, 0] @ (result.stiffness @ x[:, 0]))


@pytest.mark.parametrize("tree", ["bfs", pytest.param("dfs", marks=pytest.mark.slow)])
def test_h2_a_coil_beside_the_hole(tree, hollow, record_property):
    density = ms.curl_current_density(hollow, d3.aside)
    r = static(hollow, density, tree=tree)
    exact = _without_gauge(r, r.load)
    z = harmonic(hollow, density, tree=tree).impedance[0, 0].imag
    t = transient(hollow, density, coil_current={0: 1.0}, tree=tree).magnetic_energy[-1]
    row = {"static": abs(r.magnetic_energy/exact - 1), "harmonic": abs(z/2/exact - 1), "transient": abs(t/exact - 1)}
    record_property("h2", {k: float(v) for k, v in row.items()})
    assert max(row.values()) <= 1e-8, row


def test_h2_walls_and_magnets(hollow, record_property):
    none = np.zeros((hollow.num_tets, 3))
    uniform = static(hollow, none, wall_vector_potential=lambda p: 0.5*np.stack([-p[:, 1], p[:, 0], 0*p[:, 0]], axis=1))
    a = uniform.vector_potential
    row = {"walls": abs(uniform.magnetic_energy/_without_gauge(uniform, 0*a, a) - 1)}
    magnet = {"permanent_magnet": {"iron": (np.array([0.3, 0.0, 1.0]), 1.05)}}
    b = [static(_iron(hollow), none, tree=tree, **magnet) for tree in ("bfs", "dfs")]
    exact = _without_gauge(b[0], b[0].load)
    row["magnet"] = abs(0.5*float(b[0].vector_potential @ (b[0].stiffness @ b[0].vector_potential))/exact - 1)
    row["trees"] = float(np.max(np.abs(b[1].magnetic_flux_density - b[0].magnetic_flux_density))
                         / np.max(np.abs(b[0].magnetic_flux_density)))
    record_property("h2b", {k: float(v) for k, v in row.items()})
    assert max(row.values()) <= 1e-8, row


@pytest.mark.slow
def test_h2_saturable_iron_beside_the_hole():
    """Newton, static on both trees and one transient step."""
    full = g3.toroid_mesh(14)
    mesh = _iron(d3.without(full, d3.ring(full)))
    density = 1e6*ms.curl_current_density(mesh, d3.aside)
    energy = [static(mesh, density, tree=tree, magnetic_material=IRON).magnetic_energy for tree in ("bfs", "dfs")]
    energy.append(transient(mesh, density, steps=1, coil_current={0: 1.0}, magnetic_material=IRON).magnetic_energy[-1])
    linear = static(mesh, density, relative_permeability=np.where(mesh.regions == 1, 1000.0, 1.0)).magnetic_energy
    assert max(abs(e/energy[0] - 1) for e in energy) <= 1e-8 and abs(energy[0]/linear - 1) > 1e-3


def test_h2_derivative_beside_the_hole(hollow):
    density = ms.curl_current_density(hollow, d3.aside)
    assert float(_live(hollow, density)) == pytest.approx(2*static(hollow, density).magnetic_energy, rel=1e-10)


def test_h4_a_large_permeability_ratio_is_solved():
    full = g3.toroid_mesh(14)
    mu = np.where(d3.ring(full), 1e6, 1.0)
    a, b = (static(full, d3.through(full), relative_permeability=mu, tree=tree).magnetic_energy
            for tree in ("bfs", "dfs"))
    assert a > 0 and abs(b/a - 1) <= 1e-6


# -- H3, H5 ------------------------------------------------------------------------------------------------------------

def test_h3_the_unknowns_without_a_hole(monkeypatch):
    seen = []
    old = holes.regular_edges

    def spy(space, gauge, loads, **more):
        seen.append((old(space, gauge, loads, **more), gauge.cotree_edges))
        return seen[-1][0]
    monkeypatch.setattr(holes, "regular_edges", spy)
    mesh, density = d3.toroid(4)
    for solve in (static, harmonic, transient):
        solve(mesh, density)
    assert len(seen) == 3 and all(new is cotree for new, cotree in seen)


def test_h5_injected_faults(hollow, monkeypatch):
    density = d3.through(hollow)
    monkeypatch.setitem(holes.INJECT, "holes", False)
    driven = (static, harmonic, PATHS["transient, current"], PATHS["transient, nonlinear"])
    for solve in driven:
        # the residual of a singular system is whatever the factor gives: below 1 on Linux, 1.11 on Windows
        with pytest.raises(ValueError, match=r"solved to a relative residual of \d+(\.\d+)?(e[+-]?\d+)? only \(needed: 0\.001\)"):
            solve(hollow, density)
    transient(hollow, density, coil_voltage={0: 1.0})                  # the residual alone does not see this one
    monkeypatch.setitem(holes.INJECT, "residual", False)
    assert abs(static(hollow, density).magnetic_energy) > 1.0          # 5.4e-8 J with the void meshed
