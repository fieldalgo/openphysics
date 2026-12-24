# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.hexahedra: mesh rules, patch tests, an independent element, balances, scaling and the distortion warning.

The thresholds were registered before the code (docs/packages/galerkin/hexahedra.md, "Validation")."""
from pathlib import Path
import warnings

import numpy as np
import pytest

from galerkin import _hex_elements as cells
from galerkin import box_mesh
from galerkin.hexahedra import (HexDistortionWarning, HexMesh3D, QuadraticHexMesh3D, box_hex_mesh, extrude_quads,
                                solve_elasticity_hex_3d, solve_steady_heat_hex_3d)
from galerkin.mesh3d import MeshCheckError
from hexahedra_cases import by_order, grid, moduli

# The warped cubes hold a cell or two past the first-order bending limit; the warning has its own tests below.
pytestmark = pytest.mark.filterwarnings("ignore::galerkin.hexahedra.HexDistortionWarning")
ORDERS = pytest.mark.parametrize("order", [1, 2])


def warped(order, seed=1, warp=0.2, cells_per_side=3):
    x = np.linspace(0, 1, cells_per_side + 1)
    return by_order(grid(x, x, x, warp=warp, seed=seed), order)


def outer_nodes(mesh):
    return np.unique(np.concatenate(list(mesh.boundary.values())))


def held(nodes, values):
    return {(int(n), c): float(v) for n, row in zip(nodes, values) for c, v in enumerate(row)}


# ---- M1, M2: the mesh format ----------------------------------------------------------------------------------------

def test_valid_meshes_pass_and_keep_their_volume_and_area():
    mesh = grid([0, 0.5, 2], [0, 1, 1.5, 3], [0, 0.1, 1], warp=0.2)
    assert mesh.validate() == []
    assert mesh.volumes().sum() == pytest.approx(6.0, rel=1e-13)
    areas = {tag: cells.face_samples(mesh.nodes, faces)[3].sum() for tag, faces in mesh.tagged_faces.items()}
    exact = {"x0": 3, "x1": 3, "y0": 2, "y1": 2, "z0": 6, "z1": 6}
    assert areas == {tag: pytest.approx(value, rel=1e-13) for tag, value in exact.items()}
    for tag, faces in mesh.tagged_faces.items():                             # outward, against the axes themselves
        outward = (2 * int(tag[1]) - 1) * np.eye(3)["xyz".index(tag[0])]
        np.testing.assert_allclose(cells.face_samples(mesh.nodes, faces)[2], np.broadcast_to(outward, (len(faces), 16, 3)),
                                   atol=1e-12)
    quadratic = QuadraticHexMesh3D.from_mesh(mesh)
    assert quadratic.num_nodes == 5 * 7 * 5
    position = cells.lagrange(cells.LATTICE.astype(float), cells.CORNERS, 1)[0] @ mesh.nodes[mesh.hexes]
    np.testing.assert_allclose(quadratic.nodes[quadratic.hexes], position, atol=1e-15)
    for tag, faces in quadratic.tagged_faces.items():
        axis, side = "xyz".index(tag[0]), int(tag[1])
        assert np.all(quadratic.nodes[faces][..., axis] == side * mesh.nodes[:, axis].max())


def test_extrusion_names_sides_voids_and_regions():
    nodes = [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)]
    quads = [(0, 1, 4, 3), (5, 4, 1, 2)]                                    # the second is listed in both senses below
    sides = {"left": [(0, 3)], "right": [(2, 5)], "front": [(0, 1), (1, 2)], "back": [(3, 4), (4, 5)]}
    mesh = extrude_quads(nodes, quads[:1] + [quads[1][::-1]], [0, 1, 3], cell_regions=[[0, 1], [0, -1]],
                         region_names=["base", "post"], sides=sides)
    assert mesh.num_hexes == 3 and mesh.volumes().sum() == pytest.approx(4.0, rel=1e-13)
    assert {tag: len(f) for tag, f in mesh.tagged_faces.items()} == {
        "left": 2, "right": 1, "front": 3, "back": 3, "z0": 2, "z1": 1, "void": 2}
    assert mesh.volumes()[mesh.regions == 1].sum() == pytest.approx(2.0, rel=1e-13)
    assert set(extrude_quads(nodes, quads, [0, 1]).tagged_faces) == {"side", "z0", "z1"}
    with pytest.raises(ValueError, match="1 outer edges carry no side name"):
        extrude_quads(nodes, quads, [0, 1], sides={**sides, "left": np.zeros((0, 2), int)})
    with pytest.raises(ValueError, match="not strictly convex"):
        extrude_quads(nodes, [(0, 1, 3, 4)], [0, 1])
    with pytest.raises(ValueError, match="strictly increasing"):
        extrude_quads(nodes, quads, [0, 1, 1])


def _tagged(change):
    mesh = box_hex_mesh([0, 1, 2], [0, 1], [0, 1])
    faces = {k: v.copy() for k, v in mesh.tagged_faces.items()}
    change(faces)
    return HexMesh3D(mesh.nodes, mesh.hexes, tagged_faces=faces)


@pytest.mark.parametrize("change, message", [
    (lambda f: f.pop("x0"), "1 exterior faces carry no tag"),
    (lambda f: f.update(again=f["x0"]), "1 exterior faces are tagged more than once"),
    (lambda f: f.update(x0=f["x0"][:, ::-1]), "1 tagged faces are wound inward"),
    (lambda f: f.update(x0=f["x0"][:, [0, 2, 1, 3]]), "do not list their nodes around the face"),
    (lambda f: f.update(middle=[[4, 6, 7, 5]]), "1 tagged faces are not exterior faces"),
    (lambda f: f.update(x0=[[0, 1, 2, 99]]), r"'x0'.*outside \[0, 12\)"),
])
def test_face_rules_are_refused_by_name(change, message):
    mesh = _tagged(change)
    if message.startswith("1 tagged faces are not exterior"):
        middle = np.flatnonzero(mesh.nodes[:, 0] == 1)
        mesh.tagged_faces["middle"] = middle[[0, 1, 3, 2]][None]
        mesh.boundary["middle"] = middle
    with pytest.raises(MeshCheckError, match=message):
        mesh.check()


def test_node_sets_must_match_the_faces():
    mesh = box_hex_mesh([0, 1], [0, 1], [0, 1])
    mesh.boundary["x0"] = mesh.boundary["x0"][:3]
    with pytest.raises(MeshCheckError, match=r"boundary\['x0'\] is not the node set"):
        mesh.check()


def test_cells_are_turned_or_refused():
    mesh = box_hex_mesh([0, 1, 2], [0, 1], [0, 1])
    mirrored = HexMesh3D(mesh.nodes, mesh.hexes[:, [4, 5, 6, 7, 0, 1, 2, 3]], tagged_faces=mesh.tagged_faces)
    np.testing.assert_array_equal(mirrored.check().hexes, mesh.hexes)
    folded = mesh.hexes.copy()
    folded[1] = folded[1][[0, 1, 3, 2, 4, 5, 6, 7]]
    with pytest.raises(ValueError, match="1 of 2 hexahedra are folded or flat"):
        HexMesh3D(mesh.nodes, folded)
    with pytest.raises(ValueError, match="1 hexahedra carry a negative region id"):
        HexMesh3D(mesh.nodes, mesh.hexes, regions=[0, -1])
    with pytest.raises(ValueError, match=r"region ids must lie in \[0, 1\)"):
        HexMesh3D(mesh.nodes, mesh.hexes, regions=[0, 1], region_names=["a"])
    with pytest.raises(ValueError, match="hexes reference node indices"):
        HexMesh3D(mesh.nodes, mesh.hexes + 5)


def test_gmsh_cell_order_is_the_mesh_order():
    """The hexahedra of a transfinite Gmsh block, read by gmshio, pass unchanged."""
    gmshio = pytest.importorskip("gmshio")
    text = ('Point(1) = {0, 0, 0, 1}; Extrude {2, 0, 0} { Point{1}; Layers{2}; Recombine; }\n'
            'Extrude {0, 1, 0} { Curve{1}; Layers{2}; Recombine; }\n'
            'Extrude {0, 0, 1} { Surface{5}; Layers{3}; Recombine; }\nPhysical Volume("block") = {1};\n')
    from gmshio.run import GmshNotFound
    try:
        read = gmshio.generate(text, dim=3)
    except GmshNotFound as missing:
        pytest.skip(str(missing))
    hexes = read.cells("hexahedron")
    used, renumbered = np.unique(hexes, return_inverse=True)
    mesh = HexMesh3D(read.points[used], renumbered.reshape(hexes.shape))
    np.testing.assert_array_equal(mesh.hexes, renumbered.reshape(hexes.shape))
    assert len(mesh.hexes) == 12 and mesh.volumes().sum() == pytest.approx(2.0, rel=1e-13)


# ---- E1, E2, E3: patch tests and zero modes ------------------------------------------------------------------------

@ORDERS
def test_linear_fields_are_exact_on_warped_cells(order):
    mesh, rng = warped(order), np.random.default_rng(0)
    slope, base, outer = rng.normal(size=(3, 3)), rng.normal(size=3), outer_nodes(mesh)
    exact = base + mesh.nodes @ slope.T
    result = solve_elasticity_hex_3d(mesh, youngs_modulus=2.0, poisson_ratio=0.3,
                                     prescribed_displacement=held(outer, exact[outer]))
    assert np.max(np.abs(result.displacement - exact)) <= 1e-12 * np.max(np.abs(exact))
    lam, mu = moduli(2.0, 0.3)
    strain = (slope + slope.T) / 2
    stress = 2 * mu * strain + lam * np.trace(strain) * np.eye(3)
    assert np.max(np.abs(result.strain - strain)) <= 1e-11 * np.max(np.abs(strain))
    assert np.max(np.abs(result.stress - stress)) <= 1e-11 * np.max(np.abs(stress))
    temperature = 300 + mesh.nodes @ slope[0]
    heat = solve_steady_heat_hex_3d(mesh, thermal_conductivity=3.0,
                                    prescribed_temperature=dict(zip(outer.tolist(), temperature[outer].tolist())))
    assert np.max(np.abs(heat.temperature - temperature)) <= 1e-12 * np.max(np.abs(temperature))
    assert np.max(np.abs(heat.heat_flux + 3 * slope[0])) <= 1e-11 * np.max(np.abs(3 * slope[0]))


@pytest.mark.parametrize("poisson_ratio", [0.3, 0.4999])
def test_quadratic_displacement_is_exact_on_warped_27_node_cells(poisson_ratio):
    mesh = warped(2)
    form = np.random.default_rng(3).normal(size=(3, 3, 3))
    form = (form + form.transpose(0, 2, 1)) / 2                              # u_i = form_ijk x_j x_k
    exact, outer = np.einsum("ijk,nj,nk->ni", form, mesh.nodes, mesh.nodes), outer_nodes(mesh)
    lam, mu = moduli(1.0, poisson_ratio)
    body = -2 * ((lam + mu) * np.einsum("jji->i", form) + mu * np.einsum("ijj->i", form))
    result = solve_elasticity_hex_3d(mesh, youngs_modulus=1.0, poisson_ratio=poisson_ratio, body_force_density=body,
                                     prescribed_displacement=held(outer, exact[outer]))
    assert np.max(np.abs(result.displacement - exact)) <= 1e-11 * np.max(np.abs(exact))


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("across", [1, 2])
def test_the_corner_stress_is_exact_in_pure_bending(order, across):
    """sigma_xx = E z and nothing else, also with one cell across, where the mean of the cell is zero."""
    young, nu = 200e9, 0.3
    mesh = by_order(box_hex_mesh(np.linspace(0, 4, 5), np.linspace(0, 1, 3), np.linspace(-0.5, 0.5, across + 1)), order)
    x, y, z = mesh.nodes.T
    exact = np.column_stack([x * z, -nu * y * z, -(x * x + nu * (z * z - y * y)) / 2])
    held = {(int(n), c): exact[n, c] for n in np.unique(mesh.outward_boundary_faces()) for c in range(3)}
    result = solve_elasticity_hex_3d(mesh, youngs_modulus=young, poisson_ratio=nu, prescribed_displacement=held)
    want = np.zeros((mesh.num_hexes, 8, 3, 3))
    want[..., 0, 0] = young * z[mesh.hexes[:, :8]]
    np.testing.assert_allclose(result.corner_stress, want, rtol=0, atol=1e-10 * young)
    assert np.abs(result.stress[:, 0, 0]).max() == pytest.approx(young * (0.5 - 0.5 / across), abs=1e-10 * young)


def test_quadratic_temperature_is_exact_on_warped_27_node_cells():
    mesh = warped(2)
    form = np.random.default_rng(4).normal(size=(3, 3))
    exact, outer = np.einsum("jk,nj,nk->n", form, mesh.nodes, mesh.nodes), outer_nodes(mesh)
    result = solve_steady_heat_hex_3d(mesh, thermal_conductivity=2.0, heat_source_density=-4 * np.trace(form),
                                      prescribed_temperature=dict(zip(outer.tolist(), exact[outer].tolist())))
    assert np.max(np.abs(result.temperature - exact)) <= 1e-11 * np.max(np.abs(exact))


@ORDERS
def test_free_warped_cells_have_only_rigid_modes(order):
    corners = cells.CORNERS / 2 + np.random.default_rng(5).uniform(-0.2, 0.2, (20, 8, 3))
    rule, one = cells.Rule(order), np.ones(20)
    for blocks, modes in ((cells.ElasticCells(rule, corners, one, 1.5 * one).condensed(), 6),
                          (cells.conduction_blocks(rule, corners, one), 1)):
        values = np.linalg.eigvalsh(blocks)
        assert np.all(np.sum(np.abs(values) < 1e-10 * values[:, -1:], axis=1) == modes)
        assert np.all(values > -1e-13 * values[:, -1:])


# ---- R2: the first-order element written a second time, in Voigt form with plain loops ------------------------------

def _voigt(gradient):
    x, y, z = gradient
    return np.array([[x, 0, 0], [0, y, 0], [0, 0, z], [y, x, 0], [0, z, y], [z, 0, x]])


def _element_by_loops(corners, lam, mu):
    signs = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]

    def slopes(p):
        return np.array([[s[c] / 8 * np.prod([1 + s[k] * p[k] for k in range(3) if k != c]) for c in range(3)]
                         for s in signs])

    elastic = np.diag([2 * mu] * 3 + [mu] * 3) + lam * np.outer([1, 1, 1, 0, 0, 0], [1, 1, 1, 0, 0, 0])
    centre = corners.T @ slopes((0, 0, 0))                                   # d x_i / d xi_j
    full = np.zeros((36, 36))
    for a in (-1, 1):
        for b in (-1, 1):
            for c in (-1, 1):
                p = np.array([a, b, c]) / np.sqrt(3)
                local = slopes(p)
                jacobian = corners.T @ local
                ratio = np.linalg.det(centre) / np.linalg.det(jacobian)
                columns = [_voigt(row) for row in local @ np.linalg.inv(jacobian)]
                for k in range(3):
                    slope = np.zeros(3)
                    slope[k] = -2 * p[k]
                    columns.append(ratio * _voigt(slope @ np.linalg.inv(centre)))
                for k in range(3):
                    volume = np.zeros((6, 1))
                    volume[:3] = ratio * p[k] * p[(k + 1) % 3]
                    columns.append(volume)
                strain = np.hstack(columns)
                full += np.linalg.det(jacobian) * strain.T @ elastic @ strain
    inner = np.linalg.solve(full[24:, 24:], full[24:, :24])
    return full[:24, :24] - full[:24, 24:] @ inner


def test_first_order_stiffness_equals_an_independent_element():
    corners = np.array([1.0, 0.5, 0.2]) * (cells.CORNERS / 2 + np.random.default_rng(6).uniform(-0.15, 0.15, (8, 8, 3)))
    lam, mu = np.linspace(0.5, 400, 8), np.linspace(1, 2, 8)
    found = cells.ElasticCells(cells.Rule(1), corners, mu, lam).condensed()
    for matrix, cell, l, m in zip(found, corners, lam, mu):
        expected = _element_by_loops(cell, l, m)
        assert np.max(np.abs(matrix - expected)) <= 1e-12 * np.max(np.abs(expected))


# ---- C3, Q1, U1: a layered wall, balances and units -----------------------------------------------------------------

@ORDERS
def test_layered_wall_with_convection_matches_the_series_resistance(order):
    mesh = by_order(grid([0, 1], [0, 1], [0, 0.1, 0.12, 0.3], regions=[0, 1, 2], names=["a", "b", "c"]), order)
    k, thickness, cold, hot = (4.0, 0.05, 20.0), (0.1, 0.02, 0.18), (8.0, 290.0), (25.0, 400.0)
    flux = (hot[1] - cold[1]) / (1 / cold[0] + 1 / hot[0] + sum(t / c for t, c in zip(thickness, k)))
    result = solve_steady_heat_hex_3d(mesh, thermal_conductivity=dict(zip("abc", k)), prescribed_temperature={},
                                      convection={"z0": cold, "z1": hot})
    z = mesh.nodes[:, 2]
    exact = cold[1] + flux / cold[0] + np.interp(z, [0, 0.1, 0.12, 0.3],
                                                 np.r_[0, np.cumsum([flux * t / c for t, c in zip(thickness, k)])])
    assert np.max(np.abs(result.temperature - exact)) <= 1e-10 * np.max(exact)
    np.testing.assert_allclose(result.heat_flux, [[0, 0, -flux]] * 3, atol=1e-10 * flux)


@ORDERS
@pytest.mark.parametrize("iterated", [False, True])
@pytest.mark.parametrize("conductor, ratio", [(0, 1e-6), (0, 1e-9), (0, 1e-12), (2, 1e-6), (2, 1e-9), (2, 1e-12),
                                              (1, 1e-6), (1, 1e-9)])
@pytest.mark.parametrize("ends", ["fixed", "convection"])
def test_heat_flux_keeps_its_digits_beside_an_insulator(order, iterated, ratio, conductor, ends, monkeypatch):
    """Three layers, one conducting 1/ratio times better than the others, on a warped mesh: the flux of every layer
    and the reaction against the series resistance. The conductor lies at the fixed end, at the other end (400 K or
    convection), or between the insulators with no prescribed node of its own (there the error grows below 1e-9, as on tetrahedra: see the page's limits)."""
    from galerkin import _spd_solve
    if iterated:
        monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 10)
    z = np.linspace(0, 1, 11)
    heights = z[[0, 3, 6, 10]]
    mesh = by_order(grid(np.linspace(0, 1, 3), np.linspace(0, 1, 3), z, warp=0.2, keep=heights,
                         regions=np.repeat([0, 1, 2], [3, 3, 4]), names=["a", "b", "c"]), order)
    k = np.full(3, 100.0 * ratio)
    k[conductor] = 100.0
    prescribed = {int(n): 300.0 for n in mesh.boundary["z0"]}
    resistance, convection = np.sum(np.diff(heights) / k), None
    if ends == "fixed":
        prescribed.update({int(n): 400.0 for n in mesh.boundary["z1"]})
    else:
        convection = {"z1": (5.0, 400.0)}
        resistance += 1 / 5.0
    result = solve_steady_heat_hex_3d(mesh, thermal_conductivity=dict(zip("abc", k)), prescribed_temperature=prescribed,
                                      convection=convection)
    flux = -100 / resistance
    assert np.max(np.abs(result.heat_flux - [0, 0, flux])) <= 1e-10 * abs(flux)
    assert result.reaction_heat_rate[mesh.boundary["z0"]].sum() == pytest.approx(flux, rel=1e-10)
    levels = 300 - flux * np.r_[0, np.cumsum(np.diff(heights) / k)]
    assert np.max(np.abs(result.temperature - np.interp(mesh.nodes[:, 2], heights, levels))) <= 1e-10 * 400
    assert np.all(result.temperature[mesh.boundary["z0"]] == 300.0)


@ORDERS
def test_forces_moments_and_heat_balance(order):
    mesh = warped(order)
    base = mesh.boundary["z0"]
    result = solve_elasticity_hex_3d(mesh, youngs_modulus=3.0, poisson_ratio=0.2, body_force_density=(0.3, -0.1, 2.0),
                                     traction={"x1": (0.0, 1.0, -2.0), "z1": lambda p, n: p[:, :1] * n},
                                     prescribed_displacement=held(base, np.zeros((len(base), 3))))
    force = result.applied_force + result.reaction_force
    size = np.abs(result.applied_force).sum()
    np.testing.assert_allclose(result.applied_force.sum(axis=0), [0.3, 0.9, 0.5], atol=1e-12)
    assert np.max(np.abs(force.sum(axis=0))) <= 1e-10 * size
    assert np.max(np.abs(np.cross(mesh.nodes, force).sum(axis=0))) <= 1e-10 * size
    heat = solve_steady_heat_hex_3d(mesh, thermal_conductivity=2.0, heat_source_density=5.0,
                                    prescribed_temperature={int(n): 300.0 for n in base},
                                    inward_heat_flux={"x1": 3.0}, convection={"z1": (4.0, 310.0)})
    rates = (heat.generated_heat_rate, heat.reaction_heat_rate, -heat.outward_prescribed_heat_rate,
             -heat.outward_convective_heat_rate)
    assert heat.generated_heat_rate.sum() == pytest.approx(5.0, rel=1e-12)
    assert heat.outward_prescribed_heat_rate.sum() == pytest.approx(-3.0, rel=1e-12)
    assert heat.relative_conservation_residual <= 1e-10
    assert abs(sum(r.sum() for r in rates)) <= 1e-10 * sum(np.abs(r).sum() for r in rates)


@ORDERS
def test_micrometre_models_scale(order):
    def solve(scale):
        mesh = grid(*[np.linspace(0, scale, 4)] * 3, warp=0.2)
        mesh = by_order(mesh, order)
        base = mesh.boundary["z0"]
        elastic = solve_elasticity_hex_3d(mesh, youngs_modulus=2e11, poisson_ratio=0.45, traction={"z1": (1e6, 0, 0)},
                                          prescribed_displacement=held(base, np.zeros((len(base), 3))))
        heat = solve_steady_heat_hex_3d(mesh, thermal_conductivity=2.0, inward_heat_flux={"z1": 1 / scale},
                                        prescribed_temperature={int(n): 0.0 for n in base})
        return elastic.displacement / scale, elastic.stress, heat.temperature
    for large, small in zip(solve(1.0), solve(1e-6)):
        assert np.max(np.abs(large - small)) <= 1e-10 * np.max(np.abs(large))


# ---- W1: the distortion warning --------------------------------------------------------------------------------------

def tapered(lean, *, cells_along=6, size=(6.0, 0.2, 0.1)):
    """A bar whose cell sides lean alternately by ``lean`` (m) at y = 0 and y = size[1]."""
    mesh = box_hex_mesh(np.linspace(0, size[0], cells_along + 1), [0, size[1]], [0, size[2]])
    nodes, column = mesh.nodes.copy(), np.rint(mesh.nodes[:, 0] / size[0] * cells_along).astype(int)
    inner = (column > 0) & (column < cells_along)
    nodes[:, 0] += inner * np.where(column % 2, 1, -1) * lean * (2 * nodes[:, 1] / size[1] - 1)
    return HexMesh3D(nodes, mesh.hexes, tagged_faces=mesh.tagged_faces)


def tip_ratio(mesh, axis, size=(6.0, 0.2, 0.1)):
    """Mean tip deflection under a uniform end shear over Timoshenko's P L^3 / 3 E I + P L / (5/6 G A)."""
    young, nu, (length, b, t) = 1e7, 0.3, size
    depth, width = (b, t) if axis == 1 else (t, b)
    load = np.zeros(3)
    load[axis] = 1 / (b * t)
    base = mesh.boundary["x0"]
    result = solve_elasticity_hex_3d(mesh, youngs_modulus=young, poisson_ratio=nu, traction={"x1": load},
                                     prescribed_displacement=held(base, np.zeros((len(base), 3))))
    deflection = np.sum(result.applied_force * result.displacement)          # force 1: the mean over the end face
    return deflection / (length ** 3 / (3 * young * width * depth ** 3 / 12)
                         + length / (5 / 6 * young / (2 * (1 + nu)) * width * depth))


def test_distorted_first_order_cells_warn_once_and_only_there():
    with warnings.catch_warnings():
        warnings.simplefilter("error", HexDistortionWarning)
        straight = tip_ratio(tapered(0.0), 1)
        tip_ratio(tapered(0.003), 1)                                         # bending distortion 0.15
        quadratic = tip_ratio(QuadraticHexMesh3D.from_mesh(tapered(0.1)), 1)
        solve_steady_heat_hex_3d(tapered(0.1), thermal_conductivity=1.0, prescribed_temperature={0: 1.0})
    with pytest.warns(HexDistortionWarning, match=r"6 of 6 first-order hexahedra are distorted") as caught:
        bent = tip_ratio(tapered(0.1), 1)
    assert len(caught) == 1 and caught[0].filename == __file__
    assert 0.95 <= quadratic <= 1.02 and 0.95 <= straight <= 1.02
    print(f"tip deflection over Timoshenko: straight 8-node {straight:.3f}, tapered 8-node {bent:.3f}, "
          f"tapered 27-node {quadratic:.3f}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert tip_ratio(tapered(0.1), 1) == bent                            # the warning changes no number


@pytest.mark.parametrize("axis", [1, 2])
def test_27_node_cells_bend_on_a_tapered_mesh(axis):
    """The registered bar: sides leaning 45 degrees over y, loaded along y and along z."""
    assert 0.95 <= tip_ratio(QuadraticHexMesh3D.from_mesh(tapered(0.1)), axis) <= 1.02


# ---- refusals -------------------------------------------------------------------------------------------------------

def test_solver_refusals():
    mesh = box_hex_mesh([0, 1, 2], [0, 1], [0, 1])
    base = held(mesh.boundary["x0"], np.zeros((4, 3)))
    elastic = dict(youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=base)
    with pytest.raises(TypeError, match="HexMesh3D"):
        solve_elasticity_hex_3d(box_mesh(1, 1, 1, 1, 1, 1), **elastic)
    with pytest.raises(ValueError, match="poisson_ratio"):
        solve_elasticity_hex_3d(mesh, **{**elastic, "poisson_ratio": 0.5})
    with pytest.raises(ValueError, match="unconstrained rigid-body modes"):
        solve_elasticity_hex_3d(mesh, **{**elastic, "prescribed_displacement": {(0, c): 0.0 for c in range(3)}})
    with pytest.raises(ValueError, match="nonempty exterior face tag, got 'top'"):
        solve_elasticity_hex_3d(mesh, **elastic, traction={"top": (0, 0, 1)})
    with pytest.raises(ValueError, match=r"finite real values of shape \(16, 3\)"):
        solve_elasticity_hex_3d(mesh, **elastic, traction={"x1": lambda p, n: p[:, 0]})
    heat = dict(thermal_conductivity=1.0, prescribed_temperature={0: 1.0})
    with pytest.raises(TypeError, match="HexMesh3D"):
        solve_steady_heat_hex_3d(box_mesh(1, 1, 1, 1, 1, 1), **heat)
    with pytest.raises(ValueError, match="needs a prescribed node or positive convection"):
        solve_steady_heat_hex_3d(mesh, thermal_conductivity=1.0, prescribed_temperature={})
    with pytest.raises(ValueError, match="must lie on the exterior"):
        inner = box_hex_mesh([0, 1, 2], [0, 1, 2], [0, 1, 2])
        centre = int(np.flatnonzero(np.all(inner.nodes == 1, axis=1))[0])
        solve_steady_heat_hex_3d(inner, thermal_conductivity=1.0, prescribed_temperature={centre: 1.0})
    with pytest.raises(ValueError, match="lies entirely on prescribed-temperature nodes"):
        solve_steady_heat_hex_3d(mesh, thermal_conductivity=1.0, inward_heat_flux={"x0": 1.0},
                                 prescribed_temperature={int(n): 1.0 for n in mesh.boundary["x0"]})


def test_cells_joined_along_an_edge_are_a_mechanism():
    """Two cubes with one common edge: holding one leaves the other free to turn about that edge."""
    mesh = extrude_quads([(0, 0), (1, 0), (1, 1), (0, 1), (2, 1), (2, 2), (1, 2)], [(0, 1, 2, 3), (2, 4, 5, 6)], [0, 1])
    nodes = np.flatnonzero(mesh.nodes[:, 0] == 0)
    with pytest.raises(ValueError, match="1 free motion of parts that meet the rest only along a line"):
        solve_elasticity_hex_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3,
                                prescribed_displacement=held(nodes, np.zeros((len(nodes), 3))))


@ORDERS
def test_iterated_solves_equal_the_factorization(order, monkeypatch):
    from galerkin import _spd_solve
    mesh = warped(order, cells_per_side=3)
    base = mesh.boundary["z0"]

    def solve():
        elastic = solve_elasticity_hex_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, traction={"z1": (1.0, 0, 1.0)},
                                          prescribed_displacement=held(base, np.zeros((len(base), 3))))
        heat = solve_steady_heat_hex_3d(mesh, thermal_conductivity=1.0, heat_source_density=1.0,
                                        prescribed_temperature={int(n): 1.0 for n in base})
        return elastic.displacement, heat.temperature
    direct = solve()
    calls = []
    original = _spd_solve._iterate

    def counted(*args, **kwargs):
        calls.append(original(*args, **kwargs))
        return calls[-1]
    monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 10)
    monkeypatch.setattr(_spd_solve, "_iterate", counted)
    for a, b in zip(direct, solve()):
        assert np.max(np.abs(a - b)) <= 1e-10 * np.max(np.abs(a))
    assert len(calls) == 2 and all(x is not None for x in calls)


@pytest.mark.parametrize("page", ["docs/packages/galerkin/hexahedra.md",
                                  "docs/locales/ko/pages/packages/galerkin/hexahedra.md"])
def test_the_documented_example_runs(page, capsys):
    path = Path(__file__).resolve().parents[2] / page
    code = path.read_text(encoding="utf-8").split("```python\n")[1].split("```")[0]
    exec(compile(code, page, "exec"), {})
    assert "displacement components, tip -" in capsys.readouterr().out


@pytest.mark.parametrize("order", [1, 2])
def test_direct_fallback_off_iterates_alone_and_refuses_what_it_does_not_solve(order, monkeypatch):
    from galerkin import _spd_solve
    from galerkin.hexahedra import solve_thermoelasticity_hex_3d
    monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 50)

    def model(length, cells):
        mesh = box_hex_mesh(np.linspace(0, length, cells + 1), np.linspace(0, 1, 4), np.linspace(0, 1, 4))
        mesh = mesh if order == 1 else QuadraticHexMesh3D.from_mesh(mesh)
        return mesh, dict(youngs_modulus=1.0, poisson_ratio=0.3, body_force_density=(0.0, 0.0, -1.0),
                          prescribed_displacement={(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)})

    mesh, given = model(1.0, 3)
    want = solve_elasticity_hex_3d(mesh, **given)
    monkeypatch.setattr("galerkin.hexahedra.factor_operator", None)             # nothing may be factored
    got = solve_elasticity_hex_3d(mesh, direct_fallback=False, **given)
    np.testing.assert_allclose(got.displacement, want.displacement, rtol=0, atol=1e-7 * np.abs(want.displacement).max())
    hot = dict(temperature=np.full(mesh.num_nodes, 310.0), stress_free_temperature=300.0, linear_expansion_coefficient=1e-5)
    solve_thermoelasticity_hex_3d(mesh, direct_fallback=False, **hot, **given)
    mesh, given = model(3000.0, 60)
    with pytest.raises(ValueError, match="direct_fallback is off"):
        solve_elasticity_hex_3d(mesh, direct_fallback=False, **given)


@ORDERS
def test_the_stiffness_keeps_its_zeros_whatever_the_chunks(order, monkeypatch):
    """The couplings of boxes that are exactly zero stay stored: the elimination order needs the three unknowns of a node to couple
    to the same nodes. SciPy's sum of the chunks left them out, and the factors of large first-order grids filled twice as much."""
    x = np.linspace(0, 1, 5)
    mesh = by_order(grid(x, x, x), order)
    linear = mesh if order == 1 else mesh.linear_mesh

    def stiffness():
        size = 3 * mesh.hexes.shape[1]                # neighbours cancel: entries of +1 and -1 by turns
        return cells.assemble(mesh.hexes, linear.nodes[linear.hexes], mesh.num_nodes, 3,
                              lambda part, x: np.where(np.arange(len(linear.hexes))[part] % 2, 1.0, -1.0)[:, None, None]
                              * np.ones((len(x), size, size)))
    whole = stiffness()
    monkeypatch.setattr(cells, "_CHUNK_ENTRIES", 1)
    pieces = stiffness()
    assert np.array_equal(whole.indptr, pieces.indptr) and np.array_equal(whole.indices, pieces.indices)
    assert np.array_equal(whole.data, pieces.data) and np.any(whole.data == 0)
