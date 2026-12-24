# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.stress_recovery: the estimate of how much too stiff linear cells are, against second-order cells and beam theory."""
import numpy as np
import pytest

from galerkin.elasticity import solve_elasticity
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.stress_recovery import design_stiffness, linear_cell_stiffness, recovered_cell_expansion, recovered_cell_tensor


def cantilever(cells, nu=.3, plane="stress", length=10.0, load=(0.0, -1.0)):
    mesh = rectangle_mesh(length, 1.0, round(length*cells), cells)
    held = {(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["left"]) for c in (0, 1)}
    r = solve_elasticity(mesh, youngs_modulus=1.0, poisson_ratio=nu, plane=plane, prescribed_displacement=held,
                         traction={"right": load})
    [body] = linear_cell_stiffness(mesh, stress=r.stress, youngs_modulus=1.0, poisson_ratio=nu, plane=plane)
    return np.abs(np.asarray(r.displacement)[:, 1]).max(), body


@pytest.mark.parametrize("cells, true, given", [(1, .23, .24), (2, .54, .51), (4, .82, .82), (8, .95, .95)])
def test_a_bent_bar(cells, true, given):
    """Against Timoshenko's beam."""
    deflection, body = cantilever(cells)
    beam = 10**3/3*12 + 10/(5/6/2.6)
    assert deflection/beam == pytest.approx(true, abs=.01)
    assert body.deflection_ratio == pytest.approx(given, abs=.01)


def test_a_nearly_incompressible_bar_in_plane_strain():
    """8 cells through: 0.61 of the second-order deflection at nu 0.49, 0.94 at 0.3."""
    assert cantilever(8, .49, "strain")[1].deflection_ratio == pytest.approx(.63, abs=.01)
    assert cantilever(8, .3, "strain")[1].deflection_ratio == pytest.approx(.95, abs=.01)
    assert cantilever(8, .49, "strain")[1].largest_poisson_ratio == .49


def test_a_prescribed_displacement_gives_too_large_a_reaction():
    """The end is pushed down: with 4 cells through, the reaction is 1/ratio = 1.22 times that of second-order triangles."""
    mesh = rectangle_mesh(10.0, 1.0, 40, 4)
    left, right = (np.unique(mesh.boundary_edges[side]) for side in ("left", "right"))
    first = solve_elasticity(mesh, youngs_modulus=1.0, poisson_ratio=.3, plane="stress", prescribed_displacement={
        **{(int(k), c): 0.0 for k in left for c in (0, 1)}, **{(int(k), 1): -1.0 for k in right}})
    second = solve_elasticity(mesh, youngs_modulus=1.0, poisson_ratio=.3, plane="stress", element_order=2,
                              prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0, ("right", 1): -1.0})
    pushed = [r.reaction_force_per_depth[np.asarray(r.displacement)[:, 1] < -1 + 1e-12][:, 1].sum() for r in (first, second)]
    [body] = linear_cell_stiffness(mesh, stress=first.stress, youngs_modulus=1.0, poisson_ratio=.3, plane="stress")
    assert pushed[0]/pushed[1] == pytest.approx(1.22, abs=.01)
    assert body.deflection_ratio*pushed[0]/pushed[1] == pytest.approx(1.0, abs=.02)


@pytest.mark.parametrize("cells", [4, 8, 16])
def test_a_reentrant_corner_is_not_taken_for_stiff_cells(cells):
    """An L-shaped domain hung from one leg and pulled at the other: 0.95 to 0.99 of the true compliance from 8 cells per leg on."""
    whole = rectangle_mesh(2.0, 2.0, 2*cells, 2*cells)
    centre = whole.nodes[whole.triangles].mean(axis=1)
    kept = whole.triangles[(centre[:, 0] < 1) | (centre[:, 1] < 1)]
    used, cell = np.unique(kept, return_inverse=True)
    nodes, cell = whole.nodes[used], cell.reshape(-1, 3)
    top, end = np.flatnonzero(nodes[:, 1] > 2 - 1e-9), np.flatnonzero(nodes[:, 0] > 2 - 1e-9)
    end = end[np.argsort(nodes[end, 1])]
    mesh = Mesh(nodes, cell, {"end": end}, boundary_edges={"end": np.column_stack([end[:-1], end[1:]])})
    r = solve_elasticity(mesh, youngs_modulus=1.0, poisson_ratio=.3, plane="stress", traction={"end": (1.0, 0.0)},
                         prescribed_displacement={(int(k), c): 0.0 for k in top for c in (0, 1)})
    [body] = linear_cell_stiffness(mesh, stress=r.stress, youngs_modulus=1.0, poisson_ratio=.3, plane="stress")
    assert body.deflection_ratio == pytest.approx({4: .87, 8: .96, 16: .99}[cells], abs=.01)


def test_a_stress_that_linear_cells_hold_gives_one_also_across_materials():
    mesh = rectangle_mesh(2.0, 1.0, 8, 4)
    right = (mesh.nodes[mesh.triangles].mean(axis=1)[:, 0] > 1).astype(int)
    mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, boundary_edges=mesh.boundary_edges, regions=right, region_names=["a", "b"])
    stress = np.where(right[:, None], [2.0, 5.0, 0.0], [2.0, 1.0, 0.0])                      # sigma_yy jumps with the material
    [body] = linear_cell_stiffness(mesh, stress=stress, youngs_modulus={"a": 1.0, "b": 9.0}, poisson_ratio={"a": .3, "b": .2}, plane="stress")
    assert body.deflection_ratio == pytest.approx(1.0, abs=1e-12)


def test_every_body_is_judged_by_itself():
    a, b = box_mesh(1.0, 1.0, 1.0, 2, 2, 2), box_mesh(10.0, 1.0, 1.0, 10, 1, 1)
    n = len(a.nodes)
    mesh = Mesh3D(np.r_[a.nodes, b.nodes + [0, 3, 0]], np.r_[a.tets, b.tets + n], tagged_faces={
        "low": a.tagged_faces["z0"], "top": a.tagged_faces["z1"], "root": b.tagged_faces["x0"] + n, "tip": b.tagged_faces["x1"] + n,
        "a": np.concatenate([a.tagged_faces[t] for t in ("x0", "x1", "y0", "y1")]),
        "b": np.concatenate([b.tagged_faces[t] for t in ("z0", "z1", "y0", "y1")]) + n})
    held = {(int(k), c): 0.0 for t in ("low", "root") for k in np.unique(mesh.tagged_faces[t]) for c in range(3)}
    r = solve_elasticity_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.0, prescribed_displacement=held,
                            traction={"top": (0, 0, -100.0), "tip": (0, 0, -1e-6)})
    bar, block = linear_cell_stiffness(mesh, stress=r.stress, youngs_modulus=1.0, poisson_ratio=0.0)
    assert np.array_equal(bar.cells, np.arange(len(a.tets), len(mesh.tets))) and bar.deflection_ratio < .7
    assert block.deflection_ratio == pytest.approx(1.0, abs=1e-9)


def test_refusals():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    stress = np.zeros((len(mesh.triangles), 3))
    with pytest.raises(ValueError, match="plane"):
        linear_cell_stiffness(mesh, stress=stress, youngs_modulus=1.0, poisson_ratio=.3)
    with pytest.raises(ValueError, match="one value per cell"):
        linear_cell_stiffness(mesh, stress=stress[1:], youngs_modulus=1.0, poisson_ratio=.3, plane="stress")
    with pytest.raises(TypeError):
        linear_cell_stiffness(mesh, stress=stress, youngs_modulus="1 GPa", poisson_ratio=.3, plane="stress")
    assert linear_cell_stiffness(mesh, stress=stress, youngs_modulus=1.0, poisson_ratio=.3, plane="stress")[0].deflection_ratio == 1.0


def test_a_body_that_moves_without_strain_is_not_judged():
    """Two separate bars: one only moves, the other bends. The rounding of the first one's stress gives no ratio, with the bent bar
    beside it or, given the displacement, alone."""
    one = rectangle_mesh(10.0, 1.0, 20, 2)
    count = len(one.nodes)
    both = Mesh(np.vstack([one.nodes, one.nodes + [0, 5]]), np.vstack([one.triangles, one.triangles + count]),
                {**one.boundary, **{f"upper {side}": nodes + count for side, nodes in one.boundary.items()}})
    left, right = (np.unique(one.boundary_edges[side]) for side in ("left", "right"))
    moved = {(int(k), c): .3 for k in left for c in (0, 1)}
    bent = {(int(k) + count, c): value for nodes, value in ((left, 0.0), (right, -.1)) for k in nodes for c in (0, 1) if c or not value}
    steel = {"youngs_modulus": 200e9, "poisson_ratio": .3, "plane": "stress"}
    r = solve_elasticity(both, prescribed_displacement={**moved, **bent}, **steel)
    worst, still = linear_cell_stiffness(both, stress=r.stress, **steel)
    assert worst.cells.min() == len(one.triangles) and worst.deflection_ratio == pytest.approx(.51, abs=.02)
    assert still.deflection_ratio == 1 and still.stress > 0
    r = solve_elasticity(one, prescribed_displacement=moved, **steel)
    assert linear_cell_stiffness(one, stress=r.stress, **steel)[0].deflection_ratio < .9
    assert linear_cell_stiffness(one, stress=r.stress, displacement=r.displacement, **steel)[0].deflection_ratio == 1


def test_blocks_of_cells_change_nothing_and_keep_the_memory_small(monkeypatch):
    """The same bits whatever the block, two materials and two bodies included, and at most 300 bytes a cell: a sparse matrix of
    the averages and a copy of the stress took about 500."""
    import tracemalloc

    from galerkin import stress_recovery
    box = box_mesh(1.0, 1.0, 1.0, 14, 14, 14)
    nodes, tets = np.vstack([box.nodes, box.nodes + [2.0, 0, 0]]), np.vstack([box.tets, box.tets + box.num_nodes])
    mesh = Mesh3D(nodes, tets, regions=(nodes[tets].mean(axis=1)[:, 2] > 0.5).astype(int), region_names=["low", "high"])
    stress = np.random.default_rng(1).normal(size=(len(tets), 3, 3))*1e6
    given = dict(stress=stress + stress.swapaxes(1, 2), youngs_modulus={"low": 2e11, "high": 1e9},
                 poisson_ratio={"low": 0.3, "high": 0.45}, displacement=np.sin(nodes)*1e-5)
    found = []
    for block in (len(tets), 1000, 7):
        monkeypatch.setattr(stress_recovery, "BLOCK", block)
        found.append([(one.deflection_ratio, one.stress, one.cells.tobytes()) for one in linear_cell_stiffness(mesh, **given)])
    assert len(found[0]) == 2 and found[0] == found[1] == found[2]
    monkeypatch.setattr(stress_recovery, "BLOCK", 1000)
    tracemalloc.start()
    linear_cell_stiffness(mesh, **given)
    assert tracemalloc.get_traced_memory()[1] <= 300*len(tets)
    tracemalloc.stop()


# ----------------------------------------------------------------------------- cells with every node held

def sheared(layers, order=1, refine=1):
    """A block 1 thick with its bottom held and its top moved sideways; the energy, the result and the held nodes."""
    from galerkin import QuadraticMesh3D
    box = box_mesh(2.0, 2.0, 1.0, 2*layers*refine, 2*layers*refine, layers*refine)
    space = box if order == 1 else QuadraticMesh3D(box)
    top, bottom = (np.flatnonzero(np.abs(np.asarray(space.nodes)[:, 2] - z) < 1e-9) for z in (1, 0))
    held = {**{(int(k), c): 0.0 for k in bottom for c in range(3)}, **{(int(k), c): 1e-3*(c == 0) for k in top for c in range(3)}}
    r = solve_elasticity_3d(space, youngs_modulus=1.0, poisson_ratio=.3, prescribed_displacement=held)
    node = np.zeros(len(space.nodes), dtype=bool)
    node[top] = node[bottom] = True
    return float(np.sum(np.asarray(r.reaction_force)*np.asarray(r.displacement))), box, r, node


def test_one_layer_between_two_held_faces_is_said_to_be_unjudged():
    """Its stress is uniform and it takes 1.18 times the true force: the ratio alone says 1."""
    energy, mesh, r, held = sheared(1)
    true = sheared(1, 2, 4)[0]/energy
    given = dict(stress=r.stress, youngs_modulus=1.0, poisson_ratio=.3, displacement=r.displacement)
    [without], [body] = linear_cell_stiffness(mesh, **given), linear_cell_stiffness(mesh, held_nodes=held, **given)
    assert true == pytest.approx(.845, abs=.005) and held.all()
    assert without.deflection_ratio == pytest.approx(1) and without.held_share == 0
    assert body.deflection_ratio == 1 and body.held_share == 1


def test_no_held_cell_changes_no_bit():
    _, mesh, r, held = sheared(2)
    given = dict(stress=r.stress, youngs_modulus=1.0, poisson_ratio=.3, displacement=r.displacement)
    [without], [body] = linear_cell_stiffness(mesh, **given), linear_cell_stiffness(mesh, held_nodes=held, **given)
    assert held.any() and not held[mesh.tets].all(axis=1).any()
    assert body.deflection_ratio == without.deflection_ratio < 1 and body.held_share == 0


def test_held_cells_are_left_out_of_both_energies():
    """Of a bent bar the part with every node held counts in neither energy: the ratio is that of the other cells."""
    mesh = rectangle_mesh(4.0, 1.0, 8, 2)
    r = solve_elasticity(mesh, youngs_modulus=1.0, poisson_ratio=.3, plane="stress", traction={"right": (0.0, -1.0)},
                         prescribed_displacement={(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["left"]) for c in (0, 1)})
    given = dict(stress=r.stress, youngs_modulus=1.0, poisson_ratio=.3, plane="stress")
    [whole] = linear_cell_stiffness(mesh, **given)
    [part] = linear_cell_stiffness(mesh, held_nodes=mesh.nodes[:, 0] < 1.01, **given)
    energy = np.einsum("ti,ij,tj->t", np.asarray(r.stress)[:, :3], np.array([[1, -.3, 0], [-.3, 1, 0], [0, 0, 2.6]]), np.asarray(r.stress)[:, :3])
    given_cells = (mesh.nodes[mesh.triangles][:, :, 0] < 1.01).all(axis=1)
    assert part.held_share == pytest.approx(energy[given_cells].sum()/energy.sum()) and 0 < part.held_share < 1
    assert part.deflection_ratio != whole.deflection_ratio and len(part.cells) == len(mesh.triangles)


@pytest.mark.parametrize("held", [[0, 1], np.zeros(3, dtype=bool), np.zeros(8)])
def test_held_nodes_is_a_boolean_per_node(held):
    mesh = box_mesh(1., 1., 1., 1, 1, 1)
    with pytest.raises(ValueError, match="one boolean per node"):
        linear_cell_stiffness(mesh, stress=np.zeros((len(mesh.tets), 3, 3)), youngs_modulus=1.0, poisson_ratio=.3, held_nodes=held)


# ----------------------------------------------------------------------------- an elasticity tensor

def turned_ply(turn=0.6, nu=0.3):
    from galerkin.anisotropic_material import orthotropic_elasticity_tensor, rotate_elasticity_tensor
    c, s = np.cos(turn), np.sin(turn)
    return rotate_elasticity_tensor(orientation=np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]), elasticity_tensor=orthotropic_elasticity_tensor(
        youngs_modulus=(40., 10., 10.), poisson_ratio=(nu, nu, .4), shear_modulus=(5., 5., 3.4)))


def bent(mesh, tensor, order=1):
    space = mesh
    if order == 2:
        from galerkin import QuadraticMesh3D
        space = QuadraticMesh3D(mesh)
    held = {(int(k), c): 0.0 for k in np.flatnonzero(np.asarray(space.nodes)[:, 0] < 1e-12) for c in range(3)}
    r = solve_elasticity_3d(space, elasticity_tensor=tensor, prescribed_displacement=held, traction={"x1": (0, 0, 1e-3)})
    return r, float(np.sum(np.asarray(r.applied_force)*np.asarray(r.displacement)))


@pytest.mark.parametrize("cells", [1, 2, 4])
def test_an_orthotropic_bar_against_ten_node_tetrahedra(cells):
    mesh, tensor = box_mesh(6.0, 1.0, 1.0, 6*cells, cells, cells), turned_ply()
    first, work = bent(mesh, tensor)
    [body] = linear_cell_stiffness(mesh, stress=first.stress, elasticity_tensor=tensor, displacement=first.displacement)
    true = work/bent(mesh, tensor, 2)[1]
    assert true < .95 and body.deflection_ratio == pytest.approx(true, abs=.12) and np.isnan(body.largest_poisson_ratio)


def test_an_isotropic_tensor_gives_the_isotropic_estimate():
    from galerkin.anisotropic_material import isotropic_elasticity_tensor
    box = box_mesh(4.0, 1.0, 1.0, 8, 2, 2)
    upper = box.nodes[box.tets].mean(axis=1)[:, 2] > .5
    mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=upper.astype(int), region_names=["a", "b"])
    young, nu = {"a": 1.0, "b": 20.0}, {"a": .3, "b": .45}
    tensor = {r: isotropic_elasticity_tensor(youngs_modulus=young[r], poisson_ratio=nu[r]) for r in young}
    r, _work = bent(mesh, tensor)
    [one] = linear_cell_stiffness(mesh, stress=r.stress, youngs_modulus=young, poisson_ratio=nu)
    [other] = linear_cell_stiffness(mesh, stress=r.stress, elasticity_tensor=tensor)
    assert one.deflection_ratio < .9 and other.deflection_ratio == pytest.approx(one.deflection_ratio, rel=1e-12)
    # two names of one material: the average runs across them
    same = linear_cell_stiffness(mesh, stress=r.stress, elasticity_tensor={"a": tensor["a"], "b": tensor["a"].copy()})[0]
    assert same.deflection_ratio == pytest.approx(linear_cell_stiffness(mesh, stress=r.stress, elasticity_tensor=tensor["a"])[0].deflection_ratio, rel=1e-12)


@pytest.mark.parametrize("given, words", [
    ({}, "give youngs_modulus"), ({"youngs_modulus": 1.0}, "give youngs_modulus"),
    ({"elasticity_tensor": np.eye(6), "poisson_ratio": .3}, "takes the place"), ({"elasticity_tensor": np.eye(3)}, "finite"),
    ({"elasticity_tensor": -np.eye(6)}, "positive definite"), ({"elasticity_tensor": np.eye(6) + np.eye(6, k=1)}, "symmetric"),
    ({"elasticity_tensor": {"other": np.eye(6)}}, "no value for the region")])
def test_wrong_material_laws_are_refused(given, words):
    mesh = box_mesh(1., 1., 1., 1, 1, 1)
    with pytest.raises(ValueError, match=words):
        linear_cell_stiffness(mesh, stress=np.zeros((len(mesh.tets), 3, 3)), **given)


def test_a_tensor_is_for_tetrahedra():
    mesh = rectangle_mesh(1., 1., 1, 1)
    with pytest.raises(ValueError, match="for tetrahedra"):
        linear_cell_stiffness(mesh, stress=np.zeros((2, 3)), elasticity_tensor=np.eye(6), plane="stress")


@pytest.mark.parametrize("cells, nu", [(4, .3), (8, .3), (8, .45)])
def test_a_design_of_one_stiffness_is_judged_as_a_solid(cells, nu):
    mesh = rectangle_mesh(10.0, 1.0, 10*cells, cells)
    held = {(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["left"]) for c in (0, 1)}
    r = solve_elasticity(mesh, youngs_modulus=1.0, poisson_ratio=nu, plane="strain", prescribed_displacement=held, traction={"right": (0.0, -1.0)})
    [body] = linear_cell_stiffness(mesh, stress=r.stress, youngs_modulus=1.0, poisson_ratio=nu, plane="strain")
    found = design_stiffness(mesh, displacement=r.displacement, youngs_modulus=np.full(len(mesh.triangles), .3), poisson_ratio=nu, plane="strain")
    assert found == pytest.approx(body.deflection_ratio, abs=1e-9)


def test_a_design_beside_almost_empty_cells():
    """A bar of 4 cells through in a domain that is empty beside it: the void does not hide the bar's error."""
    mesh = rectangle_mesh(10.0, 2.0, 40, 8)
    solid = mesh.nodes[mesh.triangles].mean(axis=1)[:, 1] < 1
    scale = np.where(solid, 1.0, 1e-9)
    right = np.asarray(mesh.boundary_edges["right"])
    edges = {**mesh.boundary_edges, "end": right[mesh.nodes[right].mean(axis=1)[:, 1] < 1]}
    bar = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, edges, solid.astype(int), ["void", "bar"])
    held = {(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["left"]) for c in (0, 1)}
    r = solve_elasticity(bar, youngs_modulus={"void": 1e-9, "bar": 1.0}, poisson_ratio=.3, plane="stress", prescribed_displacement=held,
                         traction={"end": (0.0, -1.0)})
    alone = rectangle_mesh(10.0, 1.0, 40, 4)
    held = {(int(k), c): 0.0 for k in np.unique(alone.boundary_edges["left"]) for c in (0, 1)}
    s = solve_elasticity(alone, youngs_modulus=1.0, poisson_ratio=.3, plane="stress", prescribed_displacement=held, traction={"right": (0.0, -1.0)})
    beside = design_stiffness(bar, displacement=r.displacement, youngs_modulus=scale, poisson_ratio=.3, plane="stress")
    single = design_stiffness(alone, displacement=s.displacement, youngs_modulus=np.ones(len(alone.triangles)), poisson_ratio=.3, plane="stress")
    assert beside == pytest.approx(single, abs=1e-6) and single < .9


def test_a_uniform_strain_has_no_error_and_shapes_are_checked():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    slope = np.array([[.1, .2, 0], [0, -.1, .3], [.1, 0, .2]])
    given = dict(youngs_modulus=np.linspace(.1, 1, len(mesh.tets)), poisson_ratio=.3)
    assert design_stiffness(mesh, displacement=mesh.nodes @ slope, **given) == pytest.approx(1.0, abs=1e-12)
    assert design_stiffness(mesh, displacement=np.zeros_like(mesh.nodes), **given) == 1.0
    with pytest.raises(ValueError, match="a row per node"):
        design_stiffness(mesh, displacement=np.zeros((3, 3)), **given)
    with pytest.raises(ValueError, match="plane is for triangles"):
        design_stiffness(mesh, displacement=np.zeros_like(mesh.nodes), plane="stress", **given)


def cell(count, wall=.1):
    """A square cell with a wall of ``wall`` of its width along two sides, on ``count`` x ``count`` squares."""
    mesh = rectangle_mesh(1.0, 1.0, count, count)
    middle = mesh.nodes[mesh.triangles].mean(axis=1)
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, (middle < wall).any(axis=1).astype(int), ["filling", "wall"])


HEAT = {"thermal_conductivity": {"filling": 1.0, "wall": 1e-3}}
STIFF = {"youngs_modulus": {"filling": 1.0, "wall": 1e3}, "poisson_ratio": {"filling": .35, "wall": .3}}


@pytest.mark.parametrize("plane", [None, "strain", "stress"])
def test_a_cell_with_thin_walls(plane):
    """One element across a wall against sixteen: what the estimate takes off is the error, within a factor of two."""
    given, solve = (HEAT, homogenize_conductivity) if plane is None else (STIFF, homogenize_elasticity)
    extra = {} if plane is None else {"plane": plane}
    read = lambda r: np.asarray(r.thermal_conductivity if plane is None else r.elasticity_tensor)      # noqa: E731
    coarse = solve(cell(10), **given, **extra)
    left, fine = recovered_cell_tensor(cell(10), coarse, **given), read(solve(cell(160), **given, **extra))
    entry = (0, 0) if plane is None else (2, 2)
    error, seen = read(coarse)[entry] - fine[entry], read(coarse)[entry] - left[entry]
    assert error > (.02 if plane is None else .1)*fine[entry] and .5 < seen/error < 2
    assert left == pytest.approx(left.T, rel=1e-9)
    assert (np.linalg.eigvalsh(read(coarse) - left) > -1e-9*fine[entry]).all()


def test_a_cell_estimate_against_its_definition():
    """The flux averaged at the nodes by hand, within a material and across the sides of the cell; the edge midpoint rule is exact."""
    mesh = cell(5, .2)
    r = homogenize_conductivity(mesh, **HEAT)
    k, area = np.array([1.0, 1e-3])[mesh.regions], np.full(len(mesh.triangles), 1/len(mesh.triangles))
    near = {}
    for t, corners in enumerate(mesh.triangles):
        for n in corners:
            near.setdefault((*np.round(mesh.nodes[n] % 1, 9) % 1, k[t]), []).append(t)
    lost = np.zeros((2, 2))
    for t, corners in enumerate(mesh.triangles):
        jump = np.array([r.heat_flux[:, near[(*np.round(mesh.nodes[n] % 1, 9) % 1, k[t])]].mean(axis=1) - r.heat_flux[:, t] for n in corners])
        middle = (jump + np.roll(jump, 1, axis=0))/2
        lost += area[t]/k[t]*np.einsum("pic,pjc->ij", middle, middle)/3
    assert np.asarray(r.thermal_conductivity) - recovered_cell_tensor(mesh, r, **HEAT) == pytest.approx(lost, rel=1e-9)


def test_layers_have_no_error_and_a_wrong_call_is_refused():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 4)
    upper = mesh.nodes[mesh.tets].mean(axis=1)[:, 2] > .5
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=upper.astype(int), region_names=["low", "high"])
    given = {"youngs_modulus": {"low": 1.0, "high": 50.0}, "poisson_ratio": {"low": .2, "high": .4}}
    r = homogenize_elasticity(mesh, **given)
    assert recovered_cell_tensor(mesh, r, **given) == pytest.approx(np.asarray(r.elasticity_tensor), abs=1e-9)
    heat = homogenize_conductivity(mesh, thermal_conductivity={"low": 1.0, "high": 9.0})
    assert recovered_cell_tensor(mesh, heat, thermal_conductivity={"low": 1.0, "high": 9.0}) == pytest.approx(np.asarray(heat.thermal_conductivity), abs=1e-9)
    with pytest.raises(ValueError, match="youngs_modulus and poisson_ratio for a stiffness"):
        recovered_cell_tensor(mesh, r, thermal_conductivity=1.0)
    with pytest.raises(ValueError, match="solution on this mesh"):
        recovered_cell_tensor(box_mesh(1.0, 1.0, 1.0, 1, 1, 1), r, youngs_modulus=1.0, poisson_ratio=.3)


def octant_cell(count, wall=.25):
    """An eighth of a cell with a corner box of ``wall`` of its width, mirrored to the whole cell."""
    from galerkin.homogenization import mirror_octant_cell
    mesh = box_mesh(1.0, 1.0, 1.0, count, count, count)
    inside = (mesh.nodes[mesh.tets].mean(axis=1) < wall).all(axis=1)
    return mirror_octant_cell(Mesh3D(mesh.nodes, mesh.tets, regions=inside.astype(int), region_names=["filling", "corner"],
                                     tagged_faces=mesh.tagged_faces))


FREE = {"youngs_modulus": {"filling": 1.0, "corner": 100.0}, "poisson_ratio": {"filling": .3, "corner": .2},
        "linear_expansion_coefficient": {"filling": 1e-5, "corner": 1e-6}}


def test_the_expansion_of_a_cell():
    """What the estimate adds is the error against a mesh 1.5 times as fine and what that leaves by its order, within a factor of two."""
    homogenization = pytest.importorskip("galerkin.homogenization")
    if not hasattr(homogenization, "homogenize_elasticity_and_expansion"):
        pytest.skip("this galerkin gives no expansion of a cell")
    solve = homogenization.homogenize_elasticity_and_expansion
    read = lambda pair: np.asarray(pair[1].linear_expansion_coefficient)                                   # noqa: E731
    coarse, mesh = solve(octant_cell(4, .5), **FREE), octant_cell(4, .5)
    left, fine = recovered_cell_expansion(mesh, coarse, **FREE), read(solve(octant_cell(6, .5), **FREE))
    off = (left - read(coarse))[:3]/((fine - read(coarse))[:3]*9/5)
    assert (off > .5).all() and (off < 2).all()
    even = {**FREE, "linear_expansion_coefficient": 1e-5}
    assert recovered_cell_expansion(mesh, solve(mesh, **even), **even)[:3] == pytest.approx(1e-5, rel=1e-9)
    with pytest.raises(ValueError, match="one stress per cell"):
        recovered_cell_expansion(octant_cell(2, .5), coarse, **FREE)


def test_an_even_strain_that_hides_a_bending():
    """A stiff layer stretched evenly on a soft plate that bends: the plate has 1 % of the energy, so only ``uneven_ratio`` shows it."""
    mesh = box_mesh(8.0, 1.0, 1.0, 16, 2, 4)
    x, z = mesh.nodes[mesh.tets].mean(axis=1)[:, [0, 2]].T
    layered = Mesh3D(mesh.nodes, mesh.tets, regions=(z < 0.5).astype(int), region_names=["layer", "plate"])
    stress = np.zeros((mesh.num_tets, 3, 3))
    stress[:, 0, 0] = np.where(z < 0.5, z - 0.25, 10.0)
    one = linear_cell_stiffness(layered, stress=stress, youngs_modulus={"layer": 100.0, "plate": 1.0}, poisson_ratio=0.3)[0]
    assert one.deflection_ratio > 0.98 and one.uneven_ratio < 0.8
    plate = np.flatnonzero(z < 0.5)
    alone = linear_cell_stiffness(Mesh3D(mesh.nodes, mesh.tets[plate]), stress=stress[plate], youngs_modulus=1.0, poisson_ratio=0.3)[0]
    assert one.uneven_ratio == pytest.approx(alone.deflection_ratio, rel=1e-6) and alone.uneven_ratio == pytest.approx(alone.deflection_ratio, rel=1e-6)
    stress[:, 0, 0] = np.where(z < 0.5, 1.0, 10.0)
    even = linear_cell_stiffness(layered, stress=stress, youngs_modulus={"layer": 100.0, "plate": 1.0}, poisson_ratio=0.3)[0]
    assert even.uneven_ratio == 1.0
