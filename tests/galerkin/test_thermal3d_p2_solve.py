# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) 3D steady heat with prescribed temperatures and sources (slice 2, private entry).

``galerkin._thermal3d_p2.solve_steady_heat`` solves -div(k grad T) = Q on the 10-node space of a
straight-sided ``Mesh3D``. Prescribed data is nodal, ``{node: T}`` on exterior nodes as for P1, and
is taken as linear along an edge: the mid-edge dof of an edge of an exterior triangle whose three
vertices are all prescribed is fixed at the mean of its endpoints. (The P1 API prescribes exterior
nodes only, so there is no interface tag to cover.) Two prescribed nodes that span no such triangle
(a single node, a line of nodes) leave the mid-edge dof between them free.

Pre-registered (coordinator decisions 2026-11-29, before the implementation):

- Q1, exact reproduction: a slab with a uniform source and T fixed on z0 and z1; the exact T is
  quadratic in z. Every dof within 1e-10 relative (of the largest temperature) of exact, and the
  heat rates on z0 and z1 within 1e-10 relative, on a Kuhn mesh and on one with distorted interior
  nodes. (The design named a meshloom box; tests/galerkin does not depend on the mesher, so the
  unstructured mesh is the distorted one.)
- Q3, two materials: a two-layer slab, k1 != k2, a source in the lower layer; the exact T is
  piecewise quadratic. Every dof 1e-10, the interface temperature 1e-10, and the heat rate across
  the interface (the reaction on z1, all of the upper layer's flow) 1e-10.
- Q7, backstops: no prescribed node, a non-finite conductivity and a node off the boundary are
  refused in the P1 solver's words; a wrong solution fails the free-residual check.
- Q8, lumping: for a uniform source the lumped generated heat rate equals P1's nodal load within
  1e-12 relative and sums to Q V.
- Q12, tags and rates (prescribed tags): the reactions summed over a tag's vertices AND its faces'
  edge dofs give that boundary's heat rate; the two tags sum to minus the generated heat within
  1e-10. The mutation that drops the edge dofs from the sum is shown to miss by far more.
- L, a prescribed line: the vertex values hold exactly and the mid-edge dofs between them are
  solved (free); a prescribed triangle fixes its three mid-edge dofs at the endpoint means.
"""
import numpy as np
import pytest

from galerkin import Mesh3D, box_mesh
from galerkin import _thermal3d_p2 as p2
from galerkin.kernels import source_load_3d
from galerkin.thermal3d import solve_steady_heat_3d

LENGTHS = (1.0, 0.8, 0.6)
L = LENGTHS[2]
AREA = LENGTHS[0] * LENGTHS[1]
TA, TB = 300.0, 340.0


def slab(n=3, *, distort=None, interface=None, seed=0):
    """A Kuhn box mesh; ``distort`` moves interior nodes ("xyz", or "xy" to keep z planes); with
    ``interface`` (a grid z level index) the tetrahedra below it are region "lower", the others "upper"."""
    base = box_mesh(*LENGTHS, n, n, n)
    nodes = base.nodes.copy()
    if distort:
        rng = np.random.default_rng(seed)
        inside = np.all((nodes > 1e-12) & (nodes < np.array(LENGTHS) - 1e-12), axis=1)
        move = 0.2 * (rng.random((inside.sum(), 3)) - 0.5) * np.array(LENGTHS) / n
        if distort == "xy":
            move[:, 2] = 0.0
        nodes[inside] += move
    regions, names = base.regions, base.region_names
    if interface is not None:
        z = nodes[base.tets][:, :, 2].mean(axis=1)
        regions, names = (z > interface * L / n).astype(int), ["lower", "upper"]
    mesh = Mesh3D(nodes, base.tets, base.boundary, regions=regions, region_names=names)
    mesh.tagged_faces = base.tagged_faces
    return mesh


def fixed_on(mesh, values):
    return {int(node): value for tag, value in values.items() for node in mesh.boundary[tag]}


def tag_rate(solution, mesh, tag, *, with_edges=True):
    """The heat rate into the domain through a prescribed tag: its reactions summed over the tag's dofs."""
    lifted = solution.space.lift_faces(mesh.tagged_faces[tag])
    dofs = np.unique(lifted if with_edges else lifted[:, :3])
    return float(solution.full_reaction_heat_rate[dofs].sum())


# ----------------------------------------------------------------------------- Q1, Q8, Q12


K1, Q1_SOURCE = 2.5, 4.0e3


def exact_slab(z):
    return TA + (TB - TA) * z / L + Q1_SOURCE / (2 * K1) * z * (L - z)


@pytest.mark.parametrize("distort", [None, "xyz"])
def test_q1_a_slab_with_a_uniform_source_is_reproduced_exactly(distort):
    mesh = slab(distort=distort)
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                    prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}))
    points = solution.space.nodes
    exact = exact_slab(points[:, 2])
    assert solution.full_temperature.shape == (solution.space.num_nodes,)
    assert np.abs(solution.full_temperature - exact).max() <= 1e-10 * exact.max()
    assert np.array_equal(solution.temperature, solution.full_temperature[:mesh.num_nodes])
    # the heat rate into the domain through each face: -k dT/dn A
    into_z0 = -AREA * (K1 * (TB - TA) / L + Q1_SOURCE * L / 2)
    into_z1 = AREA * (K1 * (TB - TA) / L - Q1_SOURCE * L / 2)
    assert abs(tag_rate(solution, mesh, "z0") - into_z0) <= 1e-10 * abs(into_z0)
    assert abs(tag_rate(solution, mesh, "z1") - into_z1) <= 1e-10 * abs(into_z0)
    assert solution.relative_conservation_residual <= 1e-10
    assert solution.unknowns == solution.space.num_nodes - len(solution.prescribed_dofs)
    # the flux at the centroids is the exact one there
    z = mesh.nodes[mesh.tets][:, :, 2].mean(axis=1)
    exact_flux = -K1 * ((TB - TA) / L + Q1_SOURCE / (2 * K1) * (L - 2 * z))
    assert solution.heat_flux.shape == (mesh.num_tets, 3)
    assert np.abs(solution.heat_flux[:, 2] - exact_flux).max() <= 1e-9 * np.abs(exact_flux).max()
    assert np.abs(solution.heat_flux[:, :2]).max() <= 1e-9 * np.abs(exact_flux).max()


def test_q8_the_lumped_generated_heat_is_the_p1_load():
    mesh = slab(distort="xyz")
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                    prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}))
    p1_load = source_load_3d(mesh, np.full(mesh.num_tets, Q1_SOURCE))
    assert solution.generated_heat_rate.shape == (mesh.num_nodes,)
    assert np.abs(solution.generated_heat_rate - p1_load).max() <= 1e-12 * np.abs(p1_load).max()
    total = Q1_SOURCE * np.prod(LENGTHS)
    assert abs(solution.generated_heat_rate.sum() - total) <= 1e-12 * total
    assert abs(solution.full_generated_heat_rate.sum() - total) <= 1e-12 * total
    # lumping keeps every sum: the reactions too
    assert abs(solution.reaction_heat_rate.sum() - solution.full_reaction_heat_rate.sum()) <= 1e-12 * total


def test_q12_a_tags_rate_takes_its_vertices_and_its_edge_dofs():
    mesh = slab(distort="xyz")
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                    prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}))
    generated = Q1_SOURCE * np.prod(LENGTHS)
    both = tag_rate(solution, mesh, "z0") + tag_rate(solution, mesh, "z1")
    assert abs(both + generated) <= 1e-10 * generated
    # the mutation: the edge dofs dropped from the sum
    vertices_only = tag_rate(solution, mesh, "z0", with_edges=False) + tag_rate(solution, mesh, "z1",
                                                                              with_edges=False)
    assert abs(vertices_only + generated) > 1e-2 * generated
    # the lumped (N,) array gives the same rates from the tag's nodes alone
    lumped = sum(solution.reaction_heat_rate[mesh.boundary[tag]].sum() for tag in ("z0", "z1"))
    assert abs(lumped + generated) <= 1e-10 * generated


# ----------------------------------------------------------------------------- Q3


K_LOW, K_UP, Q_LOW = 1.5, 40.0, 6.0e3


def two_layer(n, level):
    """The exact piecewise-quadratic solution: T fixed on z0 and z1, a source in the lower layer."""
    zi = level * L / n
    # T1 = TA + a1 z - Q z^2 / (2 k1); T2 = TB + a2 (z - L); continuity of T and of k T' at zi
    lhs = np.array([[zi, -(zi - L)], [K_LOW, -K_UP]])
    rhs = np.array([TB - TA + Q_LOW * zi ** 2 / (2 * K_LOW), Q_LOW * zi])
    a1, a2 = np.linalg.solve(lhs, rhs)

    def temperature(z):
        return np.where(z <= zi, TA + a1 * z - Q_LOW * z ** 2 / (2 * K_LOW), TB + a2 * (z - L))
    return zi, temperature, K_UP * a2 * AREA                 # the heat rate into the domain through z1


def test_q3_two_materials_with_a_source_in_one():
    n, level = 3, 2
    mesh = slab(n, distort="xy", interface=level)
    zi, exact, into_z1 = two_layer(n, level)
    solution = p2.solve_steady_heat(mesh, thermal_conductivity={"lower": K_LOW, "upper": K_UP},
                                    heat_source_density={"lower": Q_LOW, "upper": 0.0},
                                    prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}))
    points = solution.space.nodes
    want = exact(points[:, 2])
    assert np.abs(solution.full_temperature - want).max() <= 1e-10 * want.max()
    on_interface = np.abs(points[:, 2] - zi) < 1e-12
    assert on_interface.sum() > 20
    assert np.abs(solution.full_temperature[on_interface] - exact(np.array(zi))).max() <= 1e-10 * want.max()
    # all of the upper layer's flow leaves through z1: the heat rate across the interface
    assert abs(tag_rate(solution, mesh, "z1") - into_z1) <= 1e-10 * abs(into_z1)
    assert solution.relative_conservation_residual <= 1e-10


# ----------------------------------------------------------------------------- L


def test_a_prescribed_line_leaves_the_mid_edge_dofs_between_its_nodes_free():
    mesh = slab()
    line = [int(i) for i in np.flatnonzero((mesh.nodes[:, 0] == 0) & (mesh.nodes[:, 2] == 0))]
    values = {node: 300.0 + 10.0 * k for k, node in enumerate(line)}
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                    prescribed_temperature=values)
    for node, value in values.items():
        assert solution.full_temperature[node] == value
    assert sorted(solution.prescribed_dofs.tolist()) == sorted(line)        # no edge dof is fixed
    space = solution.space
    between = [space.linear_mesh.num_nodes + k for k, (a, b) in enumerate(space.edges.tolist()) if a in values and b in values]
    assert len(between) == len(line) - 1
    scale = np.abs(solution.full_generated_heat_rate).max()
    assert np.abs(solution.full_residual_heat_rate[between]).max() <= 1e-9 * scale      # solved, not prescribed
    means = [0.5 * (values[a] + values[b]) for a, b in space.edges.tolist() if a in values and b in values]
    assert np.abs(solution.full_temperature[between] - means).max() > 1e-3            # and not the endpoint mean


def test_a_prescribed_triangle_fixes_its_mid_edge_dofs_at_the_endpoint_means():
    mesh = slab()
    face = [int(i) for i in mesh.tagged_faces["z0"][0]]
    values = dict(zip(face, (300.0, 310.0, 330.0)))
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=values)
    lifted = solution.space.lift_faces([face])[0]
    assert sorted(solution.prescribed_dofs.tolist()) == sorted(lifted.tolist())
    for dof, (i, j) in zip(lifted[3:], ((0, 1), (1, 2), (2, 0))):
        assert solution.full_temperature[dof] == 0.5 * (values[face[i]] + values[face[j]])


# ----------------------------------------------------------------------------- Q7


def same_refusal(**kwargs):
    mesh = kwargs.pop("mesh")
    with pytest.raises(ValueError) as linear:
        solve_steady_heat_3d(mesh, **kwargs)
    with pytest.raises(ValueError) as quadratic:
        p2.solve_steady_heat(mesh, **kwargs)
    assert str(quadratic.value) == str(linear.value)
    return str(linear.value)


def test_q7_bad_inputs_are_refused_in_the_p1_words():
    mesh = slab()
    fixed = fixed_on(mesh, {"z0": TA})
    assert "needs a Dirichlet node or positive convection" in same_refusal(
        mesh=mesh, thermal_conductivity=1.0, prescribed_temperature={})
    same_refusal(mesh=mesh, thermal_conductivity=float("nan"), prescribed_temperature=fixed)
    same_refusal(mesh=mesh, thermal_conductivity=-1.0, prescribed_temperature=fixed)
    same_refusal(mesh=mesh, thermal_conductivity={"nowhere": 1.0}, prescribed_temperature=fixed)
    same_refusal(mesh=mesh, thermal_conductivity=1.0, prescribed_temperature=fixed,
                 heat_source_density=np.ones(3))
    interior = int(np.flatnonzero(np.all((mesh.nodes > 1e-9) & (mesh.nodes < np.array(LENGTHS) - 1e-9), axis=1))[0])
    assert "must lie on the exterior mesh boundary" in same_refusal(
        mesh=mesh, thermal_conductivity=1.0, prescribed_temperature={interior: 300.0})
    same_refusal(mesh=mesh, thermal_conductivity=1.0, prescribed_temperature={0: float("inf")})
    same_refusal(mesh=mesh, thermal_conductivity=1.0, prescribed_temperature=[0, 1])
    with pytest.raises(TypeError, match="takes a galerkin.Mesh3D"):
        p2.solve_steady_heat(object(), thermal_conductivity=1.0, prescribed_temperature=fixed)


def test_q7_a_wrong_solution_fails_the_free_residual_check(monkeypatch):
    mesh = slab()
    real = p2._solve_dirichlet

    def wrong(stiffness, rhs, fixed):
        out = real(stiffness, rhs, fixed)
        free = np.setdiff1d(np.arange(len(out)), np.concatenate([np.asarray(k) for k in fixed]))
        out[free[0]] += 1e-6 * np.abs(out).max()
        return out
    monkeypatch.setattr(p2, "_solve_dirichlet", wrong)
    with pytest.raises(ValueError, match="heat solve failed the normalized free residual tolerance"):
        p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                             prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}))



def test_a_private_edge_value_replaces_the_endpoint_mean():
    """``prescribed_edge_temperature`` (private; the order test uses it for data that is not linear
    along an edge): the given edge of a fully prescribed exterior face takes its own value."""
    mesh = slab()
    face = [int(i) for i in mesh.tagged_faces["z0"][0]]
    values = dict(zip(face, (300.0, 310.0, 330.0)))
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=values,
                                    prescribed_edge_temperature={(face[1], face[0]): 307.5})
    lifted = solution.space.lift_faces([face])[0]
    assert solution.full_temperature[lifted[3]] == 307.5                         # the edge (v0 v1), either order
    assert solution.full_temperature[lifted[4]] == 320.0                         # the others keep the mean
    with pytest.raises(ValueError, match="not an edge of a fully prescribed exterior face"):
        other = [int(i) for i in mesh.tagged_faces["z1"][0]]
        p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=values,
                             prescribed_edge_temperature={(other[0], other[1]): 1.0})


# ----------------------------------------------------------------------------- orientation at solve time


def _mirrored(mesh):
    mesh.nodes[:, 1] = LENGTHS[1] - mesh.nodes[:, 1]              # every tetrahedron negative


def _three_relisted(mesh):
    inside = np.flatnonzero(~np.isin(mesh.tets, np.unique(mesh.boundary_faces())).any(axis=1))
    rows = inside[:3] if len(inside) >= 3 else np.arange(3)
    mesh.tets[rows] = mesh.tets[rows][:, [0, 1, 3, 2]]


def _every_other_relisted(mesh):
    mesh.tagged_faces = {}                                        # node sets only: no winding to keep
    mesh.tets[::2] = mesh.tets[::2][:, [0, 1, 3, 2]]


@pytest.mark.parametrize("edit", [_mirrored, _three_relisted, _every_other_relisted])
def test_o1_a_mesh_edited_after_construction_is_solved_as_it_stands(edit):
    """A Mesh3D is positively oriented when it is built, and node or tetrahedron edits in place are
    routine afterwards (a mirrored coordinate, a re-listed tetrahedron). The element matrices and
    the dof table must come from one mesh: the P1 solve is exact on these, and so is this one."""
    mesh = box_mesh(*LENGTHS, 3, 3, 3)
    edit(mesh)
    kwargs = dict(thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                  prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}))
    exact = exact_slab(mesh.nodes[:, 2])
    linear = solve_steady_heat_3d(mesh, **kwargs)
    assert np.abs(linear.temperature - exact).max() <= 1e-10 * exact.max()
    solution = p2.solve_steady_heat(mesh, **kwargs)
    full = exact_slab(solution.space.nodes[:, 2])
    assert np.abs(solution.full_temperature - full).max() <= 1e-10 * full.max()
    assert np.array_equal(solution.space.nodes[:mesh.num_nodes], mesh.nodes)
    z = mesh.nodes[mesh.tets][:, :, 2].mean(axis=1)
    exact_flux = -K1 * ((TB - TA) / L + Q1_SOURCE / (2 * K1) * (L - 2 * z))
    assert np.abs(solution.heat_flux[:, 2] - exact_flux).max() <= 1e-9 * np.abs(exact_flux).max()
    assert np.abs(solution.heat_flux[:, :2]).max() <= 1e-9 * np.abs(exact_flux).max()
