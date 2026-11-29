# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) 3D steady heat with prescribed temperatures and sources (slice 2, private entry).

``galerkin._thermal3d_p2.solve_steady_heat`` solves -div(k grad T) = Q on the 10-node space of a
straight-sided ``Mesh3D``. A prescribed temperature fixes exactly the dofs its key names: a face tag
(every vertex and mid-edge node of the tag's faces, one value) or a node of the quadratic space.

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

The prescribed-temperature rule (coordinator decision 2026-11-29, after the independent review
showed that the first rule, "the mid-edge dof of an edge of an exterior triangle with three
prescribed vertices is fixed", fixes dofs on faces nobody prescribed; gates fixed before the code):

- D1, one layer of tetrahedra between two prescribed faces (``box_mesh(1, 0.8, 0.6, n, n, 1)``,
  n = 3 and 6; z0 300 K, z1 340 K, k 2.5, Q 4e3), in the tag form and in the node form: every dof
  within 1e-10 of the spread of the exact field; the heat rate through z0, -1093.333... W, within
  1e-10 relative; the fixed set is the union of the two tags' quadratic nodes (no dof of the four
  side faces beyond the rims).
- D2, convection on x0 and the field T = 290 + (12 + 30 y)(1 + 60 x) prescribed node by node on
  x1, y0 and y1 (linear on each of those faces, so in the space; the flux through x0 is matched by
  its convection): every dof within 1e-10 of the spread, n = 3 and 6.
- D3, the P1 form: a vertex-only dict that names both ends of an exterior edge is refused with the
  remedy; one vertex, and two vertices with no common edge, fix exactly themselves.
- D4, a dof named twice: different values refused, naming both sources; equal values accepted.
- D5, keys and values: a node id out of range (which used to alias another edge), an interior
  mid-edge node, a bool, 0.9, a text value, an unknown tag and a node set without faces are refused.
- D7, mutation: with the vertex-union rule put back, D1 fails (recorded in the commit).
- D8: in D1 the tag form and the node form give bit-identical result arrays.
"""
import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, box_mesh
from galerkin import _thermal3d_p2 as p2
from galerkin.kernels import source_load_3d
from galerkin.mesh3d import MeshCheckError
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
                                    prescribed_temperature={"z0": TA, "z1": TB})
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
                                    prescribed_temperature={"z0": TA, "z1": TB})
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
                                    prescribed_temperature={"z0": TA, "z1": TB})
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
                                    prescribed_temperature={"z0": TA, "z1": TB})
    points = solution.space.nodes
    want = exact(points[:, 2])
    assert np.abs(solution.full_temperature - want).max() <= 1e-10 * want.max()
    on_interface = np.abs(points[:, 2] - zi) < 1e-12
    assert on_interface.sum() > 20
    assert np.abs(solution.full_temperature[on_interface] - exact(np.array(zi))).max() <= 1e-10 * want.max()
    # all of the upper layer's flow leaves through z1: the heat rate across the interface
    assert abs(tag_rate(solution, mesh, "z1") - into_z1) <= 1e-10 * abs(into_z1)
    assert solution.relative_conservation_residual <= 1e-10


# ----------------------------------------------------------------------------- D1-D8


def quadratic_ids(mesh, values):
    """{node of the quadratic space: K} for {tag: K}: the node form of the same data."""
    space = QuadraticMesh3D(mesh)
    return {int(dof): value for tag, value in values.items() for dof in np.unique(space.tagged_faces[tag])}


ARRAYS = ("full_temperature", "temperature", "heat_flux", "full_generated_heat_rate", "full_reaction_heat_rate",
          "full_residual_heat_rate", "reaction_heat_rate", "residual_heat_rate", "prescribed_dofs")


@pytest.mark.parametrize("n", [3, 6])
def test_d1_one_layer_between_two_prescribed_faces(n):
    mesh = box_mesh(*LENGTHS, n, n, 1)
    kwargs = dict(thermal_conductivity=K1, heat_source_density=Q1_SOURCE)
    by_tag = p2.solve_steady_heat(mesh, prescribed_temperature={"z0": TA, "z1": TB}, **kwargs)
    by_node = p2.solve_steady_heat(mesh, prescribed_temperature=quadratic_ids(mesh, {"z0": TA, "z1": TB}), **kwargs)
    space = by_tag.space
    exact = exact_slab(space.nodes[:, 2])
    into_z0 = -AREA * (K1 * (TB - TA) / L + Q1_SOURCE * L / 2)
    assert abs(into_z0 + 1093.3333333333333) < 1e-9
    named = np.union1d(np.unique(space.tagged_faces["z0"]), np.unique(space.tagged_faces["z1"]))
    for solution in (by_tag, by_node):
        assert np.abs(solution.full_temperature - exact).max() <= 1e-10 * (exact.max() - exact.min())
        assert abs(tag_rate(solution, mesh, "z0") - into_z0) <= 1e-10 * abs(into_z0)
        assert np.array_equal(solution.prescribed_dofs, named)
    # no dof of the four side faces is fixed beyond the rims of z0 and z1
    sides = np.unique(np.concatenate([np.unique(space.tagged_faces[tag]) for tag in ("x0", "x1", "y0", "y1")]))
    z = space.nodes[np.intersect1d(sides, by_tag.prescribed_dofs), 2]
    assert len(z) and np.all((z == 0.0) | (z == L))
    for name in ARRAYS:                                              # D8: the two forms cannot drift
        assert np.array_equal(getattr(by_tag, name), getattr(by_node, name)), name
    # the P1 solve of the same problem, for the rate
    linear = solve_steady_heat_3d(mesh, prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}), **kwargs)
    assert abs(linear.reaction_heat_rate[mesh.boundary["z0"]].sum() - into_z0) <= 1e-10 * abs(into_z0)


@pytest.mark.parametrize("n", [3, 6])
def test_d2_two_adjacent_prescribed_faces_and_convection(n):
    def field(points):
        return 290.0 + (12.0 + 30.0 * points[:, 1]) * (1.0 + 60.0 * points[:, 0])
    mesh = box_mesh(*LENGTHS, n, n, n)
    space = QuadraticMesh3D(mesh)
    dofs = np.unique(np.concatenate([np.unique(space.tagged_faces[tag]) for tag in ("x1", "y0", "y1")]))
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, convection={"x0": (150.0, 290.0)},
                                    prescribed_temperature=dict(zip(dofs.tolist(), field(space.nodes[dofs]).tolist())))
    # on x0 the field leaves K1 dT/dx = 60 K1 (12 + 30 y) = 150 (T - 290): the convection's own flux
    assert K1 * 60.0 == 150.0
    exact = field(space.nodes)
    assert np.abs(solution.full_temperature - exact).max() <= 1e-10 * (exact.max() - exact.min())
    assert np.array_equal(solution.prescribed_dofs, dofs)


def test_d3_the_p1_form_of_a_face_or_a_line_is_refused_with_the_remedy():
    mesh = box_mesh(*LENGTHS, 3, 3, 1)
    words = ("and no mid-edge node; with element_order=2 give the face tag ({'z0': 300.0}) or the mid-edge nodes "
             "as well, numbered as galerkin.QuadraticMesh3D(mesh).nodes")
    with pytest.raises(ValueError) as err:
        p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}))
    assert str(err.value).startswith("prescribed_temperature names both ends of ") and str(err.value).endswith(words)
    assert solve_steady_heat_3d(mesh, thermal_conductivity=K1,
                                prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB})).temperature.shape
    mesh = slab()
    line = [int(i) for i in np.flatnonzero((mesh.nodes[:, 0] == 0) & (mesh.nodes[:, 2] == 0))]
    with pytest.raises(ValueError) as err:
        p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature={i: 300.0 for i in line})
    assert str(err.value) == (f"prescribed_temperature names both ends of {len(line) - 1} exterior edges "
                              f"(e.g. ({line[0]}, {line[1]})) " + words)
    face = [int(i) for i in mesh.tagged_faces["z0"][0]]
    with pytest.raises(ValueError, match="names both ends of 3 exterior edges"):
        p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=dict.fromkeys(face, 300.0))
    # the line and the triangle written for this space: their mid-edge nodes named too
    space = QuadraticMesh3D(mesh)
    between = [space.linear_mesh.num_nodes + k for k, (a, b) in enumerate(space.edges.tolist())
               if a in line and b in line]
    values = {**{i: 300.0 + 10.0 * k for k, i in enumerate(line)}, **{d: 400.0 + d for d in between}}
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                    prescribed_temperature=values)
    assert sorted(solution.prescribed_dofs.tolist()) == sorted(values)
    assert all(solution.full_temperature[dof] == value for dof, value in values.items())
    lifted = [int(i) for i in space.lift_faces([face])[0]]
    values = dict(zip(lifted, (300.0, 310.0, 330.0, 307.5, 320.0, 315.0)))
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                    prescribed_temperature=values)
    assert sorted(solution.prescribed_dofs.tolist()) == sorted(lifted)
    assert all(solution.full_temperature[dof] == value for dof, value in values.items())
    # vertices that share no exterior edge are taken as written
    apart = [int(mesh.boundary["z0"][0]), int(mesh.boundary["z1"][-1])]
    assert not np.isin(space.edges, apart).all(axis=1).any()
    for chosen in (apart[:1], apart):
        solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                        prescribed_temperature=dict.fromkeys(chosen, 300.0))
        assert solution.prescribed_dofs.tolist() == sorted(chosen)


def test_d4_a_dof_named_twice():
    mesh = slab()
    with pytest.raises(ValueError) as err:
        p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature={"z0": 300.0, "x0": 310.0})
    rim = np.intersect1d(*(np.unique(QuadraticMesh3D(mesh).tagged_faces[tag]) for tag in ("z0", "x0")))
    assert str(err.value) == (f"prescribed_temperature gives node {rim[0]} two temperatures: 300.0 K from tag 'z0' "
                              "and 310.0 K from tag 'x0'")
    node = int(mesh.boundary["z0"][0])
    with pytest.raises(ValueError, match=f"gives node {node} two temperatures: 300.0 K from tag 'z0' and 301.0 K "
                                         "from its own entry"):
        p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature={"z0": 300.0, node: 301.0})
    # the same value twice is one entry (with a source: a body at one temperature and no heat
    # anywhere is refused by the heat-balance backstop of both solvers, a known limit of theirs)
    space = QuadraticMesh3D(mesh)
    same = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                prescribed_temperature={"z0": 300.0, "x0": 300.0, node: 300.0})
    assert np.array_equal(same.prescribed_dofs, np.union1d(*(np.unique(space.tagged_faces[t]) for t in ("z0", "x0"))))


def test_d5_keys_and_values_are_validated():
    mesh = box_mesh(*LENGTHS, 2, 2, 2)
    space = QuadraticMesh3D(mesh)
    assert (mesh.num_nodes, space.num_nodes) == (27, 125)

    def refused(prescribed):
        with pytest.raises(ValueError) as err:
            p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=prescribed)
        return str(err.value)
    assert refused({"z0": 300.0, 125: 777.0}) == "Dirichlet node 125 must lie on the exterior mesh boundary"
    assert refused({"z0": 300.0, -1: 777.0}) == "Dirichlet node -1 must lie on the exterior mesh boundary"
    exterior = np.unique(space.lift_faces(mesh.boundary_faces()))
    inside = int(np.setdiff1d(np.arange(27, 125), exterior)[0])       # a mid-edge node inside the body
    assert refused({"z0": 300.0, inside: 777.0}) == f"Dirichlet node {inside} must lie on the exterior mesh boundary"
    assert refused({"z0": 300.0, True: 777.0}) == "Dirichlet node indices must be integers"
    assert refused({"z0": 300.0, 0.9: 777.0}) == "Dirichlet node indices must be integers"
    assert refused({"z0": 300.0, (20, 51): 777.0}) == "Dirichlet node indices must be integers"
    for text in ({"z0": 300.0, 30: "305"}, {"z0": "300"}):           # a text value: the public refusal for text
        with pytest.raises(TypeError, match="prescribed_temperature: SI numbers only"):
            p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=text)
    assert refused({"z0": float("nan")}) == "Dirichlet temperature must be a finite real scalar"
    assert refused({"top": 300.0}) == (
        "prescribed_temperature names 'top', which is not a tag with faces on this mesh (tags with faces: "
        "['x0', 'x1', 'y0', 'y1', 'z0', 'z1']); name its node ids instead, numbered as "
        "galerkin.QuadraticMesh3D(mesh).nodes")
    # a node set without faces is not promoted to the edges between its nodes
    line = np.flatnonzero((mesh.nodes[:, 0] == 0) & (mesh.nodes[:, 2] == 0))
    sets = Mesh3D(mesh.nodes, mesh.tets, {"line": line}, regions=mesh.regions, region_names=mesh.region_names)
    with pytest.raises(ValueError, match="names 'line', which is not a tag with faces on this mesh"):
        p2.solve_steady_heat(sets, thermal_conductivity=K1, prescribed_temperature={"line": 300.0})


# ----------------------------------------------------------------------------- Q7


def same_refusal(**kwargs):
    """The same refusal from both solvers; ``tags`` {tag: K} is given to the linear one as its nodes."""
    mesh = kwargs.pop("mesh")
    tags = kwargs.pop("tags", None)
    with pytest.raises(ValueError) as linear:
        solve_steady_heat_3d(mesh, **kwargs,
                             **({} if tags is None else {"prescribed_temperature": fixed_on(mesh, tags)}))
    with pytest.raises(ValueError) as quadratic:
        p2.solve_steady_heat(mesh, **kwargs, **({} if tags is None else {"prescribed_temperature": tags}))
    assert str(quadratic.value) == str(linear.value)
    return str(linear.value)


def test_q7_bad_inputs_are_refused_in_the_p1_words():
    mesh = slab()
    fixed = {"z0": TA}
    assert "needs a Dirichlet node or positive convection" in same_refusal(
        mesh=mesh, thermal_conductivity=1.0, prescribed_temperature={})
    same_refusal(mesh=mesh, thermal_conductivity=float("nan"), tags=fixed)
    same_refusal(mesh=mesh, thermal_conductivity=-1.0, tags=fixed)
    same_refusal(mesh=mesh, thermal_conductivity={"nowhere": 1.0}, tags=fixed)
    same_refusal(mesh=mesh, thermal_conductivity=1.0, tags=fixed,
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
                             prescribed_temperature={"z0": TA, "z1": TB})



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
    kwargs = dict(thermal_conductivity=K1, heat_source_density=Q1_SOURCE)
    exact = exact_slab(mesh.nodes[:, 2])
    linear = solve_steady_heat_3d(mesh, prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}), **kwargs)
    assert np.abs(linear.temperature - exact).max() <= 1e-10 * exact.max()
    if mesh.tagged_faces:
        named = {"z0": TA, "z1": TB}
    else:                                                # node sets only: the nodes of the two planes, by id
        z = QuadraticMesh3D(mesh).nodes[:, 2]
        named = {**dict.fromkeys(np.flatnonzero(z == 0.0).tolist(), TA),
                 **dict.fromkeys(np.flatnonzero(z == L).tolist(), TB)}
    solution = p2.solve_steady_heat(mesh, prescribed_temperature=named, **kwargs)
    full = exact_slab(solution.space.nodes[:, 2])
    assert np.abs(solution.full_temperature - full).max() <= 1e-10 * full.max()
    assert np.array_equal(solution.space.nodes[:mesh.num_nodes], mesh.nodes)
    z = mesh.nodes[mesh.tets][:, :, 2].mean(axis=1)
    exact_flux = -K1 * ((TB - TA) / L + Q1_SOURCE / (2 * K1) * (L - 2 * z))
    assert np.abs(solution.heat_flux[:, 2] - exact_flux).max() <= 1e-9 * np.abs(exact_flux).max()
    assert np.abs(solution.heat_flux[:, :2]).max() <= 1e-9 * np.abs(exact_flux).max()


# ----------------------------------------------------------------------------- D6: the mesh's own check

CHECK_FIRST = ("element_order=2 needs a mesh that passes Mesh3D.check() (every exterior face tagged once and wound "
               "outward, as from_mesher and box_mesh give); element_order=1 does not: ")


def _two_tags_only(base):
    mesh = Mesh3D(base.nodes, base.tets, {t: base.boundary[t] for t in ("z0", "z1")})
    mesh.tagged_faces = {t: base.tagged_faces[t] for t in ("z0", "z1")}
    return mesh, "exterior faces carry no tag"


def _a_sub_patch_tag(base):
    mesh = Mesh3D(base.nodes, base.tets, dict(base.boundary, patch=np.unique(base.tagged_faces["z1"][:2])))
    mesh.tagged_faces = dict(base.tagged_faces, patch=base.tagged_faces["z1"][:2])
    return mesh, "tagged more than once"


def _an_extra_node_set(base):
    mesh = Mesh3D(base.nodes, base.tets, dict(base.boundary, probe=base.boundary["x0"][:3]))
    mesh.tagged_faces = dict(base.tagged_faces)
    return mesh, "boundary (node sets) and tagged_faces have different tags: ['probe']"


def _an_inward_wound_tag(base):
    mesh = Mesh3D(base.nodes, base.tets, dict(base.boundary))
    mesh.tagged_faces = dict(base.tagged_faces, x1=base.tagged_faces["x1"][:, ::-1])
    return mesh, "wound inward"


@pytest.mark.parametrize("make", [_two_tags_only, _a_sub_patch_tag, _an_extra_node_set, _an_inward_wound_tag])
def test_d6_a_mesh_that_fails_its_own_check_is_refused_first_and_by_name(make):
    """The linear solver takes these meshes; the quadratic space needs one that passes the mesh's own
    check. The refusal comes before any other input is read and says what to do."""
    mesh, problem = make(box_mesh(*LENGTHS, 3, 3, 3))
    kwargs = dict(thermal_conductivity=K1, heat_source_density=Q1_SOURCE)
    linear = solve_steady_heat_3d(mesh, prescribed_temperature=fixed_on(mesh, {"z0": TA, "z1": TB}), **kwargs)
    exact = exact_slab(mesh.nodes[:, 2])
    assert np.abs(linear.temperature - exact).max() <= 1e-10 * exact.max()
    for bad in ({}, {"thermal_conductivity": float("nan")}, {"prescribed_temperature": {"nowhere": 1.0}}):
        with pytest.raises(MeshCheckError) as err:
            p2.solve_steady_heat(mesh, **{**kwargs, "prescribed_temperature": {"z0": TA, "z1": TB}, **bad})
        first, *lines = str(err.value).split("\n")
        assert first == CHECK_FIRST.rstrip() and lines and all(line.startswith("- ") for line in lines)
        assert any(problem in line for line in lines), lines
        assert err.value.problems == [line[2:] for line in lines]


def test_d6_other_refusals_of_the_space_keep_their_words():
    mesh = box_mesh(*LENGTHS, 2, 2, 2)
    mesh.nodes[0, 0] = float("nan")
    with pytest.raises(ValueError, match="quadratic mesh coordinates must be finite") as err:
        p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature={"z0": TA})
    assert not isinstance(err.value, MeshCheckError)
