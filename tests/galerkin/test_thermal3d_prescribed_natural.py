# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A natural condition on a tag with triangles whose three nodes are all prescribed.

Two fixed faces meeting at an edge make the corner triangles of a third face fully
prescribed. Their flux or Robin load lands only on prescribed rows, so it changes
reactions and rates, never a free temperature.

The analytical check is a slab whose exact field is linear, T = T0 + q z / k: z0 is held at
T0, x0 and y1 are held node by node at the exact field, and z1 carries q (or a convection
that draws q). The z1 corner triangle at the x0/y1 edge is then fully prescribed, P1
reproduces the field, and every reaction has a closed form: -q times the node's share of
the z0 area, zero elsewhere. It runs steady, transient (starting from the exact field) and
with convection.

With fixed faces at one constant temperature (not consistent with any linear field), the
checks are exact discrete identities:

- C1: the set-up solves (it was refused).
- C2: the flux tag's outward rate is -q A of its whole area, corner triangles included.
- C3: the balance closes: the reactions carry that heat out (steady), and every interval
  of the transient balance closes.
- C4: removing the corner triangles from the tag changes no free temperature; only the
  reactions at their nodes move, by each triangle's closed-form share (flux and
  convection).
- C5: a tag whose every triangle is fully prescribed (a flux on a fixed face) is refused.

The box mesh puts a corner triangle where x0 meets y1 (Kuhn's diagonal closes it there,
not at x0 and y0); with all four sides fixed, the top's rim has two, one at each corner whose
diagonal closes the triangle.
"""
import numpy as np
import pytest

from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d

K, RHO_C, T_FIXED, Q, H, T_AMBIENT = 130.0, 1.63e6, 300.0, 1e4, 25.0, 350.0
CASES = {"corner": ("x0", "y1"), "rim": ("x0", "x1", "y0", "y1")}


def setup(case):
    """The box, its prescribed nodes, the corner triangles of z1, and the same box with them
    moved from z1 to a tag of their own (the mesh contract tags each face once)."""
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    prescribed = dirichlet_from_faces(mesh, dict.fromkeys(CASES[case], T_FIXED))
    faces = mesh.tagged_faces["z1"]
    full = np.array([all(int(n) in prescribed for n in face) for face in faces])
    reduced = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    for tag, part in (("z1", faces[~full]), ("z1_corner", faces[full])):
        reduced.tagged_faces[tag] = part
        reduced.boundary[tag] = np.unique(part)
    return mesh, reduced, prescribed, faces[full]


def area(mesh, faces):
    p = mesh.nodes[faces]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


def natural(tag, kind):
    return {"inward_heat_flux": {tag: Q}} if kind == "flux" else {"convection": {tag: (H, T_AMBIENT)}}


def steady(mesh, prescribed, tag, kind):
    return solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=prescribed,
                                **natural(tag, kind))


def transient(mesh, prescribed, tag, kind):
    return solve_transient_heat_3d(mesh, thermal_conductivity=K, volumetric_heat_capacity=RHO_C,
                                   time=[0.0, 1.0, 10.0, 100.0], initial_temperature=np.full(mesh.num_nodes, T_FIXED),
                                   prescribed_temperature=prescribed, **natural(tag, kind))


def corner_share(mesh, corners, kind):
    """The corner triangles' outward rate at each node: -q A/3 (flux), h A/3 (T - T_amb) (convection)."""
    share = np.zeros(mesh.num_nodes)
    per_node = -Q * area(mesh, corners) / 3 if kind == "flux" else H * area(mesh, corners) / 3 * (T_FIXED - T_AMBIENT)
    np.add.at(share, corners, per_node[:, None])
    return share


@pytest.mark.parametrize("case", CASES)
def test_setup_has_fully_prescribed_triangles(case):
    mesh, reduced, _, corners = setup(case)
    assert len(corners) == (1 if case == "corner" else 2)
    assert len(reduced.tagged_faces["z1"]) == len(mesh.tagged_faces["z1"]) - len(corners)
    reduced.check()


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("kind", ["flux", "convection"])
def test_steady_accepts_and_counts_corner_triangles(case, kind):
    mesh, reduced_mesh, prescribed, corners = setup(case)
    result = steady(mesh, prescribed, "z1", kind)                              # C1
    if kind == "flux":                                                          # C2
        assert result.outward_prescribed_heat_rate.sum() == pytest.approx(-Q * 1.0, rel=1e-12)
        assert -result.reaction_heat_rate.sum() == pytest.approx(Q * 1.0, rel=1e-9)   # C3
    rates = (result.generated_heat_rate, result.reaction_heat_rate,
             -result.outward_prescribed_heat_rate, -result.outward_convective_heat_rate)
    assert abs(sum(r.sum() for r in rates)) <= 1e-10 * sum(np.abs(r).sum() for r in rates)   # C3
    assert result.relative_conservation_residual <= 1e-10
    reduced = steady(reduced_mesh, prescribed, "z1", kind)                         # C4
    free = np.setdiff1d(np.arange(mesh.num_nodes), result.prescribed_node_ids)
    np.testing.assert_allclose(result.temperature[free], reduced.temperature[free], rtol=0, atol=1e-12)
    share = corner_share(mesh, corners, kind)
    scale = np.abs(share).max()
    np.testing.assert_allclose(result.reaction_heat_rate - reduced.reaction_heat_rate, share, rtol=0, atol=1e-12 * scale)
    moved = (result.outward_prescribed_heat_rate - reduced.outward_prescribed_heat_rate if kind == "flux"
             else result.outward_convective_heat_rate - reduced.outward_convective_heat_rate)
    np.testing.assert_allclose(moved, share, rtol=0, atol=1e-12 * scale)


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("kind", ["flux", "convection"])
def test_transient_accepts_and_counts_corner_triangles(case, kind):
    mesh, reduced_mesh, prescribed, corners = setup(case)
    result = transient(mesh, prescribed, "z1", kind)                            # C1
    if kind == "flux":                                                          # C2, every interval
        np.testing.assert_allclose(result.outward_prescribed_heat_rate.sum(axis=1), -Q * 1.0, rtol=1e-12)
    rates = (result.generated_heat_rate, result.reaction_heat_rate, -result.outward_prescribed_heat_rate,
             -result.outward_convective_heat_rate, -result.heat_storage_rate)
    imbalance = np.abs(sum(r.sum(axis=1) for r in rates))
    throughput = sum(np.abs(r).sum(axis=1) for r in rates)
    assert np.all(imbalance <= 1e-10 * throughput)                             # C3
    reduced = transient(reduced_mesh, prescribed, "z1", kind)                      # C4
    free = np.setdiff1d(np.arange(mesh.num_nodes), sorted(prescribed))
    np.testing.assert_allclose(result.temperature[:, free], reduced.temperature[:, free], rtol=0, atol=1e-12)
    share = corner_share(mesh, corners, kind)
    np.testing.assert_allclose(result.reaction_heat_rate - reduced.reaction_heat_rate, np.broadcast_to(share, result.reaction_heat_rate.shape),
                               rtol=0, atol=1e-12 * np.abs(share).max())


@pytest.mark.parametrize("solver", ["steady", "transient"])
@pytest.mark.parametrize("kind", ["flux", "convection"])
def test_natural_condition_on_a_fixed_face_is_refused(solver, kind):
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    prescribed = dirichlet_from_faces(mesh, {"z0": T_FIXED})
    label = "inward_heat_flux" if kind == "flux" else "convection"
    words = (f"{label} on 'z0' lies entirely on prescribed-temperature nodes (every face fully prescribed), "
             "so it changes no temperature; it needs a face with at least one node that is not fixed")
    with pytest.raises(ValueError, match="^" + words.replace("(", r"\(").replace(")", r"\)") + "$"):
        (steady if solver == "steady" else transient)(mesh, prescribed, "z0", kind)       # C5


# ---- the analytical slab: T = T0 + q z / k, exact in P1 ----
SLAB_Q = 1e3


def slab():
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    exact = T_FIXED + SLAB_Q * mesh.nodes[:, 2] / K
    nodes = sorted(set().union(*(set(map(int, mesh.boundary[t])) for t in ("z0", "x0", "y1"))))
    prescribed = {n: float(exact[n]) for n in nodes}
    z1 = mesh.tagged_faces["z1"]
    assert sum(all(int(n) in prescribed for n in f) for f in z1) == 1     # the corner triangle
    share = np.zeros(mesh.num_nodes)                                       # each node's z0 area
    z0 = mesh.tagged_faces["z0"]
    np.add.at(share, z0, (area(mesh, z0) / 3)[:, None])
    return mesh, exact, prescribed, -SLAB_Q * share


def slab_natural(kind, exact, mesh):
    if kind == "flux":
        return {"inward_heat_flux": {"z1": SLAB_Q}}
    top = float(exact[np.argmax(mesh.nodes[:, 2])])
    return {"convection": {"z1": (H, top + SLAB_Q / H)}}                   # h (T_amb - T(L)) = q


def check_slab(mesh, exact, reaction, expected, temperature, natural_rate):
    np.testing.assert_allclose(temperature, exact, rtol=0, atol=1e-10 * np.abs(exact).max())
    assert -natural_rate.sum() == pytest.approx(SLAB_Q * 1.0, rel=1e-13)
    on_z0 = expected != 0
    np.testing.assert_allclose(reaction[on_z0], expected[on_z0], rtol=1e-10)
    assert np.abs(reaction[~on_z0]).max() <= 1e-10 * SLAB_Q * 1.0
    assert reaction.sum() == pytest.approx(-SLAB_Q * 1.0, rel=1e-12)


@pytest.mark.parametrize("kind", ["flux", "convection"])
def test_slab_steady_exact(kind):
    mesh, exact, prescribed, expected = slab()
    result = solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=prescribed,
                                  **slab_natural(kind, exact, mesh))
    rate = result.outward_prescribed_heat_rate if kind == "flux" else result.outward_convective_heat_rate
    check_slab(mesh, exact, result.reaction_heat_rate, expected, result.temperature, rate)


@pytest.mark.parametrize("kind", ["flux", "convection"])
def test_slab_transient_stays_exact(kind):
    mesh, exact, prescribed, expected = slab()
    result = solve_transient_heat_3d(mesh, thermal_conductivity=K, volumetric_heat_capacity=RHO_C,
                                     time=[0.0, 1.0, 10.0], initial_temperature=exact,
                                     prescribed_temperature=prescribed, **slab_natural(kind, exact, mesh))
    rates = result.outward_prescribed_heat_rate if kind == "flux" else result.outward_convective_heat_rate
    for i in range(len(result.time) - 1):
        check_slab(mesh, exact, result.reaction_heat_rate[i], expected, result.temperature[i + 1], rates[i])
        assert np.abs(result.heat_storage_rate[i]).sum() <= 1e-10 * SLAB_Q * 1.0


@pytest.mark.parametrize("solver", ["steady", "transient"])
def test_a_face_whose_nodes_are_all_fixed_is_refused_though_it_is_not_fixed(solver):
    """One element across between two fixed faces: x0 is not fixed, but every node of it lies on z0 or
    z1, so a flux there changes no temperature. The refusal names what it needs, not a fixed face."""
    mesh = box_mesh(1.0, 1.0, 0.1, 3, 3, 1)
    prescribed = dirichlet_from_faces(mesh, {"z0": T_FIXED, "z1": T_FIXED})
    words = ("inward_heat_flux on 'x0' lies entirely on prescribed-temperature nodes (every face fully "
             "prescribed), so it changes no temperature; it needs a face with at least one node that is not fixed")
    with pytest.raises(ValueError, match="^" + words.replace("(", r"\(").replace(")", r"\)") + "$"):
        (steady if solver == "steady" else transient)(mesh, prescribed, "x0", "flux")


def test_convection_on_a_corner_triangle_takes_its_consistent_share():
    """A corner triangle whose three prescribed temperatures differ: its convective load at node i is
    h (sum_j M_ij T_j - T_amb A/3) with the consistent M = A/12 (1 + delta_ij), which a lumped share,
    h A/3 (T_i - T_amb), does not equal. Only the reactions at its nodes move, by that share."""
    case = "corner"
    mesh, reduced_mesh, uniform, corners = setup(case)
    field = lambda n: 300.0 + 10.0 * mesh.nodes[n, 0] + 20.0 * mesh.nodes[n, 1] + 5.0 * mesh.nodes[n, 2]  # noqa: E731
    prescribed = {n: float(field(n)) for n in uniform}
    assert len({prescribed[int(n)] for n in corners[0]}) == 3, "the corner triangle's temperatures differ"
    full = steady(mesh, prescribed, "z1", "convection")
    reduced = steady(reduced_mesh, prescribed, "z1", "convection")
    free = np.setdiff1d(np.arange(mesh.num_nodes), full.prescribed_node_ids)
    np.testing.assert_allclose(full.temperature[free], reduced.temperature[free], rtol=0, atol=1e-12)
    expected = np.zeros(mesh.num_nodes)
    for tri, a in zip(corners, area(mesh, corners)):
        t = np.array([prescribed[int(n)] for n in tri])
        np.add.at(expected, tri, H * (a / 12 * (np.ones((3, 3)) + np.eye(3)) @ t - T_AMBIENT * a / 3))
    lumped = np.zeros(mesh.num_nodes)
    for tri, a in zip(corners, area(mesh, corners)):
        np.add.at(lumped, tri, H * a / 3 * (np.array([prescribed[int(n)] for n in tri]) - T_AMBIENT))
    scale = np.abs(expected).max()
    assert np.abs(lumped - expected).max() > 1e-6 * scale, "the case tells consistent from lumped"
    for moved in (full.reaction_heat_rate - reduced.reaction_heat_rate,
                  full.outward_convective_heat_rate - reduced.outward_convective_heat_rate):
        np.testing.assert_allclose(moved, expected, rtol=0, atol=1e-12 * scale)


@pytest.mark.parametrize("solver", ["steady", "transient"])
def test_a_face_with_one_free_node_per_triangle_is_accepted(solver):
    """The accepting side of the rule: a tag is accepted as soon as one of its triangles has a node that
    is not fixed. On the one-element box with only z0 fixed, every triangle of x0 touches z0 (1 or 2
    prescribed nodes each, none with 0 or 3), so a flux there is accepted and heats the free nodes."""
    mesh = box_mesh(1.0, 1.0, 0.1, 3, 3, 1)
    prescribed = dirichlet_from_faces(mesh, {"z0": T_FIXED})
    counts = sorted(sum(int(n) in prescribed for n in face) for face in mesh.tagged_faces["x0"])
    assert counts == [1, 1, 1, 2, 2, 2], counts
    result = (steady if solver == "steady" else transient)(mesh, prescribed, "x0", "flux")
    hottest = result.temperature.max() if solver == "steady" else result.temperature[-1].max()
    assert hottest > T_FIXED + 1.0


@pytest.mark.parametrize("where", ["first", "last"])
def test_a_tag_is_accepted_wherever_its_fully_prescribed_triangle_sits(where):
    """The corner triangle (all three nodes fixed) first or last in the tag's face list: the tag is
    accepted, and the solve is the same as in box_mesh's own order."""
    mesh, _, prescribed, corners = setup("corner")
    faces = mesh.tagged_faces["z1"]
    dead = np.array([all(int(n) in prescribed for n in f) for f in faces])
    reordered = np.concatenate([faces[dead], faces[~dead]] if where == "first" else [faces[~dead], faces[dead]])
    reference = steady(mesh, prescribed, "z1", "flux")
    mesh.tagged_faces["z1"] = reordered
    moved = steady(mesh, prescribed, "z1", "flux")
    np.testing.assert_allclose(moved.temperature, reference.temperature, rtol=0, atol=1e-12)
