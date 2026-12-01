# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) 3D steady heat: the checks and details no other test noticed when broken.

The independent review of the quadratic heat series changed the code one place at a time and
listed the changes that every test let through. Each has a test here that fails under it (the
commit records the run of each mutation):

- M-balance: the heat-balance check removed, or its tolerance 1e-2.
- M-residual: the free-residual check on the vertex dofs only.
- M-flux: ``heat_flux`` with x and y swapped, with its lateral components zeroed, or with the
  conductivity of tetrahedron 0 for all.
- M-reference: one reference temperature for every connected component.
- M-text, M-range, M-nonfinite, M-singular, M-type: the text refusal, the "exceeds floating-point
  range" and "nonfinite" checks removed, and the words of the singular-system and mesh-type refusals.
- M-lump: an (N,) rate array that is not the lumped full array.
- M-robin: a lumped convection matrix (noticed by D2 of the solve tests, where the temperature
  varies along the convecting face; pinned here on the matrix itself as well).
"""
import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, box_mesh
from galerkin import _thermal3d_p2 as p2
from galerkin.thermal3d import solve_steady_heat_3d

from test_thermal3d_p2_solve import K1, LENGTHS, Q1_SOURCE, TA, TB, slab

H, AMBIENT = 150.0, 290.0


def perturbed(monkeypatch, pick, size):
    """The solver returns the right solution plus ``size`` (relative to its largest value) at one
    free dof chosen by ``pick(free dofs, number of vertices)``."""
    real = p2._solve_dirichlet

    def wrong(stiffness, rhs, fixed):
        out = real(stiffness, rhs, fixed)
        free = np.setdiff1d(np.arange(len(out)), np.concatenate([np.asarray(k) for k in fixed]))
        out[pick(free)] += size * np.abs(out).max()
        return out
    monkeypatch.setattr(p2, "_solve_dirichlet", wrong)


def solve(mesh=None, **kwargs):
    kwargs.setdefault("thermal_conductivity", K1)
    kwargs.setdefault("heat_source_density", Q1_SOURCE)
    kwargs.setdefault("prescribed_temperature", {"z0": TA, "z1": TB})
    return p2.solve_steady_heat(slab() if mesh is None else mesh, **kwargs)


# ----------------------------------------------------------------------------- M-residual, M-balance


@pytest.mark.parametrize("kind", ["a vertex", "a mid-edge node"])
def test_a_residual_at_one_free_dof_of_either_kind_fails_the_residual_check(kind, monkeypatch):
    """The system is solved for a load that is wrong at exactly one free dof, so the residual of the
    true system is nonzero in that one row and nowhere else: a check that reads only the vertex rows
    does not see the mid-edge one."""
    vertices = slab().num_nodes
    real = p2._solve_dirichlet

    def wrong(stiffness, rhs, fixed):
        free = np.setdiff1d(np.arange(len(rhs)), np.concatenate([np.asarray(k) for k in fixed]))
        row = free[free < vertices][0] if kind == "a vertex" else free[free >= vertices][-1]
        load = rhs.copy()
        load[row] += 1e-6 * np.abs(rhs).max()
        return real(stiffness, load, fixed)
    monkeypatch.setattr(p2, "_solve_dirichlet", wrong)
    with pytest.raises(ValueError, match="heat solve failed the normalized free residual tolerance"):
        solve()


def test_the_heat_balance_check_stands_behind_the_residual_check(monkeypatch):
    """With the residual check out of the way, a solution wrong next to a prescribed face is
    stopped by the heat balance (its error is the sum of the free residuals, which is not zero
    there); the error is far below 1e-2, so a loose tolerance would let it through."""
    mesh = slab()
    space = QuadraticMesh3D(mesh)
    fixed = np.unique(np.concatenate([np.unique(space.tagged_faces[t]) for t in ("z0", "z1")]))
    beside = np.unique(space.tets[np.isin(space.tets, fixed).any(axis=1)])
    target = int(np.setdiff1d(beside, fixed)[0])
    perturbed(monkeypatch, lambda free: target, 1e-6)
    monkeypatch.setattr(p2, "_RESIDUAL_TOLERANCE", np.inf)
    with pytest.raises(ValueError, match="heat solve failed the normalized heat balance tolerance"):
        solve(mesh)
    monkeypatch.setattr(p2, "_BALANCE_TOLERANCE", 1e-2)              # the loose tolerance: accepted
    assert 1e-10 < solve(mesh).relative_conservation_residual < 1e-2


# ----------------------------------------------------------------------------- M-flux


def interpolant_gradient(space, values, tet, point, step):
    """Central differences of the quadratic interpolant of one tetrahedron at a point (exact for a
    quadratic up to rounding), from the basis values alone."""
    corners = space.nodes[space.tets[tet, :4]]
    to_bary = np.linalg.inv(np.vstack([corners.T, np.ones(4)]))
    out = np.zeros(3)
    for d in range(3):
        shifted = [np.append(point + sign * step * np.eye(3)[d], 1.0) for sign in (1, -1)]
        bary = np.array([to_bary @ x for x in shifted])
        up, down = p2.basis(bary) @ values[space.tets[tet]]
        out[d] = (up - down) / (2 * step)
    return out


def test_the_heat_flux_is_minus_k_times_the_gradient_of_the_solution_in_each_tetrahedron():
    """Two materials and a field with a gradient along every axis (convection on x0, a flux on y1,
    prescribed z faces): the flux at each centroid against central differences of the
    interpolant times that tetrahedron's own conductivity."""
    mesh = slab(3, distort="xy", interface=2)
    k = {"lower": 2.5, "upper": 0.4}
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=k, heat_source_density={"lower": 4e3, "upper": 0.0},
                                    prescribed_temperature={"z0": TA, "z1": TB}, convection={"x0": (H, AMBIENT)},
                                    inward_heat_flux={"y1": 900.0})
    space = solution.space
    conductivity = np.array([k[mesh.region_names[r]] for r in mesh.regions])
    centroids = space.nodes[space.tets[:, :4]].mean(axis=1)
    want = np.array([-conductivity[t] * interpolant_gradient(space, solution.full_temperature, t, centroids[t], 1e-3)
                     for t in range(mesh.num_tets)])
    scale = np.abs(want).max()
    assert np.abs(solution.heat_flux - want).max() <= 1e-8 * scale
    # the field does vary along every axis and across the materials: no component or region is idle
    assert all(np.abs(want[:, d]).max() > 1e-2 * scale for d in range(3))
    assert len(set(np.round(conductivity, 6))) == 2 and np.abs(want[:, 0] - want[:, 1]).max() > 1e-2 * scale


# ----------------------------------------------------------------------------- M-reference


def two_bodies():
    """Two unit-height boxes that do not touch, tags suffixed a and b; a mesh that passes its own check."""
    one = box_mesh(*LENGTHS, 2, 2, 2)
    shift = np.array([LENGTHS[0] + 1.0, 0.0, 0.0])
    n = one.num_nodes
    boundary = {**{t + "a": v for t, v in one.boundary.items()}, **{t + "b": v + n for t, v in one.boundary.items()}}
    mesh = Mesh3D(np.vstack([one.nodes, one.nodes + shift]), np.vstack([one.tets, one.tets + n]), boundary)
    mesh.tagged_faces = {**{t + "a": f for t, f in one.tagged_faces.items()},
                         **{t + "b": f + n for t, f in one.tagged_faces.items()}}
    mesh.check()
    return mesh, n


def test_each_connected_component_has_its_own_reference_temperature():
    """Body a convects to 290 K and body b to 900 K, each with a flux that lifts it a few 1e-7 K above
    its ambient. Solved for the rise above each body's own reference, the flux of each (the gradient
    of that rise) keeps its digits; with one reference for both, b would be solved 610 K away from
    it and its flux would be rounded there. The absolute temperatures hold the rise only to their
    own rounding (about 1e-13 K at 900 K), so they are checked to that."""
    mesh, n = two_bodies()
    flux, k, h = 8e-7, 2.5, 150.0
    ambient = {"a": 290.0, "b": 900.0}
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature={},
                                    inward_heat_flux={"z1a": flux, "z1b": flux},
                                    convection={"z0a": (h, ambient["a"]), "z0b": (h, ambient["b"])})
    points = solution.space.nodes
    body_b = points[:, 0] > LENGTHS[0] + 0.5
    for name, mine in (("a", ~body_b), ("b", body_b)):
        rise = solution.full_temperature[mine] - ambient[name]
        exact = flux / h + flux * points[mine, 2] / k
        assert np.abs(rise - exact).max() <= 4 * np.spacing(ambient[name]), name
    in_b = points[solution.space.tets[:, 0], 0] > LENGTHS[0] + 0.5
    for mine in (~in_b, in_b):
        assert mine.any() and np.abs(solution.heat_flux[mine] - np.array([0.0, 0.0, -flux])).max() <= 1e-9 * flux


# ----------------------------------------------------------------------------- M-text ... M-type


def test_text_is_refused_as_text_for_every_input():
    for name, value in (("thermal_conductivity", "2.5 W/(m K)"), ("heat_source_density", "4 kW/m^3"),
                        ("inward_heat_flux", {"x0": "1 W/m^2"}), ("convection", {"x0": ("150 W/(m^2 K)", "290 K")}),
                        ("prescribed_temperature", {"z0": "300 K"})):
        with pytest.raises(TypeError, match=f"{name}: SI numbers only"):
            solve(**{name: value})


@pytest.mark.filterwarnings("ignore:overflow encountered:RuntimeWarning")
def test_an_overflowing_system_is_refused_by_name():
    large = box_mesh(100.0, 80.0, 60.0, 2, 2, 2)                    # element stiffness of the order of its size
    with pytest.raises(ValueError) as err:
        solve(large, thermal_conductivity=1.7e308, heat_source_density=0.0)
    assert str(err.value) == "assembled heat system exceeds floating-point range"


def test_a_nonfinite_solution_is_refused_by_name(monkeypatch):
    real = p2._solve_dirichlet

    def poisoned(stiffness, rhs, fixed):
        out = real(stiffness, rhs, fixed)
        out[-1] = np.nan
        return out
    monkeypatch.setattr(p2, "_solve_dirichlet", poisoned)
    with pytest.raises(ValueError) as err:
        solve()
    assert str(err.value) == "nonfinite heat solution or residual"


def test_a_singular_system_is_refused_in_these_words(monkeypatch):
    def singular(stiffness, rhs, fixed):
        raise RuntimeError("Factor is exactly singular")
    monkeypatch.setattr(p2, "_solve_dirichlet", singular)
    with pytest.raises(ValueError) as err:
        solve()
    assert str(err.value) == "singular or ill-conditioned constrained heat system"


def test_the_mesh_type_refusal_names_this_entry():
    with pytest.raises(TypeError) as err:
        p2.solve_steady_heat(object(), thermal_conductivity=1.0, prescribed_temperature={"z0": TA})
    assert str(err.value) == "solve_steady_heat takes a galerkin.Mesh3D (use from_mesher)"


# ----------------------------------------------------------------------------- M-lump, M-robin


def test_every_nodal_rate_is_its_full_array_lumped():
    """Each (N,) rate is the full array with every mid-edge value split half to each end, here by
    a loop over the edges; the solve has reactions, convection, a flux and a residual on edge dofs."""
    mesh = slab(distort="xyz")
    solution = p2.solve_steady_heat(mesh, thermal_conductivity=K1, heat_source_density=Q1_SOURCE,
                                    prescribed_temperature={"z1": TB}, convection={"z0": (H, AMBIENT)},
                                    inward_heat_flux={"x1": 700.0})
    space, n = solution.space, mesh.num_nodes
    for name in ("generated_heat_rate", "reaction_heat_rate", "residual_heat_rate", "outward_prescribed_heat_rate",
                 "outward_convective_heat_rate"):
        full = getattr(solution, "full_" + name)
        want = full[:n].copy()
        for dof, (a, b) in enumerate(space.edges.tolist(), start=n):
            want[a] += 0.5 * full[dof]
            want[b] += 0.5 * full[dof]
        assert np.abs(full[n:]).max() > 0, name                       # the edge dofs do carry some of it
        assert np.allclose(getattr(solution, name), want, rtol=1e-13, atol=1e-13 * np.abs(full).max()), name


def test_the_convection_matrix_is_the_consistent_one():
    """h times the exact mass matrix of the 6-node faces: for two different quadratics p and q on the
    face, p^T R q is h times the integral of p q, which a lumped (diagonal) matrix does not give."""
    mesh = slab()
    space = QuadraticMesh3D(mesh)
    faces = mesh.tagged_faces["z0"]
    points = mesh.nodes[faces]
    area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
    labels = np.zeros(space.num_nodes, dtype=int)
    robin, _outward, _ambient = p2.boundary_system(space, [("convection", faces, area, (H, AMBIENT))], labels,
                                                   np.array([AMBIENT]))
    x, y = space.nodes[:, 0], space.nodes[:, 1]
    p, q = 1 + x + x * y, 2 - y + x * x                          # on z = 0, over [0, 1] x [0, 0.8]
    a, b = LENGTHS[0], LENGTHS[1]
    # integral of (1 + x + x y)(2 - y + x^2) over the rectangle, term by term
    exact = (2 * a * b - a * b ** 2 / 2 + a ** 3 * b / 3
             + a ** 2 * b - a ** 2 * b ** 2 / 4 + a ** 4 * b / 4
             + a ** 2 * b ** 2 / 2 - a ** 2 * b ** 3 / 6 + a ** 4 * b ** 2 / 8)
    assert abs(p @ (robin @ q) - H * exact) <= 1e-12 * H * exact
    on_face = len(np.unique(space.lift_faces(faces)))
    assert robin.nnz > on_face and abs(robin - robin.T).max() <= 1e-14 * abs(robin).max()   # not diagonal


def test_the_reference_temperature_rule_is_the_linear_solvers():
    """The quadratic module holds a copy of the linear solver's rule (it cannot import it); the two
    give the same references and anchors on seeded inputs of every kind the rule reads."""
    from galerkin import thermal3d
    rng = np.random.default_rng(0)
    for _ in range(200):
        count = int(rng.integers(1, 6))
        labels = rng.integers(0, count, 40)
        nodes = rng.choice(40, int(rng.integers(0, 5)), replace=False)
        prescribed = {int(n): float(rng.uniform(250, 400)) for n in nodes}
        samples = []
        for _ in range(int(rng.integers(0, 4))):
            faces = rng.integers(0, 40, (3, 3))
            if rng.random() < 0.5:
                samples.append(("inward_heat_flux", faces, None, 7.0))
            else:
                pair = (float(rng.choice([0.0, 5.0])), float(rng.uniform(250, 400)))
                samples.append(("convection", faces, None, pair))
        mine = p2._reference_temperatures(count, labels, prescribed, samples)
        theirs = thermal3d._reference_temperatures(count, labels, prescribed, samples)
        assert all(np.array_equal(a, b) for a, b in zip(mine, theirs))



# ----------------------------------------------------------------------------- Dirichlet-only rises


@pytest.mark.parametrize("tags", [{"z0": 300.0}, {"z0": 300.0, "z1": 300.0}, {"z0": 300.0, "x0": 300.0}],
                         ids=["one face", "two opposite faces", "two adjacent faces"])
def test_a_body_at_one_temperature_is_solved_by_both_orders(tags):
    """No source and one prescribed temperature: the body is at that temperature and no heat flows.
    Both solvers solve for the rise above a reference, so K T at 300 K is never formed and its
    rounding cannot fail the heat balance (the linear solver's rule on main; the quadratic solve
    shifted only with flux or convection faces and refused these)."""
    mesh = slab()
    linear = solve_steady_heat_3d(mesh, thermal_conductivity=K1, prescribed_temperature={
        int(v): value for tag, value in tags.items() for v in mesh.boundary[tag]})
    quadratic = p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=tags)
    assert np.all(linear.temperature == 300.0) and np.all(quadratic.full_temperature == 300.0)
    assert np.all(quadratic.heat_flux == 0.0) and quadratic.relative_conservation_residual == 0.0


@pytest.mark.parametrize("rise", [1e-4, 1e-7])
def test_a_small_dirichlet_rise_keeps_its_digits(rise):
    """z0 at 290 K and z1 a little above it, no source: the heat rate through z0 is
    -k A rise / L, to 1e-9 relative for both orders."""
    mesh = slab()
    tags = {"z0": 290.0, "z1": 290.0 + rise}
    actual = tags["z1"] - tags["z0"]                               # the rise the doubles hold
    want = -K1 * LENGTHS[0] * LENGTHS[1] * actual / LENGTHS[2]
    linear = solve_steady_heat_3d(mesh, thermal_conductivity=K1, prescribed_temperature={
        int(v): value for tag, value in tags.items() for v in mesh.boundary[tag]})
    quadratic = p2.solve_steady_heat(mesh, thermal_conductivity=K1, prescribed_temperature=tags)
    space = quadratic.space
    assert abs(linear.reaction_heat_rate[mesh.boundary["z0"]].sum() - want) <= 1e-9 * abs(want)
    assert abs(quadratic.full_reaction_heat_rate[np.unique(space.tagged_faces["z0"])].sum() - want) <= 1e-9 * abs(want)
    assert np.abs(quadratic.heat_flux[:, 2] + K1 * actual / LENGTHS[2]).max() <= 1e-9 * K1 * actual / LENGTHS[2]
