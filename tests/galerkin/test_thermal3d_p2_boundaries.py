# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) 3D steady heat with inward flux and convection faces (private entry).

The natural data is the P1 solver's: ``inward_heat_flux`` {exterior face tag: W/m^2} and
``convection`` {exterior face tag: (h W/(m^2 K), ambient K)}, constant on a tag, validated by the
same function (``_thermal3d.natural_faces``), so a tag the P1 solver refuses is refused in the same
words. On a 6-node face the flux load is A / 3 at each edge dof and 0 at the vertices, and the
convection matrix is the exact P2 triangle mass matrix.

Pre-registered (2026-11-29, before the implementation):

- F1, face integrals: for quadratic polynomials p and q on a distorted mesh's z1 face, p^T M q
  equals the exact integral of p q over the face and the flux load dotted with p the exact integral
  of p, within 1e-12 relative.
- Q2, flux and convection: a slab with inward flux on z1, convection on z0 and a uniform source; the
  exact T is quadratic in z. Every dof within 1e-10 relative; the outward prescribed and convective
  totals within 1e-10; the balance <= 1e-10. Also with no prescribed temperature at all (anchored
  by the convection), and with the temperature a few microkelvin above the ambient (the reference
  shift the P1 solver uses).
- Q12, tags and rates (natural tags): the convective rate summed over a tag's vertices and its
  faces' edge dofs is that boundary's heat rate; the mutation that drops the edge dofs misses.
- N, refusals: an unknown tag, a duplicate face, a negative coefficient, a malformed pair and a
  tag on prescribed faces are refused in the P1 solver's words.
- P, a fully prescribed face of a live tag (the assembly rule: such a face enters the heat-rate
  ledger and the reactions, never a free equation; the validator of natural tags refuses a tag
  that holds one, so the rule is reached here through a permissive face list): with the
  same permissive face list given to both, adding the corner triangle changes no free temperature,
  the convective total changes by exactly h times the integral of (T - ambient) over it, and the
  balance holds.
"""
import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin.mesh3d import MeshCheckError
from galerkin import _thermal3d_p2 as p2
from galerkin.thermal3d import solve_steady_heat_3d

from test_thermal3d_p2_solve import AREA, K1, L, LENGTHS, Q1_SOURCE, fixed_on, slab
from test_thermal3d_p2_space import P, Q, box_integral, poly, product

H, AMBIENT, FLUX = 150.0, 290.0, 800.0


def exact(z, h=H, ambient=AMBIENT, flux=FLUX, source=Q1_SOURCE, k=K1):
    """k T'(L) = flux (heat enters through z1); h (T(0) - ambient) = flux + source L (it all leaves by z0)."""
    c1 = (flux + source * L) / k
    return ambient + (flux + source * L) / h + c1 * z - source * z ** 2 / (2 * k)


def tag_sum(solution, mesh, tag, values, *, with_edges=True):
    lifted = solution.space.lift_faces(mesh.tagged_faces[tag])
    return float(values[np.unique(lifted if with_edges else lifted[:, :3])].sum())


# ----------------------------------------------------------------------------- F1


def test_f1_face_mass_and_load_are_exact_for_quadratics():
    mesh = slab(distort="xyz")
    space = QuadraticMesh3D(mesh)
    faces = mesh.tagged_faces["z1"]
    lifted = space.lift_faces(faces)
    points = mesh.nodes[faces]
    area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
    mass = np.zeros((space.num_nodes, space.num_nodes))
    load = np.zeros(space.num_nodes)
    local = area[:, None, None] * p2.FACE_MASS
    for row, m, a in zip(lifted, local, area):
        mass[np.ix_(row, row)] += m
        load[row] += a * p2.FACE_LOAD
    dofs = space.nodes

    def on_top(coefficients):                    # the restriction to z = L, as a polynomial in x, y
        out = {}
        for (a, b, c), value in coefficients.items():
            out[(a, b, 0)] = out.get((a, b, 0), 0.0) + value * L ** c
        return out

    def face_integral(coefficients):
        return box_integral(coefficients) / LENGTHS[2]            # powers of z are 0: divide the z length out
    p, q = poly(P)(dofs), poly(Q)(dofs)
    want = face_integral(product(on_top(P), on_top(Q)))
    assert abs(p @ mass @ q - want) <= 1e-12 * abs(want)
    for coefficients, values in ((P, p), (Q, q)):
        want = face_integral(on_top(coefficients))
        assert abs(load @ values - want) <= 1e-12 * abs(want)
    assert abs(p2.FACE_MASS.sum() - 1.0) <= 1e-14 and abs(p2.FACE_LOAD.sum() - 1.0) <= 1e-14


# ----------------------------------------------------------------------------- Q2, Q12


def solve(mesh, **kwargs):
    kwargs.setdefault("thermal_conductivity", K1)
    kwargs.setdefault("heat_source_density", Q1_SOURCE)
    kwargs.setdefault("prescribed_temperature", {})
    return p2.solve_steady_heat(mesh, **kwargs)


@pytest.mark.parametrize("distort", [None, "xyz"])
def test_q2_flux_and_convection_reproduce_the_quadratic_slab(distort):
    mesh = slab(distort=distort)
    solution = solve(mesh, inward_heat_flux={"z1": FLUX}, convection={"z0": (H, AMBIENT)})
    points = solution.space.nodes
    want = exact(points[:, 2])
    assert np.abs(solution.full_temperature - want).max() <= 1e-10 * want.max()
    assert len(solution.prescribed_dofs) == 0 and solution.unknowns == solution.space.num_nodes
    leaving = (FLUX + Q1_SOURCE * L) * AREA
    assert abs(solution.full_outward_convective_heat_rate.sum() - leaving) <= 1e-10 * leaving
    assert abs(solution.full_outward_prescribed_heat_rate.sum() + FLUX * AREA) <= 1e-10 * leaving
    assert solution.relative_conservation_residual <= 1e-10
    for name in ("outward_convective_heat_rate", "outward_prescribed_heat_rate"):
        lumped, full = getattr(solution, name), getattr(solution, "full_" + name)
        assert lumped.shape == (mesh.num_nodes,) and abs(lumped.sum() - full.sum()) <= 1e-12 * leaving


def test_q2_with_a_prescribed_face_and_convection_on_another():
    mesh = slab(distort="xyz")
    top = float(exact(np.array(L)))
    solution = solve(mesh, prescribed_temperature={"z1": top}, convection={"z0": (H, AMBIENT)})
    want = exact(solution.space.nodes[:, 2])
    assert np.abs(solution.full_temperature - want).max() <= 1e-10 * want.max()
    assert abs(solution.full_reaction_heat_rate.sum() - FLUX * AREA) <= 1e-10 * (FLUX + Q1_SOURCE * L) * AREA
    assert solution.relative_conservation_residual <= 1e-10


def test_q2_a_rise_of_microkelvins_above_the_ambient_keeps_its_digits():
    """The reference shift: without it the convective rate h A (T - ambient) would lose its digits."""
    mesh = slab(distort="xyz")
    flux, source = 1e-6, 2e-6
    solution = solve(mesh, heat_source_density=source, inward_heat_flux={"z1": flux},
                     convection={"z0": (H, AMBIENT)})
    points = solution.space.nodes
    want = exact(points[:, 2], flux=flux, source=source)
    rise = want - AMBIENT
    assert rise.max() < 1e-5
    # the stored temperature is a double near 290 K: it holds the rise to the spacing of doubles there
    assert np.abs((solution.full_temperature - AMBIENT) - rise).max() <= 2 * np.spacing(AMBIENT)
    leaving = (flux + source * L) * AREA
    assert abs(solution.full_outward_convective_heat_rate.sum() - leaving) <= 1e-10 * leaving


def test_q12_a_natural_tags_rate_takes_its_vertices_and_its_edge_dofs():
    mesh = slab(distort="xyz")
    solution = solve(mesh, inward_heat_flux={"z1": FLUX}, convection={"z0": (H, AMBIENT)})
    leaving = (FLUX + Q1_SOURCE * L) * AREA
    convective = solution.full_outward_convective_heat_rate
    assert abs(tag_sum(solution, mesh, "z0", convective) - leaving) <= 1e-10 * leaving
    assert abs(tag_sum(solution, mesh, "z1", solution.full_outward_prescribed_heat_rate) + FLUX * AREA) \
        <= 1e-10 * leaving
    generated = Q1_SOURCE * np.prod(LENGTHS)
    assert abs(tag_sum(solution, mesh, "z0", convective)
               + tag_sum(solution, mesh, "z1", solution.full_outward_prescribed_heat_rate) - generated) \
        <= 1e-10 * generated
    # the mutations: the edge dofs dropped
    assert abs(tag_sum(solution, mesh, "z0", convective, with_edges=False) - leaving) > 1e-2 * leaving
    assert abs(tag_sum(solution, mesh, "z1", solution.full_outward_prescribed_heat_rate, with_edges=False)) \
        <= 1e-12 * leaving                       # the flux load is all on the edge dofs
    # the lumped arrays give the same rates from the tags' nodes
    assert abs(solution.outward_convective_heat_rate[mesh.boundary["z0"]].sum() - leaving) <= 1e-10 * leaving


# ----------------------------------------------------------------------------- N


def same_refusal(mesh, **kwargs):
    """The same refusal from both solvers; z1 is prescribed unless stated, by its nodes for the linear
    solver and by its tag for the quadratic one."""
    kwargs.setdefault("thermal_conductivity", K1)
    tags = {} if "prescribed_temperature" in kwargs else {"z1": 300.0}
    kwargs.setdefault("prescribed_temperature", {})
    with pytest.raises(ValueError) as linear:
        solve_steady_heat_3d(mesh, **{**kwargs, "prescribed_temperature": fixed_on(mesh, tags)})
    with pytest.raises(ValueError) as quadratic:
        p2.solve_steady_heat(mesh, **{**kwargs, "prescribed_temperature": tags})
    assert str(quadratic.value) == str(linear.value)
    return str(linear.value)


def test_n_natural_data_is_refused_in_the_p1_words():
    mesh = slab()
    assert "needs a nonempty exterior face tag" in same_refusal(mesh, inward_heat_flux={"nowhere": 1.0})
    assert "coefficient must be >= 0" in same_refusal(mesh, convection={"z0": (-1.0, 300.0)})
    assert "must be a (h, ambient_temperature) pair" in same_refusal(mesh, convection={"z0": 5.0})
    same_refusal(mesh, inward_heat_flux={"z0": float("nan")})
    same_refusal(mesh, inward_heat_flux=[1.0])
    same_refusal(mesh, convection={"z1": (H, AMBIENT)})                 # a tag on the prescribed face
    same_refusal(mesh, prescribed_temperature={}, convection={"z0": (0.0, AMBIENT)})     # h = 0 anchors nothing
    doubled = slab()
    doubled.tagged_faces = dict(doubled.tagged_faces, twice=np.vstack([doubled.tagged_faces["z0"][:1]] * 2))
    # a face listed twice: the linear solver refuses the tag; the quadratic one needs a mesh that
    # passes the mesh's own check and is stopped there, before any tag is read
    with pytest.raises(ValueError, match="includes a duplicate face"):
        solve_steady_heat_3d(doubled, thermal_conductivity=K1, inward_heat_flux={"twice": 1.0},
                             prescribed_temperature=fixed_on(doubled, {"z1": 300.0}))
    with pytest.raises(MeshCheckError, match="1 exterior faces are tagged more than once"):
        p2.solve_steady_heat(doubled, thermal_conductivity=K1, inward_heat_flux={"twice": 1.0},
                             prescribed_temperature={"z1": 300.0})


# ----------------------------------------------------------------------------- P


def test_p_a_fully_prescribed_face_of_a_live_tag_enters_the_ledger_only(monkeypatch):
    """Dirichlet on z0 and on the six nodes of one triangle of x0, convection on x0: that triangle of
    the live tag is fully prescribed. The face list is made permissive here: in this tree the
    validator of natural tags refuses such a tag for both orders (the linear one when the face's
    three vertices are prescribed, this entry when its six nodes are), so only the assembly rule
    is under test."""
    mesh = slab()
    space = QuadraticMesh3D(mesh)
    faces = mesh.tagged_faces["x0"]
    fixed = {"z0": 320.0}
    highest = faces[[np.argmax(mesh.nodes[faces][:, :, 2].min(axis=1))]]
    fixed.update(dict.fromkeys(space.lift_faces(highest)[0].tolist(), 320.0))
    named = set(np.unique(space.tagged_faces["z0"]).tolist()) | {k for k in fixed if k != "z0"}
    corner = np.array([all(int(v) in named for v in face) for face in space.lift_faces(faces)])
    assert 0 < corner.sum() < len(faces)

    def listed(keep):
        def natural_samples(quad, exterior, fixed_dofs, inward_heat_flux, convection):
            chosen = faces[keep]
            points = quad.linear_mesh.nodes[chosen]
            area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
            return [("convection", chosen, area, (H, AMBIENT))]
        return natural_samples

    def run(keep):
        monkeypatch.setattr(p2, "natural_samples", listed(keep))
        return solve(mesh, prescribed_temperature=fixed, convection={"x0": (H, AMBIENT)})
    with_corner, without = run(np.ones(len(faces), dtype=bool)), run(~corner)
    free = np.setdiff1d(np.arange(with_corner.space.num_nodes), with_corner.prescribed_dofs)
    assert np.array_equal(with_corner.prescribed_dofs, without.prescribed_dofs)
    scale = np.abs(with_corner.full_temperature).max()
    assert np.abs(with_corner.full_temperature[free] - without.full_temperature[free]).max() <= 1e-12 * scale
    # the prescribed triangles are at 320 K throughout: h (320 - ambient) times their area more leaves by convection
    points = mesh.nodes[faces[corner]]
    area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1).sum()
    extra = with_corner.full_outward_convective_heat_rate.sum() - without.full_outward_convective_heat_rate.sum()
    assert abs(extra - H * (320.0 - AMBIENT) * area) <= 1e-10 * abs(extra)
    assert with_corner.relative_conservation_residual <= 1e-10
    # and it is the reactions that pay for it
    paid = with_corner.full_reaction_heat_rate.sum() - without.full_reaction_heat_rate.sum()
    assert abs(paid - extra) <= 1e-9 * abs(extra)


# ----------------------------------------------------------------------------- the flux of a tiny rise


@pytest.mark.parametrize("flux", [8e-7, 8e-10])
def test_the_heat_flux_of_a_rise_far_below_the_temperature_keeps_its_digits(flux):
    """Inward flux on z1 and convection on z0, no source: the exact heat flux is (0, 0, -flux) and
    the rise above the 290 K ambient is of the order of flux L / k (2e-7 K and 2e-10 K here). The flux
    is the gradient of the solved rise, not of the absolute temperature, whose last digits are
    gone at 290 K. The linear solver's bound is the gate for both."""
    mesh = slab()
    kwargs = dict(thermal_conductivity=K1, inward_heat_flux={"z1": flux}, convection={"z0": (H, AMBIENT)},
                  prescribed_temperature={})
    for solution in (solve_steady_heat_3d(mesh, **kwargs), p2.solve_steady_heat(mesh, **kwargs)):
        error = np.abs(solution.heat_flux - np.array([0.0, 0.0, -flux])).max() / flux
        assert error <= 1e-9, error
