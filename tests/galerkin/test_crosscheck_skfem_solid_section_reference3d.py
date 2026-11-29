# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Negative-side section load versus an independently solved and integrated cantilever."""
import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin import QuadraticMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh


def _reference(sk, mesh, quadratic, young, body, loads, cut_x, origin):
    from skfem.helpers import dot, sym_grad
    from skfem.models.elasticity import lame_parameters, linear_elasticity, linear_stress

    ref = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
    el = sk.ElementVector(sk.ElementTetP2() if quadratic else sk.ElementTetP1())
    basis = sk.Basis(ref, el, intorder=4)
    lam, mu = lame_parameters(young, 0.)
    stiffness = linear_elasticity(lam, mu).assemble(basis)

    @sk.LinearForm
    def force(v, w):
        return dot(v, w.traction)

    rhs = force.assemble(basis, traction=body[:, None, None])
    for tag, load in loads.items():
        axis = "xyz".index(tag[0])
        coord = mesh.nodes[:, axis].max() if tag[1] == "1" else 0.
        facets = ref.facets_satisfying(lambda p: np.isclose(p[axis], coord))
        rhs += force.assemble(sk.FacetBasis(ref, el, facets=facets, intorder=4), traction=load[:, None, None])
    clamp = ref.facets_satisfying(lambda p: np.isclose(p[0], 0.))
    free = basis.complement_dofs(basis.get_dofs(facets=clamp))
    u = np.zeros(basis.N)
    u[free] = spsolve(stiffness[free][:, free].tocsc(), rhs[free])
    planes = ref.facets_satisfying(lambda p: np.isclose(p[0], cut_x))
    values = {}
    for sign in (-1, 1):
        fsum = np.zeros(3)
        msum = np.zeros(3)
        normal = np.array([sign, 0., 0.])
        for side in (0, 1):
            owners = ref.f2t[side, planes]
            centers = ref.p[0, ref.t[:, owners]].mean(axis=0)
            facets = planes[sign * (centers - cut_x) < 0.]
            if not len(facets):
                continue
            fb = sk.InteriorFacetBasis(ref, el, facets=facets, side=side, intorder=4)
            sigma = linear_stress(lam, mu)(sym_grad(fb.interpolate(u)))
            traction = np.einsum("ijfq,j->fqi", sigma, normal)
            arm = fb.global_coordinates().transpose(1, 2, 0) - origin
            fsum += np.einsum("fqi,fq->i", traction, fb.dx)
            msum += np.einsum("fqi,fq->i", np.cross(arm, traction), fb.dx)
        values[sign] = (fsum, msum)
    return values


@pytest.mark.parametrize("quadratic", [False, True], ids=["P1", "P2"])
def test_loaded_beam_section_against_scikit_fem(quadratic):
    sk = require_tool("scikit-fem")
    lx, ly, lz = .08, .035, .024
    box = box_mesh(lx, ly, lz, 4, 2, 2)
    mesh = QuadraticMesh3D.from_mesh(box) if quadratic else box
    young, cut_x = 91e9, lx / 2
    cap = np.array([1.2e5, -4.1e4, 7.5e4])  # Pa
    body = np.array([4.7e6, 0., 0.])  # N/m³
    # Complementary side tractions sustain the constant shear stresses.
    loads = {"x1": cap}
    for axis, value in zip(("y", "z"), cap[1:]):
        loads[axis + "1"] = np.array([value, 0., 0.])
        loads[axis + "0"] = -loads[axis + "1"]
    origin = np.array([.011, -.007, .002])
    pos = np.array([cut_x, ly/2, lz/2])
    clock = Stopwatch()
    with clock("openphysics"):
        state = solve_elasticity_3d(mesh, youngs_modulus=young, poisson_ratio=0., body_force_density=body,
                                    traction=loads, prescribed_displacement={(n, i): 0. for n in mesh.boundary["x0"]
                                                                             for i in range(3)})
        cuts = {s: state.section_resultant(position=pos, outward_normal=[s, 0., 0.], moment_origin=origin)
                for s in (-1, 1)}
    with clock("reference"):
        reference = _reference(sk, box, quadratic, young, body, loads, cut_x, origin)
    comparisons = []
    for sign, (f, m) in reference.items():
        result = cuts[sign]
        assert result.area == pytest.approx(ly*lz, rel=1e-12)
        np.testing.assert_allclose(result.centroid, pos, rtol=0., atol=1e-13)
        for label, unit, actual, expected in (
                ("internal force", "N", result.force, f), ("internal moment", "N m", result.moment, m),
                ("torsional moment", "N m", result.torsional_moment, sign * m[0])):
            comparisons.append(observable(f"{label} with outward x sign {sign}", unit, "max relative difference",
                                          relative_difference(actual, expected), 1e-10))
    if quadratic:
        # For the right segment held by the cut with n=-x, cap + body load
        # determine the opposite section force. The exact stress is uniform
        # across this cut; the resultant acts through its geometric centroid.
        expected = -(cap + (lx-cut_x)*body)*ly*lz
        np.testing.assert_allclose(cuts[-1].force, expected, rtol=1e-11)
        np.testing.assert_allclose(cuts[-1].moment, np.cross(pos-origin, expected), rtol=1e-11)
    degree = "P2" if quadratic else "P1"
    emit(make_record(case=f"solid-section-cantilever-{degree.lower()}-3d", physics="Loaded cantilever section",
                     api="galerkin.elasticity3d.Elasticity3DResult.section_resultant",
                     discretization=f"{degree} straight tetrahedra and directed plane cuts",
                     tool="scikit-fem", tool_discretization=f"{degree} elasticity and interior-facet stress traces",
                     matched=["mesh, supports, face traction, volume force and moment origin",
                              "both orientations select the element on the retained side"],
                     not_matched=["reference solves the elastic boundary problem independently and integrates its "
                                  "one-sided stresses using facet quadrature"],
                     analytical_acceptance="tests/galerkin/test_solid_section_reference3d.py",
                     observables=comparisons, stopwatch=clock))
