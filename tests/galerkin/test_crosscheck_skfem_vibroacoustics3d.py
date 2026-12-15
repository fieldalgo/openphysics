# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Coupled vibro-acoustic response against an independent scikit-fem assembly; power balance.

A sheared box (the solid-fluid interface is not axis-aligned) with two solid regions (aluminium, polymer)
and two fluid regions (water, an oil), Rayleigh damping, a complex body force and traction, a supported
patch, a complex impedance, a complex normal velocity and a prescribed complex pressure. scikit-fem builds
every volume, face and interface matrix with its own bases, quadrature and facet normals; the same block
system is solved with scipy and compared at every node of the space (V3). With a real impedance and no
prescribed pressure, the time-averaged power supplied by the loads equals the power absorbed by the
impedance and the Rayleigh damping, all evaluated from scikit-fem's matrices (V4).
"""
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from crosscheck import require_tool
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.vibroacoustics3d import solve_vibroacoustic_3d
from vibroacoustics3d_cases import layered_box

NAMES = ("solid_a", "solid_b", "fluid_a", "fluid_b")
YOUNG = {"solid_a": 70e9, "solid_b": 3e9}
POISSON = {"solid_a": 0.33, "solid_b": 0.35}
DENSITY = {"solid_a": 2700.0, "solid_b": 1200.0, "fluid_a": 1000.0, "fluid_b": 800.0}
SOUND = {"fluid_a": 1500.0, "fluid_b": 1200.0}
ALPHA, BETA = 1.5, 8e-6
BODY = np.array([1.3 - 0.7j, -0.4 + 0.9j, 0.8 + 0.3j])
TRACTION = np.array([0.5 + 0.3j, 1.1 - 0.6j, -0.9 + 1.2j])
VELOCITY = 2e-3 + 1e-3j
FREQUENCIES = np.array([900.0, 2300.0])


def shear(nodes):
    nodes[:, 0] += 0.2 * nodes[:, 1]
    nodes[:, 1] += 0.16 * nodes[:, 0]
    nodes[:, 2] += 0.07 * nodes[:, 0] - 0.13 * nodes[:, 1]
    return nodes


def build(order):
    linear = layered_box(1.0, 0.45, 0.3, 8, 2, 2, [0.25, 0.5, 0.75], NAMES, shear=shear)
    return linear, (linear if order == 1 else QuadraticMesh3D(linear))


def case(impedance, pressure):
    acoustic = dict(specific_acoustic_impedance={"x1_fluid_b": impedance},
                    outward_normal_velocity={"y1_fluid_a": VELOCITY})
    if pressure is not None:
        acoustic["prescribed_acoustic_pressure"] = {"z1_fluid_b": pressure}
    return acoustic


def ours(mesh, linear, acoustic):
    support_nodes = np.unique(np.asarray(mesh.tagged_faces["x0_solid_a"]))
    support = {(int(node), axis): 0.0 for node in support_nodes for axis in range(3)}
    return solve_vibroacoustic_3d(
        mesh, frequency=FREQUENCIES, solid_region_names=["solid_a", "solid_b"], mass_density=DENSITY,
        youngs_modulus=YOUNG, poisson_ratio=POISSON, speed_of_sound=SOUND, prescribed_displacement=support,
        body_force_density=BODY, traction={"y1_solid_b": TRACTION}, mass_proportional_damping_coefficient=ALPHA,
        stiffness_proportional_damping_coefficient=BETA, **acoustic)


def reference(sk, linear, order, acoustic):
    """scikit-fem fields (F, N, 3) and (F, N) in galerkin's node order, plus the matrices for V4."""
    from skfem import BilinearForm, FacetBasis, InteriorFacetBasis, LinearForm, asm
    from skfem.helpers import dot, grad
    from skfem.models.elasticity import linear_elasticity

    mesh = sk.MeshTet(linear.nodes.T.copy(), linear.tets.T.copy(), sort_t=False)
    scalar = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    vb, sb = sk.Basis(mesh, sk.ElementVector(scalar)), sk.Basis(mesh, scalar)
    names = list(linear.region_names)
    region = np.asarray(linear.regions)
    solid = np.isin(region, [names.index("solid_a"), names.index("solid_b")])
    young = np.array([YOUNG.get(n, 0.0) for n in names])[region]
    nu = np.array([POISSON.get(n, 0.0) for n in names])[region]
    lam = np.where(solid, young * nu / ((1 + nu) * (1 - 2 * nu)), 0.0)[:, None]
    mu = np.where(solid, young / (2 * (1 + nu)), 0.0)[:, None]
    rho = np.array([DENSITY[n] for n in names])[region]
    c = np.array([SOUND.get(n, 1.0) for n in names])[region]
    rho_s = np.where(solid, rho, 0.0)[:, None]
    inv_rho = np.where(solid, 0.0, 1.0 / rho)[:, None]
    compliance = np.where(solid, 0.0, 1.0 / (rho * c * c))[:, None]
    mask = solid.astype(float)[:, None]

    k_s = linear_elasticity(lam, mu).assemble(vb)
    m_s = BilinearForm(lambda u, v, w: rho_s * dot(u, v)).assemble(vb)
    k_f = BilinearForm(lambda p, q, w: inv_rho * dot(grad(p), grad(q))).assemble(sb)
    m_f = BilinearForm(lambda p, q, w: compliance * p * q).assemble(sb)
    f_s = LinearForm(lambda v, w: mask * dot(BODY[:, None, None], v), dtype=complex).assemble(vb)

    index = {tuple(f): i for i, f in enumerate(np.sort(mesh.facets.T, axis=1))}

    def facets(tag):
        return np.array([index[tuple(f)] for f in np.sort(np.asarray(linear.tagged_faces[tag]), axis=1)])

    traction_basis = FacetBasis(mesh, sk.ElementVector(scalar), facets=facets("y1_solid_b"))
    f_s = f_s + LinearForm(lambda v, w: dot(TRACTION[:, None, None], v), dtype=complex).assemble(traction_basis)
    face_mass = BilinearForm(lambda p, q, w: p * q)
    face_one = LinearForm(lambda q, w: q)
    zb = FacetBasis(mesh, scalar, facets=facets("x1_fluid_b"))
    b_imp = face_mass.assemble(zb) / acoustic["specific_acoustic_impedance"]["x1_fluid_b"]
    vel_basis = FacetBasis(mesh, scalar, facets=facets("y1_fluid_a"))
    one_vel = face_one.assemble(vel_basis)
    l_v = VELOCITY * one_vel

    pair = mesh.f2t
    interior = np.flatnonzero(pair[1] >= 0)
    crossing = interior[solid[pair[0, interior]] != solid[pair[1, interior]]]
    coupling = sp.csr_matrix((vb.N, sb.N))
    form = BilinearForm(lambda p, v, w: p * dot(v, w.n))
    for sign, group in ((1.0, crossing[~solid[pair[0, crossing]]]), (-1.0, crossing[solid[pair[0, crossing]]])):
        if group.size:   # scikit-fem's normal leaves the facet's first element
            coupling = coupling + sign * asm(form, InteriorFacetBasis(mesh, scalar, facets=group),
                                             InteriorFacetBasis(mesh, sk.ElementVector(scalar), facets=group))

    solid_dofs = np.unique(vb.element_dofs[:, solid])
    fixed_u = vb.get_dofs(facets=facets("x0_solid_a")).all()
    u_free = np.setdiff1d(solid_dofs, fixed_u)
    fluid_dofs = np.unique(sb.element_dofs[:, ~solid])
    p_val = np.zeros(sb.N, dtype=complex)
    known = np.zeros(0, dtype=int)
    if "prescribed_acoustic_pressure" in acoustic:
        known = sb.get_dofs(facets=facets("z1_fluid_b")).all()
        p_val[known] = acoustic["prescribed_acoustic_pressure"]["z1_fluid_b"]
    p_free = np.setdiff1d(fluid_dofs, known)

    # galerkin node -> scikit-fem scalar dof
    if order == 1:
        node_dof = sb.nodal_dofs[0]
        vector_dof = vb.nodal_dofs.T
    else:
        quad = QuadraticMesh3D(linear)
        edge_index = {tuple(e): i for i, e in enumerate(np.sort(mesh.edges.T, axis=1))}
        ours_to_sk = np.array([edge_index[tuple(e)] for e in quad.edges])
        node_dof = np.concatenate([sb.nodal_dofs[0], sb.edge_dofs[0][ours_to_sk]])
        vector_dof = np.vstack([vb.nodal_dofs.T, vb.edge_dofs.T[ours_to_sk]])

    displacement, pressure = [], []
    for hz in FREQUENCIES:
        omega = 2 * np.pi * hz
        a_s = (1 - 1j * omega * BETA) * k_s - (omega ** 2 + 1j * omega * ALPHA) * m_s
        a_f = k_f - omega ** 2 * m_f - 1j * omega * b_imp
        system = sp.bmat([[a_s, -coupling], [-omega ** 2 * coupling.T, a_f]], format="csr")
        free = np.concatenate([u_free, vb.N + p_free])
        fixed = vb.N + known
        rhs = np.concatenate([f_s, 1j * omega * l_v]) - system[:, fixed] @ p_val[known]
        x = np.zeros(vb.N + sb.N, dtype=complex)
        x[free] = spsolve(system[free][:, free].tocsc(), rhs[free])
        x[fixed] = p_val[known]
        displacement.append(x[:vb.N][vector_dof])
        pressure.append(x[vb.N:][node_dof])
    matrices = dict(k_s=k_s, m_s=m_s, f_s=f_s, face_mass=face_mass.assemble(zb), one_vel=one_vel,
                    vector_dof=vector_dof, node_dof=node_dof, n_u=vb.N, n_p=sb.N, k_f=k_f, m_f=m_f,
                    coupling=coupling, u_free=u_free, p_free=p_free)
    return np.array(displacement), np.array(pressure), matrices


@pytest.mark.parametrize("order", [1, 2])
def test_v3_coupled_fields_equal_an_independent_scikit_fem_assembly(order):
    sk = require_tool("scikit-fem")
    linear, mesh = build(order)
    acoustic = case(1.2e6 - 3e5j, 0.7 - 0.2j)
    result = ours(mesh, linear, acoustic)
    u_ref, p_ref = reference(sk, linear, order, acoustic)[:2]
    for j, hz in enumerate(FREQUENCIES):
        du = np.max(np.abs(result.displacement[j] - u_ref[j])) / np.max(np.abs(u_ref[j]))
        dp = np.max(np.abs(result.acoustic_pressure[j] - p_ref[j])) / np.max(np.abs(p_ref[j]))
        print(f"V3 P{order} {hz:g} Hz: displacement {du:.3e}, pressure {dp:.3e}")
        assert du <= 1e-9 and dp <= 1e-9, (du, dp)


@pytest.mark.parametrize("order", [1, 2])
def test_v4_supplied_power_equals_absorbed_and_damped_power(order):
    sk = require_tool("scikit-fem")
    linear, mesh = build(order)
    z = 1.2e6
    acoustic = case(z, None)
    result = ours(mesh, linear, acoustic)
    mats = reference(sk, linear, order, acoustic)[2]
    for j, hz in enumerate(FREQUENCIES):
        omega = 2 * np.pi * hz
        u = np.zeros(mats["n_u"], dtype=complex)
        u[mats["vector_dof"]] = result.displacement[j]
        p = np.zeros(mats["n_p"], dtype=complex)
        p[mats["node_dof"]] = result.acoustic_pressure[j]
        supplied = 0.5 * np.real(1j * omega * np.vdot(u, mats["f_s"]))           # 1/2 Re(conj(v) . f), v = -i omega u
        supplied -= 0.5 * np.real(np.conj(VELOCITY) * (mats["one_vel"] @ p))    # the moving face's work on the fluid
        absorbed = 0.5 / z * np.real(np.vdot(p, mats["face_mass"] @ p))
        damped = 0.5 * omega ** 2 * np.real(np.vdot(u, (ALPHA * mats["m_s"] + BETA * mats["k_s"]) @ u))
        print(f"V4 P{order} {hz:g} Hz: supplied {supplied:.12e}, absorbed {absorbed:.6e} + damped {damped:.6e}")
        assert abs(supplied - absorbed - damped) <= 1e-9 * abs(supplied)
