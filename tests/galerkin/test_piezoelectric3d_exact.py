# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.piezoelectric3d against closed forms that its P1 or P2 space contains exactly.

Pre-registered rows (criteria fixed before the engine existed):
S1 uniform patch, rotated (fully anisotropic) PZT-4, (a) all-Dirichlet, (b) Dirichlet on x = 0 with traction
   and surface charge on the other faces: u, phi <= 1e-10, stress and D <= 1e-9 (relative to their max).
S2 quadratic patch (constant body force and free charge): P2 u, phi <= 1e-10; P1 control error > 1e-6.
S3 thickness mode against refsol.thickness_mode (voltage, short, open): u_z, phi, charge, open-circuit potential
   <= 1e-10.
S4 electrode bookkeeping: floating equipotential, zero floating charge and charge balance <= 1e-10, energy
   identity and stored energy from the element fields <= 1e-9.
S6a plane-strain limit: a quadratic plane-strain field in a slab with rollers on its y faces against the 2D
   engine galerkin.piezoelectric and the closed form, P2: u, phi <= 1e-10, sigma_yy (stress_zz in 2D) <= 1e-9.
Discrimination (added on review, before results): with the sign of e flipped, or e rotated by R^T instead of R,
the S3 and S1(b) comparisons fail by orders of magnitude.

Registered, not met (measured, reported here, not asserted; the gates are not relaxed):
- S2(a) P1 control: the P1 error on the all-Dirichlet quadratic patch is 1.8e-16, not > 1e-6. The 3 x 2 x 2
  Kuhn mesh has two interior vertices and the constant-coefficient P1 stencil of this translation-invariant mesh
  reproduces the quadratic field there; the mixed variant (b) separates P1 (0.23) from P2.
- S4(iv) P2: the stored energy against 1/2 sum V (sigma.S + D.E) of the reported P2 element fields differs by
  7.1e-2. The P2 element fields are volume means, and the mean of a product is not the product of the means: the
  registered metric only holds for P1 (4.1e-16, met). Post hoc: the same integral by quadrature from the dof
  values (S4 iv') agrees to the gate.
"""
import numpy as np
import pytest

import piezoelectric3d_cases as cases
import piezoelectric_cases as pc
from galerkin.mesh import Mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.piezoelectric import solve_piezoelectric
from galerkin.piezoelectric3d import solve_piezoelectric_3d
from refsol.piezoelectric import thickness_mode

FACES = ("x0", "x1", "y0", "y1", "z0", "z1")


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


def _patch(order, closed, voigt, *, dirichlet, mesh=None):
    mesh = box_mesh(2e-3, 1.5e-3, 1e-3, 3, 2, 2) if mesh is None else mesh
    u = lambda x, y, z: closed.u(np.stack(np.broadcast_arrays(x, y, z), -1))          # noqa: E731
    phi = lambda x, y, z: closed.phi(np.stack(np.broadcast_arrays(x, y, z), -1))      # noqa: E731
    held = FACES if dirichlet else ("x0",)
    kwargs = dict(prescribed_displacement={f: u for f in held}, prescribed_electric_potential={f: phi for f in held})
    if not dirichlet:
        kwargs["traction"] = {f: cases.traction(closed.fields, f) for f in FACES if f not in held}
        kwargs["surface_charge_density"] = {f: cases.surface_charge(closed.fields, f) for f in FACES if f not in held}
    f, rho = closed.body_force(), closed.free_charge()
    if np.any(f) or rho:
        kwargs.update(body_force_density=f, free_charge_density=rho)
    return mesh, solve_piezoelectric_3d(mesh, **cases.material(voigt), element_order=order, **kwargs)


def _element_fields(mesh, closed):
    centroid = mesh.nodes[mesh.tets].mean(axis=1)
    sigma, flux = closed.fields(centroid)
    return cases.voigt_stress(sigma), flux


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("dirichlet", [True, False], ids=["a-dirichlet", "b-mixed"])
def test_s1_uniform_patch(order, dirichlet, record_property):
    voigt, tensors = cases.rotated_pzt4()
    assert np.min(np.abs(voigt[0])) > 0 and np.min(np.abs(voigt[1])) > 0      # fully anisotropic
    closed = cases.uniform(tensors)
    mesh, r = _patch(order, closed, voigt, dirichlet=dirichlet)
    x = r.dof_coordinates
    eu, ep = rel(r.displacement, closed.u(x)), rel(r.electric_potential, closed.phi(x))
    stress, flux = _element_fields(mesh, closed)
    es, ed = rel(r.stress, stress), rel(r.electric_flux_density, flux)
    record_property("errors", dict(u=eu, phi=ep, stress=es, flux=ed))
    assert eu <= 1e-10 and ep <= 1e-10
    assert es <= 1e-9 and ed <= 1e-9


@pytest.mark.parametrize("dirichlet", [True, False], ids=["a-dirichlet", "b-mixed"])
def test_s2_quadratic_patch(dirichlet, record_property):
    voigt, tensors = cases.rotated_pzt4()
    closed = cases.quadratic(tensors)
    _mesh, r2 = _patch(2, closed, voigt, dirichlet=dirichlet)
    _mesh, r1 = _patch(1, closed, voigt, dirichlet=dirichlet)
    eu2 = rel(r2.displacement, closed.u(r2.dof_coordinates))
    ep2 = rel(r2.electric_potential, closed.phi(r2.dof_coordinates))
    eu1 = rel(r1.displacement, closed.u(r1.dof_coordinates))
    record_property("errors", dict(p2_u=eu2, p2_phi=ep2, p1_u=eu1))
    assert eu2 <= 1e-10 and ep2 <= 1e-10
    if not dirichlet:
        assert eu1 > 1e-6
    # (a): registered P1 control > 1e-6 not met (1.8e-16), see the module docstring; reported only


def test_s2_p1_control_on_a_disturbed_mesh(record_property):
    """Registered after S2(a)'s control was exact by accident on a translation-invariant mesh: the all-Dirichlet
    quadratic patch on 4 x 4 x 4 cells whose interior nodes move by up to 0.15 cell. P2 stays exact, P1 does not."""
    voigt, tensors = cases.rotated_pzt4()
    closed = cases.quadratic(tensors)
    size = np.array([2e-3, 1.5e-3, 1e-3])
    regular = box_mesh(*size, 4, 4, 4)
    nodes = regular.nodes.copy()
    inside = np.all((nodes > 1e-9) & (nodes < size - 1e-9), axis=1)
    assert inside.sum() == 27
    nodes[inside] += 0.15 * size / 4 * np.random.default_rng(0).uniform(-1, 1, (27, 3))
    corners = nodes[regular.tets]
    assert np.linalg.det(corners[:, 1:] - corners[:, :1]).min() > 0
    mesh = Mesh3D(nodes, regular.tets, tagged_faces=regular.tagged_faces)
    _, r2 = _patch(2, closed, voigt, dirichlet=True, mesh=mesh)
    _, r1 = _patch(1, closed, voigt, dirichlet=True, mesh=mesh)
    eu2, ep2 = rel(r2.displacement, closed.u(r2.dof_coordinates)), rel(r2.electric_potential,
                                                                      closed.phi(r2.dof_coordinates))
    eu1 = rel(r1.displacement, closed.u(r1.dof_coordinates))
    record_property("errors", dict(p2_u=eu2, p2_phi=ep2, p1_u=eu1))
    assert eu2 <= 1e-10 and ep2 <= 1e-10
    assert eu1 > 1e-6


def _thickness(order, kind, voigt=None):
    t = 0.5e-3
    voigt = cases.pzt4() if voigt is None else voigt
    mesh = box_mesh(1e-3, 1e-3, t, 2, 2, 3)
    supports = dict(cases.ROLLERS, z0=(0.0, 0.0, 0.0))
    top = {"voltage": 100.0, "short": 0.0, "open": None}[kind]
    traction = None if kind == "voltage" else {"z1": (0.0, 0.0, 1e6)}
    r = solve_piezoelectric_3d(mesh, **cases.material(voigt), electrodes={"bottom": ("z0", 0.0), "top": ("z1", top)},
                               prescribed_displacement=supports, traction=traction, element_order=order)
    z = r.dof_coordinates[:, 2]
    extra = dict(electric_potential=100.0) if kind == "voltage" else dict(traction=1e6)
    ref = thickness_mode(z, **cases.material(cases.pzt4()), thickness=t, kind=kind, **extra)
    return r, ref


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("kind", ["voltage", "short", "open"])
def test_s3_thickness_mode(order, kind, record_property):
    r, ref = _thickness(order, kind)
    area = 1e-6
    eu = rel(r.displacement[:, 2], ref.displacement)
    lateral = float(np.max(np.abs(r.displacement[:, :2])) / np.max(np.abs(ref.displacement)))
    errors = dict(u=eu, lateral=lateral)
    if kind != "short":
        errors["phi"] = rel(r.electric_potential, ref.electric_potential)
    if kind != "open":
        errors["charge"] = abs(r.charge["top"] - area * ref.surface_charge_density) / abs(area * ref.surface_charge_density)
    else:
        top = ref.electric_potential[np.argmax(r.dof_coordinates[:, 2])]
        errors["open_potential"] = abs(r.electrode_potential["top"] - top) / abs(top)
    record_property("errors", errors)
    assert all(v <= 1e-10 for v in errors.values()), errors


def test_discrimination_sign_and_rotation(record_property):
    """Wrong e (sign flipped; rotated by R^T) must fail the S3 and S1(b) comparisons by far."""
    c, e, k = cases.pzt4()
    r, ref = _thickness(1, "voltage", (c, -e, k))
    flipped = rel(r.displacement[:, 2], ref.displacement)
    voigt, tensors = cases.rotated_pzt4()
    wrong = cases.to_voigt(*cases.rotate(*cases.to_tensors(*cases.pzt4()), cases.rotation().T))
    closed = cases.uniform(tensors)
    mesh, r = _patch(1, closed, (voigt[0], wrong[1], voigt[2]), dirichlet=False)
    rotated = rel(r.displacement, closed.u(r.dof_coordinates))
    record_property("errors", dict(sign_flipped=flipped, wrong_rotation=rotated))
    assert flipped > 1.0 and rotated > 1e-3


@pytest.mark.parametrize("order", [1, 2])
def test_s4_electrode_bookkeeping(order, record_property):
    voigt, _tensors = cases.rotated_pzt4()
    mesh = cases.s4_mesh()
    t = np.array([1e5, 0.0, -2e5])
    r = solve_piezoelectric_3d(mesh, **cases.material(voigt), element_order=order,
                               electrodes={"ground": ("z0", 0.0), "drive": ("drive", 50.0), "float": ("float", None)},
                               prescribed_displacement={"z0": (0.0, 0.0, 0.0)}, traction={"x1": t})
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    faces = mesh.tagged_faces["float"]
    if order == 2:
        faces = QuadraticMesh3D(mesh).lift_faces(faces)
    spread = float(np.ptp(r.electric_potential[np.unique(faces)]))
    q = r.charge
    big = max(abs(q["ground"]), abs(q["drive"]))
    # work of the traction: int_x1 t . u_h by a degree-4 face rule (exact for the P2 trace)
    work = _face_work(mesh, r, "x1", t)
    identity = 2 * r.stored_energy
    external = work + sum(q[k] * r.electrode_potential[k] for k in q)
    vol = np.abs(np.linalg.det(mesh.nodes[mesh.tets][:, 1:] - mesh.nodes[mesh.tets][:, :1])) / 6
    from_fields = 0.5 * float(np.sum(vol * (np.sum(r.stress * r.strain, 1)
                                             + np.sum(r.electric_flux_density * r.electric_field, 1))))
    errors = dict(spread=spread, floating=abs(q["float"]) / big, balance=abs(q["ground"] + q["drive"] + q["float"]) / big,
                  energy_identity=abs(identity - external) / abs(identity),
                  energy_fields=abs(from_fields - r.stored_energy) / abs(r.stored_energy),
                  energy_quadrature_post_hoc=abs(_quadrature_energy(mesh, r, voigt) - r.stored_energy)
                  / abs(r.stored_energy))
    record_property("errors", errors)
    assert spread == 0.0
    assert errors["floating"] <= 1e-10 and errors["balance"] <= 1e-10
    assert errors["energy_identity"] <= 1e-9
    if order == 1:
        assert errors["energy_fields"] <= 1e-9, errors
    # P2: registered (iv) not met (7.1e-2), see the module docstring; post hoc (iv') from the dof values:
    assert errors["energy_quadrature_post_hoc"] <= 1e-9, errors


def _quadrature_energy(mesh, r, voigt):
    """Post hoc (S4 iv'): 1/2 int (sigma:S + D.E) by a degree-9 rule from the dof values (Voigt, the inputs)."""
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    from scipy.constants import epsilon_0
    c, e, k = voigt
    eps = epsilon_0 * k
    order = r.element_order
    cells = QuadraticMesh3D(mesh).tets if order == 2 else mesh.tets
    p = mesh.nodes[mesh.tets]
    edges = p[:, 1:] - p[:, :1]
    gb = np.zeros((len(p), 4, 3))
    gb[:, 1:] = np.transpose(np.linalg.inv(edges), (0, 2, 1))
    gb[:, 0] = -gb[:, 1:].sum(axis=1)
    volume = np.abs(np.linalg.det(edges)) / 6
    bary, w = cases._tet_rule(6)
    _values, deriv = cases._basis(bary, order)
    grads = np.einsum("qkb,tbd->tqkd", deriv, gb)
    grad_u = np.einsum("tqkj,tki->tqij", grads, r.displacement[cells])
    field = -np.einsum("tqkj,tk->tqj", grads, r.electric_potential[cells])
    strain = cases.voigt_strain(grad_u)
    stress = strain @ c.T - field @ e
    flux = strain @ e.T + field @ eps.T
    density = np.sum(stress * strain, -1) + np.sum(flux * field, -1)
    return 0.5 * float(np.sum(volume[:, None] * w[None, :] * density))


def _face_work(mesh, r, tag, t):
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    faces = mesh.tagged_faces[tag]
    order = r.element_order
    dofs = QuadraticMesh3D(mesh).lift_faces(faces) if order == 2 else faces
    g, w = np.polynomial.legendre.leggauss(4)
    g, w = (g + 1) / 2, w / 2
    a, b = np.meshgrid(g, g, indexing="ij")
    wa, wb = np.meshgrid(w, w, indexing="ij")
    x, y = a.ravel(), (b * (1 - a)).ravel()
    weight = (wa * wb * (1 - a)).ravel() * 2
    bary = np.column_stack([1 - x - y, x, y])
    if order == 2:
        s, e = np.array([0, 1, 2]), np.array([1, 2, 0])
        values = np.column_stack([bary * (2 * bary - 1), 4 * bary[:, s] * bary[:, e]])
    else:
        values = bary
    p = mesh.nodes[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    uh = np.einsum("qk,fki->fqi", values, r.displacement[dofs])
    return float(np.sum(area[:, None] * weight[None, :] * (uh @ t)))


def _plane_quadratic():
    """A quadratic plane-strain field in (x, z): u_y = 0 and nothing depends on y (unrotated PZT-4)."""
    tensors = cases.to_tensors(*cases.pzt4())
    rng = np.random.default_rng(7)
    H = np.zeros((3, 3, 3))
    for i in (0, 2):
        h = rng.uniform(-1, 1, (2, 2)) * 0.2
        h = 0.5 * (h + h.T)
        H[i][np.ix_([0, 2], [0, 2])] = h
    R = np.zeros((3, 3))
    r2 = rng.uniform(-1, 1, (2, 2)) * 1e8
    R[np.ix_([0, 2], [0, 2])] = 0.5 * (r2 + r2.T)
    B = np.zeros((3, 3))
    B[np.ix_([0, 2], [0, 2])] = np.array([[1.0, -0.4], [0.6, 0.8]]) * 1e-4
    return cases.Quadratic(tensors, [1e-7, 0.0, -2e-7], B, H, 3.0, [2e5, 0.0, -1e5], R)


def test_s6a_plane_strain_limit(record_property):
    closed = _plane_quadratic()
    f, rho = closed.body_force(), closed.free_charge()
    assert abs(f[1]) <= 1e-12 * np.max(np.abs(f))
    # 3D slab, rollers on y faces
    mesh = box_mesh(2e-3, 0.5e-3, 1e-3, 4, 1, 2)
    u = lambda x, y, z: closed.u(np.stack(np.broadcast_arrays(x, y, z), -1))          # noqa: E731
    phi = lambda x, y, z: closed.phi(np.stack(np.broadcast_arrays(x, y, z), -1))      # noqa: E731
    loaded = ("x1", "z0", "z1")
    r3 = solve_piezoelectric_3d(
        mesh, **cases.material(cases.pzt4()), element_order=2,
        prescribed_displacement={"x0": u, "y0": (None, 0.0, None), "y1": (None, 0.0, None)},
        prescribed_electric_potential={"x0": phi},
        traction={f_: cases.traction(closed.fields, f_) for f_ in loaded},
        surface_charge_density={f_: cases.surface_charge(closed.fields, f_) for f_ in loaded},
        body_force_density=f, free_charge_density=rho)
    # 2D: (x, y_2D) = (x, z)
    mesh2 = pc.box_mesh(2e-3, 1e-3, 4, 2)
    lift = lambda x, y: np.stack(np.broadcast_arrays(x, 0 * x, y), -1)               # noqa: E731
    n2 = {"right": (1, 0, 0), "bottom": (0, 0, -1), "top": (0, 0, 1)}

    def trac2(n):
        n = np.array(n, float)
        return lambda x, y: (closed.fields(lift(x, y))[0] @ n)[..., [0, 2]]

    def charge2(n):
        n = np.array(n, float)
        return lambda x, y: -closed.fields(lift(x, y))[1] @ n
    r2 = solve_piezoelectric(
        mesh2, **cases.material(cases.pzt4()), element_order=2,
        prescribed_displacement={"left": lambda x, y: closed.u(lift(x, y))[..., [0, 2]]},
        prescribed_electric_potential={"left": lambda x, y: closed.phi(lift(x, y))},
        traction={k: trac2(v) for k, v in n2.items()}, surface_charge_density={k: charge2(v) for k, v in n2.items()},
        body_force_density=f[[0, 2]], free_charge_density=rho)
    x3 = r3.dof_coordinates
    e3u, e3p = rel(r3.displacement, closed.u(x3)), rel(r3.electric_potential, closed.phi(x3))
    pts2 = pc.dof_points(mesh2, r2.edges)
    e2u = rel(r2.displacement, closed.u(lift(pts2[:, 0], pts2[:, 1]))[:, [0, 2]])
    # 3D against 2D at shared (x, z) points
    key3 = {tuple(np.round(p[[0, 2]] * 1e9).astype(np.int64)): i for i, p in enumerate(x3)}
    pairs = [(key3[k], j) for j, p in enumerate(pts2) if (k := tuple(np.round(p * 1e9).astype(np.int64))) in key3]
    i3, i2 = np.array(pairs).T
    cross_u = rel(r3.displacement[i3][:, [0, 2]], r2.displacement[i2])
    cross_phi = rel(r3.electric_potential[i3], r2.electric_potential[i2])
    c3 = mesh.nodes[mesh.tets].mean(axis=1)
    syy3 = rel(r3.stress[:, 1], closed.fields(c3)[0][:, 1, 1])
    c2 = mesh2.nodes[mesh2.triangles].mean(axis=1)
    szz2 = rel(r2.stress_zz, closed.fields(lift(c2[:, 0], c2[:, 1]))[0][:, 1, 1])
    errors = dict(u3=e3u, phi3=e3p, u2=e2u, cross_u=cross_u, cross_phi=cross_phi, sigma_yy3=syy3, stress_zz2=szz2,
                  shared_points=len(pairs))
    record_property("errors", errors)
    assert len(pairs) >= 15
    assert max(e3u, e3p, e2u, cross_u, cross_phi) <= 1e-10, errors
    assert max(syy3, szz2) <= 1e-9, errors
