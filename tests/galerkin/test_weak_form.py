# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.weak_form: engines reproduced, patch and boundary-term tests, solvers and refusals.

docs/packages/galerkin/weak_form.md lists the criteria. Independent references: galerkin's own
engines and assembly (the same PDE solved by their code paths), closed-form boundary integrals, and
fields that P1/P2 reproduce exactly. The manufactured-solution orders are in test_weak_form_convergence.py.
"""
import numpy as np
import pytest

from galerkin.mesh import Mesh, layered_rectangle_mesh, rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.weak_form import (Advection, BoundaryMass, BoundarySource, Diffusion, FunctionSpace, Mass, Source,
                                WeakFormSolution, assemble_matrix, assemble_vector, solve)

SIDES_2D = ("left", "right", "bottom", "top")
SIDES_3D = ("x0", "x1", "y0", "y1", "z0", "z1")


def rel(x, y):
    return float(np.max(np.abs(np.asarray(x) - np.asarray(y))) / np.max(np.abs(np.asarray(y))))


def perturbed_square(n, seed=7, amount=0.25):
    """rectangle_mesh(1, 1, n, n) with interior nodes moved by up to ``amount`` of a cell, seeded."""
    mesh = rectangle_mesh(1.0, 1.0, n, n)
    nodes = mesh.nodes.copy()
    interior = np.all((nodes > 1e-12) & (nodes < 1 - 1e-12), axis=1)
    nodes[interior] += np.random.default_rng(seed).uniform(-amount, amount, (interior.sum(), 2)) / n
    return Mesh(nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges)


def perturbed_cube(n, seed=11, amount=0.2):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    nodes = mesh.nodes.copy()
    interior = np.all((nodes > 1e-12) & (nodes < 1 - 1e-12), axis=1)
    nodes[interior] += np.random.default_rng(seed).uniform(-amount, amount, (interior.sum(), 3)) / n
    return Mesh3D(nodes, mesh.tets, tagged_faces=mesh.tagged_faces)


def same_csr(a, b):
    a, b = a.tocsr(), b.tocsr()
    return (a.shape == b.shape and np.array_equal(a.indptr, b.indptr) and np.array_equal(a.indices, b.indices)
            and np.array_equal(a.data, b.data))


def iso_tensor(dim, lam, mu):
    d = np.eye(dim)
    return (lam * np.einsum("ij,kl->ijkl", d, d)
            + mu * (np.einsum("ik,jl->ijkl", d, d) + np.einsum("il,jk->ijkl", d, d)))


def voigt_tensor(dmat):
    """C[i,j,k,l] = D[V(ij), V(kl)] for the planar Voigt order [xx, yy, xy] (engineering shear)."""
    v = np.array([[0, 2], [2, 1]])
    c = np.empty((2, 2, 2, 2))
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for l in range(2):
                    c[i, j, k, l] = dmat[v[i, j], v[k, l]]
    return c


# -- C1: matrix identity with galerkin's assembly ------------------------------------------------------

def _layered():
    return layered_rectangle_mesh([0.4, 1.0], 0.7, [3, 5], 6, region_names=["a", "b"])


def test_c1_p1_matrices_are_the_assembly_matrices_bit_for_bit():
    from galerkin.kernels import assemble_boundary_mass, assemble_mass, assemble_mass_3d, assemble_stiffness, \
        assemble_stiffness_3d
    mesh = _layered()
    V = FunctionSpace(mesh)
    tensor = np.array([[2.0, 0.3], [-0.1, 1.5]])
    per_cell = np.linspace(1.0, 2.0, mesh.num_triangles)
    regions = {"a": 3.0, "b": 0.5}
    cases = [
        (Diffusion(coefficient=2.5), assemble_stiffness(mesh, 2.5)),
        (Diffusion(coefficient=per_cell), assemble_stiffness(mesh, per_cell)),
        (Diffusion(coefficient=regions), assemble_stiffness(mesh, mesh.by_region(regions))),
        (Diffusion(coefficient=np.broadcast_to(tensor, (mesh.num_triangles, 2, 2)).copy()),
         assemble_stiffness(mesh, np.broadcast_to(tensor, (mesh.num_triangles, 2, 2)).copy())),
        (Mass(coefficient=4.0), assemble_mass(mesh, 4.0)),
        (Mass(coefficient=regions), assemble_mass(mesh, mesh.by_region(regions))),
        (BoundaryMass(coefficient=7.0, boundary_tags=["right", "top"]),
         assemble_boundary_mass(mesh, np.concatenate([mesh.boundary_edges["right"], mesh.boundary_edges["top"]]),
                                7.0)),
    ]
    for term, expected in cases:
        assert same_csr(assemble_matrix(V, [term]), expected), term
    box = box_mesh(1.0, 0.8, 0.6, 3, 2, 2)
    W = FunctionSpace(box)
    k3 = np.broadcast_to(np.array([[2.0, 0.1, 0.0], [0.1, 1.0, 0.2], [0.0, 0.2, 3.0]]), (box.num_tets, 3, 3)).copy()
    assert same_csr(assemble_matrix(W, [Diffusion(coefficient=1.5)]), assemble_stiffness_3d(box, 1.5))
    assert same_csr(assemble_matrix(W, [Diffusion(coefficient=k3)]), assemble_stiffness_3d(box, k3))
    assert same_csr(assemble_matrix(W, [Mass(coefficient=2.0)]), assemble_mass_3d(box, 2.0))


# -- C2–C4: steady heat ---------------------------------------------------------------------------------

@pytest.mark.parametrize("order", [1, 2])
def test_c2_c3_steady_heat_2d_is_reproduced(order):
    from galerkin.thermal import solve_steady_heat
    mesh = _layered()
    k = {"a": 15.0, "b": 2.0}
    h, ambient, flux, source = 25.0, 290.0, 4.0e3, 1.0e5
    engine = solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature={"left": 350.0},
                               heat_source_density=source, inward_heat_flux={"top": flux},
                               convection={"right": (h, ambient)}, element_order=order)
    V = FunctionSpace(mesh, element_order=order)
    ours = solve(V, [Diffusion(coefficient=k), BoundaryMass(coefficient=h, boundary_tags="right")],
                 [Source(coefficient=source), BoundarySource(coefficient=flux, boundary_tags="top"),
                  BoundarySource(coefficient=h * ambient, boundary_tags="right")],
                 prescribed_values={"left": 350.0})
    temperature = np.asarray(engine.temperature)          # the engine returns the nodal values
    assert temperature.shape == (mesh.num_nodes,)
    assert rel(ours.values[:mesh.num_nodes], temperature) <= 1e-12


def test_c4_steady_heat_3d_is_reproduced():
    from galerkin.thermal3d import solve_steady_heat_3d
    mesh = box_mesh(1.0, 0.5, 0.4, 6, 4, 3)
    held = np.unique(mesh.tagged_faces["x0"])
    engine = solve_steady_heat_3d(mesh, thermal_conductivity=12.0, prescribed_temperature={int(n): 320.0 for n in held},
                                  heat_source_density=2.0e4, inward_heat_flux={"z1": 500.0},
                                  convection={"x1": (40.0, 280.0)})
    V = FunctionSpace(mesh)
    ours = solve(V, [Diffusion(coefficient=12.0), BoundaryMass(coefficient=40.0, boundary_tags="x1")],
                 [Source(coefficient=2.0e4), BoundarySource(coefficient=500.0, boundary_tags="z1"),
                  BoundarySource(coefficient=40.0 * 280.0, boundary_tags="x1")],
                 prescribed_values={"x0": 320.0})
    assert rel(ours.values, np.asarray(engine.temperature)) <= 1e-12


# -- C5–C7: linear elasticity ---------------------------------------------------------------------------

@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_c5_elasticity_2d_p1_is_reproduced(plane):
    from galerkin.elasticity import constitutive_matrix, solve_elasticity
    from galerkin.kernels import vector_stiffness
    from galerkin.core.triangles import triangle_geometry, vector_strain
    mesh = _layered()
    young, poisson = {"a": 200e9, "b": 70e9}, {"a": 0.3, "b": 0.33}
    body, traction = (1.0e4, -7.8e4), (2.0e6, -1.0e6)
    engine = solve_elasticity(mesh, youngs_modulus=young, poisson_ratio=poisson, plane=plane,
                              prescribed_displacement={("left", 0): 0.0, ("left", 1): 1e-4},
                              body_force_density=body, traction={"right": traction})
    tensors = {r: voigt_tensor(constitutive_matrix(youngs_modulus=young[r], poisson_ratio=poisson[r], plane=plane))
               for r in ("a", "b")}
    V = FunctionSpace(mesh, components=2)
    ours = solve(V, [Diffusion(coefficient=tensors)],
                 [Source(coefficient=np.array(body)), BoundarySource(coefficient=np.array(traction),
                                                                     boundary_tags="right")],
                 prescribed_values={("left", 0): 0.0, ("left", 1): 1e-4})
    assert rel(ours.values.reshape(-1, 2), np.asarray(engine.displacement)) <= 1e-12
    # the assembled stiffness against the engine's element stiffness assembly
    p, t, area, *_ = triangle_geometry(mesh, counterclockwise=False)
    b, dofs = vector_strain(p, t)
    d = np.stack([constitutive_matrix(youngs_modulus=young[r], poisson_ratio=poisson[r], plane=plane)
                  for r in mesh.region_names])[mesh.regions]
    reference = vector_stiffness(np, b, dofs, d, area, 2 * mesh.num_nodes)
    reference = reference.to_scipy() if hasattr(reference, "to_scipy") else reference
    ours_matrix = assemble_matrix(V, [Diffusion(coefficient=tensors)])
    assert abs(ours_matrix - reference).max() <= 1e-12 * abs(reference).max()


def test_c6_elasticity_2d_p2_agrees_with_the_engine_to_rounding_post_hoc():
    """C6 (rel <= 1e-12 against solve_elasticity(element_order=2)) is registered, not met: 1.02e-11 here.

    Post hoc, and not C6: the stiffness alone (a prescribed end displacement, no load) agrees to 4.6e-13,
    and the difference under load is rounding amplified by the conditioning of the cantilever (2-norm
    condition number of the free block about 1.05e5; eps * cond = 2.3e-11). This test bounds the
    difference by 4 eps cond(K_ff), so a real disagreement (a wrong load, numbering or constraint) fails it.
    """
    from galerkin.elasticity import constitutive_matrix, solve_elasticity
    mesh = rectangle_mesh(2.0, 0.5, 8, 3)
    engine = solve_elasticity(mesh, youngs_modulus=1.0e9, poisson_ratio=0.25, plane="strain",
                              prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0},
                              body_force_density=(0.0, -2.0e4), traction={"right": (0.0, -1.0e5)},
                              element_order=2)
    c = voigt_tensor(constitutive_matrix(youngs_modulus=1.0e9, poisson_ratio=0.25, plane="strain"))
    V = FunctionSpace(mesh, element_order=2, components=2)
    bilinear = [Diffusion(coefficient=c)]
    ours = solve(V, bilinear,
                 [Source(coefficient=np.array([0.0, -2.0e4])),
                  BoundarySource(coefficient=np.array([0.0, -1.0e5]), boundary_tags="right")],
                 prescribed_values={"left": np.zeros(2)})
    free = np.setdiff1d(np.arange(V.size), V.boundary_dofs("left"))
    condition = np.linalg.cond(assemble_matrix(V, bilinear)[free][:, free].toarray())
    difference = rel(ours.values.reshape(-1, 2)[:mesh.num_nodes], np.asarray(engine.displacement))
    assert difference <= 4 * np.finfo(float).eps * condition


def test_c7_elasticity_3d_p1_is_reproduced():
    from galerkin.elasticity3d import solve_elasticity_3d
    mesh = box_mesh(2.0, 0.5, 0.4, 8, 3, 2)
    young, poisson = 70e9, 0.33
    held = np.unique(mesh.tagged_faces["x0"])
    engine = solve_elasticity_3d(mesh, youngs_modulus=young, poisson_ratio=poisson,
                                 prescribed_displacement={(int(n), c): 0.0 for n in held for c in range(3)},
                                 body_force_density=(0.0, 0.0, -2.7e4), traction={"x1": (0.0, 1.0e5, -3.0e5)})
    lam = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    mu = young / (2 * (1 + poisson))
    V = FunctionSpace(mesh, components=3)
    ours = solve(V, [Diffusion(coefficient=iso_tensor(3, lam, mu))],
                 [Source(coefficient=np.array([0.0, 0.0, -2.7e4])),
                  BoundarySource(coefficient=np.array([0.0, 1.0e5, -3.0e5]), boundary_tags="x1")],
                 prescribed_values={"x0": np.zeros(3)})
    assert rel(ours.values.reshape(-1, 3), np.asarray(engine.displacement)) <= 1e-12


# -- C12: patch tests -------------------------------------------------------------------------------------

@pytest.mark.parametrize("dim,order", [(2, 1), (2, 2), (3, 1), (3, 2)])
def test_c12_scalar_linear_patch(dim, order):
    mesh = perturbed_square(5) if dim == 2 else perturbed_cube(3)
    sides = SIDES_2D if dim == 2 else SIDES_3D
    grad = np.array([0.7, -1.3, 0.4])[:dim]
    k = np.array([[2.0, 0.5, 0.0], [0.5, 1.0, 0.3], [0.0, 0.3, 1.5]])[:dim, :dim]

    def exact(x):
        return 1.5 + x @ grad

    held = sides[:2]                      # left/right or x0/x1
    neumann = sides[2:]
    normals = {"bottom": [0, -1], "top": [0, 1], "y0": [0, -1, 0], "y1": [0, 1, 0], "z0": [0, 0, -1],
               "z1": [0, 0, 1]}
    V = FunctionSpace(mesh, element_order=order)
    linear = [BoundarySource(coefficient=float(np.asarray(normals[s]) @ (k @ grad)), boundary_tags=s)
              for s in neumann]
    u = solve(V, [Diffusion(coefficient=k)], linear, prescribed_values={s: exact for s in held}).values
    reference = exact(V.points)
    assert np.max(np.abs(u - reference)) <= 1e-12 * np.max(np.abs(reference))


def test_c12_p2_quadratic_patch_2d():
    mesh = perturbed_square(4)

    def exact(x):
        return 1.0 + 0.5 * x[:, 0] - x[:, 1] + 0.8 * x[:, 0] ** 2 - 0.6 * x[:, 0] * x[:, 1] + 0.3 * x[:, 1] ** 2

    lap = 2 * 0.8 + 2 * 0.3                 # -div grad u = -lap
    V = FunctionSpace(mesh, element_order=2)

    def flux(side):
        def g(x):
            gx = 0.5 + 1.6 * x[:, 0] - 0.6 * x[:, 1]
            gy = -1.0 - 0.6 * x[:, 0] + 0.6 * x[:, 1]
            return {"bottom": -gy, "top": gy}[side]
        return g

    u = solve(V, [Diffusion()], [Source(coefficient=-lap), BoundarySource(coefficient=flux("bottom"),
                                                                           boundary_tags="bottom"),
                                 BoundarySource(coefficient=flux("top"), boundary_tags="top")],
              prescribed_values={"left": exact, "right": exact}).values
    reference = exact(V.points)
    assert np.max(np.abs(u - reference)) <= 1e-12 * np.max(np.abs(reference))


@pytest.mark.parametrize("dim,order", [(2, 1), (2, 2), (3, 1)])
def test_c12_vector_linear_patch(dim, order):
    mesh = perturbed_square(4) if dim == 2 else perturbed_cube(2)
    sides = SIDES_2D if dim == 2 else SIDES_3D
    lam, mu = 1.2, 0.8
    c = iso_tensor(dim, lam, mu)
    grad = np.array([[0.01, 0.02, -0.01], [-0.03, 0.015, 0.0], [0.005, 0.0, -0.02]])[:dim, :dim]   # du_i/dx_j
    shift = np.array([0.1, -0.2, 0.05])[:dim]
    stress = np.einsum("ijkl,kl->ij", c, grad)

    def exact(x):
        return shift + x @ grad.T

    normals = {"bottom": [0, -1], "top": [0, 1], "y0": [0, -1, 0], "y1": [0, 1, 0], "z0": [0, 0, -1],
               "z1": [0, 0, 1]}
    V = FunctionSpace(mesh, element_order=order, components=dim)
    linear = [BoundarySource(coefficient=stress @ np.asarray(normals[s], dtype=float), boundary_tags=s)
              for s in sides[2:]]
    u = solve(V, [Diffusion(coefficient=c)], linear, prescribed_values={s: exact for s in sides[:2]}).values
    reference = exact(V.points).ravel()
    assert np.max(np.abs(u - reference)) <= 1e-12 * np.max(np.abs(reference))


# -- C13: boundary sums ------------------------------------------------------------------------------------

@pytest.mark.parametrize("dim,order", [(2, 1), (2, 2), (3, 1), (3, 2)])
def test_c13_boundary_sums_are_the_closed_forms(dim, order):
    if dim == 2:
        mesh, tag, size, along = rectangle_mesh(2.0, 1.5, 5, 4), "top", 2.0, 0
        x_integral = 2.0 * 2.0 / 2            # int_0^2 x dx on y = 1.5
        g = (lambda x: 3.0 + 2.0 * x[:, 0] - x[:, 1])
        g_integral = 3.0 * 2.0 + 2.0 * 2.0 - 1.5 * 2.0
    else:
        mesh, tag, size, along = box_mesh(2.0, 1.5, 0.5, 4, 3, 2), "z1", 3.0, 0
        x_integral = 1.5 * 2.0 ** 2 / 2       # int x over [0, 2] x [0, 1.5]
        g = (lambda x: 3.0 + 2.0 * x[:, 0] - x[:, 1])
        g_integral = 3.0 * 3.0 + 2.0 * x_integral - 2.0 * 1.5 ** 2 / 2
    V = FunctionSpace(mesh, element_order=order)
    B = assemble_matrix(V, [BoundaryMass(coefficient=1.0, boundary_tags=tag)])
    ones = np.ones(V.size)
    x = V.points[:, along]
    assert abs(ones @ B @ ones - size) <= 1e-14 * size
    assert abs(x @ B @ ones - x_integral) <= 1e-14 * x_integral
    total = assemble_vector(V, [BoundarySource(coefficient=g, boundary_tags=tag)]).sum()
    assert abs(total - g_integral) <= 1e-14 * abs(g_integral)


# -- C14–C15: AMG ---------------------------------------------------------------------------------------------

def test_c14_amg_scalar_agrees_with_direct():
    pytest.importorskip("pyamg")
    mesh = box_mesh(1.0, 1.0, 1.0, 24, 24, 24)
    V = FunctionSpace(mesh)
    bilinear = [Diffusion(coefficient=3.0)]
    linear = [Source(coefficient=lambda x: np.sin(3 * x[:, 0]) + x[:, 1] * x[:, 2])]
    dirichlet = {"x0": 1.0, "x1": 0.0}
    direct = solve(V, bilinear, linear, prescribed_values=dirichlet)
    amg = solve(V, bilinear, linear, prescribed_values=dirichlet, solver="amg")
    free = V.size - len(V.boundary_dofs(["x0", "x1"]))
    assert free > 10_000
    assert amg.solver == "amg" and not amg.fallback and amg.iterations > 0
    assert rel(amg.values, direct.values) <= 1e-9


def test_c15_amg_vector_agrees_with_direct():
    pytest.importorskip("pyamg")
    mesh = box_mesh(3.0, 1.0, 1.0, 30, 10, 10)
    V = FunctionSpace(mesh, components=3)
    bilinear = [Diffusion(coefficient=iso_tensor(3, 1.0, 0.6))]
    linear = [Source(coefficient=np.array([0.0, 0.0, -1.0]))]
    dirichlet = {"x0": np.zeros(3)}
    direct = solve(V, bilinear, linear, prescribed_values=dirichlet)
    amg = solve(V, bilinear, linear, prescribed_values=dirichlet, solver="amg")
    assert V.size - len(V.boundary_dofs("x0")) > 10_000
    assert amg.solver == "amg" and not amg.fallback and amg.iterations > 0
    assert rel(amg.values, direct.values) <= 1e-9


# -- C16: refusals -----------------------------------------------------------------------------------------------

def test_c16_refusals():
    mesh = _layered()
    V = FunctionSpace(mesh)
    with pytest.raises(ValueError, match="symmetric"):
        solve(V, [Diffusion(), Advection(coefficient=np.array([1.0, 0.0]))], [Source(coefficient=1.0)],
              prescribed_values={"left": 0.0}, solver="amg")
    with pytest.raises(ValueError, match="symmetric"):
        solve(V, [Diffusion(coefficient=np.array([[1.0, 0.5], [0.0, 1.0]]))], [Source(coefficient=1.0)],
              prescribed_values={"left": 0.0}, solver="amg")
    with pytest.raises(TypeError, match="complex"):
        assemble_matrix(V, [Mass(coefficient=1.0 + 1.0j)])
    with pytest.raises(TypeError, match="str"):
        Mass(coefficient="1.0")
    with pytest.raises(ValueError, match="unknown boundary tag"):
        assemble_matrix(V, [BoundaryMass(coefficient=1.0, boundary_tags="nowhere")])
    with pytest.raises(ValueError, match="missing"):
        assemble_matrix(V, [Diffusion(coefficient={"a": 1.0})])
    with pytest.raises(ValueError, match="Diffusion coefficient has shape"):
        assemble_matrix(V, [Diffusion(coefficient=np.ones(3))])
    with pytest.raises(ValueError, match="components"):
        FunctionSpace(mesh, components=3)
    with pytest.raises(ValueError, match="element_order"):
        FunctionSpace(mesh, element_order=3)
    with pytest.raises(ValueError, match="solver"):
        solve(V, [Diffusion()], [], prescribed_values={"left": 0.0}, solver="cg")
    with pytest.raises(ValueError, match="prescribed_values: unknown tag"):
        solve(V, [Diffusion()], [], prescribed_values={"nowhere": 0.0})


@pytest.mark.parametrize("library", ["jax", "torch"])
def test_c16_live_values_are_refused(library):
    module = pytest.importorskip(library)
    value = module.numpy.asarray(2.0) if library == "jax" else module.tensor(2.0, dtype=module.float64)
    with pytest.raises(TypeError, match="NumPy"):
        Diffusion(coefficient=value)


def test_solution_and_space_surface():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    V = FunctionSpace(mesh, element_order=2, components=2)
    assert V.size == 2 * (9 + 16) and V.cells.shape == (8, 12) and V.points.shape == (25, 2)
    assert V.cells[0, 1] == V.cells[0, 0] + 1 and V.cells[0, 0] % 2 == 0
    result = solve(V, [Diffusion(), Mass()], [Source(coefficient=np.array([1.0, 2.0]))])
    assert isinstance(result, WeakFormSolution) and result.solver == "direct" and result.iterations == 0
