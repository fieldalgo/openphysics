# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.hexahedra and scikit-fem on the same warped hexahedra: heat (8 and 27 nodes) and elasticity.

scikit-fem assembles every matrix with its own basis functions and mapping:

- 27-node elasticity as the mixed form, a discontinuous pressure on {1, x, y, z} of each cell, the pressure
  eliminated here;
- 8-node elasticity on parallelepipeds, where the internal modes are ordinary functions: 1 - xi^2 displacements and
  xi eta volumetric strains, kept as unknowns of the system.

The Gauss rules are the same, so the discrete problems are the same and must agree to 1e-10 (registered). This is
code-to-code evidence; the analytical acceptance is in test_hexahedra_convergence.py."""
import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import spsolve

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin import _hex_elements as cells
from galerkin.hexahedra import (HexMesh3D, solve_elasticity_hex_3d, solve_steady_heat_hex_3d,
                                 solve_structural_modes_hex_3d, solve_thermoelasticity_hex_3d)
from hexahedra_cases import by_order, grid, moduli

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.hexahedra.HexDistortionWarning")
SAME = 1e-10
YOUNG, POISSON = {"low": 1.0, "high": 20.0}, {"low": 0.3, "high": 0.45}


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _mesh():
    return grid(np.linspace(0, 1.2, 4), np.linspace(0, 1, 4), np.linspace(0, 0.7, 4), warp=0.2, keep=(0.7 / 3,),
                regions=[0, 1, 1], names=["low", "high"])


def _twin(skfem, mesh):
    """scikit-fem's mesh: the same vertices, its own corner order."""
    order = [int(np.flatnonzero(np.all(cells.CORNERS == 2 * p - 1, axis=1))[0]) for p in skfem.ElementHex1.doflocs]
    return skfem.MeshHex(mesh.nodes.T.copy(), mesh.hexes[:, order].T.copy())


def _match(points, targets):
    """The index in ``points`` of each target, by coordinates."""
    from scipy.spatial import cKDTree
    distance, index = cKDTree(points).query(targets)
    assert np.max(distance) < 1e-12
    return index


def _record(name, physics, api, elements, value, stopwatch, quantity="nodal field", gate=SAME):
    emit(make_record(
        case=name, physics=physics, api=api, discretization=elements, tool="scikit-fem",
        tool_discretization=elements, matched=["nodes", "cells", "materials", "loads", "Gauss points"], not_matched=[],
        observables=[observable(quantity, "1", "max|a-b|/max|b|", value, gate)],
        analytical_acceptance="tests/galerkin/test_hexahedra_convergence.py", stopwatch=stopwatch))


@pytest.mark.parametrize("order", [1, 2])
def test_heat(skfem, order):
    from skfem.helpers import dot, grad
    linear, watch = _mesh(), Stopwatch()
    mesh = by_order(linear, order)
    conductivity = {"low": 2.0, "high": 30.0}
    with watch("openphysics"):
        ours = solve_steady_heat_hex_3d(mesh, thermal_conductivity=conductivity, heat_source_density=7.0,
                                        prescribed_temperature={int(n): 1.0 for n in mesh.boundary["x0"]})
    with watch("reference"):
        basis = skfem.Basis(_twin(skfem, linear), skfem.ElementHex1() if order == 1 else skfem.ElementHex2(),
                            intorder=2 * order + 1)
        k = np.array([2.0, 30.0])[linear.regions][:, None]
        matrix = skfem.BilinearForm(lambda u, v, w: w["k"] * dot(grad(u), grad(v))).assemble(
            basis, k=np.broadcast_to(k, basis.dx.shape))
        load = skfem.LinearForm(lambda v, w: 7.0 * v).assemble(basis)
        fixed = np.flatnonzero(np.abs(basis.doflocs[0]) < 1e-12)
        x = np.zeros(basis.N)
        x[fixed] = 1.0
        theirs = skfem.solve(*skfem.condense(matrix, load, x=x, D=fixed))
    theirs = theirs[_match(basis.doflocs.T, mesh.nodes)]
    _record(f"hexahedra-heat-order{order}", "steady heat conduction", "solve_steady_heat_hex_3d",
            f"{8 if order == 1 else 27}-node hexahedra", relative_difference(ours.temperature, theirs), watch)


def _component_dofs(basis, nodes):
    """(N, 3) degrees of freedom of scikit-fem's vector basis at our nodes."""
    return np.column_stack([component[_match(basis.doflocs[:, component].T, nodes)]
                            for component in (np.array(c) for c in _split(basis))])


def _split(basis):
    names = np.empty(basis.N, dtype=object)
    for table, labels in ((basis.nodal_dofs, 0), (basis.edge_dofs, 1), (basis.facet_dofs, 2), (basis.interior_dofs, 3)):
        for row in range(len(table)):
            names[table[row]] = row % 3
    return [np.flatnonzero(names == c) for c in range(3)]


def _solve_supported(matrix, load, fixed):
    free = np.setdiff1d(np.arange(len(load)), fixed)
    x = np.zeros(len(load))
    x[free] = spsolve(matrix[free][:, free].tocsc(), load[free])
    return x


RISE = lambda x: 5 + 20 * x[0] ** 2 - 8 * x[1] + 15 * x[0] * x[2]                     # K, quadratic
EXPANSION, DENSITY = {"low": 2e-3, "high": -5e-4}, {"low": 1.0, "high": 4.0}


def _mixed_matrices(skfem, linear, body, thermal):
    """The 27-node stiffness of scikit-fem with the discontinuous pressure eliminated, its load, its mass and basis."""
    from skfem.helpers import ddot, div, dot, sym_grad
    lam, mu = moduli([1.0, 20.0], [0.3, 0.45])
    twin = _twin(skfem, linear)
    basis = skfem.Basis(twin, skfem.ElementVector(skfem.ElementHex2()), intorder=5)
    constant = skfem.Basis(twin, skfem.ElementHex0(), intorder=5)
    cellwise = lambda table: np.broadcast_to(np.array(table)[linear.regions][:, None], basis.dx.shape)
    matrix = skfem.BilinearForm(lambda u, v, w: 2 * w["mu"] * ddot(sym_grad(u), sym_grad(v))).assemble(basis, mu=cellwise(mu))
    powers = [lambda x: 1 + 0 * x[0], lambda x: x[0], lambda x: x[1], lambda x: x[2]]
    rows = [skfem.BilinearForm(lambda u, q, w: q * p(w.x) * div(u)).assemble(basis, constant) for p in powers]
    gram = np.array([[skfem.BilinearForm(lambda u, q, w: p(w.x) * r(w.x) * u * q).assemble(constant).diagonal()
                      for r in powers] for p in powers]).transpose(2, 0, 1)
    inverse = np.linalg.inv(gram) * lam[linear.regions][:, None, None]
    coupling = sparse.vstack(rows).tocsr()
    middle = sparse.bmat([[sparse.diags(inverse[:, i, j]) for j in range(4)] for i in range(4)])
    load = skfem.LinearForm(lambda v, w: sum(b * v[c] for c, b in enumerate(body))).assemble(basis)
    if thermal:
        # the temperature is interpolated by the scalar 27-node basis, then alpha dT enters both terms
        scalar = skfem.Basis(twin, skfem.ElementHex2(), intorder=5)
        rise = scalar.interpolate(RISE(scalar.doflocs))
        alpha = cellwise([EXPANSION["low"], EXPANSION["high"]])
        load = load + skfem.LinearForm(lambda v, w: 2 * w["mu"] * w["alpha"] * w["rise"] * div(v)).assemble(
            basis, mu=cellwise(mu), alpha=alpha, rise=rise)
        moments = np.concatenate([skfem.LinearForm(lambda q, w: 3 * w["alpha"] * w["rise"] * p(w.x) * q).assemble(
            constant, alpha=alpha, rise=rise) for p in powers])
        load = load + coupling.T @ (middle @ moments)
    finer = skfem.Basis(twin, skfem.ElementVector(skfem.ElementHex2()), intorder=7)
    mass = skfem.BilinearForm(lambda u, v, w: w["rho"] * dot(u, v)).assemble(
        finer, rho=np.broadcast_to(np.array([1.0, 4.0])[linear.regions][:, None], finer.dx.shape))
    return (matrix + coupling.T @ middle @ coupling).tocsr(), load, mass.tocsr(), basis


@pytest.mark.parametrize("thermal", [False, True])
def test_27_node_elasticity_against_the_mixed_form(skfem, thermal):
    linear, watch, body = _mesh(), Stopwatch(), (0.3, -0.2, -1.0)
    mesh = by_order(linear, 2)
    data = dict(youngs_modulus=YOUNG, poisson_ratio=POISSON, body_force_density=body,
                prescribed_displacement={(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)})
    with watch("openphysics"):
        ours = (solve_thermoelasticity_hex_3d(mesh, temperature=300 + RISE(mesh.nodes.T), stress_free_temperature=300.0,
                                              linear_expansion_coefficient=EXPANSION, **data)
                if thermal else solve_elasticity_hex_3d(mesh, **data))
    with watch("reference"):
        matrix, load, _, basis = _mixed_matrices(skfem, linear, body, thermal)
        theirs = _solve_supported(matrix, load, np.flatnonzero(np.abs(basis.doflocs[0]) < 1e-12))
    theirs = theirs[_component_dofs(basis, mesh.nodes)]
    _record("hexahedra-thermoelasticity-order2" if thermal else "hexahedra-elasticity-order2", "linear elasticity",
            "solve_thermoelasticity_hex_3d" if thermal else "solve_elasticity_hex_3d",
            "27-node hexahedra, discontinuous pressure {1, x, y, z}", relative_difference(ours.displacement, theirs), watch)


def test_27_node_frequencies_against_the_mixed_form(skfem):
    from scipy.sparse.linalg import eigsh
    linear, watch = _mesh(), Stopwatch()
    mesh = by_order(linear, 2)
    with watch("openphysics"):
        ours = solve_structural_modes_hex_3d(
            mesh, youngs_modulus=YOUNG, poisson_ratio=POISSON, mass_density=DENSITY, mode_count=5,
            prescribed_displacement={(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)})
    with watch("reference"):
        matrix, _, mass, basis = _mixed_matrices(skfem, linear, (0.0, 0.0, 0.0), False)
        free = np.flatnonzero(np.abs(basis.doflocs[0]) >= 1e-12)
        values = np.sort(eigsh(matrix[free][:, free].tocsc(), k=5, M=mass[free][:, free].tocsc(), sigma=0.0,
                               v0=np.ones(len(free)), return_eigenvectors=False))
    _record("hexahedra-modes-order2", "natural frequencies", "solve_structural_modes_hex_3d",
            "27-node hexahedra, consistent mass", relative_difference(ours.frequency, np.sqrt(values) / (2 * np.pi)), watch,
            "frequency", 1e-9)


@pytest.mark.parametrize("thermal", [False, True])
def test_8_node_elasticity_with_its_internal_modes_as_unknowns(skfem, thermal):
    from skfem.element import ElementH1
    from skfem.helpers import ddot, eye, sym_grad
    from skfem.refdom import RefHex

    class Bubbles(ElementH1):
        """1 - xi_k^2 with xi = 2 x - 1, three functions inside each cell."""
        interior_dofs, maxdeg, dofnames, refdom = 3, 2, ["a", "b", "c"], RefHex
        doflocs = np.full((3, 3), 0.5)

        def lbasis(self, X, i):
            slope = np.zeros_like(X)
            slope[i] = -4 * (2 * X[i] - 1)
            return 1 - (2 * X[i] - 1) ** 2, slope

    class Products(Bubbles):
        """xi eta, eta zeta, zeta xi."""
        def lbasis(self, X, i):
            return (2 * X[i] - 1) * (2 * X[(i + 1) % 3] - 1), np.zeros_like(X)

    watch, body = Stopwatch(), (0.3, -0.2, -1.0)
    box = grid(np.linspace(0, 1.2, 4), np.linspace(0, 1, 4), np.linspace(0, 0.7, 4), regions=[0, 1, 1], names=["low", "high"])
    sheared = box.nodes @ np.array([[1, 0.2, 0], [0.3, 1, 0.1], [-0.2, 0.4, 1]])
    mesh = HexMesh3D(sheared, box.hexes, regions=box.regions, region_names=box.region_names, tagged_faces=box.tagged_faces)
    fixed_nodes = box.boundary["x0"]
    with watch("openphysics"):
        support = dict(youngs_modulus=YOUNG, poisson_ratio=POISSON, body_force_density=body,
                       prescribed_displacement={(int(n), c): 0.0 for n in fixed_nodes for c in range(3)})
        ours = (solve_thermoelasticity_hex_3d(mesh, temperature=300 + RISE(mesh.nodes.T), stress_free_temperature=300.0,
                                              linear_expansion_coefficient=EXPANSION, **support)
                if thermal else solve_elasticity_hex_3d(mesh, **support))
    lam, mu = moduli([1.0, 20.0], [0.3, 0.45])
    with watch("reference"):
        twin = _twin(skfem, mesh)
        bases = [skfem.Basis(twin, e, intorder=3) for e in (skfem.ElementVector(skfem.ElementHex1()),
                                                            skfem.ElementVector(Bubbles()), Products())]
        strains = [sym_grad, sym_grad, lambda p: eye(p, 3)]
        data = dict(lam=np.broadcast_to(lam[mesh.regions][:, None], bases[0].dx.shape),
                    mu=np.broadcast_to(mu[mesh.regions][:, None], bases[0].dx.shape))

        def block(i, j):
            def energy(u, v, w):
                a, b = strains[j](u), strains[i](v)
                trace = lambda e: e[0, 0] + e[1, 1] + e[2, 2]
                return w["lam"] * trace(a) * trace(b) + 2 * w["mu"] * ddot(a, b)
            return skfem.BilinearForm(energy).assemble(bases[j], bases[i], **data)
        matrix = sparse.bmat([[block(i, j) for j in range(3)] for i in range(3)]).tocsr()
        first = skfem.LinearForm(lambda v, w: sum(b * v[c] for c, b in enumerate(body))).assemble(bases[0])
        load = np.r_[first, np.zeros(bases[1].N + bases[2].N)]
        if thermal:
            scalar = skfem.Basis(twin, skfem.ElementHex1(), intorder=3)
            rise = scalar.interpolate(RISE(scalar.doflocs))
            alpha = np.broadcast_to(np.array([EXPANSION["low"], EXPANSION["high"]])[mesh.regions][:, None], bases[0].dx.shape)

            def expansion(i):
                def work(v, w):
                    e = strains[i](v)
                    return (3 * w["lam"] + 2 * w["mu"]) * w["alpha"] * w["rise"] * (e[0, 0] + e[1, 1] + e[2, 2])
                return skfem.LinearForm(work).assemble(bases[i], alpha=alpha, rise=rise, **data)
            load = load + np.concatenate([expansion(i) for i in range(3)])
        dofs = _component_dofs(bases[0], mesh.nodes)
        theirs = _solve_supported(matrix, load, dofs[fixed_nodes].ravel())[dofs]
    _record("hexahedra-thermoelasticity-order1" if thermal else "hexahedra-elasticity-order1", "linear elasticity",
            "solve_thermoelasticity_hex_3d" if thermal else "solve_elasticity_hex_3d",
            "8-node hexahedra with twelve internal modes, parallelepipeds", relative_difference(ours.displacement, theirs), watch)
