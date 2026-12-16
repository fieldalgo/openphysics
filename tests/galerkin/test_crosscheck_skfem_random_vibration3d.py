# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Compare random base-vibration PSDs and RMS with a direct scikit-fem frequency solve (check R8)."""
import numpy as np
from scipy.linalg import eigh

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.random_vibration3d import solve_random_vibration_3d


def _field_normalized(value, reference):
    axes = tuple(range(1, np.ndim(reference)))
    return float(np.max(np.max(np.abs(value - reference), axis=axes) / np.max(np.abs(reference), axis=axes)))


def _trapezoid(values, grid):
    weights = np.zeros_like(grid)
    weights[:-1] += np.diff(grid) / 2
    weights[1:] += np.diff(grid) / 2
    return np.tensordot(weights, values, axes=(0, 0))


def test_two_material_base_excitation_against_skfem_direct_solve():
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, sym_grad
    from skfem.models.elasticity import lame_parameters, linear_elasticity, linear_stress

    block = box_mesh(1., .45, .28, 4, 2, 2)
    nodes = block.nodes.copy()
    nodes[:, 1] += .16 * nodes[:, 0]
    nodes[:, 2] += .07 * nodes[:, 0] - .13 * nodes[:, 1]
    region = (nodes[block.tets, 0].mean(axis=1) > .5).astype(int)
    mesh = Mesh3D(nodes, block.tets, regions=region, region_names=["base", "tip"],
                  tagged_faces=block.tagged_faces)
    young = np.array([150e6, 65e6])
    poisson = np.array([.24, .32])
    density = np.array([1200., 2800.])
    alpha, beta = 1.5, 8e-5
    direction = np.array([.2, .4, -.9]) / np.linalg.norm([.2, .4, -.9])

    clock = Stopwatch()
    with clock("reference"):
        ref = sk.MeshTet(nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
        basis = sk.Basis(ref, sk.ElementVector(sk.ElementTetP1()))
        lam, mu = lame_parameters(young[region, None], poisson[region, None])
        stiffness = linear_elasticity(lam, mu).assemble(basis)

        @sk.BilinearForm
        def vector_mass(u, v, w):
            return density[region, None] * dot(u, v)

        mass = vector_mass.assemble(basis)
        root = ref.facets_satisfying(lambda x: np.isclose(x[0], 0.))
        fixed = basis.get_dofs(facets=root).all()
        free = np.setdiff1d(np.arange(basis.N), fixed)
        influence = np.zeros(basis.N)
        influence[basis.nodal_dofs] = direction[:, None]
        load = (mass @ influence)[free]
        k, m = stiffness[free][:, free].toarray(), mass[free][:, free].toarray()
        eigenvalues, modes = eigh(k, m)
        natural = np.sqrt(eigenvalues) / (2 * np.pi)
        reference_mass = (modes.T @ load) ** 2
        grid = np.unique(np.concatenate([np.geomspace(.3 * natural[0], 1.1 * natural[-1], 50), natural[:4]]))
        psd = 2. + np.cos(np.arange(grid.size)) ** 2
        ndisp = np.empty((grid.size, mesh.num_nodes, 3))
        nacc = np.empty_like(ndisp)
        nstress = np.empty((grid.size, mesh.num_tets, 3, 3))
        for j, f in enumerate(grid):
            omega = 2 * np.pi * f
            u = np.zeros(basis.N, dtype=complex)
            u[free] = np.linalg.solve(k - omega ** 2 * m - 1j * omega * (alpha * m + beta * k), -load)
            nodal = u[basis.nodal_dofs].T
            stress = linear_stress(lam, mu)(sym_grad(basis.interpolate(u)))[:, :, :, 0].transpose(2, 0, 1)
            ndisp[j] = np.abs(nodal) ** 2 * psd[j]
            nacc[j] = np.abs(direction - omega ** 2 * nodal) ** 2 * psd[j]
            nstress[j] = np.abs(stress) ** 2 * psd[j]
    with clock("openphysics"):
        result = solve_random_vibration_3d(
            mesh, youngs_modulus=dict(zip(mesh.region_names, young)),
            poisson_ratio=dict(zip(mesh.region_names, poisson)), mass_density=dict(zip(mesh.region_names, density)),
            prescribed_displacement={(n, a): 0. for n in mesh.boundary["x0"] for a in range(3)},
            excitation_direction=direction, frequency=grid, base_acceleration_spectral_density=psd,
            mode_count=free.size, mass_proportional_damping_coefficient=alpha,
            stiffness_proportional_damping_coefficient=beta, points_per_half_power_bandwidth=None,
            response_nodes=np.arange(mesh.num_nodes), response_elements=np.arange(mesh.num_tets))

    comparisons = [
        observable("displacement PSD", "m^2/Hz", "max over frequency of field-normalized difference",
                   _field_normalized(result.displacement_spectral_density, ndisp), 1e-9),
        observable("absolute acceleration PSD", "(m/s^2)^2/Hz", "max over frequency of field-normalized difference",
                   _field_normalized(result.acceleration_spectral_density, nacc), 1e-9),
        observable("stress PSD", "Pa^2/Hz", "max over frequency of field-normalized difference",
                   _field_normalized(result.stress_spectral_density, nstress), 1e-9),
        observable("displacement RMS", "m", "max relative difference",
                   relative_difference(result.rms_displacement, np.sqrt(_trapezoid(ndisp, grid))), 1e-9),
        observable("absolute acceleration RMS", "m/s^2", "max relative difference",
                   relative_difference(result.rms_acceleration, np.sqrt(_trapezoid(nacc, grid))), 1e-9),
        observable("stress RMS", "Pa", "max relative difference",
                   relative_difference(result.rms_stress, np.sqrt(_trapezoid(nstress, grid))), 1e-9),
        observable("effective mass, first five modes", "kg", "max relative difference",
                   float(np.max(np.abs(result.effective_mass[:5] / reference_mass[:5] - 1))), 1e-9),
    ]
    emit(make_record(
        case="random-vibration-3d-two-material-base-excitation",
        physics="Random base acceleration of a damped two-material skewed 3D cantilever, one direction",
        api="galerkin.random_vibration3d.solve_random_vibration_3d",
        discretization="P1 tetrahedra, consistent vector mass, full modal superposition, Rayleigh damping",
        tool="scikit-fem", tool_discretization="ElementVector(ElementTetP1), direct dense frequency solve",
        matched=["same 96 tetrahedra, two isotropic materials and densities, clamped root",
                 "inertial load -(M r) with the consistent mass, base direction (0.2, 0.4, -0.9)",
                 "mass- and stiffness-proportional damping on the relative motion",
                 "same frequency grid and PSD values, trapezoid rule"],
        not_matched=["direct dynamic solve at each frequency compared with a full mass-normalized modal superposition"],
        analytical_acceptance="tests/galerkin/test_random_vibration3d.py", stopwatch=clock,
        observables=comparisons))
    failed = [c for c in comparisons if not c["passed"]]
    assert not failed, failed
