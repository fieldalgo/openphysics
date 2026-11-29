# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transient pulse on a skew, two-material cantilever, with independent space and time solvers."""
import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh3d import Mesh3D, box_mesh


def _ring_pulse(t, duration):
    if 0. < t < duration:
        phase = np.pi * t / duration
        return np.sin(phase)**2, np.sin(phase)**2 * np.sin(2 * phase)
    return 0., 0.


@pytest.mark.parametrize("damped", [False, True], ids=["undamped", "rayleigh"])
def test_transient_cantilever_against_skfem_and_dop853(damped):
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, sym_grad
    from skfem.models.elasticity import lame_parameters, linear_elasticity, linear_stress
    from galerkin.structural_transient3d import solve_structural_transient_3d

    block = box_mesh(.08, .022, .012, 3, 1, 1)
    nodes = block.nodes.copy()
    nodes[:, 1] += .08 * nodes[:, 0]
    nodes[:, 2] += .035 * nodes[:, 0] - .14 * nodes[:, 1]
    region = (nodes[block.tets, 0].mean(axis=1) > .04).astype(int)
    mesh = Mesh3D(nodes, block.tets, regions=region, region_names=["root", "end"], tagged_faces=block.tagged_faces)
    young, poisson, density = np.array([67e9, 37e9]), np.array([.23, .30]), np.array([2700., 4200.])
    alpha, beta = (32., 3e-6) if damped else (0., 0.)
    tip_vector = np.array([350., 650., -5000.])  # Pa
    root_vector = np.array([-250., 400., -300.])  # Pa, acts directly on constrained DOFs
    body_vector = np.array([1.2e4, -3e4, 1.8e4])  # N/m³

    clock = Stopwatch()
    with clock("reference"):
        ref = sk.MeshTet(nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
        elem = sk.ElementVector(sk.ElementTetP1())
        basis = sk.Basis(ref, elem)
        lam, mu = lame_parameters(young[region, None], poisson[region, None])
        stiffness = linear_elasticity(lam, mu).assemble(basis)

        @sk.BilinearForm
        def inertia(u, v, w):
            return density[region, None] * dot(u, v)

        mass = inertia.assemble(basis)
        damping = alpha * mass + beta * stiffness
        tip = ref.facets_satisfying(lambda x: np.isclose(x[0], .08))
        root = ref.facets_satisfying(lambda x: np.isclose(x[0], 0.))

        def vector_load(domain, value):
            @sk.LinearForm
            def work(v, w):
                return dot(value[:, None, None], v)
            return work.assemble(domain)

        traction = vector_load(sk.FacetBasis(ref, elem, facets=tip), tip_vector)
        load = np.stack((traction + vector_load(sk.FacetBasis(ref, elem, facets=root), root_vector),
                         vector_load(basis, body_vector)))
        fixed = basis.get_dofs(facets=root).all()
        free = np.setdiff1d(np.arange(basis.N), fixed)
        eigenvalue, mode = eigh(stiffness[free][:, free].toarray(), mass[free][:, free].toarray())
        n = len(free)
        modal_load = load[:, free] @ mode
        modal_damping = alpha + beta * eigenvalue
        duration = .6 * 2 * np.pi / np.sqrt(eigenvalue[0])
        sample_fractions = np.array([0., .25, .5, .75, 1., 1.25, 1.75, 2.5, 3.])
        sample_time = duration * sample_fractions
        q0, v0 = np.zeros(n), np.zeros(n)
        # Prescribe positive physical components irrespective of the eigensolver's modal signs.
        q0[0] = .2e-6 / mode[np.argmax(np.abs(mode[:, 0])), 0]
        v0[1] = .0003 / mode[np.argmax(np.abs(mode[:, 1])), 1]

        def rhs(t, state):
            q, v = state[:n], state[n:2*n]
            applied = _ring_pulse(t, duration) @ modal_load
            return np.r_[v, applied - eigenvalue * q - modal_damping * v,
                         applied @ v, modal_damping @ (v*v)]

        # Work and Rayleigh dissipation are integrated as continuous ODE states.
        # Split at release to keep the smooth active and free intervals separate.
        parts = []
        state = np.r_[q0, v0, 0., 0.]
        for a, b in [(0., duration), (duration, sample_time[-1])]:
            times = sample_time[(sample_time >= a) & (sample_time <= b)]
            ivp = solve_ivp(rhs, (a, b), state, method="DOP853", t_eval=times,
                            rtol=2e-11, atol=np.r_[np.full(n, 1e-17), np.full(n, 1e-13), 1e-18, 1e-18])
            assert ivp.success
            parts.append(ivp.y if a == 0. else ivp.y[:, 1:])
            state = ivp.y[:, -1]
        states = np.concatenate(parts, axis=1).T
        q, v = states[:, :n], states[:, n:2*n]
        pulse = np.array([_ring_pulse(t, duration) for t in sample_time])
        modal_accel = pulse @ modal_load - q * eigenvalue - v * modal_damping

        def expand(values):
            full = np.zeros((len(values), basis.N))
            full[:, free] = values @ mode.T
            return full

        u, vel, accel = expand(q), expand(v), expand(modal_accel)
        f = pulse @ load
        reaction = np.zeros_like(u)
        reaction[:, fixed] = (stiffness @ u.T + damping @ vel.T + mass @ accel.T - f.T).T[:, fixed]
        stress = np.array([linear_stress(lam, mu)(sym_grad(basis.interpolate(d)))[:, :, :, 0].transpose(2, 0, 1)
                           for d in u])
        ke, se = .5*np.sum(v*v, axis=1), .5*np.sum(q*q*eigenvalue, axis=1)
        reference = dict(displacement=u, velocity=vel, acceleration=accel, applied_force=f, reaction_force=reaction,
                         stress=stress, kinetic_energy=ke, strain_energy=se, external_work=states[:, -2])
        if damped:
            reference["dissipated_energy"] = states[:, -1]
        for key in ("displacement", "velocity", "acceleration", "applied_force", "reaction_force"):
            reference[key] = reference[key][:, basis.nodal_dofs.T]
        assert np.max(np.abs(ke + se - ke[0] - se[0] + states[:, -1] - states[:, -2])) < 1e-14

    errors = []
    equilibrium = []
    for subdivisions in (256, 512):
        # Every quarter pulse is a shared observation. Alternating step lengths
        # exercise variable-step integration while keeping the release exactly on a node.
        k = np.arange(3 * subdivisions + 1)
        time = (k + .125 * (k % 2)) * (duration / subdivisions)
        indices = np.rint(sample_fractions * subdivisions).astype(int)
        with clock("openphysics"):
            result = solve_structural_transient_3d(
                mesh, time=time, sample_indices=indices, youngs_modulus=dict(zip(mesh.region_names, young)),
                poisson_ratio=dict(zip(mesh.region_names, poisson)), mass_density=dict(zip(mesh.region_names, density)),
                prescribed_displacement={(i, a): 0. for i in mesh.boundary["x0"] for a in range(3)},
                initial_displacement=reference["displacement"][0], initial_velocity=reference["velocity"][0],
                body_force_density=lambda t: _ring_pulse(t, duration)[1] * body_vector,
                traction={"x0": np.array([_ring_pulse(t, duration)[0]*root_vector for t in time]),
                          "x1": lambda t: _ring_pulse(t, duration)[0]*tip_vector},
                mass_proportional_damping_coefficient=alpha, stiffness_proportional_damping_coefficient=beta)
        np.testing.assert_allclose(result.time, sample_time, atol=1e-16, rtol=0.)
        errors.append({key: relative_difference(getattr(result, key), true) for key, true in reference.items()})
        # Substitute product states into all independent matrix rows to check reactions too.
        residual = (mass @ result.acceleration.reshape(len(indices), -1).T
                    + damping @ result.velocity.reshape(len(indices), -1).T
                    + stiffness @ result.displacement.reshape(len(indices), -1).T - f.T)
        equilibrium.append(np.max(np.abs(residual.T - result.reaction_force.reshape(len(indices), -1)))
                           / np.max(np.abs(f)))
        released = sample_fractions >= 1.
        stored = (result.kinetic_energy + result.strain_energy)[released]
        np.testing.assert_allclose(result.external_work[released], result.external_work[-1], rtol=1e-12)
        if damped:
            assert np.all(np.diff(stored) < 0.) and np.all(np.diff(result.dissipated_energy) > 0.)
        else:
            np.testing.assert_array_equal(result.dissipated_energy, 0.)
            np.testing.assert_allclose(stored, stored[0], rtol=1e-9)

    units = {"displacement": "m", "velocity": "m/s", "acceleration": "m/s^2", "applied_force": "N",
             "reaction_force": "N", "stress": "Pa", "kinetic_energy": "J", "strain_energy": "J",
             "external_work": "J", "dissipated_energy": "J"}
    checks = [observable("independent full dynamic equilibrium", "1", "maximum nodal defect / peak load",
                         max(equilibrium), 1e-9)]
    gates = {"displacement": 1e-4, "velocity": 1e-4, "acceleration": 1e-3, "applied_force": 1e-12,
             "reaction_force": 1e-4, "stress": 1e-4, "kinetic_energy": 5e-5, "strain_energy": 5e-5,
             "external_work": 5e-5, "dissipated_energy": 5e-5}
    for key in reference:
        checks.append(observable(key, units[key], "max difference from DOP853 / peak reference magnitude",
                                 errors[-1][key], gates[key]))
        if key != "applied_force":
            checks.append(observable(key + " time refinement", "1", "fine error / coarse error",
                                     errors[-1][key] / errors[0][key], .40))

    emit(make_record(case="structural-transient-cantilever-" + ("rayleigh" if damped else "undamped"),
                     physics="Compact traction pulse and free ringdown of a skew two-material cantilever",
                     api="galerkin.structural_transient3d.solve_structural_transient_3d",
                     discretization="P1 tetrahedra and consistent mass with variable-step average-acceleration Newmark",
                     tool="scikit-fem", tool_discretization="P1 tetrahedra and face quadrature, full modal basis with DOP853",
                     matched=["same mesh, two isotropic materials, clamp, initial displacement and velocity",
                              "end and root tractions, out-of-phase body force, undamped or two-term Rayleigh damping"],
                     not_matched=["continuous forcing and adaptive eighth-order time integration in the reference",
                                  "endpoint loads and discrete work and damping in the product"],
                     analytical_acceptance="tests/galerkin/test_structural_transient3d.py", stopwatch=clock, observables=checks))
