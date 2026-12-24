# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The harmonic response on ten-node tetrahedra (gates O3 to O6, registered 2026-12-23 before the code).

- O3: at 0 Hz without damping the displacement is the static ten-node solution, 1e-9 (fixed and roller supports).
- O4: the undamped resonance read from the response is the first ten-node mode, 0.5 %, for a cantilever plate and a
  square plate one element thick with one clamped edge.
- O5: a standing P wave in a confined bar, u = T sin(k x) / (M k cos(k L)), an exact 3D solution: L2 order >= 2.7.
- O6: Rayleigh damping against the superposition of all modes of a small mesh, 1e-8.
"""
import numpy as np
import pytest

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d

ALUMINIUM = dict(youngs_modulus=70e9, poisson_ratio=0.33)


def held(mesh, axis, value, components=(0, 1, 2)):
    nodes = np.flatnonzero(np.abs(mesh.nodes[:, axis] - value) < 1e-12)
    return {(int(n), c): 0.0 for n in nodes for c in components}


def quadratic_box(size, cells):
    return QuadraticMesh3D(box_mesh(*size, *cells))


def test_o3_zero_frequency_is_the_static_solution():
    mesh = quadratic_box((0.1, 0.02, 0.005), (8, 2, 1))
    supports = {**held(mesh, 1, 0.0, (1,)), **held(mesh, 0, 0.0)}
    assert any(node >= mesh.linear_mesh.num_nodes for node, _ in supports)          # mid-edge nodes are held
    loads = dict(body_force_density=[1e3, -2e3, 3e4], traction={"z1": [0.0, 50.0, -1e3]})
    static = solve_elasticity_3d(mesh, **ALUMINIUM, prescribed_displacement=supports, **loads)
    harmonic = solve_structural_harmonic_3d(mesh, **ALUMINIUM, mass_density=2700.0, prescribed_displacement=supports,
                                            frequency=[0.0], **loads)
    for name in ("displacement", "stress", "reaction_force"):
        a, b = getattr(harmonic, name)[0], getattr(static, name)
        error = np.abs(a - b).max() / np.abs(b).max()
        print(f"O3 {name}: {error:.3g}")
        assert error <= 1e-9
    assert harmonic.displacement.shape == (1, mesh.num_nodes, 3) and np.all(harmonic.displacement.imag == 0)


def resonance(mesh, material, supports, tip, start):
    """The first undamped resonance (Hz): the zero of 1 / (tip deflection) under a uniform pressure."""
    def inverse(f):
        u = solve_structural_harmonic_3d(mesh, **material, mass_density=2700.0, prescribed_displacement=supports,
                                         frequency=np.atleast_1d(f), traction={"z1": [0.0, 0.0, -1e3]}).displacement
        return 1 / u[:, tip, 2].real
    grid = start * np.linspace(0.7, 1.3, 9)
    for _ in range(3):
        y = inverse(grid)
        i = int(np.flatnonzero(np.sign(y[:-1]) != np.sign(y[1:]))[0])
        a, b = grid[i] ** 2, grid[i + 1] ** 2
        root = np.sqrt(a - y[i] * (b - a) / (y[i + 1] - y[i]))
        width = (grid[i + 1] - grid[i]) / 40
        grid = np.array([root - width, root + width])
    return float(root)


@pytest.mark.parametrize("name, size, cells, estimate", [
    ("cantilever plate", (0.1, 0.02, 0.005), (20, 4, 1), 415.0),
    ("one element thick, one clamped edge", (0.1, 0.1, 0.002), (8, 8, 1), 170.0)])
def test_o4_the_resonance_is_the_first_mode(name, size, cells, estimate):
    mesh = quadratic_box(size, cells)
    supports = held(mesh, 0, 0.0)
    tip = int(np.argmin(np.linalg.norm(mesh.nodes - np.array(size), axis=1)))
    mode = float(solve_prestressed_modes_3d(mesh, **ALUMINIUM, mass_density=2700.0,
                                            prescribed_displacement=supports).frequency[0])
    found = resonance(mesh, ALUMINIUM, supports, tip, estimate)
    print(f"O4 {name}: response {found:.4f} Hz, mode {mode:.4f} Hz, {found / mode - 1:.2e}")
    assert abs(found / mode - 1) <= 0.005


def test_o4_statement_for_a_nearly_incompressible_plate():
    """Not a gate: how far one element through the thickness is off at Poisson's ratio 0.45 (printed)."""
    f = []
    for cells in ((8, 8, 1), (16, 16, 2)):
        mesh = quadratic_box((0.1, 0.1, 0.002), cells)
        f.append(float(solve_prestressed_modes_3d(mesh, youngs_modulus=70e9, poisson_ratio=0.45, mass_density=2700.0,
                                                  prescribed_displacement=held(mesh, 0, 0.0)).frequency[0]))
    print(f"O4 nu 0.45: {f[0]:.3f} Hz one element thick, {f[1]:.3f} Hz at half the size, {f[0] / f[1] - 1:.3%}")
    assert f[0] >= f[1] > 0                     # a finer nested mesh is never stiffer


def test_o5_a_standing_p_wave_converges_with_order_three():
    length, side, load = 1.0, 0.2, 1e6
    young, poisson, density = 200e9, 0.3, 7800.0
    modulus = young * (1 - poisson) / ((1 + poisson) * (1 - 2 * poisson))
    frequency = 3000.0
    k = 2 * np.pi * frequency * np.sqrt(density / modulus)
    from galerkin._quadratic_bulk3d import tet10_basis
    from galerkin.buckling3d import RULE14
    shape = tet10_basis(RULE14[0])[0]
    errors = []
    for n in (2, 4, 8):
        mesh = quadratic_box((length, side, side), (2 * n, max(1, n // 2), max(1, n // 2)))
        supports = held(mesh, 0, 0.0, (0,))
        for axis in (1, 2):
            for value in (0.0, side):
                supports |= held(mesh, axis, value, (axis,))
        u = solve_structural_harmonic_3d(mesh, youngs_modulus=young, poisson_ratio=poisson, mass_density=density,
                                         prescribed_displacement=supports, frequency=[frequency],
                                         traction={"x1": [load, 0.0, 0.0]}).displacement[0]
        x = np.einsum("qa,tai->tqi", RULE14[0], mesh.nodes[mesh.tets[:, :4]])[..., 0]
        exact = np.zeros((*x.shape, 3))
        exact[..., 0] = load * np.sin(k * x) / (modulus * k * np.cos(k * length))
        difference = np.einsum("qa,tai->tqi", shape, u[mesh.tets]) - exact
        volume = mesh.linear_mesh.volumes()
        errors.append(np.sqrt(np.einsum("t,q,tqi->", volume, RULE14[1], np.abs(difference) ** 2)
                              / np.einsum("t,q,tqi->", volume, RULE14[1], exact ** 2)))
    order = np.log2(errors[-2] / errors[-1])
    print(f"O5 k L = {k:.3f}, errors {errors}, order {order:.3f}")
    assert order >= 2.7


def test_o6_damping_is_the_superposition_of_all_modes():
    mesh = quadratic_box((0.1, 0.02, 0.02), (2, 1, 1))
    supports = held(mesh, 0, 0.0)
    material = dict(**ALUMINIUM, mass_density=2700.0, prescribed_displacement=supports)
    body = np.array([1e4, -2e4 + 3e3j, 5e4])
    alpha, beta = 200.0, 2e-6
    free = 3 * mesh.num_nodes - len(supports)
    modes = solve_prestressed_modes_3d(mesh, **material, mode_count=free)
    # the consistent load of a constant body force: -V/20 at a corner, V/5 at a mid-edge node
    force = np.zeros((mesh.num_nodes, 3), complex)
    volume = mesh.linear_mesh.volumes()
    np.add.at(force, mesh.tets, volume[:, None, None] * np.repeat([-1 / 20, 1 / 5], [4, 6])[None, :, None] * body)
    shapes = modes.mass_normalized_displacement
    participation = np.einsum("mni,ni->m", shapes, force)
    first = modes.frequency[0]
    frequency = first * np.array([0.0, 0.5, 1.0, 1.7])
    found = solve_structural_harmonic_3d(mesh, **material, frequency=frequency, body_force_density=body,
                                         mass_proportional_damping_coefficient=alpha,
                                         stiffness_proportional_damping_coefficient=beta).displacement
    w0 = 2 * np.pi * modes.frequency
    for f, u in zip(frequency, found):
        w = 2 * np.pi * f
        q = participation / (w0 ** 2 * (1 - 1j * w * beta) - w ** 2 - 1j * w * alpha)
        expected = np.einsum("m,mni->ni", q, shapes)
        error = np.abs(u - expected).max() / np.abs(expected).max()
        print(f"O6 {f:.1f} Hz: {error:.3g}")
        assert error <= 1e-8


def test_a_function_of_position_as_traction_is_refused():
    mesh = quadratic_box((0.1, 0.02, 0.02), (2, 1, 1))
    with pytest.raises(ValueError, match="give constant amplitudes"):
        solve_structural_harmonic_3d(mesh, **ALUMINIUM, mass_density=2700.0,
                                     prescribed_displacement=held(mesh, 0, 0.0), frequency=[1.0],
                                     traction={"x1": lambda points: points})
