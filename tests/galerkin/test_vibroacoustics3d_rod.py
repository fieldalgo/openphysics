# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Coupled rod and fluid column against the exact 1D answer; power balance; refusals.

An aluminium rod (0 < x < 0.5 m, lateral rollers, so a uniaxial-strain bar with the constrained modulus)
driven by a 1 Pa traction at x = 0 and loaded at x = 0.5 m by a 1 m water column ending in an anechoic
impedance rho c (a) or a rigid wall (b), at 2000 Hz. The box is 0.1 m square with one cell across, so every
node lies on a lateral face. Errors are max-norm over vertices, relative to the exact amplitude.
"""
import numpy as np
import pytest
from scipy.linalg import eig

from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.vibroacoustics3d import _operators, solve_vibroacoustic_3d
from vibroacoustics3d_cases import ALUMINIUM, ROD_LENGTH, WATER, rod_column, two_region_box

FREQUENCY = 2000.0
LENGTH = 1.5
MATERIAL = dict(solid_region_names=["solid"],
                mass_density={"solid": ALUMINIUM["mass_density"], "fluid": WATER["mass_density"]},
                youngs_modulus=ALUMINIUM["youngs_modulus"], poisson_ratio=ALUMINIUM["poisson_ratio"],
                speed_of_sound=WATER["speed_of_sound"])
RHO_C = WATER["mass_density"] * WATER["speed_of_sound"]


def rod_mesh(nx, order):
    mesh = two_region_box(LENGTH, 0.1, 0.1, nx, 1, 1, ROD_LENGTH)
    return mesh if order == 1 else QuadraticMesh3D(mesh)


def linear_of(mesh):
    return mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh


def rollers(mesh):
    """u_y = u_z = 0 on every node of a solid tetrahedron."""
    nodes = np.unique(mesh.tets[np.asarray(linear_of(mesh).regions) == 0])
    return {(int(node), axis): 0.0 for node in nodes for axis in (1, 2)}


def solve_rod(nx, order, end, frequency=FREQUENCY):
    mesh = rod_mesh(nx, order)
    impedance = {"x1_fluid": RHO_C} if end == "anechoic" else None
    result = solve_vibroacoustic_3d(mesh, frequency=frequency, **MATERIAL, prescribed_displacement=rollers(mesh),
                                    traction={"x0_solid": (1.0, 0.0, 0.0)}, specific_acoustic_impedance=impedance)
    return mesh, result


def rod_errors(nx, order, end):
    mesh, result = solve_rod(nx, order, end)
    linear = linear_of(mesh)
    x = linear.nodes[:, 0]
    regions = np.asarray(linear.regions)
    solid = np.zeros(linear.num_nodes, dtype=bool)
    solid[np.unique(linear.tets[regions == 0])] = True
    fluid = np.zeros(linear.num_nodes, dtype=bool)
    fluid[np.unique(linear.tets[regions == 1])] = True
    u_ex, p_ex = rod_column(x, frequency=FREQUENCY, end=end)
    u = result.displacement[0, :linear.num_nodes, 0]
    p = result.acoustic_pressure[0, :linear.num_nodes]
    e_u = np.max(np.abs(u[solid] - u_ex[solid])) / np.max(np.abs(u_ex[solid]))
    e_p = np.max(np.abs(p[fluid] - p_ex[fluid])) / np.max(np.abs(p_ex[fluid]))
    return e_u, e_p


@pytest.mark.parametrize("end", ["anechoic", "rigid"])
@pytest.mark.parametrize("order, bound, min_order", [(1, 2e-2, 1.8), (2, 1e-4, 2.7)])
def test_v1_rod_column_converges_to_the_exact_answer(end, order, bound, min_order):
    errors = {nx: rod_errors(nx, order, end) for nx in (48, 96)}
    observed = np.log2(np.array(errors[48]) / np.array(errors[96]))
    print(f"V1 {end} P{order}: e(48) = {errors[48]}, e(96) = {errors[96]}, order = {observed}")
    assert max(errors[96]) <= bound, errors
    assert np.all(observed >= min_order), observed


def _p2_face_shape(points):
    lam = points
    return np.concatenate([lam * (2 * lam - 1), 4 * np.stack([lam[:, 0] * lam[:, 1], lam[:, 1] * lam[:, 2],
                                                             lam[:, 2] * lam[:, 0]], axis=1)], axis=1)


# Strang-Fix 6-point rule, exact to degree 4 on a triangle: barycentric points and weights summing to 1
_A, _B = 0.816847572980459, 0.091576213509771
_C, _D = 0.108103018168070, 0.445948490915965
_POINTS = np.array([[_A, _B, _B], [_B, _A, _B], [_B, _B, _A], [_C, _D, _D], [_D, _C, _D], [_D, _D, _C]])
_WEIGHTS = np.array([0.109951743655322] * 3 + [0.223381589678011] * 3)


def face_integrals(nodes, faces, values):
    """(int |value|^2 dS, nodal load int N_i dS per node) over faces (F, 3 or 6) with nodal values (N,)."""
    p = nodes[faces[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    shape = _POINTS if faces.shape[1] == 3 else _p2_face_shape(_POINTS)
    at_points = values[faces] @ shape.T                                        # (F, Q)
    squared = float(np.sum(area[:, None] * _WEIGHTS[None, :] * np.abs(at_points) ** 2))
    load = np.zeros(len(nodes))
    np.add.at(load, faces, area[:, None] * (shape.T @ _WEIGHTS)[None, :])
    return squared, load


@pytest.mark.parametrize("order", [1, 2])
def test_v4_power_balance_of_the_anechoic_column(order):
    mesh, result = solve_rod(24, order, "anechoic")
    omega = 2 * np.pi * FREQUENCY
    faces = {tag: np.asarray(f) for tag, f in mesh.tagged_faces.items()}
    _, load = face_integrals(mesh.nodes, faces["x0_solid"], np.zeros(mesh.num_nodes))
    force_x = load * 1.0                                                        # traction (1, 0, 0) Pa
    velocity_x = -1j * omega * result.displacement[0, :, 0]
    supplied = 0.5 * np.real(np.vdot(velocity_x, force_x))
    squared, _ = face_integrals(mesh.nodes, faces["x1_fluid"], result.acoustic_pressure[0])
    absorbed = 0.5 * squared / RHO_C
    print(f"V4 rod P{order}: supplied {supplied:.12e} W, absorbed {absorbed:.12e} W")
    assert supplied > 0
    assert abs(supplied - absorbed) <= 1e-9 * supplied


# V6 ---------------------------------------------------------------------------------------------------------


def small_mesh():
    return rod_mesh(6, 1)


def test_v6_a_tag_on_both_media_is_refused():
    mesh = small_mesh()
    from galerkin.mesh3d import Mesh3D
    tags = dict(mesh.tagged_faces)
    tags["y0_both"] = np.vstack([tags.pop("y0_solid"), tags.pop("y0_fluid")])
    both = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names), tagged_faces=tags)
    with pytest.raises(ValueError, match="entirely on fluid"):
        solve_vibroacoustic_3d(both, frequency=FREQUENCY, **MATERIAL, specific_acoustic_impedance={"y0_both": RHO_C})
    with pytest.raises(ValueError, match="entirely on solid"):
        solve_vibroacoustic_3d(both, frequency=FREQUENCY, **MATERIAL, traction={"y0_both": (1.0, 0.0, 0.0)})


def test_v6_conditions_on_the_wrong_medium_are_refused():
    mesh = small_mesh()
    with pytest.raises(ValueError, match="entirely on solid"):
        solve_vibroacoustic_3d(mesh, frequency=FREQUENCY, **MATERIAL, traction={"x1_fluid": (1.0, 0.0, 0.0)})
    for name in ("prescribed_acoustic_pressure", "outward_normal_velocity", "specific_acoustic_impedance"):
        with pytest.raises(ValueError, match="entirely on fluid"):
            solve_vibroacoustic_3d(mesh, frequency=FREQUENCY, **MATERIAL, **{name: {"x0_solid": 1.0}})
    fluid_node = int(np.flatnonzero(mesh.nodes[:, 0] > 1.0)[0])
    with pytest.raises(ValueError, match="no solid tetrahedron"):
        solve_vibroacoustic_3d(mesh, frequency=FREQUENCY, **MATERIAL, prescribed_displacement={(fluid_node, 0): 0.0})
    with pytest.raises(ValueError, match="zero prescribed displacement"):
        solve_vibroacoustic_3d(mesh, frequency=FREQUENCY, **MATERIAL, prescribed_displacement={(0, 0): 1e-6})


def test_v6_region_names_are_checked():
    mesh = small_mesh()
    material = dict(MATERIAL)
    for names, match in ((["steel"], "unknown regions"), (["solid", "fluid"], "no tetrahedron lies in a fluid"),
                         ([], "one or more")):
        material["solid_region_names"] = names
        with pytest.raises(ValueError, match=match):
            solve_vibroacoustic_3d(mesh, frequency=FREQUENCY, **material)
    material["solid_region_names"] = ["fluid"]
    material["youngs_modulus"] = {"solid": 1e9}
    with pytest.raises(ValueError, match="exactly the solid regions"):
        solve_vibroacoustic_3d(mesh, frequency=FREQUENCY, **material)


def test_v6_meshes_without_both_media_or_an_interface_are_refused():
    from galerkin.mesh3d import Mesh3D
    mesh = small_mesh()
    regions = np.zeros(mesh.num_tets, dtype=int)
    one = Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=["solid", "fluid"],
                 tagged_faces={"all": mesh.boundary_faces()})
    with pytest.raises(ValueError, match="no tetrahedron lies in a fluid"):
        solve_vibroacoustic_3d(one, frequency=FREQUENCY, **MATERIAL)
    # two boxes side by side without a shared node: solid and fluid, no interface
    left = rod_mesh(2, 1)
    nodes = np.vstack([left.nodes, left.nodes + [2.0, 0.0, 0.0]])
    tets = np.vstack([left.tets, left.tets + left.num_nodes])
    regions = np.concatenate([np.zeros(left.num_tets, dtype=int), np.ones(left.num_tets, dtype=int)])
    apart = Mesh3D(nodes, tets, regions=regions, region_names=["solid", "fluid"],
                   tagged_faces={"all": np.vstack([left.boundary_faces(), left.boundary_faces() + left.num_nodes])})
    with pytest.raises(ValueError, match="no interface"):
        solve_vibroacoustic_3d(apart, frequency=FREQUENCY, **MATERIAL)


def test_v6_nonpositive_frequency_is_refused():
    mesh = small_mesh()
    for frequency in (0.0, -10.0, [100.0, 0.0]):
        with pytest.raises(ValueError, match="positive"):
            solve_vibroacoustic_3d(mesh, frequency=frequency, **MATERIAL)


def test_v6_an_undamped_coupled_resonance_is_refused():
    mesh = rod_mesh(24, 1)
    support = rollers(mesh)
    ops = _operators(mesh, MATERIAL["solid_region_names"], MATERIAL["mass_density"], MATERIAL["youngs_modulus"],
                     MATERIAL["poisson_ratio"], MATERIAL["speed_of_sound"])
    fixed = np.array(sorted(3 * node + axis for node, axis in support))
    u_free = np.setdiff1d(np.flatnonzero(np.repeat(ops["solid_nodes"], 3)), fixed)
    p_free = np.flatnonzero(ops["fluid_nodes"])
    s = ops["coupling"][u_free][:, p_free].toarray()
    k = np.block([[ops["k_s"][u_free][:, u_free].toarray(), -s],
                  [np.zeros((p_free.size, u_free.size)), ops["k_f"][p_free][:, p_free].toarray()]])
    m = np.block([[ops["m_s"][u_free][:, u_free].toarray(), np.zeros((u_free.size, p_free.size))],
                  [s.T, ops["m_f"][p_free][:, p_free].toarray()]])
    values = eig(k, m, right=False)
    values = np.sort(values.real[np.abs(values.imag) <= 1e-9 * np.abs(values.real)])
    frequencies = np.sqrt(values[values > 0]) / (2 * np.pi)
    resonance = frequencies[np.argmin(np.abs(frequencies - FREQUENCY))]
    print(f"V6 discrete resonance near 2 kHz: {resonance!r} Hz")
    with pytest.raises(ValueError, match="resonance"):
        solve_vibroacoustic_3d(mesh, frequency=resonance, **MATERIAL, prescribed_displacement=support,
                               traction={"x0_solid": (1.0, 0.0, 0.0)})
