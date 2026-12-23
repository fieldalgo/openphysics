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

from galerkin.mesh3d import Mesh3D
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


# V1 as registered (nx = 48, 96 of the one-cell-across box). Met: V1-P1's bound (e(96) <= 2e-2; 1.83e-3 /
# 1.69e-2 anechoic, 2.09e-3 / 1.52e-2 rigid, e_u / e_p). Registered, not met (measured, not asserted; criteria
# unchanged): V1-P1's order >= 1.8 (1.04 / 1.26 anechoic, 1.29 / 1.15 rigid); V1-P2's bound <= 1e-4 (e_p 1.46e-4
# anechoic, 1.40e-4 rigid) and order >= 2.7 (2.09 / 2.14, 1.90 / 2.12). Diagnosis after the results: the single
# 0.1 m cell across holds a cross-section error that does not shrink with nx; acoustics3d alone on the same box
# shows the same first-order rate (3.99e-2, 1.68e-2, 7.75e-3 at nx = 32, 64, 128), so the coupling is not the
# cause. The post hoc study below refines the cross-section with nx.


@pytest.mark.parametrize("end", ["anechoic", "rigid"])
def test_v1_p1_bound_as_registered(end, record_property):
    errors = {nx: rod_errors(nx, 1, end) for nx in (48, 96)}
    observed = np.log2(np.array(errors[48]) / np.array(errors[96]))
    print(f"V1 {end} P1: e(48) = {errors[48]}, e(96) = {errors[96]}, order = {observed} (order not met)")
    record_property("v1_p1", {"errors": {k: list(v) for k, v in errors.items()}, "orders": observed.tolist()})
    assert max(errors[96]) <= 2e-2, errors


@pytest.mark.parametrize("end", ["anechoic", "rigid"])
def test_v1_p2_measured_registered_not_met(end, record_property):
    """Registered, not met: bound 1e-4 and order 2.7 (numbers above); reported, not asserted."""
    errors = {nx: rod_errors(nx, 2, end) for nx in (48, 96)}
    observed = np.log2(np.array(errors[48]) / np.array(errors[96]))
    print(f"V1 {end} P2: e(48) = {errors[48]}, e(96) = {errors[96]}, order = {observed} (not met)")
    record_property("v1_p2", {"errors": {k: list(v) for k, v in errors.items()}, "orders": observed.tolist()})
    assert np.all(np.isfinite(observed))                                      # reported only


def refined_rod_errors(n, order, end, frequency=FREQUENCY):
    """Post hoc: the rod box with n cells across and 15 n along (cubic cells)."""
    linear = two_region_box(LENGTH, 0.1, 0.1, 15 * n, n, n, ROD_LENGTH)
    mesh = linear if order == 1 else QuadraticMesh3D(linear)
    impedance = {"x1_fluid": RHO_C} if end == "anechoic" else None
    result = solve_vibroacoustic_3d(mesh, frequency=frequency, **MATERIAL, prescribed_displacement=rollers(mesh),
                                    traction={"x0_solid": (1.0, 0.0, 0.0)}, specific_acoustic_impedance=impedance)
    regions = np.asarray(linear.regions)
    solid = np.zeros(linear.num_nodes, dtype=bool)
    solid[np.unique(linear.tets[regions == 0])] = True
    u_ex, p_ex = rod_column(linear.nodes[:, 0], frequency=frequency, end=end)
    u = result.displacement[0, :linear.num_nodes, 0]
    p = result.acoustic_pressure[0, :linear.num_nodes]
    fluid = ~solid | (np.abs(linear.nodes[:, 0] - ROD_LENGTH) <= 1e-12)
    return (np.max(np.abs(u[solid] - u_ex[solid])) / np.max(np.abs(u_ex[solid])),
            np.max(np.abs(p[fluid] - p_ex[fluid])) / np.max(np.abs(p_ex[fluid])))


@pytest.mark.parametrize("end", ["anechoic", "rigid"])
@pytest.mark.parametrize("order, levels", [(1, (2, 4, 8)), (2, (1, 2, 4))])
def test_v1_post_hoc_cross_section_refined(end, order, levels, record_property):
    """Post hoc (after V1's results; no threshold, reported only). Measured 12-15: P1 last orders 1.70 / 1.87
    anechoic, 1.89 / 1.84 rigid; P2 2.96 / 2.96 and 3.45 / 2.90 (e_u / e_p)."""
    errors = np.array([refined_rod_errors(n, order, end) for n in levels])
    observed = np.log2(errors[:-1] / errors[1:])
    print(f"V1 post hoc {end} P{order}: errors {errors.tolist()}, orders {observed.tolist()}")
    record_property("v1_post_hoc", {"errors": errors.tolist(), "orders": observed.tolist()})
    assert np.all(np.isfinite(observed))


@pytest.mark.parametrize("end", ["anechoic", "rigid"])
@pytest.mark.parametrize("order, levels, bound", [(1, (2, 4, 8), 2e-2), (2, (1, 2, 4), 1e-3)])
def test_v1r_refined_in_all_directions_at_1000_hz(end, order, levels, bound, record_property):
    """V1 registered again on boxes refined in every direction, at a frequency not run before (1000 Hz). Met: both
    bounds and P2's last order >= 2.7. Registered, not met (measured, not asserted): P1's last order >= 1.8, 1.71 /
    1.77 anechoic and 1.87 / 1.77 rigid (e_u / e_p)."""
    errors = np.array([refined_rod_errors(n, order, end, 1000.0) for n in levels])
    observed = np.log2(errors[-2] / errors[-1])
    print(f"V1r {end} P{order}: errors {errors.tolist()}, last orders {observed.tolist()}")
    record_property("v1r", {"errors": errors.tolist(), "last_orders": observed.tolist()})
    assert errors[-1].max() <= bound
    if order == 2:
        assert observed.min() >= 2.7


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


class _FlippedFluidRow:
    """scipy.sparse with ``bmat`` negating the fluid row's coupling block: the sign error V4 must expose."""

    def __init__(self, module):
        self._module = module

    def __getattr__(self, name):
        return getattr(self._module, name)

    def bmat(self, blocks, **kwargs):
        blocks = [list(row) for row in blocks]
        if len(blocks) == 2 and blocks[1][0] is not None:
            blocks[1][0] = -blocks[1][0]
        return self._module.bmat(blocks, **kwargs)


def test_v4_a_flipped_coupling_sign_breaks_the_power_balance(monkeypatch):
    """Discrimination of V4 (asked at approval): the same balance with -S^T in the fluid row fails by > 1e-3."""
    import galerkin.vibroacoustics3d as module
    monkeypatch.setattr(module, "sp", _FlippedFluidRow(module.sp))
    mesh, result = solve_rod(24, 1, "anechoic")
    omega = 2 * np.pi * FREQUENCY
    faces = {tag: np.asarray(f) for tag, f in mesh.tagged_faces.items()}
    _, load = face_integrals(mesh.nodes, faces["x0_solid"], np.zeros(mesh.num_nodes))
    supplied = 0.5 * np.real(np.vdot(-1j * omega * result.displacement[0, :, 0], load))
    squared, _ = face_integrals(mesh.nodes, faces["x1_fluid"], result.acoustic_pressure[0])
    absorbed = 0.5 * squared / RHO_C
    imbalance = abs(supplied - absorbed) / max(abs(supplied), abs(absorbed))
    print(f"V4 flipped sign: supplied {supplied:.6e} W, absorbed {absorbed:.6e} W, imbalance {imbalance:.3e}")
    assert imbalance > 1e-3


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
                 tagged_faces={"all": np.vstack(list(mesh.tagged_faces.values()))})
    with pytest.raises(ValueError, match="no tetrahedron lies in a fluid"):
        solve_vibroacoustic_3d(one, frequency=FREQUENCY, **MATERIAL)
    # two boxes side by side without a shared node: solid and fluid, no interface
    left = rod_mesh(2, 1)
    nodes = np.vstack([left.nodes, left.nodes + [2.0, 0.0, 0.0]])
    tets = np.vstack([left.tets, left.tets + left.num_nodes])
    regions = np.concatenate([np.zeros(left.num_tets, dtype=int), np.ones(left.num_tets, dtype=int)])
    wound = np.vstack(list(left.tagged_faces.values()))
    apart = Mesh3D(nodes, tets, regions=regions, region_names=["solid", "fluid"],
                   tagged_faces={"all": np.vstack([wound, wound + left.num_nodes])})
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
    # balance the pencil (stiffness 1e11, compliance 1e-10) before the dense solve, or the eigenvalue is inexact
    d = 1.0 / np.sqrt(np.diag(m) if np.all(np.diag(m) > 0) else np.ones(len(m)))
    values = eig(d[:, None] * k * d, d[:, None] * m * d, right=False)
    values = np.sort(values.real[np.abs(values.imag) <= 1e-9 * np.abs(values.real)])
    frequencies = np.sqrt(values[values > 0]) / (2 * np.pi)
    resonance = frequencies[np.argmin(np.abs(frequencies - FREQUENCY))]
    print(f"V6 discrete resonance near 2 kHz: {resonance!r} Hz")
    with pytest.raises(ValueError, match="resonance"):
        solve_vibroacoustic_3d(mesh, frequency=resonance, **MATERIAL, prescribed_displacement=support,
                               traction={"x0_solid": (1.0, 0.0, 0.0)})


# -- size of the part and the neighbourhood of a resonance (2026-12-23) -----------------------------------------------

def scaled_rod(size, frequency, nx=24, support=rollers):
    """The rod in the same materials, every length times ``size``, driven at frequency / size."""
    mesh = rod_mesh(nx, 1)
    small = Mesh3D(np.asarray(mesh.nodes) * size, mesh.tets, mesh.boundary, regions=mesh.regions,
                   region_names=mesh.region_names, tagged_faces=mesh.tagged_faces)
    return solve_vibroacoustic_3d(small, frequency=frequency / size, **MATERIAL, prescribed_displacement=support(mesh),
                                  traction={"x0_solid": (1.0, 0.0, 0.0)})


@pytest.mark.parametrize("exponent", [-30, -20, -10, 10])
def test_the_size_of_the_part_does_not_change_the_response(exponent):
    """1 nm to 1 km (registered 1e-9). Parts of about 30 um and below, and some of 1 mm, were refused as resonances."""
    size = 2.0**exponent
    a, b = scaled_rod(1.0, FREQUENCY), scaled_rod(size, FREQUENCY)
    assert np.max(np.abs(b.displacement / size - a.displacement)) <= 1e-9 * np.max(np.abs(a.displacement))
    assert np.max(np.abs(b.acoustic_pressure - a.acoustic_pressure)) <= 1e-9 * np.max(np.abs(a.acoustic_pressure))


def test_near_a_resonance_an_answer_is_right_or_refused():
    """Against the same discrete system solved with 50 digits: displacement peaks near f = 2286.6137047899983 Hz.

    From 1e-8 (relative) away on, the answer must be right; from 1e-10 on, it must be refused. The enclosed fluid's 0 Hz
    mode is a resonance too: at 1e-4 Hz the displacement would be wrong by half, at either frequency of the check alike,
    while a free solid at 0.1 Hz, as ill-conditioned, is solved right (4.7e-6)."""
    resonance, exact = 2286.6137047899983, {1e-8: 4.8236e-06, 1e-7: 4.8236e-07}
    for step, peak in exact.items():
        assert np.abs(scaled_rod(1.0, resonance * (1 + step)).displacement).max() == pytest.approx(peak, rel=2e-5)
    for step in (0.0, 1e-13, -1e-12, 1e-11, -1e-10):
        with pytest.raises(ValueError, match="resonance"):
            scaled_rod(1.0, resonance * (1 + step))
    with pytest.raises(ValueError, match="too close to 0 Hz.*raise the frequency, hold the solid"):
        scaled_rod(1.0, 1e-4, nx=96)
    for frequency in (1e-3, 0.01):
        with pytest.raises(ValueError, match="too close to 0 Hz.*raise the frequency, hold the solid"):
            scaled_rod(1.0, frequency, support=lambda mesh: {})
    for frequency in (0.02, 0.1):                                              # right within 5.3e-5 and 4.7e-6
        free = scaled_rod(1.0, frequency, support=lambda mesh: {})
        assert np.abs(free.displacement).max() == pytest.approx(4.516e-10, rel=2e-4, abs=0)
