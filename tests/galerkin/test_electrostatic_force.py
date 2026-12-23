# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Electrostatic forces by virtual work (galerkin.electrostatic_force): the registered gates A1 to A10, A13, A14.

The criteria were registered before the code; A6's numbers had been seen in an independent scikit-fem probe. The
references are closed forms, an image-charge series and, for the block A7, an independent scikit-fem solve on
corner-graded meshes (its two finest levels agree to 1.6e-7; criterion 1e-6). A11 is in
test_crosscheck_skfem_electrostatic_force.py. Every test prints what it measures.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

from electrostatic_force_cases import (CYLINDERS, SPHERES, block, comb, cylinder_curves, cylinders, grid, sphere_curves,
                                       spheres_3d, spheres_rz, surface_sum)
from galerkin import Mesh, annulus_mesh, box_mesh, rectangle_mesh
from galerkin.electrostatic_force import solve_electrostatic_force, solve_electrostatic_force_3d

# an independent scikit-fem P2 solve on meshes graded into the corners, 128 cells per segment: F/(eps0 V^2)
BLOCK = np.array([-0.447206751728, -0.795320216610])


def orders(errors):
    e = np.abs(np.asarray(errors))
    return np.log2(e[:-1]/e[1:])


def cylinder_force(n, P, curved=False, scale=1.0, volts=1.0, **options):
    m = cylinders(n, scale)
    return m, solve_electrostatic_force(
        m, relative_permittivity=1.0, conductors={"in": (m.boundary["inner"], volts)}, ground=m.boundary["outer"],
        element_order=P, curved_edges=cylinder_curves(scale) if curved else None, **options)


@pytest.mark.parametrize("P", [1, 2])
def test_a1_parallel_plates_are_exact(P):
    m = rectangle_mesh(2.0, 0.5, 6, 4)
    r = solve_electrostatic_force(m, relative_permittivity=2.5, conductors={"top": (m.boundary["top"], 3.0)},
                                  ground=m.boundary["bottom"], element_order=P)
    exact = -0.5*2.5*epsilon_0*(3.0/0.5)**2*2.0
    assert abs(r.force_per_depth["top"][1]/exact - 1) <= 1e-12
    assert r.force_per_depth["top"][0] == 0.0              # nothing normal to x moves
    assert r.units["force_per_depth"] == "N/m"


def test_a1_parallel_plates_are_exact_in_3d():
    m = box_mesh(2.0, 1.5, 0.5, 3, 3, 4)
    z = np.asarray(m.nodes)[:, 2]
    r = solve_electrostatic_force_3d(m, relative_permittivity=1.0, ground=np.flatnonzero(z == z.min()),
                                     conductors={"top": (np.flatnonzero(z == z.max()), 3.0)})
    assert abs(r.force["top"][2]/(-0.5*epsilon_0*36.0*3.0) - 1) <= 1e-12
    assert np.all(r.force["top"][:2] == 0.0)


@pytest.mark.parametrize("P", [1, 2])
def test_a2_force_is_the_derivative_of_the_discrete_energy(P):
    m, r = cylinder_force(4, P)
    phi = np.asarray(r.weight["in"])[:len(m.nodes), 0]
    if P == 2:                                              # a straight mesh moves its midpoints with its nodes
        full = np.concatenate([phi, phi[r.edges].mean(axis=1)])
        force = float(full @ np.asarray(r.applied_force_per_depth)[:, 0])
    else:
        force = r.force_per_depth["in"][0]

    def energy(t):
        moved = Mesh(np.asarray(m.nodes) + t*np.outer(phi, [1.0, 0.0]), m.triangles, m.boundary, m.boundary_edges)
        s = solve_electrostatic_force(moved, relative_permittivity=1.0, ground=m.boundary["outer"], element_order=P,
                                      conductors={"in": (m.boundary["inner"], 1.0)}).electrostatics
        return s.stored_energy_per_depth
    h = 1e-4
    up, down, here = energy(h), energy(-h), energy(0.0)
    fixed_voltage = (up - down)/(2*h)
    fixed_charge = -(here**2/up - here**2/down)/(2*h)       # W = Q^2/(2 C) with Q held, C = 2 W/V^2
    print(f"A2 P{P}: {fixed_voltage/force - 1:.2e} {fixed_charge/force - 1:.2e}")
    assert abs(fixed_voltage/force - 1) <= 1e-6 and abs(fixed_charge/force - 1) <= 1e-6


@pytest.mark.parametrize("axisymmetric", [False, True])
@pytest.mark.parametrize("P", [1, 2])
def test_a2_nodal_forces_are_derivatives_of_the_discrete_energy(P, axisymmetric):
    """One node moved along each axis, against the energy: the radial force holds the hoop term of the 2 pi r measure.
    Added after an independent review; the net axial force of A2 and A4 cannot see that term."""
    m = spheres_rz(4) if axisymmetric else cylinders(4)

    def solve(nodes):
        return solve_electrostatic_force(
            Mesh(nodes, m.triangles, m.boundary, m.boundary_edges), relative_permittivity=1.0, element_order=P,
            conductors={"in": (m.boundary["inner"], 1.0)}, ground=m.boundary["outer"],
            coordinate_system="axisymmetric" if axisymmetric else "cartesian")

    def energy(nodes):
        e = solve(nodes).electrostatics
        return e.stored_energy if axisymmetric else e.stored_energy_per_depth
    p = np.asarray(m.nodes)
    r = solve(p)
    f = np.asarray(r.applied_force if axisymmetric else r.applied_force_per_depth)
    ring = np.linalg.norm(p - [0, 0.8] if axisymmetric else p - [0.8, 0], axis=1)
    inner = np.asarray(m.boundary["inner"])
    surface = inner[np.argmax(p[inner, 0])]                          # on the conductor, away from the axis
    inside = np.flatnonzero((ring > 1.2) & (np.linalg.norm(p, axis=1) < 2.8) & (p[:, 0] > 0.5))[0]
    worst, scale = 0.0, np.max(np.abs(f))
    for node in (surface, inside):
        expected = f[node].copy()
        if P == 2:                                                    # its edges' midpoints move half as far
            expected += 0.5*f[len(p) + np.flatnonzero(np.any(r.edges == node, axis=1))].sum(axis=0)
        for k in (0, 1):
            step = np.zeros_like(p)
            step[node, k] = 1e-4
            difference = (energy(p + step) - energy(p - step))/2e-4
            worst = max(worst, abs(difference - expected[k])/scale)
    print(f"A2 nodal, axisymmetric {axisymmetric}, P{P}: {worst:.2e}")
    assert worst <= 1e-6


def test_a3_eccentric_cylinders():
    p1, p2 = [], []
    for n in (4, 8, 16):
        p1.append(cylinder_force(n, 1)[1].force_per_depth["in"][0]/epsilon_0/CYLINDERS - 1)
        p2.append(cylinder_force(n, 2, True)[1].force_per_depth["in"][0]/epsilon_0/CYLINDERS - 1)
    print("A3 P1", p1, orders(p1), "curved P2", p2, orders(p2))
    assert np.all(orders(p1) >= 1.8) and abs(p1[-1]) <= 1e-2
    assert np.all(orders(p2) >= 3.4) and abs(p2[-1]) <= 1e-4 and abs(p2[-1]) <= abs(p1[-1])/50


def test_a4_eccentric_spheres_axisymmetric():
    errors = {}
    for P in (1, 2):
        errors[P] = []
        for n in (4, 8, 16):
            m = spheres_rz(n)
            r = solve_electrostatic_force(m, relative_permittivity=1.0, ground=m.boundary["outer"], element_order=P,
                                          conductors={"in": (m.boundary["inner"], 1.0)},
                                          coordinate_system="axisymmetric",
                                          curved_edges=sphere_curves() if P == 2 else None)
            errors[P].append(r.force["in"][1]/epsilon_0/SPHERES - 1)
    print("A4 (r, z)", errors, orders(errors[1]), orders(errors[2]))
    assert np.all(orders(errors[1]) >= 1.8) and abs(errors[1][-1]) <= 1e-2
    assert np.all(orders(errors[2]) >= 3.4) and abs(errors[2][-1]) <= 1e-4
    assert abs(errors[2][-1]) <= abs(errors[1][-1])/50


def sphere_errors(levels):
    out = []
    for level, layers in levels:
        m, inner, outer = spheres_3d(level, layers)
        r = solve_electrostatic_force_3d(m, relative_permittivity=1.0, conductors={"in": (inner, 1.0)}, ground=outer)
        out.append(r.force["in"][0]/epsilon_0/SPHERES - 1)
    print("A4 3D", out, orders(out))
    return out


def test_a4_eccentric_spheres_3d():
    e = sphere_errors(((1, 4), (2, 8), (3, 16)))
    assert np.all(orders(e) >= 1.5) and abs(e[-1]) <= 0.03


@pytest.mark.slow
def test_a4_eccentric_spheres_3d_fine():
    e = sphere_errors(((2, 8), (3, 16), (4, 28)))
    assert np.all(orders(e) >= 1.5) and abs(e[-1]) <= 0.03


@pytest.mark.parametrize("axisymmetric", [False, True])
def test_a5_nodal_forces_give_the_pressure(axisymmetric):
    errors = []
    for n in (8, 16, 32):
        m = spheres_rz(n, offset=0.0) if axisymmetric else annulus_mesh(1.0, 3.0, n, 6*n)
        r = solve_electrostatic_force(m, relative_permittivity=1.0, conductors={"in": (m.boundary["inner"], 1.0)},
                                      ground=m.boundary["outer"],
                                      coordinate_system="axisymmetric" if axisymmetric else "cartesian")
        f = np.asarray(r.applied_force if axisymmetric else r.applied_force_per_depth)
        p, e = np.asarray(m.nodes), np.asarray(m.boundary_edges["inner"])
        length = np.linalg.norm(p[e[:, 1]] - p[e[:, 0]], axis=1)
        share = np.zeros(len(p))
        for i, j in ((0, 1), (1, 0)):                       # int N_i (2 pi r) ds
            np.add.at(share, e[:, i], length*(2*np.pi*(2*p[e[:, i], 0] + p[e[:, j], 0])/6 if axisymmetric else 0.5))
        on = np.asarray(m.boundary["inner"])
        field = 1.5 if axisymmetric else 1/np.log(3.0)      # |E(a)| for 1 V between radii 1 and 3
        radial = np.einsum("nd,nd->n", f[on], p[on])/share[on]
        if axisymmetric:                                    # a pole's ring has no radial load of its own
            radial = radial[np.abs(p[on, 0]) > 1e-12]
        errors.append(np.max(np.abs(radial/(0.5*epsilon_0*field**2) - 1)))
    print("A5", axisymmetric, errors, orders(errors))
    assert np.all(orders(errors) >= 0.9)


@pytest.mark.parametrize("thickness, order", [(0.5, 1/3), (0.0, 0.0)])
def test_a6_corner_order_of_the_one_layer_sum(thickness, order):
    """The limit published with the nodal forces: 1/3 at a 90 degree corner, none at a zero-thickness edge."""
    for P, levels in ((1, (8, 16, 32)), (2, (8, 16))):
        errors = []
        for n in levels:
            m, plate, ground = comb(thickness, n)
            r = solve_electrostatic_force(m, relative_permittivity=1.0, conductors={"plate": (plate, 1.0)}, ground=ground,
                                          element_order=P, components="x")
            near = plate[np.asarray(m.nodes)[plate, 0] > -4]
            errors.append(surface_sum(r, near, 0)/epsilon_0*2 - 1)
        print(f"A6 one layer, thickness {thickness}, P{P}", errors, orders(errors))
        assert abs(orders(errors)[-1] - order) <= 0.1


@pytest.mark.parametrize("thickness, least", [(0.5, 4/3), (0.0, 1.0)])
def test_a6_corner_does_not_slow_the_wide_weight(thickness, least):
    # the channel is 32 gaps long: cutting it at 16 leaves a floor of 1.7e-7, which hides the P2 order
    for P, levels in ((1, (2, 4, 8)), (2, (2, 4, 8))):
        errors = []
        for n in levels:
            m, plate, ground = comb(thickness, n, 16.0)
            r = solve_electrostatic_force(m, relative_permittivity=1.0, conductors={"plate": (plate, 1.0)}, ground=ground,
                                          element_order=P, components="x")
            errors.append(r.force_per_depth["plate"][0]/epsilon_0*2 - 1)
        print(f"A6 wide, thickness {thickness}, P{P}", errors, orders(errors))
        assert orders(errors)[-1] >= least and abs(errors[-1]) <= 1e-3


@pytest.mark.parametrize("P", [1, 2])
def test_a7_a14_block_pollution_order_and_two_widths(P):
    errors, gaps = [], []
    for n in (8, 16, 32):
        m, inner, outer = block(n)
        f = [solve_electrostatic_force(m, relative_permittivity=1.0, conductors={"block": (inner, 1.0)}, ground=outer,
                                       element_order=P, weight_band=band).force_per_depth["block"]/epsilon_0/BLOCK
             for band in ((0.25, 0.75), (0.1, 0.9))]
        errors.append(f[0] - 1)
        gaps.append(f[0] - f[1])
    errors, gaps = np.array(errors), np.abs(gaps)
    print(f"A7 P{P}", errors.tolist(), orders(errors).tolist(), "A14", gaps.tolist())
    assert np.all(np.abs(orders(errors)[-1] - 4/3) <= 0.2)
    assert np.all(np.diff(gaps, axis=0) < 0)


@pytest.mark.parametrize("P", [1, 2])
def test_a14_two_widths_on_the_cylinders(P):
    gaps = [abs(cylinder_force(n, P, P == 2)[1].force_per_depth["in"][0]
                - cylinder_force(n, P, P == 2, weight_band=(0.1, 0.9))[1].force_per_depth["in"][0])/epsilon_0
            for n in (4, 8, 16)]
    print(f"A14 cylinders P{P}", gaps)
    assert gaps[0] > gaps[1] > gaps[2]


def slab(P, touching=False):
    m = grid(np.linspace(-3, 3, 25), np.linspace(0, 0.5, 5), region=lambda x, y: x < 0, region_names=("air", "slab"))
    y = np.asarray(m.nodes)[:, 1]
    return solve_electrostatic_force(
        m, relative_permittivity={"air": 1.0, "slab": 4.0}, conductors={"top": (np.flatnonzero(y == 0.5), 2.0)},
        ground=np.flatnonzero(y == 0), bodies={"slab": "slab"}, components=None if touching else "x", element_order=P)


@pytest.mark.parametrize("P", [1, 2])
def test_a8_dielectric_slab_is_pulled_in_exactly(P):
    r = slab(P)
    assert abs(r.force_per_depth["slab"][0]/(0.5*epsilon_0*3.0*4.0/0.5) - 1) <= 1e-12
    assert np.isnan(r.force_per_depth["slab"][1])           # not asked for


def test_a9_nodal_forces_balance():
    cases = [cylinder_force(8, P)[1].applied_force_per_depth for P in (1, 2)]
    m, inner, outer = spheres_3d(1, 4)
    cases.append(solve_electrostatic_force_3d(m, relative_permittivity=1.0, conductors={"in": (inner, 1.0)},
                                              ground=outer).applied_force)
    for f in cases:
        assert np.all(np.abs(np.sum(f, axis=0)) <= 1e-12*np.sum(np.abs(f)))
    # axisymmetric: only the axial sum vanishes; a uniform radial motion stretches the rings and does work
    m = spheres_rz(8)
    f = np.asarray(solve_electrostatic_force(m, relative_permittivity=1.0, ground=m.boundary["outer"],
                                             conductors={"in": (m.boundary["inner"], 1.0)},
                                             coordinate_system="axisymmetric").applied_force)
    total, size = f.sum(axis=0), np.sum(np.abs(f), axis=0)
    print("A9 axisymmetric", total/size)
    assert abs(total[1]) <= 1e-12*size[1] and abs(total[0]) > 0.1*size[0]


@pytest.mark.parametrize("scale", [1e-9, 1e-6, 1e3])
@pytest.mark.parametrize("volts", [1e-3, 1e3])
def test_a10_units(scale, volts):
    for P in (1, 2):
        one = cylinder_force(6, P, P == 2)[1].force_per_depth["in"][0]
        r = cylinder_force(6, P, P == 2, scale, volts)[1]
        assert abs(r.force_per_depth["in"][0]*scale/volts**2/one - 1) <= 1e-10
    m, inner, outer = spheres_3d(1, 4)
    from galerkin.mesh3d import Mesh3D
    f = [solve_electrostatic_force_3d(Mesh3D(np.asarray(m.nodes)*s, m.tets), relative_permittivity=1.0, ground=outer,
                                      conductors={"in": (inner, v)}).force["in"][0]/v**2
         for s, v in ((1.0, 1.0), (scale, volts))]
    assert abs(f[1]/f[0] - 1) <= 1e-10


def test_a13_one_element_layer_is_refused():
    for layers, ok in ((1, False), (2, True)):
        m = rectangle_mesh(2.0, 0.5, 6, layers)
        call = lambda: solve_electrostatic_force(                               # noqa: E731
            m, relative_permittivity=1.0, conductors={"top": (m.boundary["top"], 1.0)}, ground=m.boundary["bottom"])
        if ok:
            assert call().weight_layers["top"].tolist() == [0, 2]
        else:
            with pytest.raises(ValueError, match="'top' along y needs at least two element layers"):
                call()
    m = box_mesh(1.0, 1.0, 1.0, 2, 2, 1)
    z = np.asarray(m.nodes)[:, 2]
    with pytest.raises(ValueError, match="'top' along z needs at least two element layers"):
        solve_electrostatic_force_3d(m, relative_permittivity=1.0, conductors={"top": (np.flatnonzero(z > .5), 1.0)},
                                     ground=np.flatnonzero(z < .5))


def test_a13_touching_surfaces_are_refused():
    with pytest.raises(ValueError, match="'slab' along y is not defined"):
        slab(1, touching=True)
    m, plate, ground = comb(0.5, 4)                          # the plate runs out of the model through x = -8
    r = solve_electrostatic_force(m, relative_permittivity=1.0, conductors={"plate": (plate, 1.0)}, ground=ground,
                                  components="x")
    assert r.weight_layers["plate"][0] >= 2


def test_inputs_are_checked():
    m = rectangle_mesh(1.0, 1.0, 4, 4)
    good = dict(relative_permittivity=1.0, conductors={"top": (m.boundary["top"], 1.0)}, ground=m.boundary["bottom"])
    for change, message in ((dict(bodies={"b": "nothing"}), "neither a conductor nor a mesh region"),
                            (dict(bodies={}), "bodies must map"), (dict(components="z"), "components must be chosen"),
                            (dict(weight_band=(0.8, 0.2)), "0 < low < high < 1"),
                            (dict(relative_permittivity=1.0 + 0.1j), "real relative_permittivity"),
                            (dict(conductors={0: 1.0}), "conductors must map names")):
        with pytest.raises(ValueError, match=message):
            solve_electrostatic_force(m, **{**good, **change})
    with pytest.raises(TypeError):
        solve_electrostatic_force(m, **{**good, "relative_permittivity": "2"})
