# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Submodels of 3D elasticity and steady heat: the registered gates B1 to B9.

The reference with a known limit is a circular hole in a plate under tension (plane strain, u_z = 0). When the global model does not
know the hole, the cut at radius rc carries the displacement of the plate without it, and the stress at the hole tends to a closed form
that depends on rc (Airy functions r^2, r^4, r^-2 and 1 times cos 2 theta, and the axisymmetric part).
"""
import warnings

import numpy as np
import pytest

import cyclic_cases as C
from galerkin.anisotropic_material import isotropic_elasticity_tensor
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.slender_solid3d import LinearTetrahedraLockingWarning
from galerkin.submodel3d import (SubmodelCutWarning, compare_submodel_stress_3d, solve_submodel_elasticity_3d,
                                 solve_submodel_steady_heat_3d)
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

E, NU = 1.0, 0.3
ELASTIC = dict(youngs_modulus=E, poisson_ratio=NU)
THICK = 0.2


# ---- the closed form ------------------------------------------------------------------------------------------------

def airy_stress(r):
    """(radial, hoop, shear) of r^2, r^4, r^-2 and 1 times cos 2 theta (shear: sin 2 theta)."""
    return np.array([[-2, 0, -6 * r ** -4, -4 * r ** -2], [2, 12 * r ** 2, 6 * r ** -4, 0], [2, 6 * r ** 2, -6 * r ** -4, -2 * r ** -2]])


def missing_hole(rc):
    """(stress factor at the hole of radius 1, relative traction difference on the cut at rc) under unit tension."""
    kappa = 3 - 4 * NU
    motion = np.array([[-2 * rc, (kappa - 3) * rc ** 3, 2 * rc ** -3, (kappa + 1) / rc],
                       [2 * rc, (kappa + 3) * rc ** 3, 2 * rc ** -3, -(kappa - 1) / rc]])
    far = np.array([-0.25, 0, 0, 0])
    c = np.linalg.solve(np.vstack([airy_stress(1.0)[[0, 2]], motion]), np.concatenate([[0, 0], motion @ far]))
    p, q = np.linalg.solve([[1, 1], [(kappa - 1) / 2 * rc, -1 / rc]], [0, (kappa - 1) / 4 * rc])
    local, plate, mean = airy_stress(rc) @ c, airy_stress(rc) @ far, p + q / rc ** 2
    difference = 2 * (mean - 0.5) ** 2 + (local[0] - plate[0]) ** 2 + (local[2] - plate[2]) ** 2
    return p - q - (airy_stress(1.0) @ c)[1], np.sqrt(difference / (2 * mean ** 2 + local[0] ** 2 + local[2] ** 2))


def test_the_closed_forms_are_the_registered_ones():
    for rc, factor, difference in ((1.5, 1.63761, 1.54250), (3.0, 2.29542, 0.46975), (5.0, 2.67815, 0.17853)):
        np.testing.assert_allclose(missing_hole(rc), (factor, difference), atol=6e-6)
    assert abs(missing_hole(1e4)[0] - 3) < 1e-6
    assert abs(missing_hole(5.0)[0] / missing_hole(5.5)[0] - 1) == pytest.approx(0.0179, abs=1e-4)


def kirsch(points, normals):
    """Traction of the plate with a hole of radius 1 in an infinite plate under unit tension along x."""
    r, theta = np.hypot(points[:, 0], points[:, 1]), np.arctan2(points[:, 1], points[:, 0])
    q, two = r ** -2, 2 * theta
    radial = 0.5 * (1 - q) + 0.5 * (1 - 4 * q + 3 * q * q) * np.cos(two)
    hoop = 0.5 * (1 + q) - 0.5 * (1 + 3 * q * q) * np.cos(two)
    shear = -0.5 * (1 + 2 * q - 3 * q * q) * np.sin(two)
    c, s = np.cos(theta), np.sin(theta)
    stress = np.zeros((len(points), 3, 3))
    stress[:, 0, 0] = radial * c * c + hoop * s * s - 2 * shear * s * c
    stress[:, 1, 1] = radial * s * s + hoop * c * c + 2 * shear * s * c
    stress[:, 0, 1] = stress[:, 1, 0] = (radial - hoop) * s * c + shear * (c * c - s * s)
    stress[:, 2, 2] = NU * (stress[:, 0, 0] + stress[:, 1, 1])
    return np.einsum("nij,nj->ni", stress, normals)


# ---- meshes ---------------------------------------------------------------------------------------------------------

def quarter(outer, radial, angular):
    """A quarter of the plate from the hole to ``outer``, radii in geometric steps; the outer cylinder is the face "rim"."""
    return C.Wheel(4, np.geomspace(1.0, outer, radial + 1), angular, [0.0, THICK]).sector


def symmetric(mesh):
    held = {(n, 2): 0.0 for n in range(mesh.num_nodes)}
    held.update({(int(n), 1): 0.0 for n in np.flatnonzero(np.abs(mesh.nodes[:, 1]) < 1e-9)})
    held.update({(int(n), 0): 0.0 for n in np.flatnonzero(np.abs(mesh.nodes[:, 0]) < 1e-9)})
    return held


def hoop_at_the_hole(result):
    """Mean stress sigma_xx of the tetrahedra at the point (0, 1) of the hole."""
    mesh = result.stress_field.mesh
    top = np.flatnonzero((np.abs(mesh.nodes[:, 0]) < 1e-9) & (np.abs(mesh.nodes[:, 1] - 1) < 1e-9))
    tet, corner = np.nonzero(np.isin(mesh.tets, top))
    return result.stress_field.stress_at(tet, np.eye(4)[corner])[:, 0, 0].mean()


def quiet(solve, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", SubmodelCutWarning)
        return solve(*args, **kwargs)


@pytest.fixture(scope="module")
def plate():
    """The global model without the hole: a box under uniform tension, which quadratic elements represent exactly."""
    mesh = QuadraticMesh3D(box_mesh(6.0, 6.0, THICK, 4, 4, 1))
    held = {(n, 2): 0.0 for n in range(mesh.num_nodes)}
    held.update({(int(n), 0): 0.0 for n in mesh.boundary["x0"]})
    held.update({(int(n), 1): 0.0 for n in mesh.boundary["y0"]})
    return mesh, solve_elasticity_3d(mesh, **ELASTIC, prescribed_displacement=held, traction={"x1": (1.0, 0.0, 0.0)})


@pytest.fixture(scope="module")
def pieces(plate):
    """{(rc, level): submodel} with the hole that the global model does not know."""
    cache = {}

    def piece(rc, cells):
        if (rc, cells) not in cache:
            mesh = QuadraticMesh3D(quarter(rc, cells, 2 * cells))
            cache[rc, cells] = quiet(solve_submodel_elasticity_3d, mesh, cut_faces="rim", global_mesh=plate[0], global_result=plate[1],
                                     prescribed_displacement=symmetric(mesh), **ELASTIC)
        return cache[rc, cells]
    return piece


# ---- B1, B7 ---------------------------------------------------------------------------------------------------------

def subset(mesh, keep):
    used, inverse = np.unique(mesh.tets[keep], return_inverse=True)
    piece = Mesh3D(mesh.nodes[used], inverse.reshape(-1, 4))
    faces = piece.outward_boundary_faces()
    outer = {tuple(f) for f in np.sort(mesh.outward_boundary_faces(), axis=1)}
    cut = np.array([tuple(f) not in outer for f in np.sort(used[faces], axis=1)])
    return Mesh3D(piece.nodes, piece.tets, tagged_faces={"cut": faces[cut], "free": faces[~cut]}), used


@pytest.mark.parametrize("quadratic", [False, True])
def test_b1_a_piece_of_the_global_mesh_gives_the_global_solution(quadratic):
    whole = box_mesh(1.0, 0.6, 0.4, 5, 3, 2)
    piece, used = subset(whole, np.abs(whole.nodes[whole.tets].mean(axis=1)[:, 0] - 0.5) < 0.3)
    lift = QuadraticMesh3D if quadratic else (lambda mesh: mesh)
    body = (0.1, -0.2, 0.3)
    mesh, local = lift(whole), lift(piece)
    held = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    coarse = solve_elasticity_3d(mesh, **ELASTIC, prescribed_displacement=held, traction={"x1": (0.0, 1.0, 0.5)}, body_force_density=body)
    fine = solve_submodel_elasticity_3d(local, cut_faces="cut", global_mesh=mesh, global_result=coarse, body_force_density=body, **ELASTIC)
    index = [int(np.argmin(np.linalg.norm(mesh.nodes - p, axis=1))) for p in local.nodes]
    error = np.max(np.abs(fine.local.displacement - coarse.displacement[index])) / np.max(np.abs(coarse.displacement))

    order = 2 if quadratic else 1
    heat = dict(thermal_conductivity=2.0, heat_source_density=30.0)
    hot = solve_steady_heat_3d(whole, prescribed_temperature={"x0": 300.0} if quadratic else {int(n): 300.0 for n in whole.boundary["x0"]},
                               inward_heat_flux={"x1": 5.0}, element_order=order, **heat)
    warm = solve_submodel_steady_heat_3d(local, cut_faces="cut", global_mesh=whole, global_result=hot, **heat)
    change = np.max(np.abs(warm.local.temperature - hot.temperature[used])) / np.ptp(hot.temperature)
    print(quadratic, error, fine.total.relative_traction_difference, change, warm.total.relative_heat_flux_difference)
    assert error <= 1e-9 and fine.total.relative_traction_difference <= 1e-7
    assert change <= 1e-9 and warm.total.relative_heat_flux_difference <= 1e-7


def test_b1_a_support_of_the_caller_wins_over_the_cut(plate):
    mesh = box_mesh(1.0, 1.0, THICK, 2, 2, 1)
    node = int(mesh.boundary["x1"][0])
    result = quiet(solve_submodel_elasticity_3d, mesh, cut_faces=("x0", "x1", "y0", "y1"), global_mesh=plate[0], global_result=plate[1],
                   prescribed_displacement={(node, 0): 0.25}, **ELASTIC)
    assert result.local.displacement[node, 0] == 0.25


@pytest.mark.parametrize("local_quadratic", [False, True])
@pytest.mark.parametrize("quadratic", [False, True])
def test_b7_linear_fields_pass_unrelated_meshes(quadratic, local_quadratic):
    gradient = np.array([[1.0, 0.2, -0.3], [0.1, -0.5, 0.4], [0.6, 0.0, 0.2]]) * 1e-2
    whole = box_mesh(1.0, 1.0, 1.0, 3, 2, 2)
    piece = box_mesh(0.37, 0.41, 0.29, 3, 2, 3)
    piece = Mesh3D(piece.nodes + [0.21, 0.33, 0.45], piece.tets, tagged_faces=piece.tagged_faces)
    mesh, local = (QuadraticMesh3D(m) if q else m for m, q in ((whole, quadratic), (piece, local_quadratic)))
    surface = np.unique(np.concatenate(list(mesh.boundary.values())))
    coarse = solve_elasticity_3d(mesh, **ELASTIC, prescribed_displacement={(int(n), c): float(v) for n in surface
                                                                           for c, v in enumerate(gradient @ mesh.nodes[n])})
    faces = tuple(piece.tagged_faces)
    fine = solve_submodel_elasticity_3d(local, cut_faces=faces, global_mesh=mesh, global_result=coarse, **ELASTIC)
    exact = local.nodes @ gradient.T
    error = np.max(np.abs(fine.local.displacement - exact)) / np.max(np.abs(exact))
    slope = np.array([20.0, -30.0, 10.0])
    if quadratic:
        nodes = QuadraticMesh3D(whole).nodes
        fixed = {int(n): 300.0 + float(slope @ nodes[n]) for n in surface}
    else:
        fixed = {int(n): 300.0 + float(slope @ whole.nodes[n]) for n in surface}
    hot = solve_steady_heat_3d(whole, thermal_conductivity=2.0, prescribed_temperature=fixed, element_order=2 if quadratic else 1)
    warm = solve_submodel_steady_heat_3d(local, cut_faces=faces, global_mesh=whole, global_result=hot, thermal_conductivity=2.0)
    change = np.max(np.abs(warm.local.temperature - 300.0 - piece.nodes @ slope)) / np.ptp(piece.nodes @ slope)
    print(quadratic, local_quadratic, error, change)
    assert error <= 1e-10 and change <= 1e-10


def test_b7_a_quadratic_field_passes_a_quadratic_global_mesh():
    whole = QuadraticMesh3D(box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
    # Pure bending in plane strain; every node of the global model is prescribed.
    bend = lambda p: np.column_stack([p[:, 0] * p[:, 1], -p[:, 0] ** 2 / 2 - NU / (1 - NU) * p[:, 1] ** 2 / 2, 0 * p[:, 0]])
    held = {(n, c): float(v) for n, u in enumerate(bend(whole.nodes)) for c, v in enumerate(u)}
    coarse = solve_elasticity_3d(whole, **ELASTIC, prescribed_displacement=held)
    piece = box_mesh(0.37, 0.41, 0.29, 2, 2, 2)
    mesh = QuadraticMesh3D(Mesh3D(piece.nodes + [0.21, 0.33, 0.45], piece.tets, tagged_faces=piece.tagged_faces))
    fine = quiet(solve_submodel_elasticity_3d, mesh, cut_faces=tuple(piece.tagged_faces), global_mesh=whole, global_result=coarse, **ELASTIC)
    cut = np.unique(np.concatenate(list(mesh.boundary.values())))
    np.testing.assert_allclose(fine.local.displacement[cut], bend(mesh.nodes[cut]), atol=1e-14)


# ---- B2 to B4, B8, B9 -----------------------------------------------------------------------------------------------

def test_b2_a_hole_that_the_global_model_knows():
    mesh = QuadraticMesh3D(quarter(8.0, 8, 8))
    coarse = solve_elasticity_3d(mesh, **ELASTIC, prescribed_displacement=symmetric(mesh), traction={"rim": kirsch})
    factors = []
    for radial, angular in ((6, 16), (12, 32)):
        piece = QuadraticMesh3D(quarter(3.0, radial, angular))
        fine = quiet(solve_submodel_elasticity_3d, piece, cut_faces="rim", global_mesh=mesh, global_result=coarse,
                     prescribed_displacement=symmetric(piece), **ELASTIC)
        factors.append(hoop_at_the_hole(fine.local))
    known = hoop_at_the_hole(coarse)
    print("global", known, "submodels", factors, "cut", fine.total.relative_traction_difference)
    assert abs(factors[-1] / 3 - 1) <= 0.01
    assert abs(factors[-1] - 3) < abs(known - 3)


@pytest.mark.parametrize("rc", [1.5, 3.0, 5.0])
def test_b3_b4_a_hole_that_the_global_model_does_not_know(pieces, rc):
    factor, difference = missing_hole(rc)
    stress, cut = [], []
    for cells in (4, 8, 16):
        fine = pieces(rc, cells)
        stress.append(abs(hoop_at_the_hole(fine.local) / factor - 1))
        cut.append(abs(fine.cuts["rim"].relative_traction_difference / difference - 1))
    print("rc", rc, "stress factor", stress, "cut report", cut)
    assert stress[2] <= 0.005 and stress[0] > stress[1] > stress[2]
    assert cut[2] <= 0.05 and cut[0] > cut[1] > cut[2]


@pytest.mark.parametrize("near,far,change,within", [(1.5, 3.0, 0.287, 0.02), (5.0, 5.5, 0.0179, 0.005)])
def test_b8_the_change_of_the_peak_between_two_cuts(pieces, near, far, change, within):
    # Cells of the same size at the hole: the steps of both pieces have one ratio.
    cells = 16
    steps = max(1, round(cells * np.log(far) / np.log(near)))
    plate = pieces(near, cells)
    mesh = QuadraticMesh3D(C.Wheel(4, np.concatenate([np.geomspace(1.0, near, cells + 1), np.geomspace(near, far, steps - cells + 1)[1:]])
                                   if steps > cells else np.geomspace(1.0, far, cells + 1), 2 * cells, [0.0, THICK]).sector)
    second = quiet(solve_submodel_elasticity_3d, mesh, cut_faces="rim", global_mesh=PLATE[0], global_result=plate.global_result,
                   prescribed_displacement=symmetric(mesh), **ELASTIC)
    compared = compare_submodel_stress_3d(plate, second, position=[[0.0, 1.0, z] for z in (0.0, THICK / 2, THICK)])
    print(near, far, "change", compared.relative_peak_change, "closed form", change)
    assert abs(compared.relative_peak_change - change) <= within


PLATE = []


@pytest.fixture(autouse=True)
def _plate(plate):
    PLATE[:] = plate


def test_b9_when_the_cut_warns(plate):
    for rc, warns in ((1.5, True), (3.0, True), (5.0, False)):
        mesh = QuadraticMesh3D(quarter(rc, 8, 16))
        call = lambda: solve_submodel_elasticity_3d(mesh, cut_faces="rim", global_mesh=plate[0], global_result=plate[1],
                                                    prescribed_displacement=symmetric(mesh), detail_faces="rest", **ELASTIC)
        if warns:
            with pytest.warns(SubmodelCutWarning, match="'rim'"):
                call()
        else:
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                call()


def cantilever(start, end, cells):
    """The tapered, twisted cantilever of the development runs between two stations."""
    box = box_mesh(end - start, 1.0, 1.0, *cells)
    x = box.nodes[:, 0] + start
    scale, angle = 1 - 0.4 * x, 0.5 * x
    y, z = (box.nodes[:, 1] - 0.5) * 0.2 * scale, (box.nodes[:, 2] - 0.5) * 0.1 * scale
    return Mesh3D(np.column_stack([x, y * np.cos(angle) - z * np.sin(angle), y * np.sin(angle) + z * np.cos(angle)]), box.tets,
                  tagged_faces=box.tagged_faces)


def test_b9_a_linear_global_mesh_in_bending_warns():
    metal = dict(youngs_modulus=70e9, poisson_ratio=0.33)
    mesh = cantilever(0.0, 1.0, (10, 2, 1))
    coarse = solve_elasticity_3d(mesh, **metal, prescribed_displacement={(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)},
                                 traction={"x1": (0.0, 0.0, 2e5)})
    piece = QuadraticMesh3D(cantilever(0.38, 0.62, (8, 6, 3)))
    with pytest.warns(SubmodelCutWarning, match="linear tetrahedra, which are far too stiff in bending"):
        solve_submodel_elasticity_3d(piece, cut_faces=("x0", "x1"), global_mesh=mesh, global_result=coarse, outside_distance_limit=2e-2, **metal)


def test_b9_a_cut_that_only_the_global_model_loads_warns(plate):
    # The piece is held everywhere, so it carries nothing.
    mesh = box_mesh(1.0, 1.0, THICK, 1, 1, 1)
    with pytest.warns(SubmodelCutWarning, match="inf"):
        result = solve_submodel_elasticity_3d(mesh, cut_faces="x1", global_mesh=plate[0], global_result=plate[1],
                                              prescribed_displacement={(n, c): 0.0 for n in range(8) for c in range(3)}, **ELASTIC)
    assert result.total.relative_traction_difference == np.inf and "inf" in result.summary()


def test_b8_comparisons_that_are_refused(plate, pieces):
    first, other = pieces(1.5, 4), pieces(3.0, 4)
    with pytest.raises(ValueError, match="same submodel"):
        compare_submodel_stress_3d(first, first, position=[0.0, 1.0, 0.0])
    again = solve_elasticity_3d(plate[0], **ELASTIC, prescribed_displacement=symmetric(plate[0]), traction={"x1": (1.0, 0.0, 0.0)})
    mesh = QuadraticMesh3D(quarter(3.0, 4, 8))
    foreign = quiet(solve_submodel_elasticity_3d, mesh, cut_faces="rim", global_mesh=plate[0], global_result=again,
                    prescribed_displacement=symmetric(mesh), **ELASTIC)
    with pytest.raises(ValueError, match="different global results"):
        compare_submodel_stress_3d(first, foreign, position=[0.0, 1.0, 0.0])
    with pytest.raises(ValueError, match="outside the local mesh of the first submodel"):
        compare_submodel_stress_3d(first, other, position=[0.0, 2.0, 0.0])


# ---- B5: heat -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("rc", [1.5, 3.0, 5.0])
def test_b5_an_insulated_hole_in_a_uniform_gradient(rc):
    """Registered: at most 1 % on the finest mesh, falling at each refinement. At rc = 1.5 the mean over the two sides of the plate does not
    fall from the second mesh to the third (docs/packages/galerkin/submodel3d.md): the errors of the two sides have opposite signs."""
    whole = box_mesh(6.0, 6.0, THICK, 4, 4, 1)
    surface = np.unique(np.concatenate(list(whole.boundary.values())))
    coarse = solve_steady_heat_3d(whole, thermal_conductivity=1.0, prescribed_temperature={int(n): 300.0 - whole.nodes[n, 0] for n in surface})
    exact, errors, sides = 2 * rc ** 2 / (rc ** 2 + 1), [], []
    for cells in (8, 16, 32):
        mesh = quarter(rc, cells, 2 * cells)
        axis = {int(n): 300.0 for n in np.flatnonzero(np.abs(mesh.nodes[:, 0]) < 1e-9)}
        fine = quiet(solve_submodel_steady_heat_3d, mesh, cut_faces="rim", global_mesh=whole, global_result=coarse, thermal_conductivity=1.0,
                     prescribed_temperature=axis)
        # Flux along the hole at its top, from the first node beside it; T - 300 is odd in x.
        r, theta = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]), np.arctan2(mesh.nodes[:, 1], mesh.nodes[:, 0])
        beside = np.flatnonzero((np.abs(r - 1) < 1e-9) & (np.abs(theta - np.pi / 2 * (1 - 1 / (2 * cells))) < 1e-9))
        flux = (300.0 - fine.local.temperature[beside]) / mesh.nodes[beside, 0]
        errors.append(abs(flux.mean() / exact - 1))
        sides.append(np.max(np.abs(flux / exact - 1)))
    print("rc", rc, "flux factor", exact, errors, "worse side", sides)
    assert errors[2] <= 0.01 and errors[0] > errors[1]
    if rc != 1.5:
        assert errors[1] > errors[2]
    # Added after that result: the worse of the two sides.
    assert sides[0] > sides[1] > sides[2] and sides[2] <= 0.01


# ---- B6: cuts outside the global mesh -------------------------------------------------------------------------------

def test_b6_cuts_outside_the_global_mesh():
    disc = C.Wheel(4, [0.5, 1.0], 2, [0.0, THICK]).sector
    held = {(int(n), c): 0.0 for n in disc.boundary["low"] for c in range(3)}
    coarse = solve_elasticity_3d(disc, **ELASTIC, prescribed_displacement=held, traction={"high": (1.0, 0.0, 0.0)})
    fine = C.Wheel(4, [0.5, 1.0], 8, [0.0, THICK]).sector
    sagitta = 1 - np.cos(np.pi / 8)
    call = lambda mesh, cut, **more: quiet(solve_submodel_elasticity_3d, mesh, cut_faces=cut, global_mesh=disc, global_result=coarse, **ELASTIC,
                                           **more)
    result = call(fine, ("rim", "low", "high"), outside_distance_limit=1.01 * sagitta)
    print("outside", result.nodes_outside, result.largest_outside_distance, "sagitta", sagitta)
    # Six of the eight fine cells' corner angles lie off the coarse vertices: 0.25, 0.5 and 0.75 of each coarse cell, two axial levels.
    assert result.nodes_outside == 12 and abs(result.largest_outside_distance / sagitta - 1) < 1e-9
    assert "12 cut node(s) outside" in result.summary()
    with pytest.raises(ValueError, match="12 of .* cut nodes lie outside the global mesh"):
        call(fine, ("rim", "low", "high"))
    with pytest.raises(ValueError, match="lie outside the global mesh"):
        call(fine, ("rim", "low", "high"), outside_distance_limit=0.9 * sagitta)
    box = box_mesh(0.5, 0.2, THICK, 2, 1, 1)
    partly = Mesh3D(box.nodes + [0.7, 0.0, 0.0], box.tets, tagged_faces=box.tagged_faces)
    fully = Mesh3D(box.nodes + [3.0, 0.0, 0.0], box.tets, tagged_faces=box.tagged_faces)
    for mesh, count in ((partly, "4 of 8"), (fully, "8 of 8")):
        with pytest.raises(ValueError, match=f"{count} cut nodes lie outside the global mesh, the farthest"):
            call(mesh, ("x0", "x1"))


def test_other_refusals(plate):
    mesh = box_mesh(1.0, 1.0, THICK, 1, 1, 1)
    good = dict(cut_faces="x1", global_mesh=plate[0], global_result=plate[1], **ELASTIC)
    for change, error, text in ((dict(cut_faces="none"), ValueError, "'none'"), (dict(traction={"x1": (1.0, 0.0, 0.0)}), ValueError, "traction on the cut"),
                                (dict(outside_distance_limit=-1.0), ValueError, "must not be negative"),
                                (dict(global_mesh=mesh), ValueError, "belongs to another mesh"), (dict(global_result=None), TypeError, "Elasticity3DResult")):
        with pytest.raises(error, match=text):
            solve_submodel_elasticity_3d(mesh, **{**good, **change})


# ---- found by the review of the first version -----------------------------------------------------------------------

STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3)


def shifted(mesh, by):
    return Mesh3D(mesh.nodes + by, mesh.tets, tagged_faces=mesh.tagged_faces)


@pytest.fixture(scope="module")
def pulled():
    """(global bar in tension of 100 MPa, its supports, its solution, a piece of it)."""
    bar = box_mesh(1.0, 0.2, 0.2, 8, 2, 2)
    held = {(int(n), c): 0.0 for c, tag in enumerate(("x0", "y0", "z0")) for n in bar.boundary[tag]}
    result = solve_elasticity_3d(bar, **STEEL, prescribed_displacement=held, traction={"x1": (1e8, 0.0, 0.0)})
    return bar, held, result, shifted(box_mesh(0.4, 0.2, 0.2, 4, 2, 2), [0.3, 0.0, 0.0])


def test_a_global_result_with_thermal_strain_is_refused(pulled):
    """It gave 125 MPa instead of 100 MPa in a free bar 10 K warmer."""
    bar, held, _, piece = pulled
    warm = dict(temperature=np.full(bar.num_nodes, 303.0), stress_free_temperature=293.0, linear_expansion_coefficient=12e-6)
    strain = dict(temperature=np.full(bar.num_nodes, 293.0), stress_free_temperature=293.0, linear_expansion_coefficient=0.0, thermal_strain=np.full(bar.num_tets, 1e-4))
    for thermal in (warm, strain):
        hot = solve_thermoelasticity_3d(bar, **STEEL, prescribed_displacement=held, traction={"x1": (1e8, 0.0, 0.0)}, **thermal)
        with pytest.raises(ValueError, match="holds thermal strain"):
            solve_submodel_elasticity_3d(piece, cut_faces=("x0", "x1"), global_mesh=bar, global_result=hot, **STEEL)


@pytest.mark.parametrize("quadratic", [False, True])
def test_a_result_of_another_mesh_with_the_same_counts_is_refused(pulled, quadratic):
    bar, held, result, piece = pulled
    longer = Mesh3D(bar.nodes * [1.2, 1.0, 1.0], bar.tets, tagged_faces=bar.tagged_faces)
    with pytest.raises(ValueError, match="its nodes or tetrahedra differ"):
        solve_submodel_elasticity_3d(piece, cut_faces=("x0", "x1"), global_mesh=longer, global_result=result, **STEEL)
    ends = {int(n): 300.0 + 50 * float(bar.nodes[n, 0]) for tag in ("x0", "x1") for n in bar.boundary[tag]}
    if quadratic:
        ends = {"x0": 300.0, "x1": 350.0}
    hot = solve_steady_heat_3d(bar, thermal_conductivity=2.0, prescribed_temperature=ends, element_order=2 if quadratic else 1)
    good = solve_submodel_steady_heat_3d(piece, cut_faces=("x0", "x1"), global_mesh=bar, global_result=hot, thermal_conductivity=2.0)
    assert good.total.relative_heat_flux_difference < 1e-9
    with pytest.raises(ValueError, match="does not give its heat flux"):
        solve_submodel_steady_heat_3d(piece, cut_faces=("x0", "x1"), global_mesh=longer, global_result=hot, thermal_conductivity=2.0)


def test_a_conductivity_that_varies_with_temperature_is_no_other_mesh(pulled):
    bar, piece = pulled[0], pulled[3]
    hot = solve_steady_heat_3d(bar, thermal_conductivity=ThermalConductivityModel(lambda T: 1.0 + 0.01 * T, (200.0, 700.0)), prescribed_temperature={
        **{int(n): 300.0 for n in bar.boundary["x0"]}, **{int(n): 600.0 for n in bar.boundary["x1"]}})
    result = quiet(solve_submodel_steady_heat_3d, piece, cut_faces=("x0", "x1"), global_mesh=bar, global_result=hot, thermal_conductivity=5.5)
    assert np.isfinite(result.local.temperature).all()


def test_another_material_behind_the_cut_warns(pulled):
    bar, _, result, piece = pulled
    call = dict(cut_faces=("x0", "x1"), global_mesh=bar, global_result=result)
    with pytest.warns(SubmodelCutWarning, match=r"elastic material behind the cut differs .* up to 0.25 .*'x0', 'x1'"):
        solve_submodel_elasticity_3d(piece, **call, youngs_modulus=250e9, poisson_ratio=0.3)
    hot = solve_steady_heat_3d(bar, thermal_conductivity=2.0, prescribed_temperature={
        **{int(n): 300.0 for n in bar.boundary["x0"]}, **{int(n): 600.0 for n in bar.boundary["x1"]}})
    with pytest.warns(SubmodelCutWarning, match="thermal conductivity behind the cut differs .* up to 0.5 "):
        solve_submodel_steady_heat_3d(piece, cut_faces=("x0", "x1"), global_mesh=bar, global_result=hot, thermal_conductivity=3.0)
    # The same material as a tensor is no other material.
    stiff = isotropic_elasticity_tensor(**STEEL)
    same = solve_elasticity_3d(bar, elasticity_tensor=stiff, prescribed_displacement=pulled[1], traction={"x1": (1e8, 0.0, 0.0)})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        solve_submodel_elasticity_3d(piece, **{**call, "global_result": same}, **STEEL)


def test_a_forgotten_cut_warns_and_a_named_detail_does_not(pulled, plate):
    bar, held, result, piece = pulled
    supports = {(n, 0): 0.0 for n in range(piece.num_nodes) if piece.nodes[n, 0] == 0.3}
    with pytest.warns(SubmodelCutWarning, match="neither cut, loaded nor held: 'x1'. If the piece was cut out there"):
        lone = solve_submodel_elasticity_3d(piece, cut_faces="x0", global_mesh=bar, global_result=result, **STEEL)
    assert lone.free_faces_inside == ("x1",) and "Free faces inside the global body: 'x1'" in lone.summary()
    mesh = quarter(5.0, 8, 16)
    call = dict(cut_faces="rim", global_mesh=plate[0], global_result=plate[1], prescribed_displacement=symmetric(mesh), **ELASTIC)
    with pytest.warns(SubmodelCutWarning, match="neither cut, loaded nor held: 'rest'"):
        solve_submodel_elasticity_3d(mesh, **call)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # Held, loaded and named faces are not forgotten ones.
        assert solve_submodel_elasticity_3d(mesh, **call, detail_faces="rest").free_faces_inside == ("rest",)
        # The coarse piece is reported as one that could not bend; here it is only pulled.
        with pytest.warns(LinearTetrahedraLockingWarning) as raised:
            solve_submodel_elasticity_3d(piece, cut_faces="x1", global_mesh=bar, global_result=result, **STEEL, prescribed_displacement={
                key: 1e8 / 200e9 * 0.3 for key in supports})
        assert [w.category for w in raised] == [LinearTetrahedraLockingWarning]
    with pytest.raises(ValueError, match="detail_faces must be exterior face tags"):
        solve_submodel_elasticity_3d(mesh, **call, detail_faces="rim")


def test_a_coarse_hole_of_the_global_model_is_no_forgotten_cut():
    coarse_mesh, fine_mesh = quarter(4.0, 4, 3), quarter(2.0, 6, 24)
    coarse = solve_elasticity_3d(coarse_mesh, **ELASTIC, prescribed_displacement=symmetric(coarse_mesh), traction={"rim": kirsch})
    result = quiet(solve_submodel_elasticity_3d, fine_mesh, cut_faces="rim", global_mesh=coarse_mesh, global_result=coarse,
                   prescribed_displacement=symmetric(fine_mesh), outside_distance_limit=0.2, **ELASTIC)
    assert result.free_faces_inside == ()


def test_a_cut_through_a_crack_names_the_crack(pulled):
    box = box_mesh(1.0, 1.0, 0.25, 8, 8, 2)
    # Open the plane y = 1/2 for x < 1/2: its nodes are doubled for the tetrahedra above it.
    on = np.flatnonzero((np.abs(box.nodes[:, 1] - 0.5) < 1e-9) & (box.nodes[:, 0] < 0.5 - 1e-9))
    new = np.arange(box.num_nodes)
    new[on] = box.num_nodes + np.arange(len(on))
    above = box.nodes[box.tets].mean(axis=1)[:, 1] > 0.5
    tets = np.where(above[:, None], new[box.tets], box.tets)
    cracked = Mesh3D(np.vstack([box.nodes, box.nodes[on]]), tets)
    faces = cracked.outward_boundary_faces()
    middle = cracked.nodes[faces].mean(axis=1)
    top, bottom = middle[:, 1] > 1 - 1e-9, middle[:, 1] < 1e-9
    cracked = Mesh3D(cracked.nodes, tets, tagged_faces={"top": faces[top], "bottom": faces[bottom], "rest": faces[~top & ~bottom]})
    held = {(int(n), c): 0.0 for n in np.unique(faces[bottom]) for c in range(3)}
    result = solve_elasticity_3d(cracked, **ELASTIC, prescribed_displacement=held, traction={"top": (0.0, 1.0, 0.0)})
    piece = shifted(box_mesh(0.5, 0.5, 0.25, 6, 6, 3), [0.2, 0.25, 0.0])
    with pytest.warns(SubmodelCutWarning, match="as at a crack or an open joint"):
        solve_submodel_elasticity_3d(piece, cut_faces=("x0", "x1", "y0", "y1"), global_mesh=cracked, global_result=result, **ELASTIC)


def test_a_forgotten_cut_called_a_detail_stays_visible():
    """Biaxial tension; the piece is cut on two sides, but one cut is listed as a detail. The difference stays below the usual limit of 0.3."""
    whole = QuadraticMesh3D(box_mesh(6.0, 6.0, THICK, 4, 4, 1))
    held = {(n, 2): 0.0 for n in range(whole.num_nodes)}
    held.update({(int(n), 0): 0.0 for n in whole.boundary["x0"]})
    held.update({(int(n), 1): 0.0 for n in whole.boundary["y0"]})
    coarse = solve_elasticity_3d(whole, **ELASTIC, prescribed_displacement=held, traction={"x1": (1.0, 0.0, 0.0), "y1": (0.0, 0.45, 0.0)})
    grid = box_mesh(3.0, 3.0, THICK, 6, 6, 1)
    piece = QuadraticMesh3D(grid)
    supports = symmetric(piece)
    call = dict(global_mesh=whole, global_result=coarse, prescribed_displacement=supports, **ELASTIC)
    with pytest.warns(SubmodelCutWarning, match="exceeds 0.25 on"):
        wrong = solve_submodel_elasticity_3d(piece, cut_faces="x1", detail_faces="y1", **call)
    print("difference", wrong.total.relative_traction_difference)
    assert wrong.total.relative_traction_difference < 0.3
    assert wrong.free_faces_inside == ("y1",) and wrong.detail_faces == ("y1",)
    assert "Free faces inside the global body, declared as a detail that it lacks: 'y1'" in wrong.summary()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        right = solve_submodel_elasticity_3d(piece, cut_faces=("x1", "y1"), **call)
    assert right.free_faces_inside == () and "Free faces" not in right.summary()
