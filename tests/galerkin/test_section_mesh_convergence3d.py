# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form axial sections, saved-time selection and interpretation of small loads."""
from dataclasses import replace

import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, box_mesh
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.section_convergence3d import check_section_mesh_convergence_3d as check
from galerkin.structural_transient3d import solve_structural_transient_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d


PLANE = dict(position=(1/3, 0., 0.), outward_normal=(1., 0., 0.))


def solid(n, *, quadratic=False, unloaded=False):
    mesh = box_mesh(1., 1., 1., n, 1, 1)
    if quadratic:
        mesh = QuadraticMesh3D.from_mesh(mesh)
    u = np.zeros((mesh.num_nodes, 3))
    if not unloaded:
        u[:, 0] = 1e-3 * (mesh.nodes[:, 0] - 1/3)**2
    return solve_elasticity_3d(mesh, prescribed_displacement=dict(np.ndenumerate(u)),
                               youngs_modulus=1., poisson_ratio=0.)


def test_manufactured_alternating_axial_load_and_moment():
    # With nu=0 the x stress is E times the slope of the nodal interpolant.
    # For a quadratic in x its linear interpolant has the derivative at the cell midpoint.
    grids = (1, 2, 4, 8)
    report = check((solid(n) for n in grids), **PLANE, force_tolerance=.0003)
    expected = np.array([2e-3 * ((int(n/3) + .5)/n - 1/3) for n in grids])
    assert report.element_counts == tuple(6*n for n in grids)
    assert report.time is None
    fx = report.loads["force_x"]
    np.testing.assert_allclose(fx.values, expected, rtol=2e-13)
    np.testing.assert_allclose(fx.absolute_changes, np.abs(np.diff(expected)))
    np.testing.assert_allclose(fx.relative_changes, (3., 3., 3.))
    assert fx.within_tolerance == (False, True, True) and fx.last_two_within_tolerance
    assert report.loads["normal_force"] == fx and fx.unit == "N"
    for name, sign in (("moment_y", 1), ("moment_z", -1), ("bending_moment_y", 1)):
        trend = report.loads[name]
        np.testing.assert_allclose(trend.values, sign * .5 * expected)
        assert trend.unit == "N m" and trend.within_tolerance is None
    np.testing.assert_allclose([s.area for s in report.sections], 1.)
    np.testing.assert_allclose(report.sections[-1].centroid, (1/3, .5, .5))
    with pytest.raises(TypeError):
        report.loads["force_x"] = None


def test_zero_fine_load_uses_absolute_change_and_no_percentage():
    report = check([solid(1), solid(2, unloaded=True)], **PLANE, relative_tolerance=.1)
    fx = report.loads["force_x"]
    assert fx.relative_changes == (None,) and fx.absolute_changes[0] > 0
    assert fx.within_tolerance == (False,) and fx.last_two_within_tolerance is None
    zeros = check((solid(n, unloaded=True) for n in (1, 2, 4)), **PLANE, moment_tolerance=0.)
    assert zeros.loads["torsional_moment"].relative_changes == (None, None)
    assert zeros.loads["torsional_moment"].last_two_within_tolerance is True
    assert zeros.loads["force_x"].within_tolerance is None


def test_both_of_the_last_two_pairs_must_pass():
    sizes = (1, 2, 4)
    failed_first = check([solid(n) for n in sizes], **PLANE, force_tolerance=.0003).loads["force_x"]
    failed_last = check([solid(n, unloaded=n < 4) for n in sizes], **PLANE, force_tolerance=0.).loads["force_x"]
    assert failed_first.within_tolerance == (False, True)
    assert failed_last.within_tolerance == (True, False)
    assert failed_first.last_two_within_tolerance is False
    assert failed_last.last_two_within_tolerance is False


def test_agreeing_p1_cuts_can_share_an_error_against_the_bar_reaction():
    results = []
    for counts in ((10, 2, 2), (18, 4, 4), (30, 6, 6)):
        mesh = box_mesh(.1, .02, .02, *counts)
        fixed = {(i, j): 0. for i in range(mesh.num_nodes) for j in (1, 2)}
        fixed.update({(int(i), 0): 0. for end in ("x0", "x1") for i in mesh.boundary[end]})
        result = solve_thermoelasticity_3d(
            mesh, temperature=300. + 100. * mesh.nodes[:, 0], stress_free_temperature=300.,
            linear_expansion_coefficient=1e-5, youngs_modulus=1e9, poisson_ratio=0., prescribed_displacement=fixed)
        # The restrained bar has F = -A E alpha times the mean temperature rise (5 K).
        assert result.reaction_force[mesh.boundary["x1"], 0].sum() == pytest.approx(-20., abs=1e-8, rel=0.)
        results.append(result)
    report = check(results, position=(.0734, 0., 0.), outward_normal=(1., 0., 0.), relative_tolerance=.001)
    trend = report.loads["normal_force"]
    assert report.element_counts == (240, 1728, 6480)
    # The cut lies 1.6 mm before the cell midpoint on each mesh, giving the same +0.64 N error.
    np.testing.assert_allclose(trend.values, [-19.36] * 3, rtol=0., atol=1e-8)
    assert trend.last_two_within_tolerance is True


def test_quadratic_exact_near_zero_with_absolute_floor():
    report = check([solid(n, quadratic=True) for n in (1, 2, 4)], **PLANE, force_tolerance=1e-16)
    assert max(map(abs, report.loads["force_x"].values)) < 1e-16
    assert report.loads["force_x"].last_two_within_tolerance


def history(n, kind, end=1.):
    mesh = box_mesh(1., 1., 1., n, 1, 1)
    fixed = {(int(i), j): 0. for i in mesh.boundary["x0"] for j in range(3)}
    kwargs = dict(youngs_modulus=10., poisson_ratio=0., prescribed_displacement=fixed,
                  time=[0., .1, end], sample_indices=[0, 2])
    if kind == "thermal":
        kwargs["prescribed_displacement"] = {(i, j): 0. for i in range(mesh.num_nodes) for j in range(3)}
        return solve_thermoelasticity_history_3d(
            mesh, **kwargs, temperature=np.broadcast_to(np.array([[301.], [304.], [310.]]), (3, mesh.num_nodes)),
            stress_free_temperature=300., linear_expansion_coefficient=1e-5)
    return solve_structural_transient_3d(mesh, **kwargs, mass_density=1., traction={"x1": (1., 0., 0.)})


@pytest.mark.parametrize("kind", ["thermal", "dynamic"])
def test_history_uses_original_saved_index_and_physical_time(kind):
    first, second = history(1, kind), history(2, kind)
    report = check([first, second], **PLANE, sample_index=2)
    assert report.time == 1.
    ref = (first.steps[-1].section_resultant(**PLANE) if kind == "thermal"
           else first.section_resultant(**PLANE, sample_index=2))
    np.testing.assert_allclose(report.sections[0].force, ref.force)
    if kind == "thermal":
        for idx, expected in ((0, -1e-4), (2, -1e-3)):
            loads = check([first, second], **PLANE, sample_index=idx).loads["normal_force"]
            np.testing.assert_allclose(loads.values, expected, rtol=2e-13)
    with pytest.raises(ValueError, match="time"):
        check([first, replace(second, time=np.array([0., 2.]))], **PLANE, sample_index=2)
    for idx in (None, 1, True):
        with pytest.raises(ValueError, match="sample_index"):
            check([first, second], **PLANE, sample_index=idx)


def test_mesh_order_and_analysis_are_checked():
    a, b = solid(1), solid(2)
    for levels in ([a], [], [a, a], [b, a], [a, solid(2, quadratic=True)]):
        with pytest.raises(ValueError):
            check(levels, **PLANE)
    with pytest.raises(ValueError, match="sample_index"):
        check([a, b], **PLANE, sample_index=0)
    for invalid in (None, a, history(1, "thermal")):
        with pytest.raises(ValueError, match="results must be an iterable of at least two"):
            check(invalid, **PLANE)


def test_region_shear_torsion_and_geometry_changes_on_the_same_plane():
    def solve(n, width, length_scale=1., y_offset=0.):
        base = box_mesh(length_scale, width * length_scale, length_scale, n, 2, 1)
        upper = base.nodes[base.tets, 1].mean(axis=1) > width * length_scale / 2
        mesh = Mesh3D(base.nodes + [0., y_offset, 0.], base.tets, regions=upper.astype(int),
                      region_names=["lower", "upper"])
        u = mesh.nodes[:, :1] * [.02, .04, .06]
        return solve_elasticity_3d(mesh, prescribed_displacement=dict(np.ndenumerate(u)),
                                   youngs_modulus=2., poisson_ratio=0.)

    coarse = solve(1, 1.)
    fine = solve(2, 1.)
    report = check([coarse, fine], regions=("lower",), **PLANE)
    # The lower half carries F = A * sigma*n on 0 <= y <= .5, 0 <= z <= 1.
    force = .5 * np.array([.04, .04, .06])
    moment = np.cross([0., .25, .5], force)
    expected = {"force": force, "tangential_force": [0., force[1], force[2]], "moment": moment,
                "bending_moment": [0., moment[1], moment[2]]}
    for name, vector in expected.items():
        for axis, value in zip("xyz", vector):
            np.testing.assert_allclose(report.loads[name + "_" + axis].values, value, atol=2e-14, rtol=0.)
    np.testing.assert_allclose(report.loads["normal_force"].values, force[0])
    np.testing.assert_allclose(report.loads["torsional_moment"].values, moment[0])
    np.testing.assert_allclose(report.area_changes, [0.], atol=2e-14)
    np.testing.assert_allclose(report.centroid_shifts, [0.], atol=2e-14)

    for other, area, shift in ((solve(2, 2.), .5, .25), (solve(2, 1., y_offset=.5), 0., .5),
                               (solve(2, 1., length_scale=1000.), 499999.5, np.hypot(249.75, 499.5))):
        comparison = check([coarse, other], regions="lower", **PLANE)
        np.testing.assert_allclose(comparison.area_changes, [area], atol=2e-14)
        np.testing.assert_allclose(comparison.centroid_shifts, [shift], atol=2e-14)
    with pytest.raises(ValueError, match="mesh 2: .*no positive area"):
        check([coarse, solve(2, 1., length_scale=.1)], regions="lower", **PLANE)


@pytest.mark.parametrize("options", [{"relative_tolerance": 0.}, {"relative_tolerance": 1.01},
                                      {"force_tolerance": -1.}, {"moment_tolerance": np.nan}])
def test_invalid_tolerance(options):
    with pytest.raises(ValueError, match="tolerance"):
        check([], **PLANE, **options)


def test_end_traction_known_force_and_shifted_moment_on_three_meshes():
    def solve(n):
        mesh = box_mesh(2., 1., .5, n, 2, 1)
        # For nu=0 the clamped end admits the exact uniaxial displacement.
        fixed = {(int(i), j): 0. for i in mesh.boundary["x0"] for j in range(3)}
        return solve_elasticity_3d(mesh, youngs_modulus=1e6, poisson_ratio=0.,
                                   traction={"x1": (8., 0., 0.)}, prescribed_displacement=fixed)

    report = check((solve(n) for n in (2, 4, 8)), position=(.43, 0., 0.), outward_normal=(-1., 0., 0.),
                   moment_origin=(0., .75, .5), relative_tolerance=1e-10, moment_tolerance=1e-12)
    # F = -8 Pa * .5 m²; (centroid - moment_origin) x F = (0, +1, -1) N m.
    for name, expected in (("force_x", -4.), ("normal_force", 4.), ("moment_y", 1.), ("moment_z", -1.)):
        trend = report.loads[name]
        np.testing.assert_allclose(trend.values, expected, atol=1e-11)
        assert trend.last_two_within_tolerance


def test_absolute_and_relative_allowance_combine_on_fine_value():
    data = [solid(2), solid(4)]
    # Delta = 0.00025 N; fine magnitude = 0.000083333... N.
    for atol, passed in ((.0002, True), (.00015, False)):
        trend = check(data, **PLANE, relative_tolerance=.75, force_tolerance=atol).loads["force_x"]
        assert trend.within_tolerance == (passed,)
