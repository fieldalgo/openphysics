# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bond resultants during a heater pulse, checked by virtual work of independent multipliers."""
from pathlib import Path

import numpy as np

from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from test_crosscheck_skfem_bonded_thermoelasticity3d import _reference


def test_heater_patch_force_and_moment_against_skfem(monkeypatch):
    sk = require_tool("scikit-fem")
    from skfem.models.poisson import unit_load

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "examples" / "galerkin"))
    from bonded_heater_3d import measure_heater_patch, solve_bonded_heater

    time = np.arange(33) / 16
    indices = list(range(0, 33, 2))
    origin = np.array([.005, .004, .0015])
    other_origin = np.array([.001, .002, .003])
    clock = Stopwatch()
    with clock("openphysics"):
        mesh, coupled, history = solve_bonded_heater(time, sample_indices=indices)
        _, loads = measure_heater_patch(mesh, history)
        faces = mesh.tagged_faces["heater_z0"]
        in_patch = mesh.nodes[faces, 0].mean(axis=1) > .005
        root = [s.bond_resultant("heater_z0", face_indices=np.flatnonzero(~in_patch), position=origin)
                for s in history.steps]
        whole = [s.bond_resultant("heater_z0", position=origin) for s in history.steps]
        shifted = [s.bond_resultant("heater_z0", face_indices=np.flatnonzero(in_patch), position=other_origin)
                   for s in history.steps]

    with clock("reference"):
        snapshots, (_, heater_nodes) = _reference(sk, mesh, coupled.heat.temperature[indices])
        ref = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
        trace = heater_nodes[np.isclose(mesh.nodes[heater_nodes, 2], .0015)]
        facets = np.flatnonzero(np.isin(ref.facets, trace).all(axis=0))
        free_half = facets[ref.p[0, ref.facets[:, facets]].mean(axis=0) > .005]
        side = sk.FacetBasis(ref, sk.ElementTetP1(), facets=facets)
        half = sk.FacetBasis(ref, sk.ElementTetP1(), facets=free_half)
        fraction = unit_load.assemble(half)[trace] / unit_load.assemble(side)[trace]
        area = half.dx.sum()
        normal = np.einsum("afq,fq->a", half.normals, half.dx) / area
        arm = mesh.nodes[trace] - origin
        # A positive unit rotation about a gives the displacement a × (x - origin).
        rotations = np.cross(np.eye(3)[:, None, :], arm[None, :, :])
        multiplier = np.stack([row[2][trace] for row in snapshots])
        reference_force = np.einsum("n,tni->ti", fraction, multiplier)
        reference_moment = np.einsum("n,tni,ani->ta", fraction, multiplier, rotations)
        reference_normal = reference_force @ normal
        reference_shear = reference_force - reference_normal[:, None] * normal

    np.testing.assert_allclose(normal, [0., 0., -1.], atol=1e-14, rtol=0.)
    np.testing.assert_allclose([load.area for load in loads], area, rtol=1e-13, atol=0.)
    for load in loads:
        np.testing.assert_allclose(load.outward_normal, normal, atol=1e-14, rtol=0.)
    force = np.array([load.force for load in loads])
    moment = np.array([load.moment for load in loads])
    signed = np.array([load.normal_force for load in loads])
    shear = np.array([load.tangential_force for load in loads])
    for initial in (force[0], moment[0], signed[0], shear[0]):
        np.testing.assert_array_equal(initial, 0.)

    def max_relative_norm(difference, scale):
        # The initial, stress-free state was checked exactly; the remaining rows are loaded.
        return np.max(np.linalg.norm(difference[1:], axis=1) / scale[1:])

    force_scale = np.linalg.norm(reference_force, axis=1)
    moment_scale = np.linalg.norm(reference_moment, axis=1)
    checks = []
    for name, unit, difference, scale in (
            ("force vector", "N", force - reference_force, force_scale),
            ("shear vector", "N", shear - reference_shear, np.linalg.norm(reference_shear, axis=1)),
            ("right-hand moment from rotational virtual work", "N m", moment - reference_moment, moment_scale)):
        checks.append(observable(name, unit, "maximum snapshot relative vector norm",
                                 max_relative_norm(difference, scale), 1e-9))
    # The physical normal load is much smaller than the axial shear; check its
    # sign and magnitude on its own scale throughout heating and cooling.
    checks.append(observable("signed normal force on the heater", "N", "maximum snapshot relative difference",
                             np.max(abs((signed[1:] - reference_normal[1:]) / reference_normal[1:])), 1e-9))
    # The transverse-axis moment reverses during cooldown. Use its own peak
    # magnitude across the pulse to compare signed values on both sides of zero.
    bend = reference_moment[:, 1]
    assert bend.min() < 0. < bend.max()
    checks.append(observable("signed moment about the transverse y axis", "N m", "difference / peak y moment",
                             np.max(abs(moment[:, 1] - bend)) / np.max(abs(bend)), 1e-9))
    for field, value, scale in (("force", force, force_scale), ("moment", moment, moment_scale)):
        other_half = np.array([getattr(load, field) for load in root])
        complete = np.array([getattr(load, field) for load in whole])
        checks.append(observable(f"two halves sum to the whole {field}", "1", "closure error / free-half norm",
                                 max_relative_norm(value + other_half - complete, scale), 1e-10))
    shifted_moment = np.array([load.moment for load in shifted])
    shift_term = np.cross(origin - other_origin, force)
    shift_scale = moment_scale + np.linalg.norm(shift_term, axis=1)
    checks.append(observable("moment at the shifted origin", "1", "translation error / moment scale",
                             max_relative_norm(shifted_moment - moment - shift_term, shift_scale), 1e-10))
    emit(make_record(
        case="bond-resultants-heater-pulse-3d", physics="Free-half bond forces and moments during a heater pulse",
        api="galerkin.elasticity3d.Elasticity3DResult.bond_resultant", discretization="P1 tetrahedral elasticity",
        tool="scikit-fem", tool_discretization="P1 displacement, nodal bond multipliers, facet quadrature",
        matched=["same transient temperatures, material properties, supports and matching split interface",
                 "heater side of the bond for x >= 5 mm, moment origin at (5, 4, 1.5) mm",
                 "tributary area fractions for interface nodes, checked every 1/8 s during heating and cooling"],
        not_matched=["reference evaluates rigid translations and rotations against independent bond multipliers",
                     "the electrical and transient thermal inputs are shared by both mechanical calculations"],
        analytical_acceptance="tests/galerkin/test_bond_resultants3d.py", stopwatch=clock, observables=checks))
