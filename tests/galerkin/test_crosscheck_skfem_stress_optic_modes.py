# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stress-optic modes: an independent scikit-fem assembly of the anisotropic mixed pencil, dense QZ.

The strained permittivity tensor is computed here by its own inversion (test_stress_optic_modes's
helpers), not by galerkin; scikit-fem assembles ElementTriN1 x ElementTriP1 on the same nodes and
triangles with the full transverse tensor, including e_xy.
"""
import numpy as np
import pytest
import scipy.linalg as la
from scipy.optimize import linear_sum_assignment

from galerkin.stress_optic import solve_stress_optic_modes
from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from test_stress_optic_modes import (HEIGHT, K0, N_CORE, N_FIBRE_CLAD, N_FILM, P_SIO2, WAVELENGTH, fibre_mesh,
                                     slab_inputs, slab_pec, strained_tensor, thermal_mismatch_strain)


def slab_case(pol):
    mesh, kwargs = slab_inputs(1, True)
    return mesh, kwargs, dict(target_effective_index=N_FILM, pec_nodes=slab_pec(mesh, pol)), pol


def fibre_case():
    mesh = fibre_mesh(1)
    strain, ezz = thermal_mismatch_strain(mesh)
    strain = strain + np.array([0.0, 0.0, 2e-4])             # a uniform shear: e_xy != 0
    eps = np.where(np.asarray(mesh.regions) == 0, N_CORE**2, N_FIBRE_CLAD**2)
    return mesh, dict(relative_permittivity=eps, strain=strain, strain_zz=ezz, photoelastic_p11=P_SIO2[0],
                      photoelastic_p12=P_SIO2[1]), dict(target_effective_index=N_CORE), "all"


@pytest.mark.parametrize("case", ["slab-TE", "slab-TM", "fibre"])
def test_stress_optic_modes_same_discretization(case):
    sk = require_tool("scikit-fem")
    from skfem.helpers import curl, grad
    mesh, kwargs, options, walls = slab_case(case[-2:]) if case.startswith("slab") else fibre_case()
    count = mesh.num_triangles
    clock = Stopwatch()
    with clock("openphysics"):
        ours = np.real(solve_stress_optic_modes(mesh, **kwargs, vacuum_wavelength=WAVELENGTH, search_mode_count=4,
                                                **options).effective_index)
    eps = np.broadcast_to(kwargs["relative_permittivity"], (count,))
    p11, p12 = (np.broadcast_to(kwargs[k], (count,)) for k in ("photoelastic_p11", "photoelastic_p12"))
    ezz = np.broadcast_to(kwargs["strain_zz"], (count,))
    s = kwargs["strain"]
    tensor = np.array([strained_tensor(np.sqrt(eps[i]), s[i, 0], s[i, 1], ezz[i], s[i, 2], p11[i], p12[i])
                       for i in range(count)])
    refmesh = sk.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy(), sort_t=False)
    basis = sk.Basis(refmesh, sk.ElementTriN1() * sk.ElementTriP1(), intorder=2)
    nq = basis.default_parameters()["x"].shape[-1]
    exx, exy, eyy, e33 = (np.repeat(tensor[:, i, j][:, None], nq, axis=1) for i, j in ((0, 0), (0, 1), (1, 1), (2, 2)))

    @sk.BilinearForm
    def left(et, z, vt, q, w):
        return curl(et) * curl(vt) - K0**2 * (exx * et[0] * vt[0] + exy * (et[0] * vt[1] + et[1] * vt[0])
                                              + eyy * et[1] * vt[1])

    @sk.BilinearForm
    def right(et, z, vt, q, w):
        dz, dq = grad(z), grad(q)
        return (et[0] + dz[0]) * (vt[0] + dq[0]) + (et[1] + dz[1]) * (vt[1] + dq[1]) - K0**2 * e33 * z * q

    with clock("reference"):
        if walls == "TM":
            facets = refmesh.facets_satisfying(lambda x: (x[1] < 1e-3 * HEIGHT) | (x[1] > (1 - 1e-3) * HEIGHT))
            fixed = basis.get_dofs(facets).all()
        else:
            fixed = basis.get_dofs().all()
        free = basis.complement_dofs(fixed)
        a, b = (f.assemble(basis)[free][:, free].toarray() for f in (left, right))
        lam = la.eigvals(a, b)
        lam = lam[np.isfinite(lam)]
        ref = np.sqrt((-lam).astype(complex)) / K0
    rows, cols = linear_sum_assignment(np.abs(ours[:, None] - ref[None, :]))
    error = float(np.max(np.abs(ours[rows] - ref[cols]) / np.abs(ref[cols])))
    print(f"{case}: ours {ours}, matched {ref[cols]}, max relative difference {error:.2e}")
    emit(make_record(
        case=f"stress-optic-modes-{case}", physics="strained anisotropic mixed modal pencil",
        api="galerkin.stress_optic.solve_stress_optic_modes", discretization="Nedelec x P1, element tensor",
        tool="scikit-fem", tool_discretization="ElementTriN1 x ElementTriP1",
        matched=["nodes, triangles, the strained tensor from the same strain and p (inverted independently), "
                 "PEC DOFs, degree-2 quadrature"],
        not_matched=["shift-invert ARPACK versus dense QZ"],
        analytical_acceptance="tests/galerkin/test_stress_optic_modes.py", stopwatch=clock,
        observables=[observable("returned effective indices", "1", "max relative difference", error, 1e-9)]))
