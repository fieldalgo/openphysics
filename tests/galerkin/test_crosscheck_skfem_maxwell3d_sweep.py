# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reduced-model frequency sweep against stored blind scikit-fem values (coax with a dielectric section).

The record is an independent scikit-fem ElementTetN1 direct sweep of the registered coax (inner radius 0.25 mm,
outer 1 mm, length 15 mm, nr 2, nt 16, nz 60) with eps_r 10 (C1) or 10 + 0.5i (C2) for centroid z in (5, 10) mm,
air elsewhere, TEM ports, 41 frequencies from 0.5 to 20 GHz, stored before any engine value of these cases.
The sweep runs on 401 frequencies and is evaluated at the stored ones.
"""
from pathlib import Path

import numpy as np

from coax_meshes3d import coax, tem_mode
from reference_loader import load_reference
from test_maxwell3d import canonical_sha256

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
A, B, LENGTH = .25e-3, 1e-3, 15e-3


def _section(centroids):
    return ((centroids[:, 2] > 5e-3) & (centroids[:, 2] < 10e-3)).astype(int), ["air", "section"]


def test_coax_section_sweep_against_stored_scikit_fem():
    from galerkin.maxwell3d import solve_modal_ports_3d, sweep_scattering_3d
    ref = load_reference(HERE / "maxwell3d_sweep_coax_section.json")
    limits = ref.inputs["thresholds"]
    mesh, tri, layer = coax(A, B, LENGTH, 2, 16, 60, regions=_section)
    assert canonical_sha256(mesh) == ref.inputs["mesh"].rsplit(" ", 1)[-1]
    modes = [tem_mode(mesh, tri, layer, 0, A), tem_mode(mesh, tri, layer, 60, A)]
    stored_f = np.asarray(ref.arrays["frequency_hz"])
    for case, eps in (("C1", 10.0), ("C2", 10.0 + 0.5j)):
        kw = dict(relative_permittivity={"air": 1.0, "section": eps}, port_faces=["near", "far"], modes=modes)
        sweep = sweep_scattering_3d(mesh, frequency=np.linspace(0.5e9, 20e9, 401), **kw)
        stored = np.asarray(ref.arrays[f"S_{case}"])
        reduced = float(np.max(np.abs(sweep.evaluate(frequency=stored_f) - stored)))
        picks = [0, 18, 37, 40]
        direct = float(max(np.max(np.abs(solve_modal_ports_3d(mesh, frequency=stored_f[i], **kw).scattering_parameter[0]
                                          - stored[i])) for i in picks))
        print(f"{case}: reduced {reduced:.2e}, direct {direct:.2e}, basis {sweep.basis_size}")
        assert sweep.converged
        assert reduced <= limits["S_absolute_reduced_model"]
        assert direct <= limits["S_absolute_direct"]
