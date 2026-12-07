# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D eddy currents, stranded coils: the registered criterion that was NOT met, asserted unchanged.

Registered before any code (the pre-registration, 2026-12-07; mesh erratum recorded before results).
The test fails on purpose with the measured values in its docstring; it is not weakened, skipped or
marked xfail. Own commit at the branch tip, out of batches. Four meshes, about 10 s alone.
"""
import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.eddy_current3d import Conductor, StrandedCoil, region_conductivity, solve_eddy_current_3d
from galerkin.magnetostatics3d import curl_current_density
from magnetostatics3d_cases import (TRANSFORMER, gmsh_command, region_faces, transformer_mesh,
                                    transformer_self_inductance_per_length, transformer_winding_field)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
S = (1.0, 0.8, 0.63, 0.5)


@needs_gmsh
def test_toroid_self_impedance_orders():
    """Registered (S2): the last two orders of |Z22/H - j omega L'_t| >= 1.0. Measured at
    delta/r_w = 1 (the same at 4 and 0.25): errors 1.79e-2, 6.24e-3, 5.56e-3, 4.29e-3; orders 4.72,
    0.48, 1.13 (the finest error meets its 1e-2 bound)."""
    g = TRANSFORMER
    om = 2 / (mu_0 * g["sigma"] * g["r_w"] ** 2)
    Lt = transformer_self_inductance_per_length()
    err = []
    for s in S:
        mesh = transformer_mesh(s)
        term = (region_faces(mesh, "wire", "z0"), region_faces(mesh, "wire", "z1"))
        w = curl_current_density(mesh, transformer_winding_field)
        res = solve_eddy_current_3d(mesh, angular_frequency=om,
                                    electrical_conductivity=region_conductivity(mesh, {"wire": g["sigma"]}),
                                    flux_walls=["z0", "z1", "side"], conductors=(Conductor("wire", term),),
                                    stranded_coils=(StrandedCoil(w, 0.0),))
        err.append(abs(res.impedance[1, 1] / np.ptp(mesh.nodes[:, 2]) - 1j * om * Lt))
    orders = [np.log(err[i] / err[i + 1]) / np.log(S[i] / S[i + 1]) for i in range(3)]
    assert min(orders[-2:]) >= 1.0, f"last two orders {np.round(orders[-2:], 2)}"
