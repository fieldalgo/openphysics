# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The registered transient k(T) gate that failed, in full (registered 2026-12-07 before the results).

- T4: a constant model against constant k on T5's case (rectangle_mesh(1, 0.5, 16, 8), 300 K left, h 20 to
  280 K right, Q 5e3, c 1e6, ten steps of 100 s): <= 2 Newton corrections per step. Measured 3 in the first
  step (normalized residuals 2.5e-1, 1.8e-16, 9.0e-17, 9.0e-17), 2 in every later step; the relative difference
  (1.9e-16, gate 1e-12) passes and is tested in test_transient_heat_nonlinear_conductivity.py.
This file fails; it is kept as its own commit outside the landing batch (the coordinating session's rule for
failed gates). Do not change the numbers here.
"""

import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.transient_heat import solve_transient_heat


def test_t4_a_constant_model_takes_at_most_two_corrections_per_step():
    constant = ThermalConductivityModel(lambda t: np.full_like(t, 10.0), (200.0, 900.0),
                                        derivative=lambda t: np.zeros_like(t))
    mesh = rectangle_mesh(1.0, 0.5, 16, 8)
    fixed = {int(i): 300.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0)}
    result = solve_transient_heat(mesh, thermal_conductivity=constant, volumetric_heat_capacity=1e6,
                                  time=np.arange(0.0, 1001.0, 100.0), initial_temperature=np.full(len(mesh.nodes), 300.0),
                                  prescribed_temperature=fixed, heat_source_density=5e3,
                                  convection={"right": (20.0, 280.0)})
    assert all(len(h)-1 <= 2 for h in result.newton_residuals), [len(h)-1 for h in result.newton_residuals]
