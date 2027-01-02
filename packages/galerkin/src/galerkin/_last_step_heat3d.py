# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The steady ten-node heat solve of a transient run's last step, with a source linear inside each tetrahedron.

Package-private; ``galerkin.kernels`` hands ``last_step_heat_3d`` to simcase, whose mesh check of ``thermal.transient3d``
solves the heat of the last step of backward Euler again with quadratic elements: the heat stored over that step,
-rho c (T_N - T_{N-1}) / dt, is linear inside each tetrahedron and jumps where rho c does. The load is
``_thermal3d_p2.linear_load``; the public ``solve_steady_heat_3d`` takes no such source.
"""
from types import SimpleNamespace

import numpy as np

from . import _thermal3d_p2
from .mesh3d import Mesh3D


def last_step_heat_3d(mesh, *, thermal_conductivity, prescribed_temperature, linear_heat_source_density,
                      heat_source_density=None, inward_heat_flux=None, convection=None, preconditioner="diagonal"):
    """The ten-node steady solve of ``mesh`` (a straight ``Mesh3D``) with ``heat_source_density`` (as
    ``solve_steady_heat_3d`` takes it) plus ``linear_heat_source_density`` (T, 4) W/m^3 at the vertices of each
    tetrahedron of ``mesh.tets``: ``full_temperature`` at every node of the space (the mesh nodes, then the mid-edge
    nodes), ``temperature`` at the mesh nodes and ``quadratic_mesh``, the space. ``preconditioner`` as
    ``solve_steady_heat_3d`` takes it, "diagonal" by default as there: a large system is solved by iteration, not
    factored at every size."""
    if not isinstance(mesh, Mesh3D):
        raise TypeError("last_step_heat_3d takes a straight galerkin.Mesh3D")
    heat = _thermal3d_p2.solve_steady_heat(mesh, thermal_conductivity=thermal_conductivity,
                                           prescribed_temperature=prescribed_temperature,
                                           heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux,
                                           convection=convection, linear_heat_source_density=linear_heat_source_density,
                                           preconditioner=preconditioner)
    return SimpleNamespace(full_temperature=np.asarray(heat.full_temperature), temperature=np.asarray(heat.temperature),
                           quadratic_mesh=heat.space)
