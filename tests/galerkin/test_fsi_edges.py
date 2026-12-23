# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi: the interface load at interface nodes that also lie on another fluid boundary (default run).

Registered before the fix (2026-12-23), gate A in 2D: a solid plug in the floor of a channel (0, 3) x (0, 1) with
the exact Poiseuille flow (inflow and outflow prescribed), its top (the interface) flush with the floor, its sides
free, its base clamped. The plug's end nodes lie on the floor.
- The interface force of the steady coupling and of a transient step (``_interface_force``, the step residual with
  inertia) for the exact flow equals the consistent load of the exact traction (6 mu, -p(x)) at every interface
  degree of freedom within 1e-10 of the largest nodal load.
The coupled check of the plug (its interface u_y against the plug's alone under that load) needs the enclosed
channel, which solve_fsi_steady_2d refuses (an enclosed fluid's pressure level is a gauge); the two force gates check
the load itself, and test_fsi_transient_inputs.py checks the coupled force at the ends of an interface.
The residual load handed the floor's share at the end nodes to the solid as well (nodal error 0.25; 1.17 and 1.33
times the exact x and |y| loads at 2 cells per metre).
"""
import fsi_cases as fc


def test_a_steady_force_is_the_exact_traction_at_every_node(record_property):
    out = fc.plug_steady_force(2)
    record_property("worst_nodal_error", out["worst_nodal_error"])
    assert out["worst_nodal_error"] <= 1e-10, out


def test_a_transient_step_force_is_the_exact_traction_at_every_node(record_property):
    out, _load = fc.plug_transient_step_load(2)
    record_property("worst_nodal_error", out["worst_nodal_error"])
    assert out["worst_nodal_error"] <= 1e-10, out

