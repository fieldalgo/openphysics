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



# ----------------------------------------------------------------------------- fluid_boundary_force beside other faces
# The exact Poiseuille flow of the plug channel (u = 6 y (1 - y), p = c - 12 x, mu = 1 Pa s) is the discrete solution
# (quadratic velocity, linear pressure), so the force on each wall is known exactly: on the plug's top (6, -(c - 18)),
# on the floor (12, -(2 c - 36)), on the lid (18, 3 c - 54) N/m. Measured before the keywords existed (2 cells per
# metre, c = 18): fluid_boundary_force on the interface gave (7, 0), the floor's reaction at the plug's two end nodes
# included (+16.7 % in x).

def _plug_flows():
    import numpy as np
    from galerkin import fsi
    from galerkin.navier_stokes import solve_navier_stokes
    fluid, _fmap = fsi.region_submesh(fc.plug_channel(2), "fluid")
    held = dict(fc.plug_flow(), interface=(0.0, 0.0))
    walls = {k: v for k, v in held.items() if k != "outflow"}
    traction = {"outflow": lambda x, y: np.stack([-4.0 + 0.0 * y, 6.0 * (1.0 - 2.0 * y)], axis=-1)}   # c = 40
    held_flow = solve_navier_stokes(fluid, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=held)
    open_flow = solve_navier_stokes(fluid, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=walls,
                                    traction=traction)
    return fluid, held, held_flow, walls, traction, open_flow


def _exact(tag, c):
    return {"interface": (6.0, -(c - 18.0)), "floor": (12.0, -(2.0 * c - 36.0)), "lid": (18.0, 3.0 * c - 54.0)}[tag]


def _relative(a, b):
    import numpy as np
    return float(np.linalg.norm(np.asarray(a) - np.asarray(b)) / np.linalg.norm(b))


def test_the_boundary_force_beside_other_faces_is_the_exact_force(record_property):
    import numpy as np
    from galerkin import fsi
    fluid, held, held_flow, walls, traction, open_flow = _plug_flows()
    x = np.asarray(fluid.nodes)[:, 0]
    c_held = float(np.mean(np.asarray(held_flow.pressure) + 12.0 * x))
    c_open = float(np.mean(np.asarray(open_flow.pressure) + 12.0 * x))
    assert abs(c_open - 40.0) <= 1e-12 * 40.0
    worst = 0.0
    for flow, c, kw in ((held_flow, c_held, {"prescribed_velocity": held}),
                        (open_flow, c_open, {"prescribed_velocity": walls, "traction": traction})):
        for tag in ("interface", "floor", "lid"):
            f = fsi.fluid_boundary_force(flow, tag, mass_density=1.0, dynamic_viscosity=1.0, **kw)
            worst = max(worst, _relative(f, _exact(tag, c)))
    before = fsi.fluid_boundary_force(held_flow, "interface", mass_density=1.0, dynamic_viscosity=1.0)
    record_property("worst_relative_error", worst)
    record_property("without_keywords", [float(v) for v in before])
    assert worst <= 1e-10, worst
    assert _relative(before, _exact("interface", c_held)) > 0.1             # the residual alone holds the floor's share
    # the union of every wall needs no share taken out: its shared nodes are its own
    union = ("interface", "floor", "lid")
    both = fsi.fluid_boundary_force(held_flow, union, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=held)
    alone = fsi.fluid_boundary_force(held_flow, union, mass_density=1.0, dynamic_viscosity=1.0)
    exact = np.sum([_exact(t, c_held) for t in union], axis=0)
    assert _relative(both, exact) <= 1e-10 and _relative(alone, exact) > 0.01     # inflow and outflow still beside


def test_the_boundary_force_without_the_keywords_is_the_residual_bit_for_bit():
    import numpy as np
    from galerkin import fsi
    _fluid, _held, flow, _walls, _traction, _open = _plug_flows()
    for tags in ("interface", ("interface", "floor")):
        names = (tags,) if isinstance(tags, str) else tags
        on = fsi._tag_dofs(flow.mesh, flow.edges, names)
        R, _c = fsi._fluid_element_residual(flow.mesh, np.asarray(flow.velocity), np.asarray(flow.pressure),
                                            flow.edges, 1.0, 1.0, on.astype(float))
        f = fsi.fluid_boundary_force(flow, tags, mass_density=1.0, dynamic_viscosity=1.0)
        assert np.asarray(f).tobytes() == (-R[on].sum(axis=0)).tobytes()


def test_the_steady_boundary_force_with_the_shares_is_the_couplings_interface_force():
    import numpy as np
    from galerkin import fsi
    _fluid, held, flow, _walls, _traction, _open = _plug_flows()
    iface_f = np.unique(flow.mesh.boundary_edges["interface"])
    force = fsi._steady_interface_force(flow, 1.0, 1.0, [t for t in held if t != "interface"], iface_f)
    on = fsi._tag_dofs(flow.mesh, flow.edges, ("interface",))
    f = fsi.fluid_boundary_force(flow, "interface", mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=held)
    assert _relative(f, force[on].sum(axis=0)) <= 1e-12


def test_the_boundary_force_history_beside_other_faces_is_the_exact_force():
    import numpy as np
    from galerkin import fsi
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    fluid, held, _flow, _walls, _traction, _open = _plug_flows()
    in_time = {k: (lambda x, y, t, f=v: f(x, y)) if callable(v) else v for k, v in held.items()}
    r = solve_transient_navier_stokes(fluid, mass_density=1.0, dynamic_viscosity=1.0, time=[0.0, 0.1, 0.2, 0.3],
                                      initial_velocity=fc.plug_flow()["inflow"], prescribed_velocity=in_time)
    x = np.asarray(fluid.nodes)[:, 0]
    c = np.mean(np.asarray(r.pressure) + 12.0 * x, axis=1)
    new = fsi.fluid_boundary_force_history(r, "interface", mass_density=1.0, dynamic_viscosity=1.0,
                                           prescribed_velocity=held)
    old = fsi.fluid_boundary_force_history(r, "interface", mass_density=1.0, dynamic_viscosity=1.0)
    for k in range(3):
        assert _relative(new[k], _exact("interface", c[k])) <= 1e-10, (k, new[k])
        assert _relative(old[k], _exact("interface", c[k])) > 0.1


def test_the_boundary_force_refuses_unknown_tags_in_the_conditions():
    import pytest
    from galerkin import fsi
    _fluid, held, flow, _walls, _traction, _open = _plug_flows()
    with pytest.raises(ValueError, match="nowhere"):
        fsi.fluid_boundary_force(flow, "interface", mass_density=1.0, dynamic_viscosity=1.0,
                                 prescribed_velocity={**held, "nowhere": (0.0, 0.0)})
    with pytest.raises(ValueError, match="must map"):
        fsi.fluid_boundary_force(flow, "interface", mass_density=1.0, dynamic_viscosity=1.0, traction=[1.0, 0.0])
