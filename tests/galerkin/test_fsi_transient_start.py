# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_transient_fsi_2d: the consistent start (consistent_start; checks registered 2026-12-22,
stage 4).

- D0 for the start: consistent_start=False (the default) is the stage-3 start: bit-identical to omitting it.
- From rest (the plate cavity of fsi_transient_cases unloaded and at rest, the fluid at rest): the coupled start
  acceleration is zero, and the run equals the dry start's bit for bit.
- The coupled start closes its own balance: at the solid's start acceleration, the fluid's acceleration problem on
  the start mesh (with that interface acceleration) gives a force for which the solid's acceleration is the same,
  to the coupling tolerance (added-mass block channel of M at p = 1).
- The flag is refused unless True or False.
The registered gate E0 (M's start acceleration within 3 % of the inviscid impulsive closed form, and its
alternating part within 2 %) is judged in the study records, not here.
"""
import numpy as np
import pytest

import fsi_transient_cases as c
import galerkin.fsi as fsi
from galerkin import _transient_flow as flow
from galerkin.fsi import solve_transient_fsi_2d

WALL = {"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}


def _cavity(u0=None, **change):
    mesh = c.plate_cavity()
    kw = dict(mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, prescribed_velocity=WALL, youngs_modulus=c.E_S,
              poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S, prescribed_displacement={"clamp": (0.0, 0.0)},
              time=np.arange(4) * 0.01, initial_displacement=u0)
    kw.update(change)
    return mesh, kw


def _arrays(r):
    return [np.asarray(r.solid.displacement), np.asarray(r.solid.velocity), np.asarray(r.flow.velocity),
            np.asarray(r.flow.pressure)]


def test_the_default_start_is_the_stage3_start():
    mesh = c.plate_cavity()
    _solid, u0, _q = c.plate_start(mesh)
    m, kw = _cavity(u0)
    a, b = solve_transient_fsi_2d(m, **kw), solve_transient_fsi_2d(m, **kw, consistent_start=False)
    for x, y in zip(_arrays(a), _arrays(b)):
        assert np.array_equal(x, y)


def test_from_rest_the_coupled_start_is_zero():
    m, kw = _cavity(None, body_force_density=None)
    dry = solve_transient_fsi_2d(m, **kw)
    coupled = solve_transient_fsi_2d(m, **kw, consistent_start=True)
    for x, y in zip(_arrays(dry), _arrays(coupled)):
        assert np.array_equal(x, y)
    assert np.max(np.abs(np.asarray(coupled.solid.displacement))) == 0.0


def test_the_coupled_start_closes_its_balance():
    mesh = c.block_channel(1)
    _solid, u0, _face = c.block_start(mesh, 1.0)
    fluid, fmap = fsi.region_submesh(mesh, "fluid")
    solid, smap = fsi.region_submesh(mesh, "solid")
    t, dt = flow.times(np.arange(2) * 0.004)
    lam, mus = fsi._lame(c.E_B, c.NU_B)
    coupled = fsi._Coupling(fluid, fmap, solid, smap, t, dt, 1.0, c.MU_M, {"wall": (0.0, 0.0)}, ["outlet"], lam, mus,
                            c.RHO_B, {"clamp": (0.0, 0.0)}, None, None, u0, None, "iqn-ils", 1e-6, 200, 8, "area", 2,
                            None, True)
    dry = fsi._Coupling(fluid, fmap, solid, smap, t, dt, 1.0, c.MU_M, {"wall": (0.0, 0.0)}, ["outlet"], lam, mus,
                        c.RHO_B, {"clamp": (0.0, 0.0)}, None, None, u0, None, "iqn-ils", 1e-6, 200, 8, "area", 2)
    assert coupled.start_history[-1] <= 1e-6
    a_coupled, a_dry = coupled.d_of(coupled.sstep.a), dry.d_of(dry.sstep.a)
    assert np.max(np.abs(a_coupled)) < 1e-2 * np.max(np.abs(a_dry))      # the fluid's added mass is in it
    # the generalized-alpha force of the committed state includes the start's fluid force
    assert np.max(np.abs(coupled.sstep.f_prev - dry.sstep.f_prev)) > 0.0


@pytest.mark.parametrize("bad", [1, "yes", None])
def test_the_flag_is_refused_unless_a_bool(bad):
    m, kw = _cavity(None)
    with pytest.raises((ValueError, TypeError), match="consistent_start"):
        solve_transient_fsi_2d(m, **kw, consistent_start=bad)


def test_a_start_on_a_moving_interface_is_refused():
    """With the interface moving at time[0] the fluid's start acceleration needs B a_f = -(dB/dt) u0, which the
    coupled start does not form; an earlier version solved B a_f = 0 and returned a wrong start without warning."""
    m, kw = _cavity(None)
    solid, _smap = fsi.region_submesh(m, "solid")
    from galerkin import _p2_geometry as p2
    v0 = np.zeros((p2.space(solid).size, 2))
    v0[:, 0] = 1e-3
    with pytest.raises(ValueError, match="interface at rest"):
        solve_transient_fsi_2d(m, **kw, initial_solid_velocity=v0, consistent_start=True)
    solve_transient_fsi_2d(m, **dict(kw, time=np.arange(2) * 0.01), initial_solid_velocity=v0)   # the default start still runs
