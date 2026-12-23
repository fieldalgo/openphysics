# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fsi.solve_transient_fsi_2d: refusals and determinism (checks registered 2026-12-22, stage 3).

- N: input refusals naming the argument, among them an incompressible fluid enclosed by prescribed velocities and the
  deforming solid (no solution for a moving interface: refused by name, not hidden by the pressure gauge); two runs of
  5 steps on the plate cavity of fsi_transient_cases are bit-identical, and IQN-ILS and Aitken reach the same state to
  the coupling tolerance.
- The coupling's interface force equals the transient flow's wall_force_per_depth on the interface to 1e-11
  (added 2026-12-22, once that field was in the base).
"""
import hashlib

import numpy as np
import pytest

import fsi_transient_cases as c
from galerkin.fsi import FsiConvergenceError, solve_transient_fsi_2d

WALL = {"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}


@pytest.fixture(scope="module")
def cavity():
    mesh = c.plate_cavity()
    _solid, u0, _q = c.plate_start(mesh)
    return mesh, u0


def _base(cavity, **change):
    mesh, u0 = cavity
    kw = dict(mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, prescribed_velocity=WALL, youngs_modulus=c.E_S,
              poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S, prescribed_displacement={"clamp": (0.0, 0.0)},
              time=np.arange(6) * 0.01, initial_displacement=u0)
    kw.update(change)
    return mesh, kw


def test_n_an_enclosed_fluid_is_refused(cavity):
    mesh, kw = _base(cavity, prescribed_velocity=dict(WALL, open=(0.0, 0.0)))
    with pytest.raises(ValueError, match="is enclosed"):
        solve_transient_fsi_2d(mesh, **kw)


@pytest.mark.parametrize("change, error, words", [
    ({"coupling": "newton"}, ValueError, 'coupling must be "iqn-ils" or "aitken"'),
    ({"iteration_limit": 0}, ValueError, "iteration_limit must be an integer >= 1"),
    ({"reuse_steps": -1}, ValueError, "reuse_steps must be an integer >= 0"),
    ({"relative_tolerance": 0.0}, ValueError, "relative_tolerance must be finite and > 0"),
    ({"solid_mass_density": -1.0}, ValueError, "solid_mass_density must be finite and > 0"),
    ({"time": np.array([0.0, 0.01, 0.03])}, ValueError, "uniformly spaced"),
    ({"mesh_stiffness": "soft"}, ValueError, 'mesh_stiffness must be "area" or "uniform"'),
    ({"prescribed_velocity": "walls"}, TypeError, "prescribed_velocity"),
    ({"iteration_limit": "50"}, TypeError, "iteration_limit"),
    ({"initial_velocity": np.zeros((3, 2))}, ValueError, "initial_velocity must be a finite"),
])
def test_n_refusals(cavity, change, error, words):
    mesh, kw = _base(cavity, **change)
    with pytest.raises(error) as err:
        solve_transient_fsi_2d(mesh, **kw)
    assert words in str(err.value)


def test_n_a_too_small_iteration_limit_names_the_step(cavity):
    mesh, kw = _base(cavity, iteration_limit=1, relative_tolerance=1e-12)
    with pytest.raises(FsiConvergenceError, match="time step 1"):
        solve_transient_fsi_2d(mesh, **kw)


def _digest(r):
    arrays = [r.flow.velocity, r.flow.pressure, r.flow.node_coordinates, r.solid.displacement, r.solid.velocity]
    return hashlib.sha256(b"".join(np.ascontiguousarray(a).tobytes() for a in arrays)).hexdigest()


def test_n_runs_are_bit_identical_and_the_couplings_agree(cavity):
    mesh, kw = _base(cavity)
    first, second = solve_transient_fsi_2d(mesh, **kw), solve_transient_fsi_2d(mesh, **kw)
    assert _digest(first) == _digest(second)
    aitken = solve_transient_fsi_2d(mesh, **dict(kw, coupling="aitken"))
    tip = lambda r: r.solid.evaluate([(0.4, 0.5)])[-1, 0]                     # noqa: E731
    assert np.allclose(tip(aitken), tip(first), rtol=1e-5, atol=1e-9)
    assert len(first.coupling_iterations) == 5 and max(first.coupling_iterations) <= 100


def test_the_interface_force_equals_the_transient_flow_wall_force(cavity, monkeypatch):
    """The coupling's force on the interface (its own residual with inertia, galerkin.fsi._interface_force) against
    wall_force_per_depth of galerkin.transient_navier_stokes, an independent computation of the same force: the fluid
    alone on the coupled run's mesh motion with the coupled run's interface velocity, 5 steps of the plate cavity.
    They agree to 1e-11 of the force: the two fluid solves themselves differ by about 3e-13 of the velocity, since the
    standalone solve takes the interface value from the scheme's BDF2 formula and the coupling from its difference
    form, equal up to rounding."""
    from scipy.spatial import cKDTree

    import galerkin.fsi as fsi
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes

    mesh, kw = _base(cavity)
    loads, plain_force, plain_step = [], fsi._interface_force, fsi._Coupling.step

    def capture(*a, **k):
        capture.last = plain_force(*a, **k)
        return capture.last

    def step(self, k):
        plain_step(self, k)
        loads.append(capture.last.sum(axis=0))        # the last force of a step is that of its converged iterate
    monkeypatch.setattr(fsi, "_interface_force", capture)
    monkeypatch.setattr(fsi._Coupling, "step", step)
    r = solve_transient_fsi_2d(mesh, **kw)
    monkeypatch.undo()
    fluid, time = r.flow.mesh, np.asarray(r.time)
    X, xs, ws, e = (np.asarray(fluid.nodes), np.asarray(r.flow.node_coordinates), np.asarray(r.flow.mesh_velocity),
                    np.asarray(r.flow.edges))
    tables = [(cKDTree(np.concatenate([xs[k], 0.5 * (xs[k][e[:, 0]] + xs[k][e[:, 1]])])),
               np.concatenate([ws[k], 0.5 * (ws[k][e[:, 0]] + ws[k][e[:, 1]])])) for k in range(len(time))]

    def interface(x, y, t):
        tree, values = tables[int(round((t - time[0]) / (time[1] - time[0])))]
        dist, idx = tree.query(np.stack([np.ravel(x), np.ravel(y)], axis=-1))
        assert np.max(dist) <= 1e-12
        return values[idx].reshape(np.shape(x) + (2,))
    alone = solve_transient_navier_stokes(fluid, mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, time=time,
                                          initial_velocity=np.zeros((len(X) + len(e), 2)),
                                          prescribed_velocity=dict(WALL, interface=interface),
                                          mesh_displacement=xs - X[None])
    wall = np.asarray(alone.wall_force_per_depth["interface"])
    coupled = np.array(loads)
    assert coupled.shape == wall.shape == (len(time) - 1, 2)
    assert np.max(np.abs(coupled - wall)) <= 1e-11 * np.max(np.abs(wall)), np.max(np.abs(coupled - wall))


def test_n_a_solid_sliding_along_a_wall_is_refused_with_step_cause_and_remedy():
    """The block of the added-mass channel moved along the channel walls by its clamp: the interface's corner nodes
    slide along the no-slip walls. An earlier version stopped with the flow solver's bare "two different values"."""
    m = c.block_channel(1)

    def slide(x, y, t):
        return np.stack(np.broadcast_arrays(0.02 * t + 0 * x, 0 * x), -1)
    with pytest.raises(ValueError) as err:
        solve_transient_fsi_2d(m, mass_density=1.0, dynamic_viscosity=c.MU_M, prescribed_velocity={"wall": (0.0, 0.0)},
                               youngs_modulus=c.E_B, poisson_ratio=c.NU_B, solid_mass_density=c.RHO_B,
                               prescribed_displacement={"clamp": slide}, time=np.arange(3) * 0.5)
    text = str(err.value)
    assert "time step 1" in text and "slides along" in text and "['wall']" in text and "prescribed_displacement" in text


def _maps(mesh):
    import galerkin.fsi as fsi
    fluid, fmap = fsi.region_submesh(mesh, "fluid")
    solid, smap = fsi.region_submesh(mesh, "solid")
    from galerkin import _p2_geometry as p2
    return fluid, solid, p2.space(fluid).size, p2.space(solid).size, fsi._interface_maps(fluid, fmap, solid, smap)


def test_g1_the_straight_interface_transfer_does_no_work(cavity):
    """F1b G1 (straight_interface=True): the solid's load is the transpose of the velocity transfer T (the fluid gets the solid's vertex values,
    and their mean at its straight edges' midpoints), so sum F . (T v) over the fluid equals sum (T^T F) . v over the
    solid for any fields, to 1e-12; the solid's own midpoint values do not enter. The earlier transfer loaded the
    solid's midpoints with the fluid's midpoint force and did work F_mid . (v_mid - mean)."""
    import galerkin.fsi as fsi
    mesh, _u0 = cavity
    _fluid, _solid, n2f, n2s, (iface_f, iface_s, pairs) = _maps(mesh)
    rng = np.random.default_rng(7)
    for _ in range(3):
        F = rng.standard_normal((n2f, 2))
        v = rng.standard_normal((n2s, 2))
        Tv = np.zeros((n2f, 2))
        Tv[iface_f] = v[iface_s]
        Tv[pairs[:, 0]] = 0.5 * (v[pairs[:, 2]] + v[pairs[:, 3]])
        rows = np.concatenate([iface_f, pairs[:, 0]])
        fluid_work = float(np.sum(F[rows] * Tv[rows]))
        solid_work = float(np.sum(fsi._to_solid(F, n2s, iface_f, iface_s, pairs, True) * v))
        scale = float(np.sum(np.abs(F[rows] * Tv[rows])))
        assert abs(fluid_work - solid_work) <= 1e-12 * scale
        earlier = fsi._to_solid(F, n2s, iface_f, iface_s, pairs)  # the default: the midpoint force on the midpoint
        assert abs(fluid_work - float(np.sum(earlier * v))) > 1e-3 * scale


def test_g1_on_a_straight_step_the_booked_fluid_power_is_the_solids(cavity, monkeypatch):
    """F1b G1 on a converged step of E with straight_interface=True (started from the tied deflection): the booked fluid power, the load times the fluid's own interface velocity w,
    equals the solid's load (T^T F) times w at the matching solid vertices, to 1e-12."""
    import galerkin.fsi as fsi
    seen = []
    original = fsi._to_solid

    def spy(force_f, n2s, iface_f, iface_s, pairs, straight=False):
        out = original(force_f, n2s, iface_f, iface_s, pairs, straight)
        seen.append(out)
        return out
    monkeypatch.setattr(fsi, "_to_solid", spy)
    mesh, kw = _base(cavity, time=np.arange(3) * 0.01)
    kw["initial_displacement"] = c.plate_start(mesh, straight=True)[1]
    r = solve_transient_fsi_2d(mesh, **kw, straight_interface=True)
    _fluid, _solid, _n2f, n2s, (iface_f, iface_s, _pairs) = _maps(mesh)
    w = np.asarray(r.flow.mesh_velocity)[-1]
    w_v = np.zeros((n2s, 2))
    w_v[iface_s] = w[iface_f]
    booked = float(np.asarray(r.interface_power_fluid)[-1])
    solid_side = float(np.sum(seen[-1] * w_v))
    assert abs(booked - solid_side) <= 1e-12 * float(np.sum(np.abs(seen[-1] * w_v)))


def test_the_straight_interface_warns_on_elongated_wetted_cells(cavity):
    """The plate cavity's plate has 0.05 x 0.0125 cells (aspect ratio about 4) with every edge wetted: the straight
    interface warns, naming the ratio; the default transfer does not."""
    import warnings
    mesh, kw = _base(cavity, time=np.arange(2) * 0.01)
    kw["initial_displacement"] = c.plate_start(mesh, straight=True)[1]
    with pytest.warns(UserWarning, match="aspect ratio 4"):
        solve_transient_fsi_2d(mesh, **kw, straight_interface=True)
    mesh, kw = _base(cavity, time=np.arange(2) * 0.01)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        solve_transient_fsi_2d(mesh, **kw)


@pytest.mark.parametrize("straight", [False, True])
def test_the_coupled_state_pickles(cavity, straight):
    """A coupled state can be pickled (a checkpoint), with or without the straight interface; the solid's cached mass
    factorization is dropped and rebuilt."""
    import pickle

    import galerkin.fsi as fsi
    from galerkin import _transient_flow as flow
    mesh, u0 = cavity
    fluid, fmap = fsi.region_submesh(mesh, "fluid")
    solid, smap = fsi.region_submesh(mesh, "solid")
    t, dt = flow.times(np.arange(3) * 0.01)
    lam, mus = fsi._lame(c.E_S, c.NU_S)
    start = c.plate_start(mesh, straight=True)[1] if straight else u0
    coupled = fsi._Coupling(fluid, fmap, solid, smap, t, dt, c.RHO_F, c.MU_F, WALL, ["open"], lam, mus, c.RHO_S,
                            {"clamp": (0.0, 0.0)}, None, None, start, None, "iqn-ils", 1e-6, 100, 8, "area", 2, None,
                            False, straight)
    coupled.step(1)
    again = pickle.loads(pickle.dumps(coupled))
    again.step(2)
    coupled.step(2)
    assert np.array_equal(again.sstep.u, coupled.sstep.u)
