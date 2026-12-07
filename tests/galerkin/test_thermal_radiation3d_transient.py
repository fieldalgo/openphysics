# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Surface radiation in transient 3D heat (galerkin._radiation3d.integrate_radiating).

The registered cases (docs/packages/galerkin/thermal_radiation.md), with the gates of the 2D
transient solve:

- T1 lumped cooling of a 1 cm cube radiating from its six faces (k = 1e6 W/(m K), Biot about
  3e-7), 1000 -> 500 K against the exact t(T): first order in time (>= 0.9), finest error <= 2e-3
  of the drop, first-order Richardson <= 2e-4; the same to a vanishing ambient against its closed
  form;
- T2 a box slab equals the 2D slab: the 3D and 2D surface temperature histories (same nx and time
  grid) differ by a gap that shrinks at order >= 1.8 and is <= 2e-3 of the drop at nx = 64; after
  a long time the transient state equals the steady 3D radiating solve to 1e-8;
- T3 every interval's heat balance <= 1e-10; T4 quadratic Newton; T5 zero emissivity bit for bit
  and the named refusals.
"""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat import solve_transient_heat
from galerkin.transient_heat3d import solve_transient_heat_3d
from test_thermal_radiation import QUADRATIC, _orders, _quadratic

CONVERGENCE_ERROR = 2e-3
RICHARDSON = 2e-4
BALANCE = 1e-10

CUBE = dict(side=0.01, k=1e6, rc=1e5, eps=0.9, T_amb=300.0, T0=1000.0, T_end=500.0)


def _face_nodes(mesh, tag):
    return [int(i) for i in np.unique(mesh.tagged_faces[tag])]


def _cooling_time(T):
    c, a, T0 = CUBE, CUBE["T_amb"], CUBE["T0"]
    scale = c["rc"] * c["side"] / (6 * c["eps"] * SIGMA)             # rho c V / (eps sigma A), A/V = 6/side
    return scale / (4 * a ** 3) * (np.log((T0 - a) * (T + a) / ((T0 + a) * (T - a)))
                                   - 2 * (np.arctan(T0 / a) - np.arctan(T / a)))


def _cube(steps, ambient=CUBE["T_amb"], end_time=None):
    c = CUBE
    mesh = box_mesh(c["side"], c["side"], c["side"], 2, 2, 2)
    end_time = _cooling_time(c["T_end"]) if end_time is None else end_time
    return solve_transient_heat_3d(mesh, thermal_conductivity=c["k"], volumetric_heat_capacity=c["rc"],
                                   time=np.linspace(0.0, end_time, steps + 1),
                                   initial_temperature=np.full(mesh.num_nodes, c["T0"]),
                                   radiation={tag: (c["eps"], ambient) for tag in mesh.tagged_faces})


def _balance(result):
    """Largest normalized per-interval defect of storage = generated + reaction - G - C - R."""
    terms = (result.generated_heat_rate, result.reaction_heat_rate, -result.outward_prescribed_heat_rate,
             -result.outward_convective_heat_rate, -result.outward_radiative_heat_rate, -result.heat_storage_rate)
    defect = abs(sum(t.sum(axis=1) for t in terms))
    scale = sum(abs(t).sum(axis=1) for t in terms)
    return float(np.max(defect / scale))


def test_t1_lumped_cube_cools_at_first_order():
    c = CUBE
    drop = c["T0"] - c["T_end"]
    errors = []
    for steps in (50, 100, 200, 400):
        result = _cube(steps)
        assert _balance(result) <= BALANCE
        assert np.ptp(result.temperature[-1]) <= 1e-5 * c["T_end"]                 # lumped
        errors.append(float(np.mean(result.temperature[-1])) - c["T_end"])
    assert min(_orders([abs(e) for e in errors])) >= 0.9, errors
    assert abs(errors[-1]) / drop <= CONVERGENCE_ERROR, errors
    assert abs(2 * errors[-1] - errors[-2]) / drop <= RICHARDSON, errors


def test_t1_cooling_to_a_vanishing_ambient():
    c = CUBE
    end = 20.0
    exact = c["T0"] * (1 + 3 * c["eps"] * SIGMA * (6 / c["side"]) * c["T0"] ** 3 * end / c["rc"]) ** (-1 / 3)
    errors = [float(np.mean(_cube(steps, ambient=1e-12, end_time=end).temperature[-1])) - exact
              for steps in (100, 200, 400)]
    assert min(_orders([abs(e) for e in errors])) >= 0.9, errors
    assert abs(2 * errors[-1] - errors[-2]) / (c["T0"] - exact) <= RICHARDSON, errors


SLAB = dict(L=0.1, W=0.02, k=2.0, rc=2e6, T_fixed=600.0, eps=0.8, T_rad=300.0, h=10.0, T_conv=290.0)


def _slab3d(nx, times):
    s = SLAB
    mesh = box_mesh(s["L"], s["W"], s["W"], nx, 2, 2)
    return mesh, solve_transient_heat_3d(
        mesh, thermal_conductivity=s["k"], volumetric_heat_capacity=s["rc"], time=times,
        initial_temperature=np.full(mesh.num_nodes, s["T_fixed"]),
        prescribed_temperature={i: s["T_fixed"] for i in _face_nodes(mesh, "x0")},
        convection={"x1": (s["h"], s["T_conv"])}, radiation={"x1": (s["eps"], s["T_rad"])})


def test_t2_box_slab_equals_the_2d_slab():
    s = SLAB
    times = np.linspace(0.0, 2000.0, 41)
    gaps = []
    for nx in (8, 16, 32, 64):
        mesh3, ours = _slab3d(nx, times)
        mesh2 = rectangle_mesh(s["L"], s["W"], nx, 2)
        plane = solve_transient_heat(
            mesh2, thermal_conductivity=s["k"], volumetric_heat_capacity=s["rc"], time=times,
            initial_temperature=np.full(mesh2.num_nodes, s["T_fixed"]),
            prescribed_temperature={int(i): s["T_fixed"] for i in np.unique(mesh2.boundary["left"])},
            convection={"right": (s["h"], s["T_conv"])}, radiation={"right": (s["eps"], s["T_rad"])})
        assert _balance(ours) <= BALANCE
        surface3 = ours.temperature[:, _face_nodes(mesh3, "x1")].mean(axis=1)
        surface2 = plane.temperature[:, np.unique(mesh2.boundary["right"])].mean(axis=1)
        gaps.append(float(np.max(abs(surface3 - surface2)) / np.max(s["T_fixed"] - surface2)))
    assert min(_orders(gaps)) >= 1.8, gaps
    assert gaps[-1] <= CONVERGENCE_ERROR, gaps


def test_t2_long_time_state_is_the_steady_radiating_solve():
    s = SLAB
    times = np.concatenate([[0.0], np.geomspace(10.0, 1e7, 60)])
    mesh, ours = _slab3d(16, times)
    steady = solve_steady_heat_3d(mesh, thermal_conductivity=s["k"],
                                  prescribed_temperature={i: s["T_fixed"] for i in _face_nodes(mesh, "x0")},
                                  convection={"x1": (s["h"], s["T_conv"])}, radiation={"x1": (s["eps"], s["T_rad"])})
    assert np.max(abs(ours.temperature[-1] - steady.temperature)) / np.max(steady.temperature) <= 1e-8
    assert _balance(ours) <= BALANCE


def test_t4_newton_is_quadratic():
    _, ours = _slab3d(16, np.linspace(0.0, 2000.0, 41))
    ratios = [r for history in ours.newton_residuals for r in _quadratic(history)]
    assert ratios and min(ratios) >= QUADRATIC, ours.newton_residuals[:3]
    assert len(ours.newton_residuals) == 40


def test_t5_zero_emissivity_is_bit_identical():
    mesh = box_mesh(0.03, 0.02, 0.02, 3, 2, 2)
    kwargs = dict(thermal_conductivity=2.0, volumetric_heat_capacity=1e6, time=np.linspace(0, 50.0, 6),
                  initial_temperature=np.full(mesh.num_nodes, 350.0),
                  prescribed_temperature={i: 350.0 for i in _face_nodes(mesh, "z1")}, heat_source_density=1e4,
                  inward_heat_flux={"z0": 500.0}, convection={"x1": (12.0, 300.0)})
    plain = solve_transient_heat_3d(mesh, **kwargs)
    zero = solve_transient_heat_3d(mesh, **kwargs, radiation={"x1": (0.0, 300.0), "y0": (0, 290.0)})
    for name in plain.__dataclass_fields__:
        a, b = getattr(plain, name), getattr(zero, name)
        if name == "outward_radiative_heat_rate":
            assert a is None and np.array_equal(b, np.zeros((5, mesh.num_nodes)))
        elif isinstance(a, np.ndarray):
            assert np.array_equal(a, b), name
        else:
            assert a == b, name


def test_t5_refusals():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    fixed = {i: 500.0 for i in _face_nodes(mesh, "x0")}

    def solve(radiation, initial=500.0, prescribed=fixed, **extra):
        start = np.full(mesh.num_nodes, initial) if np.ndim(initial) == 0 else initial
        return solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                       time=[0.0, 1.0], initial_temperature=start,
                                       prescribed_temperature=prescribed, radiation=radiation, **extra)
    for pair, message in (((-0.1, 300.0), "emissivity must lie in"), ((1.5, 300.0), "emissivity must lie in"),
                          ((np.nan, 300.0), "finite real scalar"), ((0.5, 0.0), "absolute temperature > 0 K"),
                          ((0.5 + 0j, 300.0), "finite real scalar"), ((0.5,), "pair")):
        with pytest.raises(ValueError, match=message):
            solve({"x1": pair})
    with pytest.raises(TypeError, match="SI numbers only"):
        solve({"x1": ("0.5", 300.0)})
    with pytest.raises(ValueError, match="nonempty exterior face tag"):
        solve({"nowhere": (0.5, 300.0)})
    with pytest.raises(ValueError, match="entirely on prescribed-temperature nodes"):
        solve({"x0": (0.5, 300.0)})
    with pytest.raises(ValueError, match="initial_temperature gives"):
        solve({"x1": (0.5, 300.0)}, initial=-1.0, prescribed={})
    with pytest.raises(ValueError, match="prescribed_temperature gives"):
        start = np.full(mesh.num_nodes, 500.0)
        start[_face_nodes(mesh, "x0")] = 0.0
        solve({"x1": (0.5, 300.0)}, initial=start, prescribed={i: 0.0 for i in _face_nodes(mesh, "x0")})
    with pytest.raises(ValueError, match="must match prescribed_temperature"):
        solve({"x1": (0.5, 300.0)}, initial=400.0)
