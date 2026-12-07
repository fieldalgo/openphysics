# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Surface radiation to the surroundings in steady 3D heat (galerkin._radiation3d).

The 3D cases of the registration in docs/packages/galerkin/thermal_radiation.md, with the 2D
gates: a box slab between a fixed temperature and radiation plus convection (linear, so P1 is
nodally exact: 1e-10 of the quartic root); a generating box slab radiating from both faces
(finest relative L2 error of the rise <= 2e-3, observed order >= 1.8, Richardson-extrapolated
mean within 2e-4 of the rise); the component heat balance <= 1e-10; quadratic Newton; zero
emissivity bit for bit; and the named refusals.
"""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

import galerkin._radiation as radiation_module
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import RadiationNewtonError, solve_steady_heat_3d
from test_thermal_radiation import QUADRATIC, _orders, _quadratic, _richardson

CONVERGENCE_ERROR = 2e-3
OBSERVED_ORDER = 1.8
RICHARDSON = 2e-4
BALANCE = 1e-10


def _face_nodes(mesh, tag):
    return [int(i) for i in np.unique(mesh.tagged_faces[tag])]


def _tet_rule(order=4):
    """Conical-product (Duffy) Gauss rule on the unit tetrahedron: barycentric points, weights (sum 1/6)."""
    x, w = np.polynomial.legendre.leggauss(order)
    x, w = (x + 1) / 2, w / 2
    U, V, W = np.meshgrid(x, x, x, indexing="ij")
    WU, WV, WW = np.meshgrid(w, w, w, indexing="ij")
    a = U
    b = V * (1 - U)
    c = W * (1 - U) * (1 - V)
    weights = (WU * WV * WW * (1 - U) ** 2 * (1 - V)).ravel()
    bary = np.column_stack([1 - a.ravel() - b.ravel() - c.ravel(), a.ravel(), b.ravel(), c.ravel()])
    return bary, weights


def _l2_and_mean(mesh, nodal, exact, reference):
    bary, weights = _tet_rule()
    corners = mesh.nodes[mesh.tets]                                    # (T, 4, 3)
    points = np.einsum("qa,tad->tqd", bary, corners)
    fe = nodal[mesh.tets] @ bary.T                                     # (T, Q)
    volume = mesh.volumes()
    w = 6 * volume[:, None] * weights[None, :]
    ex = exact(points)
    error = np.sqrt(np.sum(w * (fe - ex) ** 2))
    size = np.sqrt(np.sum(w * (ex - reference) ** 2))
    return error / size, np.sum(w * fe) / np.sum(w)


SLAB = dict(L=0.1, k=2.0, T_fixed=600.0, eps=0.8, T_rad=300.0, h=10.0, T_conv=290.0)


def _slab(eps=SLAB["eps"], **extra):
    s = SLAB
    mesh = box_mesh(s["L"], 0.02, 0.02, 8, 2, 2)
    return mesh, solve_steady_heat_3d(
        mesh, thermal_conductivity=s["k"], prescribed_temperature={i: s["T_fixed"] for i in _face_nodes(mesh, "x0")},
        convection={"x1": (s["h"], s["T_conv"])}, radiation={"x1": (eps, s["T_rad"])}, **extra)


def _rates_balance(result):
    rates = (result.generated_heat_rate, result.reaction_heat_rate, -result.outward_prescribed_heat_rate,
             -result.outward_convective_heat_rate, -result.outward_radiative_heat_rate)
    return abs(sum(r.sum() for r in rates)) / sum(abs(r).sum() for r in rates)


def test_box_slab_matches_the_quartic_root():
    s = SLAB
    mesh, result = _slab()
    surface = brentq(lambda T: s["k"] * (s["T_fixed"] - T) / s["L"] - s["eps"] * SIGMA * (T ** 4 - s["T_rad"] ** 4)
                     - s["h"] * (T - s["T_conv"]), s["T_conv"], s["T_fixed"], xtol=1e-14, rtol=1e-15)
    exact = s["T_fixed"] + (surface - s["T_fixed"]) * mesh.nodes[:, 0] / s["L"]
    assert np.max(abs(result.temperature - exact)) / surface <= 1e-10
    radiated = result.outward_radiative_heat_rate.sum()
    assert radiated == pytest.approx(s["eps"] * SIGMA * (surface ** 4 - s["T_rad"] ** 4) * 0.02 * 0.02, rel=1e-10)
    assert result.relative_conservation_residual <= BALANCE and _rates_balance(result) <= BALANCE
    ratios = _quadratic(result.newton_residuals)
    assert ratios and min(ratios) >= QUADRATIC, result.newton_residuals


GEN = dict(L=0.05, k=1.5, Q=2e5, eps=0.7, T_amb=310.0)


def test_generating_box_slab_converges_at_second_order():
    g = GEN
    surface = (g["T_amb"] ** 4 + g["Q"] * g["L"] / (2 * g["eps"] * SIGMA)) ** 0.25

    def exact(points):
        x = points[..., 0]
        return surface + g["Q"] / (2 * g["k"]) * x * (g["L"] - x)
    exact_mean = surface + g["Q"] * g["L"] ** 2 / (12 * g["k"])
    errors, means = [], []
    for n in (4, 8, 16, 32):
        side = max(n // 4, 1)
        mesh = box_mesh(g["L"], g["L"] / 4, g["L"] / 4, n, side, side)
        result = solve_steady_heat_3d(mesh, thermal_conductivity=g["k"], prescribed_temperature={},
                                      heat_source_density=g["Q"],
                                      radiation={"x0": (g["eps"], g["T_amb"]), "x1": (g["eps"], g["T_amb"])})
        assert result.relative_conservation_residual <= BALANCE and _rates_balance(result) <= BALANCE
        # all the generated heat leaves by radiation
        assert result.outward_radiative_heat_rate.sum() == pytest.approx(result.generated_heat_rate.sum(), rel=1e-10)
        error, mean = _l2_and_mean(mesh, result.temperature, exact, g["T_amb"])
        errors.append(error)
        means.append(mean)
    rise = exact_mean - g["T_amb"]
    assert errors[-1] <= CONVERGENCE_ERROR, errors
    assert min(_orders(errors)) >= OBSERVED_ORDER, errors
    assert abs(_richardson(means) - exact_mean) / rise <= RICHARDSON, (means, exact_mean)


def test_zero_emissivity_is_bit_identical():
    mesh = box_mesh(0.03, 0.02, 0.02, 3, 2, 2)
    kwargs = dict(thermal_conductivity={name: 2.0 for name in mesh.region_names} if mesh.region_names else 2.0,
                  prescribed_temperature={i: 350.0 for i in _face_nodes(mesh, "z1")}, heat_source_density=1e4,
                  inward_heat_flux={"z0": 500.0}, convection={"x1": (12.0, 300.0)})
    plain = solve_steady_heat_3d(mesh, **kwargs)
    zero = solve_steady_heat_3d(mesh, **kwargs, radiation={"x1": (0.0, 300.0), "y0": (0, 290.0)})
    for name in plain.__dataclass_fields__:
        a, b = getattr(plain, name), getattr(zero, name)
        if name == "outward_radiative_heat_rate":
            assert a is None and np.array_equal(b, np.zeros(mesh.num_nodes))
        elif isinstance(a, np.ndarray):
            assert np.array_equal(a, b), name
        else:
            assert a == b, name


def test_refusals():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    fixed = {i: 500.0 for i in _face_nodes(mesh, "x0")}

    def solve(radiation, prescribed=fixed, **extra):
        return solve_steady_heat_3d(mesh, thermal_conductivity=1.0, prescribed_temperature=prescribed,
                                    radiation=radiation, **extra)
    for pair, message in (((-0.1, 300.0), "emissivity must lie in"), ((1.5, 300.0), "emissivity must lie in"),
                          ((np.nan, 300.0), "finite real scalar"), ((0.5, 0.0), "absolute temperature > 0 K"),
                          ((0.5, -1.0), "absolute temperature > 0 K"), ((0.5 + 0j, 300.0), "finite real scalar"),
                          ((0.5,), "pair"), (0.5, "pair")):
        with pytest.raises(ValueError, match=message):
            solve({"x1": pair})
    with pytest.raises(TypeError, match="SI numbers only"):
        solve({"x1": ("0.5", 300.0)})
    with pytest.raises(ValueError, match="nonempty exterior face tag"):
        solve({"nowhere": (0.5, 300.0)})
    with pytest.raises(ValueError, match="entirely on prescribed-temperature nodes"):
        solve({"x0": (0.5, 300.0)})
    with pytest.raises(ValueError, match="> 0 K"):
        solve({"x1": (0.5, 300.0)}, prescribed={i: 0.0 for i in _face_nodes(mesh, "x0")})
    with pytest.raises(ValueError, match="must map exterior face tags"):
        solve([(0.5, 300.0)])
    with pytest.raises(ValueError, match="not supported with motion"):
        solve({"x1": (0.5, 300.0)}, motion=object())


def test_a_body_held_by_radiation_alone():
    g = GEN
    mesh = box_mesh(g["L"], g["L"] / 4, g["L"] / 4, 8, 2, 2)
    result = solve_steady_heat_3d(mesh, thermal_conductivity=g["k"], prescribed_temperature={},
                                  heat_source_density=g["Q"], radiation={"x1": (g["eps"], g["T_amb"])})
    assert result.outward_radiative_heat_rate.sum() == pytest.approx(g["Q"] * g["L"] ** 3 / 16, rel=1e-10)


def test_nonconvergence_is_a_named_runtime_error(monkeypatch):
    monkeypatch.setattr(radiation_module, "MAX_ITERATIONS", 1)
    with pytest.raises(RadiationNewtonError) as info:
        _slab()
    assert isinstance(info.value, RuntimeError) and len(info.value.history) == 2
    assert not info.value.last_temperature.flags.writeable
