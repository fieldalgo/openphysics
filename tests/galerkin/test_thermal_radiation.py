# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Surface radiation to the surroundings in 2D heat conduction (steady and transient).

The boundary loses q = emissivity * sigma * (T^4 - T_ambient^4) (galerkin._radiation). The
gates were registered before the implementation was measured
(docs/packages/galerkin/thermal_radiation.md):

- a slab between a fixed temperature and radiation plus convection is linear, so P1 is
  nodally exact: the surface temperature matches the root of the quartic balance to 1e-10;
- generating slab radiating on both faces, axisymmetric solid cylinder radiating and convecting
  from its side, and a 2D manufactured field (radiation, convection and a correcting flux on
  the same edges): finest relative L2 error <= 2e-3 of the temperature rise, observed order
  >= 1.8, and the Richardson-extrapolated mean temperature within 2e-4 of the rise;
- small rises: the radiating solution approaches the Robin solution with
  h_rad = 4 emissivity sigma T_ambient^3, with a difference proportional to the rise;
- lumped cooling by radiation (Biot ~ 5e-7) against the exact t(T): backward Euler is first
  order (>= 0.9), the finest error <= 2e-3 of the drop, the Richardson value <= 2e-4;
- every solve: component heat balance generated + reaction - G - C - R (- storage) <= 1e-10;
  Newton converges quadratically; every emissivity 0 reproduces the solve without radiation
  bit for bit; and the named refusals.
"""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

import galerkin._radiation as radiation_module
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import RadiationNewtonError, solve_steady_heat
from galerkin.transient_heat import TransientHeatStepError, solve_transient_heat

CONVERGENCE_ERROR = 2e-3
OBSERVED_ORDER = 1.8
RICHARDSON = 2e-4
BALANCE = 1e-10
QUADRATIC = 1.8


# --- helpers ------------------------------------------------------------------------------

def _nodes(mesh, tag):
    return [int(i) for i in np.unique(mesh.boundary[tag])]


def _midpoint_rule(mesh, weight=None):
    """(points (M,3,2), weights (M,3)) of the edge-midpoint rule (exact for quadratics)."""
    p, t = mesh.nodes, mesh.triangles
    corners = p[t]
    mids = np.stack([(corners[:, 0]+corners[:, 1])/2, (corners[:, 1]+corners[:, 2])/2,
                     (corners[:, 2]+corners[:, 0])/2], axis=1)
    d1, d2 = corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0]
    area = 0.5*abs(d1[:, 0]*d2[:, 1]-d1[:, 1]*d2[:, 0])
    w = np.repeat(area[:, None]/3, 3, axis=1)
    if weight is not None:
        w = w*weight(mids)
    return mids, w


def _fe_at_midpoints(mesh, nodal):
    t = mesh.triangles
    v = nodal[t]
    return np.stack([(v[:, 0]+v[:, 1])/2, (v[:, 1]+v[:, 2])/2, (v[:, 2]+v[:, 0])/2], axis=1)


def _l2_and_mean(mesh, nodal, exact, reference, weight=None):
    """(relative L2 error of the rise, FE mean temperature) with the midpoint rule.

    The midpoint values of the exact field use the exact function, so the L2 error is
    accurate to the rule's own (second) order, which the finest-mesh errors dominate.
    """
    points, w = _midpoint_rule(mesh, weight)
    fe = _fe_at_midpoints(mesh, nodal)
    ex = exact(points)
    error = np.sqrt(np.sum(w*(fe-ex)**2))
    size = np.sqrt(np.sum(w*(ex-reference)**2))
    return error/size, np.sum(w*fe)/np.sum(w)


def _orders(errors):
    return [np.log2(a/b) for a, b in zip(errors[:-1], errors[1:])]


def _richardson(means):
    return (4*means[-1]-means[-2])/3


def _check_balance_steady(result, rates):
    terms = [getattr(result, name) for name in rates]
    generated, reaction, prescribed, convective, radiative = terms
    defect = np.sum(generated+reaction-prescribed-convective-radiative)
    scale = sum(np.sum(abs(a)) for a in terms)
    assert abs(defect) <= BALANCE*scale, (defect, scale)


PLANAR_RATES = ("generated_heat_rate_per_depth", "reaction_heat_rate_per_depth",
                "outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth",
                "outward_radiative_heat_rate_per_depth")
AXI_RATES = tuple(name.removesuffix("_per_depth") for name in PLANAR_RATES)


def _quadratic(history):
    """Observed orders log(e_k+1/e_k)/log(e_k/e_k-1) in the asymptotic range.

    ``history`` holds the free residuals on one common scale. A triple counts when its first
    residual is already below 1e-2 (the first step from a far initial field is not asymptotic)
    and its last is at least 100 times the history's floor (the rounding level it ends at).
    """
    floor = min(history)
    return [np.log(c/b)/np.log(b/a) for a, b, c in zip(history, history[1:], history[2:])
            if a < 1e-2 and c >= 100*floor]


# --- 1. slab: fixed temperature on one face, radiation and convection on the other -------

SLAB = dict(L=0.1, k=2.0, T_fixed=600.0, eps=0.8, T_rad=300.0, h=10.0, T_conv=290.0)


def _slab_surface():
    s = SLAB
    return brentq(lambda T: s["k"]*(s["T_fixed"]-T)/s["L"]-s["eps"]*SIGMA*(T**4-s["T_rad"]**4)
                  - s["h"]*(T-s["T_conv"]), s["T_conv"], s["T_fixed"], xtol=1e-14, rtol=1e-15)


def _slab(n=8, eps=SLAB["eps"]):
    s = SLAB
    mesh = rectangle_mesh(s["L"], 0.02, n, 2)
    return mesh, solve_steady_heat(mesh, thermal_conductivity=s["k"],
                                   prescribed_temperature={i: s["T_fixed"] for i in _nodes(mesh, "left")},
                                   convection={"right": (s["h"], s["T_conv"])},
                                   radiation={"right": (eps, s["T_rad"])})


def test_slab_matches_the_quartic_root_and_balances():
    mesh, result = _slab()
    surface = _slab_surface()
    x = mesh.nodes[:, 0]
    exact = SLAB["T_fixed"]+(surface-SLAB["T_fixed"])*x/SLAB["L"]
    assert np.max(abs(result.temperature-exact))/surface <= 1e-10
    # the radiated rate is the exact surface flux times the edge length
    radiated = np.sum(result.outward_radiative_heat_rate_per_depth)
    assert radiated == pytest.approx(SLAB["eps"]*SIGMA*(surface**4-SLAB["T_rad"]**4)*0.02, rel=1e-10)
    _check_balance_steady(result, PLANAR_RATES)
    ratios = _quadratic(result.newton_residuals)
    assert ratios and min(ratios) >= QUADRATIC, result.newton_residuals


def test_slab_surface_root_is_the_high_precision_root():
    mpmath = pytest.importorskip("mpmath")
    s = SLAB
    with mpmath.workdps(40):
        sigma = mpmath.mpf(SIGMA)
        root = mpmath.findroot(lambda T: s["k"]*(s["T_fixed"]-T)/s["L"]-s["eps"]*sigma*(T**4-s["T_rad"]**4)
                               - s["h"]*(T-s["T_conv"]), 450)
        assert abs(float(root)-_slab_surface())/float(root) <= 1e-14


# --- 2. generating slab radiating from both faces ----------------------------------------

GEN = dict(L=0.05, k=1.5, Q=2e5, eps=0.7, T_amb=310.0)


def _generating_exact():
    g = GEN
    surface = (g["T_amb"]**4+g["Q"]*g["L"]/(2*g["eps"]*SIGMA))**0.25
    return surface, lambda pts: surface+g["Q"]/(2*g["k"])*pts[..., 0]*(g["L"]-pts[..., 0])


def test_generating_slab_converges_at_second_order():
    g = GEN
    surface, exact = _generating_exact()
    exact_mean = surface+g["Q"]*g["L"]**2/(12*g["k"])
    errors, means = [], []
    for n in (8, 16, 32, 64):
        mesh = rectangle_mesh(g["L"], g["L"]/4, n, max(n//4, 1))
        result = solve_steady_heat(mesh, thermal_conductivity=g["k"], prescribed_temperature={},
                                   heat_source_density=g["Q"],
                                   radiation={"left": (g["eps"], g["T_amb"]), "right": (g["eps"], g["T_amb"])})
        _check_balance_steady(result, PLANAR_RATES)
        error, mean = _l2_and_mean(mesh, result.temperature, exact, g["T_amb"])
        errors.append(error)
        means.append(mean)
    rise = exact_mean-g["T_amb"]
    assert errors[-1] <= CONVERGENCE_ERROR, errors
    assert min(_orders(errors)) >= OBSERVED_ORDER, errors
    assert abs(_richardson(means)-exact_mean)/rise <= RICHARDSON, (means, exact_mean)


# --- 3. small rises: the linearized (Robin) limit ----------------------------------------

def _linearization_gap(rise, eps=0.9, ambient=300.0, k=0.5, L=0.02):
    mesh = rectangle_mesh(L, L/4, 8, 2)
    left = {i: ambient+rise for i in _nodes(mesh, "left")}
    radiating = solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature=left,
                                  radiation={"right": (eps, ambient)})
    h_rad = 4*eps*SIGMA*ambient**3
    robin = solve_steady_heat(mesh, thermal_conductivity=k, prescribed_temperature=left,
                              convection={"right": (h_rad, ambient)})
    right = _nodes(mesh, "right")
    return abs(radiating.temperature[right][0]-robin.temperature[right][0])/(robin.temperature[right][0]-ambient)


def test_small_rises_approach_the_linearized_robin_solution():
    gaps = [_linearization_gap(rise) for rise in (6.0, 3.0, 1.5)]
    for a, b in zip(gaps, gaps[1:]):
        assert a/b == pytest.approx(2.0, rel=0.1), gaps
    assert _linearization_gap(0.03) <= 1e-3      # rise/T_ambient = 1e-4


# --- 4. axisymmetric solid cylinder ------------------------------------------------------

CYL = dict(R=0.02, H=0.01, k=3.0, Q=4e6, eps=0.85, T_rad=300.0, h=25.0, T_conv=295.0)


def _cylinder_surface():
    c = CYL
    return brentq(lambda T: c["Q"]*c["R"]/2-c["eps"]*SIGMA*(T**4-c["T_rad"]**4)-c["h"]*(T-c["T_conv"]),
                  c["T_conv"], 5000.0, xtol=1e-13, rtol=1e-15)


def test_axisymmetric_cylinder_converges_at_second_order():
    c = CYL
    surface = _cylinder_surface()

    def exact(pts):
        return surface+c["Q"]*(c["R"]**2-pts[..., 0]**2)/(4*c["k"])
    exact_mean = surface+c["Q"]*c["R"]**2/(8*c["k"])
    errors, means = [], []
    for n in (8, 16, 32, 64):
        mesh = rectangle_mesh(c["R"], c["H"], n, max(n//2, 1))
        result = solve_steady_heat(mesh, thermal_conductivity=c["k"], prescribed_temperature={},
                                   heat_source_density=c["Q"], convection={"right": (c["h"], c["T_conv"])},
                                   radiation={"right": (c["eps"], c["T_rad"])}, coordinate_system="axisymmetric")
        assert result.outward_radiative_heat_rate is not None
        _check_balance_steady(result, AXI_RATES)
        error, mean = _l2_and_mean(mesh, result.temperature, exact, c["T_rad"],
                                   weight=lambda pts: pts[..., 0])
        errors.append(error)
        means.append(mean)
    rise = exact_mean-c["T_rad"]
    assert errors[-1] <= CONVERGENCE_ERROR, errors
    assert min(_orders(errors)) >= OBSERVED_ORDER, errors
    assert abs(_richardson(means)-exact_mean)/rise <= RICHARDSON, (means, exact_mean)


def test_axisymmetric_heat_leaves_by_radiation_and_convection_only():
    c = CYL
    mesh = rectangle_mesh(c["R"], c["H"], 16, 8)
    result = solve_steady_heat(mesh, thermal_conductivity=c["k"], prescribed_temperature={},
                               heat_source_density=c["Q"], convection={"right": (c["h"], c["T_conv"])},
                               radiation={"right": (c["eps"], c["T_rad"])}, coordinate_system="axisymmetric")
    generated = c["Q"]*np.pi*c["R"]**2*c["H"]
    assert np.sum(result.generated_heat_rate) == pytest.approx(generated, rel=1e-12)
    leaving = np.sum(result.outward_radiative_heat_rate)+np.sum(result.outward_convective_heat_rate)
    assert leaving == pytest.approx(generated, rel=1e-10)
    surface = _cylinder_surface()
    exact_radiated = c["eps"]*SIGMA*(surface**4-c["T_rad"]**4)*2*np.pi*c["R"]*c["H"]
    assert np.sum(result.outward_radiative_heat_rate) == pytest.approx(exact_radiated, rel=2e-3)


# --- 5. manufactured 2D field ------------------------------------------------------------

MMS = dict(L=0.1, k=5.0, eps=0.6, T_rad=280.0, h=15.0, T_conv=300.0, base=400.0, a=150.0, b=60.0)
KAPPA = np.pi/(2*MMS["L"])


def _mms_temperature(x, y):
    m = MMS
    return (m["base"]+m["a"]*np.sin(KAPPA*x)*np.cosh(KAPPA*y)/np.cosh(KAPPA*m["L"])
            + m["b"]*(x/m["L"])**2)


def _mms_gradient(x, y):
    m = MMS
    c = m["a"]/np.cosh(KAPPA*m["L"])
    return (c*KAPPA*np.cos(KAPPA*x)*np.cosh(KAPPA*y)+2*m["b"]*x/m["L"]**2,
            c*KAPPA*np.sin(KAPPA*x)*np.sinh(KAPPA*y))


def mms_problem():
    """(source Q, boundary data) of the manufactured field: Dirichlet on the left edge,
    radiation + convection + a correcting inward flux on the right edge, radiation + correcting
    flux on the top edge; the bottom edge is insulated (dT/dy = 0 there)."""
    m = MMS
    source = -m["k"]*2*m["b"]/m["L"]**2           # -k laplacian(T); the sin*cosh part is harmonic

    def inward(convective):
        def flux(points, normals):
            x, y = points[:, 0], points[:, 1]
            gx, gy = _mms_gradient(x, y)
            temperature = _mms_temperature(x, y)
            out = m["eps"]*SIGMA*(temperature**4-m["T_rad"]**4)+m["k"]*(gx*normals[:, 0]+gy*normals[:, 1])
            return out+(m["h"]*(temperature-m["T_conv"]) if convective else 0.0)
        return flux
    return source, {"right": inward(True), "top": inward(False)}


def _mms_solve(mesh):
    m = MMS
    source, flux = mms_problem()
    left = {i: float(_mms_temperature(*mesh.nodes[i])) for i in _nodes(mesh, "left")}
    return solve_steady_heat(mesh, thermal_conductivity=m["k"], prescribed_temperature=left,
                             heat_source_density=source, inward_heat_flux=flux,
                             convection={"right": (m["h"], m["T_conv"])},
                             radiation={"right": (m["eps"], m["T_rad"]), "top": (m["eps"], m["T_rad"])})


def test_manufactured_field_converges_at_second_order():
    m = MMS
    exact = lambda pts: _mms_temperature(pts[..., 0], pts[..., 1])  # noqa: E731
    fine = np.linspace(0, m["L"], 2001)
    X, Y = np.meshgrid(fine, fine)
    w = np.ones_like(fine)
    w[0] = w[-1] = 0.5
    exact_mean = float(w@_mms_temperature(X, Y)@w)/float(w.sum())**2   # trapezoid, ~1e-8 relative
    errors, means = [], []
    for n in (8, 16, 32, 64):
        mesh = rectangle_mesh(m["L"], m["L"], n, n)
        result = _mms_solve(mesh)
        _check_balance_steady(result, PLANAR_RATES)
        error, mean = _l2_and_mean(mesh, result.temperature, exact, m["base"])
        errors.append(error)
        means.append(mean)
    rise = exact_mean-m["base"]
    assert errors[-1] <= CONVERGENCE_ERROR, errors
    assert min(_orders(errors)) >= OBSERVED_ORDER, errors
    assert abs(_richardson(means)-exact_mean)/rise <= RICHARDSON, (means, exact_mean)


# --- 6. lumped radiative cooling ---------------------------------------------------------

LUMP = dict(side=0.01, k=1e6, rc=1e5, eps=0.9, T_amb=300.0, T0=1000.0, T_end=500.0)


def _lumped_time(T, ambient=LUMP["T_amb"]):
    """Exact time to cool from T0 to T: rho c V/(eps sigma A) * integral of dT/(T^4 - a^4)."""
    s, a, T0 = LUMP, ambient, LUMP["T0"]
    scale = s["rc"]*s["side"]/(4*s["eps"]*SIGMA)          # rho c (V/A), A/V = 4/side per depth
    return scale/(4*a**3)*(np.log((T0-a)*(T+a)/((T0+a)*(T-a)))-2*(np.arctan(T0/a)-np.arctan(T/a)))


def _lumped(steps, ambient=LUMP["T_amb"], end_time=None):
    s = LUMP
    mesh = rectangle_mesh(s["side"], s["side"], 2, 2)
    end_time = _lumped_time(s["T_end"]) if end_time is None else end_time
    return solve_transient_heat(mesh, thermal_conductivity=s["k"], volumetric_heat_capacity=s["rc"],
                                time=np.linspace(0.0, end_time, steps+1),
                                initial_temperature=np.full(mesh.num_nodes, s["T0"]), prescribed_temperature={},
                                radiation={tag: (s["eps"], ambient) for tag in mesh.boundary_edges})


def test_lumped_radiative_cooling_is_first_order_in_time():
    s = LUMP
    drop = s["T0"]-s["T_end"]
    errors = []
    for steps in (50, 100, 200, 400):
        result = _lumped(steps)
        # storage = generated + reaction - R at every step, per component
        defect = (result.heat_storage_rate_per_depth.sum(axis=1)
                  + result.outward_radiative_heat_rate_per_depth.sum(axis=1))
        scale = (abs(result.heat_storage_rate_per_depth).sum(axis=1)
                 + abs(result.outward_radiative_heat_rate_per_depth).sum(axis=1))
        assert np.all(abs(defect) <= BALANCE*scale)
        assert np.ptp(result.temperature[-1]) <= 1e-5*s["T_end"]        # lumped: Biot ~ 5e-7
        errors.append(float(np.mean(result.temperature[-1]))-s["T_end"])
    orders = _orders([abs(e) for e in errors])
    assert abs(errors[-1])/drop <= CONVERGENCE_ERROR, errors
    assert min(orders) >= 0.9, errors
    assert abs(2*errors[-1]-errors[-2])/drop <= RICHARDSON, errors      # first-order Richardson
    # each step reaches the rounding floor in two or three Newton steps (too few to observe an
    # order; the mixed transient case below does)
    assert max(len(history) for history in result.newton_residuals) <= 6


def test_lumped_cooling_to_zero_ambient_matches_the_closed_form():
    s = LUMP
    tiny = 1e-12                    # the ambient must be > 0 K; its T^4 is negligible
    end = 20.0
    exact = s["T0"]*(1+3*s["eps"]*SIGMA*(4/s["side"])*s["T0"]**3*end/s["rc"])**(-1/3)
    errors = [float(np.mean(_lumped(steps, ambient=tiny, end_time=end).temperature[-1]))-exact
              for steps in (100, 200, 400)]
    assert min(_orders([abs(e) for e in errors])) >= 0.9, errors
    assert abs(2*errors[-1]-errors[-2])/(s["T0"]-exact) <= RICHARDSON, errors


# --- zero emissivity is the solve without radiation, bit for bit -------------------------

def _fields(result):
    return {f: getattr(result, f) for f in result.__dataclass_fields__
            if f not in ("outward_radiative_heat_rate_per_depth", "outward_radiative_heat_rate",
                         "newton_residuals")}


def _same(a, b):
    fa, fb = _fields(a), _fields(b)
    assert fa.keys() == fb.keys()
    for name in fa:
        x, y = fa[name], fb[name]
        if isinstance(x, np.ndarray):
            assert x.dtype == y.dtype and np.array_equal(x, y), name
        else:
            assert x == y, name


@pytest.mark.parametrize("coordinate_system", ["cartesian", "axisymmetric"])
def test_zero_emissivity_is_bit_identical_steady(coordinate_system):
    mesh = rectangle_mesh(0.03, 0.02, 6, 4)
    kwargs = dict(thermal_conductivity=2.0, prescribed_temperature={i: 350.0 for i in _nodes(mesh, "top")},
                  heat_source_density=1e4, inward_heat_flux={"bottom": 500.0},
                  convection={"right": (12.0, 300.0)}, coordinate_system=coordinate_system)
    plain = solve_steady_heat(mesh, **kwargs)
    zero = solve_steady_heat(mesh, **kwargs, radiation={"right": (0.0, 300.0), "bottom": (0, 290.0)})
    _same(plain, zero)
    rate = "outward_radiative_heat_rate" + ("" if coordinate_system == "axisymmetric" else "_per_depth")
    assert np.array_equal(getattr(zero, rate), np.zeros(mesh.num_nodes))
    assert zero.newton_residuals is None and getattr(plain, rate) is None


def test_zero_emissivity_is_bit_identical_transient():
    mesh = rectangle_mesh(0.03, 0.02, 6, 4)
    kwargs = dict(thermal_conductivity=2.0, volumetric_heat_capacity=1e6, time=np.linspace(0, 50.0, 6),
                  initial_temperature=np.full(mesh.num_nodes, 350.0), prescribed_temperature={},
                  heat_source_density=1e4, convection={"right": (12.0, 300.0)})
    plain = solve_transient_heat(mesh, **kwargs)
    zero = solve_transient_heat(mesh, **kwargs, radiation={"right": (0.0, 300.0)})
    _same(plain, zero)
    assert np.array_equal(zero.outward_radiative_heat_rate_per_depth, np.zeros((5, mesh.num_nodes)))
    # radiation alone with every emissivity 0 has no anchor and no physics: the same history
    alone = dict(kwargs, convection=None)
    _same(solve_transient_heat(mesh, **alone), solve_transient_heat(mesh, **alone, radiation={"top": (0.0, 1.0)}))


def test_transient_radiating_history_balances_with_convection_and_a_fixed_edge():
    mesh = rectangle_mesh(0.03, 0.02, 6, 4)
    result = solve_transient_heat(
        mesh, thermal_conductivity=2.0, volumetric_heat_capacity=1e6, time=np.linspace(0, 200.0, 11),
        initial_temperature=np.full(mesh.num_nodes, 700.0),
        prescribed_temperature={i: 700.0 for i in _nodes(mesh, "left")},
        heat_source_density=1e5, convection={"right": (12.0, 300.0)},
        radiation={"right": (0.8, 300.0), "top": (lambda p, n: 0.5+5*p[:, 0], 320.0)})
    storage = result.heat_storage_rate_per_depth.sum(axis=1)
    rhs = (result.generated_heat_rate_per_depth[1:]+result.reaction_heat_rate_per_depth
           - result.outward_prescribed_heat_rate_per_depth-result.outward_convective_heat_rate_per_depth
           - result.outward_radiative_heat_rate_per_depth).sum(axis=1)
    scale = sum(abs(a).sum(axis=1) for a in (result.heat_storage_rate_per_depth, result.reaction_heat_rate_per_depth,
                                             result.outward_convective_heat_rate_per_depth,
                                             result.outward_radiative_heat_rate_per_depth,
                                             result.generated_heat_rate_per_depth[1:]))
    assert np.all(abs(storage-rhs) <= BALANCE*scale)
    assert len(result.newton_residuals) == 10
    ratios = [r for history in result.newton_residuals for r in _quadratic(history)]
    assert ratios and min(ratios) >= QUADRATIC, result.newton_residuals
    assert np.all(result.outward_radiative_heat_rate_per_depth.sum(axis=1) > 0)


# --- refusals ----------------------------------------------------------------------------

def _steady(mesh, radiation, prescribed=None, **extra):
    prescribed = {i: 500.0 for i in _nodes(mesh, "left")} if prescribed is None else prescribed
    return solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=prescribed,
                             radiation=radiation, **extra)


@pytest.mark.parametrize("pair, message", [
    ((-0.1, 300.0), "emissivity must lie in"), ((1.1, 300.0), "emissivity must lie in"),
    ((np.nan, 300.0), "finite real numbers"), ((np.inf, 300.0), "finite real numbers"),
    ((0.5, 0.0), "ambient_temperature must be an absolute temperature"),
    ((0.5, -5.0), "ambient_temperature must be an absolute temperature"),
    ((0.5, np.nan), "finite real numbers"), ((0.5 + 0j, 300.0), "finite real numbers"),
    ((lambda p, n: np.full(len(p), 2.0), 300.0), "emissivity must lie in"),
    ((lambda p, n: np.ones(3), 300.0), "exactly shape"),
    ((0.5,), "must be a pair"), (0.5, "must be a pair")])
def test_refuses_bad_radiation_values(pair, message):
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(ValueError, match=message):
        _steady(mesh, {"right": pair})


def test_refuses_text_tags_edges_and_temperatures():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(TypeError, match="SI numbers only"):
        _steady(mesh, {"right": ("0.5", 300.0)})
    with pytest.raises(TypeError, match="SI numbers only"):
        _steady(mesh, "right")
    with pytest.raises(ValueError, match="radiation: unknown boundary edge tag"):
        _steady(mesh, {"nowhere": (0.5, 300.0)})
    mesh.boundary_edges["again"] = np.asarray(mesh.boundary_edges["right"])
    with pytest.raises(ValueError, match="duplicate radiation edge"):
        _steady(mesh, {"right": (0.5, 300.0), "again": (0.5, 300.0)})
    with pytest.raises(ValueError, match="must map boundary edge tags"):
        _steady(mesh, [(0.5, 300.0)])
    with pytest.raises(ValueError, match="absolute temperatures > 0 K"):
        _steady(mesh, {"right": (0.5, 300.0)}, prescribed={i: 0.0 for i in _nodes(mesh, "left")})
    with pytest.raises(ValueError, match="not supported with motion"):
        _steady(mesh, {"right": (0.5, 300.0)}, motion=object())


def test_transient_refusal_is_chained_from_the_step():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(TransientHeatStepError) as info:
        solve_transient_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, time=[0.0, 1.0],
                             initial_temperature=np.full(mesh.num_nodes, -1.0), prescribed_temperature={},
                             radiation={"right": (0.5, 300.0)})
    assert "absolute temperatures > 0 K" in str(info.value.__cause__)


def test_refuses_emissivity_on_the_symmetry_axis():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(ValueError, match="symmetry axis"):
        _steady(mesh, {"left": (0.5, 300.0)}, prescribed={i: 500.0 for i in _nodes(mesh, "right")},
                coordinate_system="axisymmetric")
    # zero emissivity on the axis is harmless
    _steady(mesh, {"left": (0.0, 300.0)}, prescribed={i: 500.0 for i in _nodes(mesh, "right")},
            coordinate_system="axisymmetric")


def test_live_values_are_refused():
    torch = pytest.importorskip("torch")
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(TypeError):
        _steady(mesh, {"right": (torch.tensor(0.5, dtype=torch.float64), 300.0)})
    with pytest.raises(TypeError, match="NumPy values only"):
        solve_steady_heat(mesh, thermal_conductivity=torch.tensor(1.0, dtype=torch.float64),
                          prescribed_temperature={i: 500.0 for i in _nodes(mesh, "left")},
                          radiation={"right": (0.5, 300.0)})


def test_a_component_held_by_radiation_alone_is_solved():
    g = GEN
    mesh = rectangle_mesh(g["L"], g["L"]/4, 16, 4)
    result = solve_steady_heat(mesh, thermal_conductivity=g["k"], prescribed_temperature={},
                               heat_source_density=g["Q"], radiation={"right": (g["eps"], g["T_amb"])})
    # one face radiates all of the generated heat, Q L (L/4) per metre of depth
    assert np.sum(result.outward_radiative_heat_rate_per_depth) == pytest.approx(g["Q"]*g["L"]**2/4, rel=1e-10)
    surface = (g["T_amb"]**4+g["Q"]*g["L"]/(g["eps"]*SIGMA))**0.25
    assert np.mean(result.temperature[_nodes(mesh, "right")]) == pytest.approx(surface, rel=1e-6)


def test_nonconvergence_is_a_named_runtime_error(monkeypatch):
    monkeypatch.setattr(radiation_module, "MAX_ITERATIONS", 1)
    with pytest.raises(RadiationNewtonError) as info:
        _slab()
    error = info.value
    assert isinstance(error, RuntimeError) and not isinstance(error, ValueError)   # JouleConvergenceError's form
    assert len(error.history) == 2 and error.history[1] < error.history[0]
    assert "did not converge" in error.reason and str(error) == error.reason
    assert error.last_temperature.shape == (rectangle_mesh(SLAB["L"], 0.02, 8, 2).num_nodes,)
    assert not error.last_temperature.flags.writeable
    assert np.all(error.last_temperature > 0)
