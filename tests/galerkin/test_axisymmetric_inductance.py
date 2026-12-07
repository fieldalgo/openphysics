# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric H_phi inductance: solve_axisymmetric_inductance on (r, z) meshes.

References are closed forms derived here from Ampere's law, independent of the engine:
psi = r H_phi = I_enc / (2 pi), so a current-free region inside the loop has
H_phi = I / (2 pi r), a uniform solid wire of radius a has psi = (I/2pi) r^2/a^2 and the
outer conductor b < r < c of a coax psi = (I/2pi)(c^2 - r^2)/(c^2 - b^2); L = 2 W / I^2 with
W = pi int mu psi^2 / r dr dz. The cases and gates (HP, H1, H2, H3; criteria 1-5) were
registered before any result was computed; see
docs/packages/galerkin/axisymmetric_inductance.md for the measurements.
"""
import json
from importlib import resources

import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.axisymmetric_inductance import (AxisymmetricInductanceResult, _inverse_radius_integral,
                                              solve_axisymmetric_inductance)
from galerkin.mesh import Mesh

MM = 1e-3
SIGMA = 5.8e7


def grid(r_breaks, z_breaks, size, region, level=0):
    """A tensor (r, z) grid with a line at every break, about ``size`` cells, halved ``level`` times.

    Each interval gets ceil(length/size) * 2**level equal divisions, so the levels are nested;
    every cell is split along one diagonal; region(r, z) names the triangle with that centroid.
    """
    def axis(breaks):
        points = [breaks[0]]
        for a, b in zip(breaks, breaks[1:]):
            n = int(np.ceil((b - a)/size - 1e-9))*2**level
            points += list(np.linspace(a, b, n + 1)[1:])
        return np.array(points)
    r, z = axis(r_breaks), axis(z_breaks)
    R, Z = np.meshgrid(r, z, indexing="xy")
    nodes = np.column_stack([R.ravel(), Z.ravel()])
    nr = len(r)
    i, j = np.meshgrid(np.arange(nr - 1), np.arange(len(z) - 1), indexing="xy")
    a = (j*nr + i).ravel()
    b, c, d = a + 1, a + nr + 1, a + nr
    triangles = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    labels = [region(x, y) for x, y in nodes[triangles].mean(axis=1)]
    names = sorted(set(labels))
    return Mesh(nodes, triangles, {}, None, np.array([names.index(n) for n in labels]), names)


def orders(errors):
    errors = np.abs(np.asarray(errors))
    return np.log2(errors[:-1]/errors[1:])


def rel(value, exact):
    return abs(value/exact - 1)


# -- HP: a solid wire whose H_phi = I r / (2 pi a^2) is linear, so P1 is exact -----------------------------

@pytest.mark.parametrize("mu_wire", [1.0, 50.0])
def test_patch_solid_wire_is_exact_at_every_level(mu_wire):
    a, b, h = 1*MM, 3*MM, 2*MM
    L = mu_0*h/(2*np.pi)*(mu_wire/4 + np.log(b/a))
    R = h/(SIGMA*np.pi*a*a)
    for level in range(4):
        mesh = grid([0, a, b], [0, h], 0.5*MM, lambda r, z: "wire" if r < a else "gap", level)
        res = solve_axisymmetric_inductance(mesh, current=2.0, conductors=("wire",), enclosed_regions=("gap",),
                                            electrical_conductivity=SIGMA,
                                            relative_permeability={"wire": mu_wire, "gap": 1.0})
        assert rel(res.inductance, L) <= 1e-10 and rel(res.resistance, R) <= 1e-10
        assert rel(res.joule_power, res.electric_power) <= 1e-10
        r = mesh.nodes[:, 0]
        exact = np.where(r < a, 2.0*r/(2*np.pi*a*a), 2.0/(2*np.pi*np.maximum(r, a)))
        assert np.max(np.abs(res.magnetic_field - exact)) <= 1e-10*np.max(exact)


# -- H1: perfect-conductor coax; straight edges and the exact int 1/r leave no mesh error -----------------

def _coax_regions(r, z):
    return ("in" if r < 2*MM else "out") + ("lo" if z < 1*MM else "hi")


@pytest.mark.parametrize("permeability, exact", [
    ({"inlo": 1, "inhi": 1, "outlo": 1, "outhi": 1}, mu_0*2*MM/(2*np.pi)*np.log(3)),
    ({"inlo": 1, "inhi": 1, "outlo": 100, "outhi": 100}, mu_0*2*MM/(2*np.pi)*(np.log(2) + 100*np.log(1.5))),
    ({"inlo": 1, "outlo": 1, "inhi": 100, "outhi": 100}, mu_0*np.log(3)/(2*np.pi)*(1*MM + 100*MM)),
], ids=["uniform", "radial-split", "axial-split"])
def test_perfect_conductor_coax_is_exact_at_every_level(permeability, exact):
    for level in range(4):
        mesh = grid([1*MM, 2*MM, 3*MM], [0, 1*MM, 2*MM], 0.5*MM, _coax_regions, level)
        res = solve_axisymmetric_inductance(mesh, current=1.0, conductors=(), enclosed_regions=mesh.region_names,
                                            relative_permeability=permeability, limit="perfect_conductor")
        assert rel(res.inductance, exact) <= 1e-10
        assert res.resistance == 0 and res.joule_power == 0 and res.electric_power == 0


def test_perfect_conductor_slanted_outer_wall_is_exact_at_every_level():
    a, b0, b1, h = 1*MM, 3*MM, 2.5*MM, 2*MM
    F = lambda x: x*np.log(x) - x                                                  # noqa: E731
    exact = mu_0/(2*np.pi)*(h*(F(b1) - F(b0))/(b1 - b0) - h*np.log(a))           # int_0^h ln(b(z)/a) dz
    for level in range(4):
        base = grid([0, 1], [0, h], 1/6, lambda r, z: "gap", level)
        u, z = base.nodes.T
        nodes = np.column_stack([a + (b0 + (b1 - b0)*z/h - a)*u, z])
        mesh = Mesh(nodes, base.triangles, {}, None, base.regions, base.region_names)
        res = solve_axisymmetric_inductance(mesh, current=-3.0, conductors=(), enclosed_regions="gap",
                                            limit="perfect_conductor")
        assert rel(res.inductance, exact) <= 1e-10


# -- H2: direct-current coax with a thick outer conductor -------------------------------------------------

def _thick_coax(level, mu):
    a, b, c, d, h = 1*MM, 3*MM, 3.5*MM, 5*MM, 2*MM
    sigma = {"inner": 5.8e7, "outer": 3.5e7}
    mesh = grid([0, a, b, c, d], [0, h], 0.25*MM,
                lambda r, z: "inner" if r < a else "gap" if r < b else "outer" if r < c else "air", level)
    res = solve_axisymmetric_inductance(mesh, current=1.0, conductors=("inner", "outer"), enclosed_regions=("gap",),
                                        electrical_conductivity=sigma, relative_permeability=mu)
    outer = c**4*np.log(c/b)/(c*c - b*b)**2 - (3*c*c - b*b)/(4*(c*c - b*b))
    L = mu_0*h/(2*np.pi)*(mu["inner"]/4 + mu["gap"]*np.log(b/a) + mu["outer"]*outer)
    R = h/(sigma["inner"]*np.pi*a*a) + h/(sigma["outer"]*np.pi*(c*c - b*b))
    return res, L, R


@pytest.mark.parametrize("mu", [{"inner": 1, "gap": 1, "outer": 1, "air": 1},
                                {"inner": 50, "gap": 1, "outer": 20, "air": 1}], ids=["mu1", "mu50-20"])
def test_direct_current_thick_coax_converges_at_second_order(mu):
    eL, eR, L_values = [], [], []
    for level in range(4):
        res, L, R = _thick_coax(level, mu)
        eL.append(res.inductance/L - 1)
        eR.append(res.resistance/R - 1)
        L_values.append(res.inductance)
        assert rel(res.joule_power, res.electric_power) <= 1e-10
    assert abs(eL[-1]) <= 2e-3 and abs(eR[-1]) <= 2e-3
    assert min(orders(eL)[-1], orders(eR)[-1]) >= 1.8
    richardson = (4*L_values[-1] - L_values[-2])/3
    assert rel(richardson, L) <= 2e-4


# -- H3: a via-like closed loop: plated barrel, two plates, a coaxial return ------------------------------

T = 0.035*MM


def _via_regions(r, z):
    if 0.100*MM < r < 0.125*MM and 0 < z < 1*MM:
        return "barrel"
    if 0.100*MM < r < 1.1*MM and (-T < z < 0 or 1*MM < z < 1*MM + T):
        return "plate"
    if 1.0*MM < r < 1.1*MM and -T < z < 1*MM + T:
        return "return"
    if 0.125*MM < r < 1.0*MM and 0 < z < 1*MM:
        return "gap"
    return "air"


def _via(level):
    return grid([0, 0.100*MM, 0.125*MM, 1.0*MM, 1.1*MM, 1.5*MM], [-0.4*MM, -T, 0, 1*MM, 1*MM + T, 1.4*MM],
                0.0125*MM, _via_regions, level)


def test_via_loop_perfect_conductor_is_exact_and_direct_current_is_bounded_and_converges():
    conductors = ("barrel", "plate", "return")
    exact_lower = mu_0*1*MM/(2*np.pi)*np.log(1.0/0.125)              # field only in the gap: L_PEC
    exact_upper = mu_0/(2*np.pi)*(1*MM + 2*T)*np.log(1.1/0.100)      # psi = I/2pi over gap and conductors
    values = []
    for level in range(4):
        mesh = _via(level)
        perfect = solve_axisymmetric_inductance(mesh, current=1.0, conductors=conductors, enclosed_regions="gap",
                                                limit="perfect_conductor")
        assert rel(perfect.inductance, exact_lower) <= 1e-10
        # both bounds on this mesh: perfect conductors with the gap, and with gap and conductors, enclosed. The
        # solver refuses the second (a current sheet against the air), so it is summed from the same exact
        # int 1/r per triangle: L = mu0/(2 pi) sum int dr dz / r.
        names = np.array(mesh.region_names)[mesh.regions]
        filled = np.isin(names, ("gap",) + conductors)
        upper = mu_0/(2*np.pi)*np.sum(_inverse_radius_integral(mesh.nodes[mesh.triangles[filled]]))
        assert rel(upper, exact_upper) <= 1e-10
        dc = solve_axisymmetric_inductance(mesh, current=1.0, conductors=conductors, enclosed_regions="gap",
                                           electrical_conductivity=SIGMA)
        assert perfect.inductance < dc.inductance < upper
        assert rel(dc.joule_power, dc.electric_power) <= 1e-10
        values.append(dc.inductance)
    assert rel(values[-1], values[-2]) <= 2e-3


# -- invariances and the result surface -------------------------------------------------------------------

def test_inductance_does_not_depend_on_the_current_and_fields_scale_with_it():
    mesh = grid([0, 1*MM, 3*MM, 3.5*MM], [0, 2*MM], 0.25*MM,
                lambda r, z: "inner" if r < 1*MM else "gap" if r < 3*MM else "outer")
    kw = dict(conductors=("inner", "outer"), enclosed_regions=("gap",), electrical_conductivity=SIGMA)
    one = solve_axisymmetric_inductance(mesh, current=1.0, **kw)
    big = solve_axisymmetric_inductance(mesh, current=-7.5, **kw)
    assert rel(big.inductance, one.inductance) <= 1e-12 and rel(big.resistance, one.resistance) <= 1e-12
    assert np.allclose(big.magnetic_field, -7.5*one.magnetic_field, rtol=1e-12, atol=0)
    assert rel(big.magnetic_energy, 7.5**2*one.magnetic_energy) <= 1e-12


def test_result_surface():
    mesh = grid([0, 1*MM, 3*MM], [0, 2*MM], 0.5*MM, lambda r, z: "wire" if r < 1*MM else "gap")
    res = solve_axisymmetric_inductance(mesh, current=1.0, conductors="wire", enclosed_regions="gap",
                                        electrical_conductivity=SIGMA)
    assert isinstance(res, AxisymmetricInductanceResult) and res.limit == "direct_current"
    assert not res.magnetic_field.flags.writeable and not res.relative_permeability.flags.writeable
    with pytest.raises(AttributeError, match="full revolution"):
        res.inductance_per_depth                                                  # noqa: B018
    quantities = json.loads(resources.files("physmat").joinpath("quantities.json").read_text())["quantities"]
    for name, unit in res.units.items():
        assert name in quantities and quantities[name]["unit"] == unit, name


# -- refusals ---------------------------------------------------------------------------------------------

@pytest.fixture
def wire():
    return grid([0, 1*MM, 3*MM, 4*MM], [0, 2*MM], 0.5*MM,
                lambda r, z: "wire" if r < 1*MM else "gap" if r < 3*MM else "shell")


def _solve(mesh, **kw):
    args = dict(current=1.0, conductors=("wire", "shell"), enclosed_regions=("gap",), electrical_conductivity=SIGMA)
    args.update(kw)
    return solve_axisymmetric_inductance(mesh, **args)


def test_refusals_of_values(wire):
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(wire, current="1 A")
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(wire, electrical_conductivity={"wire": "58 MS/m", "shell": 1.0})
    for bad in (0.0, np.inf, 1j, True):
        with pytest.raises(ValueError, match="^current must be a finite real scalar"):
            _solve(wire, current=bad)
    with pytest.raises(ValueError, match="electrical_conductivity must be a finite real scalar > 0"):
        _solve(wire, electrical_conductivity=0.0)
    with pytest.raises(ValueError, match="electrical_conductivity must be a finite real scalar"):
        _solve(wire, electrical_conductivity=1j)
    with pytest.raises(ValueError, match="relative_permeability must be a finite real scalar > 0"):
        _solve(wire, relative_permeability=-1.0)
    with pytest.raises(ValueError, match="electrical_conductivity regions must be exactly the conductors"):
        _solve(wire, electrical_conductivity={"wire": SIGMA})
    with pytest.raises(ValueError, match="electrical_conductivity is required"):
        _solve(wire, electrical_conductivity=None)
    with pytest.raises(ValueError, match="must be None with limit='perfect_conductor'"):
        _solve(wire, limit="perfect_conductor")
    with pytest.raises(ValueError, match="^limit must be one of"):
        _solve(wire, limit="ac")


def test_refusals_of_regions(wire):
    with pytest.raises(ValueError, match="unknown region"):
        _solve(wire, enclosed_regions=("nowhere",))
    with pytest.raises(ValueError, match="both conductors and enclosed_regions"):
        _solve(wire, enclosed_regions=("gap", "wire"))
    with pytest.raises(ValueError, match="names a region twice"):
        _solve(wire, conductors=("wire", "wire", "shell"))
    with pytest.raises(ValueError, match="at least one current-free region"):
        _solve(wire, enclosed_regions=())
    with pytest.raises(ValueError, match="touches the axis"):
        _solve(wire, conductors=("shell",), enclosed_regions=("wire", "gap"), electrical_conductivity=SIGMA)


def test_refusal_of_a_current_sheet_in_a_non_conductor(wire):
    with pytest.raises(ValueError, match="shares an edge with the current-free region 'shell'"):
        _solve(wire, conductors=("wire",), electrical_conductivity=SIGMA)


def test_refusal_of_a_point_gap():
    # gap (enclosed) and outside meet at one node, with conductors on the two other quadrants
    mesh = grid([1*MM, 2*MM, 3*MM], [0, 1*MM, 2*MM], 0.5*MM,
                lambda r, z: {(0, 0): "gap", (1, 1): "out", (0, 1): "c1", (1, 0): "c2"}[(int(r > 2*MM), int(z > 1*MM))])
    with pytest.raises(ValueError, match="point gap"):
        solve_axisymmetric_inductance(mesh, current=1.0, conductors=("c1", "c2"), enclosed_regions="gap",
                                      electrical_conductivity=SIGMA)


def test_refusal_of_a_conductor_with_only_terminal_faces():
    # a conductor off the axis with no current-free neighbour: every boundary edge is a terminal face
    base = grid([1*MM, 2*MM], [0, 1*MM], 0.5*MM, lambda r, z: "lone")
    mesh = Mesh(base.nodes, base.triangles, {}, None, base.regions, base.region_names + ["gap"])
    with pytest.raises(ValueError, match="touches neither the axis nor a current-free region"):
        solve_axisymmetric_inductance(mesh, current=1.0, conductors="lone", enclosed_regions="gap",
                                      electrical_conductivity=SIGMA)


def test_refusal_of_negative_radius():
    mesh = grid([-1*MM, 1*MM, 2*MM], [0, 1*MM], 0.5*MM, lambda r, z: "wire" if r < 1*MM else "gap")
    with pytest.raises(ValueError, match="r >= 0"):
        solve_axisymmetric_inductance(mesh, current=1.0, conductors="wire", enclosed_regions="gap",
                                      electrical_conductivity=SIGMA)
