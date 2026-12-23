"""Symmetry planes of galerkin.mhd3d and a duct that enters or leaves a magnet, against registered gates.

Lab study openphysics-galerkin-mhd3d-fringing: its scripts ran every registered case, the finest meshes there only.
"""
import functools
import warnings

import mhd_cases as cases
import numpy as np
import pytest
from scipy.interpolate import CubicSpline

from galerkin import _mhd_common, _stokes3d_common, mhd3d
from galerkin.mesh3d import Mesh3D
from galerkin.mhd3d import MhdLayerWarning, solve_mhd_flow_3d
from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct
from galerkin.quadratic_mesh3d import QuadraticMesh3D

STILL = (0.0, 0.0, 0.0)
ACROSS = dict(mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0)


def quiet(mesh, **arguments):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", MhdLayerWarning)
        return solve_mhd_flow_3d(mesh, **arguments)


def bulge(p):
    return np.column_stack([(1-p[:, 1]**2)*(1-p[:, 2]**2), 0*p[:, 0], 0*p[:, 0]])


def quarter_section():
    line = np.array([0.0, 0.45, 0.8, 1.0])
    part = cases.box(np.linspace(0, 2, 4), line, line)
    return part, cases.quarter(part, (0.0, 10.0, 0.0), bulge, 0.1)


@functools.lru_cache
def full_section():
    """The flow in the whole duct, on the mesh of ``quarter_section`` and its images: its nodes and cells come first."""
    mesh = cases.mirrored(cases.mirrored(quarter_section()[0], 1), 2)
    return quiet(mesh, **ACROSS, magnetic_flux_density=(0.0, 10.0, 0.0),
                 prescribed_velocity={"x0": bulge, "x1": bulge, "y1": STILL, "z1": STILL},
                 wall_sheet_conductance={"y1": 0.1, "z1": 0.1})


def ends(b, c):
    """The fully developed velocity of mean 1 at the points of an end, field ``b``, walls ``c``."""
    mesh = rectangular_duct_mesh(width=2.0, height=2.0, hartmann_number=max(b, 1.0), field_axis="y")
    duct = solve_mhd_duct(mesh, dynamic_viscosity=1.0, electrical_conductivity=1.0, magnetic_flux_density=(0.0, b),
                          pressure_gradient=1.0, wall_sheet_conductance=dict.fromkeys(cases.SIDES, c))

    def profile(p):
        u = cases.duct_velocity(duct, np.clip(p[:, [2, 1]], 0, 1))/duct.mean_axial_velocity
        return np.column_stack([np.where(p[:, 1:].max(axis=1) < 1-1e-12, u, 0.0), 0*u, 0*u])
    return profile


def magnet(c, m, sign=1.0):
    """T4: flow of mean 1 out of a magnet, Hartmann number 20 to 0.2; m cells from the walls to the middle, 3 m along.

    Returns the pressure drop from x = -7 to 7 over sigma u B^2 L, the velocity on the axis, and the solution.
    """
    def field(p):
        return np.column_stack([0*p[:, 0], 10*(1.01-0.99*np.tanh(0.45*p[:, 0])), 0*p[:, 0]])

    lines = [np.tanh(a*np.linspace(0, 1, m+1))/np.tanh(a) for a in (2.0, 1.6)]
    x = 8*np.sinh(2.2*np.linspace(-1, 1, 3*m+1))/np.sinh(2.2)
    mesh = cases.box(x, *lines)
    quadratic, arguments = QuadraticMesh3D(mesh), cases.quarter(mesh, field, None, c)
    for tag, place in (("x0", -8.0), ("x1", 8.0)):
        profile = ends(float(field(np.array([[place, 0, 0]]))[0, 1]), c)
        rows = quadratic.tagged_faces[tag]
        span = quadratic.nodes[rows[:, 1:3]]-quadratic.nodes[rows[:, :1]]
        area = np.linalg.norm(np.cross(span[:, 0], span[:, 1]), axis=1)/2
        rate = float(area@profile(quadratic.nodes[rows[:, 3:]].reshape(-1, 3))[:, 0].reshape(-1, 3).mean(axis=1))
        arguments["prescribed_velocity"][tag] = lambda p, f=profile, q=sign/rate: q*f(p)
    solution = cases.solve3(mesh, **arguments)
    linear, (u, p, *_) = solution[0].linear_mesh, solution[-1]
    mean = []
    triangles = np.concatenate([np.delete(linear.tets, k, axis=1) for k in range(4)])
    for place in x:                                             # over the section; a triangle inside it counts twice
        faces = triangles[np.all(linear.nodes[triangles][:, :, 0] == place, axis=1)]
        span = linear.nodes[faces[:, 1:]]-linear.nodes[faces[:, :1]]
        area = np.linalg.norm(np.cross(span[:, 0], span[:, 1]), axis=1)
        mean.append(area@p[faces].mean(axis=1)/area.sum())
    pressure = CubicSpline(x, mean)
    nodes = solution[0].nodes
    axis = np.flatnonzero((nodes[:, 1] == 0) & (nodes[:, 2] == 0))
    axis = axis[np.argsort(nodes[axis, 0])]
    velocity = CubicSpline(nodes[axis, 0], u.reshape(-1, 3)[axis, 0])([-4, -2, -1, 0, 1, 2, 4])
    return float(pressure(-7)-pressure(7))/400, velocity, solution


#: the independent finite volume solver of the study, extrapolated: pressure drop, its local part, velocity on the axis
REFERENCE = {0.0: (0.62483, 0.56402, [1.3067, 1.3055, 1.3038, 1.3634, 1.5721, 1.8502, 2.0756]),
             0.1: (1.13636, 1.07181, [1.1312, 1.1594, 1.1987, 1.3101, 1.5563, 1.8476, 2.0754])}


@pytest.mark.parametrize("c, m", [(0.0, 4), (0.1, 4), pytest.param(0.0, 6, marks=pytest.mark.slow),
                                  pytest.param(0.1, 6, marks=pytest.mark.slow)])
def test_t4_a_duct_leaves_a_magnet(c, m):
    """The velocity on the axis is within the registered 2e-2 of the mean from 6 cells on: 4 give 4e-2."""
    drop, axis, solution = magnet(c, m)
    exact, local, velocity = REFERENCE[c]
    assert abs(drop/exact-1) <= 1e-2 and abs((drop-exact)/(exact-local)) <= 5e-2
    assert np.abs(axis-velocity).max() <= (2e-2 if m == 6 else 5e-2)
    cells, everything, walls, power = cases.balances(solution)
    assert cells <= 1e-10 and max(everything, walls) <= 1e-9 and power <= 1e-8


def test_t6_the_reversed_flow_enters_the_magnet():
    (drop, _axis, one), (back, _axis, two) = magnet(0.1, 3), magnet(0.1, 3, sign=-1.0)
    assert drop == pytest.approx(-back, rel=1e-9)
    np.testing.assert_allclose(two[-1][0], -one[-1][0], atol=1e-9*np.abs(one[-1][0]).max())


def test_t1_a_quarter_section_is_the_full_one():
    part, arguments = quarter_section()
    flow, whole = quiet(part, **ACROSS, **arguments), full_section()
    n, t = part.num_nodes, part.num_tets
    pairs = [(flow.velocity[:n], whole.velocity[:n]), (flow.pressure, whole.pressure[:n]),
             (flow.current_density, whole.current_density[:t]), (flow.electric_potential, whole.electric_potential[:t])]
    pairs += [(sheet, whole.wall_sheet_current_density[tag][:len(sheet)])
              for tag, sheet in flow.wall_sheet_current_density.items()]
    assert len(pairs) == 6 and all(np.abs(a-b).max() <= 1e-9*np.abs(b).max() for a, b in pairs)
    assert flow.power_imbalance <= 1e-8 and flow.charge_imbalance <= 1e-10
    for name in ("joule_power", "wall_joule_power", "viscous_dissipation"):
        assert getattr(flow, name) == pytest.approx(getattr(whole, name)/4, rel=1e-9)
    assert flow.volumetric_flow_rate["x1"] == pytest.approx(whole.volumetric_flow_rate["x1"]/4)
    # the planes are no walls, and the length of a field line counts on both sides of them
    assert flow.hartmann_layer_cells == pytest.approx(whole.hartmann_layer_cells)
    assert flow.side_layer_cells == pytest.approx(whole.side_layer_cells) and set(flow.side_layer_cells) == {"z1"}


@pytest.mark.parametrize("error", ["nothing", "no slip", "potential 0 across the field", "no potential along the field",
                                   "no wall at the planes"])
def test_t1_sees_wrong_conditions_on_the_planes(monkeypatch, error):
    part, arguments = quarter_section()
    if error == "no slip":
        real = _stokes3d_common.Problem.symmetry_planes

        def symmetry_planes(problem, tags, held, taken):
            faces = real(problem, tags, held, taken)
            _x, y, z = problem.mesh.nodes.T
            for node in np.flatnonzero((y == 0) & (z > 0)).tolist():
                held.setdefault(3*node, 0.0)
            return faces
        monkeypatch.setattr(_stokes3d_common.Problem, "symmetry_planes", symmetry_planes)
    elif error == "no wall at the planes":
        def read_walls(*a):
            touching = (part.nodes[table.vertices][:, :, 1:] == 0).any(axis=(1, 2))
            return [_mhd_common.Wall(w.tag, w.faces[~touching[w.faces]], w.conductance) for w in real(*a)]
        real, table = mhd3d.read_walls, _mhd_common.face_table(np.asarray(part.tets))
        monkeypatch.setattr(mhd3d, "read_walls", read_walls)
    elif error != "nothing":
        monkeypatch.setattr(mhd3d, "_planes", lambda mesh, faces, setup, field, electrodes: electrodes)
        zero = {"z0": 0.0, "y0": 0.0} if "across" in error else {}
        arguments["prescribed_electric_potential"] = zero
    u, exact = cases.solve3(part, **arguments)[-1][0], full_section().velocity[:part.num_nodes]
    gap = np.abs(u.reshape(-1, 3)[:part.num_nodes]-exact).max()/exact.max()
    assert gap <= 1e-9 if error == "nothing" else gap > 1e-3


@pytest.mark.parametrize("change, message", [
    (dict(velocity_symmetry="y0"), "tuple"), (dict(velocity_symmetry=("lid",)), "'lid'"),
    (dict(velocity_symmetry=("y0", "z0", "y1")), "condition of prescribed_velocity"),
    (dict(traction={"y0": STILL}), "condition of traction"),
    (dict(wall_sheet_conductance={"y0": 0.1}), "plane of velocity_symmetry"),
    (dict(prescribed_velocity={"x0": (0.0, 1.0, 0.0), "x1": (0.0, 1.0, 0.0)}), "crosses the symmetry plane"),
    (dict(prescribed_velocity=None, wall_sheet_conductance=None, velocity_symmetry=cases.FACES), "whole boundary")])
def test_t10_refusals_of_symmetry_planes(change, message):
    part, arguments = quarter_section()
    with pytest.raises(ValueError, match=message):
        quiet(part, **ACROSS, **{**arguments, **change})


def test_the_potential_of_a_plane_along_the_field_follows_from_it():
    part, arguments = quarter_section()
    given = quiet(part, **ACROSS, **arguments)
    del arguments["prescribed_electric_potential"]
    found = quiet(part, **ACROSS, **arguments)
    floating = quiet(part, **ACROSS, **arguments, floating_electrodes=(("z0",),))
    assert np.array_equal(given.velocity, found.velocity)
    assert np.array_equal(given.electric_potential, found.electric_potential)
    assert dict(found.reaction_current) == dict(given.reaction_current) and set(found.reaction_current) == {"z0"}
    np.testing.assert_allclose(floating.velocity, given.velocity, atol=1e-9*given.velocity.max())


@pytest.mark.parametrize("change, message", [
    (dict(prescribed_electric_potential={"z0": 0.0, "y0": 0.0}), "'y0' is an electrode on the velocity_symmetry"),
    (dict(floating_electrodes=(("y0",),)), "which the field crosses"),
    (dict(prescribed_electric_potential={"z0": lambda p: p[:, 0]}), "one uniform potential"),
    (dict(magnetic_flux_density=(10.0, 0.0, 0.0), prescribed_electric_potential=None), "other such planes exist"),
    (dict(prescribed_electric_potential={"x0": 0.0}), "other potentials are prescribed")])
def test_electric_conditions_that_contradict_the_symmetry_are_refused(change, message):
    part, arguments = quarter_section()
    with pytest.raises(ValueError, match=message):
        quiet(part, **ACROSS, **{**arguments, **change})


def test_two_electrodes_at_one_potential_may_cover_a_plane_together():
    part, arguments = quarter_section()
    given = quiet(part, **ACROSS, **arguments)
    rows = np.asarray(part.tagged_faces["z0"])
    halves = {**part.tagged_faces, "z0": rows[::2], "rest": rows[1::2]}
    mesh = Mesh3D(part.nodes, part.tets, tagged_faces=halves)
    arguments.update(velocity_symmetry=("y0", "z0", "rest"))
    found = quiet(mesh, **ACROSS, **{**arguments, "prescribed_electric_potential": {"z0": 0.0, "rest": 0.0}})
    np.testing.assert_allclose(found.velocity, given.velocity, atol=1e-12)
    with pytest.raises(ValueError, match="one uniform potential"):
        quiet(mesh, **ACROSS, **{**arguments, "prescribed_electric_potential": {"z0": 0.0, "rest": 1.0}})


def test_no_field_at_all_needs_no_condition():
    part, arguments = quarter_section()
    arguments.update(magnetic_flux_density=STILL, prescribed_electric_potential=None)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert solve_mhd_flow_3d(part, **ACROSS, **arguments).joule_power <= 1e-20


def test_no_field_on_a_plane_leaves_its_condition_open():
    part, arguments = quarter_section()
    arguments.update(magnetic_flux_density=lambda p: np.column_stack([0*p[:, 0], 0*p[:, 0], 10*p[:, 2]]),
                     velocity_symmetry=("z0", "y0"))
    del arguments["prescribed_electric_potential"]
    with pytest.warns(UserWarning, match="z = 0, which leaves open"):
        quiet(part, **ACROSS, **arguments)


@pytest.mark.parametrize("field, plane", [
    ((0.0, 10.0, 1e-4), "y = 0"), ((1.0, 10.0, 0.0), "y = 0"),
    (lambda p: np.column_stack([p[:, 0]*p[:, 2], 10+0*p[:, 0], 0*p[:, 0]]), "y = 0"),
    (lambda p: np.column_stack([0*p[:, 0], 10+0*p[:, 0], p[:, 1]]), "z = 0")])
def test_a_field_oblique_to_a_symmetry_plane_is_refused(field, plane):
    part, arguments = quarter_section()
    with pytest.raises(ValueError, match=f"velocity_symmetry plane {plane}"):
        quiet(part, **ACROSS, **{**arguments, "magnetic_flux_density": field})


@pytest.mark.parametrize("field", [
    lambda p: np.column_stack([p[:, 0]*p[:, 1], 10+p[:, 0], p[:, 1]*p[:, 2]]), (1e-8, 10.0, 0.0)])
def test_a_field_that_varies_with_the_symmetry_or_differs_by_rounding_is_taken(field):
    part, arguments = quarter_section()
    assert quiet(part, **ACROSS, **{**arguments, "magnetic_flux_density": field}).power_imbalance <= 1e-8


def test_t10_a_plane_must_be_normal_to_an_axis():
    """The section turned by 1e-5 about x."""
    part, arguments = quarter_section()
    turn = cases.rotation((1.0, 0.0, 0.0), np.degrees(1e-5))
    mesh = Mesh3D(part.nodes@turn.T, part.tets, tagged_faces=part.tagged_faces)
    arguments["prescribed_velocity"].update(dict.fromkeys(("x0", "x1"), lambda p: bulge(np.round(p@turn, 12))))
    with pytest.raises(ValueError, match="normal to x, y or z"):
        quiet(mesh, **ACROSS, **arguments)
