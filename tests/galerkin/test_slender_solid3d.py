# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``slender_solids``: tetrahedra too few or too long for a slender or thin solid to bend (registered 2026-12-23).

The four-node rule is measured on documents in tests/simcase/test_mechanics3d_p1_locking.py. Here: the geometry of the
rule, and the ten-node rule on a plate it was not chosen from, against the Navier series of a thin plate plus shear.
"""
from contextlib import nullcontext
import re
import warnings

import numpy as np
import pytest

from galerkin import CurvedMesh3D, QuadraticMesh3D, slender_solid3d
from galerkin.adaptive_elasticity3d import solve_elasticity_adaptive_3d
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.prestressed_harmonic3d import solve_prestressed_harmonic_3d
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.random_vibration3d import solve_random_vibration_3d
from galerkin.response_spectrum3d import DesignSpectrum, solve_response_spectrum_3d
from galerkin.rotating_modes3d import (LargeStaticDeformationWarning, campbell_diagram_3d, critical_speeds_3d,
                                       solve_rotating_modes_3d)
from galerkin.slender_solid3d import (CoarseThinPlateWarning, LinearTetrahedraLockingWarning, SlenderSolid3D, slender_solids,
                                      slender_solids_reported)
from galerkin.structural_connections3d import (DistributingLink, PointMass, PointSpring, PretensionSection, RigidLink,
                                               solve_connected_elasticity_3d, solve_connected_modes_3d)
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
from galerkin.structural_modes3d import LockingWarning, solve_structural_modes_3d
from galerkin.structural_transient3d import solve_structural_transient_3d
from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d

CUTS = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]


def box(L, W, t, n, m, k, origin=(0.0, 0.0, 0.0)):
    """n x m x k boxes, each cut into six tetrahedra."""
    x, y, z = (np.linspace(0, a, c + 1) for a, c in ((L, n), (W, m), (t, k)))
    nodes = np.array(np.meshgrid(x, y, z, indexing="ij")).reshape(3, -1).T + origin
    i, j, l = (a.ravel() for a in np.meshgrid(range(n), range(m), range(k), indexing="ij"))
    def at(a, b, c):
        return ((i + a) * (m + 1) + j + b) * (k + 1) + l + c
    cells = np.column_stack([at(*c) for c in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
                                              (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))])
    return Mesh3D(nodes, np.concatenate([cells[:, list(c)] for c in CUTS]))


def hold(mesh, axis, value, components=(0, 1, 2)):
    return {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, axis] == value) for c in components}


@pytest.mark.parametrize("scale", [1.0, 1e-6])
def test_a_cantilever_is_reported_with_its_lengths(scale):
    mesh = box(10 * scale, 4 * scale, 1 * scale, 40, 16, 4)
    solid, = slender_solids(mesh, prescribed_displacement=hold(mesh, 0, 0.0))
    assert (solid.axis, solid.element_order) == (2, 1)
    np.testing.assert_allclose([solid.thickness, solid.reach, solid.element_extent, solid.advised_extent],
                               np.array([1, 10, 0.25, 1 / 9]) * scale, rtol=1e-12)
    assert solid.elements_across == pytest.approx(4)


def test_enough_elements_or_a_held_base_are_not_reported():
    fine = box(10, 1, 1, 60, 6, 6)
    assert slender_solids(fine, prescribed_displacement=hold(fine, 0, 0.0)) == []
    plate = box(10, 10, 1, 10, 10, 1)
    assert slender_solids(plate, prescribed_displacement=hold(plate, 2, 0.0)) == []
    cube = box(1, 1, 1, 2, 2, 2)
    assert slender_solids(cube, prescribed_displacement=hold(cube, 0, 0.0)) == []
    for thin in (plate, cube):
        q = QuadraticMesh3D.from_mesh(thin)
        assert slender_solids(q, prescribed_displacement=hold(q, 2, 0.0)) == []


@pytest.mark.parametrize("near, far", [(16, 9), (12, 6)])
def test_a_mesh_refined_at_its_support_only_is_reported(near, far):
    """Independent review LK-1: 6 elements across, ``near`` along the first tenth and ``far`` along the rest. Most elements
    are short, most of the volume is in long ones, and the deflection is far off."""
    mesh = box(near + far, 1, 1, near + far, 6, 6)
    x = np.concatenate([np.linspace(0, 1, near + 1), np.linspace(1, 10, far + 1)[1:]])
    mesh = Mesh3D(np.column_stack([x[np.rint(mesh.nodes[:, 0]).astype(int)], mesh.nodes[:, 1:]]), mesh.tets)
    clamp = hold(mesh, 0, 0.0)
    solid, = slender_solids(mesh, prescribed_displacement=clamp)
    assert solid.element_extent == pytest.approx(9 / far)
    assert np.median(np.ptp(mesh.nodes[mesh.tets], axis=1).max(axis=1)) < 1 / 6 + 1e-12      # by count it hid
    second = QuadraticMesh3D.from_mesh(box(10, 1, 1, 20, 2, 2))
    with slender_solids_reported():
        tips = [np.abs(solve_elasticity_3d(m, prescribed_displacement=hold(m, 0, 0.0), body_force_density=(0, 0, -1e4),
                                           **ELASTIC).displacement[:, 2]).max() for m in (second, mesh)]
    assert tips[1] / tips[0] - 1 < -0.3


def test_each_solid_is_read_alone_and_the_worst_comes_first():
    a, b = box(10, 1, 1, 40, 4, 4), box(10, 1, 1, 20, 2, 2, origin=(0, 5, 0))
    cube = box(1, 1, 1, 2, 2, 2, origin=(0, 9, 0))
    offsets = np.cumsum([0, a.num_nodes, b.num_nodes])
    mesh = Mesh3D(np.vstack([m.nodes for m in (a, b, cube)]),
                  np.vstack([m.tets + o for m, o in zip((a, b, cube), offsets)]))
    found = slender_solids(mesh, prescribed_displacement=hold(mesh, 0, 0.0))
    assert [round(s.elements_across, 9) for s in found] == [2, 4]


def test_nonzero_prescribed_displacements_are_supports_and_other_meshes_are_refused():
    mesh = box(10, 1, 1, 10, 1, 1)
    assert len(slender_solids(mesh, prescribed_displacement={k: 1e-6 for k in hold(mesh, 0, 0.0)})) == 1
    with pytest.raises(TypeError, match="Mesh3D, QuadraticMesh3D or CurvedMesh3D"):
        slender_solids(mesh.nodes, prescribed_displacement={})


def thin_plate(a, b, t):
    """Centre deflection of a simply supported a x b plate (E 1, nu 0) under pressure 1: Navier's series, with the
    shear deflection M/(kappa G t), M the Marcus moment."""
    m, n = np.meshgrid(np.arange(1, 400, 2), np.arange(1, 400, 2))
    s = (m / a) ** 2 + (n / b) ** 2
    q = 16 / (np.pi ** 2 * m * n) * np.sin(m * np.pi / 2) * np.sin(n * np.pi / 2)
    D, shear = t ** 3 / 12, 5 / 6 * 0.5 * t
    return float((q / (np.pi ** 4 * s ** 2 * D) + q / (np.pi ** 2 * s * shear)).sum())


@pytest.mark.parametrize("reach", [30, 80])
@pytest.mark.parametrize("coarse", [True, False])
def test_long_ten_node_elements_on_a_plate_are_reported_when_they_are_wrong(reach, coarse):
    """A quarter of a 2:1 plate of thickness 1, simply supported, nu 0: size^2 / (thickness reach) of 2 to 3 and near 0.5."""
    size = np.sqrt(reach * (2.5 if coarse else 0.5))
    n, m = round(2 * reach / size), int(np.ceil(reach / size))
    mesh = QuadraticMesh3D.from_mesh(box(2 * reach, reach, 1, n, m, 1))
    fixed = {**hold(mesh, 0, 0.0, (0,)), **hold(mesh, 1, 0.0, (1,)),
             **hold(mesh, 0, 2.0 * reach, (1, 2)), **hold(mesh, 1, float(reach), (0, 2))}
    with warnings.catch_warnings(record=True) as raised:
        warnings.simplefilter("always")
        result = solve_elasticity_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.0, prescribed_displacement=fixed,
                                     body_force_density=(0, 0, -1.0))
    assert [w.category for w in raised] == ([CoarseThinPlateWarning] if coarse else [])
    centre = np.flatnonzero((mesh.nodes[:, 0] == 0) & (mesh.nodes[:, 1] == 0))
    error = -result.displacement[centre, 2].mean() / thin_plate(4 * reach, 2 * reach, 1) - 1
    found = slender_solids(mesh, prescribed_displacement=fixed)
    print(f"plate reach {reach}, {n} x {m} elements: ratio {(2 * reach / n) ** 2 / reach:.2f}, error {error:+.1%}")
    if coarse:
        assert len(found) == 1 and 2 <= found[0].plate_ratio <= 3 and error < -0.05
        assert found[0].advised_extent == pytest.approx(np.sqrt(reach) / 1.5) and found[0].element_order == 2
    else:
        assert found == [] and abs(error) < 0.07


def test_ten_node_bars_are_not_reported():
    mesh = QuadraticMesh3D.from_mesh(box(100, 1, 1, 8, 1, 1))
    assert slender_solids(mesh, prescribed_displacement=hold(mesh, 0, 0.0)) == []


# ----------------------------------------------------------------------------- the solvers' warnings (M0, M1)

ELASTIC = {"youngs_modulus": 200e9, "poisson_ratio": 0.3}
DENSE = {**ELASTIC, "mass_density": 7850.0}
HOT = {**ELASTIC, "stress_free_temperature": 300.0, "linear_expansion_coefficient": 1e-5}
SPIN = {**DENSE, "rotation_axis": (0, 0, 1), "position": (0, 0, 0)}
SHAKE = {**DENSE, "excitation_direction": (0, 0, 1), "mode_count": 2}
WEIGHT = {"body_force_density": (0, 0, -1e4)}


def critical_speeds(mesh, held):
    """Without the solver's other warning: this block would strain too much at its critical speed."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", LargeStaticDeformationWarning)
        return critical_speeds_3d(mesh, prescribed_displacement=held, **{**SPIN, "rotation_axis": (1, 0, 0)})


SOLVERS = {
    "elasticity": lambda m, u: solve_elasticity_3d(m, prescribed_displacement=u, **ELASTIC, **WEIGHT),
    "thermoelasticity": lambda m, u: solve_thermoelasticity_3d(
        m, temperature=np.full(m.num_nodes, 320.0), prescribed_displacement=u, **HOT),
    "thermoelasticity history": lambda m, u: solve_thermoelasticity_history_3d(
        m, time=[0.0, 1.0], temperature=np.full((2, m.num_nodes), 320.0), prescribed_displacement=u, **HOT),
    "modes": lambda m, u: solve_structural_modes_3d(m, prescribed_displacement=u, **DENSE),
    "connected elasticity": lambda m, u: solve_connected_elasticity_3d(m, prescribed_displacement=u, **ELASTIC, **WEIGHT),
    "connected modes": lambda m, u: solve_connected_modes_3d(m, prescribed_displacement=u, **DENSE),
    "harmonic": lambda m, u: solve_structural_harmonic_3d(m, prescribed_displacement=u, frequency=[10.0], **DENSE,
                                                          **WEIGHT),
    "transient": lambda m, u: solve_structural_transient_3d(m, time=np.linspace(0.0, 6e-5, 201), prescribed_displacement=u, **DENSE,
                                                            **WEIGHT),
    "buckling": lambda m, u: solve_linear_buckling_3d(m, prescribed_displacement=u, **ELASTIC, **WEIGHT),
    "thermal buckling": lambda m, u: solve_linear_buckling_3d(
        m, temperature=np.full(m.num_nodes, 320.0), prescribed_displacement=u, **HOT),
    "prestressed modes": lambda m, u: solve_prestressed_modes_3d(m, prescribed_displacement=u, **DENSE, **WEIGHT),
    "modes without a prestress": lambda m, u: solve_prestressed_modes_3d(m, prescribed_displacement=u, **DENSE),
    "prestressed harmonic": lambda m, u: solve_prestressed_harmonic_3d(
        m, prescribed_displacement=u, frequency=[10.0], static_load=WEIGHT, **DENSE, **WEIGHT),
    "rotating modes": lambda m, u: solve_rotating_modes_3d(m, prescribed_displacement=u, angular_velocity=10.0, **SPIN, **WEIGHT),
    "Campbell diagram": lambda m, u: campbell_diagram_3d(m, prescribed_displacement=u, angular_velocity=[0.0, 10.0], **SPIN),
    "critical speeds": lambda m, u: critical_speeds(m, u),
    "random vibration": lambda m, u: solve_random_vibration_3d(
        m, prescribed_displacement=u, frequency=[1.0, 1e6], base_acceleration_spectral_density=[1.0, 1.0],
        modal_damping_ratio=0.05, **SHAKE),
    "response spectrum": lambda m, u: solve_response_spectrum_3d(
        m, prescribed_displacement=u, combination="srss", spectrum=DesignSpectrum(
            modal_damping_ratio=0.05, frequency=[1.0, 1e7], spectral_acceleration=[1.0, 1.0]), **SHAKE)}


def arrays(result):
    steps = getattr(result, "steps", None)
    if steps is not None:
        return [a for step in steps for a in arrays(step)]
    names = [n for n in dir(result) if not n.startswith("_")]
    return [v for v in (getattr(result, n) for n in names) if isinstance(v, np.ndarray)]


#: these judge four-node tetrahedra by their own modes (``LockingWarning``)
OWN = {"modes", "prestressed modes", "modes without a prestress"}


def unbuckled(name):
    """A cube has no buckling load of any meaning, and the two buckling solves refuse it."""
    return pytest.raises(ValueError, match="linear buckling has no meaning") if "buckling" in name else nullcontext()


def judged_by_shape(raised):
    """Without the ``LockingWarning`` that dynamics and buckling also give, from their solution (test_dynamic_locking.py)."""
    return [w for w in raised if not issubclass(w.category, LockingWarning)]


@pytest.mark.parametrize("name", [name for name in SOLVERS if name not in OWN])
def test_every_solver_warns_once_where_it_is_called_and_gives_the_same_arrays(name, monkeypatch):
    mesh = box(0.05, 0.01, 0.01, 10, 2, 2)
    clamp = hold(mesh, 0, 0.0)
    if name == "thermal buckling":
        clamp.update(hold(mesh, 0, 0.05))                   # a bar that is free to expand does not buckle
    with pytest.warns(LinearTetrahedraLockingWarning, match="too stiff in bending.*at least 6 across") as raised:
        warned = SOLVERS[name](mesh, clamp)
    raised = judged_by_shape(raised)
    assert len(raised) == 1 and raised[0].filename == __file__
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warnings.simplefilter("ignore", LockingWarning)
        with slender_solids_reported():
            plain = SOLVERS[name](mesh, clamp)
        SOLVERS[name](mesh, hold(mesh, 2, 0.0))             # held on its base: nothing bends
        cube = box(0.01, 0.01, 0.01, 2, 2, 2)
        with unbuckled(name):
            SOLVERS[name](cube, hold(cube, 0, 0.0))
    a, b = arrays(warned), arrays(plain)
    assert len(a) == len(b) > 0 and all(np.array_equal(x, y) for x, y in zip(a, b))
    with pytest.warns(LinearTetrahedraLockingWarning):      # the block above has ended
        slender_solid3d.warn_slender_solids(mesh, clamp)


def test_an_operator_warns_when_it_is_built_and_not_at_its_solves():
    mesh = box(0.05, 0.01, 0.01, 10, 2, 2)
    with pytest.warns(LinearTetrahedraLockingWarning) as raised:
        operator = ThermoelasticOperator3D(mesh, prescribed_displacement=hold(mesh, 0, 0.0), **ELASTIC)
    assert len(raised) == 1 and raised[0].filename == __file__
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for hot in (310.0, 320.0):
            operator.solve(temperature=np.full(mesh.num_nodes, hot), stress_free_temperature=300.0,
                           linear_expansion_coefficient=1e-5)


def test_an_adaptive_run_warns_once_for_the_mesh_it_returns():
    mesh = box_mesh(0.05, 0.01, 0.01, 5, 1, 1)
    with pytest.warns(LinearTetrahedraLockingWarning) as raised:
        result = solve_elasticity_adaptive_3d(mesh, prescribed_displacement={("x0", c): 0.0 for c in range(3)}, iteration_limit=2,
                                              relative_tolerance=1e-6, **ELASTIC, **WEIGHT)
    assert len(result.history) == 2 and len(raised) == 1 and raised[0].filename == __file__


# ----------------------------------------------------------------------------- what holds a solid with connections

ALL = ("ux", "uy", "uz", "rx", "ry", "rz")
STIFF = {"translational_spring_stiffness": (1e8, 1e8, 1e8), "rotational_spring_stiffness": (1e4, 1e4, 1e4)}


def bar(across, along=20):
    """200 x 10 x 10 mm of steel, clamped or linked at x = 0 and x = 200 mm."""
    return box_mesh(0.2, 0.01, 0.01, along, across, across)


def link(end, kind=RigidLink):
    return kind(f"x{end}", position=(0.2 * end, 0.005, 0.005))


def locking(solve):
    """The reach in the solver's one warning, None without a warning."""
    with warnings.catch_warnings(record=True) as raised:
        warnings.simplefilter("always")
        solve()
    assert len(raised) <= 1 and all(w.category is LinearTetrahedraLockingWarning for w in raised)
    return float(re.search(r"reach(?:es)? (\S+) m", str(raised[0].message))[1]) if raised else None


def test_a_connected_cantilever_that_locks_warns():
    """Independent review of the batch: a tip force of 10 N gave 22 % of the beam's deflection, and 103 Hz for 54 Hz."""
    mesh = bar(1)
    clamp, second = hold(mesh, 0, 0.0), 0.01 ** 4 / 12
    with pytest.warns(LinearTetrahedraLockingWarning) as raised:
        result = solve_connected_elasticity_3d(mesh, prescribed_displacement=clamp, links={"tip": link(1)},
                                               force={"tip": (0, 0, -10.0)}, **ELASTIC)
    assert len(raised) == 1 and raised[0].filename == __file__ and "reaches 0.2 m" in str(raised[0].message)
    beam = 10 * 0.2 ** 3 / (3 * 200e9 * second)
    assert -result.points["tip"].displacement[2] < 0.3 * beam
    with pytest.warns(LinearTetrahedraLockingWarning) as raised:
        modes = solve_connected_modes_3d(mesh, prescribed_displacement=clamp, links={"tip": link(1)},
                                         point_masses={"tip": PointMass(mass=0.1)}, **DENSE)
    assert len(raised) == 1 and raised[0].filename == __file__
    mass = 0.1 + 33 / 140 * 7850 * 0.2 * 1e-4                                  # Rayleigh's share of the bar
    assert modes.frequency[0] > 1.5 * np.sqrt(3 * 200e9 * second / 0.2 ** 3 / mass) / (2 * np.pi)
    with slender_solids_reported():
        assert locking(lambda: solve_connected_modes_3d(mesh, prescribed_displacement=clamp, **DENSE)) is None


HOLDS = {
    "a held link": dict(links={"a": link(0)}, prescribed_points={("a", c): 0.0 for c in ALL}),
    "a rigid link on a spring": dict(links={"a": link(0)}, springs={"s": PointSpring("a", **STIFF)}),
    "a distributing link on a spring": dict(links={"a": link(0, DistributingLink)}, springs={"s": PointSpring("a", **STIFF)})}


@pytest.mark.parametrize("name", HOLDS)
def test_a_solid_without_supports_is_read_from_its_connections(name):
    for across, reach in ((1, 0.2), (6, None)):
        mesh = bar(across, 20 if across == 1 else 120)
        assert locking(lambda: solve_connected_elasticity_3d(mesh, **HOLDS[name], **ELASTIC, **WEIGHT)) == reach


def test_a_caller_is_given_what_the_solver_finds():
    mesh, found = bar(1, 20), []
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with slender_solids_reported(found):
            for _ in range(2):
                solve_connected_elasticity_3d(mesh, **HOLDS["a held link"], **ELASTIC, **WEIGHT)
    assert [type(solid) for solid in found] == [SlenderSolid3D] * 2 and found[0] == found[1]
    for wrong in ((), {}, True):
        with pytest.raises(TypeError, match="found must be a list"), slender_solids_reported(wrong):
            pass
    assert found[0].reach == pytest.approx(0.2) and slender_solids(mesh, prescribed_displacement={}) == []


def test_both_ends_hold_and_a_loaded_link_does_not():
    mesh = bar(1)
    ends = {"links": {"a": link(0), "b": link(1)}, "force": {"b": (0, 0, -1.0)}}
    one = {("a", c): 0.0 for c in ALL}
    assert locking(lambda: solve_connected_elasticity_3d(mesh, prescribed_points=one, **ends, **ELASTIC)) == 0.2
    both = {**one, ("b", "uz"): 0.0, ("b", "uy"): 0.0}
    assert locking(lambda: solve_connected_elasticity_3d(
        mesh, prescribed_points=both, links=ends["links"], **ELASTIC, **WEIGHT)) == 0.1
    # a spring holds along its own axes only: turned by 90 degrees about x, its y is the global z
    turned = PointSpring("b", translational_spring_stiffness=(0, 1e6, 0), axes=((1, 0, 0), (0, 0, 1), (0, -1, 0)))
    from galerkin.structural_connections3d import connected_system
    far = set(np.flatnonzero(mesh.nodes[:, 0] == mesh.nodes[:, 0].max()).tolist())
    for points, axes in (({k: 0.0 for k in one if k[1] != "uz"}, {2}), (one, set())):      # and only where nothing else holds
        system, _ = connected_system(mesh, prescribed_displacement=None, prescribed_points=points, links=ends["links"],
                            springs={"s": turned}, pretension_sections=None, bonded_interfaces=None, **ELASTIC)
        assert {c for n, c in system.holders() if n in far} == axes


def two_bars(gap):
    """The bar twice along x, with separate nodes and ``gap`` between them; the first is clamped at x = 0."""
    first = bar(1)
    x, count = first.nodes + (0.2 + gap, 0, 0), first.num_nodes
    faces = {f"{side}_{tag}": f + shift for side, shift in (("a", 0), ("b", count)) for tag, f in first.tagged_faces.items()}
    mesh = Mesh3D(np.vstack([first.nodes, x]), np.vstack([first.tets, first.tets + count]), tagged_faces=faces)
    return mesh, count


@pytest.mark.parametrize("how", ["bond", "section", "link", "spring", "none"])
def test_a_solid_that_hangs_on_another_one_is_held_where_they_join(how):
    mesh, count = two_bars(0.0 if how in ("bond", "section") else 0.01)
    join = {"bond": dict(bonded_interfaces=[("a_x1", "b_x0")]),
            "section": dict(pretension_sections={"s": PretensionSection(("a_x1", "b_x0"), adjustment=0.0)}),
            "link": dict(links={"j": RigidLink(("a_x1", "b_x0"), position=(0.205, 0.005, 0.005))}),
            "spring": dict(links={"a": RigidLink("a_x1", position=(0.2, 0.005, 0.005)),
                                  "b": RigidLink("b_x0", position=(0.21, 0.005, 0.005))},
                           springs={"s": PointSpring("a", "b", **STIFF)}),
            "none": {}}[how]
    from galerkin.structural_connections3d import connected_system
    given = dict(links=None, prescribed_points=None, springs=None, pretension_sections=None, bonded_interfaces=None)
    clamp = hold(mesh, 0, 0.0)
    if how == "none":
        with pytest.raises(ValueError, match="free motions"):
            connected_system(mesh, prescribed_displacement=clamp, **given, **ELASTIC)
        return
    system, _ = connected_system(mesh, prescribed_displacement=clamp, **{**given, **join}, **ELASTIC)
    held = {n for n, _ in system.holders()}
    assert held == {int(n) for n in np.flatnonzero(mesh.nodes[:, 0] == 0)} | {
        int(n) + count for n in np.flatnonzero(bar(1).nodes[:, 0] == 0)}       # not the first bar's far end
    found = slender_solids(mesh, prescribed_displacement=system.holders())
    np.testing.assert_allclose([s.reach for s in found], [0.2, 0.2], rtol=1e-12)


def test_a_soft_spring_does_not_shorten_a_supported_solid():
    """Independent review: 1 N/m at the free end halved the reach, and a locked bar 3.5 thicknesses long went without a warning."""
    mesh = box(0.035, 0.01, 0.01, 7, 2, 2)
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=box_mesh(0.035, 0.01, 0.01, 7, 2, 2).tagged_faces)
    soft = dict(links={"e": DistributingLink("x1", position=(0.035, 0.005, 0.005))},
                springs={"s": PointSpring("e", translational_spring_stiffness=(1.0, 1.0, 1.0))})
    clamp = hold(mesh, 0, 0.0)
    assert locking(lambda: solve_connected_elasticity_3d(mesh, prescribed_displacement=clamp, **ELASTIC, **WEIGHT)) == 0.035
    assert locking(lambda: solve_connected_elasticity_3d(mesh, prescribed_displacement=clamp, **soft, **ELASTIC, **WEIGHT)) == 0.035


@pytest.mark.parametrize("how", ["bond", "section", "link", "spring"])
def test_a_row_of_blocks_is_read_as_one_bar(how):
    """Five cubes, 2 elements across: 46 to 49 % too stiff joined stiffly. With 6 across, or joined by springs, no warning."""
    def solve(across):
        cube, gap = box_mesh(1, 1, 1, across, across, across), 0.1 if how in ("link", "spring") else 0.0
        faces = {f"b{i}_{tag}": f + i * cube.num_nodes for i in range(5) for tag, f in cube.tagged_faces.items()}
        mesh = Mesh3D(np.vstack([cube.nodes + (i * (1 + gap), 0, 0) for i in range(5)]),
                      np.vstack([cube.tets + i * cube.num_nodes for i in range(5)]), tagged_faces=faces)
        pairs = [(f"b{i}_x1", f"b{i + 1}_x0") for i in range(4)]
        middle = [(1.1 * i + 1.05, 0.5, 0.5) for i in range(4)]
        ends = {f"{side}{i}": RigidLink(pair[k], position=at) for i, (pair, at) in enumerate(zip(pairs, middle))
                for k, side in enumerate("pq")}
        join = {"bond": dict(bonded_interfaces=pairs),
                "section": dict(pretension_sections={f"s{i}": PretensionSection(p, adjustment=0.0) for i, p in enumerate(pairs)}),
                "link": dict(links={f"l{i}": RigidLink(p, position=at) for i, (p, at) in enumerate(zip(pairs, middle))}),
                "spring": dict(links=ends, springs={f"s{i}": PointSpring(
                    f"p{i}", f"q{i}", translational_spring_stiffness=(2e11,) * 3,
                    rotational_spring_stiffness=(2e10,) * 3) for i in range(4)})}[how]
        return locking(lambda: solve_connected_elasticity_3d(mesh, prescribed_displacement=hold(mesh, 0, 0.0), **join,
                                                             **ELASTIC, **WEIGHT))
    assert solve(2) == (None if how == "spring" else pytest.approx(5.4 if how == "link" else 5.0))
    assert solve(6) is None


@pytest.mark.parametrize("how", ["bond", "section", "link"])
def test_a_rigid_link_over_four_legs_does_not_hide_them(how):
    """Each leg is four cubes, 2 elements across; the link makes a box 5 x 5 x 4 of them all."""
    cube = box_mesh(1, 1, 1, 2, 2, 2)
    at = [(leg, i, (*xy, i)) for leg, xy in zip("abcd", ((0, 0), (4, 0), (0, 4), (4, 4))) for i in range(4)]
    mesh = Mesh3D(np.vstack([cube.nodes + o for *_, o in at]), np.vstack([cube.tets + k * cube.num_nodes for k in range(16)]),
                  tagged_faces={f"{leg}{i}_{tag}": f + k * cube.num_nodes for k, (leg, i, _) in enumerate(at)
                                for tag, f in cube.tagged_faces.items()})
    pairs = [(f"{leg}{i}_z1", f"{leg}{i + 1}_z0") for leg in "abcd" for i in range(3)]
    join = {"bond": dict(bonded_interfaces=pairs), "link": {},
            "section": dict(pretension_sections={str(i): PretensionSection(p, adjustment=0.0) for i, p in enumerate(pairs)})}[how]
    beside = {str(i): RigidLink(p, position=(0.0, 0.0, 0.0)) for i, p in enumerate(pairs)} if how == "link" else {}
    top = {"links": {**beside, "top": RigidLink(tuple(f"{leg}3_z1" for leg in "abcd"), position=(2.5, 2.5, 4.0))}, "force": {"top": (1.0, 0, 0)}}
    assert locking(lambda: solve_connected_elasticity_3d(mesh, prescribed_displacement=hold(mesh, 2, 0.0), **join, **top,
                                                         **ELASTIC)) == 4.0


def test_a_very_long_bar_is_refused_for_its_length_not_for_springs_it_does_not_have():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(3000.0, 1.0, 1.0, 750, 1, 1))
    end = {"links": {"tip": RigidLink("x1", position=(3000.0, 0.5, 0.5))}, "force": {"tip": (0, 0, -1.0)}}
    with pytest.raises(ValueError, match="very long, thin solids") as refused:
        solve_connected_elasticity_3d(mesh, prescribed_displacement=hold(mesh, 0, 0.0), **end, **ELASTIC)
    assert "spring" not in str(refused.value)


def test_a_curved_mesh_is_read_as_the_straight_one():
    straight = QuadraticMesh3D(box(1.0, 1.0, 0.01, 4, 4, 1))
    curved = CurvedMesh3D(straight, straight.nodes[straight.linear_mesh.num_nodes:])
    held = {key: 0.0 for axis in (0, 1) for value in (0.0, 1.0) for key in hold(straight, axis, value)}
    found = slender_solids(curved, prescribed_displacement=held)
    assert found and found == slender_solids(straight, prescribed_displacement=held)
    for solve, heat in ((solve_elasticity_3d, {}),
                        (solve_thermoelasticity_3d, dict(temperature=np.full(curved.num_nodes, 310.0), stress_free_temperature=300.0,
                                                         linear_expansion_coefficient=1e-5))):
        with pytest.warns(CoarseThinPlateWarning):
            solve(curved, youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held, **heat)
