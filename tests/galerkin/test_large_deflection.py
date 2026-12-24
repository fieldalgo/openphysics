# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.large_deflection against the finite-deformation solver on the same mesh."""
import numpy as np
import pytest

from galerkin import large_deflection
from galerkin.elasticity import solve_elasticity
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.hexahedra import (HexMesh3D, QuadraticHexMesh3D, box_hex_mesh, estimate_large_deflection_hex_3d,
                                solve_elasticity_hex_3d)
from galerkin.hyperelasticity3d import solve_hyperelastic_3d
from galerkin.laminated_plate import IsotropicPly
from galerkin.large_deflection import LargeDeflection, estimate_large_deflection, estimate_plate_large_deflection
from galerkin.mesh import parametric_shell_mesh, rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.mindlin_plate import solve_mindlin_plate
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.shell import planar_shell_mesh, solve_laminated_shell, solve_shell

MATERIAL = {"youngs_modulus": 1.0, "poisson_ratio": 0.3}


def large_deflection_ratio(mesh, displacement, **more):
    found = estimate_large_deflection(mesh, displacement=displacement, **more)
    assert found.second_solve
    return found.ratio


def strip(rise=0.0, right=(0, 1, 2)):
    """20 x 1 x 1 in plane strain, held at both ends (at the right in the components ``right``); ``rise`` bows it up."""
    mesh = box_mesh(20.0, 1.0, 1.0, 40, 1, 4)
    x = mesh.nodes.copy()
    x[:, 2] += rise*4*x[:, 0]/20*(1 - x[:, 0]/20)
    mesh = Mesh3D(x, mesh.tets, tagged_faces=mesh.tagged_faces)
    sides = {"x0": (0, 1, 2), "x1": right, "y0": (1,), "y1": (1,)}
    return mesh, {(int(n), c): 0.0 for tag, cs in sides.items() for n in np.unique(mesh.tagged_faces[tag]) for c in cs}


@pytest.mark.parametrize("rise, right, load, true", [
    (0, (0, 1, 2), -1e-4, .96), (0, (0, 1, 2), -4e-4, .71), (0, (1, 2), -1e-4, .96),
    (1.5, (0, 1, 2), -2e-4, 1.31), (1.5, (0, 1, 2), 8e-4, .64)])
def test_against_large_deformation(rise, right, load, true):
    """A strip that stretches, one whose end slides in, and a shallow arch pushed down and pulled up."""
    mesh, held = strip(rise, right)
    traction = {"z1": np.array([0, 0, load])}
    linear = solve_elasticity_3d(mesh, prescribed_displacement=held, traction=traction, **MATERIAL).displacement
    large = solve_hyperelastic_3d(mesh, prescribed_displacement=held, traction=traction, load_steps=4, **MATERIAL).displacement
    ratio = np.abs(np.asarray(large)).max()/np.abs(linear).max()
    assert ratio == pytest.approx(true, abs=.01)
    assert large_deflection_ratio(mesh, linear, prescribed_displacement=held, **MATERIAL) == pytest.approx(ratio, abs=.02)


def test_triangles_agree_with_tetrahedra():
    """Plane strain; both meshes have 4 cells through the thickness, and the ratio is compared at the same deflection."""
    mesh, held = strip()
    solid = np.asarray(solve_elasticity_3d(mesh, prescribed_displacement=held, traction={"z1": np.array([0, 0, -4e-4])}, **MATERIAL).displacement)
    flat = rectangle_mesh(20.0, 1.0, 80, 4)
    ends = {(int(n), c): 0.0 for t in ("left", "right") for n in np.unique(flat.boundary_edges[t]) for c in (0, 1)}
    plane = np.asarray(solve_elasticity(flat, plane="strain", prescribed_displacement=ends, traction={"top": (0, -4e-4)}, **MATERIAL).displacement)
    plane = plane*np.abs(solid).max()/np.abs(plane).max()
    regions = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=(mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 7).astype(int),
                     region_names=["a", "b"])
    one = large_deflection_ratio(mesh, solid, prescribed_displacement=held, **MATERIAL)
    assert large_deflection_ratio(flat, plane, plane="strain", prescribed_displacement=ends, **MATERIAL) == pytest.approx(one, abs=.02)
    assert large_deflection_ratio(regions, solid, prescribed_displacement=held, youngs_modulus={"a": 1.0, "b": 1.0},
                                  poisson_ratio={"a": .3, "b": .3}) == pytest.approx(one, rel=1e-9)


def test_when_the_second_solve_is_made(monkeypatch):
    """Not for a small deflection, nor at rest, nor below a third of 2 volume/surface; not above the bound on unknowns."""
    mesh, held = strip()
    u = np.asarray(solve_elasticity_3d(mesh, prescribed_displacement=held, traction={"z1": np.array([0, 0, -4e-4])}, **MATERIAL).displacement)
    estimate = lambda shape: estimate_large_deflection(mesh, displacement=shape, prescribed_displacement=held, **MATERIAL)       # noqa: E731
    assert large_deflection.mean_thickness(mesh.nodes, mesh.tets) == pytest.approx(2*20/82)
    monkeypatch.setattr(large_deflection, "_relaxed", None)
    assert estimate(u/400) == estimate(0*u) == LargeDeflection(1.0, False)
    monkeypatch.setattr(large_deflection, "LEAST_DEFLECTION", 10)
    assert estimate(u) == LargeDeflection(1.0, False)
    monkeypatch.setattr(large_deflection, "LEAST_DEFLECTION", 1/3)
    monkeypatch.setattr(large_deflection, "UNKNOWNS", 100)
    assert estimate(u) == LargeDeflection(None, False)
    with pytest.raises(ValueError, match="must be zero"):
        estimate_large_deflection(mesh, displacement=u, prescribed_displacement={(0, 0): 1.0}, **MATERIAL)


SIDE = ("uy", "rx", "rz")                                                                          # plane strain


@pytest.mark.parametrize("right, load, true", [("clamped", 1e-4, .90), ("clamped", 2e-4, .76), ("clamped", 8e-4, .41),
                                               (("uy", "uz", "rx", "ry", "rz"), 8e-4, 1.0), ((), 1e-4, 1.0)])
def test_a_shell_strip(right, load, true):
    """20 x 1 x 1: clamped at both ends against mechanics.hyperelasticity3d on ten-node tetrahedra; an end that slides in and a free one."""
    mesh = planar_shell_mesh(rectangle_mesh(20.0, 1.0, 40, 2))
    held = {"left": "clamped", "bottom": SIDE, "top": SIDE, **({"right": right} if right else {})}
    given = {"traction": (0, 0, -load), "held": held}
    ratio = solve_shell(mesh, thickness=1.0, **MATERIAL, **given).large_deflection_ratio
    assert ratio == pytest.approx(true, abs=.025)
    plies = [IsotropicPly(thickness=.5, **MATERIAL)]*2
    layered = solve_laminated_shell(mesh, layers=plies, material_axis=(1, 0, 0), **given)
    assert layered.large_deflection_ratio == pytest.approx(ratio, rel=1e-6)
    heated = solve_laminated_shell(mesh, layers=[IsotropicPly(thickness=1.0, linear_expansion_coefficient=1e-5, **MATERIAL)],
                                   material_axis=(1, 0, 0), temperature_change=10.0, **given)
    assert heated.large_deflection_ratio is None


def test_a_shallow_shell_softens_and_a_deep_roof_stiffens():
    """An arch pushed down and pulled up (3D: 1.31 and 0.64 at slightly smaller deflections), and the Scordelis-Lo roof: 0.843 from
    large deformation on 2,400 ten-node tetrahedra."""
    arch = parametric_shell_mesh(lambda q: np.stack([q[:, 0], q[:, 1], 6*q[:, 0]/20*(1 - q[:, 0]/20)], 1), u_range=(0, 20.0),
                                 v_range=(0, 1.0), nx=40, ny=2)
    held = {"left": "clamped", "right": "clamped", "bottom": SIDE, "top": SIDE}
    ratio = lambda load: solve_shell(arch, thickness=1.0, traction=(0, 0, load), held=held, **MATERIAL).large_deflection_ratio   # noqa: E731
    assert 1.3 < ratio(-2e-4) < 1.5 and .58 < ratio(8e-4) < .65
    roof = parametric_shell_mesh(lambda q: np.stack([q[:, 0], 25*np.sin(q[:, 1]), 25*np.cos(q[:, 1])], 1), u_range=(0, 25.0),
                                 v_range=(0, np.radians(40)), nx=16, ny=16)
    linear = solve_shell(roof, youngs_modulus=4.32e8, poisson_ratio=0.0, thickness=.25, traction=(0, 0, -90.0),
                         held={"left": ("uy", "uz"), "right": ("ux", "ry", "rz"), "bottom": ("uy", "rx", "rz")})
    assert linear.large_deflection_ratio == pytest.approx(.843, abs=.03)


@pytest.mark.parametrize("deflection, true", [(.5, .92), (1.0, .78), (2.0, .60)])
def test_a_clamped_plate(deflection, true):
    """20 x 20 x 1 with edges that cannot move in, against ten-node large deformation; held at one edge it does not stretch."""
    mesh = rectangle_mesh(20.0, 20.0, 16, 16)
    sides = ("left", "right", "bottom", "top")
    one = solve_mindlin_plate(mesh, thickness=1.0, gauge_pressure=1e-6, supports=dict.fromkeys(sides, "clamped"), **MATERIAL)
    scale = deflection/np.abs(one.deflection).max()
    membrane = np.array([[1, .3, 0], [.3, 1, 0], [0, 0, .35]])/.91
    edge = lambda tags: [(int(n), c) for t in tags for n in np.unique(mesh.boundary_edges[t]) for c in (0, 1)]       # noqa: E731
    estimate = lambda held: estimate_plate_large_deflection(mesh, deflection=one.deflection*scale, extensional_stiffness=membrane,       # noqa: E731
                                                            strain_energy=one.strain_energy*scale**2, held=held)
    assert estimate(edge(sides)).ratio == pytest.approx(true, abs=.02)
    assert estimate(edge(["left"])).ratio > estimate(edge(sides)).ratio
    with pytest.raises(ValueError, match="held"):
        estimate([])


@pytest.mark.parametrize("load, side, least, most", [(1.5, .27, 1.5, 1.7), (1.5, .1, 1.0, 1.0), (.5, .1, 1.1, 1.2), (0, .3, 1.0, 1.0),
                                                     (-5, .27, 1.0, 1.0)])
def test_a_column_that_hardly_deflects(load, side, least, most):
    """Cantilever 50 x 1 in plane stress, end thrust in Euler loads and side deflection in thicknesses: a thrust counts below a
    third of the thickness, but a column that deflects by a tenth passes even above its buckling load, and a pulled one longer."""
    mesh = rectangle_mesh(50.0, 1.0, 150, 6)
    held = {(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["left"]) for c in (0, 1)}
    euler, tip = np.pi**2/4/50**2/12, 3/12/50**3
    result = solve_elasticity(mesh, plane="stress", prescribed_displacement=held,
                              traction={"right": (-load*euler*MATERIAL["youngs_modulus"], -side*tip*MATERIAL["youngs_modulus"])}, **MATERIAL)
    ratio = estimate_large_deflection(mesh, displacement=result.displacement, plane="stress", prescribed_displacement=held, **MATERIAL).ratio
    assert least <= ratio <= most


# ----------------------------------------------------------------------------- hexahedra

def hexahedra(order, cells=(20, 1, 1), size=(20.0, 1.0, 1.0), rise=0.0, right=(0, 1, 2), square=False):
    """``strip`` (or a plate held on its four sides, ``square``) on 8- or 27-node cells."""
    mesh = box_hex_mesh(*(np.linspace(0, s, n + 1) for s, n in zip(size, cells)))
    x = mesh.nodes.copy()
    x[:, 2] += rise*4*x[:, 0]/20*(1 - x[:, 0]/20)
    mesh = HexMesh3D(x, mesh.hexes, tagged_faces=mesh.tagged_faces)
    mesh = mesh if order == 1 else QuadraticHexMesh3D.from_mesh(mesh)
    sides = {"x0": (0, 1, 2), "x1": right, **{y: (0, 1, 2) if square else (1,) for y in ("y0", "y1")}}
    return mesh, {(int(n), c): 0.0 for tag, cs in sides.items() for n in mesh.boundary[tag] for c in cs}


def hex_ratio(mesh, held, load, **more):
    u = solve_elasticity_hex_3d(mesh, prescribed_displacement=held, traction={"z1": (0, 0, load)}, **MATERIAL).displacement
    return estimate_large_deflection_hex_3d(mesh, displacement=u, prescribed_displacement=held, **{**MATERIAL, **more}), np.abs(u).max()


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("rise, load, true", [(0, -1e-4, .899), (0, -2e-4, .756), (0, -8e-4, .408), (1.5, -1e-4, 1.162), (1.5, 8e-4, .597)])
def test_hexahedra_against_large_deformation(order, rise, load, true):
    """One cell through the strip or arch; ``true`` is solve_hyperelastic_3d on ten-node tetrahedra (20 x 1 x 2 boxes)."""
    found, _w = hex_ratio(*hexahedra(order, rise=rise), load)
    assert found.second_solve and found.ratio == pytest.approx(true, abs=.015)


def test_the_true_ratio_of_the_strip_on_ten_node_tetrahedra():
    """One of the figures above, solved here."""
    flat = box_mesh(20.0, 1.0, 1.0, 20, 1, 2)
    mesh = QuadraticMesh3D.from_mesh(flat)
    sides = {"x0": (0, 1, 2), "x1": (0, 1, 2), "y0": (1,), "y1": (1,)}
    held = {(int(n), c): 0.0 for tag, cs in sides.items() for n in mesh.boundary[tag] for c in cs}
    given = {"prescribed_displacement": held, "traction": {"z1": np.array([0, 0, -2e-4])}, **MATERIAL}
    large = np.abs(solve_hyperelastic_3d(mesh, load_steps=3, **given).displacement).max()
    assert large/np.abs(solve_elasticity_3d(mesh, **given).displacement).max() == pytest.approx(.756, abs=.003)


@pytest.mark.parametrize("order", [1, 2])
def test_a_clamped_plate_of_hexahedra_and_regions(order):
    mesh, held = hexahedra(order, (8, 8, 1), (20.0, 20.0, 1.0), square=True)
    found, _w = hex_ratio(mesh, held, -4e-4)
    assert found.ratio == pytest.approx(.821, abs=.02)
    linear = box_hex_mesh(np.linspace(0, 20, 9), np.linspace(0, 20, 9), [0, 1])
    linear = HexMesh3D(linear.nodes, linear.hexes, tagged_faces=linear.tagged_faces, regions=(np.arange(64) % 2), region_names=["a", "b"])
    split = linear if order == 1 else QuadraticHexMesh3D.from_mesh(linear)
    again, _w = hex_ratio(split, held, -4e-4, youngs_modulus={"a": 1.0, "b": 1.0})
    assert again.ratio == pytest.approx(found.ratio, rel=1e-9)


def test_a_strain_without_stress_is_the_thermal_one():
    """``initial`` of an isotropic strain gives the load and the internal modes of ``thermal``, on skewed cells of both orders."""
    from galerkin import _hex_elements as cells
    rng = np.random.default_rng(3)
    corners = (cells.CORNERS + rng.uniform(-.2, .2, (4, 8, 3)))*[3, 1, .2]
    for order, count in ((1, 8), (2, 27)):
        rule = cells.Rule(order)
        chunk = cells.ElasticCells(rule, corners, np.full(4, .4), np.full(4, .6))
        nodal = rng.uniform(0, 1e-3, (4, count))
        warm = chunk.thermal(nodal)
        load, internal = chunk.initial((nodal @ rule.value.T)[..., None, None]*np.eye(3))
        assert load == pytest.approx(warm.load, rel=1e-9, abs=1e-15)
        assert (internal is None and warm.internal is None) or internal == pytest.approx(warm.internal, rel=1e-9, abs=1e-15)
        u = rng.uniform(-1, 1, (4, count, 3))
        strain, stress = chunk.strain_stress(u)
        own = chunk.tensors(u)
        assert chunk.work(own, own) == pytest.approx(np.einsum("eak,eak->e", chunk.nodal_forces(stress), u), rel=1e-9)


def test_when_the_second_solve_of_hexahedra_is_made(monkeypatch):
    mesh, held = hexahedra(1)
    assert hex_ratio(mesh, held, -1e-6)[0] == LargeDeflection(1.0, False)
    u = solve_elasticity_hex_3d(mesh, prescribed_displacement=held, traction={"z1": (0, 0, -2e-4)}, **MATERIAL).displacement
    given = {"displacement": u, "prescribed_displacement": held, **MATERIAL}
    assert estimate_large_deflection_hex_3d(mesh, **{**given, "displacement": 0*u}) == LargeDeflection(1.0, False)
    with pytest.raises(ValueError, match="must be zero"):
        estimate_large_deflection_hex_3d(mesh, **{**given, "prescribed_displacement": {(0, 0): 1.0}})
    with pytest.raises(ValueError, match="one row per node"):
        estimate_large_deflection_hex_3d(mesh, **{**given, "displacement": u[1:]})
    monkeypatch.setattr(large_deflection, "UNKNOWNS", 100)
    assert estimate_large_deflection_hex_3d(mesh, **given) == LargeDeflection(None, False)


def test_the_solve_estimates_with_its_own_factor(monkeypatch):
    """The estimate of a call after the solve, with one factorization instead of two; the result keeps its bits."""
    from galerkin import _elasticity3d
    mesh, held = strip()
    given = dict(prescribed_displacement=held, traction={"z1": np.array([0, 0, -4e-4])}, **MATERIAL)
    plain = solve_elasticity_3d(mesh, **given)
    after = estimate_large_deflection(mesh, displacement=plain.displacement, prescribed_displacement=held, **MATERIAL)
    made, factor = [], _elasticity3d.factor_operator
    monkeypatch.setattr(_elasticity3d, "factor_operator", lambda *a, **k: made.append(1) or factor(*a, **k))
    result = solve_elasticity_3d(mesh, estimate_large_deflection=True, **given)
    found = result.large_deflection
    assert len(made) == 1 and found.second_solve and found.wall_time > 0
    assert found.ratio == pytest.approx(after.ratio, rel=1e-12, abs=0)
    for name in ("displacement", "strain", "stress", "reaction_force", "residual_force"):
        assert getattr(result, name).tobytes() == getattr(plain, name).tobytes()
    assert plain.large_deflection is None


def test_an_iterated_solve_estimates_too(monkeypatch):
    mesh = box_mesh(10.0, 10.0, 1.0, 26, 26, 6)
    held = {(int(n), c): 0.0 for tag in ("x0", "x1", "y0", "y1") for n in np.unique(mesh.tagged_faces[tag]) for c in range(3)}
    given = dict(prescribed_displacement=held, traction={"z1": np.array([0, 0, -1e-2])}, direct_fallback=False, **MATERIAL)
    plain = solve_elasticity_3d(mesh, **given)
    result = solve_elasticity_3d(mesh, estimate_large_deflection=True, **given)
    assert result.solver_path == plain.solver_path and plain.solver_path["iterations"] > 0 and not plain.solver_path["factorized"]
    after = estimate_large_deflection(mesh, displacement=result.displacement, prescribed_displacement=held, direct_fallback=False,
                                      **MATERIAL)
    assert after.second_solve and result.large_deflection.ratio == pytest.approx(after.ratio, rel=1e-4, abs=0)
    # the loose stop (SECOND_RTOL) is the check's alone: even a useless one leaves every bit of the answer
    monkeypatch.setattr(large_deflection, "SECOND_RTOL", 0.5)
    useless = solve_elasticity_3d(mesh, estimate_large_deflection=True, **given)
    assert useless.large_deflection.ratio != result.large_deflection.ratio
    for other in (result, useless):
        for name in ("displacement", "strain", "stress", "reaction_force", "residual_force"):
            assert getattr(other, name).tobytes() == getattr(plain, name).tobytes()


def test_a_function_says_whether_the_solve_estimates_and_what_it_does_not_take_is_refused():
    mesh, held = strip()
    given = dict(prescribed_displacement=held, traction={"z1": np.array([0, 0, -4e-4])}, **MATERIAL)
    seen = []
    result = solve_elasticity_3d(mesh, estimate_large_deflection=lambda u: seen.append(u) or False, **given)
    assert result.large_deflection is None and np.array_equal(seen[0], result.displacement)
    with pytest.raises(TypeError, match="True, False or a function"):
        solve_elasticity_3d(mesh, estimate_large_deflection=1, **given)
    moved = {**held, next(iter(held)): 1e-3}
    for change in ({"prescribed_displacement": moved}, {"youngs_modulus": None, "poisson_ratio": None, "elasticity_tensor": np.eye(6)}):
        with pytest.raises(ValueError, match="estimate_large_deflection takes linear tetrahedra"):
            solve_elasticity_3d(mesh, estimate_large_deflection=True, **{**given, **change})
