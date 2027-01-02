# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin._thermal_buckling3d``: thin parts under compression, and the temperature change at which a solid buckles."""
import math

import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, _thermal_buckling3d as thermal, box_mesh
from galerkin.anisotropic_material import isotropic_elasticity_tensor
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.kernels import BucklingTooLarge, thermal_buckling, thin_parts
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

COPPER = {"youngs_modulus": 117e9, "poisson_ratio": .34}
ALPHA = 17e-6


def held(mesh, at, components=(0, 1, 2)):
    return {(int(n), c): 0.0 for n in np.flatnonzero(at(mesh.nodes)) for c in components}


def strip(length=.04, width=.008, thickness=.0005, cells=(20, 4, 1)):
    mesh = box_mesh(length, width, thickness, *cells)
    return mesh, held(mesh, lambda x: (x[:, 0] < 1e-12) | (x[:, 0] > length*(1 - 1e-12)))


def plate(side, thickness, cells):
    mesh = box_mesh(side, side, thickness, cells, cells, 1)
    return mesh, held(mesh, lambda x: np.any((x[:, :2] < 1e-12) | (x[:, :2] > side*(1 - 1e-12)), axis=1))


def heated(mesh, fixed, rise, **more):
    change = np.broadcast_to(np.asarray(rise, dtype=float), mesh.num_nodes)
    return {"temperature": 300 + change, "stress_free_temperature": 300.0, "linear_expansion_coefficient": ALPHA,
            "prescribed_displacement": fixed, **COPPER, **more}


def parts_of(mesh, arguments):
    stress = solve_thermoelasticity_3d(mesh, **arguments).stress
    return thin_parts(mesh, stress=stress, youngs_modulus=arguments["youngs_modulus"])


@pytest.mark.parametrize("length, width, thickness", [(.04, .008, .0005), (.06, .01, .0003), (.04, .008, .001), (.1, .01, .00025)])
def test_clamped_strips_against_the_column(length, width, thickness):
    """pi^2 / 3 (t / L)^2 / alpha: 30.2, 4.8, 121 and 1.2 K."""
    mesh, fixed = strip(length, width, thickness)
    critical = math.pi**2/3*(thickness/length)**2/ALPHA
    found = thermal_buckling(mesh, **heated(mesh, fixed, critical))
    assert found.factor == pytest.approx(1, rel=.05)
    assert found.where[0] == pytest.approx(length/2) and not found.loads_alone and not found.at_most


@pytest.mark.parametrize("side, thickness", [(.1, .001), (.05, .0004)])
def test_clamped_square_plates(side, thickness):
    """N = 5.33 pi^2 D / b^2 with equal compression both ways, where thermal stress is E alpha T / (1 - nu)."""
    mesh, fixed = plate(side, thickness, 20)
    critical = 5.33*math.pi**2*(thickness/side)**2/(12*(1 + COPPER["poisson_ratio"])*ALPHA)
    assert thermal_buckling(mesh, **heated(mesh, fixed, critical)).factor == pytest.approx(1, rel=.05)


def test_factor_falls_to_its_limit_and_agrees_with_the_buckling_solver():
    factors = []
    for cells in ((20, 4, 1), (40, 8, 1), (60, 12, 1)):
        mesh, fixed = strip(cells=cells)
        factors.append(thermal_buckling(mesh, **heated(mesh, fixed, 60.0)).factor)
    assert factors[0] > factors[1] > factors[2] > .99*factors[1]
    quadratic = QuadraticMesh3D(mesh)
    value = thermal._lifted(quadratic, fixed)
    whole = {(int(n), int(c)): 0.0 for n, c in np.argwhere(~np.isnan(value))}
    solved = solve_linear_buckling_3d(quadratic, **{**heated(mesh, whole, 60.0), "temperature": np.full(quadratic.num_nodes, 360.0)})
    assert factors[2] == pytest.approx(solved.load_factor[0], rel=2e-3)


def test_a_coarse_mesh_is_cut():
    """Eight elements across a clamped plate give 1.5 times the factor of the closed form, which would call it stable at 1.35 times
    its limit: cut elements find that it buckles, and say that this is the most it can be."""
    mesh, fixed = plate(.1, .001, 8)
    limit = 5.33*math.pi**2*.01**2/(12*(1 + COPPER["poisson_ratio"])*ALPHA)
    quadratic = QuadraticMesh3D(mesh)
    coarse, resolution = thermal._once(mesh, quadratic, thermal._lifted(quadratic, fixed), np.full(mesh.num_nodes, 1.35*limit),
                                       np.zeros((1, 3)), COPPER, ALPHA, 10**6)
    assert coarse.factor > 1.05 and 1 + resolution**4 > 1.5
    found = thermal_buckling(mesh, **heated(mesh, fixed, 1.35*limit))
    assert found.factor < .95 and found.at_most and found.unknowns > 3*quadratic.num_nodes


def test_limits_of_size(monkeypatch):
    mesh, fixed = plate(.1, .001, 4)
    monkeypatch.setattr(thermal, "MOST_REFINED", 1000)
    found = thermal_buckling(mesh, **heated(mesh, fixed, 400.0))
    assert found.at_most and found.factor < 1
    with pytest.raises(BucklingTooLarge, match="half the size") as refused:
        thermal_buckling(mesh, **heated(mesh, fixed, 20.0))
    assert refused.value.coarse
    monkeypatch.setattr(thermal, "MOST_UNKNOWNS", 1000)
    mesh, fixed = strip()
    with pytest.raises(BucklingTooLarge, match="the limit is 1,000") as refused:
        thermal_buckling(mesh, **heated(mesh, fixed, 60.0))
    assert not refused.value.coarse


def test_limit_of_memory(monkeypatch):
    """A compact body of fewer unknowns than the limit would hold more numbers than a factorization may; it is refused before a
    matrix is made."""
    mesh, fixed = plate(.1, .001, 42)
    monkeypatch.setattr(thermal, "MOST_NUMBERS", 10**6)
    monkeypatch.setattr(thermal, "QuadraticBulk", lambda *a, **k: pytest.fail("a matrix was made"))
    with pytest.raises(BucklingTooLarge, match="numbers; the limit is 1,000,000") as refused:
        thermal_buckling(mesh, **heated(mesh, fixed, 60.0))
    assert not refused.value.coarse


def test_shortened_strip_keeps_its_other_load():
    """Ends pushed together by d: factor alpha T + d / L is the strain at which the strip buckles; beyond it the push alone does."""
    mesh, fixed = strip()
    strain = ALPHA*60*thermal_buckling(mesh, **heated(mesh, fixed, 60.0)).factor
    right = mesh.nodes[:, 0] > .04*(1 - 1e-12)
    for part, alone in ((.4, False), (-.5, False), (1.2, True)):
        pushed = {**fixed, **{(int(n), 0): -part*strain*.04 for n in np.flatnonzero(right)}}
        found = thermal_buckling(mesh, **heated(mesh, pushed, 60.0))
        assert found.loads_alone is alone
        assert found.factor == (0 if alone else pytest.approx((1 - part)*strain/(ALPHA*60), rel=.05))


def test_force_alone():
    """An end whose points slide along the strip is a hinge and takes no stress from the heat; a force on it buckles the column at
    20.19 EI / L^2."""
    mesh, fixed = strip()
    right = np.flatnonzero(mesh.nodes[:, 0] > .04*(1 - 1e-12))
    slides = {pair: 0.0 for pair in fixed if not (pair[1] == 0 and pair[0] in set(right.tolist()))}
    critical = 20.19*COPPER["youngs_modulus"]*.008*.0005**3/12/.04**2
    for load, alone in ((.9, False), (1.1, True)):
        force = np.zeros((mesh.num_nodes, 3))
        force[right, 0] = -load*critical/len(right)
        found = thermal_buckling(mesh, **heated(mesh, slides, 1.0), force=force)
        assert found.loads_alone is alone and (found.factor == 0) is alone


def test_cooling_and_a_free_end_do_not_buckle():
    mesh, fixed = strip()
    assert thermal_buckling(mesh, **heated(mesh, fixed, -60.0)).factor == math.inf
    free = {pair: 0.0 for pair in fixed if mesh.nodes[pair[0], 0] < 1e-12}
    assert thermal_buckling(mesh, **heated(mesh, free, 60.0)).factor > 10
    assert not parts_of(mesh, heated(mesh, fixed, -60.0))


def test_directional_material():
    mesh, fixed = strip()
    given = heated(mesh, fixed, 60.0)
    tensor = isotropic_elasticity_tensor(youngs_modulus=given.pop("youngs_modulus"), poisson_ratio=given.pop("poisson_ratio"))
    alpha = np.array([ALPHA]*3 + [0.0]*3)
    found = thermal_buckling(mesh, **{**given, "linear_expansion_coefficient": alpha}, elasticity_tensor=tensor)
    assert found.factor == pytest.approx(thermal_buckling(mesh, **heated(mesh, fixed, 60.0)).factor, rel=1e-3)
    assert thermal._lowest_modulus(mesh, None, tensor)[0] == pytest.approx(117e9)


def test_a_directional_stiffness_is_factored_by_fronts(monkeypatch):
    """Its rounding leaves an entry on one side of the diagonal only, which sent the same solve to SuperLU, five times as long."""
    mesh, fixed = strip(cells=(40, 8, 1))
    given = heated(mesh, fixed, 60.0)
    young = given.pop("youngs_modulus")/np.array([1, 2, 3])
    compliance = np.diag(1/young) - .34/young[0]*(1 - np.eye(3))
    tensor = np.diag([0, 0, 0] + [young[0]/3]*3)
    tensor[:3, :3] = np.linalg.inv(compliance)
    del given["poisson_ratio"]
    given["linear_expansion_coefficient"] = ALPHA*np.array([1, 1.3, 2, 0, 0, 0])
    monkeypatch.setattr(thermal, "DEFINITE_COUPLINGS", 0)
    monkeypatch.setattr(thermal, "definite_factor", lambda matrix: pytest.fail("SuperLU"))
    assert 0 < thermal_buckling(mesh, **given, elasticity_tensor=tensor).factor < 1


def test_no_memory_of_superlu(monkeypatch):
    def fails(*a, **k):
        raise SystemError("gstrf was called with invalid arguments")
    monkeypatch.setattr(thermal, "definite_factor", fails)
    mesh, fixed = strip(cells=(10, 2, 1))
    with pytest.raises(MemoryError, match="found no memory"):
        thermal_buckling(mesh, **heated(mesh, fixed, 60.0))


def test_thin_parts():
    """A strip is found with its thickness, turned or not; a block and a thick strip are not; a plate between blocks is, by its own
    length; bending alone is no compression."""
    mesh, fixed = strip()
    for turn in (np.eye(3), np.linalg.qr(np.random.default_rng(3).standard_normal((3, 3)))[0]):
        turned = Mesh3D(mesh.nodes @ turn.T, mesh.tets)
        first = parts_of(turned, heated(turned, fixed, 60.0))[0]
        assert first.thickness == pytest.approx(.0005) and .03 < first.length < .05 and .25 < first.factor < .6
        assert first.strain == pytest.approx(ALPHA*60, rel=.2)
    for thick in (.003, .02):
        block, clamp = strip(thickness=thick, cells=(20, 4, 4))
        assert not parts_of(block, heated(block, clamp, 60.0))
    whole = box_mesh(.06, .01, .009, 24, 4, 9)
    middle = whole.nodes[whole.tets].mean(axis=1)
    keep = (np.abs(middle[:, 0] - .03) > .02) | (np.abs(middle[:, 2] - .0045) < .0005)
    used, cells = np.unique(whole.tets[keep], return_inverse=True)
    web = Mesh3D(whole.nodes[used], cells.reshape(-1, 4))
    first = parts_of(web, heated(web, held(web, lambda x: (x[:, 0] < 1e-12) | (x[:, 0] > .06 - 1e-12)), 60.0))[0]
    assert first.thickness == pytest.approx(.001) and .035 < first.length < .05
    two, _ = strip(cells=(20, 4, 2))
    bent = np.zeros((two.num_tets, 3, 3))
    bent[:, 0, 0] = 1e8*np.sign(two.nodes[two.tets].mean(axis=1)[:, 2] - .00025)
    assert not thin_parts(two, stress=bent, youngs_modulus=117e9)


def test_a_narrow_strip_that_runs_into_a_wide_plate():
    """The strip alone is compressed. Its faces run on into those of a plate three times as thick, over which its compression is too
    little to buckle anything."""
    block = box_mesh(1, 1, 1, 14, 25, 1)
    x = block.nodes*[.14, .1, 1]
    x[:, 2] = (x[:, 2] - .5)*np.interp(x[:, 0], [0, .09, .1, .14], [.0016, .0016, .0005, .0005])
    middle = x[block.tets].mean(axis=1)
    used, cells = np.unique(block.tets[(middle[:, 0] < .1) | (middle[:, 1] < .004)], return_inverse=True)
    mesh = Mesh3D(x[used], cells.reshape(-1, 4))
    stress = np.zeros((mesh.num_tets, 3, 3))
    stress[mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > .1, 0, 0] = -1e-4*117e9
    found = thin_parts(mesh, stress=stress, youngs_modulus=117e9)
    assert found and .0005 < found[0].thickness < .001


def test_cut_elements_fill_the_mesh():
    mesh = Mesh3D(box_mesh(1, 2, 3, 2, 2, 2).nodes, box_mesh(1, 2, 3, 2, 2, 2).tets)
    fine = thermal._refined(QuadraticMesh3D(mesh))
    assert fine.num_tets == 8*mesh.num_tets and np.sum(fine.volumes()) == pytest.approx(6)
    assert np.allclose(fine.volumes().reshape(-1, 8), (mesh.volumes()/8)[:, None]) and len(fine.boundary_faces()) == 4*len(mesh.boundary_faces())
