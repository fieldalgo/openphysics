# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin._thermal_buckling3d``: thin parts under compression, and the temperature change at which a solid buckles."""
import math

import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, _thermal_buckling3d as thermal, box_mesh
from galerkin.anisotropic_material import isotropic_elasticity_tensor
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.kernels import BucklingTooLarge, thin_parts
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
from necked_bar import necked_bar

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
    return thin_parts(mesh, stress=stress, **{key: arguments[key] for key in ("youngs_modulus", "elasticity_tensor") if key in arguments})


def thermal_buckling(mesh, force=None, **arguments):
    return thermal.thermal_buckling(mesh, parts_of(mesh, arguments), force=force, **arguments)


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
    found = thermal_buckling(mesh, **heated(mesh, fixed, 1.25*critical))
    assert found.factor == pytest.approx(.8, rel=.05) and not found.at_most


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


def test_tension_of_a_cooled_strip_holds_it_against_a_force():
    """A force in the middle that buckles the strip alone, which cooling by 90 K holds straight."""
    mesh, fixed = strip()
    middle = np.flatnonzero(np.abs(mesh.nodes[:, 0] - .02) < 1e-9)
    force = np.zeros((mesh.num_nodes, 3))
    force[middle, 0] = 8*4*math.pi**2*COPPER["youngs_modulus"]*.008*.0005**3/12/.04**2/len(middle)
    parts = [thermal.ThinPart(.0005, .041, .0028, 1e-3, .5)]
    warm, cold = (thermal.thermal_buckling(mesh, parts, **heated(mesh, fixed, rise), force=force) for rise in (1, -90))
    assert warm.loads_alone and warm.factor == 0 and not cold.loads_alone and cold.factor == math.inf


@pytest.mark.parametrize("side, thickness, cells", [(.1, .0001, 8), (.1, .0001, 20), (.3, .0003, 4), (.1, .0002, 12)])
def test_a_very_thin_plate_on_long_elements_is_not_called_stable(side, thickness, cells):
    """Ten-node elements 20 to 250 thicknesses long are up to 1,000 times too stiff. A plate that buckles at 0.8 of its temperature
    is then said to buckle or not to be known."""
    mesh, fixed = plate(side, thickness, cells)
    critical = 5.33*math.pi**2*(thickness/side)**2/(12*(1 + COPPER["poisson_ratio"])*ALPHA)
    try:
        found = thermal_buckling(mesh, **heated(mesh, fixed, 1.25*critical))
    except BucklingTooLarge:
        return
    assert found.factor < 1 and found.at_most


def test_an_odd_case_of_the_random_bodies():
    """Cut twice, a plate 286 times as wide as thick with five elements to a side still gave 4.2 times its factor."""
    mesh, fixed = plate(.0486, .00017, 5)
    critical = 5.33*math.pi**2*(.00017/.0486)**2/(12*(1 + COPPER["poisson_ratio"])*ALPHA)
    with pytest.raises(BucklingTooLarge):
        thermal_buckling(mesh, **heated(mesh, fixed, critical/.755))


def test_the_last_change_settles_a_stable_strip():
    """h k is too large to trust the factor 1.24 of the first mesh, but the next one is hardly lower."""
    mesh, fixed = strip(thickness=.001, cells=(10, 2, 1))
    given = heated(mesh, fixed, 95.0)
    found = thermal_buckling(mesh, **given)
    assert 1.2 < found.factor < 1.4 and found.unknowns == 3*QuadraticMesh3D(thermal._refined(QuadraticMesh3D(mesh))).num_nodes
    assert found.factor < 1 + thermal.LEFT_BY_A_CUT*max(part.excess() for part in parts_of(mesh, given))


def layered(thicknesses, moduli, rise, cells=(20, 4)):
    """A strip of 40 x 8 mm of layers that are held at both ends, and the arguments of its solve."""
    count = len(moduli)
    mesh = box_mesh(.04, .008, 1, *cells, count)
    heights = np.concatenate([[0], np.cumsum(thicknesses)])
    nodes = mesh.nodes*[1, 1, 0] + np.outer(heights[np.rint(mesh.nodes[:, 2]*count).astype(int)], [0, 0, 1])
    regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, 2]*count).astype(int)
    names = [f"layer{k}" for k in range(count)]
    mesh = Mesh3D(nodes, mesh.tets, regions=regions, region_names=names)
    fixed = held(mesh, lambda x: (x[:, 0] < 1e-12) | (x[:, 0] > .04 - 1e-12))
    return mesh, {**heated(mesh, fixed, rise), "youngs_modulus": dict(zip(names, moduli)), "poisson_ratio": .34}


@pytest.mark.parametrize("thicknesses, moduli, starts", [
    ((.001, .0003, .001), (3e6, 117e9, 3e6), 11.5), ((.001, .0003, .001), (5e7, 117e9, 5e7), 13.4),
    ((.0003, .002, .0003), (117e9, 5e6, 117e9), 15.3)])
def test_a_foil_between_soft_layers(thicknesses, moduli, starts):
    """Copper 0.3 mm thick buckles at 11 K alone. The soft layers hardly hold it, but made the whole look 2 mm thick, which
    buckles at 300 to 800 K."""
    mesh, given = layered(thicknesses, moduli, 30.0)
    found = parts_of(mesh, given)
    assert found[0].thickness == pytest.approx(.0003) and found[0].factor < 30/starts
    assert 30*thermal_buckling(mesh, **given).factor == pytest.approx(starts, rel=.05)
    cool, given = layered(thicknesses, moduli, 1.0)
    assert not parts_of(cool, given)


def test_a_harder_coat_holds_a_foil_more():
    """Without a solve, 2 GPa beside the foil already count for more than 3 MPa."""
    soft, hard = (parts_of(*layered((.001, .0003, .001), (modulus, 117e9, modulus), 30.0))[0].factor for modulus in (3e6, 2e9))
    assert hard > 1.4*soft


def test_a_laminate_thicker_than_the_plate_it_bends_as():
    """Copper of 0.3 mm in 1 mm of a tenth of its modulus on both sides is 2.3 mm thick and bends as 1.6 mm."""
    mesh, given = layered((.001, .0003, .001), (12e9, 117e9, 12e9), 60.0)
    young = np.array([12e9, 117e9, 12e9])[mesh.regions]
    stress = np.zeros((mesh.num_tets, 3, 3))
    stress[:, 0, 0] = -1.3e-3*young
    found = thin_parts(mesh, stress=stress, youngs_modulus=given["youngs_modulus"])
    assert found and found[0].thickness == pytest.approx(1.59e-3, rel=.01)


def test_a_foil_on_a_pad_on_a_block_and_one_buried():
    """161 K for the first; rays from outside never reach the foil inside the second."""
    mesh, given = layered((.0003, .001, .005), (117e9, 5e6, 117e9), 320.0)
    assert parts_of(mesh, given)[0].thickness == pytest.approx(.0003)
    assert thermal_buckling(mesh, **given).factor == pytest.approx(.5, abs=.03)
    buried, given = layered((.004, .0005, .0001, .0005, .004), (117e9, 5e6, 117e9, 5e6, 117e9), 150.0)
    assert parts_of(buried, given)[0].thickness == pytest.approx(.0001)


def test_a_layer_that_is_not_much_softer_bends_along():
    """Copper on a material of a fifth of its modulus is one laminate: its bending thickness by the theory of beams."""
    mesh, given = layered((.0003, .0006), (100e9, 20e9), 100.0)
    stretch, first = 100*.3 + 20*.6, 100*.3**2/2 + 20*(.9**2 - .3**2)/2
    second = 100*.3**3/3 + 20*(.9**3 - .3**3)/3
    assert parts_of(mesh, given)[0].thickness == pytest.approx(1e-3*math.sqrt(12*(second - first**2/stretch)/stretch))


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
    assert thermal.lowest_modulus(mesh, None, tensor)[0] == pytest.approx(117e9)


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


def frame(length, side, wall, keep, long=60):
    """Part of a square tube along x, and a compression of 0.1 % in it: ``keep(x, y, z)`` of the middles of its cells, in parts of
    its length and of its side. Its walls are one cell thick and its sides ten cells wide."""
    block = box_mesh(1, 1, 1, long, 10, 10)
    lines = np.concatenate([[0], np.linspace(wall, side - wall, 9), [side]])
    at = np.rint(block.nodes*[long, 10, 10]).astype(int)
    nodes = np.column_stack((at[:, 0]*length/long, lines[at[:, 1]], lines[at[:, 2]]))
    middle = nodes[block.tets].mean(axis=1)
    on_wall = np.abs(middle[:, 1:] - side/2).max(axis=1) > side/2 - wall
    used, cells = np.unique(block.tets[on_wall & keep(middle[:, 0]/length, *(middle[:, 1:]/side).T)], return_inverse=True)
    mesh = Mesh3D(nodes[used], cells.reshape(-1, 4))
    stress = np.zeros((mesh.num_tets, 3, 3))
    stress[:, 0, 0] = -1e-3*117e9
    return thin_parts(mesh, stress=stress, youngs_modulus=117e9)[0].factor


@pytest.mark.parametrize("length, side, wall, column", [(.3, .01, .001, True), (.3, .04, .0004, False)])
def test_the_estimate_of_a_tube_is_that_of_its_section(length, side, wall, column):
    """A strip 1 mm thick and 300 mm long buckles at 0.04 times this compression, a square tube of that wall at 5 times: as a column
    of its second moment. A wide one buckles in its walls first, as plates 4 pi^2 / 12 (1 - nu^2) (t / b)^2."""
    inner, outer = side - 2*wall, side
    expected = (4*math.pi**2*(outer**4 - inner**4)/12/(outer**2 - inner**2)/length**2 if column
                else 4*math.pi**2/12/(1 - .34**2)*(wall/side)**2)/1e-3
    assert .5*expected < frame(length, side, wall, lambda x, y, z: x > -1) < 1.1*expected


@pytest.mark.parametrize("keep", [
    lambda x, y, z: (z > .9) | (z < .1) | (x < .02) | (x > .98),                          # two strips between end walls
    lambda x, y, z: (z > .9) | (z < .1) | (y > .9) & ((x < .02) | (x > .98)),              # joined on one side only
    lambda x, y, z: (z > .9) | (z < .1) | (np.abs(x*4 % 1 - .5) < .04) | (x < .02) | (x > .98),      # rungs between them
    lambda x, y, z: ~((z > .9) & (np.abs(x - .5) < .01) & (np.abs(y - .5) < .3)),           # a hole one cell long in one wall
    lambda x, y, z: (np.abs(x - .5) > .1) | (np.abs(y - .5) > .3) & (np.abs(z - .5) > .3),     # four corners left at windows
    lambda x, y, z: (z > .9) | (z < .1) | (y > .9) | (y < .1) & (np.abs(x - .8) > .05)])     # a side wall with a gap
def test_what_changes_along_it_is_judged_as_strips(keep):
    """What the legs, the rungs and the edges of a window do by themselves comes first."""
    assert frame(.1, .005, .0005, keep) < 1


def test_three_strips_and_a_tube_with_a_fin_are_judged_as_strips():
    block = box_mesh(.1, .01, .01, 50, 10, 20)
    x, _, z = (block.nodes[block.tets].mean(axis=1)/[.1, .01, .01]).T
    used, cells = np.unique(block.tets[(np.abs(z - .5) > .4) | (np.abs(z - .5) < .05) | (x < .02) | (x > .98)], return_inverse=True)
    mesh = Mesh3D(block.nodes[used], cells.reshape(-1, 4))
    stress = np.zeros((mesh.num_tets, 3, 3))
    stress[:, 0, 0] = -1e-3*117e9
    assert thin_parts(mesh, stress=stress, youngs_modulus=117e9)[0].factor < 1
    block = box_mesh(.1, .02, .005, 50, 40, 10)                                 # a closed box of 5 mm and a fin of 15 mm
    _, y, z = (block.nodes[block.tets].mean(axis=1)*1e3).T
    for fin in (False, True):
        used, cells = np.unique(block.tets[(y < 5) & ((y < .5) | (y > 4.5) | (z < .5) | (z > 4.5)) | fin & (z < .5)], return_inverse=True)
        mesh = Mesh3D(block.nodes[used], cells.reshape(-1, 4))
        stress = np.zeros((mesh.num_tets, 3, 3))
        stress[:, 0, 0] = -1e-3*117e9
        factor = thin_parts(mesh, stress=stress, youngs_modulus=117e9)[0].factor
        assert factor < 1 if fin else factor > 5


@pytest.mark.parametrize("kind, width, depth, wall, length, strain", [
    ("channel", 20, 20, .5, 100, .604e-3), ("channel", 20, 20, .5, 300, .545e-3), ("channel", 20, 20, 1, 100, 2.38e-3),
    ("channel", 20, 20, 1, 300, 2.18e-3), ("angle", 20, 20, .5, 100, .332e-3), ("angle", 20, 20, .5, 300, .247e-3),
    ("angle", 20, 20, 1, 100, 1.31e-3), ("angle", 20, 20, 1, 300, .997e-3), ("tee", 20, 20, .5, 100, .464e-3),
    ("tee", 20, 20, .5, 300, .383e-3), ("tee", 20, 20, 1, 100, 1.83e-3), ("tee", 20, 20, 1, 300, 1.48e-3),
    ("channel", 20, 10, .5, 100, 2.00e-3), ("channel", 20, 10, .5, 300, 1.93e-3), ("channel", 10, 20, .5, 100, .673e-3),
    ("channel", 10, 20, .5, 300, .612e-3), ("angle", 20, 10, .5, 100, .404e-3), ("angle", 20, 10, .5, 300, .308e-3)])
def test_open_sections_are_not_held_for_stronger_than_they_are(kind, width, depth, wall, length, strain):
    """``strain``: at which the section buckles between clamped ends, by ``thermal_buckling`` on a finer mesh (mm). An estimate as
    for a wall held along both edges was 2 to 7 times that, so that nothing was said where the check is too large."""
    lines = [np.unique(np.concatenate([np.linspace(0, size, 7), *edges])) for size, edges in
             ((width, ([wall, width - wall], [(width - wall)/2, (width + wall)/2] if kind == "tee" else [])), (depth, ([wall],)))]
    block = box_mesh(1, 1, 1, 30, len(lines[0]) - 1, len(lines[1]) - 1)
    at = np.rint(block.nodes*[30, len(lines[0]) - 1, len(lines[1]) - 1]).astype(int)
    nodes = np.column_stack((at[:, 0]*length/30, lines[0][at[:, 1]], lines[1][at[:, 2]]))
    _, y, z = nodes[block.tets].mean(axis=1).T
    web = {"channel": (y < wall) | (y > width - wall), "angle": y < wall, "tee": np.abs(y - width/2) < wall/2}[kind]
    used, cells = np.unique(block.tets[web | (z < wall)], return_inverse=True)
    mesh = Mesh3D(nodes[used]*1e-3, cells.reshape(-1, 4))
    stress = np.zeros((mesh.num_tets, 3, 3))
    stress[:, 0, 0] = -2e-3*117e9
    first = thin_parts(mesh, stress=stress, youngs_modulus=117e9)[0]
    assert first.profile and .05 < first.factor*2e-3/strain < 1


def test_layers_are_not_one_section():
    """A foil in soft coats has a deep cross section and is held by nothing."""
    mesh, given = layered((.001, .0003, .001), (3e6, 117e9, 3e6), 30.0)
    assert not any(part.profile for part in parts_of(mesh, given))


@pytest.mark.parametrize("bar, neck", [(.2, (.003, .001, .0002)), (.1, (.006, .002, .0002)), (.05, (.003, .001, .0002))])
def test_bars_that_a_neck_joins_buckle_as_one(bar, neck):
    """The neck bends like a hinge: each bar alone, and the neck alone, hold up to 1.8 times the temperature at which they buckle."""
    mesh, bars = necked_bar(bar, neck, (.003, .001))
    fixed = held(mesh, lambda x: (x[:, 0] < 1e-9) | (x[:, 0] > x[:, 0].max() - 1e-9))
    warm = heated(mesh, fixed, 10.0*bars)
    factor = thermal.thermal_buckling(mesh, (), **warm).factor
    assert parts_of(mesh, heated(mesh, fixed, 11.0*factor*bars))


def test_an_expansion_bounds_what_a_neck_takes_up():
    """Without a solve: bars of 100 mm that warm by what buckles the neck between them, on the neck's own warmth alone 0.8 or less."""
    mesh, bars = necked_bar(.1, (.003, .001, .0002), (.03, .02))
    fixed = held(mesh, lambda x: (x[:, 0] < 1e-9) | (x[:, 0] > x[:, 0].max() - 1e-9))
    expansion = 10*17e-6*thermal.thermal_buckling(mesh, (), **heated(mesh, fixed, 10.0*bars)).factor
    screen = thermal.BucklingScreen(mesh, 2*expansion, youngs_modulus={"a": 117e9})
    assert screen.bound(expansion=expansion) > 1
    for _, part, length, _, least, _ in screen.levels:
        if length.max() < .004:
            assert (np.bincount(part, least)*thermal.MOVED*expansion).max() < .8


def test_strips_on_two_sides_of_a_block_are_two_parts():
    """The block's faces are in small triangles, each narrower than the strips are thick."""
    box = box_mesh(.06, .01, .02, 30, 5, 20)
    middle = box.nodes[box.tets].mean(axis=1)
    kept = (np.abs(middle[:, 0] - .03) < .01) | (middle[:, 2] < .002)
    used, tets = np.unique(box.tets[kept], return_inverse=True)
    screen = thermal.BucklingScreen(Mesh3D(box.nodes[used], tets.reshape(-1, 4)), .05, youngs_modulus=1e11)
    thin = [length for mine, _, length, *_ in screen.levels if screen.layers.thickness[mine].max() < .0021]
    assert thin and all(np.all(length < .025) for length in thin)


def test_an_arch_is_a_strip():
    """Its faces rise by 40 thicknesses along the part, and its cross section is flat all the same."""
    mesh, _ = strip(.1, .01, .0005, (40, 4, 1))
    stress = np.zeros((mesh.num_tets, 3, 3))
    stress[:, 0, 0] = -1e-3*117e9
    bent = Mesh3D(mesh.nodes + np.outer(.02*np.sin(math.pi*mesh.nodes[:, 0]/.1), [0, 0, 1]), mesh.tets)
    flat, arch = (thin_parts(one, stress=stress, youngs_modulus=117e9)[0].factor for one in (mesh, bent))
    assert arch < 2*flat


def test_cut_elements_fill_the_mesh():
    mesh = Mesh3D(box_mesh(1, 2, 3, 2, 2, 2).nodes, box_mesh(1, 2, 3, 2, 2, 2).tets)
    fine = thermal._refined(QuadraticMesh3D(mesh))
    assert fine.num_tets == 8*mesh.num_tets and np.sum(fine.volumes()) == pytest.approx(6)
    assert np.allclose(fine.volumes().reshape(-1, 8), (mesh.volumes()/8)[:, None]) and len(fine.boundary_faces()) == 4*len(mesh.boundary_faces())
