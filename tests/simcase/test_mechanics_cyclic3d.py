# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.cyclic_modes3d against its registered criteria (2026-12-24): the K numbers are those of the registration, and the thresholds are its own.

The inputs of the comparisons are written here in SI units, and supports are picked by the coordinates of the nodes, not by the document's code.
"""
import copy
import functools
import json
import math
import warnings

import cyclic_cases as C
import cyclic_documents as D
import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.special import iv, ivp, jv, jvp, kv, kvp, yv, yvp

from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.cyclic_symmetry3d import solve_cyclic_modes_3d
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import solve_rotating_modes_3d
from simcase import Document, DocumentError, build_cyclic_sector, run, solve_cyclic_modes3d
from simcase.examples import EXAMPLES

STEEL = dict(youngs_modulus=D.YOUNG, poisson_ratio=D.POISSON)
RPM = math.pi / 30


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


def codes(result):
    return [d.code for d in result.doc.diagnostics if d.severity == "warning"]


def held(mesh, where, components=(0, 1, 2)):
    return {(int(n), c): 0.0 for n in np.flatnonzero(where(mesh.nodes)) for c in components}


def on_radius(radius, at=(0.0, 0.0), count=None):
    """The nodes on the cylinder of ``radius`` (m), or, with chords of ``count`` in the whole circle, on that polygon."""
    lowest = radius * (1 - 1e-7) * (1.0 if count is None else math.cos(math.pi / count))
    return lambda x: (np.hypot(x[:, 0] - at[0], x[:, 1] - at[1]) >= lowest) & (np.hypot(x[:, 0] - at[0], x[:, 1] - at[1]) <= radius * (1 + 1e-7))


# ----------------------------------------------------------------------------- K1

@functools.lru_cache
def example_fan():
    return solved(EXAMPLES["cyclic_fan_modes"])


def heated(mesh, rise):
    return dict(temperature=np.full(mesh.num_nodes, rise), stress_free_temperature=0.0, linear_expansion_coefficient=D.EXPANSION)


#: name -> (document, element order, speeds in rad/s, place of the kept speed, the engine's other arguments from its mesh)
DIRECT = {
    "fan": (EXAMPLES["cyclic_fan_modes"], 2, [0, 6000 * RPM, 12000 * RPM], 2, lambda m: dict(
        sector_count=9, rotation_axis=(0, 0, 1), position=(0, 0, 0), mode_count=3, prescribed_displacement=held(m, on_radius(0.02, count=18)))),
    "ring": (EXAMPLES["cyclic_heated_ring_modes"], 2, [0], 0, lambda m: dict(
        sector_count=24, rotation_axis=(0, 0, 1), position=(0, 0, 0), mode_count=2, harmonic_indices=[0, 1, 2, 3], **heated(m, 30.0),
        prescribed_displacement=held(m, on_radius(0.1, count=24)))),
    "moved": (D.wheel(7, at=(12.0, -30.0), start=0.7, rotation_axis=[0, 0, -1], angular_velocity="3000 rpm"), 1, [3000 * RPM], 0, lambda m: dict(
        sector_count=7, rotation_axis=(0, 0, -1), position=(0.012, -0.03, 0), mode_count=2, prescribed_displacement=held(m, lambda x: x[:, 2] == 0))),
    "roller": (D.wheel(12, order=2, size="20 mm", layers=((12.0, True, True),), supports={"z0": "roller", "bore": "fixed"}, prestress_supports={"z0": "fixed"},
                       temperature_rise="15 K", harmonic_indices=[5, 0], mode_count=5), 2, [0], 0, lambda m: dict(
        sector_count=12, rotation_axis=(0, 0, 1), position=(0, 0, 0), mode_count=5, harmonic_indices=[5, 0], **heated(m, 15.0),
        prescribed_displacement={**held(m, lambda x: x[:, 2] == 0, (2,)), **held(m, on_radius(0.02, count=72))},
        prestress_displacement=held(m, lambda x: x[:, 2] == 0))),
    "pressed": (D.wheel(5, inner=0.0, size="25 mm", gauge_pressure={"z1": "2 MPa"}, traction={"rim": ["3 MPa", "1 MPa", "0 MPa"]}, body_force_density=["0 N/m^3", "0 N/m^3", "-77 kN/m^3"],
                        mode_count=4), 1, [0], 0, lambda m: dict(
        sector_count=5, rotation_axis=(0, 0, 1), position=(0, 0, 0), mode_count=4, prescribed_displacement=held(m, lambda x: x[:, 2] == 0),
        body_force_density=[0.0, 0.0, -77e3], traction={"rim": [3e6, 1e6, 0.0], "z1": [0.0, 0.0, -2e6]})),
}


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("name", DIRECT)
def test_k1_the_arrays_of_the_direct_engine_calls(name):
    document, order, speeds, kept, arguments = DIRECT[name]
    sector = build_cyclic_sector(document)
    result = example_fan() if name == "fan" else solved(document)
    mesh = QuadraticMesh3D(sector) if order == 2 else sector
    keywords = dict(cut_faces=("cut_low", "cut_high"), mass_density=D.DENSITY, **STEEL, **arguments(mesh))
    np.testing.assert_array_equal(result.angular_velocity, speeds)
    for s, speed in enumerate(speeds):
        direct = solve_cyclic_modes_3d(mesh, angular_velocity=speed or None, **keywords)
        diameters, share = direct.nodal_diameters()
        assert np.array_equal(result.frequency[s], direct.frequency) and np.array_equal(result.multiplicity, direct.multiplicity)
        assert np.array_equal(result.harmonic_index, direct.harmonic_index) and np.array_equal(result.nodal_diameters[s], diameters)
        assert np.array_equal(result.nodal_diameter_share[s], share)
        if speed:
            assert np.array_equal(result.coriolis_shift[s], direct.coriolis_shift) and np.array_equal(result.relative_coriolis_size[s], direct.relative_coriolis_size)
        else:
            assert np.isnan(result.coriolis_shift[s]).all() and np.isnan(result.relative_coriolis_size[s]).all()
        if s == kept:
            assert np.array_equal(result.mass_normalized_displacement, direct.mass_normalized_displacement)
            if direct.displacement is not None:
                assert np.array_equal(result.displacement, direct.displacement)


# ----------------------------------------------------------------------------- the whole wheel

WHOLE = [(D.wheel(5, mode_count=6, layers=((10.0, True, True), (12.0, True, False))), 0.0),
         (D.wheel(6, order=2, size="30 mm", mode_count=6, chords=4), 0.0),
         (D.wheel(6, order=2, size="30 mm", mode_count=6, chords=4, temperature_rise="40 K", supports={"z0": "roller", "bore": "fixed"}), 40.0)]


def wheel_frequencies(result):
    """The frequencies of all indices with their copies, below the lowest that an index did not compute."""
    f, limit = result.frequency[0], result.frequency[0][:, -1].min()
    every = np.sort(np.repeat(f, result.multiplicity, axis=0).ravel())
    return every[every < limit]


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("document, rise", WHOLE)
def test_k4_the_same_wheel_solved_whole(document, rise):
    result = solved(document)
    wheel = result.wheel().mesh
    linear = getattr(wheel, "linear_mesh", wheel)
    assert linear.volumes().sum() == pytest.approx(result.mesh.volumes().sum() * document["physics"]["wheel"]["sector_count"], rel=1e-13)
    assert not cKDTree(wheel.nodes).query_pairs(1e-9)
    on_floor = wheel.nodes[:, 2] < 1e-12
    if rise:
        prescribed = {**held(wheel, lambda x: on_floor, (2,)), **held(wheel, on_radius(0.02, count=24))}
    else:
        prescribed = held(wheel, lambda x: on_floor)
    f = wheel_frequencies(result)[:12]
    whole = solve_prestressed_modes_3d(wheel, **STEEL, mass_density=D.DENSITY, prescribed_displacement=prescribed, mode_count=12,
                                       **(heated(wheel, rise) if rise else {})).frequency
    print("K4", len(f), np.abs(f / whole[:len(f)] - 1).max())
    assert len(f) >= 8 and np.abs(f / whole[:len(f)] - 1).max() <= 1e-8


def test_k5_a_ring_in_plane_strain():
    """Orders 0 to 4 lie in the indices 0 to 4 of 24 sectors: the lowest of each, at two element sizes."""
    exact = [C.plane_strain_frequencies(order, 0.06, 6e5, outer=0.1, youngs_modulus=D.YOUNG, density=D.DENSITY)[0] / (2 * math.pi) for order in range(5)]
    errors = []
    for size, chords in ((20, 2), (10, 4)):
        # chords of the same area as the arc
        fit = 1 / math.sqrt(math.sin(2 * math.pi / 24 / chords) / (2 * math.pi / 24 / chords))
        result = solved(D.wheel(24, outer=100 * fit, inner=60 * fit, blade=False, layers=((5.0, True, True),), chords=chords, size=f"{size} mm", order=2,
                                supports={"z0": "roller", "z1": "roller"}, harmonic_indices=[0, 1, 2, 3, 4], mode_count=3))
        found = [min(f for f in row if f > 0) for row in result.frequency[0]]
        errors.append(np.abs(np.array(found) / exact - 1))
    print("K5", errors)
    assert errors[1].max() <= 1e-2 and np.all(errors[1] < errors[0])


def clamped_ring_plate(order, ratio):
    """Kirchhoff's (lambda, order) of a plate clamped at ``ratio`` and 1, for lambda up to 22: f = lambda^2 sqrt(D / (rho t)) / (2 pi R^2)."""
    def determinant(k):
        rows = [[jv(order, k * r), yv(order, k * r), iv(order, k * r) / iv(order, k), kv(order, k * r) / kv(order, k * ratio)] for r in (ratio, 1)]
        rows += [[jvp(order, k * r), yvp(order, k * r), ivp(order, k * r) / iv(order, k), kvp(order, k * r) / kv(order, k * ratio)] for r in (ratio, 1)]
        return np.linalg.det(rows)
    x = np.linspace(2, 22, 400)
    v = [determinant(k) for k in x]
    return [(brentq(determinant, a, b), order) for a, b, p, q in zip(x, x[1:], v, v[1:]) if p * q < 0]


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("count, indices", [pytest.param(3, [0, 1], marks=pytest.mark.slow), pytest.param(5, [0, 2], marks=pytest.mark.slow)])
def test_k6_nodal_diameters_of_a_thin_ring_plate(count, indices):
    """An index holds many orders; the frequency of the plate's closed form says which one a mode must be, and the shape has to agree. The mesh makes all
    frequencies about 1 % too high, which is taken out before the nearest one is looked for."""
    result = solved(D.wheel(count, inner=30.0, blade=False, layers=((2.0, True, True),), size="8 mm", order=2, supports={"bore": "fixed", "rim": "fixed"},
                            mode_count=4, chords=60 // count, harmonic_indices=indices))
    table = [row for order in range(16) for row in clamped_ring_plate(order, 0.3)]
    unit = math.sqrt(D.YOUNG * 0.002 ** 2 / 12 / (1 - D.POISSON ** 2) / D.DENSITY) / (2 * math.pi * 0.1 ** 2)
    common = result.frequency[0, 0, 0] / (unit * min(k * k for k, order in table if order == 0))
    assert 1 < common < 1.03
    seen = set()
    for i, n in enumerate(indices):
        for mode, f in enumerate(result.frequency[0, i]):
            error, order = min((abs(k * k * unit * common / f - 1), m) for k, m in table if (m - n) % count == 0 or (m + n) % count == 0)
            assert result.nodal_diameters[0, i, mode] == order and result.nodal_diameter_share[0, i, mode] >= 0.95 and error < 0.02, (n, mode, order, error)
            seen.add(order)
    assert max(seen) > count


# ----------------------------------------------------------------------------- K9, K10

def base():
    return D.wheel(9, start=0.0, order=2, size="30 mm", chords=3, mode_count=3, supports={"bore": "fixed"}, angular_velocity="9000 rpm", temperature_rise="20 K",
                   traction={"rim": ["3 MPa", "1 MPa", "0 MPa"]})


@functools.lru_cache
def first_run():
    return solved(base())


def same(other, first, tolerance=1e-9):
    worst = max(np.abs(getattr(other, key) / getattr(first, key) - 1).max() for key in ("frequency", "relative_coriolis_size"))
    shift = np.abs(other.coriolis_shift - first.coriolis_shift).max() / np.abs(first.coriolis_shift).max()
    print("K9", worst, shift)
    return worst <= tolerance and shift <= tolerance and np.array_equal(other.nodal_diameters, first.nodal_diameters)


@pytest.mark.filterwarnings("ignore")
def test_k9_other_units():
    metres = base()
    for component in metres["geometry"]["components"].values():
        component["length_unit"] = "m"
        component["domain"] = {k: v / 1000 for k, v in component["domain"].items()}
        for f in component["features"]:
            if "points" in f:
                f["points"] = [[round(c / 1000, 12) for c in p] for p in f["points"]]
            for layer in f.get("layers", []):
                layer["thickness"] /= 1000
    metres["physics"]["wheel"]["angular_velocity"] = f"{9000 * RPM!r} rad/s"
    metres["mesh"]["element_size"] = "0.03 m"
    assert same(solved(metres), first_run())


def placed(document, mesh, angle, at):
    """The document on a turned and moved copy of ``mesh``: a document of its own there would be meshed anew, with other errors."""
    c, s = math.cos(angle), math.sin(angle)
    nodes = mesh.nodes @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]]) + at
    return solve_cyclic_modes3d(document, type(mesh)(nodes, mesh.tets, region_names=mesh.region_names, regions=mesh.regions, tagged_faces=mesh.tagged_faces),
                                verbose=False)


@pytest.mark.filterwarnings("ignore")
def test_k9_a_turned_and_moved_sector():
    document, first = base(), first_run()
    document["geometry"] = D.wheel(9, at=(37.0, -5.0), chords=3)["geometry"]
    document["physics"]["wheel"]["position"] = ["37 mm", "-5 mm", "0 mm"]
    assert np.abs(solved(document).frequency / first.frequency - 1).max() <= 0.05     # its own mesh
    document["geometry"] = D.wheel(9, start=0.7, at=(37.0, -5.0), chords=3)["geometry"]
    force = complex(3, 1) * complex(math.cos(0.7), math.sin(0.7))
    document["physics"]["wheel"]["traction"] = {"rim": [f"{force.real!r} MPa", f"{force.imag!r} MPa", "0 MPa"]}
    assert same(placed(document, first.mesh, 0.7, (0.037, -0.005, 0.0)), first)
    document["physics"]["wheel"]["position"] = ["36 mm", "-5 mm", "0 mm"]
    with pytest.raises(DocumentError, match="one of 9 sectors fills"):
        placed(document, first.mesh, 0.7, (0.037, -0.005, 0.0))


@pytest.mark.filterwarnings("ignore")
def test_k10_the_reversed_axis_exchanges_the_waves():
    """Each wave of the pair is named by the rotation, so the pair is the same for both axes: the wave that runs one way in space has the other value.
    (The registration said that the two values change places, which is so only for names fixed in space.)"""
    document, first = base(), first_run()
    document["physics"]["wheel"]["rotation_axis"] = [0, 0, -1]
    other = solved(document)
    scale = np.abs(first.coriolis_shift).max()
    assert scale > 1.0 and np.abs(other.coriolis_shift - first.coriolis_shift).max() <= 1e-6 * scale
    assert np.abs(other.frequency / first.frequency - 1).max() <= 1e-9


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("supports", [{}, {"z0": "roller"}], ids=["free", "roller"])
def test_an_even_temperature_changes_nothing_in_a_wheel_that_may_expand(supports):
    """No stress: a rounding remainder of it was once read as buckling."""
    cold, hot = (solved(D.wheel(6, supports=supports, size="25 mm", mode_count=4, harmonic_indices=[0, 1], **more)) for more in ({}, {"temperature_rise": "300 K"}))
    assert np.array_equal(cold.response.rigid_mode_count, hot.response.rigid_mode_count)
    np.testing.assert_allclose(hot.frequency, cold.frequency, rtol=1e-9)


@pytest.mark.filterwarnings("ignore")
def test_the_same_mode_in_three_and_in_twelve_sectors():
    """Two nodal diameters are index 1 of three sectors and index 2 of twelve: the summary names the two waves by the way the diameters run."""
    found = []
    for count, index in ((3, 1), (12, 2)):
        document = D.wheel(count, inner=50.0, blade=False, layers=((10.0, True, True),), chords=24 // count, size="20 mm", order=2, mode_count=2,
                           supports={"z0": "roller", "z1": "roller", "bore": "fixed"}, harmonic_indices=[index], angular_velocity="100 rad/s")
        result = solved(document)
        modes = result.summary()["speeds"][0]["harmonic_indices"][0]["modes"]
        found.append((next(m for m in modes if m["nodal_diameters"] == 2), result.coriolis_shift[0, 0]))
    (three, raw_three), (twelve, _raw) = found
    assert raw_three[1, 0] > 5 and set(three["coriolis_shift"]) == {"with_rotation", "against_rotation"}
    for key in ("with_rotation", "against_rotation"):
        assert three["coriolis_shift"][key]["value"] == pytest.approx(twelve["coriolis_shift"][key]["value"], rel=0.02)
    assert twelve["coriolis_shift"]["with_rotation"]["value"] < 0, "in the frame of the wheel the wave with the spin is the slower one"


# ----------------------------------------------------------------------------- the warnings

def coriolis_truth(document, part):
    """(largest relative change of a frequency by the Coriolis force on the whole wheel, does the document warn)."""
    p = document["physics"]["wheel"]
    f = solved(document).frequency[0]
    speed = part * 2 * math.pi * f[f > 0].min()
    p["angular_velocity"] = f"{speed:.12g} rad/s"
    result = solved(document)
    wheel, f = result.wheel(), result.frequency[0]
    fixed = {(int(k), i): 0.0 for rows in result.supports.values() for n, _c in rows for k in wheel.node_index[:, n] for i in range(3)}
    limit = f[:, -1].min()
    whole = solve_rotating_modes_3d(wheel.mesh, **STEEL, mass_density=D.DENSITY, rotation_axis=(0, 0, 1), position=(0, 0, 0), prescribed_displacement=fixed,
                                    angular_velocity=speed, mode_count=min(int(np.sum(f <= limit * 1.0001) * 2 + 6), 60)).frequency
    change = [abs(whole[np.argmin(np.abs(whole - f[i, k] - s))] / f[i, k] - 1) for i in range(f.shape[0]) for k in range(f.shape[1])
              for s in result.coriolis_shift[0, i, k] if f[i, k] <= limit and f[i, k] + s < 0.98 * whole.max()]
    return max(change), "W-CORIOLIS-LEFT-OUT" in codes(result)


@pytest.mark.filterwarnings("ignore")
def test_coriolis_warning_on_a_bladed_wheel():
    """One bladed wheel of the registered forty; all of them are the slow test."""
    change, warned = coriolis_truth(*D.random_wheel(2))
    assert change > 0.02 and warned


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore")
def test_coriolis_warning_on_forty_wheels():
    rows = [coriolis_truth(*D.random_wheel(seed)) for seed in range(40)]
    missed, false = sum(c > 0.02 and not w for c, w in rows), sum(c < 0.003 and w for c, w in rows)
    print("missed", missed, "false", false, "warned", sum(w for _c, w in rows))
    assert missed == 0 and false <= 2


def near_buckling(seed):
    """(part of the critical temperature, does the document warn); the critical temperature is a buckling solve of the whole wheel."""
    q = np.random.default_rng(4242 + seed)
    count, thick = int(q.integers(3, 9)), float(np.round(q.uniform(2, 8), 1))
    inner = 0.0 if seed % 2 else float(np.round(q.uniform(20, 50), 1))
    document = D.wheel(count, inner=inner, blade=False, layers=((thick, True, True),), size="25 mm", order=2, supports={"rim": "fixed"}, mode_count=2)
    result = solved(document)
    wheel = result.wheel()
    fixed = {(int(k), i): 0.0 for rows in result.supports.values() for n, _c in rows for k in wheel.node_index[:, n] for i in range(3)}
    critical = float(solve_linear_buckling_3d(wheel.mesh, **STEEL, prescribed_displacement=fixed, **heated(wheel.mesh, 1.0)).load_factor[0])
    part = 0.3 + 0.69 * seed / 19
    document["physics"]["wheel"]["temperature_rise"] = f"{part * critical:.12g} K"
    return part, "W-NEAR-BUCKLING" in codes(solved(document))


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("seeds", [(19,), pytest.param(range(20), marks=pytest.mark.slow)], ids=["hottest", "all"])
def test_near_buckling_warning_on_heated_discs(seeds):
    rows = [near_buckling(seed) for seed in seeds]
    print(rows)
    assert not any(warned for part, warned in rows if part < 0.8) and all(warned for part, warned in rows if part > 0.95)


def test_every_warning_class_of_the_engine_functions_has_a_code():
    """The classes that the two functions' modules define or import, against the run's own words and the common table."""
    import galerkin.cyclic_symmetry3d as engine
    from galerkin import _cyclic3d, _pencil3d, _structural_eigen, prestressed_modes3d
    from simcase import mechanics_cyclic3d
    from simcase.engine_warnings import CODES
    found = {name for module in (engine, _cyclic3d, _pencil3d, _structural_eigen, prestressed_modes3d) for name, thing in vars(module).items()
             if isinstance(thing, type) and issubclass(thing, Warning) and thing.__module__.startswith("galerkin")}
    assert {"CoriolisWarning", "NearBucklingWarning", "OpenCutWarning", "LockingWarning", "FrequencyRoundingWarning"} <= found
    own = {"CoriolisWarning", "NearBucklingWarning", "LargeStaticDeformationWarning", "LockingWarning", "FrequencyRoundingWarning"}
    assert found - own - set(CODES) == {"NoLoadWarning"}, "mechanics.cyclic_elasticity3d refuses a document without a load"
    source = open(mechanics_cyclic3d.__file__, encoding="utf-8").read()
    assert all(f'"{name}": (' in source for name in own)


# ----------------------------------------------------------------------------- speeds, bounds and refusals

@pytest.mark.filterwarnings("ignore")
def test_a_refused_speed_keeps_the_others():
    document = D.wheel(6, supports={"bore": "fixed"}, angular_velocity={"unit": "rad/s", "values": [0, 100, 120000]}, size="25 mm")
    result = solved(document)
    found = [d for d in result.doc.diagnostics if d.code == "W-SPEED-REFUSED"]
    assert len(found) == 1 and found[0].path == "physics.wheel.angular_velocity" and "1 of the 3 speeds" in found[0].message and "120000 rad/s" in found[0].message
    rows = result.summary()["speeds"]
    assert [row["refused"] is None for row in rows] == [True, True, False] and rows[2]["harmonic_indices"] is None
    assert np.isnan(result.frequency[2]).all() and np.isfinite(result.frequency[:2]).all() and np.all(result.nodal_diameters[2] == -1)
    alone = D.wheel(6, supports={"bore": "fixed"}, angular_velocity="100 rad/s", size="25 mm")
    assert np.array_equal(solved(alone).frequency[0], result.frequency[1])
    document["physics"]["wheel"]["angular_velocity"] = "120000 rad/s"
    with pytest.raises(DocumentError) as caught:
        solved(document)
    assert caught.value.path == "physics.wheel.angular_velocity"


@pytest.mark.filterwarnings("ignore")
def test_the_summary_and_the_saved_arrays(tmp_path):
    tmp_path = tmp_path / "out"
    result = example_fan()
    result.save(tmp_path)
    summary = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))
    rest, _middle, fast = summary["speeds"]
    index = fast["harmonic_indices"][0]
    assert index["harmonic_index"] == 0 and index["multiplicity"] == 1 and index["possible_nodal_diameters"] == [0, 9]
    assert all(mode["nodal_diameters"] is None and mode["nodal_diameter_share"] < 0.6 for mode in index["modes"]), "nine separate blades"
    assert [row["multiplicity"] for row in fast["harmonic_indices"]] == [1, 2, 2, 2, 2]
    assert rest["harmonic_indices"][0]["modes"][0]["coriolis_shift"] is None and set(fast["harmonic_indices"][1]["modes"][0]["coriolis_shift"]) == {
        "phase_with_rotation", "phase_against_rotation"}
    assert summary["cut"]["start_degrees"] == pytest.approx(0, abs=1e-9)
    corners = result.mesh.nodes[np.unique(result.mesh.tagged_faces["cut_low"])]
    assert summary["cut"]["cells_along_radius"] == np.count_nonzero(corners[:, 2] == 0) - 1
    assert summary["cut"]["area"]["value"] == pytest.approx(0.030 * 0.014, rel=1e-9)
    sector = 0.5 * math.sin(math.radians(20)) * (0.05 ** 2 - 0.02 ** 2) * 2 * 0.014                 # two chords of 20 degrees
    blade = summary["mass"]["sector"]["value"] / D.DENSITY - sector
    assert 0.4 * 0.055 * 0.006 * 0.010 < blade < 0.055 * 0.006 * 0.010 and summary["mass"]["wheel"]["value"] == pytest.approx(9 * summary["mass"]["sector"]["value"])
    words = " ".join(summary["notes"])
    assert "turn with it" in words and "without the Coriolis force" in words and "not a number of nodal diameters" in words and "sorted on its own" in words
    with np.load(tmp_path / "fields.npz") as saved:
        assert np.array_equal(saved["frequency"], result.frequency) and np.array_equal(saved["coriolis_shift"], result.coriolis_shift, equal_nan=True)
        assert saved["mass_normalized_displacement"].shape == (5, 3, result.nodal_mesh.num_nodes, 3)
    assert result.wheel().mesh.num_nodes < 9 * result.nodal_mesh.num_nodes


REFUSED = {
    "sector_count": ({"sector_count": 1}, "must be >= 2"),
    "rotation_axis": ({"rotation_axis": [1, 0, 0]}, "stands on its x-y footprint"),
    "rotation_axis#zero": ({"rotation_axis": [0, 0, 0]}, "the direction is zero"),
    "supports.cut_low": ({"supports": {"cut_low": "fixed"}}, "the next sector joins there"),
    "traction.cut_high": ({"traction": {"cut_high": ["1 Pa", "0 Pa", "0 Pa"]}}, "the next sector joins there"),
    "supports.edge": ({"supports": {"edge": "fixed"}}, "expected one of ['bore', 'outer', 'rim', 'void', 'z0', 'z1']"),
    "harmonic_indices": ({"harmonic_indices": [0, 7]}, "from 0 to 6 for 12 sectors"),
    "harmonic_indices#twice": ({"harmonic_indices": [2, 2]}, "different indices"),
    "mode_count": ({"mode_count": 0}, "give 1 to"),
    "angular_velocity": ({"angular_velocity": "-5 rad/s"}, "reverse rotation_axis"),
    "angular_velocity#twice": ({"angular_velocity": {"unit": "rpm", "values": [5, 5]}}, "each speed once"),
    "mode_shape_speed": ({"angular_velocity": {"unit": "rpm", "values": [5, 6]}, "mode_shape_speed": "7 rpm"}, "is not one of the angular_velocity values"),
    "prestress_supports": ({"prestress_supports": {"rim": "fixed"}}, "there is no static load"),
    "gravitational_acceleration": ({"gravitational_acceleration": ["0 m/s^2", "-9.8 m/s^2", "0 m/s^2"]}, "needs the whole wheel"),
    "cut_faces": ({"cut_faces": ["a", "b"]}, "found from the geometry"),
    "stress_free_temperature": ({"stress_free_temperature": "20 degC"}, "one uniform temperature_rise"),
}


@pytest.mark.parametrize("key", REFUSED)
def test_k11_a_key_at_fault_is_named(key):
    change, words = REFUSED[key]
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(D.wheel(12, **change))
    assert caught.value.path == f"physics.wheel.{key.split('#')[0]}" and words in str(caught.value), str(caught.value)


def test_k11_what_only_the_solve_finds():
    for change, key, words in (({"supports": {}, "angular_velocity": "100 rad/s"}, "supports", "free to move across its axis"),
                               ({"supports": {"bore": "roller"}, "temperature_rise": "5 K"}, "supports.bore", "one plane face"),
                               ({"mode_count": 90, "sector_count": 2, "harmonic_indices": [0]}, "mode_count", "must not exceed")):
        with pytest.raises(DocumentError) as caught, warnings.catch_warnings():
            warnings.simplefilter("ignore")
            solved(D.wheel(change.pop("sector_count", 3), size="100 mm", inner=30.0, blade=False, layers=((5.0, True, True),), chords=2, **change))
        assert caught.value.path == f"physics.wheel.{key}" and words in str(caught.value), str(caught.value)


def test_k11_materials_mesh_and_study():
    for change, path, words in (
            (lambda d: d["materials"]["steel"].pop("linear_expansion_coefficient"), "materials.steel.linear_expansion_coefficient", ""),
            (lambda d: d["mesh"].pop("element_size"), "mesh.element_size", "required by"),
            (lambda d: d["mesh"].update(element_size="0.8 mm"), "mesh.element_size", ""),
            (lambda d: d.update(results={"plots": True}), "results.plots", "headless")):
        document = D.wheel(12, temperature_rise="5 K")
        change(document)
        with pytest.raises(DocumentError) as caught:
            solved(document)
        assert caught.value.path == path and words in str(caught.value), str(caught.value)


def test_the_work_is_bounded_before_any_solve():
    from simcase import mechanics_cyclic3d as kind
    p = Document.from_dict(D.wheel(60, angular_velocity={"unit": "rpm", "values": list(range(1, 101))})).si["physics"]["wheel"]
    with pytest.raises(DocumentError) as caught:
        kind._check_size(p, 14_000)
    fits = int(str(caught.value).split("A mesh of ")[1].split(" nodes")[0].replace(",", ""))
    kind._check_size(p, fits)
    with pytest.raises(DocumentError):
        kind._check_size(p, fits + 2)
    with pytest.raises(DocumentError, match="the limit is 15,000"):
        kind._check_size(Document.from_dict(D.wheel(12)).si["physics"]["wheel"], 15_001)


@pytest.mark.filterwarnings("ignore")
def test_k14_a_thin_clamped_disc():
    """Kirchhoff's plate: lowest frequency and buckling temperature at an ordinary element size (measured: 1.7 % and 0.4 %)."""
    radius, thick, rise = 0.1, 0.005, 20.0
    chords = math.sqrt((math.pi / 36) / math.sin(math.pi / 36))                          # polygon of the circle's area, 72 chords
    document = D.wheel(12, inner=0.0, outer=100 * chords, blade=False, layers=((5.0, True, True),), chords=6, size="10 mm", order=2, supports={"rim": "fixed"},
                       mode_count=1, harmonic_indices=[0])
    f = solved(document).frequency[0, 0, 0]
    document["physics"]["wheel"]["temperature_rise"] = f"{rise} K"
    warm = solved(document).frequency[0, 0, 0]
    stiffness = D.YOUNG * thick ** 3 / 12 / (1 - D.POISSON ** 2)
    exact = 10.2158 / radius ** 2 * math.sqrt(stiffness / D.DENSITY / thick) / (2 * math.pi)
    critical = 14.682 * stiffness / radius ** 2 * (1 - D.POISSON) / (D.YOUNG * D.EXPANSION * thick)
    print("K14", f / exact - 1, rise / (1 - (warm / f) ** 2) / critical - 1)
    assert abs(f / exact - 1) < 0.05 and abs(rise / (1 - (warm / f) ** 2) / critical - 1) < 0.1
