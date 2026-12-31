# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.laminate_crack_band: the energy of one cell and of a strip, the reused solver, the path and its refusals.

Bounds were registered before the first run; docs/packages/galerkin/laminate_crack_band.md has the results and the
studies that are too long for a test.
"""
import warnings

import numpy as np
import pytest

from galerkin import laminate_crack_band as cb
from galerkin.laminate_failure import PlyStrength, laminate_ply_stresses, solve_progressive_shell
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import ShellMesh, parametric_shell_mesh, rectangle_mesh
from galerkin.shell import DamagedFacets, planar_shell_mesh, solve_laminated_shell

# IM7/8552: P. P. Camanho, P. Maimi, C. G. Davila, NASA 20070035071, tables 1 to 5; the energy of matrix compression is
# not listed there (0.7879 / cos 53 deg, the first term of eq. 43 of NASA 20060008658)
CARBON = dict(youngs_modulus=(171.42e9, 9.08e9), poisson_ratio=0.32, shear_modulus=(5.29e9, 5.29e9, 3e9),
              linear_expansion_coefficient=(-5.5e-6, 25.8e-6))
STRENGTH = PlyStrength(longitudinal_tensile_strength=2326.2e6, longitudinal_compressive_strength=1200.1e6,
                       transverse_tensile_strength=62.3e6, transverse_compressive_strength=199.8e6,
                       in_plane_shear_strength=92.3e6)
ENERGY = cb.PlyFractureEnergy(fiber_tension_fracture_energy=81.5e3, fiber_compression_fracture_energy=106.3e3,
                              matrix_tension_fracture_energy=277.4, matrix_compression_fracture_energy=1309.2,
                              shear_fracture_energy=787.9)
AXIS = (1.0, 0.0, 0.0)
T = 0.131e-3
#: mode: (ply strain component, sign, strength, modulus, energy)
MODES = {"fiber_tension": (0, 1, 2326.2e6, 171.42e9, 81.5e3), "fiber_compression": (0, -1, 1200.1e6, 171.42e9, 106.3e3),
         "matrix_tension": (1, 1, 62.3e6, 9.08e9, 277.4), "matrix_compression": (1, -1, 199.8e6, 9.08e9, 1309.2),
         "shear": (2, 1, 92.3e6, 5.29e9, 787.9)}


def ply(angle=0.0, thickness=T, **change):
    return OrthotropicPly(thickness=thickness, rotation=np.deg2rad(angle), **{**CARBON, **change})


def flat(nx, ny, width, height):
    """A flat sheet on the grid of parametric_shell_mesh, with a tag "all" of every edge."""
    m = parametric_shell_mesh(lambda p: np.column_stack([p, 0.0 * p[:, 0]]), u_range=(0.0, width),
                              v_range=(0.0, height), nx=nx, ny=ny)
    t = m.triangles
    every = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    return ShellMesh(m.nodes, t, {**m.boundary_edges, "all": every})


def solve(mesh, layers, **kw):
    given = dict(strengths=STRENGTH, fracture_energies=ENERGY, tooth_count=5, material_axis=AXIS)
    return cb.solve_crack_band_shell(mesh, layers=layers, **{**given, **kw})


def balance(r):
    """External work minus strain energy and what the shell released before each step, over the work."""
    before = np.concatenate([[0.0], r.released_energy[:-1]])
    return np.abs(r.external_work - r.strain_energy - before).max() / r.external_work.max()


# --- the teeth ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("count", [2, 5, 20])
def test_teeth_dissipate_the_energy(count):
    ratio = np.array([1.0, 1.01, 2.0, 30.0, 1000.0])
    last = cb.tooth_strains(ratio, count)
    e = 1 + np.arange(count)[:, None] / count * (last - 1)
    x = 1 - np.arange(count)[:, None] / count
    d = np.concatenate([x / e, np.full((1, 5), 1e-6)])
    assert np.abs(((d[:-1] - d[1:]) * e ** 2).sum(0) / ratio - 1).max() <= 1e-5
    assert np.all(np.diff(d, axis=0) < 0)


@pytest.mark.parametrize("name", MODES)
@pytest.mark.parametrize("size", [0.4e-3, 0.2e-3])
@pytest.mark.parametrize("turn", [0.0, 45.0])
def test_e1_one_cell_dissipates_the_fracture_energy(name, size, turn):
    """Uniform stress in one mode: the energy is G V / l with l across the crack, for two orientations of the crack to
    the mesh; the peak is the strength; the damage is of that mode only."""
    component, sign, strength, modulus, energy = MODES[name]
    mesh = flat(1, 1, size, size)
    c, s = np.cos(np.deg2rad(turn)), np.sin(np.deg2rad(turn))
    to_ply = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
    strain = np.zeros((3, 3))
    if component == 2:
        strain[0, 1] = strain[1, 0] = 0.5 * strength / modulus
    else:
        strain[component, component] = sign * strength / modulus
    strain = to_ply.T @ strain @ to_ply
    sides = {side: (lambda p: p @ strain, np.zeros_like) for side in ("left", "right", "bottom", "top")}
    extent = np.ptp(mesh.nodes[mesh.triangles] @ to_ply[0 if component == 0 else 1], axis=1)
    volume = size * size * T
    for count in (2, 5):
        r = solve(mesh, [ply(turn, poisson_ratio=0.0)], tooth_count=count, prescribed=sides, end_load_ratio=0.0,
                  held={"all": ("uz", "rx", "ry")})
        assert abs(r.dissipated_energy[-1] / (energy * 0.5 * volume / extent).sum() - 1) <= 1e-5
        assert set(r.event_mode) == {name} and len(r.event_mode) == 2 * count and r.end in ("collapse", "no_failure")
        assert abs(r.first_ply_load_factor - 1) <= 1e-9 and abs(r.load_carried.max() - 1) <= 1e-9
        assert balance(r) <= 1e-6


@pytest.mark.parametrize("transverse, given", [(-199.8e6, 1309.2), (62.3e6, 277.4)])
def test_maximum_stress_dissipates_the_mix_when_both_stresses_reach_their_strength(transverse, given):
    """The two stored energies add: a cell under 2 E G / X^2 for each mode can be too large for both together. It is
    refused, or its strengths are lowered until the crack costs the mix of the two energies and no more."""
    stored = np.array([transverse ** 2 / 2 / 9.08e9, 92.3e6 ** 2 / 2 / 5.29e9])
    mix = stored @ [given, 787.9] / stored.sum()
    strain = np.array([[0.0, 0.5 * 92.3e6 / 5.29e9, 0.0], [0.5 * 92.3e6 / 5.29e9, transverse / 9.08e9, 0.0], [0.0] * 3])
    kw = dict(criterion="maximum_stress", end_load_ratio=0.0, held={"all": ("uz", "rx", "ry")}, prescribed={
        side: (lambda p: p @ strain, np.zeros_like) for side in ("left", "right", "bottom", "top")})
    layers = [ply(0.0, poisson_ratio=0.0)]
    for size, lowered in ((0.3e-3, 0), (0.58e-3, 2), (0.9e-3, 2)):    # 0.596 mm is the smallest limit of one mode
        mesh = flat(1, 1, size, size)
        if lowered:
            with pytest.raises(ValueError, match="together with the .* stress allows 0.000389 m"):
                solve(mesh, layers, **kw)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = solve(mesh, layers, oversized_facets="lower_strength", **kw)
        assert r.lowered_facets == lowered and (r.size_ratio.max() > 1) == bool(lowered)
        assert abs(r.dissipated_energy[-1] / (mix * size * T) - 1) <= 1e-5


def test_a_result_with_damage_warns_that_the_method_is_experimental():
    kw = dict(prescribed={"top": (lambda p: np.tile([0.0, 1e-5, 0.0], (len(p), 1)), np.zeros_like)},
              held={"bottom": "clamped"}, step_limit=1)
    with pytest.warns(cb.CrackBandExperimentalWarning, match="16 to 29 % too high.*Do not use the ultimate load"):
        solve(flat(8, 8, 4e-3, 4e-3), [ply()], **kw)


@pytest.mark.parametrize("count", [2, 27, 28])
def test_a_path_with_too_few_teeth_warns(count):
    kw = dict(prescribed={"top": (lambda p: np.tile([0.0, 1e-5, 0.0], (len(p), 1)), np.zeros_like)},
              held={"bottom": "clamped"}, step_limit=1, tooth_count=count)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve(flat(8, 8, 4e-3, 4e-3), [ply()], **kw)
    assert any("fewer than 28 teeth" in str(w.message) for w in caught) == (count < 28)


def test_m1_a_strip_dissipates_g_per_crack_area(monkeypatch):
    """12 mm wide, a middle row of 2 % less strength, pulled across the fibres until it is broken."""
    mesh, sized = flat(24, 9, 12e-3, 4.5e-3), cb._sized
    row = np.abs(mesh.nodes[mesh.triangles][..., 1].mean(axis=1) - 2.25e-3) < 0.25e-3

    def weaker(*args):
        strength, *rest = sized(*args)
        strength[row] *= 0.98
        return strength, *rest

    monkeypatch.setattr(cb, "_sized", weaker)
    r = solve(mesh, [ply(0.0, poisson_ratio=0.0)], tooth_count=10, end_load_ratio=0.0,
              held={"all": ("uz", "rx", "ry"), "bottom": ("ux", "uy")},
              prescribed={"top": (lambda p: np.tile([0.0, 1e-5, 0.0], (len(p), 1)), np.zeros_like)})
    assert set(r.event_facet) == set(np.flatnonzero(row))
    assert abs(r.dissipated_energy[-1] / (277.4 * 12e-3 * T) - 1) <= 0.02 and balance(r) <= 1e-6
    assert np.all(r.released_energy >= r.dissipated_energy)
    assert r.end == "collapse" and r.matrix_damage[row].min() > 0.999 and not r.matrix_damage[~row].any()


# --- the solver ---------------------------------------------------------------------------------------------

def curved(nx=6, ny=6):
    radius = 0.3
    return parametric_shell_mesh(lambda q: np.column_stack([q[:, 0], radius * np.sin(q[:, 1] / radius),
                                                            radius * np.cos(q[:, 1] / radius)]),
                                 u_range=(0.0, 0.2), v_range=(-0.1, 0.1), nx=nx, ny=ny)


def test_updates_equal_a_fresh_factorization():
    """Random changes of single plies on a heated, curved, unsymmetric laminate: response and released energy."""
    mesh, layers = curved(), [ply(a, 1e-3) for a in (20.0, 70.0, -25.0)]
    load = dict(gauge_pressure=1e4, held={"left": "clamped", "bottom": ("ux", "uy", "uz")},
                temperature_change=lambda p: -100.0 + 250.0 * p[:, 0], temperature_gradient=2e3)
    shell = DamagedFacets(mesh, material_axis=(1.0, 0.2, 0.0), shear_correction_factor=5.0 / 6.0, traction=None,
                          force=None, prescribed=None, held_vertices=None, caller="test", **load)
    plies, count = cb._Plies(layers, 5.0 / 6.0), (len(mesh.triangles), 3)
    fiber, matrix, rng = np.ones(count), np.ones(count), np.random.default_rng(1)
    shell.start(*plies.section(fiber, matrix))
    linear = solve_laminated_shell(mesh, layers=layers, material_axis=(1.0, 0.2, 0.0), shear_correction_factor=5.0 / 6.0,
                                   **load).displacement
    assert np.abs(shell.x.sum(axis=1).reshape(-1, 6)[:, :3] - linear).max() <= 1e-10 * np.abs(linear).max()

    def free_energy(level):
        x = shell.x @ [level, 1.0]
        return 0.5 * x @ shell.times(x) - x @ (shell.heat() + level * shell.load) + 0.5 * shell.ce.sum()

    for _ in range(8):
        at = np.sort(rng.choice(count[0], 3, replace=False))
        fiber[at, rng.integers(3)] *= rng.uniform(0.01, 0.9)
        matrix[at, rng.integers(3)] *= rng.uniform(0.001, 0.9)
        before = free_energy(1.7)
        released, dissipated = shell.update(at, *plies.section(fiber[at], matrix[at]))
        fall = before - free_energy(1.7)
        assert abs(released(1.7) - fall) <= 1e-6 * fall and 0 <= dissipated(1.7) <= released(1.7)
        updated = shell.x.copy()
        shell._factor()
        a, b = (v.reshape(-1, 6, 2)[:, :3] for v in (updated, shell.x))
        assert np.abs(a - b).max() <= 1e-7 * np.abs(b).max()


GLASS = dict(youngs_modulus=(38.6e9, 8.27e9), poisson_ratio=0.26, shear_modulus=(4.14e9, 4.14e9, 3e9),
             linear_expansion_coefficient=(8.6e-6, 22.1e-6))
GLASS_STRENGTH = PlyStrength(longitudinal_tensile_strength=1062e6, longitudinal_compressive_strength=610e6,
                             transverse_tensile_strength=31e6, transverse_compressive_strength=118e6,
                             in_plane_shear_strength=72e6)


@pytest.mark.parametrize("criterion", ["hashin_rotem", "maximum_stress"])
@pytest.mark.parametrize("angles, heating", [((0,), 110.0), ((0,), 150.0), ((0,), 200.0), ((0, 90, 90, 0), 110.0),
                                             ((0, 90, 90, 0), 200.0), ((0, 90, 90, 0), -40.0)])
def test_a_heated_ply_breaks_at_its_strength_and_not_where_its_stress_changes_sign(angles, heating, criterion):
    """A sheet held at its sides is heated, then pulled along y. Laminate theory: with strain (0, r e) every ply's stress is
    f + r s, and the first damage is the smallest r at which a component reaches the strength of its own sign."""
    width, height, move = 4e-3, 4e-3, 1e-5
    c, d = (np.array(GLASS[k]) for k in ("youngs_modulus", "linear_expansion_coefficient"))
    n12 = GLASS["poisson_ratio"]
    q = np.array([[c[0], n12 * c[1]], [n12 * c[1], c[1]]]) / (1 - n12 ** 2 * c[1] / c[0])
    limits = np.array([[1062e6, 610e6], [31e6, 118e6]])
    factors, force = [], [0.0, 0.0]
    for angle in angles:
        order = [0, 1] if angle == 0 else [1, 0]                         # the ply's axes 1 and 2 along x and y, or y and x
        fixed, scaled = -q @ d * heating, q @ np.array([0.0, move / height])[order]
        factors += [((limits[i, 0] if scaled[i] > 0 else -limits[i, 1]) - fixed[i]) / scaled[i] for i in (0, 1)]
        for j, v in enumerate((fixed, scaled)):
            force[j] += v[order][1] * width * T
    exact = min(factors)
    assert exact > 0
    sides = {side: ("ux", "uz", "rx", "ry", "rz") for side in ("left", "right")}
    r = solve(flat(4, 4, width, height), [ply(a, **GLASS) for a in angles], strengths=GLASS_STRENGTH, criterion=criterion,
              temperature_change=heating, step_limit=2, held={"all": ("uz", "rx", "ry"), "bottom": "clamped", **sides},
              oversized_facets="lower_strength",
              fracture_energies=cb.PlyFractureEnergy(**{f"{k}_fracture_energy": 1e5 for k in (
                  "fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear")}),
              prescribed={"top": (lambda p: np.tile([0.0, move, 0.0], (len(p), 1)), np.zeros_like)})
    assert abs(r.first_ply_load_factor / exact - 1) <= 1e-9
    assert abs(r.load_carried[0] * r.intact_load / move / (force[0] + exact * force[1]) - 1) <= 1e-9


@pytest.mark.parametrize("fixed, scaled, exact, mode", [
    ((1500e6, 0, 0), (-1000e6, 0, 0), 2.7, 1), ((-1300e6, 0, 0), (1000e6, 0, 0), 0.0, 1),
    ((-1300e6, 0, 0), (-1000e6, 0, 0), 0.0, 1), ((1500e6, 0, 0), (1000e6, 0, 0), 0.8, 0)])
def test_the_reserve_of_a_residual_stress_above_the_opposite_strength(fixed, scaled, exact, mode):
    points = lambda v: np.tile(np.array(v, dtype=float), (1, 3, 1))                                     # noqa: E731
    (factor, found), _ = cb._reserve(points(fixed), points(scaled), np.array([[2300e6, 1200e6]]),
                                     np.array([[60e6, 200e6, 90e6]]), "hashin_rotem")
    assert abs(factor[0] - exact) <= 1e-12 * max(exact, 1) and found[0] == mode


def test_the_reserve_against_a_scan_of_the_load_factor():
    """Random stresses at three points: the smallest factor of a fine scan at which the criterion holds with the strength of
    the mean's sign."""
    rng, count = np.random.default_rng(4), 400
    fixed, scaled = (rng.normal(size=(count, 3, 3)) * [1.0, 0.6, 0.3] * 1.5 for _ in range(2))
    fixed, scaled = (0.2 * v + v.mean(axis=1, keepdims=True) for v in (fixed, scaled))
    fiber, matrix = np.tile([1.4, 0.5], (count, 1)), np.tile([0.3, 1.1, 0.5], (count, 1))
    (rf, _), (rm, _) = cb._reserve(fixed, scaled, fiber, matrix, "hashin_rotem")
    grid = np.linspace(0.0, 12.0, 24001)
    at = fixed[:, None] + grid[:, None, None] * scaled[:, None]
    mean, square = at.mean(axis=2), (at ** 2).mean(axis=2)
    side = lambda i, plus, minus: np.where(mean[..., i] >= 0, plus, minus) ** -2                        # noqa: E731
    for found, value in ((rf, square[..., 0] * side(0, 1.4, 0.5)),
                         (rm, square[..., 1] * side(1, 0.3, 1.1) + square[..., 2] / 0.25)):
        hit = value >= 1.0
        first = np.where(hit.any(axis=1), grid[hit.argmax(axis=1)], np.inf)
        seen = np.isfinite(first)
        assert seen.sum() > 100 and np.abs(np.where(seen, np.minimum(found, 1e9) - first, 0.0)).max() <= 1.01 * grid[1]
        assert np.all(found[~seen] >= 12.0 - grid[1])


def test_first_damage_is_the_first_ply_failure():
    """Uniform stress, so that the mean over a triangle is the stress: the factor of solve_progressive_shell."""
    mesh, layers = planar_shell_mesh(rectangle_mesh(2e-3, 2e-3, 6, 6)), [ply(a) for a in (0, 90, 90, 0)]
    strain = np.array([[4e-3, 1e-3, 0.0], [1e-3, -1e-3, 0.0], [0.0, 0.0, 0.0]])
    kw = dict(temperature_change=-100.0, prescribed={side: (lambda p: p @ strain, np.zeros_like)
                                                     for side in ("left", "right", "bottom", "top")})
    r = solve(mesh, layers, criterion="maximum_stress", step_limit=1, **kw)
    old = solve_progressive_shell(mesh, layers=layers, strengths=STRENGTH, criterion="maximum_stress", material_axis=AXIS,
                                  matrix_stiffness_retention=0.3, fiber_stiffness_retention=1e-3, step_limit=1, **kw)
    assert abs(r.first_ply_load_factor / old.first_ply_load_factor - 1) <= 1e-9
    assert r.end == "step_limit" and r.ultimate_load_factor is None


@pytest.mark.parametrize("fixed, scaled, criterion, factors, modes", [
    ([0, 0, 0], [0, 31.15e6, 0], "hashin_rotem", (np.inf, 2.0), (None, "matrix_tension")),
    ([0, 0, 0], [0, -99.9e6, 0], "hashin_rotem", (np.inf, 2.0), (None, "matrix_compression")),
    ([0, 0, 0], [-600.05e6, 0, 46.15e6], "hashin_rotem", (2.0, 2.0), ("fiber_compression", "shear")),
    ([0, 0, 0], [0, 62.3e6, 92.3e6], "hashin_rotem", (np.inf, 0.5 ** 0.5), (None, None)),
    ([0, 0, 0], [0, 62.3e6, 46.15e6], "maximum_stress", (np.inf, 1.0), (None, "matrix_tension")),
    ([0, 31.15e6, 0], [0, 31.15e6, 0], "hashin_rotem", (np.inf, 1.0), (None, "matrix_tension")),
    ([0, 70e6, 0], [0, 1e6, 0], "hashin_rotem", (np.inf, 0.0), (None, "matrix_tension"))])
def test_reserve_factors(fixed, scaled, criterion, factors, modes):
    f, s = (np.tile(np.asarray(v, dtype=float), (1, 3, 1)) for v in (fixed, scaled))
    found = cb._reserve(f, s, np.array([[2326.2e6, 1200.1e6]]), np.array([[62.3e6, 199.8e6, 92.3e6]]), criterion)
    for (r, number), want, mode in zip(found, factors, modes):
        assert r[0] == want or abs(r[0] / want - 1) <= 1e-12
        assert mode is None or cb.MODES[number[0]] == mode


def test_a_triangle_strained_at_its_corners_fails():
    """No stress on average, but a mean square at the limit: the criterion sees it."""
    s = np.zeros((1, 3, 3))
    s[0, :, 1] = np.array([1.0, -1.0, 0.0]) * 62.3e6 * 1.5 ** 0.5
    (_, _), (r, _) = cb._reserve(0 * s, s, np.array([[1e9, 1e9]]), np.array([[62.3e6, 199.8e6, 92.3e6]]), "hashin_rotem")
    assert abs(r[0] - 1) <= 1e-12


# --- a plate, units, refusals -------------------------------------------------------------------------------

def plate(unit=1.0, mega=1.0, **kw):
    """A clamped, cooled [0/90]s plate under pressure, lengths in m/unit and stresses in Pa/mega."""
    stress = dict.fromkeys(("youngs_modulus", "shear_modulus"))
    layers = [OrthotropicPly(thickness=0.2e-3 / unit, rotation=np.deg2rad(a), **{
        **CARBON, **{k: tuple(v / mega for v in CARBON[k]) for k in stress}}) for a in (0, 90, 90, 0)]
    strength = PlyStrength(**{k: getattr(STRENGTH, k) / mega for k in cb._STRENGTHS})
    energy = cb.PlyFractureEnergy(**{k: v / mega / unit for k, v in vars(ENERGY).items()})
    mesh = flat(8, 8, 4e-3 / unit, 4e-3 / unit)
    return solve(mesh, layers, strengths=strength, fracture_energies=energy, gauge_pressure=1e6 / mega,
                 temperature_change=-100.0, held=dict.fromkeys(("left", "right", "bottom", "top"), "clamped"),
                 **{"step_limit": 60, **kw})


def test_e3_u1_a_plate_balances_and_takes_any_units():
    r, small = plate(), plate(unit=1e-3, mega=1e6)
    assert balance(r) <= 1e-6 and np.all(np.diff(r.dissipated_energy) >= 0)
    assert np.all(r.released_energy >= r.dissipated_energy * (1 - 1e-9))
    assert np.abs(small.load_factor / r.load_factor - 1).max() <= 1e-9
    assert np.abs(small.dissipated_energy / r.dissipated_energy * 1e-3 - 1).max() <= 1e-9          # N mm to J
    assert np.array_equal(small.event_facet, r.event_facet) and np.array_equal(small.event_mode, r.event_mode)
    assert np.abs(small.size_ratio / r.size_ratio - 1).max() <= 1e-9


def test_a_broken_strip_stops_with_its_reason():
    """One cell pulled apart: the path ends at its last tooth and says why."""
    mesh = flat(1, 1, 2e-4, 2e-4)
    pull = {"top": (lambda p: np.tile([0.0, 1e-6, 0.0], (len(p), 1)), np.zeros_like)}
    kw = dict(prescribed=pull, held={"bottom": "clamped", "all": ("uz", "rx", "ry")}, end_load_ratio=0.0)
    r = solve(mesh, [ply(0.0, poisson_ratio=0.0)], **kw)
    assert r.end == "collapse" and r.end_reason.startswith("the stiffness fell to ") and balance(r) <= 1e-6
    assert "step_limit = 2 was reached" in solve(mesh, [ply(0.0, poisson_ratio=0.0)], step_limit=2, **kw).end_reason


def test_a_step_that_breaks_the_energy_balance_is_dropped(monkeypatch):
    whole, update, calls = plate(), DamagedFacets.update, []

    def wrong(self, *args):
        released, dissipated = update(self, *args)
        calls.append(1)
        return (released if len(calls) < 5 else lambda level: 1.01 * released(level)), dissipated

    monkeypatch.setattr(DamagedFacets, "update", wrong)
    r = plate()
    assert r.end == "energy_balance" and r.ultimate_load_factor is None and balance(r) <= 1e-6
    assert "that step was dropped" in r.end_reason and 5 <= len(r.load_factor) < len(whole.load_factor)
    assert np.array_equal(r.load_factor, whole.load_factor[:len(r.load_factor)])


def test_a_large_facet_is_refused_or_lowered():
    kw = dict(tooth_count=28, prescribed={"top": (lambda p: np.tile([0.0, 1e-5, 0.0], (len(p), 1)), np.zeros_like)},
              held={"bottom": "clamped"}, step_limit=1)
    mesh = flat(2, 2, 4e-3, 4e-3)                                     # 2 mm; 2 E G / X^2 = 1.298 mm in matrix tension
    with pytest.raises(ValueError, match=r"8 of 8 triangles are too large .* matrix_compression: .* allows 0.000596 m"):
        solve(mesh, [ply()], **kw)
    with pytest.warns(UserWarning, match="strengths were lowered"):
        r = solve(mesh, [ply()], oversized_facets="lower_strength", **kw)
    assert r.lowered_facets == 8
    want = 2e-3 * 62.3e6 ** 2 / (2 * 9.08e9 * 277.4)
    assert abs(r.size_ratio[0, 2] / want - 1) <= 1e-12
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warnings.simplefilter("ignore", cb.CrackBandExperimentalWarning)
        fine = solve(flat(8, 8, 4e-3, 4e-3), [ply()], **kw)
    assert fine.lowered_facets == 0 and fine.size_ratio.max() < 1


@pytest.mark.parametrize("angles, poisson, cooling", [((0,), 0.0, 0.0), ((0,), 0.0, -100.0), ((30, -30), 0.32, 0.0),
                                                      ((30, -30), 0.32, -100.0)])
def test_the_force_of_a_uniformly_strained_sheet(angles, poisson, cooling):
    """Force along the pull = load_carried * intact_load / displacement, against sum t Q (strain - alpha dT) worked out
    here with rotated tensors; the cooling loads the grips at load factor 0. Width held, so the strain is uniform."""
    width, height, pull = 3e-3, 2e-3, 1e-5
    layers = [ply(a, poisson_ratio=poisson) for a in angles]
    r = solve(flat(10, 8, width, height), layers, temperature_change=cooling, step_limit=1,
              held={"all": ("uz", "rx", "ry"), "left": ("ux",), "right": ("ux",), "bottom": ("ux", "uy")},
              prescribed={"top": (lambda p: np.tile([0.0, pull, 0.0], (len(p), 1)), np.zeros_like)})
    e1, e2, g12, (a1, a2) = 171.42e9, 9.08e9, 5.29e9, CARBON["linear_expansion_coefficient"]
    c = np.array([[e1, poisson * e2], [poisson * e2, e2]]) / (1 - poisson ** 2 * e2 / e1)
    force = 0.0
    for angle in np.deg2rad(angles):
        turn = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
        strain = turn @ np.diag([0.0, r.load_factor[0] * pull / height]) @ turn.T - cooling * np.diag([a1, a2])
        normal = c @ np.diag(strain)
        shear = 2 * g12 * strain[0, 1]
        stress = turn.T @ np.array([[normal[0], shear], [shear, normal[1]]]) @ turn
        force += T * width * stress[1, 1]
    assert abs(r.load_carried[0] * r.intact_load / pull / force - 1) <= 1e-9


def test_a_shell_under_loads_has_no_intact_load():
    assert plate(step_limit=1).intact_load is None


@pytest.mark.parametrize("criterion", ["hashin_rotem", "maximum_stress"])
def test_the_largest_extent_is_where_the_solver_starts_to_refuse(criterion):
    given = dict(layers=[ply(0.0)], criterion=criterion)
    extent = cb.largest_facet_extent(strengths=STRENGTH, fracture_energies=ENERGY, **given)
    assert extent.shape == (1, 5)
    single = [2 * m * g / x ** 2 for _, _, x, m, g in MODES.values()]
    if criterion == "hashin_rotem":
        assert np.abs(extent[0] / single - 1).max() <= 1e-12
    kw = dict(criterion=criterion, held={"bottom": "clamped"}, step_limit=1,
              prescribed={"top": (lambda p: np.tile([0.0, 1e-6, 0.0], (len(p), 1)), np.zeros_like)})
    size = extent.min()                                                 # a cell's extent is its side at angle 0
    r = solve(flat(1, 1, size, size), given["layers"], **kw)
    assert abs(r.size_ratio.max() - 1) <= 1e-12
    solve(flat(1, 1, size * (1 - 1e-11), size * (1 - 1e-11)), given["layers"], **kw)
    with pytest.raises(ValueError, match="too large to soften"):
        solve(flat(1, 1, size * (1 + 1e-11), size * (1 + 1e-11)), given["layers"], **kw)


@pytest.mark.parametrize("change, error, match", [
    (dict(tooth_count=1), ValueError, "tooth_count must be an integer of at least 2"),
    (dict(tooth_count=2.5), ValueError, "tooth_count"),
    (dict(criterion="tsai_wu"), ValueError, "needs a failure mode"),
    (dict(criterion="hashin"), ValueError, "needs a failure mode"),
    (dict(fracture_energies=None), ValueError, "fracture_energies must be one PlyFractureEnergy"),
    (dict(fracture_energies=[ENERGY, ENERGY]), ValueError, r"one per ply \(1\)"),
    (dict(oversized_facets="ignore"), ValueError, "oversized_facets"),
    (dict(load_factor_window=1.0), ValueError, "load_factor_window must lie in"),
    (dict(end_load_ratio=-0.1), ValueError, "end_load_ratio must lie in"),
    (dict(gauge_pressure=None), ValueError, "needs a load or a nonzero prescribed value"),
    (dict(gauge_pressure="1 MPa"), TypeError, "gauge_pressure"),
    (dict(prescribed={"right": (np.ones_like, np.zeros_like)}), ValueError, "not both"),
    (dict(layers=[]), ValueError, "layers must be a non-empty sequence")])
def test_refusals(change, error, match):
    kw = {**dict(layers=[ply()], gauge_pressure=1e3, held={"left": "clamped"}), **change}
    with pytest.raises(error, match=match):
        solve(flat(4, 4, 1e-3, 1e-3), **kw)


@pytest.mark.parametrize("value", [0.0, -1.0, np.nan, None])
def test_fracture_energies_are_positive_numbers(value):
    with pytest.raises((ValueError, TypeError), match="shear_fracture_energy"):
        cb.PlyFractureEnergy(**{**vars(ENERGY), "shear_fracture_energy": value})


def test_damage_keeps_the_ply_symmetric():
    """Fibre damage takes E1 and nu12, matrix damage E2 and G12; -nu12 / E1 of the compliance stays."""
    s = np.linalg.inv(cb._Plies([ply()], 5.0 / 6.0).stiffness(np.array([[0.3]]), np.array([[0.2]]))[0, 0])
    e1, e2, g12 = 171.42e9, 9.08e9, 5.29e9
    want = np.array([[1 / (0.3 * e1), -0.32 / e1, 0.0], [-0.32 / e1, 1 / (0.2 * e2), 0.0], [0.0, 0.0, 1 / (0.2 * g12)]])
    assert np.abs(s - want).max() <= 1e-12 * want.max()


def test_a_damaged_facet_loses_its_drilling_stiffness():
    """An in-plane rotation without the nodes' own rotation strains no ply; only the drilling term resists it."""
    mesh, plies = flat(2, 2, 1e-3, 1e-3), cb._Plies([ply()], 5.0 / 6.0)
    shell = DamagedFacets(mesh, material_axis=AXIS, shear_correction_factor=5.0 / 6.0, gauge_pressure=1.0, traction=None,
                          force=None, temperature_change=None, temperature_gradient=None, held={"left": "clamped"},
                          prescribed=None, held_vertices=None, caller="test")
    shell.start(*plies.section(np.ones((8, 1)), np.ones((8, 1))))
    x = np.zeros((shell.geo.n_p2, 6))
    p = shell.geo.p2_points()
    x[:, 0], x[:, 1] = -p[:, 1], p[:, 0]
    x = x.ravel()[shell.gd[3]]
    before = x @ shell.ke[3] @ x
    released, dissipated = shell.update(np.array([3]), *plies.section(np.ones((1, 1)), np.full((1, 1), 0.5)))
    assert before > 0 and abs(x @ shell.ke[3] @ x / before - 1e-6) <= 1e-9


def test_sections_equal_the_shared_arithmetic():
    from galerkin import _laminate_common
    layers = [ply(a, t) for a, t in ((10.0, 1e-3), (-35.0, 2e-3), (80.0, 0.5e-3))]
    a, b, d, shear, thermal, _ = cb._Plies(layers, 5.0 / 6.0).section(np.ones((1, 3)), np.ones((1, 3)))
    want = _laminate_common.section(layers, 5.0 / 6.0)
    for got, ref in zip((a, b, d, shear, *thermal), (*want[:4], *want[5])):
        assert np.abs(got[0] - ref).max() <= 1e-12 * np.abs(ref).max()
    assert laminate_ply_stresses(layers, temperature_change=-1.0).stress.shape == (3, 3, 3)
