# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.shell_damage_path: shells whose plies soften, against closed forms, the flat method and themselves turned in space."""
import warnings

import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin import _shell_corotational as corotational
from galerkin import _shell_path_steps as steps
from galerkin import _shell_ply_damage as ply_damage
from galerkin import laminate_crack_band as band
from galerkin import shell, shell_damage_path
from galerkin.laminate_failure import PlyStrength
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import ShellMesh, parametric_shell_mesh
from galerkin.shell_damage_path import ShellDamageExperimentalWarning, solve_damaged_shell_path
from galerkin.shell_path import solve_laminated_shell_path

E1, E2, NU, G12 = 171.42e9, 9.08e9, 0.32, 5.29e9
STRENGTH = (2326.2e6, 1200.1e6, 62.3e6, 199.8e6, 92.3e6)
ENERGY = (81.5e3, 106.3e3, 1387.0, 6546.0, 3939.5)
STRENGTHS = PlyStrength(**dict(zip(band.STRENGTH_NAMES, STRENGTH)))
ENERGIES = band.PlyFractureEnergy(fiber_tension_fracture_energy=ENERGY[0], fiber_compression_fracture_energy=ENERGY[1],
                                  matrix_tension_fracture_energy=ENERGY[2], matrix_compression_fracture_energy=ENERGY[3],
                                  shear_fracture_energy=ENERGY[4])
MATERIAL = dict(strengths=STRENGTHS, fracture_energies=ENERGIES, material_axis=(1.0, 0, 0))
CLAMPED = {"left": ("ux", "uz", "rx", "ry", "rz"), "right": ("uz", "rx", "ry", "rz")}


def _ply(angle, thickness):
    return OrthotropicPly(thickness=thickness, youngs_modulus=(E1, E2), poisson_ratio=NU, shear_modulus=(G12, G12, 3e9),
                          rotation=np.deg2rad(angle))


def _strip(n=4, length=4e-3, width=1e-3):
    return parametric_shell_mesh(lambda p: np.stack([p[:, 0], p[:, 1], 0 * p[:, 0]], 1), u_range=(0, length), v_range=(0, width),
                                 nx=n, ny=1)


def _weaker(monkeypatch, where, factor=0.98):
    """Strengths of some facets a little lower, so that the crack knows its place."""
    real = band.sized_strengths

    def weaker(*args):
        strength, *rest = real(*args)
        strength = strength.copy()
        strength[where] *= factor
        return strength, *rest
    monkeypatch.setattr(band, "sized_strengths", weaker)


def _path(*args, **kwargs):
    with warnings.catch_warnings(record=True) as said:
        warnings.simplefilter("always")
        result = solve_damaged_shell_path(*args, **{**MATERIAL, **kwargs})
    return result, said


def _law(mesh, layers, criterion="hashin_rotem"):
    from types import SimpleNamespace

    geo = shell.ShellGeometry(mesh)
    axis = shell.material_rotation(geo, (1.0, 0.3, 0.2) if criterion == "maximum_stress" else (1.0, 0, 0))
    plies = band.Plies(layers, 5 / 6)
    a, b, d, s, _ = shell.facet_section(*axis, shell.layer_section(layers, 5 / 6))
    tied, _ = shell.laminate_local_stiffness(geo, a, b, d, s)
    loose, _ = shell.laminate_local_stiffness(geo, a, b, d, s, np.zeros(len(geo.tri)))
    length = band.band_lengths(SimpleNamespace(axis=axis, geo=geo), plies.theta)
    strength = np.broadcast_to(STRENGTH, (len(geo.tri), len(layers), 5)).copy()
    return ply_damage.PlyDamage(geo, axis, plies, strength, np.broadcast_to(ENERGY, (len(layers), 5)), length, criterion,
                                tied - loose), tied


# -- the law -------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("mode", range(5))
def test_one_element_softens_and_spends_its_energy_in_closed_form(mode):
    """Uniform strain along one ply axis, or shear: a stress that falls linearly to zero and spends G per crack area."""
    mesh = _strip(1, 1e-3, 1e-3)
    law, _ = _law(mesh, [_ply(0.0, 1e-3)])
    modulus = (E1, E1, E2, E2, G12)[mode]
    onset, last = STRENGTH[mode] / modulus, 2 * modulus * ENERGY[mode] / (1e-3 * STRENGTH[mode] ** 2)
    assert last > 1.05
    x = law.strain.shape[0]
    points = shell.ShellGeometry(mesh)
    history, spent, before = law.start(), 0.0, None
    for ratio in np.linspace(0.0, 1.0, 41)[1:] * (last * 0.97):
        e = np.zeros(3)
        if mode == 4:
            e[2] = ratio * onset
        else:                                                                # no stress across: uniaxial
            sign = 1.0 if mode % 2 == 0 else -1.0
            e[mode // 2] = sign * ratio * onset
        d = np.zeros((x, 33))
        side = points.x                                                       # (T, 3, 2) corners in the facet's axes
        c, s = shell.material_rotation(points, (1.0, 0, 0))
        turn = np.stack([np.stack([c, s], 1), np.stack([-s, c], 1)], axis=1)
        mid = np.concatenate([side, 0.5 * (side[:, [1, 2, 0]] + side[:, [2, 0, 1]])], axis=1)
        local = np.einsum("tab,tjb->tja", turn, mid)
        for _ in range(60):                                                   # the strain across that carries nothing
            gradient = np.array([[e[0], 0.5 * e[2]], [0.5 * e[2], e[1]]])
            u = np.einsum("tba,tjb->tja", turn, local @ gradient)
            d[:, 15:21], d[:, 21:27] = u[..., 0], u[..., 1]
            force, _, known = law.respond(d, history, stiffness=False)
            f, m = known["factors"][0, 0]
            across = 1 - mode // 2 if mode < 4 else None
            new = 0.0 if across is None else -(m * NU * E2 / E1 if across == 0 else f * NU) * e[1 - across]
            if across is None or abs(new - e[across]) < 1e-18:
                break
            e[across] = new
        fraction = known["factors"][0, 0, 0 if mode < 2 else 1]
        # beside a uniaxial stress the index is the strain ratio times (1 - f nu12 nu21) / (1 - nu12 nu21)
        c = NU ** 2 * E2 / E1 if mode < 4 else 0.0

        def fall(x):
            k = ratio * (1.0 - x * c) / (1.0 - c)
            return min(1.0, max((last - k) / (k * (last - 1.0)), ply_damage.RESIDUAL)) - x
        expected = brentq(fall, 0.0, 1.0, xtol=1e-15) if ratio > 1 else 1.0
        assert fraction == pytest.approx(expected, rel=1e-8)
        now = dict(known, release=law.release(known))
        if before is not None:
            spent += float((0.5 * (before["release"] + now["release"]) * (before["factors"] - now["factors"])).sum())
        history, before = known["history"], now
    whole = ENERGY[mode] * 1e-3 * 1e-3
    assert spent == pytest.approx(whole * (ratio - 1) / (last - 1), rel=0.02)


@pytest.mark.parametrize("criterion", ["hashin_rotem", "maximum_stress"])
def test_the_tangent_is_the_derivative_of_the_forces(criterion):
    """Turned by 1 rad, with families that start, go on and rest: the whole chain from the unknowns to the forces."""
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], p[:, 1] + 0.2 * p[:, 0], 0.1 * p[:, 0]], 1), u_range=(0, 2e-3),
                                 v_range=(0, 2e-3), nx=2, ny=2)
    law, tied = _law(mesh, [_ply(45, 1e-4), _ply(0, 1e-4), _ply(-45, 2e-4)], criterion)
    geo = law_geo = shell.ShellGeometry(mesh)
    axes = steps.edge_supports(law_geo, {})[0]
    facets = shell_damage_path._Facets(geo, law, axes)
    rng, n = np.random.default_rng(3), len(geo.nodes3)
    turn = corotational.rotation(np.array([0.6, -0.5, 0.62]))
    scale = np.concatenate([np.full((geo.n_p2, 3), 8e-6), np.full((geo.n_p2, 3), 1e-2)], axis=1)
    scale[n:, :3] *= [0.3, 0.3, 0.0]
    shape = rng.standard_normal((geo.n_p2, 6)) * scale
    seen = set()
    for size in (0.6, 1.0, 0.8):
        small = size * shape + 0.2 * size * rng.standard_normal(shape.shape) * scale
        y = small.copy()
        y[:n, :3] = (facets.points[:n] + small[:n, :3]) @ turn.T - facets.points[:n]
        y[:, 3:] = corotational._log(turn @ corotational.rotation(small[:, 3:]) - np.eye(3))
        y = y.ravel()
        along = (rng.standard_normal(shape.shape) * scale).ravel()
        force, stiffness = facets.evaluate(y)
        known = facets.known
        seen |= {"grows"} if known["grows"].any() else set()
        seen |= {"rests"} if (np.isfinite(facets.before.last) & ~known["grows"]).any() else set()
        gather = lambda e: np.bincount(facets.dofs.ravel(), e.ravel(), len(y))                       # noqa: E731
        at = lambda t: gather(facets.evaluate(y + t * along, stiffness=False)[0])                    # noqa: E731
        h = 1e-5
        found = (8 * (at(h) - at(-h)) - (at(2 * h) - at(-2 * h))) / (12 * h)
        right = gather(np.einsum("tij,tj->ti", stiffness, along[facets.dofs]))
        assert np.abs(found - right).max() < 1e-6 * np.abs(right).max()
        facets.before = known["history"]
    assert seen == {"grows", "rests"}


# -- paths ---------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("angle, strength, energy", [(90, STRENGTH[2], ENERGY[2]), (0, STRENGTH[0], ENERGY[0])])
def test_a_strip_breaks_at_its_strength(monkeypatch, angle, strength, energy):
    mesh = _strip()
    x = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    _weaker(monkeypatch, (x > 2e-3) & (x < 3e-3))
    path, said = _path(mesh, layers=[_ply(angle, 5e-4)], held=CLAMPED, held_vertices={0: ("uy",)},
                       prescribed={"right": {"ux": 1.0e-4}}, stop_load_factor=3.0)
    force = path.support_force["right"][:, 0]
    assert force.max() == pytest.approx(0.98 * strength * 1e-3 * 5e-4, rel=0.01)
    assert path.ultimate_load_factor is not None and any(w.category is ShellDamageExperimentalWarning for w in said)
    assert 0.0 < path.dissipated_energy[-1] < 1.1 * energy * 1e-3 * 5e-4
    gap = np.abs(path.external_work - path.strain_energy - path.dissipated_energy)
    assert gap.max() < 0.02 * path.dissipated_energy[-1]
    assert not path.unsure_steps


def test_before_damage_the_path_is_that_of_the_undamaged_shell():
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], p[:, 1], 0.05 * np.sin(8 * p[:, 0])], 1), u_range=(0, 0.02), v_range=(0, 0.01),
                                 nx=8, ny=4)
    layers = [_ply(a, 1e-4) for a in (45, 0, -45)]
    common = dict(layers=layers, held={"left": "clamped"}, traction=(3e3, 1e3, -2e3), stop_load_factor=1.0)
    path, said = _path(mesh, **common, oversized_facets="lower_strength")
    whole = solve_laminated_shell_path(mesh, material_axis=(1.0, 0, 0), **common)
    assert path.dissipated_energy[-1] == 0.0 and path.first_damage_facet is None and path.stable.all()
    assert not any(w.category is ShellDamageExperimentalWarning for w in said)
    for name in ("displacement", "rotation"):
        assert np.abs(getattr(path, name)[-1] - getattr(whole, name)[-1]).max() < 1e-9 * np.abs(getattr(whole, name)[-1]).max()
    assert path.strain_energy[-1] == pytest.approx(whole.strain_energy[-1], rel=1e-9)


def test_a_damaged_fold_turned_in_space_is_the_same_fold(monkeypatch):
    fold = parametric_shell_mesh(lambda p: np.stack([p[:, 1], np.minimum(p[:, 0], 1e-3), np.maximum(p[:, 0] - 1e-3, 0)], 1),
                                 u_range=(0, 2e-3), v_range=(0, 3e-3), nx=2, ny=3)
    weak = np.abs(fold.nodes[fold.triangles].mean(axis=1)[:, 0] - 1.5e-3) < 0.5e-3
    _weaker(monkeypatch, weak)
    turn = corotational.rotation(np.array([0.7, -0.4, 0.9]))
    pull = np.array([2.2e-4, 0, 0])
    results = []
    for r in (np.eye(3), turn):
        mesh = ShellMesh(fold.nodes @ r.T, fold.triangles, fold.boundary_edges)
        move = r @ pull
        path, _ = _path(mesh, layers=[_ply(0, 2e-4), _ply(90, 2e-4)], material_axis=tuple(r @ [1.0, 0, 0]), held={"bottom": "clamped"},
                        prescribed={"top": {**dict(zip(("ux", "uy", "uz"), move)), "rx": 0.0, "ry": 0.0, "rz": 0.0}}, stop_load_factor=2.0)
        results.append(path)
    a, b = results
    assert len(a.load_factor) == len(b.load_factor) and a.dissipated_energy[-1] > 0
    assert a.ultimate_load_carried == pytest.approx(b.ultimate_load_carried, rel=1e-6)
    assert np.array_equal(a.fiber_damage > 0, b.fiber_damage > 0) and np.array_equal(a.matrix_damage > 0, b.matrix_damage > 0)
    # rounding moves the states a little along the path, so each is compared with the path there
    for name in ("load_factor", "dissipated_energy", "strain_energy", "load_carried"):
        u, v = getattr(a, name), getattr(b, name)
        way = np.gradient(u)
        shift = (b.external_work - a.external_work) / np.where(np.gradient(a.external_work) == 0, np.inf, np.gradient(a.external_work))
        assert np.abs(v - u - way * shift).max() < 1e-5 * np.abs(u).max(), name
        assert np.abs(v - u)[: a.load_carried.argmax() + 1].max() < 1e-6 * np.abs(u).max(), name
    top = a.support_force["top"] @ turn.T
    assert np.abs(top - b.support_force["top"])[: a.load_carried.argmax() + 1].max() < 1e-6 * np.abs(top).max()
    whole = np.abs(b.support_force["top"] + b.support_force["bottom"]).max()
    assert whole < 1e-8 * np.abs(b.support_force["top"]).max()


def test_the_stability_numbers_are_those_of_dense_matrices(monkeypatch):
    mesh = _strip()
    x = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    _weaker(monkeypatch, (x > 2e-3) & (x < 3e-3))
    seen = []
    negative, sign = steps.Factor.negative, steps.Factor.sign

    def counted(self):
        found = negative(self)
        seen.append(("count", found, int((np.linalg.eigvalsh(self.scaled.toarray()) < 0).sum())))
        return found

    def signed(self):
        found = sign(self)
        seen.append(("sign", found, int(np.linalg.slogdet(self.scaled.toarray())[0])))
        return found
    monkeypatch.setattr(steps.Factor, "negative", counted)
    monkeypatch.setattr(steps.Factor, "sign", signed)
    path, _ = _path(mesh, layers=[_ply(90, 5e-4)], held=CLAMPED, held_vertices={0: ("uy",)}, prescribed={"right": {"ux": 1.0e-4}},
                    stop_load_factor=3.0, step_limit=90)
    assert len(seen) > 40 and all(a == b for _, a, b in seen)
    assert {a for kind, a, _ in seen if kind == "sign"} == {1, -1}
    turned = np.flatnonzero(np.diff(path.determinant_sign))[0] + 1
    assert path.stable[:turned].all() and not path.stable[turned:].any()


@pytest.mark.parametrize("change, words", [
    (dict(sublayers=0), "sublayers"), (dict(step_limit=1.5), "step_limit"), (dict(end_load_ratio=1.0), "end_load_ratio"),
    (dict(oversized_facets="ignore"), "oversized_facets"), (dict(criterion="puck"), "criterion"), (dict(stop_load_factor=-1.0), "positive"),
    (dict(gauge_pressure=1.0), "fixed_direction"), (dict(pressure_load="fixed_direction"), "goes with"),
    (dict(force={0: (0, 0, 0.0)}, prescribed=None), "needs a load"), (dict(strengths=[STRENGTHS] * 2), "one per ply"),
    (dict(first_load_factor_step=0.0), "first_load_factor_step")])
def test_refusals(change, words):
    call = dict(layers=[_ply(0, 5e-4)], held=CLAMPED, held_vertices={0: ("uy",)}, prescribed={"right": {"ux": 1e-5}})
    with pytest.raises(ValueError, match=words):
        solve_damaged_shell_path(_strip(), **{**MATERIAL, **call, **change})


def test_a_facet_too_large_to_soften_is_refused_or_weakened():
    call = dict(layers=[_ply(90, 5e-4)], held=CLAMPED, held_vertices={0: ("uy",)}, prescribed={"right": {"ux": 1e-5}})
    mesh = _strip(2, 0.02, 0.01)
    with pytest.raises(ValueError, match="too large to soften"):
        solve_damaged_shell_path(mesh, **MATERIAL, **call)
    path, _ = _path(mesh, **call, oversized_facets="lower_strength")
    assert path.lowered_facets == 4 and path.strength_factor.min() < 1.0
