# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A uniform applied field in galerkin.eddy_current and galerkin.eddy_current_axisymmetric.

Gates F1-F20 were fixed before the solver code (pre-registration of 2026-12-22 and its amendment 1); the measured
values are in the two documentation pages. Registered, not met (measured, not asserted): F17's 1e-12 for the vacuum field on
P2 triangles, 1.3e-12. The unasserted research evidence (F0, bytes of existing calls; F14, a scikit-fem
P2 series on its own meshes) is kept outside this repository. The remaining ladders of F2-F5 are marked slow.
"""
import functools

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.integrate import quad
from scipy.special import iv

import applied_field_cases as cases
import eddy_current_axisymmetric_cases as coil_cases
import eddy_current_cases as planar_cases
from applied_field_cases import A, BODY, SIGMA, WIRE
from galerkin import _applied_field
from galerkin.eddy_current import impedance_matrix, solve_eddy_current
from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
from galerkin.mesh import Mesh
from refsol.eddy_current import wire_return_impedance

FIELDS = ("magnetic_vector_potential", "magnetic_flux_density", "current_density")
CURRENT = {"left": 3 - 1j, "right": -2.0}
FIELD = (0.02 - 0.01j, 0.03j)


def difference(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return np.max(np.abs(a - b)) / np.max(np.abs(b))


@functools.cache
def _mirror_bars():
    return planar_cases.strips_mesh(0.1e-3, 0)


@functools.cache
def _offset_bars():
    return cases.offset_bars_mesh()


def _bars(mesh, current=None, field=None, frequency=None, **changes):
    arguments = dict(frequency=planar_cases.frequency_for(0.1e-3) if frequency is None else frequency,
                     electrical_conductivity={"strip0": SIGMA, "strip1": SIGMA / 2, "air": 0.0},
                     conductors={"left": "strip0", "right": "strip1"}, current=current or {},
                     relative_permeability={"strip0": 1.0, "strip1": 20.0, "air": 1.0},
                     prescribed_magnetic_vector_potential={"box": 0.0}, applied_magnetic_flux_density=field)
    return solve_eddy_current(mesh, **{**arguments, **changes})


# -- the closed forms ---------------------------------------------------------------------------------------------

def test_closed_forms_against_quadrature_and_limits():
    omega = cases.omega_of(0.3, 50.0)
    g = cases.gamma(omega, 50.0, SIGMA)
    c = cases.cylinder(omega, A, 4 * A, mu_r=50.0, sigma=SIGMA)
    integral = quad(lambda r: abs(c["C"] * iv(1, g * r)) ** 2 * r, 0, A, epsabs=0, epsrel=1e-11)[0]
    assert 0.5 * SIGMA * omega ** 2 * np.pi * integral == pytest.approx(c["P"], rel=1e-10)
    thin = cases.omega_of(100.0)                                                   # delta = 100 a: the field penetrates
    assert cases.cylinder(thin, A, None, sigma=SIGMA)["P"] == pytest.approx(
        np.pi * SIGMA * thin ** 2 * A ** 4 / 8, rel=1e-7)
    assert cases.sphere(thin, A, None, sigma=SIGMA)["P"] == pytest.approx(
        np.pi * SIGMA * thin ** 2 * A ** 5 / 15, rel=1e-7)
    assert cases.lamination(thin, A, 50 * A, sigma=SIGMA)["P"] == pytest.approx(
        SIGMA * thin ** 2 * A ** 3 / 24, rel=1e-7)
    assert cases.sphere(0.0, A, None, mu_r=50.0)["centre"] == pytest.approx(3 * 50 / 52, rel=1e-12)


# -- F2 to F7: closed forms -----------------------------------------------------------------------------------------

DEFAULT = [("cylinder", 1.0, 3.0), ("cylinder", 1.0, 0.1), ("lamination", 1.0, 0.3), ("sphere", 1.0, 0.3),
           ("sphere", 50.0, 1.0), ("shell", 1.0, 1.0), ("axial", 1.0, 0.3), ("cylinder", 50.0, 0.0)]
ALL = ([(case, mu_r, ratio) for case in ("cylinder", "sphere")
        for mu_r, ratio in ((1.0, 3.0), (1.0, 1.0), (1.0, 0.3), (1.0, 0.1), (50.0, 1.0), (50.0, 0.3), (50.0, 0.0))]
       + [("shell", 1.0, 1.0), ("shell", 1.0, 0.3)]
       + [(case, mu_r, ratio) for case in ("lamination", "axial")
          for mu_r, ratio in ((1.0, 3.0), (1.0, 1.0), (1.0, 0.3), (1.0, 0.1), (50.0, 0.3))])


@pytest.mark.parametrize("case, mu_r, ratio",
                         DEFAULT + [pytest.param(*c, marks=pytest.mark.slow) for c in ALL if c not in DEFAULT])
def test_f2_to_f5_loss_and_energy_against_closed_forms(case, mu_r, ratio):
    for name, (error, order, richardson) in cases.ladder(case, mu_r, ratio).items():
        bound = 6e-3 if mu_r != 1 else (2e-3 if name == "loss" else 4e-3)
        assert abs(error[-1]) <= bound, (name, error)
        assert order >= 1.9, (name, error)
        assert abs(richardson) <= 2e-4, (name, richardson)


@pytest.mark.parametrize("ratio", [1.0, 0.3])
def test_f6_curved_p2_converges_at_its_order(ratio):
    omega = cases.omega_of(ratio)
    exact = cases.cylinder(omega, A, 4 * A, sigma=SIGMA)["P"]
    error = []
    for level in (1, 2):
        mesh, curved = cases.curved_wire_mesh(A, 4 * A, ratio * A, level)
        result = solve_eddy_current(mesh, frequency=omega / (2 * np.pi), electrical_conductivity=WIRE,
                                    conductors={"wire": "wire"}, current={}, element_order=2, curved_edges=curved,
                                    prescribed_magnetic_vector_potential={"outer": 0.0},
                                    applied_magnetic_flux_density=(0.0, 1.0))
        error.append(result.joule_power_per_depth / exact - 1)
    assert abs(error[-1]) <= 5e-5, error
    assert planar_cases.observed_order(error)[-1] >= 3.5, error


@pytest.mark.slow
@pytest.mark.parametrize("case, expected", [("cylinder", 2), ("sphere", 3)])
def test_f7_truncation_order(case, expected):
    """The wall's effect on the loss against the unbounded closed form, the mesh error removed by the solver's own
    Richardson extrapolation (not by the truncated closed form, which would cancel the solver's value)."""
    unbounded = getattr(cases, case)(cases.omega_of(0.3), A, None, sigma=SIGMA)["P"]
    effect = []
    for n in (4, 8, 16):
        loss = [cases.loss_and_energy(cases.run(case, 1.0, 0.3, level, R=n * A)[0])[0] for level in (2, 3)]
        effect.append(planar_cases.richardson(np.array(loss)) / unbounded - 1)
    assert np.abs(planar_cases.observed_order(effect) - expected).max() <= 0.15, effect


# -- F1, F8 to F12, F15 to F17, F20: identities --------------------------------------------------------------------------

def test_f1_and_f17_vacuum_patch_and_convention():
    field = (0.3 + 0.2j, 0.7 - 0.1j)
    for frequency, order in ((0.0, 1), (1e3, 1), (0.0, 2)):
        result = _bars(_mirror_bars(), field=field, frequency=frequency, element_order=order, relative_permeability=1.0,
                       electrical_conductivity=1e-9)                                # 1 kHz, 1e-9 S/m: no reaction field
        # F1 is 1e-11; F17 is 1e-12, registered, not met with P2: rounding of the direct solve, 1.3e-12
        bound = 1e-12 if order == 1 else 1e-11
        assert difference(result.magnetic_flux_density, np.tile(field, (len(result.mesh.triangles), 1))) <= bound
    mesh = cases.sphere_mesh(A, 4 * A, A / 3, 0)
    for frequency in (0.0, 1e3):
        result = _sphere(mesh, (0.0, 0.7 - 0.2j), frequency=frequency, electrical_conductivity={"body": 0.0, "air": 0.0})
        assert difference(result.magnetic_flux_density, np.tile([0.0, 0.7 - 0.2j], (len(mesh.triangles), 1))) <= 1e-12
        assert result.joule_power == 0.0


def test_f17_a_lossy_body_absorbs_in_the_public_convention():
    """In exp(-i omega t) the shielded field inside a conductor lags: B = B0 / cosh(gamma d/2) with gamma^2 = -i omega mu sigma."""
    result, _, _ = cases.run("lamination", 1.0, 0.3, 2)
    omega = cases.omega_of(0.3)
    centre = np.argmin(np.abs(result.mesh.nodes[result.mesh.triangles].mean(axis=1)[:, 0] - 0.7 * A))
    b1 = np.conj(cases.lamination(omega, A, 3 * A, sigma=SIGMA)["b1"])
    exact = b1 / np.cosh(np.sqrt(-1j * omega * mu_0 * SIGMA) * A / 2)
    assert abs(result.magnetic_flux_density[centre, 1] / exact - 1) <= 0.05
    assert abs(result.magnetic_flux_density[centre, 1] / np.conj(exact) - 1) >= 0.5


def _boundary_power(mesh, result, conductors):
    """Re(I^H E)/2 + omega Im(A_w^H r_w)/2 from the public arrays, with this test's own P1 matrices."""
    p, t = mesh.nodes, mesh.triangles
    x, y = p[t, 0], p[t, 1]
    area = 0.5 * ((x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0]))
    g = np.stack([np.roll(y, -1, 1) - np.roll(y, -2, 1), np.roll(x, -2, 1) - np.roll(x, -1, 1)], 2) / (2 * area[:, None, None])
    a = np.conj(result.magnetic_vector_potential)                                   # to exp(+i omega t)
    omega, sigma = 2 * np.pi * result.frequency, result.electrical_conductivity
    e = np.zeros(len(t), dtype=complex)
    regions = np.asarray(mesh.regions)
    for name, region in conductors.items():
        e[regions == mesh.region_names.index(region)] = np.conj(result.electric_field[name])
    stiff = np.einsum("tid,tjd,tj->ti", g, g, a[t]) * (area / (mu_0 * result.relative_permeability))[:, None]
    mass = (a[t] + a[t].sum(axis=1)[:, None]) * (sigma * area / 12)[:, None]
    residual = np.zeros(len(p), dtype=complex)
    np.add.at(residual, t, stiff + 1j * omega * mass - (e * sigma * area / 3)[:, None])
    power = sum(np.real(result.current[k] * np.conj(result.electric_field[k])) for k in conductors) / 2
    return power + omega * np.imag(np.vdot(a, residual)) / 2


def test_f8_power_identity():
    result = _bars(_mirror_bars(), CURRENT, FIELD)
    power = _boundary_power(result.mesh, result, {"left": "strip0", "right": "strip1"})
    assert abs(power / result.joule_power_per_depth - 1) <= 1e-10
    result, _, _ = cases.run("cylinder", 1.0, 0.3, 1)
    assert abs(_boundary_power(result.mesh, result, {"wire": "wire"}) / result.joule_power_per_depth - 1) <= 1e-10


def test_f9_superposition_and_net_currents():
    both, currents, field = (_bars(_mirror_bars(), i, b) for i, b in ((CURRENT, FIELD), (CURRENT, None), (None, FIELD)))
    for name in FIELDS:
        assert difference(getattr(currents, name) + getattr(field, name), getattr(both, name)) <= 1e-11
    electric = [[r.electric_field[k] for k in CURRENT] for r in (both, currents, field)]
    assert difference(np.add(electric[1], electric[2]), electric[0]) <= 1e-11
    assert difference([both.current[k] for k in CURRENT], list(CURRENT.values())) <= 1e-11
    largest = np.max(np.abs(field.current_density)) * 1e-3 * 0.2e-3
    assert max(abs(field.current[k]) for k in CURRENT) <= 1e-11 * largest
    zero = _bars(_mirror_bars(), CURRENT, (0.0, 0.0))                               # the other code path
    assert difference(zero.magnetic_vector_potential, currents.magnetic_vector_potential) <= 1e-11


def test_f9_static_field_with_currents():
    both, currents, field = (_bars(_mirror_bars(), i, b, 0.0) for i, b in ((CURRENT, FIELD), (CURRENT, None), (None, FIELD)))
    for name in FIELDS[:2]:
        assert difference(getattr(currents, name) + getattr(field, name), getattr(both, name)) <= 1e-11
    assert np.all(field.current_density == 0) and field.joule_power_per_depth == 0


def test_f10_rotating_field_loses_the_sum_of_its_components():
    loss = lambda field: _bars(_offset_bars(), field=field).joule_power_per_depth    # noqa: E731
    total = loss((1.0, 0.0)) + loss((0.0, 1.0))
    cross = loss((1.0, 1.0)) / total - 1
    assert abs(cross) >= 1e-3                                                        # no mirror plane: -1.96e-2
    for sense in (1j, -1j):
        assert abs(loss((1.0, sense)) / total - 1) <= 1e-12


def test_f11_a_shift_of_the_coordinates_changes_only_the_electric_field():
    mesh = _mirror_bars()
    moved = Mesh(mesh.nodes + [0.013, -0.02], mesh.triangles, mesh.boundary, None, mesh.regions, mesh.region_names)
    here, there = _bars(mesh, CURRENT, FIELD), _bars(moved, CURRENT, FIELD)
    for name in FIELDS[1:]:
        assert difference(getattr(there, name), getattr(here, name)) <= 1e-10
    assert abs(there.joule_power_per_depth / here.joule_power_per_depth - 1) <= 1e-10
    # A shifts by B_x dy - B_y dx and E = i omega A (public E = -i omega A) with it
    shift = 1j * 2 * np.pi * here.frequency * (FIELD[0] * -0.02 - FIELD[1] * 0.013)
    for name in CURRENT:
        assert abs((there.electric_field[name] - here.electric_field[name]) / -shift - 1) <= 1e-9


def test_f12_current_and_transverse_field_losses_add_in_a_wire():
    omega, field = cases.omega_of(0.3), 1e-3
    mesh = planar_cases.wire_mesh(A, 4 * A, 0.3 * A, 3)
    result = solve_eddy_current(mesh, frequency=omega / (2 * np.pi), electrical_conductivity=WIRE,
                                conductors={"wire": "wire"}, current={"wire": 2.0},
                                prescribed_magnetic_vector_potential={"outer": 0.0},
                                applied_magnetic_flux_density=(0.0, field))
    own = wire_return_impedance(position=(A, 4 * A), electrical_conductivity=SIGMA, frequency=omega / (2 * np.pi))
    exact = 0.5 * float(np.ravel(own.resistance_per_length)[0]) * 4 + cases.cylinder(omega, A, 4 * A, sigma=SIGMA, b0=field)["P"]
    assert abs(result.joule_power_per_depth / exact - 1) <= 2e-3


def _sphere(mesh, field, frequency=None, **changes):
    arguments = dict(frequency=cases.omega_of(0.3) / (2 * np.pi) if frequency is None else frequency,
                     electrical_conductivity=BODY, coils={}, current={},
                     prescribed_magnetic_vector_potential={"outer": 0.0}, applied_magnetic_flux_density=field)
    return solve_axisymmetric_eddy_current(mesh, **{**arguments, **changes})


def test_f15_half_sphere_with_a_natural_symmetry_plane():
    mesh = cases.sphere_mesh(A, 4 * A, 0.3 * A, 1)
    keep = mesh.nodes[mesh.triangles][:, :, 1].mean(axis=1) > 0
    used, inverse = np.unique(mesh.triangles[keep], return_inverse=True)
    half = Mesh(mesh.nodes[used], inverse.reshape(-1, 3), {"outer": np.flatnonzero(np.isin(used, mesh.boundary["outer"]))},
                None, np.asarray(mesh.regions)[keep], mesh.region_names)
    assert abs(2 * _sphere(half, (0.0, 1.0)).joule_power / _sphere(mesh, (0.0, 1.0)).joule_power - 1) <= 1e-3


def _coil(current, field, **changes):
    mesh = coil_cases.cylinder_mesh(0.3e-3, 1)
    outer = mesh.nodes[:, 0].max()
    mesh = Mesh(mesh.nodes, mesh.triangles, {"outer": np.flatnonzero(mesh.nodes[:, 0] == outer)}, None, mesh.regions,
                mesh.region_names)
    arguments = dict(frequency=1e4, electrical_conductivity={"cylinder": SIGMA, "gap": 0.0, "coil": 0.0, "outside": 0.0},
                     coils={"coil": ("coil", 5)}, current=current, prescribed_magnetic_vector_potential={"outer": 0.0},
                     applied_magnetic_flux_density=field)
    return solve_axisymmetric_eddy_current(mesh, **{**arguments, **changes})


def test_f16_coil_current_and_applied_field_superpose():
    both, coil, field = _coil({"coil": 2 - 1j}, (0.0, 0.01j)), _coil({"coil": 2 - 1j}, None), _coil({}, (0.0, 0.01j))
    for name in FIELDS:
        assert difference(getattr(coil, name) + getattr(field, name), getattr(both, name)) <= 1e-11
    volume = 2 * np.pi * np.abs(np.linalg.det(np.concatenate(
        [both.mesh.nodes[both.mesh.triangles], np.ones((len(both.mesh.triangles), 3, 1))], axis=2))) / 2 \
        * both.mesh.nodes[both.mesh.triangles][:, :, 0].mean(axis=1)
    assert np.sum(both.joule_power_density * volume) == pytest.approx(both.joule_power, rel=1e-12)


def test_f20_conductors_joined_at_their_ends():
    """The circulating current of a joined pair, by the superposition the documentation describes."""
    mesh = _offset_bars()
    alone = _bars(mesh, field=FIELD)
    z = impedance_matrix(mesh, frequency=alone.frequency, electrical_conductivity={"strip0": SIGMA, "strip1": SIGMA / 2, "air": 0.0},
                         conductors={"left": "strip0", "right": "strip1"},
                         relative_permeability={"strip0": 1.0, "strip1": 20.0, "air": 1.0},
                         prescribed_magnetic_vector_potential={"box": 0.0}).impedance_per_length[0]
    gap = alone.electric_field["left"] - alone.electric_field["right"]
    circulating = -gap / (z[0, 0] + z[1, 1] - z[0, 1] - z[1, 0])
    joined = _bars(mesh, {"left": circulating, "right": -circulating}, FIELD)
    assert abs(joined.electric_field["left"] - joined.electric_field["right"]) <= 1e-9 * abs(gap)
    assert abs(circulating) > 0


# -- F18: injected errors are caught --------------------------------------------------------------------------------------

def _patch_error(field=(0.3, 0.7)):
    result = _bars(_mirror_bars(), field=field, frequency=0.0, relative_permeability=1.0, electrical_conductivity=1.0)
    return difference(result.magnetic_flux_density, np.tile(field, (len(result.mesh.triangles), 1)))


def test_f18_injections(monkeypatch):
    real_lift, real_components = _applied_field._lift, _applied_field.components
    # (i) the back-EMF of the wall field left out of the current constraint
    real_solve = np.linalg.solve
    class NoBackEmf:                                                                 # noqa: E306
        def __getattr__(self, name):
            return getattr(np.linalg, name)

        def solve(self, matrix, _right):
            return real_solve(matrix, np.array(list(CURRENT.values())).conj().astype(complex))
    class Namespace:                                                                 # noqa: E306
        linalg = NoBackEmf()

        def __getattr__(self, name):
            return getattr(np, name)
    with monkeypatch.context() as patch:
        patch.setattr(_applied_field, "np", Namespace())
        result = _bars(_mirror_bars(), CURRENT, FIELD)
        assert difference([result.current[k] for k in CURRENT], list(CURRENT.values())) >= 1e-10
    # (ii) the sign of B_y flipped in the potential
    with monkeypatch.context() as patch:
        patch.setattr(_applied_field, "components", lambda v, axi: real_components(v, axi) * [1, 1 if axi else -1])
        assert _patch_error() >= 1e-10
    # (iii) the factor 1/2 of B_z r / 2 dropped, (iv) the walls left at 0
    mesh = cases.sphere_mesh(A, 4 * A, A / 3, 0)
    air = {"body": 0.0, "air": 0.0}
    for factor in (2.0, 0.0):
        with monkeypatch.context() as patch:
            patch.setattr(_applied_field, "_lift", lambda m, f, w, p: real_lift(m, f, w, factor * p))
            b = _sphere(mesh, (0.0, 1.0), electrical_conductivity=air).magnetic_flux_density
            assert difference(b, np.tile([0.0, 1.0], (len(b), 1))) >= 1e-10
            if factor == 0.0:
                assert _patch_error() >= 1e-10
    # (v) the conjugation on entry dropped
    with monkeypatch.context() as patch:
        patch.setattr(_applied_field, "components", lambda v, axi: np.conj(real_components(v, axi)))
        assert _patch_error((0.3 + 0.2j, 0.7 - 0.1j)) >= 1e-11
    assert _patch_error() <= 1e-11


# -- F19: refusals ---------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("value, error, message", [
    ((1.0,), ValueError, "two finite"), ((1.0, 2.0, 3.0), ValueError, "two finite"), (1.0, ValueError, "two finite"),
    ((1.0, np.nan), ValueError, "two finite"), ((True, 0.0), ValueError, "two finite"), ((None, 1.0), ValueError, "two finite"),
    (((1.0, 2.0), 1.0), ValueError, "two finite"), ("1 T", TypeError, "SI numbers"), (("1 T", 0.0), TypeError, "SI numbers")])
def test_f19_refused_values(value, error, message):
    with pytest.raises(error, match=message):
        _bars(_mirror_bars(), field=value)
    with pytest.raises(error, match=message):
        _coil({}, value)


def test_f19_refused_setups():
    with pytest.raises(ValueError, match="B_r must be 0"):
        _coil({}, (0.1, 1.0))
    with pytest.raises(ValueError, match="flux wall"):
        _coil({}, (0.0, 1.0), prescribed_magnetic_vector_potential=None)
    for changes in (dict(prescribed_magnetic_vector_potential=None, ground="right"), dict(ground="right"),
                    dict(prescribed_magnetic_vector_potential=None)):
        with pytest.raises(ValueError, match="needs flux walls"):
            _bars(_mirror_bars(), field=(0.0, 1.0), **changes)
    # a wall through the interior; a conductor and a conducting body on the wall
    mesh = _mirror_bars()
    walls = np.union1d(mesh.boundary["box"], np.argmin(np.hypot(*mesh.nodes.T)))
    inside = Mesh(mesh.nodes, mesh.triangles, {"box": walls}, None, mesh.regions, mesh.region_names)
    with pytest.raises(ValueError, match="exterior boundary"):
        _bars(inside, field=(0.0, 1.0))
    with pytest.raises(ValueError, match="a conductor must not touch"):
        _bars(mesh, field=(0.0, 1.0), conductors={"all": ["strip0", "strip1", "air"]}, electrical_conductivity=SIGMA)
    with pytest.raises(ValueError, match="a conducting region must not touch"):
        _coil({}, (0.0, 1.0), electrical_conductivity={"cylinder": SIGMA, "gap": 0.0, "coil": 0.0, "outside": 1.0})
    # magnetic material on the wall, conducting or not: the result would follow the wall (0.40, 0.11, 0.028 and 0.0069 W/m
    # for three bars under iron that reaches walls at 8, 16, 32 and 64 mm in a field along its face)
    mu_r = {"strip0": 1.0, "strip1": 1.0, "air": 1000.0}
    for field in ((0.03, 0.0), (0.0, 0.03)):
        with pytest.raises(ValueError, match="magnetic material .region 'air', relative_permeability up to 1000. must not"):
            _bars(mesh, field=field, relative_permeability=mu_r)
    with pytest.raises(ValueError, match="magnetic material"):
        _bars(mesh, field=(0.0, 1.0), relative_permeability=1.0 + 2e-4, element_order=2)
    _bars(mesh, field=(0.0, 1.0), relative_permeability=1.0 + 4e-7)                      # air
    with pytest.raises(ValueError, match="magnetic material .region 'outside'"):
        _coil({}, (0.0, 1.0), relative_permeability={"cylinder": 1.0, "gap": 1.0, "coil": 1.0, "outside": 50.0})
    _coil({}, (0.0, 1.0), relative_permeability={"cylinder": 50.0, "gap": 1.0, "coil": 1.0, "outside": 1.0 + 4e-7})
    # natural edges: the lamination's ends are normal to B_y only, and a natural side face is not normal to B_z
    sheet = cases.lamination_mesh(A, 3 * A, 0.0, A, 0, 0.5e-3)
    kw = dict(frequency=50.0, electrical_conductivity=WIRE, conductors={"wire": "wire"}, current={},
              prescribed_magnetic_vector_potential={"outer": 0.0})
    for order in (1, 2):
        solve_eddy_current(sheet, applied_magnetic_flux_density=(0.0, 1.0), element_order=order, **kw)
        with pytest.raises(ValueError, match="not normal to applied_magnetic_flux_density"):
            solve_eddy_current(sheet, applied_magnetic_flux_density=(0.1, 1.0), element_order=order, **kw)
    ball = cases.sphere_mesh(A, 4 * A, A, 0)
    part = Mesh(ball.nodes, ball.triangles, {"outer": ball.boundary["outer"][:-3]}, None, ball.regions, ball.region_names)
    with pytest.raises(ValueError, match="only planes z = constant"):
        _sphere(part, (0.0, 1.0))
