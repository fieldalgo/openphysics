# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.eddy_current against the pre-registered cases and criteria E1-E5.

The cases and thresholds were fixed before the solver was written (pre-registration of
2026-12-07 in the project's private research notes; summarized in
docs/packages/galerkin/eddy_current.md):

1. convergence (E1-E3): four levels, each halving every mesh size; on the finest, R' and L'
   each within 2e-3 of refsol.eddy_current's closed form, the observed order of the last two levels >= 1.8,
   and the Richardson value within 2e-4;
2. loss and time-averaged energy, field integrals against 1/2 Re(I^H Z I) and 1/4 I^H L I:
   relative difference <= 1e-10;
3. reciprocity max|Z - Z^T| / max|Z| <= 1e-12, eigenvalues of R' >= -1e-12 max|Z| and of
   L' >= 0, recovered conductor currents within 1e-12 of the prescribed ones;
4. direct current (E4): R' = 1/(sigma area) to 1e-12, L' converging by criterion 1, and at
   delta/a = 1e3 R' and L' within 1e-6 of their 0 Hz values on the same mesh, and the 0 Hz L'
   equal to galerkin.magnetostatics.inductance_matrix on the same mesh to 1e-10;
5. high frequency (E5): the slope d ln R'/d ln f of the finest mesh within 5e-3 of the
   closed form's between delta/a = 0.1 and 0.05;
6. mu_r = 50 (E1(ii)) passes criterion 1 unchanged.
"""
import numpy as np
import pytest
from scipy.constants import mu_0

import eddy_current_cases as cases
from galerkin.eddy_current import impedance_matrix, solve_eddy_current

A, B = 1e-3, 3e-3                     # E1 wire radius, ground circle
COAX = (1e-3, 3e-3, 3.5e-3)           # E2 a, b, c
SLAB = (1e-3, 0.5e-3, 0.5e-3)         # E3 t, w, g
LEVELS = 4


def _wire(mesh, **extra):
    return dict(electrical_conductivity=cases.SIGMA, conductors={"wire": "wire"},
                prescribed_magnetic_vector_potential={"outer": 0.0},
                **extra)


def _coax(mesh):
    return dict(electrical_conductivity=cases.SIGMA, conductors={"inner": "inner", "outer": "outer_conductor"},
                ground="outer")


def _slab(mesh):
    return dict(electrical_conductivity=cases.SIGMA, conductors={"slab": "slab"},
                prescribed_magnetic_vector_potential={"ground": 0.0})


def _series(make, arguments, frequency):
    r, l = [], []
    for level in range(LEVELS):
        mesh = make(level)
        result = impedance_matrix(mesh, frequency=frequency, **arguments(mesh))
        r.append(result.resistance_per_length[0, 0, 0])
        l.append(result.inductance_per_length[0, 0, 0])
    return np.array(r), np.array(l)


def _judge(values, reference):
    error = (values - reference) / reference
    assert abs(error[-1]) <= 2e-3, error
    assert cases.observed_order(values - reference)[-1] >= 1.8, error
    assert abs((cases.richardson(values) - reference) / reference) <= 2e-4, error


def _reference(z_kernel, frequency):
    """R' and L' of a closed form written in exp(+i omega t)."""
    return z_kernel.real, z_kernel.imag / (2 * np.pi * frequency)


# -- criterion 1: convergence ---------------------------------------------------------------

@pytest.mark.slow
@pytest.mark.parametrize("ratio", [10, 3, 1, 0.3, 0.1])
def test_e1_round_wire_converges_to_the_bessel_impedance(ratio):
    delta = ratio * A
    f = cases.frequency_for(delta)
    r, l = _series(lambda level: cases.wire_mesh(A, B, delta, level), _wire, f)
    r_ref, l_ref = _reference(cases.wire_impedance(A, B, f), f)
    _judge(r, r_ref)
    _judge(l, l_ref)


@pytest.mark.slow
@pytest.mark.parametrize("ratio", [1, 0.3])
def test_e1_magnetic_wire_converges_without_relaxed_criteria(ratio):
    delta = ratio * A
    f = cases.frequency_for(delta, mu_r=50.0)
    r, l = _series(lambda level: cases.wire_mesh(A, B, delta, level),
                   lambda mesh: _wire(mesh, relative_permeability={"wire": 50.0, "air": 1.0}), f)
    r_ref, l_ref = _reference(cases.wire_impedance(A, B, f, mu_r=50.0), f)
    _judge(r, r_ref)
    _judge(l, l_ref)


@pytest.mark.slow
@pytest.mark.parametrize("ratio", [3, 1, 0.3, 0.1])
def test_e2_coaxial_line_with_skin_effect_in_both_conductors(ratio):
    delta = ratio * COAX[0]
    f = cases.frequency_for(delta)
    r, l = _series(lambda level: cases.coax_mesh(*COAX, delta, level), _coax, f)
    r_ref, l_ref = _reference(cases.coax_impedance(*COAX, f), f)
    _judge(r, r_ref)
    _judge(l, l_ref)


@pytest.mark.slow
@pytest.mark.parametrize("ratio", [3, 1, 0.3, 0.1, 0.03])
def test_e3_slab_skin_effect(ratio):
    delta = ratio * SLAB[0]
    f = cases.frequency_for(delta)
    r, l = _series(lambda level: cases.slab_mesh(*SLAB, delta, level), _slab, f)
    r_ref, l_ref = _reference(cases.slab_impedance(*SLAB, f), f)
    _judge(r, r_ref)
    _judge(l, l_ref)


def test_e3_current_decays_into_the_slab_as_the_closed_form():
    """In the semi-infinite regime the current density falls off as exp(-x/delta) with a phase
    lag of x/delta; checked on one fine mesh against cosh(gamma (t - x)) (report-level bound)."""
    t, w, g = SLAB
    delta = 0.1 * t
    f = cases.frequency_for(delta)
    mesh = cases.slab_mesh(t, w, g, delta, 3)
    result = solve_eddy_current(mesh, frequency=f, current={"slab": 1.0}, **_slab(mesh))
    centre = mesh.nodes[mesh.triangles].mean(axis=1)
    inside = mesh.regions == 0
    x = centre[inside, 0]
    gamma = 1j * cases.wavenumber(f)
    exact = np.conj(gamma * np.cosh(gamma * (t - x)) / (w * np.sinh(gamma * t)))     # A/m^2 for 1 A
    j = result.current_density[inside]
    assert np.max(np.abs(j - exact)) <= 1e-2 * np.max(np.abs(exact))


# -- criteria 2 and 3: two definitions, reciprocity, passivity, constraints -----------------

def _invariant_setups():
    delta = 0.3e-3
    f = cases.frequency_for(delta)
    wire = cases.wire_mesh(A, B, delta, 1)
    coax = cases.coax_mesh(*COAX, delta, 1)
    strips = cases.strips_mesh(0.1e-3, 0)
    two = dict(electrical_conductivity=cases.SIGMA, conductors={"left": "strip0", "right": "strip1"},
               prescribed_magnetic_vector_potential={"box": 0.0})
    return [("wire", wire, _wire(wire), f, {"wire": 2.0 - 0.5j}),
            ("coax", coax, _coax(coax), f, {"inner": 1.5 + 1.0j}),
            ("strips", strips, two, cases.frequency_for(0.1e-3), {"left": 1.0 + 0.25j, "right": -0.3 + 0.8j}),
            ("strips-dc", strips, two, 0.0, {"left": 1.0, "right": -0.4})]


@pytest.mark.parametrize("name, mesh, arguments, frequency, current", _invariant_setups(),
                         ids=[s[0] for s in _invariant_setups()])
def test_loss_and_energy_agree_between_field_and_impedance(name, mesh, arguments, frequency, current):
    matrix = impedance_matrix(mesh, frequency=frequency, **arguments)
    result = solve_eddy_current(mesh, frequency=frequency, current=current, **arguments)
    i = np.array([current.get(n, 0.0) for n in matrix.conductors], dtype=complex)
    z = matrix.impedance_per_length[0]
    loss = 0.5 * np.real(np.conj(i) @ z @ i)
    energy = 0.25 * np.real(np.conj(i) @ matrix.inductance_per_length[0] @ i)
    assert abs(result.joule_power_per_depth - loss) <= 1e-10 * loss
    assert abs(result.magnetic_energy_per_depth - energy) <= 1e-10 * energy
    # the public phasors: E = Z I for the signals, exp(-i omega t)
    e = np.array([result.electric_field[n] for n in matrix.conductors])
    assert np.max(np.abs(e - z @ i)) <= 1e-12 * np.max(np.abs(z)) * np.max(np.abs(i))
    for n in matrix.conductors:
        assert abs(result.current[n] - current.get(n, 0.0)) <= 1e-12 * np.max(np.abs(i))
    if arguments.get("ground") is not None:
        assert abs(result.current[arguments["ground"]] + np.sum(i)) <= 1e-12 * np.max(np.abs(i))


@pytest.mark.parametrize("name, mesh, arguments, frequency, current", _invariant_setups(),
                         ids=[s[0] for s in _invariant_setups()])
def test_impedance_is_reciprocal_and_passive(name, mesh, arguments, frequency, current):
    matrix = impedance_matrix(mesh, frequency=[frequency, 2 * frequency + 1e3], **arguments)
    for z, r, l, f in zip(matrix.impedance_per_length, matrix.resistance_per_length,
                          matrix.inductance_per_length, matrix.frequency):
        scale = np.max(np.abs(z))
        assert np.max(np.abs(z - z.T)) <= 1e-12 * scale
        assert np.min(np.linalg.eigvalsh((r + r.T) / 2)) >= -1e-12 * scale
        assert np.min(np.linalg.eigvalsh((l + l.T) / 2)) >= 0
        np.testing.assert_array_equal(z.real, r)
        if f > 0:
            np.testing.assert_allclose(z.imag, -2 * np.pi * f * l, rtol=1e-15, atol=0)
            assert np.all(np.diag(z.imag) < 0)               # exp(-i omega t): inductive Im Z < 0


# -- criterion 4: direct current (E4) ------------------------------------------------------

def test_e4_direct_current_resistance_is_exact():
    mesh = cases.wire_mesh(A, B, A, 1)
    area = mesh.areas()[mesh.regions == 0].sum()
    result = impedance_matrix(mesh, frequency=0.0, **_wire(mesh))
    r = result.resistance_per_length[0, 0, 0]
    assert abs(r - 1 / (cases.SIGMA * area)) <= 1e-12 * r
    np.testing.assert_array_equal(result.impedance_per_length[0].imag, 0.0)


@pytest.mark.slow
def test_e4_direct_current_inductance_converges():
    l = np.array([impedance_matrix(m, frequency=0.0, **_wire(m)).inductance_per_length[0, 0, 0]
                  for m in (cases.wire_mesh(A, B, A, level) for level in range(LEVELS))])
    _judge(l, cases.wire_dc_inductance(A, B))


@pytest.mark.parametrize("which", ["wire", "strips"])
def test_e4_direct_current_inductance_is_the_magnetostatic_one(which):
    """At 0 Hz the current is uniform and L' is galerkin.magnetostatics.inductance_matrix on the
    same mesh, to 1e-10 of the largest entry."""
    from galerkin.magnetostatics import inductance_matrix
    if which == "wire":
        mesh = cases.wire_mesh(A, B, A, 2)
        arguments = _wire(mesh)
    else:
        mesh = cases.strips_mesh(0.1e-3, 0)
        arguments = dict(electrical_conductivity=cases.SIGMA, conductors={"a": "strip0", "b": "strip1"},
                         prescribed_magnetic_vector_potential={"box": 0.0})
    eddy = impedance_matrix(mesh, frequency=0.0, **arguments).inductance_per_length[0]
    static = inductance_matrix(mesh, relative_permeability=1.0, conductors=arguments["conductors"],
                               prescribed_magnetic_vector_potential=arguments["prescribed_magnetic_vector_potential"])
    assert np.max(np.abs(eddy - static)) <= 1e-10 * np.max(np.abs(static))


def test_e4_low_frequency_meets_direct_current():
    mesh = cases.wire_mesh(A, B, A, 2)
    f = cases.frequency_for(1e3 * A)
    both = impedance_matrix(mesh, frequency=[0.0, f], **_wire(mesh))
    r, l = both.resistance_per_length[:, 0, 0], both.inductance_per_length[:, 0, 0]
    assert abs(r[1] - r[0]) <= 1e-6 * r[0]
    assert abs(l[1] - l[0]) <= 1e-6 * l[0]


# -- criterion 5: high frequency (E5) -------------------------------------------------------

@pytest.mark.slow
def test_e5_resistance_slope_follows_the_closed_form():
    f1, f2 = cases.frequency_for(0.1 * A), cases.frequency_for(0.05 * A)
    mesh = cases.wire_mesh(A, B, 0.05 * A, 3)
    r = impedance_matrix(mesh, frequency=[f1, f2], **_wire(mesh)).resistance_per_length[:, 0, 0]
    exact = [cases.wire_impedance(A, B, f).real for f in (f1, f2)]
    slope = np.log(r[1] / r[0]) / np.log(f2 / f1)
    slope_exact = np.log(exact[1] / exact[0]) / np.log(f2 / f1)
    assert abs(slope - slope_exact) <= 5e-3
    assert abs(slope_exact - 0.5) < 0.02        # the sqrt(f) regime


# -- criterion 9: refusals ------------------------------------------------------------------

def _small():
    mesh = cases.coax_mesh(*COAX, 1e-3, 0)
    return mesh, _coax(mesh)


@pytest.mark.parametrize("change, error, match", [
    (dict(frequency=-1.0), ValueError, "frequency"),
    (dict(frequency=np.inf), ValueError, "frequency"),
    (dict(frequency=1e3 + 1j), ValueError, "frequency"),
    (dict(frequency="1 kHz"), TypeError, "SI numbers only"),
    (dict(electrical_conductivity=0.0), ValueError, "electrical_conductivity"),
    (dict(electrical_conductivity={"inner": 1.0, "air": 1.0, "outer_conductor": 1.0}), ValueError, "outside"),
    (dict(electrical_conductivity={"inner": 1.0, "air": 0.0, "outer_conductor": -1.0}), ValueError, "> 0"),
    (dict(relative_permeability=0.0), ValueError, "relative_permeability"),
    (dict(relative_permeability=1.0 + 0.1j), ValueError, "relative_permeability"),
    (dict(relative_permeability="1"), TypeError, "SI numbers only"),
    (dict(conductors={"a": "inner", "b": ["inner", "outer_conductor"]}, ground="b"), ValueError, "overlap"),
    (dict(conductors={"a": "nowhere", "b": "outer_conductor"}, ground="b"), ValueError, "regions"),
    (dict(conductors={"a": "inner", "b": "air"}, ground="b"), ValueError, "share nodes"),
    (dict(ground=None), ValueError, "a return path is required"),
    (dict(ground="air"), ValueError, "must name one of the conductors"),
    (dict(conductors={"inner": "inner"}, ground="inner"), ValueError, "at least one other"),
    (dict(prescribed_magnetic_vector_potential={"outer": 0.0}), ValueError, "not both"),
    (dict(ground=None, prescribed_magnetic_vector_potential={"outer": 1e-3}), ValueError, "flux walls only"),
    (dict(ground=None, prescribed_magnetic_vector_potential={"nowhere": 0.0}), ValueError, "not a tag"),
    (dict(ground=None, prescribed_magnetic_vector_potential={"outer": "0 Wb/m"}), TypeError, "SI numbers only"),
])
def test_invalid_input_is_refused(change, error, match):
    mesh, arguments = _small()
    arguments = dict(arguments, frequency=1e3)
    arguments.update(change)
    with pytest.raises(error, match=match):
        impedance_matrix(mesh, **arguments)


def test_return_current_must_balance():
    mesh, arguments = _small()
    with pytest.raises(ValueError, match="minus the sum"):
        solve_eddy_current(mesh, frequency=1e3, current={"inner": 1.0, "outer": -0.5}, **arguments)
    with pytest.raises(ValueError, match="unknown conductors"):
        solve_eddy_current(mesh, frequency=1e3, current={"nowhere": 1.0}, **arguments)
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_eddy_current(mesh, frequency=1e3, current={"inner": "1 A"}, **arguments)
    balanced = solve_eddy_current(mesh, frequency=1e3, current={"inner": 1.0, "outer": -1.0}, **arguments)
    omitted = solve_eddy_current(mesh, frequency=1e3, current={"inner": 1.0}, **arguments)
    np.testing.assert_array_equal(balanced.magnetic_vector_potential, omitted.magnetic_vector_potential)


def test_skin_free_mu_r_scales_the_internal_inductance_only():
    """At 0 Hz a wire of mu_r carries mu_r mu0/(8 pi) of internal inductance; the outside log term
    is unchanged (a consistency check of the region table, not a pre-registered criterion)."""
    mesh = cases.wire_mesh(A, B, A, 2)
    l1 = impedance_matrix(mesh, frequency=0.0, **_wire(mesh)).inductance_per_length[0, 0, 0]
    l50 = impedance_matrix(mesh, frequency=0.0, **_wire(mesh, relative_permeability={"wire": 50.0, "air": 1.0})
                           ).inductance_per_length[0, 0, 0]
    assert abs((l50 - l1) - 49 * mu_0 / (8 * np.pi)) <= 2e-3 * 49 * mu_0 / (8 * np.pi)
