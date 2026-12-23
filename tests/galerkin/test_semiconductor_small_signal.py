# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor small-signal analysis: the refusals of its inputs (gate S14 of its pre-registration).

The gates and thresholds were registered before the code; they are not changed here. Complex values are published
in exp(-i omega t), so the admittance is Y = G - i omega C and a capacitance is positive when Im Y_kk < 0.
"""
import numpy as np
import pytest
from scipy.constants import e

from galerkin.mesh import rectangle_mesh
from galerkin.semiconductor import solve_drift_diffusion

T = 300.0
SILICON_LIKE = dict(relative_permittivity=11.7, temperature=T, electron_mobility=0.14, hole_mobility=0.045)


@pytest.fixture
def bar():
    return rectangle_mesh(1e-6, 0.5e-6, 4, 2)


def _solve(mesh, **overrides):
    inputs = dict(intrinsic_carrier_concentration=1e16, donor_concentration=1e22,
                  ohmic_contacts={"left": 0.0, "right": 0.0}, **SILICON_LIKE)
    inputs.update(overrides)
    return solve_drift_diffusion(mesh, **inputs)


# ---- S14: refusals ----------------------------------------------------------------------------------------

@pytest.mark.parametrize("frequencies, pattern", [
    (0.0, "frequencies must be positive"),
    (-1e6, "frequencies must be positive"),
    ([1e6, 0.0], "frequencies must be positive"),
    (np.nan, "finite real scalar"),
    (np.inf, "finite real scalar"),
    ([1e6, np.inf], "finite real scalar"),
    ([], "nonempty 1D sequence"),
    ([[1e6]], "nonempty 1D sequence"),
])
def test_s14_frequencies_must_be_positive_and_finite(bar, frequencies, pattern):
    with pytest.raises(ValueError, match=pattern):
        _solve(bar, frequencies=frequencies)


@pytest.mark.parametrize("contacts, pattern", [
    (["nowhere"], r"\['nowhere'\] are not contacts; the contacts are \['left', 'right'\]"),
    (["left", "left"], "listed twice"),
    ([], "nonempty sequence of contact tags"),
    ("left", "nonempty sequence of contact tags"),
])
def test_s14_unknown_or_repeated_small_signal_contacts_are_refused(bar, contacts, pattern):
    with pytest.raises(ValueError, match=pattern):
        _solve(bar, frequencies=1e6, small_signal_contacts=contacts)


def test_s14_small_signal_contacts_need_frequencies(bar):
    with pytest.raises(ValueError, match="small_signal_contacts needs frequencies"):
        _solve(bar, small_signal_contacts=["left"])


def test_s14_text_frequencies_raise_type_error(bar):
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(bar, frequencies="1 MHz")
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(bar, frequencies=[1e6, "2 MHz"])


def test_s14_live_frequencies_raise_type_error(bar):
    import torch
    with pytest.raises(TypeError, match="would cut the derivative"):
        _solve(bar, frequencies=torch.tensor(1e6, dtype=torch.float64, requires_grad=True))


def test_without_frequencies_the_steady_solve_is_unchanged(bar):
    """No frequencies: the same steady result as before the small-signal inputs existed (no analysis runs)."""
    result = _solve(bar, ohmic_contacts={"left": 0.1, "right": 0.0})[0]
    n0 = 1e22 / 2 + np.hypot(1e22 / 2, 1e16)
    expected = e * (0.14 * n0 + 0.045 * 1e32 / n0) * 0.1 * 0.5e-6 / 1e-6
    assert result.inward_current_per_depth["left"] == pytest.approx(expected, rel=1e-10, abs=0.0)


# ---- shared cases -----------------------------------------------------------------------------------------

from scipy.constants import epsilon_0, k  # noqa: E402

from test_semiconductor import partial_contact_diode  # noqa: E402

from galerkin import _drift_diffusion as dd  # noqa: E402
from galerkin.mesh import Mesh, layered_rectangle_mesh  # noqa: E402

VT = k * T / e


def rounding_ok(value, scale, bound):
    """|value| within ``bound`` plus its rounding scale (S2: the sums are exact up to rounding)."""
    return abs(value) <= bound + abs(scale)


def pn_strip(n_doping, ni, *, length, divisions, height, **kwargs):
    mesh = layered_rectangle_mesh([length / 2, length], height, [divisions // 2, divisions // 2], 1,
                                  region_names=["p", "n"])
    sweep = solve_drift_diffusion(
        mesh, intrinsic_carrier_concentration=ni, donor_concentration={"p": 0.0, "n": n_doping},
        acceptor_concentration={"p": n_doping, "n": 0.0}, **{**SILICON_LIKE, **kwargs})
    return mesh, sweep


def depletion_capacitance(n_doping, ni, reverse, height):
    """sqrt(e eps N / (4 (V_bi + V_R - 2 V_T))) per area of the symmetric abrupt junction, times the height."""
    built_in = 2 * VT * np.arcsinh(n_doping / (2 * ni))
    return np.sqrt(e * 11.7 * epsilon_0 * n_doping / (4 * (built_in + reverse - 2 * VT))) * height


# ---- S1, S2, S12: the uniform bar -------------------------------------------------------------------------

@pytest.mark.parametrize("volts", [0.01, 1.0])
def test_s1_s2_s12_the_bar_is_an_exact_rc(volts):
    """Y = (sigma - i omega eps) H / L on the mesh, its corner at sigma / (2 pi eps); rows and columns sum to 0."""
    length, height, donors, ni = 10e-6, 1e-6, 1e22, 1e16
    n0 = donors / 2 + np.hypot(donors / 2, ni)
    sigma = e * (0.14 * n0 + 0.045 * ni * ni / n0)
    eps = 11.7 * epsilon_0
    f_d = sigma / eps / (2 * np.pi)
    frequencies = [1e-3 * f_d, f_d, 1e3 * f_d]
    sweep = solve_drift_diffusion(rectangle_mesh(length, height, 20, 4), intrinsic_carrier_concentration=ni,
                                  donor_concentration=donors, ohmic_contacts={"left": volts, "right": 0.0},
                                  frequencies=frequencies, **SILICON_LIKE)
    ss = sweep[0].small_signal
    assert ss.contacts == ss.driven_contacts == ("left", "right")
    Y, scale = ss.admittance_per_depth, ss.admittance_rounding_scale_per_depth
    for f, y, sc in zip(frequencies, Y, scale):
        exact = (sigma - 2j * np.pi * f * eps) * height / length
        biggest = np.max(np.abs(y))
        assert abs(y[0, 0] - exact) <= 1e-10 * abs(exact), (f, abs(y[0, 0] / exact - 1))
        assert y[0, 0].imag < 0 and ss.capacitance_per_depth[0, 0, 0] > 0           # S12
        for j in range(2):                                                          # S2
            assert rounding_ok(y[:, j].sum(), sc[:, j].sum(), 1e-12 * biggest)
            assert rounding_ok(y[j, :].sum(), sc[j, :].sum(), 1e-12 * biggest)
    assert ss.quasi_static_capacitance_per_depth[0, 0] == pytest.approx(eps * height / length, rel=1e-6)
    assert ss.corner_frequency == ss.corner_frequencies == ss.corner_count == ()
    assert ss.quasi_static_conductance_per_depth[0, 0] == pytest.approx(sigma * height / length, rel=1e-10)


def test_s1_the_bar_s_corner_frequency_is_sigma_over_2_pi_eps():
    length, height, donors, ni = 10e-6, 1e-6, 1e22, 1e16
    n0 = donors / 2 + np.hypot(donors / 2, ni)
    sigma = e * (0.14 * n0 + 0.045 * ni * ni / n0)
    sweep = solve_drift_diffusion(rectangle_mesh(length, height, 20, 4), intrinsic_carrier_concentration=ni,
                                  donor_concentration=donors, ohmic_contacts={"left": 0.01, "right": 0.0},
                                  frequencies=[1e6], small_signal_contacts=["left"], find_corner_frequency=True,
                                  **SILICON_LIKE)
    ss = sweep[0].small_signal
    assert ss.corner_count == (1,)
    assert abs(ss.corner_frequency[0] / (sigma / (2 * np.pi * 11.7 * epsilon_0)) - 1) <= 1e-8


def test_s14_find_corner_frequency_needs_frequencies_and_a_bool(bar):
    with pytest.raises(ValueError, match="find_corner_frequency needs frequencies"):
        _solve(bar, find_corner_frequency=True)
    with pytest.raises(TypeError, match="True or False"):
        _solve(bar, frequencies=1e6, find_corner_frequency=1)


# ---- S3: reciprocity, passivity and Foster monotonicity at equilibrium ------------------------------------

def three_contact_diode():
    """G5's diode with a third ohmic contact on the left edge, 0.5 um to 1.0 um above the bottom (p side)."""
    mesh, inputs = partial_contact_diode()
    left = mesh.boundary["left"]
    y = mesh.nodes[left, 1]
    boundary = dict(mesh.boundary, side=left[(y >= 0.5e-6 - 1e-15) & (y <= 1.0e-6 + 1e-15)])
    return Mesh(mesh.nodes, mesh.triangles, boundary, mesh.boundary_edges), inputs


def test_s3_at_equilibrium_the_admittance_is_reciprocal_passive_and_foster():
    mesh, inputs = three_contact_diode()
    omegas = np.logspace(2, 14, 15)
    sweep = solve_drift_diffusion(mesh, ohmic_contacts={"bottom": 0.0, "cathode": 0.0, "side": 0.0},
                                  frequencies=list(omegas / (2 * np.pi)), **inputs)
    ss = sweep[0].small_signal
    Y, scale = ss.admittance_per_depth, ss.admittance_rounding_scale_per_depth
    skipped = []
    for y, sc in zip(Y, scale):
        biggest = np.max(np.abs(y))
        below = np.abs(y) < np.abs(sc)                               # amendment 1, item 7
        off = ~np.eye(3, dtype=bool)
        skipped.append(int(np.sum(below)))
        assert np.sum(below & off) <= np.sum(off) / 2, "S3 not decidable at this frequency"
        pair = ~(below | below.T)
        assert np.all(np.abs(y - y.T)[pair] <= 1e-10 * biggest)
        assert np.linalg.eigvalsh((y + y.conj().T) / 2).min() >= -1e-12 * biggest - np.max(np.abs(sc))
    print("S3 entries below their rounding scale, per frequency:", skipped)
    for k in range(3):
        g, c = Y[:, k, k].real, -Y[:, k, k].imag / omegas
        g_scale, c_scale = scale[:, k, k].real, scale[:, k, k].imag / omegas
        assert np.all(np.diff(g) >= -(g_scale[1:] + g_scale[:-1])), k             # Re Y_kk does not decrease
        assert np.all(np.diff(c) <= c_scale[1:] + c_scale[:-1]), k                  # C_kk does not increase


# ---- S6: the short diode without recombination ------------------------------------------------------------

def test_s6_the_short_diode_follows_kw_coth_kw():
    """Symmetric 1e23, ni 1e18, mu 0.1 for both carriers, 100 um sides, 0.4 V, no SRH; the 1 um either side of
    the junction is meshed at 1 nm. After de-embedding R_s = sum l / (e mu N), Re Y / Re Y(0) follows
    Re[kW coth kW] with k = sqrt(-i omega / D) and W the side minus half the depletion width."""
    n_doping, ni, mu, side, volts, height = 1e23, 1e18, 0.1, 100e-6, 0.4, 1e-8
    diffusivity = mu * VT
    mesh = layered_rectangle_mesh([side - 1e-6, side, side + 1e-6, 2 * side], height, [400, 1000, 1000, 400], 1,
                                  region_names=["pc", "pj", "nj", "nc"])
    built_in = 2 * VT * np.arcsinh(n_doping / (2 * ni))
    width = side - np.sqrt(2 * 11.7 * epsilon_0 * (built_in - volts) / e * (2 / n_doping)) / 2
    x = np.array([0.1, 1.0, 10.0])
    omega = x * diffusivity / width ** 2
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity=11.7, temperature=T, electron_mobility=mu, hole_mobility=mu,
        intrinsic_carrier_concentration=ni, donor_concentration=lambda xs, ys: np.where(xs > side, n_doping, 0.0),
        acceptor_concentration=lambda xs, ys: np.where(xs <= side, n_doping, 0.0),
        ohmic_contacts={"left": volts, "right": 0.0}, frequencies=list(omega / (2 * np.pi)),
        small_signal_contacts=["left"])
    ss = sweep[0].small_signal
    series = 2 * width / (e * mu * n_doping * height)
    g0 = 1 / (1 / ss.quasi_static_conductance_per_depth[0, 0] - series)
    closed_g0 = 2 * e * diffusivity * ni ** 2 * np.exp(volts / VT) / (n_doping * VT * width) * height
    assert abs(g0 / closed_g0 - 1) <= 1e-2
    y = 1 / (1 / ss.admittance_per_depth[:, 0, 0] - series)
    kw = np.sqrt(-1j * omega / diffusivity) * width
    closed = closed_g0 * kw / np.tanh(kw)
    assert np.all(np.abs(y.real / g0 / (kw / np.tanh(kw)).real - 1) <= 5e-3)
    measured, expected = y.imag / omega, closed.imag / omega
    for a, b in ((0, 1), (1, 2)):
        assert abs((measured[a] - measured[b]) / (expected[a] - expected[b]) - 1) <= 1e-2


# ---- S7: the long diode with a layer without recombination ------------------------------------------------

def test_s7_the_long_diode_follows_the_layered_closed_form():
    """G3's layout with far layers of 10 L, 0.3 V. Each side: a mid layer without SRH of length d (to the depletion
    edge), then a recombining layer, y_0 = k (y_far + k tanh kd) / (k + y_far tanh kd), y_far = q coth(q W_far)."""
    n_doping, ni, mu, tau, height, volts = 1e23, 1e18, 0.1, 1e-6, 1e-6, 0.3
    diffusivity = mu * VT
    far, middle = 10 * np.sqrt(diffusivity * tau), 0.2e-6
    mesh = layered_rectangle_mesh([far, far + middle, far + 2 * middle, 2 * far + 2 * middle], height,
                                  [300, 100, 100, 300], 1, region_names=["p_far", "p_mid", "n_mid", "n_far"])
    omega = np.array([0.1, 1.0, 10.0]) / tau
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity=11.7, temperature=T, intrinsic_carrier_concentration=ni,
        electron_mobility=mu, hole_mobility=mu,
        donor_concentration={"p_far": 0.0, "p_mid": 0.0, "n_mid": n_doping, "n_far": n_doping},
        acceptor_concentration={"p_far": n_doping, "p_mid": n_doping, "n_mid": 0.0, "n_far": 0.0},
        electron_lifetime={"p_far": tau, "n_far": tau}, hole_lifetime={"p_far": tau, "n_far": tau},
        ohmic_contacts={"left": volts, "right": 0.0}, frequencies=list(omega / (2 * np.pi)),
        small_signal_contacts=["left"])
    ss = sweep[0].small_signal
    built_in = 2 * VT * np.arcsinh(n_doping / (2 * ni))
    d = middle - np.sqrt(2 * 11.7 * epsilon_0 * (built_in - volts) / e * (2 / n_doping)) / 2

    def layered(w):
        q = np.sqrt((1 - 1j * w * tau) / (diffusivity * tau))
        y_far = q / np.tanh(q * far)
        if w == 0:
            return y_far / (1 + y_far * d)
        kk = np.sqrt(-1j * w / diffusivity)
        return kk * (y_far + kk * np.tanh(kk * d)) / (kk + y_far * np.tanh(kk * d))

    prefactor = 2 * e * diffusivity * ni ** 2 / n_doping / VT * np.exp(volts / VT) * height
    series = 2 * (far + d) / (e * mu * n_doping * height)
    g0 = 1 / (1 / ss.quasi_static_conductance_per_depth[0, 0] - series)
    assert abs(g0 / (prefactor * layered(0.0).real) - 1) <= 1e-2
    y = 1 / (1 / ss.admittance_per_depth[:, 0, 0] - series)
    ratio = np.array([layered(w) for w in omega]) / layered(0.0)
    assert np.all(np.abs(y.real / g0 / ratio.real - 1) <= 5e-3)
    measured, expected = y.imag / omega, (prefactor * layered(0.0) * ratio).imag / omega
    for a, b in ((0, 1), (1, 2)):
        assert abs((measured[a] - measured[b]) / (expected[a] - expected[b]) - 1) <= 1e-2


# ---- S4b, S4d, S12 on the reverse-biased junction -----------------------------------------------------------

@pytest.mark.slow
def test_s4b_s4d_the_depletion_capacitance_is_the_derivative_of_one_side_s_charge():
    """Slow (about 2 minutes): the ramp to 20 V reverse."""
    n_doping, ni, length, height, dv = 1e23, 1e16, 4e-6, 1e-8, 1e-3
    reverses = (1.0, 5.0, 20.0)
    biases = [v for r in reverses for v in (-r + dv, -r, -r - dv)]
    mesh, sweep = pn_strip(n_doping, ni, length=length, divisions=400, height=height,
                           ohmic_contacts={"left": biases, "right": 0.0}, bias_step=1.0, frequencies=[1e3])
    geometry = dd.box_geometry(mesh.nodes, mesh.triangles)
    p_side = mesh.regions == mesh.region_names.index("p")
    volume = np.bincount(mesh.triangles[p_side].ravel(), geometry.piece_volume[p_side].ravel(),
                         minlength=len(mesh.nodes))
    charge = [e * np.sum(volume * (r.hole_concentration - r.electron_concentration - n_doping)) for r in sweep]
    for k, reverse in enumerate(reverses):
        ss = sweep[3 * k + 1].small_signal
        c0 = ss.quasi_static_capacitance_per_depth[0, 0]
        assert abs(c0 / ((charge[3 * k] - charge[3 * k + 2]) / (2 * dv)) - 1) <= 1e-5, reverse         # S4d
        assert abs(ss.capacitance_per_depth[0, 0, 0] - c0) <= 1e-6 * c0, reverse                      # S4b
        assert ss.admittance_per_depth[0, 0, 0].imag < 0                                               # S12
