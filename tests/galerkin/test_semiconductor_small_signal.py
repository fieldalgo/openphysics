# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor small-signal analysis: the refusals of its inputs (gate S14 of its pre-registration).

The gates and thresholds were registered before the code; they are not changed here. Complex values are published
in exp(-i omega t), so the admittance is Y = G - i omega C and a capacitance is positive when Im Y_kk < 0.
"""
import functools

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
    (0.0, "frequency must be positive"),
    (-1e6, "frequency must be positive"),
    ([1e6, 0.0], "frequency must be positive"),
    (np.nan, "finite real scalar"),
    (np.inf, "finite real scalar"),
    ([1e6, np.inf], "finite real scalar"),
    ([], "nonempty 1D sequence"),
    ([[1e6]], "nonempty 1D sequence"),
])
def test_s14_frequencies_must_be_positive_and_finite(bar, frequencies, pattern):
    with pytest.raises(ValueError, match=pattern):
        _solve(bar, frequency=frequencies)


@pytest.mark.parametrize("contacts, pattern", [
    (["nowhere"], r"\['nowhere'\] are not contacts; the contacts are \['left', 'right'\]"),
    (["left", "left"], "listed twice"),
    ([], "nonempty sequence of contact tags"),
    ("left", "nonempty sequence of contact tags"),
])
def test_s14_unknown_or_repeated_small_signal_contacts_are_refused(bar, contacts, pattern):
    with pytest.raises(ValueError, match=pattern):
        _solve(bar, frequency=1e6, small_signal_contacts=contacts)


def test_s14_small_signal_contacts_need_frequencies(bar):
    with pytest.raises(ValueError, match="small_signal_contacts needs frequency"):
        _solve(bar, small_signal_contacts=["left"])


def test_s14_text_frequencies_raise_type_error(bar):
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(bar, frequency="1 MHz")
    with pytest.raises(TypeError, match="SI numbers only"):
        _solve(bar, frequency=[1e6, "2 MHz"])


def test_s14_live_frequencies_raise_type_error(bar):
    import torch
    with pytest.raises(TypeError, match="would cut the derivative"):
        _solve(bar, frequency=torch.tensor(1e6, dtype=torch.float64, requires_grad=True))


def test_without_frequencies_the_steady_solve_is_unchanged(bar):
    """No frequencies: the same steady result as before the small-signal inputs existed (no analysis runs)."""
    result = _solve(bar, ohmic_contacts={"left": 0.1, "right": 0.0})[0]
    n0 = 1e22 / 2 + np.hypot(1e22 / 2, 1e16)
    expected = e * (0.14 * n0 + 0.045 * 1e32 / n0) * 0.1 * 0.5e-6 / 1e-6
    assert result.inward_current_per_depth["left"] == pytest.approx(expected, rel=1e-10, abs=0.0)


# ---- shared cases -----------------------------------------------------------------------------------------

from scipy.constants import epsilon_0, k  # noqa: E402

from test_semiconductor import mos_solve, mos_surface_potential_exact, partial_contact_diode  # noqa: E402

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
                                  frequency=frequencies, **SILICON_LIKE)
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
    w, w_scale = ss.weighted_admittance_per_depth, ss.weighted_admittance_rounding_scale_per_depth   # S11
    assert np.all(np.abs(w - Y) <= np.maximum(np.abs(scale), w_scale))
    assert ss.quasi_static_capacitance_per_depth[0, 0] == pytest.approx(eps * height / length, rel=1e-6)
    assert ss.corner_frequency == ss.corner_frequencies == ss.corner_count == ()
    assert ss.quasi_static_conductance_per_depth[0, 0] == pytest.approx(sigma * height / length, rel=1e-10)


def test_s1_the_bar_s_corner_frequency_is_sigma_over_2_pi_eps():
    length, height, donors, ni = 10e-6, 1e-6, 1e22, 1e16
    n0 = donors / 2 + np.hypot(donors / 2, ni)
    sigma = e * (0.14 * n0 + 0.045 * ni * ni / n0)
    sweep = solve_drift_diffusion(rectangle_mesh(length, height, 20, 4), intrinsic_carrier_concentration=ni,
                                  donor_concentration=donors, ohmic_contacts={"left": 0.01, "right": 0.0},
                                  frequency=[1e6], small_signal_contacts=["left"], find_corner_frequency=True,
                                  **SILICON_LIKE)
    ss = sweep[0].small_signal
    assert ss.corner_count == (1,)
    assert abs(ss.corner_frequency[0] / (sigma / (2 * np.pi * 11.7 * epsilon_0)) - 1) <= 1e-8


def test_s14_find_corner_frequency_needs_frequencies_and_a_bool(bar):
    with pytest.raises(ValueError, match="find_corner_frequency needs frequency"):
        _solve(bar, find_corner_frequency=True)
    with pytest.raises(TypeError, match="True or False"):
        _solve(bar, frequency=1e6, find_corner_frequency=1)


# ---- S3: reciprocity, passivity and Foster monotonicity at equilibrium ------------------------------------

def three_contact_diode():
    """G5's diode with a third ohmic contact on the left edge, 0.5 um to 1.0 um above the bottom (p side)."""
    mesh, inputs = partial_contact_diode()
    left = mesh.boundary["left"]
    y = mesh.nodes[left, 1]
    boundary = dict(mesh.boundary, side=left[(y >= 0.5e-6 - 1e-15) & (y <= 1.0e-6 + 1e-15)])
    return Mesh(mesh.nodes, mesh.triangles, boundary, mesh.boundary_edges), inputs


def s3_symmetric(y, sc):
    """Amendment 2, item 6: every pair judged against its own entry, real and imaginary parts apart, plus the two
    entries' rounding scales (entries under their scale skipped, amendment 1 item 7)."""
    n = y.shape[0]
    for k in range(n):
        for j in range(k + 1, n):
            for part in (np.real, np.imag):
                a, b, sa, sb = part(y[k, j]), part(y[j, k]), part(sc[k, j]), part(sc[j, k])
                if abs(a) < sa or abs(b) < sb:
                    continue
                if abs(a - b) > 1e-10 * abs(a) + sa + sb:
                    return False
    return True


def test_s3_at_equilibrium_the_admittance_is_reciprocal_passive_and_foster():
    """G5's diode with a third ohmic contact on the left side, 0.5 to 1.0 um above the bottom (p substrate), at
    0 V and 15 frequencies from 1e2 to 1e14 rad/s."""
    mesh, inputs = three_contact_diode()
    omegas = np.logspace(2, 14, 15)
    sweep = solve_drift_diffusion(mesh, ohmic_contacts={"bottom": 0.0, "cathode": 0.0, "side": 0.0},
                                  frequency=list(omegas / (2 * np.pi)), **inputs)
    ss = sweep[0].small_signal
    Y, scale = ss.admittance_per_depth, ss.admittance_rounding_scale_per_depth
    skipped = []
    for y, sc in zip(Y, scale):
        biggest = np.max(np.abs(y))
        below = np.abs(y) < np.abs(sc)                               # amendment 1, item 7
        off = ~np.eye(3, dtype=bool)
        skipped.append(int(np.sum(below)))
        assert np.sum(below & off) <= np.sum(off) / 2, "S3 not decidable at this frequency"
        assert s3_symmetric(y, sc)
        assert np.linalg.eigvalsh((y + y.conj().T) / 2).min() >= -1e-12 * biggest - np.max(np.abs(sc))
    print("S3 entries below their rounding scale, per frequency:", skipped)
    worst = np.max(np.abs(ss.weighted_admittance_per_depth - Y)                      # S11
                   / np.maximum(np.abs(scale), ss.weighted_admittance_rounding_scale_per_depth))
    print("S11: largest |weighted - Y| / rounding scale:", worst)
    assert worst <= 1.0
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
        ohmic_contacts={"left": volts, "right": 0.0}, frequency=list(omega / (2 * np.pi)),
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

def s7_errors():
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
        ohmic_contacts={"left": volts, "right": 0.0}, frequency=list(omega / (2 * np.pi)),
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
    y = 1 / (1 / ss.admittance_per_depth[:, 0, 0] - series)
    ratio = np.array([layered(w) for w in omega]) / layered(0.0)
    measured, expected = y.imag / omega, (prefactor * layered(0.0) * ratio).imag / omega
    return (abs(g0 / (prefactor * layered(0.0).real) - 1), float(np.max(np.abs(y.real / g0 / ratio.real - 1))),
            max(abs((measured[a] - measured[b]) / (expected[a] - expected[b]) - 1) for a, b in ((0, 1), (1, 2))))


def test_s7_the_long_diode_follows_the_layered_closed_form():
    g0_error, real_error, imaginary_error = s7_errors()
    assert g0_error <= 1e-2 and real_error <= 5e-3 and imaginary_error <= 1e-2



# ---- S4c, S8, S9a, S9b: the MOS capacitor ----------------------------------------------------------------

def mos_capacitance(gate, phi_ms, eps_oxide, n_a=1e23, ni=1e16, oxide=10e-9, height=1e-8):
    """(1/C_ox + 1/C_s)^-1 per depth, C_s = sqrt(eps e / (2 V_T)) |g'(u)| / sqrt(g(u)) from the first integral."""
    half = -n_a / 2
    n0 = ni * ni / (np.hypot(half, ni) - half)
    p0 = ni * ni / n0
    u = (mos_surface_potential_exact(gate, phi_ms, eps_oxide) - VT * np.arcsinh(-n_a / (2 * ni))) / VT
    g = p0 * (np.exp(-u) + u - 1) + n0 * (np.exp(u) - u - 1)
    slope = p0 * (1 - np.exp(-u)) + n0 * (np.exp(u) - 1)
    c_s = np.sqrt(11.7 * epsilon_0 * e / (2 * VT)) * abs(slope) / np.sqrt(g)
    return height / (oxide / (eps_oxide * epsilon_0) + 1 / c_s)


#: S8, registered, not met on the finest of three levels, with the error falling as h^2: strong accumulation
#: (-1 V) and the onset of inversion with phi_ms -0.9 V need finer interface cells, as G10 at -1 V
S8_NOT_MET = {(3.9, 0.0, -1.0): 1.0025e-3, (11.7, 0.0, -1.0): 6.55e-3, (3.9, -0.9, 0.0): 2.26e-3}
#: S8, registered, not met and not falling: 11.7 / -0.9 at 0 V (effective gate 0.9 V, nearest strong inversion),
#: -1.3e-2, 1.3e-2, 9.8e-3 on the three levels; only the bound is checked
S8_NOT_FALLING = {(11.7, -0.9, 0.0): 2e-2}
G10_GATES = [(3.9, 0.0, (-1.0, 0.0, 0.5)), (3.9, -0.9, (-1.0, 0.0)), (11.7, 0.0, (-1.0, 0.0, 0.5)), (11.7, -0.9, (0.0,))]


@pytest.mark.parametrize("eps_oxide, phi_ms, gates", G10_GATES)
def test_s8_the_low_frequency_mos_capacitance_against_the_first_integral(eps_oxide, phi_ms, gates):
    errors = []
    for level in (1, 2, 4):
        _, sweep, _ = mos_solve(level, list(gates), phi_ms, eps_oxide, frequency=[1e8 / (2 * np.pi)])
        row = []
        for gate, result in zip(gates, sweep):
            ss = result.small_signal
            k = ss.contacts.index("left")
            row.append(ss.quasi_static_capacitance_per_depth[k, k] / mos_capacitance(gate, phi_ms, eps_oxide) - 1)
        errors.append(row)
    for gate, (e1, e2, e4) in zip(gates, np.array(errors).T):
        print(f"S8 {eps_oxide}/{phi_ms} at {gate} V: {e1:.3g}, {e2:.3g}, {e4:.3g}")
        if (eps_oxide, phi_ms, gate) in S8_NOT_MET:                    # recorded, not asserted at the gate
            assert e4 == pytest.approx(S8_NOT_MET[(eps_oxide, phi_ms, gate)], rel=2e-2)
            assert abs(e4) < abs(e2) < abs(e1)
        elif (eps_oxide, phi_ms, gate) in S8_NOT_FALLING:
            assert abs(e4) <= S8_NOT_FALLING[(eps_oxide, phi_ms, gate)]
        else:
            assert abs(e4) <= 1e-3 and abs(e4) <= abs(e1)


def test_s4c_s9a_s9b_the_gate_capacitance_derivative_and_the_high_frequency_plateau():
    """eps_ox 3.9, phi_ms 0 at -1, 0 and 0.5 V on the finest level: C_gg(0) against the central difference of the
    gate charge eps_ox (V_g - phi_ms - psi_s) / t_ox (S4c, accumulation and depletion; weak inversion recorded);
    the plateau C(1e7) / C(1e9) (S9a) and C(1e8) / C(0) in accumulation and depletion (S9b), omega in rad/s."""
    dv, gates = 1e-4, (-1.0, 0.0, 0.5)
    omegas = np.array([1e7, 1e8, 1e9])
    _, sweep, interface = mos_solve(4, [v for g in gates for v in (g - dv, g, g + dv)], 0.0, 3.9,
                                    frequency=list(omegas / (2 * np.pi)))
    for i, gate in enumerate(gates):
        charge = [3.9 * epsilon_0 * 1e-8 * (r.electrode_potential["left"] - r.electric_potential[interface].mean())
                  / 10e-9 for r in (sweep[3 * i], sweep[3 * i + 2])]
        ss = sweep[3 * i + 1].small_signal
        k = ss.contacts.index("left")
        c0, c = ss.quasi_static_capacitance_per_depth[k, k], ss.capacitance_per_depth[:, k, k]
        assert abs(c0 / ((charge[1] - charge[0]) / (2 * dv)) - 1) <= 1e-5, gate                       # S4c
        assert abs(c[0] / c[2] - 1) <= 1e-4, gate                                                     # S9a
        if gate < 0.5:
            assert abs(c[1] / c0 - 1) <= 1e-4, gate                                                   # S9b


# ---- S4a: the long diode's conductance against the derivative of its DC current ---------------------------

def test_s4a_the_conductance_is_the_derivative_of_the_dc_current():
    """G3's long diode. 0.2 and 0.3 V: central differences with dV = 1e-4 V, within 1e-5. -1 V was removed by
    amendment 2 (post hoc): the current changes by 1.3e-7 of itself over 2e-4 V, so the gate cannot be decided in
    double precision; S4d covers reverse bias."""
    n_doping, ni, mu, tau, height = 1e23, 1e18, 0.1, 1e-6, 1e-6
    diffusion_length = np.sqrt(mu * VT * tau)
    far, middle = 21 * diffusion_length, 0.2e-6
    mesh = layered_rectangle_mesh([far, far + middle, far + 2 * middle, 2 * far + 2 * middle], height,
                                  [300, 100, 100, 300], 1, region_names=["p_far", "p_mid", "n_mid", "n_far"])
    steps = {0.2: (1e-4,), 0.3: (1e-4,)}
    biases = [v for volts, ds in steps.items() for d in ds for v in (volts - d, volts + d)] + list(steps)
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity=11.7, temperature=T, intrinsic_carrier_concentration=ni,
        electron_mobility=mu, hole_mobility=mu,
        donor_concentration={"p_far": 0.0, "p_mid": 0.0, "n_mid": n_doping, "n_far": n_doping},
        acceptor_concentration={"p_far": n_doping, "p_mid": n_doping, "n_mid": 0.0, "n_far": 0.0},
        electron_lifetime={"p_far": tau, "n_far": tau}, hole_lifetime={"p_far": tau, "n_far": tau},
        ohmic_contacts={"left": biases, "right": 0.0}, frequency=[1e-3])
    at = {round(r.electrode_potential["left"], 12): r for r in sweep}

    def current(v):
        return at[round(v, 12)].inward_current_per_depth["left"]

    for volts, ds in steps.items():
        g0 = at[round(volts, 12)].small_signal.quasi_static_conductance_per_depth[0, 0]
        slopes = [(current(volts + d) - current(volts - d)) / (2 * d) for d in ds]
        reference = slopes[0]
        print(f"S4a at {volts} V: {g0 / reference - 1:.3g}")
        assert abs(g0 / reference - 1) <= 1e-5, volts


# ---- S4b, S4d, S12 on the reverse-biased junction -----------------------------------------------------------

@pytest.mark.slow
def test_s4b_s4d_the_depletion_capacitance_is_the_derivative_of_one_side_s_charge():
    """Slow (about 2 minutes): the ramp to 20 V reverse."""
    n_doping, ni, length, height, dv = 1e23, 1e16, 4e-6, 1e-8, 1e-3
    reverses = (1.0, 5.0, 20.0)
    biases = [v for r in reverses for v in (-r + dv, -r, -r - dv)]
    mesh, sweep = pn_strip(n_doping, ni, length=length, divisions=400, height=height,
                           ohmic_contacts={"left": biases, "right": 0.0}, bias_step=1.0, frequency=[1e3])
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


# ---- SJ1–SJ8: injections, each must fail its gate --------------------------------------------------------

from galerkin import _small_signal as ss_module  # noqa: E402
from galerkin.core.sparse import CooMatrix  # noqa: E402


def bar_admittance(volts=0.01):
    length, height, donors, ni = 10e-6, 1e-6, 1e22, 1e16
    n0 = donors / 2 + np.hypot(donors / 2, ni)
    sigma = e * (0.14 * n0 + 0.045 * ni * ni / n0)
    f = sigma / (11.7 * epsilon_0) / (2 * np.pi)
    sweep = solve_drift_diffusion(rectangle_mesh(length, height, 20, 4), intrinsic_carrier_concentration=ni,
                                  donor_concentration=donors, ohmic_contacts={"left": volts, "right": 0.0},
                                  frequency=[f], **SILICON_LIKE)
    ss = sweep[0].small_signal
    exact = (sigma - 2j * np.pi * f * 11.7 * epsilon_0) * height / length
    y = ss.admittance_per_depth[0]
    return abs(y[0, 0] / exact - 1), abs(y[:, 0].sum()) / np.max(np.abs(y)), ss


def s1_s2_fail(volts=0.01):
    error, column_sum, _ = bar_admittance(volts)
    return error > 1e-10 or column_sum > 1e-12


def s3_fails():
    mesh, inputs = three_contact_diode()
    sweep = solve_drift_diffusion(mesh, ohmic_contacts={"bottom": 0.0, "cathode": 0.0, "side": 0.0},
                                  frequency=[1e8 / (2 * np.pi), 1e10 / (2 * np.pi)], **inputs)
    y = sweep[0].small_signal.admittance_per_depth
    return any(np.max(np.abs(m - m.T)) > 1e-10 * np.max(np.abs(m)) or np.abs(m.sum(axis=0)).max() > 1e-10 * np.max(np.abs(m))
               for m in y)


def s4c_fails():
    dv = 1e-4
    _, sweep, interface = mos_solve(1, [-dv, 0.0, dv], 0.0, 3.9, frequency=[1e8 / (2 * np.pi)])
    charge = [3.9 * epsilon_0 * 1e-8 * (r.electrode_potential["left"] - r.electric_potential[interface].mean())
              / 10e-9 for r in (sweep[0], sweep[2])]
    ss = sweep[1].small_signal
    k = ss.contacts.index("left")
    return abs(ss.quasi_static_capacitance_per_depth[k, k] / ((charge[1] - charge[0]) / (2 * dv)) - 1) > 1e-5


def test_sj1_storage_without_its_psi_columns_fails_s2_s3_s4c(monkeypatch):
    original = ss_module.storage

    def without_psi(problem, state):
        m = original(problem, state)
        keep = m.cols >= problem.N
        return CooMatrix(m.rows[keep], m.cols[keep], m.values[keep], m.shape)

    monkeypatch.setattr(ss_module, "storage", without_psi)
    assert s3_fails()
    # registered, not met: SJ1 was to fail S4c too, but a gate's C_gg(0) = Q(x0) does not involve the storage
    assert not s4c_fails()


def test_sj2_without_the_displacement_current_s1_fails(monkeypatch):
    original = ss_module.Linearisation.terminal

    def conduction_only(self, x, s):
        return original(self, x, 0.0 * s)

    monkeypatch.setattr(ss_module.Linearisation, "terminal", conduction_only)
    assert s1_s2_fail()


def test_sj3_storage_with_barycentric_volumes_fails_s2_or_s3(monkeypatch):
    original = ss_module.storage

    def barycentric(problem, state):
        m = original(problem, state)
        tri, nodes = problem.d.triangles, problem.d.nodes
        p = nodes[tri]
        a = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                         - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
        area = np.zeros(problem.N)
        np.add.at(area, tri.ravel(), np.repeat(a / 3, 3))
        s = problem.s
        ratio = np.ones(m.shape[0])
        ratio[problem.N:problem.N + problem.Ns] = area[s] / problem.vol[s]
        ratio[problem.N + problem.Ns:] = area[s] / problem.vol[s]
        return CooMatrix(m.rows, m.cols, m.values * ratio[m.rows], m.shape)

    monkeypatch.setattr(ss_module, "storage", barycentric)
    # on uniform structured meshes the barycentric and box volumes agree at interior nodes; a strip whose spacing
    # changes by 4 at the junction separates them (by a third at the interface nodes)
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 2e-7, [20, 80], 2, region_names=["p", "n"])
    sweep = solve_drift_diffusion(mesh, intrinsic_carrier_concentration=1e16, donor_concentration={"p": 0.0, "n": 1e23},
                                  acceptor_concentration={"p": 1e23, "n": 0.0}, ohmic_contacts={"left": 0.0, "right": 0.0},
                                  frequency=[1e12 / (2 * np.pi)], **SILICON_LIKE)
    ss = sweep[0].small_signal
    y, scale = ss.admittance_per_depth[0], ss.admittance_rounding_scale_per_depth[0]
    assert not all(rounding_ok(y[:, j].sum(), abs(scale[:, j]).sum(), 1e-12 * np.max(np.abs(y))) for j in range(2))


def test_sj4_published_in_exp_plus_i_omega_t_fails_s12():
    _, _, ss = bar_admittance()
    conjugated = np.conj(ss.admittance_per_depth)
    assert conjugated[0, 0, 0].imag > 0                   # S12 requires Im Y_kk < 0: the conjugate convention fails it


def test_sj5_the_ac_voltage_on_psi_only_fails_s1(monkeypatch):
    original = ss_module.Linearisation.__init__

    def psi_only(self, problem, state, contacts):
        original(self, problem, state, contacts)
        for b in self.boundary.values():
            b[problem.N:] = 0.0

    monkeypatch.setattr(ss_module.Linearisation, "__init__", psi_only)
    assert s1_s2_fail()


def test_sj7_the_reference_moved_with_the_ac_voltage_fails_s1(monkeypatch):
    original = ss_module.Linearisation.__init__

    def moving_reference(self, problem, state, contacts):
        original(self, problem, state, contacts)
        for name, b in self.boundary.items():
            nodes, kind = self.contacts[name]
            if kind == "ohmic":                             # delta = V / V_T - ref, with ref following V
                k = problem.d.semi_index[nodes]
                b[problem.N + k] = 0.0
                b[problem.N + problem.Ns + k] = 0.0

    monkeypatch.setattr(ss_module.Linearisation, "__init__", moving_reference)
    error, _, _ = bar_admittance()
    assert error > 1e-10                                  # amendment 2, item 8: SJ7 fails S1


def test_sj8_c0_from_im_y_over_omega_at_1e_12_rad_s_is_not_caught():
    """Amendment 2, item 8: SJ8 must fail S4b or be flagged by its rounding scale. -Im Y / omega at 1e-12 rad/s
    equals C(0) to 1.5e-15, so S4b does not catch it; with the adjoint rounding scale Im Y (4.8e-24 S/m) is above its
    imaginary scale (2.7e-25), so the scale does not flag it either: registered, not met. The value is right with
    this solver; the harmonic scale had called it rounding."""
    _, sweep = pn_strip(1e23, 1e16, length=4e-6, divisions=400, height=1e-8,
                        ohmic_contacts={"left": -1.0, "right": 0.0}, bias_step=0.5, frequency=[1e-12 / (2 * np.pi)])
    ss = sweep[0].small_signal
    c0 = ss.quasi_static_capacitance_per_depth[0, 0]
    y, scale = ss.admittance_per_depth[0, 0, 0], ss.admittance_rounding_scale_per_depth[0, 0, 0]
    assert abs(y.imag) > scale.imag
    assert abs(-y.imag / 1e-12 - c0) <= 1e-6 * c0


def test_sj6_recombination_dropped_from_the_linearisation_fails_s7(monkeypatch):
    original = ss_module.Linearisation.__init__

    def without_recombination(self, problem, state, contacts):
        keep = problem.recombination

        def none(state_, n, p):
            r, a, b, c = keep(state_, n, p)
            return r, 0.0 * a, 0.0 * b, 0.0 * c

        problem.recombination = none
        try:
            original(self, problem, state, contacts)
        finally:
            del problem.recombination

    monkeypatch.setattr(ss_module.Linearisation, "__init__", without_recombination)
    g0_error, real_error, imaginary_error = s7_errors()
    assert g0_error > 1e-2 or real_error > 5e-3 or imaginary_error > 1e-2


# ---- S9c and SJ9: the high-frequency MOS capacitance in weak inversion ------------------------------------

@functools.lru_cache(maxsize=None)
def frozen_number_capacitance(gate, phi_ms, eps_oxide, n_a=1e23, ni=1e16, oxide=10e-9, depth=1e-6, points=20001):
    """(C_LF, C_HF) per area of the MOS capacitor, by quadrature on the first-integral profile (Brews 1974).

    eps psi'' = (e / V_T) ((p + n) psi - n phi) on the DC profile, psi = 1 at the surface and 0 in the bulk. LF:
    phi = 0 (electrons in equilibrium with the bulk); HF: one common phi with integral n (psi - phi) = 0 (the
    inversion electron number frozen). C_s is the response charge; each is in series with C_ox."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    eps = 11.7 * epsilon_0
    half = -n_a / 2
    n0 = ni * ni / (np.hypot(half, ni) - half)
    p0 = ni * ni / n0
    u_s = (mos_surface_potential_exact(gate, phi_ms, eps_oxide) - VT * np.arcsinh(-n_a / (2 * ni))) / VT

    def g(u):
        return p0 * (np.exp(-u) + u - 1) + n0 * (np.exp(u) - u - 1)

    # the profile through its inverse x(u) = integral du / sqrt(2 e g / (eps V_T)), on a grid in u: linear over the
    # depletion region, logarithmic into the bulk (where g ~ (n0 + p0) u^2 / 2 and x grows as log u)
    magnitude = np.concatenate([np.linspace(abs(u_s), 1e-2, points // 2, endpoint=False),
                                np.geomspace(1e-2, 1e-14, points - points // 2)])
    u = np.sign(u_s) * magnitude
    series = (p0 + n0) * u ** 2 / 2 + (n0 - p0) * u ** 3 / 6       # g for small |u|, free of cancellation
    slope = np.sqrt(2 * e * np.where(np.abs(u) < 1e-4, series, g(u)) / (eps * VT))
    x = np.concatenate([[0.0], np.cumsum(np.diff(magnitude) * -0.5 * (1 / slope[1:] + 1 / slope[:-1]))])
    inside = x <= depth
    x, u = x[inside], u[inside]
    n, p = n0 * np.exp(u), p0 * np.exp(-u)
    m = len(x)
    w = np.zeros(m)
    w[1:] += np.diff(x) / 2
    w[:-1] += np.diff(x) / 2
    hl, hr = np.diff(x)[:-1], np.diff(x)[1:]
    inner = np.arange(1, m - 1)
    rows = np.concatenate([inner, inner, inner, [0, m - 1]])
    cols = np.concatenate([inner - 1, inner + 1, inner, [0, m - 1]])
    vals = np.concatenate([eps * 2 / (hl * (hl + hr)), eps * 2 / (hr * (hl + hr)),
                           -eps * 2 / (hl * hr) - e / VT * (p[inner] + n[inner]), [1.0, 1.0]])
    result = []
    for frozen in (False, True):
        if frozen:
            extra_rows = np.concatenate([inner, np.full(m, m), [m]])
            extra_cols = np.concatenate([np.full(m - 2, m), np.arange(m), [m]])
            extra_vals = np.concatenate([e / VT * n[inner], w * n, [-np.sum(w * n)]])
        else:
            extra_rows, extra_cols, extra_vals = np.array([m]), np.array([m]), np.array([1.0])
        A = coo_matrix((np.concatenate([vals, extra_vals]),
                        (np.concatenate([rows, extra_rows]), np.concatenate([cols, extra_cols]))), shape=(m + 1, m + 1))
        b = np.zeros(m + 1)
        b[0] = 1.0
        y = spsolve(A.tocsc(), b)
        c_s = e / VT * np.sum(w * ((p + n) * y[:m] - n * (y[m] if frozen else 0.0)))
        result.append(1 / (oxide / (eps_oxide * epsilon_0) + 1 / c_s))
    return tuple(result)


def s9c_relative_error():
    _, sweep, _ = mos_solve(4, [0.5], 0.0, 3.9, frequency=[1e8 / (2 * np.pi)])
    ss = sweep[0].small_signal
    k = ss.contacts.index("left")
    c0, c_hf = ss.quasi_static_capacitance_per_depth[k, k], ss.capacitance_per_depth[0, k, k]
    low, high = frozen_number_capacitance(0.5, 0.0, 3.9)
    return ((c0 - c_hf) / c0) / ((low - high) / low) - 1


def test_s9c_weak_inversion_lf_minus_hf_against_the_frozen_number_reference():
    """3.9 / 0 at 0.5 V, finest level: (C(0) - C(1e8 rad/s)) / C(0), 8.07e-6, against the reference's 8.01e-6."""
    low, _ = frozen_number_capacitance(0.5, 0.0, 3.9)
    assert abs(low / (mos_capacitance(0.5, 0.0, 3.9) / 1e-8) - 1) <= 1e-6      # the reference's LF limit
    assert abs(s9c_relative_error()) <= 5e-2


def test_sj9_the_local_density_frozen_fails_s9c(monkeypatch):
    """n^ = 0 on the inversion-layer nodes (the connected electron edges with a conductance at least 1e-8 of the
    largest that reach no ohmic contact; failing that, the nodes with n at least 1e-8 of its largest) instead of
    the electron continuity there."""
    original = ss_module.Linearisation.__init__

    def frozen_density(self, problem, state, contacts):
        original(self, problem, state, contacts)
        n, _ = problem.densities(state)
        s, N = problem.s, problem.N
        layer = np.flatnonzero(n[s] >= 1e-8 * np.max(n[s]))
        layer = layer[~np.isin(s[layer], problem.carrier_fixed)]
        rows = N + layer
        jac = self.jac
        keep = ~np.isin(jac.rows, rows)
        self.jac = CooMatrix(np.concatenate([jac.rows[keep], rows, rows]),
                             np.concatenate([jac.cols[keep], rows, s[layer]]),
                             np.concatenate([jac.values[keep], np.ones(len(rows)), -np.ones(len(rows))]), jac.shape)
        keep = ~np.isin(self.M_free.rows, rows)
        self.M_free = CooMatrix(self.M_free.rows[keep], self.M_free.cols[keep], self.M_free.values[keep],
                                self.M_free.shape)

    monkeypatch.setattr(ss_module.Linearisation, "__init__", frozen_density)
    assert abs(s9c_relative_error()) > 5e-2


# ---- S15: cost -------------------------------------------------------------------------------------------

@pytest.mark.slow
def test_s15_one_ac_solve_costs_at_most_1_5_complex_factorisations(monkeypatch):
    """The 20,301-node diode of Q9 at equilibrium: one AC solve at 1 MHz (assembly of J + s M, one factorisation
    for both contacts' columns and the terminal currents) against one complex SuperLU factorisation and solve of
    the same matrix, medians of 5 (amendment 1, item 2). Slow: about 50 s."""
    import statistics
    import time

    import scipy.sparse as sp
    from scipy.sparse.linalg import splu

    width, height = 2e-6, 1e-6

    def donors(x, y):
        return 1e22 * np.exp(-((y - height) / 0.3e-6) ** 2) * (1.0 + 0.5 * np.cos(np.pi * x / width))

    captured = {}
    original = ss_module.Linearisation.__init__

    def keep(self, *args):
        original(self, *args)
        captured["lin"] = self

    monkeypatch.setattr(ss_module.Linearisation, "__init__", keep)
    solve_drift_diffusion(rectangle_mesh(width, height, 200, 100), intrinsic_carrier_concentration=1e16,
                          donor_concentration=donors, acceptor_concentration=1e21, electron_lifetime=1e-7,
                          hole_lifetime=1e-7, ohmic_contacts={"bottom": 0.0, "top": 0.0}, frequency=[1e6],
                          **SILICON_LIKE)
    lin = captured["lin"]
    s = -2j * np.pi * 1e6

    def factorisation():
        values = np.concatenate([lin.jac.values.astype(complex), s * lin.M_free.values])
        rows = np.concatenate([lin.jac.rows, lin.M_free.rows])
        cols = np.concatenate([lin.jac.cols, lin.M_free.cols])
        splu(sp.coo_array((values, (rows, cols)), shape=lin.jac.shape).tocsc()).solve(
            np.ones(lin.jac.shape[0], dtype=complex))

    def median(fn):
        times = []
        for _ in range(5):
            start = time.perf_counter()
            fn()
            times.append(time.perf_counter() - start)
        return statistics.median(times)

    ratio = median(lambda: lin.admittance(1e6)) / median(factorisation)
    print(f"S15: one AC solve / one complex factorisation = {ratio:.2f}")
    assert ratio <= 1.5


# ---- S5r: the depletion capacitance and its order, reduced ----------------------------------------------

@pytest.mark.slow
def test_s5r_the_depletion_capacitance_converges_to_the_closed_form():
    """S5 reduced (post hoc, for the time limit): G2's strip, reverse 0, 1 and 5 V, h = 10, 5 and 2.5 nm, the
    same gate (within 1e-3 on the finest mesh, observed order at least 1.8). The registered S5 (to 20 V, h down to
    1.25 nm, 26 minutes) is studies/semiconductor_small_signal_s5.py. Slow (about 3 minutes)."""
    n_doping, ni, length, height = 1e23, 1e16, 4e-6, 1e-8
    reverses = (0.0, 1.0, 5.0)
    errors = []
    for divisions in (400, 800, 1600):
        _, sweep = pn_strip(n_doping, ni, length=length, divisions=divisions, height=height,
                            ohmic_contacts={"left": [-r for r in reverses], "right": 0.0}, bias_step=1.0,
                            frequency=[1e3])
        errors.append([r_.small_signal.quasi_static_capacitance_per_depth[0, 0]
                       / depletion_capacitance(n_doping, ni, r, height) - 1 for r, r_ in zip(reverses, sweep)])
    errors = np.abs(np.array(errors))
    order = np.log2(errors[1] / errors[2])
    print("S5r errors per level (rows) and reverse bias (columns):", errors.tolist(), "order", order.tolist())
    assert np.all(errors[2] <= 1e-3)
    assert np.all(order >= 1.8)


# ---- amendment 2 (post hoc, after the second review) ----------------------------------------------------

def frozen_density(original):
    """SJ9's linearisation: n^ = 0 on the inversion-layer nodes in place of their electron continuity."""
    def init(self, problem, state, contacts):
        original(self, problem, state, contacts)
        n, _ = problem.densities(state)
        s, N = problem.s, problem.N
        layer = np.flatnonzero(n[s] >= 1e-8 * np.max(n[s]))
        layer = layer[~np.isin(s[layer], problem.carrier_fixed)]
        rows = N + layer
        jac = self.jac
        keep = ~np.isin(jac.rows, rows)
        self.jac = CooMatrix(np.concatenate([jac.rows[keep], rows, rows]),
                             np.concatenate([jac.cols[keep], rows, s[layer]]),
                             np.concatenate([jac.values[keep], np.ones(len(rows)), -np.ones(len(rows))]), jac.shape)
        keep = ~np.isin(self.M_free.rows, rows)
        self.M_free = CooMatrix(self.M_free.rows[keep], self.M_free.cols[keep], self.M_free.values[keep],
                                self.M_free.shape)
    return init


def s9d_errors(eps_oxide, phi_ms):
    """C(1e8 rad/s) / C_HF(frozen-number reference) - 1 at gate 0 V on the three levels."""
    _, high = frozen_number_capacitance(0.0, phi_ms, eps_oxide)
    errors = []
    for level in (1, 2, 4):
        _, sweep, _ = mos_solve(level, [0.0], phi_ms, eps_oxide, frequency=[1e8 / (2 * np.pi)])
        ss = sweep[0].small_signal
        k = ss.contacts.index("left")
        errors.append(ss.capacitance_per_depth[0, k, k] / 1e-8 / high - 1)
    return errors


@pytest.mark.slow
@pytest.mark.parametrize("eps_oxide", [11.7, 3.9])
def test_s9d_the_high_frequency_capacitance_against_the_frozen_number_reference(eps_oxide):
    """Amendment 2, item 1 (post hoc): phi -0.9 V, gate 0 V, C(1e8 rad/s) within 2.5e-3 of the frozen-number
    value on the finest level (11.7: 2.3e-3, 1.1e-3, 3.8e-4; 3.9: 3.1e-4, 8.3e-5, 2.1e-5)."""
    errors = s9d_errors(eps_oxide, -0.9)
    print("S9d", eps_oxide, errors)
    assert abs(errors[-1]) <= 2.5e-3


@pytest.mark.slow
def test_sj9_the_local_density_frozen_fails_s9d(monkeypatch):
    """At eps_ox 11.7 the frozen-density limit is 1.0e-2 off. (At 3.9 it is only 2.1e-4 off, inside the gate: that
    case does not separate the limits, recorded.)"""
    monkeypatch.setattr(ss_module.Linearisation, "__init__", frozen_density(ss_module.Linearisation.__init__))
    assert abs(s9d_errors(11.7, -0.9)[-1]) > 2.5e-3


def graded_mos_solve(level, gates, phi_ms, eps_oxide, **kwargs):
    """G10's strip with a graded 10 nm silicon layer at the interface: h = 0.08 / level nm there."""
    mesh = layered_rectangle_mesh([10e-9, 20e-9, 210e-9, 1010e-9], 1e-8,
                                  [10 * level, 125 * level, 95 * level, 50 * level], 1,
                                  region_names=["oxide", "interface", "near", "far"])
    return solve_drift_diffusion(
        mesh, relative_permittivity={"oxide": eps_oxide, "interface": 11.7, "near": 11.7, "far": 11.7},
        temperature=T, intrinsic_carrier_concentration=1e16, electron_mobility=0.14, hole_mobility=0.045,
        acceptor_concentration=1e23, electron_lifetime=1e-7, hole_lifetime=1e-7, insulator_regions=["oxide"],
        ohmic_contacts={"right": 0.0}, gate_contacts={"left": gates}, work_function_difference={"left": phi_ms},
        **kwargs)


@pytest.mark.slow
@pytest.mark.parametrize("eps_oxide, phi_ms, gates", G10_GATES)
def test_s8g_the_mos_capacitance_on_a_mesh_that_resolves_the_surface(eps_oxide, phi_ms, gates):
    """Amendment 2, item 2 (post hoc): S8 on a graded interface layer (h at most 0.1 of the surface Debye length),
    the same gate: within 1e-3 on the finest level and falling. Slow (about 40 s in all)."""
    errors = []
    for level in (1, 2, 4):
        sweep = graded_mos_solve(level, list(gates), phi_ms, eps_oxide, frequency=[1e8 / (2 * np.pi)])
        row = []
        for gate, result in zip(gates, sweep):
            ss = result.small_signal
            k = ss.contacts.index("left")
            row.append(ss.quasi_static_capacitance_per_depth[k, k] / mos_capacitance(gate, phi_ms, eps_oxide) - 1)
        errors.append(row)
    for gate, (e1, e2, e4) in zip(gates, np.array(errors).T):
        print(f"S8g {eps_oxide}/{phi_ms} at {gate} V: {e1:.3g}, {e2:.3g}, {e4:.3g}")
        assert abs(e4) <= 1e-3 and abs(e4) <= abs(e1)


def graded_three_contact_diode():
    """The three-contact diode on a graded x spacing: 1.5 um at 0.05 um, then 2.5 um at 0.1 um."""
    _, inputs = three_contact_diode()
    base = layered_rectangle_mesh([1.5e-6, 4e-6], 2e-6, [30, 25], 20)
    top, left = base.boundary["top"], base.boundary["left"]
    x, y = base.nodes[top, 0], base.nodes[left, 1]
    boundary = dict(base.boundary, cathode=top[(x >= 0.2e-6 - 1e-15) & (x <= 1.0e-6 + 1e-15)],
                    side=left[(y >= 0.5e-6 - 1e-15) & (y <= 1.0e-6 + 1e-15)])
    return Mesh(base.nodes, base.triangles, boundary, base.boundary_edges), inputs


def s2_s3_hold_on_the_graded_diode():
    mesh, inputs = graded_three_contact_diode()
    sweep = solve_drift_diffusion(mesh, ohmic_contacts={"bottom": 0.0, "cathode": 0.0, "side": 0.0},
                                  frequency=[1e10 / (2 * np.pi), 1e12 / (2 * np.pi)], **inputs)
    ss = sweep[0].small_signal
    for y, sc in zip(ss.admittance_per_depth, ss.admittance_rounding_scale_per_depth):
        biggest = np.max(np.abs(y))
        sums = all(rounding_ok(y[:, j].sum(), abs(sc[:, j]).sum(), 1e-12 * biggest) for j in range(3))
        if not (sums and s3_symmetric(y, sc)):
            return False
    return True


def test_s2_s3_hold_on_a_graded_mesh():
    """Amendment 2, item 5 (post hoc)."""
    assert s2_s3_hold_on_the_graded_diode()


def test_sj3_barycentric_volumes_fail_s2_or_s3_on_the_graded_mesh(monkeypatch):
    original = ss_module.storage

    def barycentric(problem, state):
        m = original(problem, state)
        tri, nodes = problem.d.triangles, problem.d.nodes
        p = nodes[tri]
        a = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                         - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
        area = np.zeros(problem.N)
        np.add.at(area, tri.ravel(), np.repeat(a / 3, 3))
        ratio = np.ones(m.shape[0])
        ratio[problem.N:problem.N + problem.Ns] = area[problem.s] / problem.vol[problem.s]
        ratio[problem.N + problem.Ns:] = area[problem.s] / problem.vol[problem.s]
        return CooMatrix(m.rows, m.cols, m.values * ratio[m.rows], m.shape)

    monkeypatch.setattr(ss_module, "storage", barycentric)
    assert not s2_s3_hold_on_the_graded_diode()


def test_s16_the_whole_conductance_matrix_is_the_derivative_of_the_dc_currents():
    """Amendment 2, item 9 (post hoc): the three-contact diode at 0.3 V forward (bottom and side), every contact
    moved by +-1e-4 V in turn: each entry of Re Y(omega -> 0) within 1e-5 of itself (measured: 2.4e-6)."""
    mesh, inputs = three_contact_diode()
    names, base, dv = ["bottom", "cathode", "side"], {"bottom": 0.3, "cathode": 0.0, "side": 0.3}, 1e-4
    volts = {k: [] for k in names}
    for j in names:
        for sign in (1, -1):
            for k in names:
                volts[k].append(base[k] + (sign * dv if k == j else 0.0))
    for k in names:
        volts[k].append(base[k])
    sweep = solve_drift_diffusion(mesh, ohmic_contacts=volts, frequency=[1e-3], **inputs)
    ss = sweep[6].small_signal
    order = [ss.contacts.index(n) for n in names]
    g = ss.quasi_static_conductance_per_depth[np.ix_(order, order)]
    for jj in range(3):
        for ii, i in enumerate(names):
            slope = (sweep[2 * jj].inward_current_per_depth[i] - sweep[2 * jj + 1].inward_current_per_depth[i]) / (2 * dv)
            assert abs(g[ii, jj] / slope - 1) <= 1e-5, (i, names[jj])


def test_s17_a_partial_gate_s_capacitance_row_is_the_derivative_of_its_charge():
    """Amendment 2, item 9 (post hoc): 1 um of p silicon under a 10 nm oxide row, a gate on 0.3 to 0.7 um of the
    top, ohmic contacts on the bottom and on the left side (0.05 to 0.15 um), gate at 0.2 V. The gate row of C(0)
    against dQ_g/dV_j, Q_g by Gauss's law on the gate nodes, within 1e-5 of C_gg (measured: 2.3e-9)."""
    width, silicon = 1e-6, 0.2e-6
    base = rectangle_mesh(width, silicon + 10e-9, 50, 21)
    regions = np.where(base.nodes[base.triangles].mean(axis=1)[:, 1] > silicon, 0, 1)
    top, left = base.boundary["top"], base.boundary["left"]
    x, y = base.nodes[top, 0], base.nodes[left, 1]
    boundary = dict(base.boundary, gate=top[(x >= 0.3e-6 - 1e-15) & (x <= 0.7e-6 + 1e-15)],
                    side=left[(y >= 0.05e-6 - 1e-15) & (y <= 0.15e-6 + 1e-15)])
    mesh = Mesh(base.nodes, base.triangles, boundary, base.boundary_edges, regions=regions,
                region_names=["oxide", "si"])
    eps_r = np.where(regions == 0, 3.9, 11.7)
    p = mesh.nodes[mesh.triangles]
    pairs, coupling = [], []
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        u, v = p[:, i] - p[:, k], p[:, j] - p[:, k]
        pairs.append(mesh.triangles[:, [i, j]])
        coupling.append(eps_r * (u * v).sum(1) / (u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]) / 2)
    pairs, coupling = np.concatenate(pairs), np.concatenate(coupling)
    on_gate = np.zeros(len(mesh.nodes), dtype=bool)
    on_gate[boundary["gate"]] = True

    def gate_charge(psi):
        d = psi[pairs[:, 0]] - psi[pairs[:, 1]]
        return epsilon_0 * (np.sum((coupling * d)[on_gate[pairs[:, 0]]]) - np.sum((coupling * d)[on_gate[pairs[:, 1]]]))

    names, base_v, dv = ["gate", "bottom", "side"], {"gate": 0.2, "bottom": 0.0, "side": 0.0}, 1e-4
    volts = {k: [] for k in names}
    for j in names:
        for sign in (1, -1):
            for k in names:
                volts[k].append(base_v[k] + (sign * dv if k == j else 0.0))
    for k in names:
        volts[k].append(base_v[k])
    sweep = solve_drift_diffusion(
        mesh, relative_permittivity={"oxide": 3.9, "si": 11.7}, temperature=T, intrinsic_carrier_concentration=1e16,
        electron_mobility=0.14, hole_mobility=0.045, acceptor_concentration=1e23, electron_lifetime=1e-7,
        hole_lifetime=1e-7, insulator_regions=["oxide"], ohmic_contacts={"bottom": volts["bottom"], "side": volts["side"]},
        gate_contacts={"gate": volts["gate"]}, frequency=[1e3])
    ss = sweep[6].small_signal
    row = ss.quasi_static_capacitance_per_depth[ss.contacts.index("gate")]
    derivative = [(gate_charge(sweep[2 * j].electric_potential) - gate_charge(sweep[2 * j + 1].electric_potential))
                  / (2 * dv) for j in range(3)]
    for j, name in enumerate(names):
        assert abs(row[ss.contacts.index(name)] - derivative[j]) <= 1e-5 * abs(derivative[0]), name


def test_sj10_hertz_used_as_radians_per_second_fails_s1(monkeypatch):
    """Amendment 2, item 10 (post hoc): the frequency taken as omega (not multiplied by 2 pi)."""
    original = ss_module.Linearisation.admittance
    monkeypatch.setattr(ss_module.Linearisation, "admittance", lambda self, f: original(self, f / (2 * np.pi)))
    error, _, _ = bar_admittance()
    assert error > 1e-10


def wide_gap_diode(volts):
    """A two-contact diode, 1e22 m^-3 on both sides, with ni 1e4 m^-3 (a wide gap): its conductance at the contacts is
    far below the rounding scale."""
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-7, [100, 100], 1, region_names=["p", "n"])
    return solve_drift_diffusion(mesh, relative_permittivity=11.7, temperature=300.0, electron_mobility=0.14,
                                 hole_mobility=0.045, intrinsic_carrier_concentration=1e4,
                                 donor_concentration={"p": 0.0, "n": 1e22}, acceptor_concentration={"p": 1e22, "n": 0.0},
                                 electron_lifetime=1e-7, hole_lifetime=1e-7, ohmic_contacts={"left": volts, "right": 0.0},
                                 frequency=[1.0, 1e3], find_corner_frequency=True)


def test_a_sign_change_under_the_rounding_scale_is_no_corner_frequency(monkeypatch):
    """Review of 7853918c: on the wide-gap diode the search returned noise as a corner (76.4 Hz, count 3). With the
    symmetric order (amendment 3) and the adjoint rounding scale, both contacts' Re Y_kk (1.2e-21 S/m) lie above
    their scales (8.5e-23) and agree within them; nothing warns. With today's order the right contact's Re Y_kk
    (4.4e-14, the one off) is matched by its scale (the residual carried through the adjoint is the whole value), and
    the undecided sign changes are named and not taken as corners."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        ss = wide_gap_diode(0.0)[0].small_signal
    assert ss.corner_frequency == (None, None) and ss.corner_count == (0, 0)
    y, scale = ss.admittance_per_depth[0], ss.admittance_rounding_scale_per_depth[0]
    assert all(abs(y[k, k].real) > scale[k, k].real for k in range(2))
    assert abs(y[0, 0].real - y[1, 1].real) <= scale[0, 0].real + scale[1, 1].real
    monkeypatch.setattr(ss_module, "ORDER", "default")
    with pytest.warns(RuntimeWarning) as caught:
        ss = wide_gap_diode(0.0)[0].small_signal
    words = [str(w.message) for w in caught]
    assert ss.corner_frequency == (None, None)
    y, scale = ss.admittance_per_depth[0], ss.admittance_rounding_scale_per_depth[0]
    assert scale[1, 1].real >= 0.99 * abs(y[1, 1].real)          # the right contact's Re Y is all rounding
    assert any("corner search for contact 'right'" in w and "not taken as corner frequencies" in w for w in words)


def test_a_decided_corner_frequency_raises_no_warning():
    """The same diode with ni 1e16 m^-3: one corner per contact, both parts above their scales, no warning."""
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-7, [100, 100], 1, region_names=["p", "n"])
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        ss = solve_drift_diffusion(mesh, relative_permittivity=11.7, temperature=300.0, electron_mobility=0.14,
                                   hole_mobility=0.045, intrinsic_carrier_concentration=1e16,
                                   donor_concentration={"p": 0.0, "n": 1e22},
                                   acceptor_concentration={"p": 1e22, "n": 0.0}, electron_lifetime=1e-7,
                                   hole_lifetime=1e-7, ohmic_contacts={"left": 0.0, "right": 0.0},
                                   frequency=[1.0], find_corner_frequency=True)[0].small_signal
    assert ss.corner_count == (1, 1)
    assert abs(ss.corner_frequency[0] / 3.6252 - 1) < 1e-4 and abs(ss.corner_frequency[1] / 3.6252 - 1) < 1e-4


# ---- amendment 3: strong inversion ----------------------------------------------------------------------------

def strong_inversion_errors(eps_oxide, phi_ms):
    """On S8g's graded mesh at gates 1 and 2 V, levels 1, 2, 4: (C_gg(0) / C_LF - 1, C(1e8) / C_HF - 1,
    C(1e7) / C(1e9) - 1), each of shape (levels, gates)."""
    gates = (1.0, 2.0)
    high = {g: frozen_number_capacitance(g, phi_ms, eps_oxide)[1] for g in gates}
    lf, hf, plateau = [], [], []
    for level in (1, 2, 4):
        sweep = graded_mos_solve(level, list(gates), phi_ms, eps_oxide,
                                 frequency=[w / (2 * np.pi) for w in (1e7, 1e8, 1e9)])
        rows = ([], [], [])
        for g, result in zip(gates, sweep):
            ss = result.small_signal
            k = ss.contacts.index("left")
            c = ss.capacitance_per_depth[:, k, k]
            rows[0].append(ss.quasi_static_capacitance_per_depth[k, k] / mos_capacitance(g, phi_ms, eps_oxide) - 1)
            rows[1].append(c[1] / 1e-8 / high[g] - 1)
            rows[2].append(c[0] / c[2] - 1)
        lf.append(rows[0])
        hf.append(rows[1])
        plateau.append(rows[2])
    return np.array(lf), np.array(hf), np.array(plateau)


@pytest.mark.slow
@pytest.mark.parametrize("eps_oxide, phi_ms", [(3.9, 0.0), (3.9, -0.9), (11.7, 0.0), (11.7, -0.9)])
def test_s8s_s9s_the_mos_capacitance_in_strong_inversion(eps_oxide, phi_ms):
    """Amendment 3. S8s: C_gg(0) within 1e-3 of the first integral on the finest level, falling (measured: <= 7.1e-5,
    about 4 times per level). S9s: C(1e8 rad/s) within 2.5e-3 of the frozen-number reference (<= 8.4e-6) and
    C(1e7) / C(1e9) within 1e-4 (<= 6.6e-6)."""
    lf, hf, plateau = strong_inversion_errors(eps_oxide, phi_ms)
    print("S8s/S9s", eps_oxide, phi_ms, lf.tolist(), hf.tolist(), plateau.tolist())
    assert np.all(np.abs(lf[-1]) <= 1e-3) and np.all(np.diff(np.abs(lf), axis=0) < 0), lf
    assert np.all(np.abs(hf[-1]) <= 2.5e-3), hf
    assert np.all(np.abs(plateau) <= 1e-4), plateau


@pytest.mark.slow
def test_sj11_todays_order_in_the_small_signal_solve_is_off_in_strong_inversion(monkeypatch):
    """Amendment 3, item 4 (reported): with SciPy's default order in the J + s M and quasi-static solves (the DC
    points from the symmetric order either way), S8s's errors at eps_ox 3.9, phi_ms -0.9 V move with the OpenBLAS
    kernel (with Haswell 1 V gives 7.7e-5, then -8.0e-5, not falling; with Sandybridge 8.1e-5, then -8.0e-5) and are
    at least twice the symmetric order's somewhere (about 4 times at level 2)."""
    symmetric, _, _ = strong_inversion_errors(3.9, -0.9)
    monkeypatch.setattr(ss_module, "ORDER", "default")
    default, _, _ = strong_inversion_errors(3.9, -0.9)
    print("SJ11", symmetric.tolist(), default.tolist())
    assert np.max(np.abs(default) / np.abs(symmetric)) >= 2



# ---- the adjoint rounding scale (follow-up, registered in three lines) ------------------------------------------

def linearisation_of(mesh, monkeypatch, **inputs):
    captured = {}
    original = ss_module.Linearisation.__init__

    def keep(self, *args):
        original(self, *args)
        captured["lin"] = self

    monkeypatch.setattr(ss_module.Linearisation, "__init__", keep)
    solve_drift_diffusion(mesh, frequency=[1e6], **inputs)
    monkeypatch.undo()
    return captured["lin"]


def scales_old_and_new(lin, frequency):
    """(new, old): the solve-residual part of every entry's scale, by the adjoint and by the harmonic weights."""
    s = -2j * np.pi * frequency
    names = list(lin.contacts)
    X, R = lin.solve(s, np.stack([lin.boundary[n] for n in names], axis=1).astype(complex))
    new = lin._adjoint_shares(R)
    old = np.array([[lin._shares(R[:, j])[other] for j in range(len(names))] for other in names])
    return new, old


@pytest.mark.parametrize("case", ["bar", "three_contact", "mos"])
def test_gate_2_the_adjoint_scale_against_the_harmonic_one(case, monkeypatch):
    """Gate 2 (new scale <= old on every case): registered, not met. The adjoint bound |mu|^T |r| exceeds the
    harmonic share where |mu| exceeds the weights, which the gate assumed never happens. Measured at 1 Hz and 1 MHz:
    S1's bar at most 1.0005 times the old, the three-contact diode up to 1.50 times, the MOS strip 1.003 times; the
    MOS gate row's old share was 0 (a gate has no harmonic weight, so its residual was not counted) and is now
    7.6e-24 to 2.6e-17. Asserted as measured."""
    if case == "bar":
        lin = linearisation_of(rectangle_mesh(10e-6, 1e-6, 20, 4), monkeypatch, intrinsic_carrier_concentration=1e16,
                               donor_concentration=1e22, ohmic_contacts={"left": 0.01, "right": 0.0}, **SILICON_LIKE)
    elif case == "three_contact":
        mesh, inputs = three_contact_diode()
        lin = linearisation_of(mesh, monkeypatch, ohmic_contacts={"bottom": 0.0, "cathode": 0.0, "side": 0.0},
                               **inputs)
    else:
        captured = {}
        original = ss_module.Linearisation.__init__

        def keep(self, *args):
            original(self, *args)
            captured["lin"] = self

        monkeypatch.setattr(ss_module.Linearisation, "__init__", keep)
        mos_solve(1, [0.5], 0.0, 3.9, frequency=[1e6])
        monkeypatch.undo()
        lin = captured["lin"]
    for f in (1.0, 1e6):
        new, old = scales_old_and_new(lin, f)
        counted = old > 0
        assert np.max(new[counted] / old[counted]) <= {"bar": 1.001, "three_contact": 1.5, "mos": 1.003}[case]
        assert np.all(new[~counted] > 0)


def test_an_error_of_1e_6_in_the_solution_exceeds_the_adjoint_scale(monkeypatch):
    """Gate 3: on S1's bar a relative 1e-6 error added to the solved x moves every entry it changes by more than
    that entry's new scale."""
    sweep = bar_sweep = solve_drift_diffusion(rectangle_mesh(10e-6, 1e-6, 20, 4), intrinsic_carrier_concentration=1e16,
                                              donor_concentration=1e22, ohmic_contacts={"left": 0.01, "right": 0.0},
                                              frequency=[1e6], **SILICON_LIKE)
    clean = sweep[0].small_signal
    solve = ss_module.Linearisation.solve

    def perturbed(self, s, rhs):
        x, residual = solve(self, s, rhs)
        return x * (1 + 1e-6), residual

    monkeypatch.setattr(ss_module.Linearisation, "solve", perturbed)
    moved = solve_drift_diffusion(rectangle_mesh(10e-6, 1e-6, 20, 4), intrinsic_carrier_concentration=1e16,
                                  donor_concentration=1e22, ohmic_contacts={"left": 0.01, "right": 0.0},
                                  frequency=[1e6], **SILICON_LIKE)[0].small_signal
    change = np.abs(moved.admittance_per_depth - clean.admittance_per_depth)
    scale = np.abs(clean.admittance_rounding_scale_per_depth)
    changed = change > 0
    assert np.any(changed) and np.all(change[changed] > scale[changed]), (change, scale)
