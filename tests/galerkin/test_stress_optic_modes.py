# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Stress-optic (photoelastic) cross-section modes against closed forms (galerkin.stress_optic).

The criteria were registered before measurement; docs/packages/galerkin/stress_optic_modes.md
records them with the measured values and their derivations.

M1  material algebra: the principal index change against -(1/2) n^3 dB to second order, and the
    engine tensor against an independent inverse written here.
V1  a uniformly strained slab against the exact dispersion relation of an anisotropic slab, TE
    (e_xx) and TM (e_yy, e_zz), with second-order mesh convergence and the strain-induced shift.
V2  zero strain: the isotropic solve bit for bit; the tensor kernel path with eps I.
V3  a fibre with a thermal-mismatch core (plane strain): the local stress birefringence against
    the Lame closed form and C (sigma_r - sigma_t), and the HE11 pair kept degenerate.
P1  physmat's photoelastic coefficients and their citations.
"""

import numpy as np
import pytest
from scipy.optimize import brentq

import physmat
from galerkin import disk_mesh, rectangle_mesh, solve_waveguide_modes
from galerkin.kernels import eval_edge_field
from galerkin.stress_optic import photoelastic_permittivity, solve_stress_optic_modes
from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity
from galerkin._waveguide_kernels import _solve_modes_numpy
from convergence_order import assert_second_order, rate

# -- V1: the slab of test_slab_modes.py, in metres ---------------------------------------------
N_FILM, N_CLAD, THICKNESS, WAVELENGTH = 3.48, 1.444, 0.22e-6, 1.55e-6
K0 = 2.0 * np.pi / WAVELENGTH
WIDTH, PAD = 0.1e-6, 1.5e-6
HEIGHT = 2 * PAD + THICKNESS
STRAIN, STRAIN_ZZ = (1.0e-3, -0.5e-3, 0.0), 0.3e-3          # (e_xx, e_yy, gamma_xy), e_zz
P_SI, P_SIO2 = (-0.094, 0.017), (0.121, 0.270)                # (p11, p12)
WALLS = {"TE": ("top", "bottom", "left", "right"), "TM": ("top", "bottom")}


def impermeability_change(exx, eyy, ezz, gxy, p11, p12):
    """dB (3, 3) of the isotropic strain-optic law, written independently of the engine."""
    p44 = 0.5 * (p11 - p12)
    return np.array([[p11 * exx + p12 * (eyy + ezz), p44 * gxy, 0.0],
                     [p44 * gxy, p11 * eyy + p12 * (exx + ezz), 0.0],
                     [0.0, 0.0, p11 * ezz + p12 * (exx + eyy)]])


def strained_tensor(n, exx, eyy, ezz, gxy, p11, p12):
    return np.linalg.inv(np.eye(3) / n**2 + impermeability_change(exx, eyy, ezz, gxy, p11, p12))


def principal(n, p, strained):
    """(e_xx, e_yy, e_zz) of a uniformly strained layer (no shear: the axes are principal)."""
    if not strained:
        return (n**2,) * 3
    return tuple(np.diag(strained_tensor(n, STRAIN[0], STRAIN[1], STRAIN_ZZ, 0.0, *p)))


def slab_reference(pol, strained):
    """Fundamental n_eff of the symmetric anisotropic slab (derivation in the module docs)."""
    exf, eyf, ezf = principal(N_FILM, P_SI, strained)
    exc, eyc, ezc = principal(N_CLAD, P_SIO2, strained)
    half = THICKNESS / 2
    if pol == "TE":
        def f(n):
            kappa, gamma = K0 * np.sqrt(exf - n * n), K0 * np.sqrt(n * n - exc)
            return kappa * np.sin(kappa * half) - gamma * np.cos(kappa * half)
        low2 = max(exc, exf - (np.pi / (K0 * THICKNESS)) ** 2)
        high2 = exf
    else:
        def f(n):
            kappa = K0 * np.sqrt(ezf / eyf * (eyf - n * n))
            gamma = K0 * np.sqrt(ezc / eyc * (n * n - eyc))
            return kappa / ezf * np.sin(kappa * half) - gamma / ezc * np.cos(kappa * half)
        low2 = max(eyc, eyf - (np.pi / (K0 * THICKNESS)) ** 2 * eyf / ezf)
        high2 = eyf
    lo, hi = np.sqrt(low2) * (1 + 1e-14), np.sqrt(high2) * (1 - 1e-14)
    return brentq(f, lo, hi, xtol=1e-15, rtol=4 * np.finfo(float).eps, maxiter=500)


def slab_inputs(scale, strained):
    mesh = rectangle_mesh(WIDTH, HEIGHT, 2 * scale, 161 * scale)
    centroid = mesh.nodes[mesh.triangles].mean(axis=1)
    film = (centroid[:, 1] > PAD) & (centroid[:, 1] < PAD + THICKNESS)
    count = mesh.num_triangles
    strain = np.tile(STRAIN, (count, 1)) * (1.0 if strained else 0.0)
    return mesh, dict(relative_permittivity=np.where(film, N_FILM**2, N_CLAD**2), strain=strain,
                      strain_zz=STRAIN_ZZ if strained else 0.0,
                      photoelastic_p11=np.where(film, P_SI[0], P_SIO2[0]),
                      photoelastic_p12=np.where(film, P_SI[1], P_SIO2[1]))


def slab_pec(mesh, pol):
    return np.unique(np.concatenate([mesh.boundary[w] for w in WALLS[pol]]))


def slab_solve(pol, scale, strained=True):
    mesh, kwargs = slab_inputs(scale, strained)
    modes = solve_stress_optic_modes(mesh, **kwargs, vacuum_wavelength=WAVELENGTH, target_effective_index=N_FILM,
                                     search_mode_count=6, pec_nodes=slab_pec(mesh, pol))
    n = np.real(modes.effective_index)
    guided = np.flatnonzero((n > N_CLAD + 0.01) & (n < N_FILM + 0.01))
    assert len(guided), f"{pol}: no guided mode; raw {n}"
    return modes, int(guided[np.argmax(n[guided])])


# -- M1 -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("n, p", [(N_CLAD, P_SIO2), (N_FILM, P_SI)])
def test_m1_principal_index_change_matches_the_closed_form(n, p):
    strain = np.array([STRAIN])
    tensor = photoelastic_permittivity(relative_permittivity=n**2, strain=strain, strain_zz=STRAIN_ZZ,
                                       photoelastic_p11=p[0], photoelastic_p12=p[1])[0]
    db = np.diag(impermeability_change(STRAIN[0], STRAIN[1], STRAIN_ZZ, 0.0, *p))
    index = np.sqrt(np.diag(tensor))
    remainder = np.abs(index - n - (-0.5 * n**3 * db))
    print(f"n={n}: Delta n {index - n}, closed form {-0.5 * n**3 * db}, remainder {remainder}")
    assert np.all(remainder <= 0.4 * n**5 * db**2), (remainder, 0.4 * n**5 * db**2)


def test_m1_tensor_equals_an_independent_inverse_with_shear():
    rng = np.random.default_rng(20261216)
    count = 7
    strain = rng.uniform(-1e-3, 1e-3, (count, 3))
    ezz = rng.uniform(-1e-3, 1e-3, count)
    n = rng.uniform(1.4, 3.5, count)
    p11, p12 = rng.uniform(-0.1, 0.3, count), rng.uniform(-0.1, 0.3, count)
    ours = photoelastic_permittivity(relative_permittivity=n**2, strain=strain, strain_zz=ezz,
                                     photoelastic_p11=p11, photoelastic_p12=p12)
    reference = np.array([strained_tensor(n[i], strain[i, 0], strain[i, 1], ezz[i], strain[i, 2], p11[i], p12[i])
                          for i in range(count)])
    difference = np.max(np.abs(ours - reference)) / np.max(np.abs(reference))
    print(f"tensor against an independent inverse: {difference:.2e}")
    assert difference <= 1e-15


# -- V1 -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_v1_0_reference_reduces_to_refsol_without_strain(refsol, pol):
    ours = slab_reference(pol, strained=False)
    reference = refsol.slab.modes(refractive_index=(N_CLAD, N_FILM, N_CLAD), thickness=THICKNESS,
                                  vacuum_wavelength=WAVELENGTH, pol=pol)[0]
    assert abs(ours - reference) / reference <= 1e-12, (ours, reference)


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_v1_strained_slab_against_the_exact_anisotropic_dispersion(pol):
    reference, reference0 = slab_reference(pol, True), slab_reference(pol, False)
    shift_reference = reference - reference0
    errors, shift_errors = [], []
    for scale in (1, 2, 4):
        modes, i = slab_solve(pol, scale, True)
        modes0, j = slab_solve(pol, scale, False)
        value, value0 = float(np.real(modes.effective_index[i])), float(np.real(modes0.effective_index[j]))
        errors.append(abs(value - reference) / reference)
        shift_errors.append(abs((value - value0) - shift_reference) / abs(shift_reference))
        print(f"{pol} s={scale}: n_eff {value:.12f} ref {reference:.12f} err {errors[-1]:.3e}; "
              f"shift {value - value0:.6e} ref {shift_reference:.6e} err {shift_errors[-1]:.3e}")
    print(f"{pol}: orders {rate(errors)}, shift orders {rate(shift_errors)}")
    assert errors[1] <= 1e-3, f"V1-a {pol}: {errors[1]:.3e}"
    assert_second_order(errors, name=f"V1-b {pol}0 strained slab")
    assert shift_errors[1] <= 1e-2 and shift_errors[2] <= 1e-2, f"V1-c {pol}: {shift_errors}"


def test_v1_reported_te_tm_splitting_change():
    """Reported, not gated: the strain-induced change of n_TE - n_TM (reference)."""
    change = (slab_reference("TE", True) - slab_reference("TM", True)) - \
             (slab_reference("TE", False) - slab_reference("TM", False))
    print(f"strain-induced change of n_TE - n_TM: {change:.6e}")
    assert np.isfinite(change)


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_v1_d_side_walls_select_the_polarization(pol):
    modes, i = slab_solve(pol, 1, True)
    E = eval_edge_field(modes.space, modes.unnormalized_electric_field_line_integral[i])
    area = modes.space.mesh.areas()
    share_x = np.sum(area * np.abs(E[:, 0]) ** 2) / np.sum(area * (np.abs(E[:, 0]) ** 2 + np.abs(E[:, 1]) ** 2))
    print(f"{pol}: E_x share {share_x:.6f}")
    assert share_x > 0.99 if pol == "TE" else share_x < 0.01


# -- V3 geometry and loads ----------------------------------------------------------------------
CORE, CLAD = 4.1e-6, 16.4e-6
N_CORE, N_FIBRE_CLAD = 1.4492, 1.444
YOUNG, POISSON = 72e9, 0.17
ALPHA_CORE, ALPHA_CLAD = 1.0e-6, 0.55e-6
T_FREE, T_NOW = 1300.0, 300.0


def fibre_mesh(scale):
    return disk_mesh((CORE, CLAD), (4 * scale, 8 * scale), 16 * scale, region_names=("core", "cladding"))


def thermal_mismatch_strain(mesh):
    """Element elastic strain (T, 3) and elastic e_zz of the plane-strain thermal mismatch."""
    # Rigid motion is removed on the outer surface (galerkin prescribes displacements on the exterior
    # boundary only): u_y = 0 at (+-b, 0) and u_x = 0 at (0, b). The radial Lame field satisfies all three,
    # so their reactions vanish. (The registered setup named a centre pin, which galerkin refuses.)
    def node(x, y):
        return int(np.argmin(np.hypot(mesh.nodes[:, 0] - x, mesh.nodes[:, 1] - y)))
    support = {(node(CLAD, 0.0), 1): 0.0, (node(-CLAD, 0.0), 1): 0.0, (node(0.0, CLAD), 0): 0.0}
    snapshot = freeze_temperature(mesh, temperature=np.full(mesh.num_nodes, T_NOW))
    result = solve_thermoelasticity(
        mesh, snapshot, stress_free_temperature=T_FREE,
        linear_expansion_coefficient={"core": ALPHA_CORE, "cladding": ALPHA_CLAD}, youngs_modulus=YOUNG,
        poisson_ratio=POISSON, plane="strain", prescribed_displacement=support)
    reaction = np.max(np.abs(np.asarray(result.reaction_force_per_depth)))
    assert reaction <= 1e-6 * np.max(np.abs(np.asarray(result.thermal_equivalent_force_per_depth))), reaction
    return np.asarray(result.elastic_strain), np.asarray(result.strain_zz) - np.asarray(result.thermal_strain)[:, 0]


def lame_stresses(r):
    """(sigma_r, sigma_t) of the composite cylinder (Timoshenko and Goodier), r > 0."""
    dt = T_NOW - T_FREE
    theta_c, theta_s = ALPHA_CORE * dt, ALPHA_CLAD * dt
    integral = np.where(r <= CORE, theta_c * r**2 / 2, theta_c * CORE**2 / 2 + theta_s * (r**2 - CORE**2) / 2)
    whole = theta_c * CORE**2 / 2 + theta_s * (CLAD**2 - CORE**2) / 2
    theta = np.where(r <= CORE, theta_c, theta_s)
    factor = YOUNG / (1 - POISSON)
    return factor * (whole / CLAD**2 - integral / r**2), factor * (whole / CLAD**2 + integral / r**2 - theta)


def local_birefringence(tensor):
    """|n_1 - n_2| of the transverse block of each (T, 3, 3) tensor."""
    values = np.linalg.eigvalsh(np.real(tensor[:, :2, :2]))
    return np.abs(np.sqrt(values[:, 1]) - np.sqrt(values[:, 0]))


STRESS_OPTIC_C = N_FIBRE_CLAD**3 * (P_SIO2[1] - P_SIO2[0]) * (1 + POISSON) / (2 * YOUNG)


def fibre_cladding(mesh):
    centroid = mesh.nodes[mesh.triangles].mean(axis=1)
    return np.asarray(mesh.regions) == 1, np.hypot(centroid[:, 0], centroid[:, 1]), centroid


def test_v3_a_local_birefringence_against_lame():
    errors = []
    for scale in (1, 2, 4):
        mesh = fibre_mesh(scale)
        strain, ezz = thermal_mismatch_strain(mesh)
        tensor = photoelastic_permittivity(relative_permittivity=N_FIBRE_CLAD**2, strain=strain, strain_zz=ezz,
                                           photoelastic_p11=P_SIO2[0], photoelastic_p12=P_SIO2[1])
        clad, r, _ = fibre_cladding(mesh)
        sr, st = lame_stresses(r)
        reference = STRESS_OPTIC_C * np.abs(sr - st)
        b = local_birefringence(tensor)
        area = mesh.areas()
        errors.append(float(np.sqrt(np.sum(area[clad] * (b[clad] - reference[clad]) ** 2)
                                    / np.sum(area[clad] * reference[clad] ** 2))))
        core_ratio = float(np.max(b[~clad]) / np.max(reference[clad]))
        print(f"s={scale}: cladding B relative L2 error {errors[-1]:.3e}; max B {np.max(reference[clad]):.3e}; "
              f"core max B / cladding max {core_ratio:.3e} (reported)")
    order = float(np.log2(errors[1] / errors[2]))
    print(f"V3-a errors {errors}, order (2->4) {order:.2f}, C = {STRESS_OPTIC_C:.4e} /Pa")
    assert errors[2] <= 5e-2, f"V3-a error {errors[2]:.3e}"
    assert order >= 0.8, f"V3-a order {order:.2f}"


def test_v3_b_birefringence_of_the_exact_lame_strain():
    mesh = fibre_mesh(2)
    clad, r, centroid = fibre_cladding(mesh)
    sr, st = lame_stresses(r)
    phi = np.arctan2(centroid[:, 1], centroid[:, 0])
    c, s = np.cos(phi), np.sin(phi)
    sx, sy, sxy = sr * c * c + st * s * s, sr * s * s + st * c * c, (sr - st) * s * c
    theta = np.where(r <= CORE, ALPHA_CORE, ALPHA_CLAD) * (T_NOW - T_FREE)
    sz = POISSON * (sr + st) - YOUNG * theta            # plane strain: total e_zz = 0
    trace = sx + sy + sz
    exx = ((1 + POISSON) * sx - POISSON * trace) / YOUNG
    eyy = ((1 + POISSON) * sy - POISSON * trace) / YOUNG
    ezz = ((1 + POISSON) * sz - POISSON * trace) / YOUNG
    gxy = 2 * (1 + POISSON) * sxy / YOUNG
    tensor = photoelastic_permittivity(relative_permittivity=N_FIBRE_CLAD**2, strain=np.stack([exx, eyy, gxy], 1),
                                       strain_zz=ezz, photoelastic_p11=P_SIO2[0], photoelastic_p12=P_SIO2[1])
    reference = STRESS_OPTIC_C * np.abs(sr - st)
    difference = float(np.max(np.abs(local_birefringence(tensor)[clad] - reference[clad]) / reference[clad]))
    print(f"V3-b max relative difference {difference:.3e}")
    assert difference <= 1e-3


def fibre_modes(scale, strained):
    mesh = fibre_mesh(scale)
    eps = np.where(np.asarray(mesh.regions) == 0, N_CORE**2, N_FIBRE_CLAD**2)
    strain, ezz = thermal_mismatch_strain(mesh) if strained else (np.zeros((mesh.num_triangles, 3)), 0.0)
    return solve_stress_optic_modes(mesh, relative_permittivity=eps, strain=strain, strain_zz=ezz,
                                    photoelastic_p11=P_SIO2[0], photoelastic_p12=P_SIO2[1],
                                    vacuum_wavelength=WAVELENGTH, target_effective_index=N_CORE,
                                    search_mode_count=4)


@pytest.mark.parametrize("scale", [1, 2])
def test_v3_c_he11_pair_stays_degenerate_under_axisymmetric_stress(scale):
    stressed = np.sort(np.real(fibre_modes(scale, True).effective_index))[::-1][:2]
    free = np.sort(np.real(fibre_modes(scale, False).effective_index))[::-1][:2]
    split, shift = abs(stressed[0] - stressed[1]), float(np.mean(stressed) - np.mean(free))
    print(f"s={scale}: HE11 {stressed}, split {split:.3e}, stress shift {shift:.6e}")
    assert split <= 1e-9 and abs(shift) > 1e-6


# -- V2 -----------------------------------------------------------------------------------------

def zero_strain_cases():
    mesh, kwargs = slab_inputs(1, False)
    yield mesh, kwargs, dict(target_effective_index=N_FILM, pec_nodes=slab_pec(mesh, "TE"))
    mesh = fibre_mesh(1)
    eps = np.where(np.asarray(mesh.regions) == 0, N_CORE**2, N_FIBRE_CLAD**2)
    yield mesh, dict(relative_permittivity=eps, strain=np.zeros((mesh.num_triangles, 3)), strain_zz=0.0,
                     photoelastic_p11=P_SIO2[0], photoelastic_p12=P_SIO2[1]), dict(target_effective_index=N_CORE)


def test_v2_a_zero_strain_is_the_isotropic_solve_bit_for_bit():
    for mesh, kwargs, options in zero_strain_cases():
        ours = solve_stress_optic_modes(mesh, **kwargs, vacuum_wavelength=WAVELENGTH, search_mode_count=4, **options)
        plain = solve_waveguide_modes(mesh, relative_permittivity=kwargs["relative_permittivity"],
                                      vacuum_wavelength=WAVELENGTH, search_mode_count=4, **options)
        for name in ("effective_index", "unnormalized_electric_field_line_integral", "unnormalized_electric_field_z"):
            assert np.array_equal(getattr(ours, name), getattr(plain, name)), name
        assert ours.relative_permittivity.shape == (mesh.num_triangles, 3, 3)


def test_v2_b_tensor_kernel_path_with_an_isotropic_tensor():
    for mesh, kwargs, options in zero_strain_cases():
        eps = np.asarray(kwargs["relative_permittivity"], dtype=float)
        pec = options.get("pec_nodes")
        scalar, *_ = _solve_modes_numpy(mesh, eps, K0, options["target_effective_index"], 4, 1.0, pec)
        tensor, *_ = _solve_modes_numpy(mesh, None, K0, options["target_effective_index"], 4, 1.0, pec,
                                        permittivity_tensor=eps[:, None, None] * np.eye(3))
        difference = float(np.max(np.abs(tensor - scalar) / np.abs(scalar)))
        print(f"tensor path against scalar path: {difference:.2e}")
        assert len(tensor) == len(scalar) and difference <= 1e-12


# -- P1 -----------------------------------------------------------------------------------------

def test_p1_physmat_photoelastic_coefficients():
    silica, silicon = physmat.material("SiO2").properties, physmat.material("Si").properties
    assert (silica["photoelastic_p11"].value, silica["photoelastic_p12"].value) == (0.121, 0.270)
    assert (silicon["photoelastic_p11"].value, silicon["photoelastic_p12"].value,
            silicon["photoelastic_p44"].value) == (-0.094, 0.017, -0.051)
    assert "Dixon" in silica["photoelastic_p11"].source and "Bertholds" in silica["photoelastic_p11"].source
    assert all("Biegelsen" in silicon[k].source for k in ("photoelastic_p11", "photoelastic_p12", "photoelastic_p44"))
