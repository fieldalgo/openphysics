# Stress-optic waveguide modes

**English** | [한국어](../../locales/ko/pages/packages/galerkin/stress_optic_modes.md)

[galerkin overview](overview.md) · [Waveguide formulation](waveguide_formulation.md) · [Mode power, overlap and coupling](mode_overlap.md)

`galerkin.stress_optic` solves the full-vector guided modes of a strained cross-section. A given
element strain field changes the permittivity of an isotropic photoelastic medium, and the mode
solver takes the resulting anisotropic permittivity tensor. This page is the contract and the
validation record of the first stage. Its criteria were registered before they were measured. The
values below are from `tests/galerkin/test_stress_optic_modes.py` and
`tests/galerkin/test_crosscheck_skfem_stress_optic_modes.py` on Linux, Python 3.13, NumPy 2.5.3,
SciPy 1.18.1 (2026-12-16).

## API

```python
import numpy as np
from galerkin import disk_mesh
from galerkin.stress_optic import photoelastic_permittivity, solve_stress_optic_modes
from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity

mesh = disk_mesh([4.1e-6, 16.4e-6], [4, 8], 16, region_names=("core", "cladding"))   # a fibre, metres
eps = np.where(mesh.regions == 0, 1.4492**2, 1.444**2)
cooled = freeze_temperature(mesh, temperature=np.full(mesh.num_nodes, 300.0))      # from 1300 K, free of stress
right, up, left = mesh.boundary["outer"][[0, 4, 8]]
result = solve_thermoelasticity(
    mesh, cooled, stress_free_temperature=1300.0,
    linear_expansion_coefficient={"core": 1.0e-6, "cladding": 0.55e-6}, youngs_modulus=72e9, poisson_ratio=0.17,
    plane="strain", prescribed_displacement={(int(right), 1): 0.0, (int(left), 1): 0.0, (int(up), 0): 0.0})

modes = solve_stress_optic_modes(
    mesh, relative_permittivity=eps, strain=result.elastic_strain,
    strain_zz=result.strain_zz - result.thermal_strain[:, 0],
    photoelastic_p11=0.121, photoelastic_p12=0.270,
    vacuum_wavelength=1.55e-6, target_effective_index=1.4492, search_mode_count=4)
```

- `relative_permittivity`: the unstrained, isotropic `eps_r = n^2`, a number or one value per
  triangle, real or complex (exp(−iωt): `Im >= 0` is a loss).
- `strain`: `(T, 3)` element strain `(e_xx, e_yy, gamma_xy)`, the layout of galerkin's planar
  mechanics results (`gamma_xy = 2 e_xy`). `strain_zz` is `e_zz`, a number or one per triangle.
- `photoelastic_p11`, `photoelastic_p12`: dimensionless strain-optic coefficients, a number or
  one per triangle. physmat has them for `SiO2` and `Si` (below).
- The remaining arguments are those of `solve_waveguide_modes`. The result is a `WaveguideModes`
  whose `relative_permittivity` is the `(T, 3, 3)` strained tensor. `mode_power`,
  `mode_confinement_factor` (weighted by the real part of the tensor) and the other
  post-processing functions take it.
- `photoelastic_permittivity(...)` returns that tensor alone.

**Which strain.** The photoelastic effect belongs to the mechanical (elastic) strain. The index
change from free thermal expansion is already part of the measured thermo-optic coefficient
`dn/dT`. With a `ThermoelasticResult`, pass `elastic_strain` and the elastic out-of-plane strain
`strain_zz - thermal_strain[:, 0]` (`-alpha Delta T` in plane strain).

## Formulation

The impermeability is `B = eps_r^-1`, and `B0 = I / n^2` before strain. Pockels' strain-optic
law `dB_ij = p_ijkl e_kl` for an isotropic medium (contracted notation, Nye, *Physical Properties
of Crystals*, ch. XIII), with `p44 = (p11 − p12)/2`:

    dB_xx = p11 e_xx + p12 (e_yy + e_zz)      dB_xy = (p11 − p12) gamma_xy / 2
    dB_yy = p11 e_yy + p12 (e_xx + e_zz)      dB_xz = dB_yz = 0
    dB_zz = p11 e_zz + p12 (e_xx + e_yy)

The engine uses the exact inverse `eps_r = (B0 + dB)^-1`: a 2×2 inverse of the transverse block
and a scalar for `zz`. Along a principal axis,
`n_i = n (1 + n^2 dB_ii)^(-1/2) = n − ½ n^3 dB_ii + ⅜ n^5 dB_ii^2 + …`, so to first order
`Delta n_i = −½ n^3 (p11 e_i + p12 (e_j + e_k))`.

A z-invariant cross-section has no `e_xz` or `e_yz`, so the tensor is block diagonal. In the mixed
Nédélec/P1 pencil of the [waveguide formulation](waveguide_formulation.md), the transverse block
weights the edge mass `Mt_eps = ∫ W_e · eps_t W_f` and `eps_zz` weights the nodal mass
`M = ∫ eps_zz N_m N_n`. A symmetric block keeps the pencil transpose-symmetric. Where `dB` is
identically zero, the solve is exactly `solve_waveguide_modes` with the isotropic permittivity.

## Validation (registered criteria and measured values)

| Check | Reference | Criterion | Measured | Status |
|---|---|---|---|---|
| M1 principal index change, n = 1.444 and 3.48 | `−½ n^3 dB` with remainder `⅜ n^5 dB^2` | remainder ≤ 0.4 n^5 dB² per axis | max remainder 1.8e-6 (n = 3.48), 2.0e-7 (n = 1.444) | met |
| M1 tensor with shear, 7 random elements | independent `numpy.linalg.inv` | ≤ 1e-15 relative | 1.7e-16 | met |
| V1-0 reference slab without strain | `refsol.slab` TE0/TM0 | ≤ 1e-12 relative | met | met |
| V1-a strained slab n_eff, s = 2 | exact anisotropic slab dispersion | ≤ 1e-3 relative | TE 2.09e-4, TM 3.26e-4 | met |
| V1-b mesh order (s = 1, 2, 4) | same | last order > 1.8 | TE 1.98, 2.00; TM 1.93, 1.98 | met |
| V1-c strain-induced shift, s = 2 and 4 | same (difference of roots) | ≤ 1e-2 relative | TE 1.39e-3, 3.48e-4; TM 2.83e-5, 5.27e-6 | met |
| V1-d polarisation, s = 1 | — | TE E_x share > 0.99, TM < 0.01 | 0.99763, 2.9e-5 | met |
| V2-a zero strain | `solve_waveguide_modes` | bit for bit | equal (slab, fibre) | met |
| V2-b tensor path with `eps I` | scalar kernel path | ≤ 1e-12 relative | 0 (slab), 1.5e-16 (fibre) | met |
| V3-a local birefringence, FE strain | Lamé + `C |sigma_r − sigma_t|` | relative L2 ≤ 5e-2 at s = 4; order ≥ 0.8 | 4.97e-2, 2.34e-2, 1.15e-2; order 1.02 | met |
| V3-b birefringence of the exact Lamé strain | `C |sigma_r − sigma_t|` | ≤ 1e-3 relative | 3.34e-4 | met |
| V3-c HE11 pair under axisymmetric stress | symmetry (not an independent reference) | split ≤ 1e-9, shift > 1e-6 | split 0 and 2.2e-16; shift −3.56e-4, −3.58e-4 | met |
| V4 scikit-fem 12.0.2 assembly, dense QZ | ElementTriN1 × ElementTriP1, same mesh | ≤ 1e-9 relative | slab TE 7.4e-13, TM 3.0e-14, fibre with shear 3.1e-15 | met |
| P1 physmat coefficients | cited values | exact | equal | met |

Reported, not gated: the strain shifts `n_TE − n_TM` of the V1 slab by 2.70e-3 (reference). The
core's largest local birefringence in V3 is 0 to the printed digits, because the in-plane core
stress is isotropic.

**V1, uniformly strained slab.** An Si film (n = 3.48, 0.22 µm) in SiO2 (1.444), λ = 1.55 µm, with
the meshes of `test_slab_modes.py`. The strain is uniform: `e_xx = 1e-3`, `e_yy = −0.5e-3`,
`e_zz = 0.3e-3`. p is (−0.094, 0.017) in the film and (0.121, 0.270) in the cladding. Each layer is
then orthorhombic with `e_ii = 1/(1/n^2 + dB_ii)`. TE (`E_x(y)`) obeys
`E_x'' + (k0^2 e_xx − beta^2) E_x = 0` with `E_x`, `E_x'` continuous, and the even mode satisfies
`kappa tan(kappa d/2) = gamma`. TM (`H_x(y)`) obeys `H_x''/e_zz + (k0^2 − beta^2/e_yy) H_x = 0` with
`H_x` and `H_x'/e_zz` continuous, so `kappa^2 = (e_zz/e_yy)(k0^2 e_yy − beta^2)` in each layer and
`(kappa/e_zz,f) tan(kappa d/2) = gamma/e_zz,c`. Roots come from bracketing (`brentq`).

**V3, thermal-mismatch fibre.** A core of radius a = 4.1 µm in a cladding of radius 4a, with
`disk_mesh((a, 4a), (4s, 8s), 16s)`. Both have E = 72 GPa and ν = 0.17. α is 1.0e-6 /K in the core
and 0.55e-6 /K in the cladding, and the fibre cools from 1300 K to 300 K. The strain comes from
`solve_thermoelasticity`, plane strain. The closed form is Lamé's composite cylinder (Timoshenko
and Goodier, *Theory of Elasticity*, 3rd ed., §150, with `alpha T → alpha(r) Delta T`): the core
is uniform and in-plane isotropic, and in the cladding
`sigma_r − sigma_t = E/(1−ν) (theta_s − theta_c) a^2/r^2`. Isotropic Hooke gives
`e_1 − e_2 = (1+ν)/E (sigma_1 − sigma_2)`, so the principal birefringence is `C |sigma_r − sigma_t|`
with `C = n^3 (p12 − p11)(1+ν)/(2E) = 3.645e-12 /Pa` for silica.

**Deviation from the registered setup (not a threshold).** The registered setup removed rigid
motion with a centre pin. galerkin prescribes displacements only on the exterior boundary, so the
test fixes `u_y = 0` at `(±b, 0)` and `u_x = 0` at `(0, b)` instead. The radial Lamé field
satisfies all three, and the test asserts that their reactions are below 1e-6 of the thermal load.

## physmat coefficients

| Material | p11 | p12 | p44 | Source |
|---|---|---|---|---|
| `SiO2` | 0.121 | 0.270 | (p11 − p12)/2 | bulk fused silica, 633 nm, as tabulated by R. W. Dixon, J. Appl. Phys. 38, 5149 (1967). Single-mode fibre is lower: 0.113, 0.252 (A. Bertholds and R. Dändliker, J. Lightwave Technol. 6, 17 (1988)) |
| `Si` | −0.094 | 0.017 | −0.051 | D. K. Biegelsen, Phys. Rev. Lett. 32, 1196 (1974), measured at 3.39 µm and commonly used near 1.55 µm |

## Limitations

- **Isotropic photoelastic tensor.** Si is cubic: its `p44 = −0.051` differs from
  `(p11 − p12)/2 = −0.0555`, so the shear response (`dB_xy`) is about 9 % off, and the crystal
  axes are not modelled.
- **The strain does not move the mesh.** Geometric changes of the cross-section are left out;
  mesh motion by displacement is a separate stage.
- NumPy values only (no JAX or PyTorch derivatives); no `ModalPML`, `Bend` or `motion`.
- Mode power uses the field alone. The confinement factor weights by the real part of the tensor.
- No simcase document kind yet.
- The validation uses fixed indices (no dispersion), linear elasticity, and strains up to 1e-3.
