# Added

## English

- `galerkin`: **stress-optic (photoelastic) modes of a strained cross-section.** `galerkin.stress_optic.solve_stress_optic_modes` takes an element strain field, such as the elastic strain of galerkin's plane-strain thermoelastic result on the same mesh, plus isotropic p11 and p12. It solves the full-vector modes with the strained, block-diagonal permittivity tensor `(I/n^2 + dB)^-1`; `photoelastic_permittivity` returns that tensor. The mode kernel and `mode_confinement_factor` accept the tensor, and physmat adds photoelastic coefficients for SiO2 (Dixon 1967) and Si (Biegelsen 1974). Every criterion was registered before measurement and is met:
  - a uniformly strained Si/SiO2 slab against the exact anisotropic TE/TM dispersion: n_eff error 2.1e-4 and 3.3e-4 at s = 2, second order, strain shift within 1.4e-3;
  - zero strain bit for bit;
  - a thermal-mismatch fibre against Lamé and `C (sigma_r − sigma_t)`: birefringence error 1.15e-2, order 1.02;
  - a scikit-fem assembly within 7.4e-13.

  The tensor is isotropic, the mesh does not move, NumPy only. [Stress-optic waveguide modes](docs/packages/galerkin/stress_optic_modes.md).

## 한국어

- `galerkin`: **변형된 단면의 응력-광학(광탄성) 모드.** `galerkin.stress_optic.solve_stress_optic_modes`는 요소 변형률장(예: 같은 메시에서 galerkin 평면 변형률 열탄성 결과의 탄성 변형률)과 등방성 p11, p12를 받습니다. 변형된 블록 대각 유전율 텐서 `(I/n^2 + dB)^-1`로 전체 벡터 모드를 풀며, `photoelastic_permittivity`는 그 텐서를 돌려줍니다. 모드 커널과 `mode_confinement_factor`가 텐서를 받고, physmat에 SiO2(Dixon 1967)와 Si(Biegelsen 1974)의 광탄성 계수가 추가됩니다. 측정 전에 등록한 기준을 모두 충족합니다.
  - 균일 변형 Si/SiO2 슬래브를 정확한 이방성 TE/TM 분산식과 비교: s = 2에서 n_eff 오차 2.1e-4, 3.3e-4, 2차 수렴, 변형 이동 1.4e-3 이내.
  - 변형 0에서 비트 단위 일치.
  - 열팽창 불일치 광섬유를 Lamé 해와 `C (sigma_r − sigma_t)`와 비교: 복굴절 오차 1.15e-2, 차수 1.02.
  - scikit-fem 조립과 7.4e-13 이내.

  텐서는 등방이고, 메시는 움직이지 않으며, NumPy 값만 받습니다. [응력-광학 도파 모드](packages/galerkin/stress_optic_modes.md).
