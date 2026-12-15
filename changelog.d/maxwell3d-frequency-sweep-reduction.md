# Added

## English

- galerkin: **broadband frequency sweeps of the driven 3D Maxwell solver by model reduction.** `galerkin.maxwell3d.sweep_scattering_3d` returns S over many frequencies (TE10 or TEM modal ports, absorbing faces, frequency-independent complex ε_r) from a reduced model: multipoint Hermite moment matching (field and k0-derivative from one factorization per sample), a real basis with a congruence projection (S = Sᵀ, semidefinite terms kept), and samples added greedily by the relative residual until `relative_tolerance`. `ScatteringSweep3DResult.evaluate` gives S at other frequencies in the band. Against the per-frequency solver max |ΔS| 5.6e-14; against blind independent scikit-fem values 4.0e-12. Whitney edges only; the residual is an estimate, not a bound. [Driven 3D field](docs/packages/galerkin/maxwell3d.md).
- Tests: **stored blind scikit-fem direct sweep of a coax with a dielectric section** (41 frequencies, lossless and lossy), `tests/galerkin/reference_values/scikit-fem/maxwell3d_sweep_coax_section.json`. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- galerkin: **모델 축소로 하는 구동 3D Maxwell 풀이의 광대역 주파수 스윕.** `galerkin.maxwell3d.sweep_scattering_3d`는 축소 모델로 여러 주파수의 S를 돌려줍니다(TE10 또는 TEM 모드 포트, 흡수면, 주파수에 무관한 복소 ε_r). 다점 Hermite 모멘트 정합(표본마다 인수분해 한 번으로 장과 k0 미분), 합동 투영을 쓰는 실수 기저(S = Sᵀ, 반정치 항 유지), 상대 잔차가 `relative_tolerance`에 닿을 때까지 탐욕적으로 더하는 표본을 씁니다. `ScatteringSweep3DResult.evaluate`는 대역 안 다른 주파수의 S를 줍니다. 주파수별 풀이 대비 최대 |ΔS| 5.6e-14, 독립 scikit-fem 맹검 값 대비 4.0e-12. Whitney 변만, 잔차는 한계가 아니라 추정값입니다. [구동 3D 장](packages/galerkin/maxwell3d.md).
- 시험: **유전체 단면이 있는 동축의 scikit-fem 맹검 직접 스윕 저장값**(41개 주파수, 무손실·손실), `tests/galerkin/reference_values/scikit-fem/maxwell3d_sweep_coax_section.json`. [저장된 기준값](stored-reference-values.md).
