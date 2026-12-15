# Added

## English

- galerkin: **broadband TM0 frequency sweeps by model reduction.** `galerkin.axisymmetric_tm0.sweep_axisymmetric_tm0` takes the inputs of `solve_axisymmetric_tm0` (coaxial and radial ports, open boundary, magnetic walls, conductivity, reference impedances) and returns S over many frequencies from a reduced model: full solves at greedily chosen samples by the public solver's path, a real basis with a congruence projection (S = Sᵀ), and affine terms whose port and open-boundary coefficients are evaluated per frequency. `AxisymmetricTM0SweepResult.evaluate` gives S inside the band. The public solver's results are unchanged (byte-identical on recorded cases). Against blind independent scikit-fem values the reduced model is within 1.6e-9; the public direct solve differs by 1.4e-9, above its registered 1e-9 (reported). [Axisymmetric TM0](docs/packages/galerkin/axisymmetric_tm0.md).
- Tests: **stored blind scikit-fem axisymmetric TM0 sweep of a coax with a dielectric section** (41 frequencies, lossless and conducting), `tests/galerkin/reference_values/scikit-fem/axisymmetric_tm0_sweep_coax_section.json`. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- galerkin: **모델 축소로 하는 광대역 TM0 주파수 스윕.** `galerkin.axisymmetric_tm0.sweep_axisymmetric_tm0`는 `solve_axisymmetric_tm0`의 입력(동축·방사 포트, 열린 경계, 자기 벽, 전도도, 기준 임피던스)을 받아 축소 모델로 여러 주파수의 S를 돌려줍니다. 탐욕적으로 고른 표본에서 공개 풀이와 같은 경로로 전체 풀이를 하고, 합동 투영을 쓰는 실수 기저(S = Sᵀ)와, 포트·열린 경계 계수를 주파수마다 계산하는 아핀 항을 씁니다. `AxisymmetricTM0SweepResult.evaluate`는 대역 안의 S를 줍니다. 공개 풀이의 결과는 바뀌지 않았습니다(기록한 사례에서 바이트 단위로 같음). 독립 scikit-fem 맹검 값 대비 축소 모델은 1.6e-9 이내이고, 공개 직접 풀이는 1.4e-9 차이로 등록 기준 1e-9를 넘습니다(보고). [축대칭 TM0](packages/galerkin/axisymmetric_tm0.md).
- 시험: **유전체 단면이 있는 동축의 scikit-fem 축대칭 TM0 맹검 스윕 저장값**(41개 주파수, 무손실·전도), `tests/galerkin/reference_values/scikit-fem/axisymmetric_tm0_sweep_coax_section.json`. [저장된 기준값](stored-reference-values.md).
