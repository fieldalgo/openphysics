# Added

## English

- `galerkin`: **enclosure radiation with a temperature-dependent conductivity.** `solve_steady_heat(..., thermal_conductivity=ThermalConductivityModel(...), enclosure_radiation=...)` sums the k(T) tangent and the exchange tangent in one Newton solve. Checked against the 1D radial solution of concentric rings by the Kirchhoff transform with k = 3 exp(1e-3 (T - 300 K)): L2 orders 1.991–1.999, finest 1.69e-4 (gate 2e-3), closed exchange ≤ 1.6e-14, 6 Newton iterations at quadratic order; a constant model reproduces the constant-k solve to 2.1e-16. [Radiation exchange between surfaces](docs/packages/galerkin/enclosure_radiation.md#validation).

## 한국어

- `galerkin`: **온도 의존 열전도도와 함께 쓰는 함체 복사.** `solve_steady_heat(..., thermal_conductivity=ThermalConductivityModel(...), enclosure_radiation=...)`는 k(T) 접선과 교환 접선을 더해 한 Newton 풀이로 풉니다. k = 3 exp(1e-3 (T - 300 K))인 동심 고리를 Kirchhoff 변환의 1D 반경 해와 비교했습니다: L2 차수 1.991–1.999, 최종 1.69e-4(관문 2e-3), 닫힌 교환 ≤ 1.6e-14, 이차 수렴 Newton 6회. 상수 모델은 상수 k 풀이를 2.1e-16 안에서 재현합니다. [면 사이 복사 교환](packages/galerkin/enclosure_radiation.md#검증).
