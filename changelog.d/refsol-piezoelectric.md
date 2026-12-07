# Added

## English

- `galerkin-refsol`: **`refsol.piezoelectric`, closed-form linear piezoelectric statics.** A laterally clamped thickness-mode plate (open circuit, short circuit, applied voltage) with the coupling factor k_t^2, uniform and manufactured plane-strain fields with edge tractions and electrode charges, the strain-charge to e-form conversion, PZT-5H and PZT-4 data, and the thickness-mode resonance as a report-only value. Checked by differences of equilibrium and Gauss's law in 50-digit arithmetic, the constitutive law substituted back, k_t^2 three ways and the reduction against the full 3D law. physmat gains `piezoelectric_stress_coefficient`, `piezoelectric_strain_coefficient`, `elastic_compliance`, `surface_charge_density`, `electromechanical_coupling_squared` and `antiresonant_frequency`; `electric_flux_density` now also describes the piezoelectric D. [refsol.piezoelectric](docs/packages/galerkin-refsol/piezoelectric.md).

## 한국어

- `galerkin-refsol`: **선형 압전 정역학 닫힌 꼴 `refsol.piezoelectric`.** 결합 계수 k_t^2를 곁들인 옆이 구속된 두께 모드 판(개방, 단락, 전압 인가), 변의 견인력·전극 전하를 곁들인 균일·제조해 평면 변형률 장, 변형률-전하에서 e 꼴로 변환, PZT-5H·PZT-4 데이터, 보고용 두께 모드 공진. 50자리 산술로 평형과 Gauss 법칙을 차분하고, 구성 법칙을 다시 대입하고, k_t^2를 세 가지로 계산하고, 3D 법칙 전체와 축약을 비교해 확인합니다. physmat에 `piezoelectric_stress_coefficient`, `piezoelectric_strain_coefficient`, `elastic_compliance`, `surface_charge_density`, `electromechanical_coupling_squared`, `antiresonant_frequency`가 더해지고, `electric_flux_density`는 압전체의 D도 설명합니다. [refsol.piezoelectric](packages/galerkin-refsol/piezoelectric.md).
