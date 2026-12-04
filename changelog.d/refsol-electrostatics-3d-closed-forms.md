# Added

## English

- `refsol`: **3D capacitances in F.** `refsol.electrostatics` adds three closed forms:
  - `concentric_sphere_capacitance(position=(a, b))`, 4π ε0 εr ab/(b − a);
  - `layered_plate_capacitance(thickness, relative_permittivity, length=(lx, ly))`, ε0 lx ly / Σ h_k/ε_k, for any number of layers;
  - `two_shell_capacitance_matrix(position=(a, b, c), relative_permittivity=(ε1, ε2))`, the 2 × 2 Maxwell matrix of an inner sphere and a middle sphere against a grounded outer sphere.

  Complex permittivities (exp(−iωt)) give complex values. Their tests rebuild each value by integrating the elastance numerically and by Gauss's law, to 1e-12. [Electrostatics](docs/packages/galerkin/electrostatics.md).

## 한국어

- `refsol`: **F 단위 3D 정전 용량.** `refsol.electrostatics`에 닫힌 해 세 개가 추가됩니다.
  - `concentric_sphere_capacitance(position=(a, b))`: 4π ε0 εr ab/(b − a).
  - `layered_plate_capacitance(thickness, relative_permittivity, length=(lx, ly))`: ε0 lx ly / Σ h_k/ε_k이며 층 수는 제한이 없습니다.
  - `two_shell_capacitance_matrix(position=(a, b, c), relative_permittivity=(ε1, ε2))`: 접지된 바깥 구에 대한 안쪽 구와 가운데 구의 2 × 2 Maxwell 행렬입니다.

  복소 유전율(exp(−iωt))을 주면 복소 값을 반환합니다. 테스트는 각 값을 elastance 수치 적분과 가우스 법칙으로 다시 구해 1e-12 이내로 비교합니다. [정전기](packages/galerkin/electrostatics.md).
