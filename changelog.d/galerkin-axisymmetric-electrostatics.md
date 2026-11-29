# Added

## English

- `galerkin`: **Axisymmetric electrostatics.** `solve_electrostatics` and `capacitance_matrix` take `coordinate_system="axisymmetric"` (default `"cartesian"`, unchanged) and solve on an (r, z) mesh over the full revolution with the exact `2 pi r` measure of the axisymmetric heat solvers. Region permittivities, conductor node sets, the ground, gauges, free charge and the JAX/PyTorch inputs are as in the plane. The axis takes no condition, and a conductor or ground lying only on the axis is rejected. The new `AxisymmetricElectrostaticsResult` gives charges in C and energy in J (`charge`, `stored_energy`, ...), and the capacitance matrix is in F, with the charge and energy routes checked against each other. `physmat` registers the four totals `applied_charge`, `reaction_charge`, `residual_charge` and `free_charge` (C). Validated against coaxial, layered-coaxial, concentric-sphere and parallel-plate closed forms at second order. [Axisymmetric electrostatics](docs/packages/galerkin/electrostatics_axisymmetric.md).

## 한국어

- `galerkin`: **축대칭 정전기.** `solve_electrostatics`와 `capacitance_matrix`가 `coordinate_system="axisymmetric"`(기본값 `"cartesian"`은 그대로)을 받아, 축대칭 열해석과 같은 정확한 `2 pi r` 측도로 (r, z) 메시에서 전체 회전을 풉니다. 영역별 유전율, 도체 절점 집합, 접지, 게이지, 자유 전하, JAX/PyTorch 입력은 평면과 같습니다. 축에는 조건이 필요 없고, 축 위에만 있는 도체나 접지는 거부합니다. 새 `AxisymmetricElectrostaticsResult`는 전하를 C, 에너지를 J로 주고(`charge`, `stored_energy` 등), 정전용량 행렬은 F이며 전하 방식과 에너지 방식을 서로 검사합니다. `physmat`은 총량 네 개 `applied_charge`, `reaction_charge`, `residual_charge`, `free_charge`(C)를 등록합니다. 동축, 다층 동축, 동심구, 평행판 닫힌 형태와 2차 수렴으로 검증했습니다. [축대칭 정전기](packages/galerkin/electrostatics_axisymmetric.md).
