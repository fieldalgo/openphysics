# Added

## English

- `refsol`: **a plug flow over a thin wall after an inlet step.** `PlugFlowWall` gives the bulk temperature history at a station. It is derived by a Laplace transform in t and x, with the inversion in s done exactly and one numerical inversion, by fixed Talbot or by de Hoog. The two inversions agree to 5.3e-13, and an independent finite-volume run of the same model agrees to 1.4e-5 at order 2.0. [Package overview](docs/packages/galerkin-refsol/overview.md).
- `galerkin`: **transient conjugate heat: the plug-flow wall and the lumped block.**
  - Against that solution, the bulk temperature history over a thin wall is within 0.152% at Pe = 1e3 (gate 2%). The two finest meshes differ by 0.097%.
  - A copper block cooled by air cools at its steady-h rate to 1e-4 (gate 1%).
  - A frozen flow no longer re-assembles its operator at every stage. Results are bitwise unchanged, and runs are about four times faster.

  **Registered, not met:** the halving of the plug-flow error at Pe × 4 (0.15215% against 0.15218%). The case is self-similar, so the error left is the mesh's, not the model's. [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md#validation).

## 한국어

- `refsol`: **입구 계단 뒤 얇은 벽 위의 플러그 유동이 생겼습니다.** `PlugFlowWall`은 한 지점의 평균 온도 이력을 줍니다. t와 x의 Laplace 변환으로 유도하며, s에 대한 역변환은 정확하게, 남은 수치 역변환 하나는 고정 Talbot이나 de Hoog로 합니다. 두 역변환은 5.3e-13까지 일치하고, 같은 모형의 독립 유한체적 계산은 1.4e-5까지, 차수 2.0으로 일치합니다. [패키지 개요](packages/galerkin-refsol/overview.md).
- `galerkin`: **과도 공액 열전달에 플러그 유동 벽과 집중 블록 검증이 생겼습니다.**
  - 그 해와 비교한 얇은 벽 위의 평균 온도 이력은 Pe = 1e3에서 0.152% 이내입니다(기준 2%). 가장 고운 두 메시의 차이는 0.097%입니다.
  - 공기로 식는 구리 블록은 정상 h의 냉각률을 1e-4까지 따릅니다(기준 1%).
  - 고정 유동은 이제 단계마다 연산자를 다시 조립하지 않습니다. 결과는 비트 단위로 같고, 계산은 약 4배 빠릅니다.

  **등록, 미충족:** Pe × 4에서 플러그 유동 오차의 절반(0.15218%에 대해 0.15215%). 이 경우는 자기 닮음이라 남은 오차는 모형이 아니라 메시의 것입니다. [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md#검증).
