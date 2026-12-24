# Added

## English

- `simcase`: `thermal.steady3d` documents take `preconditioner: "amg"`, galerkin's algebraic multigrid for the iteration of a large solve (optional PyAMG, `galerkin[amg]`). A cube of 1,297,998 nodes takes 123 s instead of 178, at 3.3 GiB instead of 2.7. The default is unchanged. [Usage](docs/packages/simcase/thermal_steady3d.md#large-models-and-the-amg-preconditioner).
- `galerkin`: the result of `solve_steady_heat_3d` has `solver_path`: the preconditioner, the iterations, and whether the system was factorized.

## 한국어

- `simcase`: `thermal.steady3d` 문서가 `preconditioner: "amg"`를 받습니다. 큰 풀이의 반복에 galerkin의 대수 다중격자를 쓰는 선택입니다(선택 설치 PyAMG, `galerkin[amg]`). 절점 1,297,998개인 정육면체가 178초에서 123초로 줄고, 최대 메모리는 2.7에서 3.3 GiB로 늘어납니다. 기본값은 그대로입니다. [사용법](packages/simcase/thermal_steady3d.md#큰-모델과-amg-전처리).
- `galerkin`: `solve_steady_heat_3d`의 결과에 `solver_path`가 있습니다. 전처리, 반복 수, 분해했는지를 알려 줍니다.
