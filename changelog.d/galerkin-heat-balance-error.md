# Added

## English

- `galerkin`: **A 3D steady heat solve refused at its heat balance says by how much.** The `ValueError` that `solve_steady_heat_3d` raises when the normalized heat balance exceeds `1e-10` now carries the value that failed as `balance_error` (|the sum of the nodal heat rates| over the sum of their magnitudes). Its message and type are unchanged. `simcase.solve_steady_heat3d` passes it on, and Studio's CAD heat route reports it as `CAD_HEAT` with reason `balance`. [3D steady heat](docs/packages/galerkin/thermal3d.md).

## 한국어

- `galerkin`: **열수지에서 거부된 3D 정상 열해석이 얼마나 벗어났는지 알려 줍니다.** `solve_steady_heat_3d`가 정규화 열수지가 `1e-10`을 넘어 던지는 `ValueError`에 실패한 값을 `balance_error`(절점 열량 합의 크기를 그 크기들의 합으로 나눈 값)로 붙입니다. 메시지와 타입은 그대로입니다. `simcase.solve_steady_heat3d`가 이 값을 그대로 넘기고, Studio의 CAD 열해석 경로는 이를 이유 `balance`의 `CAD_HEAT`로 알립니다. [3D 정상 열전도](packages/galerkin/thermal3d.md).
