# Added

## English

- `galerkin`: **a submodel names the loads and supports that it lacks.** `solve_submodel_elasticity_3d` and `solve_submodel_steady_heat_3d` compare the external forces or heat rates of the piece with those of the global model and give a `SubmodelLoadWarning` with the place, axis and size of what is missing, reversed or too large. The result says how many global vertices were compared and which faces could not be. [Forgotten loads and supports](docs/packages/galerkin/submodel3d.md#forgotten-loads-and-supports).
- `galerkin`: exported FMUs refuse inputs that are not finite and steps that do not start at the time the unit has reached. `solve_cyclic_elasticity_3d` without any load gives a `NoLoadWarning`.

## 한국어

- `galerkin`: **부분 모델이 빠뜨린 하중과 지지를 알립니다.** `solve_submodel_elasticity_3d`와 `solve_submodel_steady_heat_3d`는 조각의 외력이나 열량을 전체 모델과 비교해, 빠졌거나 반대이거나 너무 큰 것의 자리, 축, 크기를 `SubmodelLoadWarning`으로 알립니다. 결과에는 비교한 꼭짓점의 수와 비교하지 못한 면이 있습니다. [빠뜨린 하중과 지지](packages/galerkin/submodel3d.md#빠뜨린-하중과-지지).
- `galerkin`: 내보낸 FMU는 유한하지 않은 입력과, 도달한 시각에서 시작하지 않는 간격을 거부합니다. 하중이 없는 `solve_cyclic_elasticity_3d`는 `NoLoadWarning`을 냅니다.
