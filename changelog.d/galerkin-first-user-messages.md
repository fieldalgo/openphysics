# Fixed

## English

- `galerkin`: **a 3D heat or thermoelectric solve given a face tag as a `prescribed_temperature` key says how to write its nodes**, instead of "Dirichlet node indices must be integers". The large-deformation warning of `critical_speeds_3d` advises a sweep; it named a `static_deformation` that the function does not take. The first examples of [thermoelectric cooling](docs/packages/galerkin/thermoelectric3d.md) and [electrostatic actuation](docs/packages/galerkin/electrostatic_actuation.md) build their mesh and run as printed.

## 한국어

- `galerkin`: **3D 열이나 열전 풀이의 `prescribed_temperature` 키에 면 태그를 주면 절점을 적는 법을 알려 줍니다.** 전에는 «Dirichlet node indices must be integers»만 나왔습니다. `critical_speeds_3d`의 큰 변형 경고는 속도를 훑으라고 안내합니다. 전에는 그 함수가 받지 않는 `static_deformation`을 권했습니다. [열전 냉각](packages/galerkin/thermoelectric3d.md)과 [정전 구동](packages/galerkin/electrostatic_actuation.md)의 첫 예제가 메시까지 만들어 그대로 실행됩니다.
