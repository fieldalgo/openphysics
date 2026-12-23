# Fixed

## English

- `galerkin`: **`solve_fsi_steady_2d` refuses a fully enclosed fluid,** as `solve_transient_fsi_2d` already did. When every fluid boundary tag carries a prescribed velocity and the solid closes the rest, the pressure level is fixed only by a gauge. The solid's load then depends on that arbitrary level. The solver used to accept such a mesh. [2D FSI](docs/packages/galerkin/fsi.md#inputs).

## 한국어

- `galerkin`: **`solve_fsi_steady_2d`가 완전히 갇힌 유체를 거절합니다.** `solve_transient_fsi_2d`는 이미 그렇게 했습니다. 유체의 모든 경계 태그에 속도가 지정되고 나머지를 고체가 막으면, 압력 수준은 기준값으로만 정해집니다. 그러면 고체의 하중이 그 임의의 수준에 따라 달라집니다. 이 풀이기는 이전에 그런 격자를 받아들였습니다. [2D FSI](packages/galerkin/fsi.md#입력).
