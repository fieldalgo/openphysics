# Fixed

## English

- `galerkin`: **the 2D FSI solvers refuse a `prescribed_velocity` entry named "interface".** The coupling sets the fluid's velocity on the interface from the solid, and such an entry was ignored without a word. [2D FSI](docs/packages/galerkin/fsi.md#inputs).

## 한국어

- `galerkin`: **2D FSI 풀이기가 "interface"라는 이름의 `prescribed_velocity` 항목을 거절합니다.** 경계면의 유체 속도는 연성이 고체에서 정합니다. 그런 항목은 아무 말 없이 무시되었습니다. [2D FSI](packages/galerkin/fsi.md#입력).
