# Added

## English

- `galerkin` 3D thermoelasticity: **`ThermoelasticOperator3D(..., reuse_factorization=True)` solves every later call with a kept factorization at once**, without iterating first and without asking `first_pause` again. A later call whose iteration would have gone to the factorization keeps its bits; one whose iteration would have been accepted moves within that iteration's tolerance. The default, `False`, is unchanged. [3D thermoelasticity](docs/packages/galerkin/thermoelasticity3d.md).

## 한국어

- `galerkin` 3D 열탄성: **`ThermoelasticOperator3D(..., reuse_factorization=True)`는 이후 호출을 간직한 인수분해로 곧바로 풉니다.** 먼저 반복하지 않고 `first_pause`도 다시 묻지 않습니다. 반복이 인수분해로 넘어갔을 이후 호출은 비트를 지키고, 반복이 받아들여졌을 호출은 그 반복의 허용오차 안에서 움직입니다. 기본값 `False`는 바뀌지 않습니다. [3D 열탄성](packages/galerkin/thermoelasticity3d.md).
