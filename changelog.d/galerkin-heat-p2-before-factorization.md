# Added

## English

- `galerkin` 3D steady heat: **`solve_steady_heat_3d(..., element_order=2)` takes `before_factorization`.** `before_factorization(free)` is asked with the free unknowns just before the factorization that follows an iteration that was not accepted; what it raises ends the solve and nothing is factored, and a return lets the factorization go on to the same bits. [Steady heat conduction on tetrahedral meshes](docs/packages/galerkin/thermal3d.md).

## 한국어

- `galerkin` 3D 정상 열: **`solve_steady_heat_3d(..., element_order=2)`가 `before_factorization`을 받습니다.** `before_factorization(free)`는 받아들여지지 않은 반복 뒤의 인수분해 바로 앞에서 자유 미지수의 수로 묻습니다. 이것이 예외를 내면 풀이가 끝나고 아무것도 인수분해하지 않으며, 돌아오면 같은 비트로 인수분해가 이어집니다. [사면체 메시의 정상 열전도](packages/galerkin/thermal3d.md).
