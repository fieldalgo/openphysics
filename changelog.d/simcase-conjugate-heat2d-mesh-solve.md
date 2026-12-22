# Added

## English

- `simcase`: **`conjugate_heat2d_mesh` and `solve_conjugate_heat2d`.** The region mesh `run` meshes for a `thermal.conjugate2d` document, and the solve on it (the corner split, both solves and the result), so a caller can bound the mesh before solving; every result array equals `run`'s. [Conjugate heat](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **`conjugate_heat2d_mesh`와 `solve_conjugate_heat2d`.** `thermal.conjugate2d` 문서에 대해 `run`이 만드는 영역 메시와, 그 메시 위의 풀이(모서리 나누기, 두 풀이, 결과)입니다. 호출하는 쪽이 풀기 전에 메시 크기를 제한할 수 있으며, 결과 배열은 모두 `run`의 것과 같습니다. [공액 열전달](packages/simcase/conjugate_heat.md).
