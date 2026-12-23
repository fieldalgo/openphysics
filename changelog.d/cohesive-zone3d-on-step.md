# Added

## English

- `galerkin`, `simcase`: `solve_cohesive_zone_3d` and the now public `simcase.solve_cohesive3d` take `on_step(done, count)`, called after each converged step to show progress or to cancel. Results are bit-identical with and without it. [Delamination of a 3D interface](docs/packages/simcase/mechanics_cohesive3d.md).

## 한국어

- `galerkin`, `simcase`: `solve_cohesive_zone_3d`와 이제 공개된 `simcase.solve_cohesive3d`가 `on_step(done, count)`를 받습니다. 수렴한 걸음마다 불리며 진행을 보이거나 취소하는 데 씁니다. 주든 주지 않든 결과는 비트까지 같습니다. [3D 계면의 박리](packages/simcase/mechanics_cohesive3d.md).
