# Fixed

## English

- `galerkin.cohesive_zone2d`, `cohesive_zone3d`: a path stops where a part of the body that no support holds comes off (`CohesiveConvergenceError.separated`). In 3D such steps used to be returned as converged, with forces up to 1e16 N, and Newton could jump to one before the separation. Paths whose supports hold both parts give the same results as before. [Solution](docs/packages/galerkin/cohesive_zone3d.md#solution).

## 한국어

- `galerkin.cohesive_zone2d`, `cohesive_zone3d`: 지지가 잡지 않는 부분이 떨어지는 곳에서 경로가 멈춥니다(`CohesiveConvergenceError.separated`). 3D에서는 전에 그런 단계가 최대 1e16 N의 힘과 함께 수렴한 결과로 나왔고, 분리되기 전에도 Newton 방법이 그 상태로 건너뛸 수 있었습니다. 지지가 두 부분을 모두 잡는 경로의 결과는 전과 같습니다. [풀이](packages/galerkin/cohesive_zone3d.md#풀이).
