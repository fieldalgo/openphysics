# Changed

## English

- `galerkin.cohesive_zone2d`: **the law and the load-path solver are now those of the 3D module.** The results are not bit-identical: in the registered runs the force changes by at most 6.6e-10, in the test file by 1.2e-10 (damage 5.1e-10); in one reload run a dissipation-controlled substep more (125 instead of 124) changes the external work by 2.5e-5. No verdict changes. The result has `softening_zone_element_count`, and fewer than 2 interface elements across the softening zone give a `RuntimeWarning`. A path ends where a part of the body that no support holds comes off (`CohesiveConvergenceError.separated`). [2D cohesive zones](docs/packages/galerkin/cohesive_zone2d.md#one-solver-with-the-3d-module).

## 한국어

- `galerkin.cohesive_zone2d`: **법칙과 하중 경로의 풀이가 이제 3D 모듈과 같은 코드입니다.** 결과가 비트까지 같지는 않습니다. 등록한 실행에서 힘이 최대 6.6e-10, 시험 파일에서 1.2e-10(손상 5.1e-10) 달라집니다. 재하중 실행 하나에서는 소산 제어 하위 단계가 하나 늘어(124개에서 125개) 외부 일이 2.5e-5 달라집니다. 판정은 바뀌지 않습니다. 결과에 `softening_zone_element_count`가 있고, 연화 영역을 가로지르는 계면 요소가 2개보다 적으면 `RuntimeWarning`을 냅니다. 지지가 잡지 않는 부분이 떨어지는 곳에서 경로가 끝납니다(`CohesiveConvergenceError.separated`). [2D 응집 영역](packages/galerkin/cohesive_zone2d.md#3d-모듈과-같은-풀이).
