# Changed

## English

- `galerkin`: a piece cut off by broken nodes in `galerkin.phase_field_fracture2d` counts as held only when its
  prescribed components hold all its rigid motions. A piece held in one component along a symmetry line, under a
  traction along it, used to slide silently; it now stops. With `residual_stiffness` 0 such a piece is named even
  when its displacement solve fails first. The resolution and load-step warnings come once per run, after its last
  step (also when it stops), listing the steps (`step_indices`, `load_factors`).
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#inputs-and-refusals).

## 한국어

- `galerkin`: `galerkin.phase_field_fracture2d`에서 부서진 절점으로 잘린 조각은 지정 성분이 그 강체 운동을 모두 잡을 때만
  잡힌 것으로 봅니다. 대칭선을 따라 한 성분만 잡히고 그 방향으로 견인력을 받는 조각은 조용히 미끄러졌지만, 이제 멈춥니다.
  `residual_stiffness`가 0이면 변위 풀이가 먼저 실패해도 그 조각을 말합니다. 해상도와 하중 단계 경고는 실행마다 마지막 단계
  뒤에(멈출 때도) 한 번 나오며 단계를 나열합니다(`step_indices`, `load_factors`).
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#입력과-거부).
