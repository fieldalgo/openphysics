# Added

## English

- Studio: the 2D physics routes (`/api/physics2d/check` and `/api/physics2d/run`) run `mechanics.phase_field_fracture2d` through its own adapter, on the kind's mesh and solve: a record of the converged load factors (the damage and the displacement at up to 101 steps, the reactions and energies at every step), its load–displacement curve, a path that stops kept with its converged steps, and the estimated cost. [Studio: 2D physics](docs/packages/simcase/workspace.md#2d-physics).

## 한국어

- Studio: 2D 물리 경로(`/api/physics2d/check`, `/api/physics2d/run`)가 `mechanics.phase_field_fracture2d`를 전용 어댑터로, 이 종류의 메시와 풀이로 실행합니다: 수렴한 하중 계수의 기록(최대 101걸음의 손상과 변위, 모든 걸음의 반력과 에너지), 하중–변위 곡선, 수렴한 걸음을 남기는 멈춘 경로, 추정 비용. [Studio: 2D 물리](packages/simcase/workspace.md#2d-물리).
