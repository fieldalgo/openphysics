# Added

## English

- `simcase`: **a steady `flow.compressible2d` run says when its flow is still changing at `end_time` (`W-NOT-STEADY`).** A subsonic channel that ran for two transits came back with a mass flux 8 to 13 % off without a word. The run now looks at how fast the density still changes at the end, and says how far the pressure and the force on the wall that moved most went in the last transit. The answers do not change. [Page](docs/packages/simcase/compressible_flow2d.md#when-is-it-steady).
- `galerkin`: the result of `solve_compressible_flow_2d` keeps the force and the normal momentum flux on every boundary tag at each step (`step_time`, `step_boundary_force_per_depth`, `step_boundary_normal_momentum_flux`). [Page](docs/packages/galerkin/compressible_flow.md).

## 한국어

- `simcase`: **정상으로 쓰는 `flow.compressible2d` 실행이 `end_time`에 흐름이 아직 변하고 있으면 알립니다(`W-NOT-STEADY`).** 영역을 두 번 지나는 시간만 돈 아음속 유로는 질량 유속이 말없이 8–13 % 틀렸습니다. 이제 실행이 끝에서 밀도가 얼마나 빨리 변하는지 보고, 가장 많이 움직인 벽의 압력과 힘이 마지막 한 번 지나는 동안 얼마나 변했는지 말합니다. 답은 바뀌지 않습니다. [문서](packages/simcase/compressible_flow2d.md#정상에-이르렀는가).
- `galerkin`: `solve_compressible_flow_2d`의 결과가 걸음마다 경계 태그의 힘과 법선 운동량 유속을 남깁니다(`step_time`, `step_boundary_force_per_depth`, `step_boundary_normal_momentum_flux`). [문서](packages/galerkin/compressible_flow.md).
