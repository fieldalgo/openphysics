# Changed

## English

- `simcase`: **a 3D flow inlet carries the flow rate it prescribes, whichever of inlet and walls is written first; results of documents with the walls first change.** `flow.stokes3d`, `flow.navier_stokes3d` and the flow of `thermal.conjugate3d` lost 8 to 21 % of a 1 × 1 mm duct's flow in that order. The velocity normal to the inlet is now multiplied by one factor (at most 1.5, `velocity_factor` in the summary's `prescribed_flow`) that restores the flow. Documents with the inlet first are unchanged bit for bit. Beyond 1.5 nothing is changed and `W-PRESCRIBED-FLOW` warns. Write the walls first: with the inlet first, fluid crosses walls that are not parallel to its velocity, and a leak above 1 % now adds the same warning, in 2D too. [Shared edges](docs/packages/simcase/flow3d.md#shared-edges-the-order-of-prescribed_velocity-decides).

## 한국어

- `simcase`: **3D 유동 입구가 벽과 입구 중 무엇을 먼저 적든 적은 유량을 흘립니다. 벽을 먼저 적은 문서의 결과가 바뀝니다.** `flow.stokes3d`, `flow.navier_stokes3d`와 `thermal.conjugate3d`의 유동은 그 순서에서 1 × 1 mm 덕트 유량의 8~21 %를 잃었습니다. 이제 입구에 수직인 속도에 유량을 되돌리는 비율 하나(최대 1.5, 요약 `prescribed_flow`의 `velocity_factor`)를 곱합니다. 입구를 먼저 적은 문서는 비트까지 전과 같습니다. 1.5를 넘어야 하면 바꾸지 않고 `W-PRESCRIBED-FLOW`로 경고합니다. 벽을 먼저 적으세요. 입구를 먼저 적으면 입구의 속도와 나란하지 않은 벽으로 유체가 새며, 1 %를 넘으면 이제 2D에서도 같은 경고를 더합니다. [공유 모서리](packages/simcase/flow3d.md#공유-모서리-prescribed_velocity의-순서가-정함).
