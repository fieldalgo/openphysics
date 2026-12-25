# Added

## English

- `simcase` `flow.stokes3d` and `flow.navier_stokes3d`: **the report and the summary give the pressure loss** between the boundaries where fluid enters and leaves, `pressure_loss`, and the mean pressure of each, `mean_pressure`. Only the largest pressure was given, which grows with every refinement at the corner of an inlet. [Pressure loss](docs/packages/simcase/flow3d.md#pressure-loss).

## 한국어

- `simcase` `flow.stokes3d`와 `flow.navier_stokes3d`: **실행의 글과 요약이 압력 손실을 줍니다.** 유체가 들어오는 경계와 나가는 경계 사이의 `pressure_loss`와, 경계마다의 평균 압력 `mean_pressure`입니다. 전에는 가장 큰 압력만 주었는데, 이 값은 입구의 모서리에서 메시를 줄일수록 커집니다. [압력 손실](packages/simcase/flow3d.md#압력-손실).
