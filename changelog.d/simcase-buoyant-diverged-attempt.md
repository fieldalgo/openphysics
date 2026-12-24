# Fixed

## English

- `simcase` `thermal.buoyant2d`: a run whose first attempt at full gravity diverged and that then converged with gravity in steps is saved again. The residual of that attempt was NaN, which the summary refused ("Out of range float values are not JSON compliant"); it is now `null`. [Results](docs/packages/simcase/buoyant_flow.md#results).

## 한국어

- `simcase` `thermal.buoyant2d`: 중력을 한 번에 준 첫 시도가 발산하고 중력을 나눠 올려 수렴한 실행도 이제 저장됩니다. 그 시도의 잔차가 NaN이어서 요약이 «Out of range float values are not JSON compliant»로 멈췄습니다. 이제 `null`입니다. [결과](packages/simcase/buoyant_flow.md#결과).
