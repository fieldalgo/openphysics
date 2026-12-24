# Added

## English

- `galerkin`, `simcase`: **`species.transport2d` with `"fixed"` steps says when they are too long (`W-TIME-STEP`).** A front that passed a point in two steps was 49 % off there without a word. The run adds up the error that the integrator already estimates for each step (`step_error_estimates` of the result) and warns above 4 % of a species' largest concentration. The solutions do not change; the default, `"adaptive"`, is not affected. [Page](docs/packages/simcase/species_transport2d.md#results).

## 한국어

- `galerkin`, `simcase`: **`"fixed"` 걸음의 `species.transport2d`가 걸음이 너무 길면 알립니다(`W-TIME-STEP`).** 두 걸음 만에 한 점을 지나간 전선은 그곳에서 말없이 49 % 틀렸습니다. 실행이 적분기가 걸음마다 이미 어림하던 오차(결과의 `step_error_estimates`)를 더해, 한 화학종의 가장 큰 농도의 4 %를 넘으면 경고합니다. 해는 바뀌지 않고, 기본값 `"adaptive"`는 그대로입니다. [문서](packages/simcase/species_transport2d.md#결과).
