# Added

## English

- `galerkin`: **transient radiation takes an ambient temperature that changes in time.** In `solve_transient_heat` and `solve_transient_heat_3d` the ambient temperature of `radiation` may be a `callback(time)` (in 2D also `callback(position, outward_normal, time)`), sampled at the end of every step like other time-dependent boundary data, for thermal cycles of the surroundings. A constant callback gives the constant's solve bit for bit; the emissivity stays constant in time, and the steady solves refuse a time-dependent value. Verified against a manufactured lumped history (first order in time), restarted runs, the 2D slab and scikit-fem (2e-15). [Time-dependent ambient temperature](docs/packages/galerkin/thermal_radiation.md#time-dependent-ambient-temperature).

## 한국어

- `galerkin`: **과도 복사가 시간에 따라 변하는 주변 온도를 받습니다.** `solve_transient_heat`와 `solve_transient_heat_3d`에서 `radiation`의 주변 온도가 `callback(time)`(2D는 `callback(position, outward_normal, time)`도)일 수 있으며, 다른 시간 의존 경계 데이터처럼 각 걸음 끝에서 평가해 주변의 열 사이클을 다룹니다. 상수 콜백은 그 상수의 풀이와 비트까지 같고, 방사율은 시간에 대해 상수이며, 정상 풀이는 시간 의존 값을 거부합니다. 제조된 집중 이력(시간 1차), 다시 시작한 실행, 2D 슬래브, scikit-fem(2e-15)으로 검증했습니다. [시간 의존 주변 온도](packages/galerkin/thermal_radiation.md#시간-의존-주변-온도).
