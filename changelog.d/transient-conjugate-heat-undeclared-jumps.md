# Changed

## English

- `galerkin`: **what an undeclared jump can cost in transient conjugate heat is measured and stated.** The time-data probe compares two quadratures of a load, and samples inside one step cannot tell every pattern of jumps from a smooth curve. Pulses of 1 W/m² (flux) and 1 W/m³ (source) of 0.3, 1 and 3.6 steps, at 50 positions within a step, were up to 7.4 % short and 12.8 % in excess without a warning; a double pulse up to 21 % short; pulses of 0.1 step were missed whole in 5 of 20 runs. These are registered, not met, and the advice is to give the switching times as `breakpoint_times`. [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md#time-dependent-data).

## 한국어

- `galerkin`: **과도 공액 열전달에서 선언하지 않은 도약이 치를 수 있는 값을 재고 밝혔습니다.** 시간 자료 탐침은 하중의 두 구적을 비교하는데, 한 단계 안의 표본은 모든 도약 형태를 매끄러운 곡선과 구별하지 못합니다. 한 단계 안 50개 위치에서 시작한 0.3, 1, 3.6 단계 길이의 1 W/m²(열유속)과 1 W/m³(열원) 펄스는 경고 없이 최대 7.4 % 부족하고 12.8 % 초과했습니다. 이중 펄스는 최대 21 % 부족했고, 0.1 단계 펄스는 20번 중 5번 통째로 놓쳤습니다. 이는 등록, 미충족으로 기록했고, 바뀌는 시각을 `breakpoint_times`로 주라고 권합니다. [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md#시간에-따른-자료).
