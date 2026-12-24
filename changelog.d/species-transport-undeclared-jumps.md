# Changed

## English

- `galerkin`: **what an undeclared jump can cost in 2D species transport is measured and stated.** The time-data probe compares two quadratures of a datum, and samples inside one step cannot tell every pattern of jumps from a smooth curve (the transient conjugate heat engine delivered up to 7.4 % too little there without a warning). Here the error control rejects those steps: pulses of 0.3, 1 and 3.6 steps at 50 positions within a step, and held-out pulses of 0.55 and 2.3 steps and a double pulse, are within 5e-7 when no warning is given. Pulses of 0.1 step, shorter than a gap between the samples, are registered, not met: 5 of 20 were missed whole without a warning. Declare jumps with `breakpoint_times`. [2D transport of diluted species](docs/packages/galerkin/species_transport.md#solution).

## 한국어

- `galerkin`: **2D 화학종 수송에서 선언하지 않은 도약이 치를 수 있는 값을 재고 밝혔습니다.** 시간 자료 탐침은 자료의 두 구적을 비교하는데, 한 스텝 안의 표본은 모든 도약 형태를 매끄러운 곡선과 구별하지 못합니다(과도 공액 열전달 엔진은 그곳에서 경고 없이 최대 7.4 % 적게 전달했습니다). 여기서는 오차 제어가 그런 스텝을 거부합니다. 한 스텝 안 50개 위치의 0.3, 1, 3.6 스텝 펄스와 보류 집합의 0.55, 2.3 스텝 펄스 및 이중 펄스는 경고가 없을 때 5e-7 안입니다. 표본 사이 간격보다 짧은 0.1 스텝 펄스는 등록, 미충족입니다. 20개 중 5개를 경고 없이 통째로 놓쳤습니다. 도약은 `breakpoint_times`로 선언하십시오. [2D 희석 화학종 수송](packages/galerkin/species_transport.md#풀이).
