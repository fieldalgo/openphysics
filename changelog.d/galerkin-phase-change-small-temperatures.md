# Fixed

## English

- `galerkin.phase_change`: **the first prescribed temperature is checked against the initial one also below 1 K**, in `solve_phase_change_heat` and `solve_phase_change_heat_regions` (nodal and by-region starts). The tolerance was 32 eps of at least 1 K, so with temperatures of about 1e-12 K a mismatch of 1e-3 of the rise passed. It is now 32 eps of the largest temperature of the problem (initial, solidus, liquidus, prescribed at any time) where that is below 1 K, and unchanged above. Accepted inputs give the same results. [Phase change](docs/packages/galerkin/phase_change.md).

## 한국어

- `galerkin.phase_change`: `solve_phase_change_heat`와 `solve_phase_change_heat_regions`(노드별·영역별 시작) 모두 **1 K보다 낮은 온도에서도 첫 지정 온도를 초기 온도와 제대로 비교합니다.** 허용 차가 최소 1 K의 32 eps였기 때문에, 온도가 1e-12 K 정도이면 온도 차의 1000분의 1만큼 어긋나도 통과했습니다. 이제 문제의 가장 큰 온도(초기, 고상선, 액상선, 모든 시각의 지정 온도)가 1 K보다 낮으면 그 값의 32 eps를 쓰고, 1 K 이상이면 전과 같습니다. 받아들인 입력의 결과는 같습니다. [상변화](packages/galerkin/phase_change.md).
