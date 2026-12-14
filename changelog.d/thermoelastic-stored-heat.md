# Changed

## English

- `simcase.studio`: **a coupled thermo-elastic run's `stored_j` accumulates each interval's change with that interval's capacity.** When the capacity at constant strain changes from interval to interval (E or α tables), `stored_j` starts from the first interval's capacity at t₀ and adds each interval's ρc_ε times its change of temperature. Its differences are then the heat solves' stored heat, and `balance_w` closes against them.

## 한국어

- `simcase.studio`: **연성 열탄성 실행의 `stored_j`가 구간마다 그 구간의 열용량으로 변화를 누적합니다.** 일정 변형률 열용량이 구간마다 바뀌는 경우(E나 α 표)에, `stored_j`는 t₀에서 첫 구간의 열용량으로 시작해 각 구간의 ρc_ε와 온도 변화를 곱한 값을 더합니다. 그러면 그 차이가 열 풀이의 저장 열이 되고 `balance_w`가 그에 맞게 닫힙니다.
