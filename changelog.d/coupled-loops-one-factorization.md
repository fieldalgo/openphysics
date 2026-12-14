# Changed

## English

- `simcase`: **the coupled transient loops solve every heat iterate against one factorization.** `solve_transient_joule3d_coupled`, and `solve_transient_thermoelastic3d_coupled` when the caller gives `heat_run` (no table of E or α, so the capacity is fixed), run their Picard loops inside one galerkin transient solve through `interval_iteration`. Each iterate's heat solve reuses that solve's factorization instead of assembling and factorizing again. The checks of `solve_transient_heat3d` (finite, above 0 K, each interval's level error) run once per interval, on the accepted iterate that the record keeps. Results equal the earlier path to rounding, and iteration counts are unchanged. A thermo-elastic run with E or α tables keeps a heat solve per iterate, since its capacity changes.

## 한국어

- `simcase`: **연성 과도 반복이 모든 열 반복을 인수분해 하나로 풉니다.** `solve_transient_joule3d_coupled`와, 호출하는 쪽이 `heat_run`을 줄 때의 `solve_transient_thermoelastic3d_coupled`(E나 α 표가 없어 열용량이 고정된 경우)는 `interval_iteration`을 통해 galerkin 과도 풀이 한 번 안에서 Picard 반복을 돕니다. 각 반복의 열 풀이는 조립과 인수분해를 다시 하지 않고 그 풀이의 인수분해를 다시 씁니다. `solve_transient_heat3d`의 검사(유한성, 0 K 초과, 구간별 수준 오차)는 기록이 담는, 받아들인 반복에 대해 구간마다 한 번 합니다. 결과는 이전 경로와 반올림 안에서 같고 반복 횟수도 그대로입니다. E나 α 표가 있는 열탄성 실행은 열용량이 바뀌므로 반복마다 열 풀이를 따로 합니다.
