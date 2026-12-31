# Added

## English

- `galerkin`: **2D transient conjugate heat transfer.** `solve_transient_conjugate_heat` solves `rho_c (dT/dt + u . grad T) - div(k grad T) = Q` through solid and fluid regions together in time, on the meshes and with the inputs of `solve_conjugate_heat`. Supported:
  - P1 or P2 temperature, with SUPG and a consistent mass term;
  - TR-BDF2 with error-controlled (the default) or fixed steps, or backward Euler;
  - a frozen flow result or a velocity that varies in time;
  - loads that vary in time.

  `TransientConjugateHeatResult` returns every step's heat balance and the run totals, the temperature's excursion outside the data's range, and the factorization count. `ExcursionWarning` and `HeatCapacityRangeWarning` flag likely mistakes. Registered before the code:
  - backward Euler equals `solve_transient_heat` to 1.5e-14;
  - the long-time state equals the steady engine to 3e-13 (chip) and 5e-12 (plates);
  - the two-layer wall with a flow converges at L2 orders 1.97 (P1) and 2.99 (P2);
  - TR-BDF2 keeps order 2 with a velocity that varies in time and SUPG;
  - every step closes to 1e-10.

  **Registered, not met:**
  - the G3a P1 max error, 0.080 K for 0.05 K at `n = 16`;
  - the G1b inequality between TR-BDF2 and refined backward Euler, 1.0959e-2 K against 1.0952e-2 K.

  The 2D steady engine's velocity helpers moved unchanged into the shared conjugate-heat module; steady results are bitwise unchanged. [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md).

## 한국어

- `galerkin`: **2D 과도 공액 열전달이 생겼습니다.** `solve_transient_conjugate_heat`는 `rho_c (dT/dt + u . grad T) - div(k grad T) = Q`를 고체와 유체 영역에서 함께 시간에 따라 풉니다. 메시와 입력은 `solve_conjugate_heat`와 같습니다. 지원하는 것:
  - SUPG와 일관된 질량 항이 있는 P1·P2 온도;
  - 오차 제어 단계(기본값)나 고정 단계의 TR-BDF2, 또는 후진 오일러;
  - 고정 유동 결과나 시간에 따라 바뀌는 속도;
  - 시간에 따라 바뀌는 하중.

  `TransientConjugateHeatResult`는 단계마다의 열 수지와 실행 합, 자료 범위를 벗어난 온도의 양, 분해 횟수를 돌려줍니다. `ExcursionWarning`과 `HeatCapacityRangeWarning`이 실수일 가능성을 알립니다. 코드보다 먼저 등록한 기준대로:
  - 후진 오일러는 `solve_transient_heat`와 1.5e-14까지 같습니다;
  - 긴 시간의 상태는 정상 엔진과 3e-13(칩), 5e-12(평판)까지 같습니다;
  - 유동이 있는 두 층 벽은 L2 차수 1.97(P1), 2.99(P2)로 수렴합니다;
  - TR-BDF2는 시간에 따라 바뀌는 속도와 SUPG에서도 2차를 유지합니다;
  - 모든 단계가 1e-10까지 닫힙니다.

  **등록, 미충족:**
  - G3a P1 최대 오차, `n = 16`에서 0.05 K 기준에 0.080 K;
  - TR-BDF2와 세분한 후진 오일러 사이의 G1b 부등식, 1.0952e-2 K에 대해 1.0959e-2 K.

  2D 정상 엔진의 속도 보조 함수는 바뀌지 않은 채 공유 공액 열전달 모듈로 옮겼고, 정상 결과는 비트 단위로 같습니다. [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md).
