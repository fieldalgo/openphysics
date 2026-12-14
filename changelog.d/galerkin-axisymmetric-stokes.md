# Added

## English

- `galerkin`, `physmat`: **axisymmetric Stokes and Navier–Stokes flow.** `solve_stokes` and `solve_navier_stokes` take `coordinate_system="axisymmetric"`: flow without swirl in the `(r, z)` half plane, with the measure `2 pi r`, the hoop strain, and `u_r = 0` imposed automatically on the axis. The results (`AxisymmetricStokesResult`, `AxisymmetricNavierStokesResult`) are totals over the revolution: flow rates in m³/s, the viscous dissipation in W and the axial reaction per tag in N, from which a body's drag follows. Measured against the pre-registered cases:
  - Hagen–Poiseuille flow is exact to `1e-12`;
  - axial Couette flow and a manufactured solution converge at orders 3 / 2 / 2;
  - the Navier–Stokes Jacobian and Newton's quadratic convergence pass.

  Recorded as not met, and not asserted: the registered drag-convergence order of Stokes flow past a sphere on the first ladder (1.51 against 1.8; the drag error changes sign on those meshes), while the registered next attempt on a graded ladder met it (orders 1.82, 1.94) and is asserted; the axis-condition injection, in its first form and in a registered next attempt (turning the condition off breaks neither case, because the hoop term holds `u_r` near zero by itself; a limitation now). A blind comparison with an independent implementation first missed `1e-10` because the two sides integrated the `1/r` hoop term with different rules; after a registered common rule it agreed to `1.2e-14` (stored values, `tests/galerkin/test_crosscheck_axisymmetric_stokes.py`). The cartesian form is unchanged bit for bit. `physmat`'s `viscous_dissipation` (W) also describes the axisymmetric total. [2D Stokes flow](docs/packages/galerkin/stokes.md#axisymmetric-form).

## 한국어

- `galerkin`, `physmat`: **축대칭 Stokes·Navier–Stokes 유동.** `solve_stokes`와 `solve_navier_stokes`가 `coordinate_system="axisymmetric"`을 받습니다. 선회 없는 `(r, z)` 반평면 유동을 측도 `2 pi r`, 둘레 변형과 함께 풀고, 축에는 `u_r = 0`을 자동으로 겁니다. 결과(`AxisymmetricStokesResult`, `AxisymmetricNavierStokesResult`)는 한 바퀴 전체 값입니다: 유량(m³/s), 점성 소산(W), 태그별 축방향 반력(N, 여기서 물체 항력이 나옴). 사전 등록 사례로 측정한 결과:
  - Hagen–Poiseuille는 `1e-12`까지 정확합니다;
  - 축방향 Couette와 제조해는 차수 3 / 2 / 2로 수렴합니다;
  - Navier–Stokes Jacobian과 Newton 2차 수렴은 통과합니다.

  미충족으로 기록하고 단언하지 않는 것: 첫 격자에서 구 주위 Stokes 흐름의 항력 수렴 차수(1.51 대 1.8, 그 메시들에서 항력 오차 부호가 바뀜). 등록한 다음 시도(기하급수 격자)는 차수 1.82, 1.94로 충족했고 단언합니다. 축 조건 주입은 첫 형태와 등록한 다음 시도 모두 미충족입니다(조건을 꺼도 어느 사례도 깨지지 않음. 둘레 항이 `u_r`를 스스로 0 가까이 붙잡기 때문이며 이제 한계로 적음). 독립 구현과의 맹검 비교는 두 쪽이 `1/r` 둘레 항을 다른 규칙으로 적분해 처음에는 `1e-10`을 넘었고, 공통 규칙을 등록한 뒤 `1.2e-14`로 일치했습니다(저장값, `tests/galerkin/test_crosscheck_axisymmetric_stokes.py`). 직교 형식은 비트 단위로 그대로입니다. `physmat`의 `viscous_dissipation`(W) 설명이 축대칭 총합도 포함합니다. [2D Stokes 유동](packages/galerkin/stokes.md#축대칭-형식).
