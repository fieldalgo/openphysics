# Added

## English

- `galerkin`, `physmat`: **axisymmetric Stokes and Navier–Stokes flow.** `solve_stokes` and `solve_navier_stokes` take `coordinate_system="axisymmetric"`: flow without swirl in the `(r, z)` half plane, with the measure `2 pi r`, the hoop strain, and `u_r = 0` imposed automatically on the axis. The results (`AxisymmetricStokesResult`, `AxisymmetricNavierStokesResult`) are totals over the revolution: flow rates in m³/s, the viscous dissipation in W and the axial reaction per tag in N, from which a body's drag follows. Measured against the pre-registered cases:
  - Hagen–Poiseuille flow is exact to `1e-12`;
  - axial Couette flow and a manufactured solution converge at orders 3 / 2 / 2;
  - the Navier–Stokes Jacobian and Newton's quadratic convergence pass.

  The registered drag-convergence order of Stokes flow past a sphere was missed (1.51 against 1.8; the drag error changes sign on those meshes). One injection test was not sensitive (turning off the axis condition does not break the manufactured case). The cartesian form is unchanged bit for bit. `physmat` registers `viscous_dissipation` (W, output). [2D Stokes flow](docs/packages/galerkin/stokes.md#axisymmetric-form).

## 한국어

- `galerkin`, `physmat`: **축대칭 Stokes·Navier–Stokes 유동.** `solve_stokes`와 `solve_navier_stokes`가 `coordinate_system="axisymmetric"`을 받습니다. 선회 없는 `(r, z)` 반평면 유동을 측도 `2 pi r`, 둘레 변형과 함께 풀고, 축에는 `u_r = 0`을 자동으로 겁니다. 결과(`AxisymmetricStokesResult`, `AxisymmetricNavierStokesResult`)는 한 바퀴 전체 값입니다: 유량(m³/s), 점성 소산(W), 태그별 축방향 반력(N, 여기서 물체 항력이 나옴). 사전 등록 사례로 측정한 결과:
  - Hagen–Poiseuille는 `1e-12`까지 정확합니다;
  - 축방향 Couette와 제조해는 차수 3 / 2 / 2로 수렴합니다;
  - Navier–Stokes Jacobian과 Newton 2차 수렴은 통과합니다.

  구 주위 Stokes 흐름의 항력 수렴 차수는 등록 기준에 미달했습니다(1.51 대 1.8, 그 메시들에서 항력 오차의 부호가 바뀜). 주입 시험 하나는 민감도가 부족했습니다(축 조건을 꺼도 제조해가 깨지지 않음). 직교 형식은 비트 단위로 그대로입니다. `physmat`은 `viscous_dissipation`(W, 출력)을 등록합니다. [2D Stokes 유동](packages/galerkin/stokes.md#축대칭-형식).
