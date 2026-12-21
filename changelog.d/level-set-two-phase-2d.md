# Added

## English

- `galerkin`: **2D level sets and two-phase flow with surface tension**, galerkin's first multiphase capability.
  - **The module.** `galerkin.level_set` advects a P2 level set (SUPG, Crank–Nicolson) and redistances it to the exact distance of its piecewise-linear zero contour, keeping its sign, with an optional global area correction.
  - **Two-phase flow.** `solve_two_phase_flow` couples it to Taylor–Hood flow (BDF2, Newton per step). Density and viscosity depend on the phase; surface tension uses the smoothed-delta Laplace–Beltrami form; gravity and free-slip walls are supported. Results include the bubble's area, centroid, rise velocity and circularity.
  - **Validation.** Twelve gates were registered before the code. Met:
    - rigid rotation (order 2.00);
    - redistancing against the exact distance;
    - Zalesak's disk;
    - rest stays rest;
    - the rising bubble of Hysing et al. (2009), test case 1, at h = 1/40, within 0.4% of the published centroid height, maximum rise velocity and minimum circularity.
  - **Registered, not met.** The static-bubble Laplace jump at the registered step dt = 0.01, which is above the explicit surface-tension stability bound (post hoc: at dt = 1e-3 the jump error is 3.6e-3 and converges at order 2). The single vortex without area correction (area 2.6e-2 against 1e-2, shape order 0.90 against 1). One injection reached only 4× of its registered 10× factor.
  - **Not evaluated.** The h = 1/80 run did not fit the budget.

  `physmat` adds `level_set`, `surface_tension` and `advection_velocity`. [2D level sets and two-phase flow](docs/packages/galerkin/level_set.md#validation).

## 한국어

- `galerkin`: **2D level set과 표면장력이 있는 2상 유동.** galerkin의 첫 다상 기능입니다.
  - **모듈.** `galerkin.level_set`은 P2 level set을 이류하고(SUPG, Crank–Nicolson), 부호를 유지한 채 조각별 선형 영 등고선까지의 정확한 거리로 재거리화하며, 전역 면적 보정을 고를 수 있습니다.
  - **2상 유동.** `solve_two_phase_flow`는 이를 Taylor–Hood 유동(BDF2, 걸음마다 Newton)과 결합합니다. 밀도와 점성은 상에 따르고, 표면장력은 매끈한 델타 Laplace–Beltrami 형식을 쓰며, 중력과 미끄럼 벽을 지원합니다. 결과에는 기포의 면적, 무게중심, 상승 속도, 원형도가 있습니다.
  - **검증.** 코드보다 먼저 기준 12개를 등록했습니다. 충족한 것:
    - 강체 회전(차수 2.00);
    - 정확한 거리와 비교한 재거리화;
    - Zalesak 원판;
    - 정지 유지;
    - Hysing 외(2009) 상승 기포 시험 1을 h = 1/40으로, 무게중심 높이·최대 상승 속도·최소 원형도가 출판 값과 0.4% 안.
  - **등록, 미충족.** 등록한 걸음 dt = 0.01에서의 정지 기포 Laplace 압력 차. 이 걸음은 명시적 표면장력 안정 한계보다 큽니다(사후: dt = 1e-3이면 압력 차 오차 3.6e-3, 차수 2로 수렴). 면적 보정 없는 단일 소용돌이(면적 2.6e-2, 기준 1e-2; 모양 차수 0.90, 기준 1). 주입 하나는 등록한 10배 중 4배에만 이르렀습니다.
  - **평가하지 않음.** h = 1/80 실행은 예산을 넘어 평가하지 않았습니다.

  `physmat`에 `level_set`, `surface_tension`, `advection_velocity`를 더합니다. [2D level set과 2상 유동](packages/galerkin/level_set.md#검증).
