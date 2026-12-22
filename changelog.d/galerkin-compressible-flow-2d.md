# Added

## English

- `galerkin`: **2D compressible flow of an ideal gas (Euler equations)**, galerkin's first density-based solver for high-speed gas flow.
  - **The module.** `galerkin.compressible_flow.solve_compressible_flow_2d` uses cell-centred finite volumes on triangles (DG0): HLLC or HLLE fluxes with a hybrid carbuncle remedy (HLLE on the cells next to a pressure ratio above 1.5), least-squares gradients over the vertex neighbours limited by Venkatakrishnan's limiter on dimensionless variables (or Barth–Jespersen, or none), and SSP-RK3.
  - **Boundaries.** Supersonic inflow and outflow, subsonic inflow (total pressure, total temperature, direction) and outflow (static pressure), slip walls and periodic pairs. Every boundary edge needs a condition. The subsonic conditions reflect sound.
  - **Positivity.** A state that loses positivity raises `CompressibleFlowPositivityError` with its time, step, stage and cell; nothing is clipped.
  - **Misuse counts.** The result counts boundary edge-stages where gas enters through a `SupersonicOutflow` (not exact on triangles) and where a `SubsonicInflow` had to clip its inflow speed at 0.
  - **Validation.** Gates were registered before the code. Met:
    - Toro's tests 1–3 against the exact Riemann solution on structured and perturbed unstructured triangles (Sod L1 2.7e-3 at h = 1/400);
    - the oblique shock of a 10° wedge (plateau 6e-6, angle within 0.06°) and the Prandtl–Meyer expansion around a 10° corner (Mach 5e-5, fan rays within 0.7°);
    - second order on Shu's vortex (2.24 with and without the limiter);
    - free stream to 1e-15 and conservation to 1e-14;
    - the exact reflection coefficients of the subsonic conditions;
    - a slender nozzle within 0.2 % of the area–Mach relation;
    - unit invariance, refusals, determinism and the cost budget. Every injected defect was detected;
    - a second registration of Quirk's test (K1′): the odd–even mode grows under pure HLLC on alternating and crossed meshes (to 7.6e-2) and the remedy stops it (1.5e-7), so the remedy stays on by default.
  - **Registered, not met.** Quirk's odd–even test (0.24 against 1e-3): on split squares the moving shock drives a transverse velocity near the walls itself, and a 1e-6 perturbation does not grow. The Lax–Liu four-quadrant problem against stored Clawpack 5.15.0 values (6.3e-2 against 3e-2): `SupersonicOutflow` is not exact where gas enters through it on triangles; on a larger domain the difference is 8.0e-3 (post hoc).

  `physmat` adds `heat_capacity_ratio`, `specific_gas_constant`, `total_pressure`, `total_temperature`, `end_time`, `courant_number` and `translation`, and the initial_ roles of `pressure` and `mass_density`. [2D compressible flow](docs/packages/galerkin/compressible_flow.md#validation).

## 한국어

- `galerkin`: **이상기체의 2D 압축성 유동(Euler 방정식).** galerkin의 첫 밀도 기반 고속 기체 유동 풀이기입니다.
  - **모듈.** `galerkin.compressible_flow.solve_compressible_flow_2d`는 삼각형 위 셀 중심 유한체적(DG0)을 씁니다. HLLC 또는 HLLE 플럭스와 혼합 카벙클 대책(압력비가 1.5를 넘는 셀에서 HLLE), 꼭짓점 이웃에서 구한 최소제곱 기울기와 무차원 변수 위의 Venkatakrishnan 제한자(또는 Barth–Jespersen, 또는 없음), SSP-RK3입니다.
  - **경계.** 초음속 유입·유출, 아음속 유입(전압·전온도·방향)과 유출(정압), 미끄럼 벽, 주기 쌍. 모든 경계 모서리에 조건이 있어야 합니다. 아음속 조건은 소리를 반사합니다.
  - **양성.** 양성을 잃은 상태는 시각·단계·Runge–Kutta 단계·셀을 담은 `CompressibleFlowPositivityError`를 냅니다. 아무것도 자르지 않습니다.
  - **잘못 쓴 횟수.** 결과는 기체가 `SupersonicOutflow`로 들어온 경계 모서리-단계(삼각형에서 정확하지 않음)와 `SubsonicInflow`가 유입 속력을 0으로 잘라야 했던 모서리-단계를 셉니다.
  - **검증.** 코드보다 먼저 판정 기준을 등록했습니다. 충족한 것:
    - 정렬·흔든 비정렬 삼각형에서 정확한 Riemann 해와 비교한 Toro 시험 1–3(h = 1/400에서 Sod L1 2.7e-3);
    - 10° 쐐기의 경사 충격(평탄부 6e-6, 각 0.06° 안)과 10° 모서리를 도는 Prandtl–Meyer 팽창(마하 5e-5, 팬 광선 0.7° 안);
    - Shu 소용돌이의 2차 정확도(제한자 유무 모두 2.24);
    - 1e-15까지의 자유류와 1e-14까지의 보존;
    - 아음속 조건의 정확한 반사 계수;
    - 넓이–마하 관계의 0.2 % 안에 드는 가는 노즐;
    - 단위 불변성, 거부, 결정성, 비용 예산. 주입한 결함은 모두 탐지했습니다;
    - Quirk 시험의 두 번째 등록(K1′): 홀짝 모드가 번갈아 분할·십자 메시에서 순수 HLLC로 자라고(7.6e-2까지) 처방이 막아(1.5e-7) 처방은 기본으로 켜 둡니다.
  - **등록, 미충족.** Quirk의 홀짝 시험(0.24, 기준 1e-3): 분할 정사각형에서는 움직이는 충격 자체가 벽 근처에 가로 속도를 만들고, 1e-6 흔들기는 자라지 않습니다. 저장된 Clawpack 5.15.0 값과 비교한 Lax–Liu 네 사분면 문제(6.3e-2, 기준 3e-2): 삼각형에서는 기체가 `SupersonicOutflow`로 들어오는 곳에서 그 조건이 정확하지 않습니다. 더 큰 영역에서는 차이가 8.0e-3입니다(사후).

  `physmat`에 `heat_capacity_ratio`, `specific_gas_constant`, `total_pressure`, `total_temperature`, `end_time`, `courant_number`, `translation`과 `pressure`·`mass_density`의 initial_ 역할을 더합니다. [2D 압축성 유동](packages/galerkin/compressible_flow.md#검증).
