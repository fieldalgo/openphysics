# Added

## English

- `simcase`: **`flow.compressible2d`, 2D compressible inviscid flow as a document.** On a version 1 `2d` component (the region route of `flow.stokes2d`) it solves the Euler equations of one ideal gas with `galerkin.compressible_flow`, marched to an end time (study `single`) or kept at the study times (`transient`):
  - the gas is one local material record with `heat_capacity_ratio` and `specific_gas_constant`, which gain the material place;
  - the initial state is one state or one per region (`initial_per_region`);
  - every boundary is in exactly one of `supersonic_inflow`, `supersonic_outflow`, `subsonic_inflow`, `subsonic_outflow`, `slip_wall` and `periodic`, each mapped one to one to an engine condition; a missing, doubled or unknown boundary is refused by name;
  - the scheme keys are the engine's, with its defaults.

  **A misused inflow or outflow condition is named.** What the document proves is refused before the first step (`E-INFLOW-DIRECTION`, `E-INFLOW-SUBSONIC`, `E-EXTRAPOLATED-INFLOW`); what depends on the flow is a warning from the engine's misuse counts per boundary tag (`W-EXTRAPOLATED-INFLOW`, `W-OUTFLOW-PRESSURE-IGNORED`, `W-OUTFLOW-BACKFLOW`, `W-INFLOW-CLIPPED`, `W-INFLOW-SUBSONIC-EDGES`). Also `W-LOW-MACH`, `W-SHORT-END-TIME` and `W-WEAK-SHOCK-LIMITER`. The predicted steps and work are reported before the first step (`I-EXPLICIT-COST`), warned above 2e5 steps or 2e8 cell-steps and refused above `maximum_cell_steps`. The viscous keys are refused by name until the engine's viscous stage. The registry adds `flow_direction`, `maximum_cell_steps`, `maximum_steps`, `mach_number`, `density_residual` and `boundary_impulse_per_depth`, and document places for `total_pressure`, `total_temperature`, `end_time`, `courant_number` and `translation`. Example: `compressible_wedge_oblique_shock` (plateau p2/p1 −2.5e-4 from exact, shock angle 39.82° against 39.31°). **Registered, not met:** the example takes 66.4–68.7 s alone at one thread (bound 60 s; the document mesh has 4,713 triangles, about twice the registration's estimate). [Page](docs/packages/simcase/compressible_flow2d.md).

## 한국어

- `simcase`: **`flow.compressible2d`, 2D 압축성 비점성 유동을 문서로 풉니다.** version 1 `2d` 구성 요소(`flow.stokes2d`의 영역 경로)에서 이상기체 하나의 Euler 방정식을 `galerkin.compressible_flow`로 풀며, 끝 시각까지 전진하거나(연구 `single`) 연구 시각마다 상태를 남깁니다(`transient`):
  - 기체는 `heat_capacity_ratio`와 `specific_gas_constant`를 가진 지역 재료 기록 하나이며, 두 물성은 재료 자리를 얻습니다;
  - 초기 상태는 하나이거나 영역마다 하나(`initial_per_region`);
  - 모든 경계는 `supersonic_inflow`, `supersonic_outflow`, `subsonic_inflow`, `subsonic_outflow`, `slip_wall`, `periodic` 중 정확히 하나에 들고, 각각 엔진 조건에 하나씩 대응합니다. 빠지거나 겹치거나 모르는 경계는 이름으로 거부합니다;
  - 기법 키는 엔진의 것이며 기본값도 엔진을 따릅니다.

  **잘못 쓴 유입·유출 조건을 이름으로 알립니다.** 문서가 증명하는 것은 첫 걸음 전에 거부하고(`E-INFLOW-DIRECTION`, `E-INFLOW-SUBSONIC`, `E-EXTRAPOLATED-INFLOW`), 흐름에 따라 달라지는 것은 경계 태그별 엔진의 오용 계수에서 나온 경고입니다(`W-EXTRAPOLATED-INFLOW`, `W-OUTFLOW-PRESSURE-IGNORED`, `W-OUTFLOW-BACKFLOW`, `W-INFLOW-CLIPPED`, `W-INFLOW-SUBSONIC-EDGES`). `W-LOW-MACH`, `W-SHORT-END-TIME`, `W-WEAK-SHOCK-LIMITER`도 있습니다. 예측 걸음 수와 작업량은 첫 걸음 전에 알리고(`I-EXPLICIT-COST`), 2e5걸음이나 2e8 셀-걸음을 넘으면 경고, `maximum_cell_steps`를 넘으면 거부합니다. 점성 키는 엔진의 점성 단계 전까지 이름으로 거부합니다. 등록부에 `flow_direction`, `maximum_cell_steps`, `maximum_steps`, `mach_number`, `density_residual`, `boundary_impulse_per_depth`를 더하고, `total_pressure`, `total_temperature`, `end_time`, `courant_number`, `translation`에 문서 자리를 줍니다. 예제: `compressible_wedge_oblique_shock`(평탄부 p2/p1이 정확값에서 −2.5e-4, 충격파 각 39.82° 대 39.31°). **등록, 미충족:** 예제가 스레드 하나로 단독 66.4–68.7 s 걸립니다(기준 60 s; 문서 메시의 삼각형이 4,713개로 등록 추정의 약 두 배). [문서](packages/simcase/compressible_flow2d.md).
