# Added

## English

- `simcase`: **`thermal.phase_change3d`, melting and freezing by the enthalpy method on a `3d` component.** A format 0.3 document with one `3d` component runs `galerkin.phase_change3d.solve_phase_change_heat_3d` on the meshes and boundary names of `thermal.transient3d` (the `meshine.extrude` route or `build_mesh3d`). Each region is a melting material (the `phase_change` record of `thermal.phase_change2d`) or an inert solid. The entry takes a uniform or per-region initial temperature, wall temperatures per boundary (constant or one value per study time), constant flux, convection and radiation, one constant source and a lumped or consistent mass. Headless: Python and the CLI ([details](docs/packages/simcase/thermal_phase_change3d.md)).
  - The result (`thermal.phase_change3d-result-v1`) gives the nodal temperature, liquid fraction and enthalpy, the heat flux per tetrahedron at every time, the engine's nodal step rates, the per-step heat balance and its scale, the stored heat and, per region, the latent and sensible heat and the melted volume.
  - A run holds at most 200 times and 20,000,000 saved values (times × (nodes + 3 × tetrahedra)). Source windows, natural convection, radiation between surfaces, a source per region and `mesh.element_order` 2 are refused by name; a step that does not converge is refused with the new error code `E-SOLVE`, naming its time index.
  - `W-PHASE-STEP` warns as in the 2D kind; the new warning `W-PHASE-INEXACT` names the steps that took an inexact Newton direction.
  - Validation: identical to the engine called directly, bit for bit; the zero-dimensional closed form and the two-phase Neumann front (1.27e-2 at n = 64, against 3e-2) are met. Recorded as registered, not met: the liquid fraction of an isothermal box at the one study time where its mean enthalpy is exactly the latent heat, and the n = 128 Neumann checks, which the value limit refuses.
  - The engine's `PhaseChange3DBoundWarning` becomes the new warning `W-PHASE-BOUNDS` at the physics entry, with the engine's text; every other warning of the solve is passed on unchanged. It is a warning, not a refusal, and can appear on ordinary runs, the meshes not being the engine's Kuhn box mesh; `--strict` exits 3 on it unless `accept` names it. The summary gains `temperature_bounds` when the engine gives it.
- `physmat`: five result quantities (`latent_heat`, `sensible_heat`, `melted_volume`, `heat_rate_magnitude`, `inexact_directions`) and the codes `E-SOLVE`, `W-PHASE-INEXACT` and `W-PHASE-BOUNDS`.

## 한국어

- `simcase`: **`3d` 구성 요소에서 엔탈피법으로 녹음·얼음을 푸는 `thermal.phase_change3d`.** `3d` 구성 요소 하나가 있는 형식 0.3 문서가 `thermal.transient3d`의 메시와 경계 이름(`meshine.extrude` 경로 또는 `build_mesh3d`) 위에서 `galerkin.phase_change3d.solve_phase_change_heat_3d`를 돌립니다. 영역마다 녹는 재료(`thermal.phase_change2d`의 `phase_change` 기록)이거나 녹지 않는 고체입니다. 항목은 균일하거나 영역별인 초기 온도, 경계마다의 벽 온도(상수 또는 study 시각마다 값 하나), 상수 열유속·대류·복사, 상수 열원 하나, lumped 또는 consistent 질량을 받습니다. headless: Python과 CLI([자세히](packages/simcase/thermal_phase_change3d.md)).
  - 결과(`thermal.phase_change3d-result-v1`)는 절점의 온도·액체 비율·엔탈피, 시각마다 사면체의 열유속, 엔진의 절점 걸음 흐름률, 걸음마다의 열 수지와 그 규모, 저장 열, 그리고 영역마다 잠열·현열·녹은 부피를 줍니다.
  - 실행 하나는 시각 200개와 저장 값 20,000,000개(시각 × (절점 + 3 × 사면체))까지입니다. 열원 구간, 자연 대류, 면 사이 복사, 영역별 열원, `mesh.element_order` 2는 이름을 밝혀 거부하고, 수렴하지 않은 걸음은 새 오류 코드 `E-SOLVE`로 시간 인덱스를 밝혀 거부합니다.
  - `W-PHASE-STEP`은 2D 종류처럼 경고하고, 새 경고 `W-PHASE-INEXACT`는 부정확한 Newton 방향을 쓴 걸음을 알립니다.
  - 검증: 엔진을 직접 부른 것과 비트까지 같고, 0차원 닫힌 해와 두 상 Neumann 경계 위치(n = 64에서 1.27e-2, 기준 3e-2)를 충족합니다. 등록, 미충족으로 기록한 것: 평균 엔탈피가 정확히 잠열인 study 시각 하나에서 등온 상자의 액체 비율, 그리고 값 한도가 거부하는 n = 128 Neumann 검사.
  - 엔진의 `PhaseChange3DBoundWarning`은 엔진의 문장을 담은 새 경고 `W-PHASE-BOUNDS`가 되어 물리 항목에 붙고, 풀이의 다른 경고는 그대로 넘깁니다. 거부가 아니라 경고이며, 메시가 엔진의 Kuhn 상자 메시가 아니므로 평범한 실행에서도 나올 수 있습니다. `accept`가 들지 않으면 `--strict`는 3으로 끝납니다. 엔진이 주면 요약에 `temperature_bounds`가 생깁니다.
- `physmat`: 결과 양 다섯(`latent_heat`, `sensible_heat`, `melted_volume`, `heat_rate_magnitude`, `inexact_directions`)과 코드 `E-SOLVE`, `W-PHASE-INEXACT`, `W-PHASE-BOUNDS`.
