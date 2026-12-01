# Added

## English

- `simcase`: **transient heat on a 3D component, `thermal.transient3d` (headless).**
  - The kind meshes a `3d` component on the routes of `thermal.steady3d` (extrude, builder, meshloom) and resolves boundary names by the same selector rules. It solves with `galerkin.transient_heat3d.solve_transient_heat_3d`.
  - Inputs: per-material `thermal_conductivity` and `volumetric_heat_capacity`; a uniform `initial_temperature`; fixed temperatures; a heat source with an optional `heat_source_window` whose ends are study times; `inward_heat_flux` and `convection`. Other faces are insulated.
  - The result format `thermal.transient3d-result-v1` holds, per time, the temperature extremes with node, position and regions, and the stored heat. Per interval, it holds the heat rate through each named boundary, the source, the storage and the ledger residual.
  - `simcase.solve_transient_thermal3d(doc, mesh)` solves on a `build_thermal3d_mesh` result or its `mesh3d_from_arrays` read-back, bit for bit with `run`.
  - Checks TH1 (bit identity with the engines called directly), TH2 (exact uniform rise, 6.8e-12 K), TH4 (steady limit, 3.3e-12 K against 1e-6 K), TH5 (energy ledger ≤ 1e-9 on every interval) and TH8 (refusals in words) pass. Main-only TH3t (the pulse error decreases with the time step, order 1.42 against 0.8) passes. TH3 meets its 6 % bound (0.74 %), but its "decreasing" clause failed on the first measurement and stays recorded as failed; no threshold changed.
  - Limitations: one fixed-temperature value per document, no heat-flux history, uniform initial temperature only. [Transient heat on a 3D component](docs/packages/simcase/thermal_transient3d.md).

## 한국어

- `simcase`: **3D 구성 요소의 과도 열, `thermal.transient3d`(헤드리스).**
  - 이 종류는 `3d` 구성 요소를 `thermal.steady3d`의 경로(extrude, builder, meshloom)로 메시하고, 경계 이름을 같은 선택자 규칙으로 해석합니다. 풀이는 `galerkin.transient_heat3d.solve_transient_heat_3d`가 합니다.
  - 입력: 재료마다 `thermal_conductivity`와 `volumetric_heat_capacity`, 균일한 `initial_temperature`, 고정 온도, 두 끝이 study 시각인 `heat_source_window`(선택)를 둘 수 있는 열원, `inward_heat_flux`, `convection`. 나머지 면은 단열입니다.
  - 결과 형식 `thermal.transient3d-result-v1`에는 시각마다 절점·위치·영역을 붙인 온도 극값과 저장 열이 들어 있습니다. 구간마다 이름 붙은 경계별 열률, 열원, 저장, 장부 잔차가 들어 있습니다.
  - `simcase.solve_transient_thermal3d(doc, mesh)`는 `build_thermal3d_mesh` 결과나 그것을 `mesh3d_from_arrays`로 다시 읽은 메시에서 `run`과 비트까지 같게 풉니다.
  - 검사 TH1(엔진을 직접 부른 것과 비트 일치), TH2(정확한 균일 상승, 6.8e-12 K), TH4(정상 극한, 기준 1e-6 K에 대해 3.3e-12 K), TH5(모든 구간에서 에너지 장부 ≤ 1e-9), TH8(문구로 거부)을 통과합니다. main 전용 TH3t(시간 간격에 따라 펄스 오차가 감소, 기준 0.8에 대해 차수 1.42)도 통과합니다. TH3는 6 % 한도를 지키지만(0.74 %) "감소" 조건은 첫 측정에서 실패했고 실패로 기록된 채 남습니다. 기준은 하나도 바꾸지 않았습니다.
  - 제한 사항: 문서마다 고정 온도 값 하나, 열유속 이력 없음, 균일한 초기 온도만. [3D 구성 요소의 과도 열](packages/simcase/thermal_transient3d.md).
