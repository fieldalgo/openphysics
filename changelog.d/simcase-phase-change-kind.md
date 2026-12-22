# Added

## English

- `simcase`: **`thermal.phase_change2d`, melting and freezing by the enthalpy method as a document.** One material on one rectangle runs `galerkin.phase_change.solve_phase_change_heat`. The material record's `phase_change` object gives the solid and liquid k and c, a volumetric latent heat, and a melting temperature or a solidus and liquidus, with the record's `source`. The physics entry takes per-side wall temperatures (constant or per study time), constant flux and convection, and a constant source. The kind is headless (Python and CLI); a second material, axisymmetric components and radiation are refused by name ([details](docs/packages/simcase/thermal_phase_change2d.md)).
  - The result (`thermal.phase_change2d-result-v1`) gives temperature, liquid fraction, enthalpy and heat flux; the stored heat split into latent and sensible parts; the melted area and its length along x; and each step's heat imbalance.
  - A wall temperature that differs from the initial temperature is refused as `thermal.transient2d` refuses it, with the per-time array to write instead.
  - The new warning `W-PHASE-STEP` (physmat's 80th diagnostic code) flags a step in which more than 5 % of the nodes melt or freeze completely.
  - physmat gains the result quantities `latent_heat_per_depth`, `sensible_heat_per_depth`, `melted_area` and `melted_length`.
  - The shipped example `phase_change_neumann_strip` is the two-phase Neumann problem. Its melted length is within 5.2e-3 of the similarity solution at 400 cells.
  - The page lists which mesh and time step give which front error, with the engine's registered, not met orders. Two of the kind's own checks are registered, not met: a one-step melt keeps its heat to 1.5e-11 rather than 1e-12, and a nearly uniform mushy strip in 200 steps does not converge.

## 한국어

- `simcase`: **엔탈피법 녹음·얼음 문서 `thermal.phase_change2d`.** 직사각형 하나, 재료 하나로 `galerkin.phase_change.solve_phase_change_heat`를 돌립니다. 재료 기록의 `phase_change` 객체가 고체·액체 k와 c, 체적 잠열, 녹는점이나 solidus·liquidus를 주고, 기록의 `source`가 출처를 밝힙니다. physics 항목은 변마다 벽 온도(상수 또는 연구 시각마다), 상수 열유속·대류, 상수 열원을 받습니다. 이 종류는 headless(Python과 CLI)이며, 두 번째 재료, 축대칭 구성 요소, 복사는 이름을 밝혀 거부합니다([자세히](packages/simcase/thermal_phase_change2d.md)).
  - 결과(`thermal.phase_change2d-result-v1`)는 온도, 액체 비율, 엔탈피, 열유속, 잠열·현열로 나눈 저장 열, 녹은 면적과 x 방향 길이, 걸음마다의 열 불균형을 줍니다.
  - 초기 온도와 다른 벽 온도는 `thermal.transient2d`처럼 거부하되, 대신 쓸 시각별 배열을 알려 줍니다.
  - 새 경고 `W-PHASE-STEP`(physmat의 80번째 진단 코드)은 한 걸음에 절점의 5 %보다 많이 완전히 녹거나 어는 경우를 알립니다.
  - physmat에 결과 물리량 `latent_heat_per_depth`, `sensible_heat_per_depth`, `melted_area`, `melted_length`가 더해집니다.
  - 제공 예제 `phase_change_neumann_strip`는 두 상 Neumann 문제이며, 400칸에서 녹은 길이가 상사해와 5.2e-3 안으로 맞습니다.
  - 문서 쪽은 어떤 메시와 시간 걸음이 어떤 경계 위치 오차를 주는지, 엔진의 등록, 미충족 차수와 함께 밝힙니다. 이 종류 자체의 검사 둘은 등록, 미충족입니다: 한 걸음에 녹이면 열이 1e-12가 아니라 1.5e-11까지 보존되고, 거의 균일한 혼합 띠는 200걸음에서 수렴하지 않습니다.
