# Added

## English

- simcase: **`species.transport2d`, diluted species with mass-action reactions as a document.** On a version 1 `2d` component it solves `galerkin.species_transport` on P1 triangles, steady or by TR-BDF2:
  - species with constant or per-region diffusion and optional element compositions;
  - volume and surface reactions with integer orders and constant or Arrhenius rates;
  - a constant velocity;
  - prescribed concentrations, fluxes and mass transfer per boundary.

  **A rate constant's unit is checked against its reaction's order:** n, the sum of the given or default orders, picks the registry quantity the constant is read as, and a unit of another dimension is refused before meshing with the reaction, the direction, n and the expected unit. The registry adds the zeroth-, second- and third-order rate constants and the four surface ones, `reaction_rate_density`, and document places for the first-order constant, `mass_transfer_coefficient`, `reaction_enthalpy`, `activation_energy`, `concentration_tolerance` and `advection_velocity`. A velocity entering a boundary without an inlet value is the warning `W-INFLOW-NO-INLET`. Example: `species_tubular_reactor`. [Page](docs/packages/simcase/species_transport2d.md).

## 한국어

- simcase: **`species.transport2d`, 질량작용 반응이 있는 희석 화학종을 문서로 풉니다.** version 1 `2d` 구성요소에서 `galerkin.species_transport`를 P1 삼각형으로, 정상 또는 TR-BDF2로 풉니다:
  - 상수 또는 영역별 확산과 선택적 원소 조성을 가진 화학종;
  - 정수 차수와 상수 또는 Arrhenius 속도의 부피·표면 반응;
  - 상수 속도;
  - 경계별 지정 농도, 플럭스, 물질 전달.

  **속도 상수의 단위를 반응 차수와 대조합니다.** 준 차수 또는 기본 차수의 합 n이 상수를 읽을 등록부 물리량을 정하고, 다른 차원의 단위는 격자 전에 반응, 방향, n, 기대 단위를 대며 거부합니다. 등록부에 0차·2차·3차 속도 상수와 표면 속도 상수 넷, `reaction_rate_density`를 더하고, 1차 상수, `mass_transfer_coefficient`, `reaction_enthalpy`, `activation_energy`, `concentration_tolerance`, `advection_velocity`에 문서 자리를 줍니다. 유입 값 없이 속도가 들어오는 경계는 경고 `W-INFLOW-NO-INLET`입니다. 예제: `species_tubular_reactor`. [문서](packages/simcase/species_transport2d.md).
