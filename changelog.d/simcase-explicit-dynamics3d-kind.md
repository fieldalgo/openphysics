# Added

## English

- `simcase`: **3D explicit dynamics documents**, type `mechanics.explicit_dynamics3d`, through `galerkin.explicit_dynamics3d.solve_explicit_dynamics_3d`.
  - **The document.**
    - A `3d` component on the 3D mechanics routes, with E, ν and ρ per material and Neo-Hookean, Mooney–Rivlin or Ogden.
    - Initial velocity and displacement by region; supports, and prescribed displacement and velocity with constant, sine or table drives.
    - Tractions and body force scaled by a drive, and mass-proportional damping.
    - Rigid planes and spheres with friction, which can move.
  - **The cost, before the run.** The kind estimates the stable step from the engine's element bound with its contact term, and the step count and work from the mesh. It tells them in `I-EXPLICIT-COST`, warns above 1e9 element-steps and refuses above `maximum_element_steps` (default 1e10). A fixed step above the estimate is refused before the solve.
  - **After the run.** `W-EXPLICIT-ENERGY-BALANCE` warns above 1e-3 of the run's energy scale, and `W-PENETRATION` warns when a penetration passes 5 % of the contact faces' smallest edge. A run that stops raises `E-SOLVE-STOPPED`.
  - **Results.** Fields at the output times, `history.csv` with every term of the energy ledger, the contact force, the smallest gap and the steps, and a summary with the cost against the run.
  - **Validation.**
    - The run equals the engine's own call bit for bit, and unit variants give the same bytes.
    - The estimate equals the engine's first stable step to 1.3e-15.
    - A steel bar thrown against a wall keeps its contact time and rebound within 0.5 % and 0.1 %.
  - **Registered, not met.** The impulse over the outputs that bracket the contact reads −1.68 % against 1 %, because that interval is up to two output spacings longer than the contact. One injected fault, a step not fitted to the output interval, passes the registered step checks; a check added afterwards catches it.

  `physmat` adds `maximum_element_steps`, the diagnostic codes `I-EXPLICIT-COST`, `W-EXPLICIT-COST`, `E-EXPLICIT-COST`, `W-EXPLICIT-ENERGY-BALANCE` and `W-PENETRATION`, and a document place for `contact_penalty_factor` and `safety_factor`. [3D explicit dynamics documents](docs/packages/simcase/mechanics_explicit3d.md).

## 한국어

- `simcase`: `galerkin.explicit_dynamics3d.solve_explicit_dynamics_3d`를 쓰는 **3D 양해법 동역학 문서**, 형식 `mechanics.explicit_dynamics3d`.
  - **문서.**
    - 3D 역학 경로의 `3d` 구성 요소. 재료마다 E, ν, ρ이고 Neo-Hookean, Mooney–Rivlin 또는 Ogden입니다.
    - 영역별 초기 속도와 변위; 지지, 그리고 상수·사인·표 구동의 변위와 속도 지정.
    - 구동으로 크기를 바꾸는 표면력과 체적력, 질량 비례 감쇠.
    - 움직일 수 있는 마찰 강체 평면과 구.
  - **실행 전의 비용.** 접촉 항을 넣은 엔진의 요소 한계로 안정 시간 간격을 추정하고, 메시에서 걸음 수와 작업량을 추정합니다. `I-EXPLICIT-COST`로 알리고, 1e9 요소-걸음을 넘으면 경고하며, `maximum_element_steps`(기본값 1e10)를 넘으면 거부합니다. 추정을 넘는 고정 간격은 풀기 전에 거부합니다.
  - **실행 뒤.** `W-EXPLICIT-ENERGY-BALANCE`는 에너지 척도의 1e-3을 넘으면, `W-PENETRATION`은 침투가 접촉면의 가장 짧은 변의 5 %를 넘으면 경고합니다. 멈춘 실행은 `E-SOLVE-STOPPED`를 냅니다.
  - **결과.** 출력 시각의 필드, 에너지 장부의 모든 항·접촉력·가장 작은 틈·걸음을 적은 `history.csv`, 비용과 실행을 함께 적은 요약.
  - **검증.**
    - 실행은 엔진을 직접 부른 결과와 비트까지 같고, 단위만 바꾼 문서는 같은 바이트를 줍니다.
    - 추정은 엔진의 첫 안정 간격과 1.3e-15 이내로 같습니다.
    - 벽에 던진 강철 막대의 접촉 시간과 반발이 0.5 %와 0.1 % 이내입니다.
  - **등록, 미충족.** 접촉을 감싸는 출력 사이의 충격량이 1 % 기준에 −1.68 %입니다. 그 구간이 접촉보다 출력 간격 두 개만큼 길 수 있기 때문입니다. 주입한 결함 하나(출력 간격에 맞추지 않은 간격)는 등록한 걸음 검사를 통과하고, 나중에 더한 검사가 잡습니다.

  `physmat`에 `maximum_element_steps`, 진단 코드 `I-EXPLICIT-COST`, `W-EXPLICIT-COST`, `E-EXPLICIT-COST`, `W-EXPLICIT-ENERGY-BALANCE`, `W-PENETRATION`을 더하고, `contact_penalty_factor`와 `safety_factor`에 문서 자리를 더합니다. [3D 양해법 동역학 문서](packages/simcase/mechanics_explicit3d.md).
