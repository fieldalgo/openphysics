# Added

## English

- `galerkin`: **2D rotating machines.** `galerkin.rotating_machine` solves planar magnetics with a turning rotor, from the transient time stepping of `solve_transient_eddy_current`.
  - **Geometry.** A rotor mesh and a stator mesh meet on a sliding circle with the same N nodes. The rotor turns in whole pitches (a locked step, conforming at every allowed angle) and keeps its own frame.
  - **Physics.** Linear iron, permanent magnets, current- or voltage-driven windings and solid conductors.
  - **Results.** Arkkio torque, flux linkage, back-EMF, loss and energy, and a magnetostatic angle sweep for cogging torque with its discrete co-energy.
  - **Validation.** Fourteen gates were registered before the code. They compare with multi-layer closed forms (field, torque, back-EMF, a turning copper rotor), test the existing magnetostatics and transient solvers on the merged mesh (≤ 1e-10), and check time orders, an RL step, injected faults, determinism and refusals.
  - **Registered, not met.** The torque gates fail because the Arkkio torque carries a mesh-orientation offset on the structured polar meshes. These are T2's error (8.9e-3 against 5e-3), T3 (a), T8 (b, c) and T10 (−5.3e-2 against 1e-2). A post hoc check finds the offset flips sign on the mirrored mesh and falls with refinement.
  - **References.** No independent machine tool was compared.

  `physmat` adds `rotor_angle`. [2D rotating machines](docs/packages/galerkin/rotating_machine.md#validation).

## 한국어

- `galerkin`: **2D 회전기.** `galerkin.rotating_machine`은 `solve_transient_eddy_current`의 과도 시간 적분을 바탕으로, 회전자가 도는 평면 자기 문제를 풉니다.
  - **기하.** 회전자 메시와 고정자 메시가 절점 N개가 같은 미끄럼 원에서 만납니다. 회전자는 피치 배수로 돌고(고정 걸음, 허용된 모든 각도에서 적합) 자기 틀을 유지합니다.
  - **물리.** 선형 철, 영구 자석, 전류·전압 구동 권선과 고체 도체를 다룹니다.
  - **결과.** Arkkio 토크, 쇄교 자속, 역기전력, 손실과 에너지, 그리고 코깅 토크를 위한 정자기 각도 스윕과 그 이산 공에너지를 냅니다.
  - **검증.** 코드보다 먼저 기준 14개를 등록했습니다. 다층 닫힌 꼴(자기장, 토크, 역기전력, 회전 구리 회전자)과 비교하고, 병합 메시에서 기존 정자기·과도 풀이기와 맞춰 보며(≤ 1e-10), 시간 차수, RL 계단, 주입 결함, 결정성, 거부를 확인합니다.
  - **등록, 미충족.** 구조 극좌표 메시에서 Arkkio 토크에 메시 방향 치우침이 있어 토크 기준이 미충족입니다: T2 오차(8.9e-3, 기준 5e-3), T3 (a), T8 (b, c), T10(−5.3e-2, 기준 1e-2). 사후 확인에서 이 치우침은 거울상 메시에서 부호가 뒤집히고 세밀화로 줄어듭니다.
  - **참조.** 독립된 기계 도구와는 비교하지 않았습니다.

  `physmat`에 `rotor_angle`을 더합니다. [2D 회전기](packages/galerkin/rotating_machine.md#검증).
