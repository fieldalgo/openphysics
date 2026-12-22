# Added

## English

- `galerkin`: **explicit 3D finite-strain dynamics.** `solve_explicit_dynamics_3d` integrates a Neo-Hookean, Mooney–Rivlin or Ogden solid in time on linear tetrahedra with a lumped mass and the central-difference scheme. The stable step comes from an exact element bound that includes the geometric stiffness, is re-estimated as the body deforms, and the run returns to its last checked state when the step it used turns out too large. `ExplicitDynamics3DResult` records the energy balance, momentum, impulse and reactions; an inverted element raises `ExplicitDynamicsError` with the last valid state. New registry quantities: `stable_time_step`, `safety_factor`, `energy_balance_error`, `linear_momentum`, `angular_momentum`, `impulse`. Registered before the code:
  - d'Alembert's bar wave to 8.7e-3 at second order, and the doubled end velocity and stress to 0.02 % and 0.08 %;
  - the bar's frequency to 3.4e-6 of the discrete eigenfrequency;
  - a manufactured finite-strain motion at orders 1.97 in space and 2.08 in time;
  - the step estimate never above the true limit, which a run at 0.99 of it survives and one at 1.01 does not;
  - the implicit structural transient solver to 4.3e-4, and scikit-fem's independent force to 1.0e-14.

  **Registered, not met:** C11, the slow judged runs take 43.5 min of process time against 20 min (17.2 min of wall time in four processes).

  [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md).

## 한국어

- `galerkin`: **3D 양해법 유한 변형 동역학이 생겼습니다.** `solve_explicit_dynamics_3d`는 Neo-Hookean, Mooney–Rivlin, Ogden 고체를 선형 사면체에서 집중 질량과 중앙 차분법으로 시간 적분합니다. 안정 간격은 기하 강성을 포함하는 정확한 요소 한계에서 구하고, 물체가 변형하면 다시 추정하며, 쓴 간격이 너무 컸다고 드러나면 마지막 점검 상태로 돌아갑니다. `ExplicitDynamics3DResult`는 에너지 수지, 운동량, 충격량, 반력을 기록하고, 요소가 뒤집히면 마지막 유효 상태와 함께 `ExplicitDynamicsError`를 일으킵니다. 새 레지스트리 양: `stable_time_step`, `safety_factor`, `energy_balance_error`, `linear_momentum`, `angular_momentum`, `impulse`. 코드보다 먼저 등록한 기준대로:
  - 막대의 d'Alembert 파동과 2차로 8.7e-3까지, 두 배가 되는 끝 속도와 응력은 0.02 %, 0.08 %까지 맞습니다;
  - 막대의 진동수는 이산 고유 진동수와 3.4e-6까지 맞습니다;
  - 제조 유한 변형 운동에서 공간 1.97차, 시간 2.08차입니다;
  - 간격 추정값은 참 한계를 넘지 않으며, 그 0.99배 실행은 견디고 1.01배 실행은 무너집니다;
  - 음해법 구조 과도 솔버와 4.3e-4, scikit-fem의 독립 내부력과 1.0e-14까지 맞습니다.

  **등록, 미충족:** C11, 느린 판정 실행이 20분 기준에 대해 프로세스 시간 43.5분이 걸립니다(프로세스 네 개로 벽시계 17.2분).

  [양해법 동역학](packages/galerkin/explicit_dynamics3d.md).
