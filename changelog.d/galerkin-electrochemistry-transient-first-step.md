# Changed

## English

- `galerkin.electrochemistry`: when the first time step of a transient run stops from the initial state (each porous solid at 0 V), it is solved once more from the steady start (each porous solid at its collector's potential, or U plus the electrolyte's start). The concentrations stay at their initial state, and the result's `first_step_restarted` says so. The potentials are algebraic, so the start does not choose the answer. A cell of porous electrodes at 0.1 V and 3.9 V that ended in a singular factorisation now converges, with the shifted cell's currents to 1e-9. Every run that converged before is unchanged bit for bit. `simcase` gives `first_step_restarted` in the summary and the note `I-FIRST-STEP-RESTARTED`. A step that stops from both starts is refused with `E-SOLVE-STOPPED`, saying it stopped from both, and the far-start shift advice is no longer given.

## 한국어

- `galerkin.electrochemistry`: 시간에 따른 실행의 첫 시간 단계가 초기 상태(다공 고체는 0 V)에서 멈추면, 그 단계를 정상 풀이의 시작(다공 고체마다 집전체 전위, 또는 U에 전해질의 시작 전위를 더한 값)에서 한 번 더 풉니다. 농도는 초기 상태 그대로이며, 결과의 `first_step_restarted`가 이를 알립니다. 전위는 대수 변수이므로 시작이 답을 고르지 않습니다. 0.1 V와 3.9 V의 다공 전극 셀이 특이한 분해로 끝났는데, 이제 수렴하며 전류는 옮긴 셀과 1e-9 안에서 같습니다. 전에 수렴하던 모든 실행은 비트까지 그대로입니다. `simcase`는 요약에 `first_step_restarted`를, 그리고 메모 `I-FIRST-STEP-RESTARTED`를 줍니다. 두 시작 모두에서 멈춘 단계는 둘 다에서 멈췄다고 말하며 `E-SOLVE-STOPPED`로 거부되고, 먼 시작에 대한 이동 조언은 더 이상 주지 않습니다.
