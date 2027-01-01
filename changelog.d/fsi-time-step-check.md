# Added

## English

- `fsi.transient2d` checks its time step: every run is solved once more at twice the step and the largest interface displacements compared. More than 4 % apart is `W-FSI-TIME-STEP`, with a step to use; a sudden inflow start, or a run at twice the step that fails, is `W-FSI-TIME-STEP-UNCHECKED`; a solid whose first period without fluid has fewer than 4 steps adds `I-FSI-TIME-STEP-RINGING`. It judges only the largest deflection; when it warns, its text also gives, for information, the change of the last 10 % of the steps and of the largest interface force. A short pulse that both steps miss alike is not seen: take a step that is a small fraction of the pulse's width. It adds about half of the run's time (50.4 % of the total over 187 runs, at most 95 % on one run); `"check_time_step": false` turns it off (`I-FSI-TIME-STEP-NOT-CHECKED`). The engines' `galerkin.fsi.check_time_step_2d` and `galerkin.fsi3d_transient.check_time_step_3d` run the same rule. See [the time-step check](docs/packages/simcase/fsi2d.md#the-time-step-check).

## 한국어

- `fsi.transient2d`가 시간 간격을 검사합니다. 모든 실행을 두 배 간격으로 한 번 더 풀어 경계면 최대 변위를 견줍니다. 4 % 넘게 다르면 쓸 간격과 함께 `W-FSI-TIME-STEP`, 유입이 갑자기 시작하거나 두 배 간격 실행이 실패하면 `W-FSI-TIME-STEP-UNCHECKED`, 유체 없는 고체의 첫 주기에 걸음이 4개보다 적으면 `I-FSI-TIME-STEP-RINGING`을 더합니다. 최대 처짐만으로 판단하고, 경고할 때는 참고로 마지막 10 % 걸음과 경계면 최대 힘의 변화도 적습니다. 두 간격이 똑같이 놓치는 짧은 펄스는 보이지 않으므로 펄스 폭의 작은 몫인 간격을 쓰십시오. 실행 시간의 약 절반(실행 187개 전체의 50.4 %, 한 실행에서 최대 95 %)을 더하고, `"check_time_step": false`로 끕니다(`I-FSI-TIME-STEP-NOT-CHECKED`). 엔진의 `galerkin.fsi.check_time_step_2d`와 `galerkin.fsi3d_transient.check_time_step_3d`도 같은 규칙을 씁니다. [시간 간격 검사](packages/simcase/fsi2d.md#시간-간격-검사)를 보십시오.
