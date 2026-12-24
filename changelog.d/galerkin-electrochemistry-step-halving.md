# Added

## English

- `galerkin.electrochemistry`: a transient run's first step is also taken as two half steps where it was restarted, or where a species fell below its start by more than half of it, and each electrode's current is compared. A backward-Euler step can have more than one solution, and a second solution of the full step is in general not one of the halves. Opposite signs or a factor of two between them refuse a restarted step (`reason = "step-halving"`) and warn otherwise (`UserWarning`). The run keeps the full step's states, `first_step_halved` says whether the halves were computed, and other runs solve nothing extra. `simcase` refuses the stop as `E-SOLVE-STOPPED` (take smaller first steps) and raises the warning as `W-STEP-HALVES-DISAGREE`.

## 한국어

- `galerkin.electrochemistry`: 시간에 따른 실행의 첫 단계를 다시 시작했거나 어떤 화학종이 제 시작 값의 절반보다 더 떨어졌으면, 그 단계를 반 단계 둘로도 풀어 전극마다 전류를 비교합니다. 후진 Euler 단계는 해가 여럿일 수 있고, 전체 단계의 둘째 해는 대개 반 단계들의 해가 아닙니다. 둘의 부호가 반대이거나 두 배 넘게 다르면 다시 시작한 단계는 거부하고(`reason = "step-halving"`), 아니면 경고합니다(`UserWarning`). 실행은 전체 단계의 상태를 지니고, `first_step_halved`가 반 단계를 풀었는지 알리며, 다른 실행은 더 푸는 것이 없습니다. `simcase`는 그 멈춤을 `E-SOLVE-STOPPED`(첫 단계를 줄이라)로 거부하고, 경고를 `W-STEP-HALVES-DISAGREE`로 냅니다.
