# Added

## English

- `galerkin.rotating_machine`: **a warning for a rotor that jumps.** `solve_rotating_machine` gives a `RotorStepWarning` when single steps turn the rotor by much more or much less than the steps beside them, as when it is held for some steps and then turned. Induced voltages and currents are then wrong, by up to several times their peak. The results are not changed.

## 한국어

- `galerkin.rotating_machine`: **회전자가 튀는 회전에 대한 경고.** 회전자를 몇 걸음 세워 두었다 돌릴 때처럼 한 걸음의 회전이 이웃 걸음보다 훨씬 크거나 작으면 `solve_rotating_machine`이 `RotorStepWarning`을 냅니다. 이때 유도 전압과 전류는 최댓값의 몇 배까지 틀립니다. 결과 값은 바꾸지 않습니다.
