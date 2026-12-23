# Added

## English

- `galerkin`: **transient 3D acoustics says when the time step is too long.** `solve_acoustic_transient_3d` issues an `AcousticTimeStepWarning` when the shortest waves of the computed pressure have fewer than 20 steps per period, with the period and the step to use. The scheme is stable at any step, so a 0.1 m pulse came back from a 1 m duct with 0.62 of its peak at `dt = h/(2c)` without a word; at `h/(8c)` it keeps 0.99. The Limits now state the step. Results are unchanged. [3D acoustics](docs/packages/galerkin/acoustics3d.md#limits).

## 한국어

- `galerkin`: **3D 과도 음향이 시간 간격이 너무 길 때 알립니다.** 계산한 압력의 가장 짧은 파동이 주기마다 20걸음이 안 되면 `solve_acoustic_transient_3d`가 그 주기와 써야 할 시간 간격을 적은 `AcousticTimeStepWarning`을 냅니다. 이 방식은 어떤 간격에서도 안정해서, 0.1 m 펄스가 `dt = h/(2c)`에서 1 m 관을 왕복하고 최댓값의 0.62배로 돌아와도 아무 말이 없었습니다. `h/(8c)`에서는 0.99배입니다. 필요한 시간 간격을 한계에 적었습니다. 결과는 바뀌지 않습니다. [3D 음향](packages/galerkin/acoustics3d.md#한계).
