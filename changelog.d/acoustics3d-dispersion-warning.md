# Added

## English

- `galerkin`: **transient 3D acoustics says when the waves drift from their phase.** The scheme is stable at any step, and its delay grows with the time a wave stays: the first mode of a closed 1 m duct was wrong by 0.32 of its amplitude after 10 periods at 25 steps per period, without a word. Linear cells do the opposite, so refining only the step can make it worse. `solve_acoustic_transient_3d` now issues an `AcousticDispersionWarning` when the step or the cells put an estimated 10 % of the pressure or more in error, with both numbers and the step and cell length to use. The Limits state the rule. Results are unchanged. [3D acoustics](docs/packages/galerkin/acoustics3d.md#limits).

## 한국어

- `galerkin`: **3D 과도 음향이 파동의 위상이 어긋날 때 알립니다.** 이 방식은 어떤 간격에서도 안정하지만 지연은 파동이 머무는 시간에 따라 커집니다. 닫힌 1 m 관의 첫 모드가 주기마다 25걸음으로 10주기 뒤에 진폭의 0.32배 틀려도 아무 말이 없었습니다. 선형 셀은 반대로 파동을 앞서가게 하므로 시간 간격만 줄이면 더 나빠질 수 있습니다. 시간 간격이나 셀로 생긴 추정 오차가 압력의 10 % 이상이면 `solve_acoustic_transient_3d`가 두 수와 써야 할 시간 간격·셀 길이를 적은 `AcousticDispersionWarning`을 냅니다. 규칙은 한계에 적었습니다. 결과는 바뀌지 않습니다. [3D 음향](packages/galerkin/acoustics3d.md#한계).
