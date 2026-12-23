# Added

## English

- `galerkin`: **circuits coupled to a field say when the time step does not resolve their ringing.** The 2D, axisymmetric, 3D and rotating-machine circuit solvers issue a `CircuitStepWarning` when the ringing of a capacitor with the windings and inductors makes a computed current wrong by 5 % or more, with the capacitor, the period, the error and the step to use. A rectifier with 3.3 steps per ringing period had phase currents wrong by 0.40 of their peak without a word. The Limits now state the step. Results are unchanged. [Circuits](docs/packages/galerkin/circuit_eddy_current.md#limits).

## 한국어

- `galerkin`: **장과 결합한 회로가 시간 간격이 진동을 풀지 못할 때 알립니다.** 축전기가 권선·인덕터와 일으키는 진동 때문에 계산한 전류가 5 % 이상 틀리면 2D, 축대칭, 3D, 회전기 회로 풀이기가 축전기, 주기, 오차, 써야 할 시간 간격을 적은 `CircuitStepWarning`을 냅니다. 진동 주기마다 3.3걸음인 정류기에서 상전류가 최댓값의 0.40배만큼 틀려도 아무 말이 없었습니다. 필요한 시간 간격을 한계에 적었습니다. 결과는 바뀌지 않습니다. [회로](packages/galerkin/circuit_eddy_current.md#한계).
